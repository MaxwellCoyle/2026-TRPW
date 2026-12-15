#!/usr/bin/env python3
"""
Beat frequency vs time from FIJI/ImageJ CSV exports (Plot Profile / Plot Z-axis Profile).

This script:
- Loads CSVs exported from ImageJ/FIJI (time or pixels on x, intensity on y)
- Converts x to seconds via --x_scale (use 1.0 if CSV already in seconds)
- Bandpass filters the intensity trace
- Detects peaks (or troughs) to estimate beat frequency vs time
- Computes beat-band "power" (sliding RMS of bandpassed signal)
- Detects paralysis bouts using:
    (1) low beat power below threshold
    (2) minimum duration (default 0.25 s)
    (3) onset slope must be sufficiently steep (relative threshold)
- Gates beat frequency outputs during paralysis
- Saves all plots to disk (no pop-ups by default)
- Batch mode:
    * --csv_list : text file with one CSV path per line
    * --csv_dir  : analyze all *.csv files in a directory (optional --recursive)
  Each CSV gets its own output folder.
- Writes dataset-level summary CSV (one row per CSV) to --out_root

Notes:
- "Summary statistics" exclude the first --exclude_first_s seconds by default (10 s),
  including paralysis counts/durations/percent and average non-paralyzed frequency.
"""

from __future__ import annotations

import argparse
import re
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd
from scipy.signal import butter, filtfilt, find_peaks, savgol_filter
import matplotlib.pyplot as plt


# ----------------------------
# Small utilities
# ----------------------------

def robust_mad(a: np.ndarray) -> float:
    """Median absolute deviation (robust scale estimate)."""
    med = np.median(a)
    return float(np.median(np.abs(a - med)) + 1e-12)


def safe_stem(s: str) -> str:
    """Filesystem-friendly name."""
    s = re.sub(r"[^A-Za-z0-9._-]+", "_", s)
    return s.strip("_ ")


def gate_by_mask(t_query: np.ndarray, tc_mask: np.ndarray, mask_bool: np.ndarray) -> np.ndarray:
    """Map boolean mask defined on tc_mask onto query times (nearest-forward sample)."""
    if len(tc_mask) == 0 or len(t_query) == 0:
        return np.zeros_like(t_query, dtype=bool)
    idx = np.searchsorted(tc_mask, t_query)
    idx = np.clip(idx, 0, len(tc_mask) - 1)
    return mask_bool[idx]


# ----------------------------
# CSV loading
# ----------------------------

def load_timeseries_csv(path: str) -> Tuple[np.ndarray, np.ndarray, str, str]:
    """
    Load FIJI/ImageJ CSVs robustly.
    Returns (x, y, x_col, y_col) sorted by x.
    """
    df = pd.read_csv(path)

    # Try to coerce non-numeric columns
    for c in df.columns:
        if not pd.api.types.is_numeric_dtype(df[c]):
            df[c] = pd.to_numeric(df[c], errors="coerce")

    num_cols = [c for c in df.columns if pd.api.types.is_numeric_dtype(df[c])]
    if len(num_cols) < 2:
        raise ValueError(f"Need >=2 numeric columns; got {df.columns.tolist()}")

    col_l = {c: c.strip().lower() for c in df.columns}
    time_like = ("[sec]", "sec", "second", "time", "t", "(s)", " s", "s]", "msec", "ms")
    intensity_like = ("mean", "intensity", "gray", "grey", "value", "signal", "y")

    x_col = None
    y_col = None

    for c, cl in col_l.items():
        if any(k in cl for k in time_like) or cl in ("x", "distance", "distance_(pixels)"):
            x_col = c
            break

    for c, cl in col_l.items():
        if any(k in cl for k in intensity_like) or cl == "y":
            y_col = c
            break

    if x_col is None:
        x_col = num_cols[0]
    if y_col is None:
        y_col = num_cols[1] if num_cols[1] != x_col else num_cols[0]

    x = df[x_col].to_numpy(dtype=float)
    y = df[y_col].to_numpy(dtype=float)

    m = np.isfinite(x) & np.isfinite(y)
    x, y = x[m], y[m]

    order = np.argsort(x)
    return x[order], y[order], x_col, y_col


# ----------------------------
# Filtering / period estimation
# ----------------------------

def bandpass(y: np.ndarray, fs: float, f_lo: float, f_hi: float, order: int = 3) -> np.ndarray:
    """Butterworth bandpass filter."""
    nyq = 0.5 * fs
    lo = max(f_lo / nyq, 1e-6)
    hi = min(f_hi / nyq, 0.999999)
    if lo >= hi:
        return y
    b, a = butter(order, [lo, hi], btype="band")
    return filtfilt(b, a, y)


def autocorr_period_samples_bandlimited(y: np.ndarray, fs: float, f_lo: float, f_hi: float) -> int:
    """Estimate dominant period in samples using autocorrelation, searching lag range corresponding to [f_lo,f_hi]."""
    y0 = y - np.mean(y)
    n = len(y0)
    if n < 10:
        return 1

    fft = np.fft.rfft(y0, n=2 * n)
    ac = np.fft.irfft(fft * np.conj(fft))[:n]
    ac /= (ac[0] + 1e-12)

    min_lag = int(np.floor(fs / f_hi))
    max_lag = int(np.ceil(fs / f_lo))
    min_lag = max(min_lag, 1)
    max_lag = min(max_lag, n - 1)
    if max_lag <= min_lag + 2:
        return min_lag

    seg = ac[min_lag:max_lag]
    pks, props = find_peaks(seg, height=np.max(seg) * 0.2)
    if len(pks) == 0:
        return min_lag + int(np.argmax(seg))
    best = pks[int(np.argmax(props["peak_heights"]))]
    return min_lag + int(best)


# ----------------------------
# Peak detection helpers
# ----------------------------

def detect_with_backoff(sig: np.ndarray, distance: int, prominence: float, min_peaks: int = 30):
    """Relax distance/prominence if too few peaks are found."""
    dist = max(int(distance), 1)
    prom = float(prominence)
    idx = np.array([], dtype=int)
    props = {}
    for _ in range(7):
        idx, props = find_peaks(sig, distance=dist, prominence=prom)
        if len(idx) >= min_peaks:
            return idx, props, dist, prom
        dist = max(1, int(dist * 0.7))
        prom *= 0.7
    return idx, props, dist, prom


def choose_peaks_or_troughs(y: np.ndarray, distance: int, prominence: float, min_peaks: int):
    """Try peaks and troughs; pick the train with more regular spacing."""
    best = None
    for mode, sig in [("peaks", y), ("troughs", -y)]:
        idx, props, used_dist, used_prom = detect_with_backoff(sig, distance, prominence, min_peaks=min_peaks)
        if len(idx) < max(5, min_peaks // 3):
            score = -np.inf
        else:
            d = np.diff(idx).astype(float)
            cv = np.std(d) / (np.mean(d) + 1e-12)
            score = len(idx) / (cv + 1e-6)
        cand = (score, mode, idx, props, used_dist, used_prom)
        if best is None or cand[0] > best[0]:
            best = cand
    return best[1], best[2], best[3], best[4], best[5]


def adaptive_prune_peaks(
    t: np.ndarray,
    pk_idx: np.ndarray,
    strengths: np.ndarray,
    k_history: int = 7,
    alpha: float = 0.6,
    dt_init: float | None = None,
) -> np.ndarray:
    """
    Adaptive refractory pruning (no fixed min period):
    If two peaks are too close (< alpha * local median dt), keep the stronger one.
    """
    if len(pk_idx) < 3:
        return pk_idx

    pk_idx = np.asarray(pk_idx, dtype=int)
    strengths = np.asarray(strengths, dtype=float)

    order = np.argsort(pk_idx)
    pk_idx = pk_idx[order]
    strengths = strengths[order]

    tpk = t[pk_idx]
    dts = np.diff(tpk)
    dts_pos = dts[dts > 0]

    if dt_init is None:
        dt_init = float(np.median(dts_pos)) if len(dts_pos) else float((tpk[-1] - tpk[0]) / max(len(tpk) - 1, 1))

    dt_local = dt_init
    kept_idx = [pk_idx[0]]
    kept_str = [strengths[0]]
    kept_dt: List[float] = []

    for i in range(1, len(pk_idx)):
        cur = pk_idx[i]
        cur_t = t[cur]
        prev = kept_idx[-1]
        prev_t = t[prev]

        if len(kept_dt) >= 3:
            dt_local = float(np.median(kept_dt[-k_history:]))

        min_sep = alpha * dt_local
        if (cur_t - prev_t) >= min_sep:
            kept_dt.append(float(cur_t - prev_t))
            kept_idx.append(cur)
            kept_str.append(float(strengths[i]))
        else:
            if strengths[i] > kept_str[-1]:
                kept_idx[-1] = cur
                kept_str[-1] = float(strengths[i])

    return np.asarray(kept_idx, dtype=int)


def moving_window_freq_from_peaks(t_peaks: np.ndarray, n_cycles: int = 10):
    """Compute n-cycle sliding-window frequency centered between peak i and i+n."""
    if len(t_peaks) <= n_cycles:
        return np.array([]), np.array([])
    dt = t_peaks[n_cycles:] - t_peaks[:-n_cycles]
    f = n_cycles / dt
    t_center = (t_peaks[n_cycles:] + t_peaks[:-n_cycles]) / 2.0
    return t_center, f


# ----------------------------
# Beat power + paralysis detection
# ----------------------------

def sliding_rms(t: np.ndarray, y: np.ndarray, win_s: float = 0.5, step_s: float = 0.05):
    """Sliding RMS of y (median-centered per window)."""
    dt = float(np.median(np.diff(t)))
    win_n = max(3, int(round(win_s / dt)))
    step_n = max(1, int(round(step_s / dt)))

    rms: List[float] = []
    tc: List[float] = []
    for start in range(0, len(y) - win_n + 1, step_n):
        seg = y[start:start + win_n]
        seg = seg - np.median(seg)
        rms.append(float(np.sqrt(np.mean(seg ** 2))))
        tc.append(float(t[start + win_n // 2]))

    return np.asarray(tc), np.asarray(rms)


def adaptive_power_threshold(power: np.ndarray, quantile_ref: float = 0.8, frac: float = 0.25) -> float:
    """
    Threshold = frac * median(top quantile_ref portion of power).
    Robust against long low-power bouts.
    """
    p = np.asarray(power, dtype=float)
    hi = p[p >= np.quantile(p, quantile_ref)]
    ref = float(np.median(hi)) if len(hi) else float(np.median(p))
    return float(frac * ref)


def detect_paralysis_segments(
    tc: np.ndarray,
    pow_rms: np.ndarray,
    thr: float,
    min_duration_s: float = 0.25,
    slope_window_s: float = 0.2,
    slope_factor: float = 0.4,
) -> Tuple[np.ndarray, List[Tuple[float, float]], Dict[str, float]]:
    """
    Detect paralysis segments using amplitude + duration + onset slope.

    A candidate segment is a contiguous run where pow_rms < thr.
    The segment is accepted if:
      - duration >= min_duration_s
      - onset includes a sufficiently steep negative slope:
            slope_thresh = -(slope_factor * pref / slope_window_s)
        where pref is median pow_rms during beating (pow_rms >= thr).

    Returns:
      is_beating (bool array aligned to tc; True means beating),
      segments list [(t_start, t_end), ...] for accepted paralysis segments,
      stats about slope parameters used.
    """
    n = len(tc)
    if n == 0:
        return np.array([], dtype=bool), [], {}

    low = pow_rms < thr
    dt = float(np.median(np.diff(tc))) if n > 1 else 1.0
    slope = np.gradient(pow_rms, tc)

    beating_mask = pow_rms >= thr
    pref = float(np.median(pow_rms[beating_mask])) if np.any(beating_mask) else float(np.median(pow_rms) + 1e-12)

    if slope_window_s <= 0:
        slope_thresh = -np.inf
        half_w = 1
    else:
        slope_thresh = -abs(slope_factor) * pref / float(slope_window_s)
        half_w = max(1, int(round(slope_window_s / dt)))

    is_par = np.zeros(n, dtype=bool)
    segments: List[Tuple[float, float]] = []

    i = 0
    while i < n:
        if low[i]:
            start = i
            while i < n and low[i]:
                i += 1
            end = i - 1

            duration = (end - start + 1) * dt

            left = max(0, start - half_w)
            right = min(n - 1, start + half_w)
            min_slope = float(np.min(slope[left:right + 1]))

            if duration >= min_duration_s and min_slope <= slope_thresh:
                is_par[start:end + 1] = True
                segments.append((float(tc[start]), float(tc[end])))
        else:
            i += 1

    stats = {
        "slope_threshold_used": float(slope_thresh),
        "pref_reference_power": float(pref),
    }
    is_beating = ~is_par
    return is_beating, segments, stats


def paralysis_stats_after(tc: np.ndarray, is_beating: np.ndarray, start_time: float) -> Dict[str, float]:
    """
    Compute paralysis stats after start_time using mask on tc.
    Returns number of bouts, durations, total time and percent time paralyzed.
    """
    if len(tc) == 0:
        return {
            "n_paralysis_events": 0,
            "total_paralysis_time_s": 0.0,
            "mean_paralysis_dur_s": 0.0,
            "median_paralysis_dur_s": 0.0,
            "max_paralysis_dur_s": 0.0,
            "pct_time_paralyzed": 0.0,
        }

    m = tc >= start_time
    if not np.any(m):
        return {
            "n_paralysis_events": 0,
            "total_paralysis_time_s": 0.0,
            "mean_paralysis_dur_s": 0.0,
            "median_paralysis_dur_s": 0.0,
            "max_paralysis_dur_s": 0.0,
            "pct_time_paralyzed": 0.0,
        }

    tc2 = tc[m]
    beat2 = is_beating[m]
    par2 = ~beat2

    dt = float(np.median(np.diff(tc2))) if len(tc2) > 1 else 0.0
    if dt <= 0:
        dt = 0.0

    # find contiguous par2 segments
    starts = np.where(par2 & np.concatenate(([True], ~par2[:-1])))[0]
    ends = np.where(par2 & np.concatenate((~par2[1:], [True])))[0]

    durations: List[float] = []
    for s, e in zip(starts, ends):
        dur = (e - s + 1) * dt
        durations.append(float(dur))

    total_time = float(tc2[-1] - tc2[0] + dt) if len(tc2) > 1 else 0.0
    total_par = float(np.sum(durations)) if durations else 0.0
    pct = 100.0 * total_par / total_time if total_time > 0 else 0.0

    if durations:
        return {
            "n_paralysis_events": int(len(durations)),
            "total_paralysis_time_s": float(total_par),
            "mean_paralysis_dur_s": float(np.mean(durations)),
            "median_paralysis_dur_s": float(np.median(durations)),
            "max_paralysis_dur_s": float(np.max(durations)),
            "pct_time_paralyzed": float(pct),
        }
    return {
        "n_paralysis_events": 0,
        "total_paralysis_time_s": 0.0,
        "mean_paralysis_dur_s": 0.0,
        "median_paralysis_dur_s": 0.0,
        "max_paralysis_dur_s": 0.0,
        "pct_time_paralyzed": float(pct),
    }


# ----------------------------
# Output directory helpers
# ----------------------------

def make_out_dir(csv_path: Path, out_root: Path, mode: str, index: int) -> Path:
    stem = safe_stem(csv_path.stem)
    parent = safe_stem(csv_path.parent.name)
    if mode == "stem":
        folder = stem
    elif mode == "stem_parent":
        folder = f"{parent}__{stem}"
    elif mode == "index_stem":
        folder = f"{index:02d}__{stem}"
    else:
        folder = stem
    out_dir = out_root / folder
    out_dir.mkdir(parents=True, exist_ok=True)
    return out_dir


def read_csv_list(list_path: Path) -> List[Path]:
    lines = list_path.read_text(encoding="utf-8").splitlines()
    out: List[Path] = []
    for ln in lines:
        ln = ln.strip()
        if not ln or ln.startswith("#"):
            continue
        out.append(Path(ln).expanduser())
    return out


def list_csvs_in_dir(csv_dir: Path, recursive: bool = False) -> List[Path]:
    if recursive:
        return sorted([p for p in csv_dir.rglob("*.csv") if p.is_file()])
    return sorted([p for p in csv_dir.glob("*.csv") if p.is_file()])


# ----------------------------
# Analyze one CSV
# ----------------------------

def analyze_one(csv_path: Path, out_dir: Path, out_prefix: str, args) -> Dict[str, object]:
    x, y_raw, x_col, y_col = load_timeseries_csv(str(csv_path))
    t = x * args.x_scale

    if len(t) < 10:
        raise RuntimeError("Time series too short.")
    dt = float(np.median(np.diff(t)))
    if not np.isfinite(dt) or dt <= 0:
        raise RuntimeError("Time axis must be strictly increasing after scaling.")
    # Estimate a single sampling rate from the median spacing of the scaled time axis.
    fs = 1.0 / dt

    y = y_raw.astype(float) - np.median(y_raw.astype(float))

    if args.savgol:
        w = args.savgol_window + (args.savgol_window % 2 == 0)
        w = min(w, len(y) - (1 - len(y) % 2))
        if w >= 5:
            y = savgol_filter(y, window_length=w, polyorder=min(args.savgol_poly, w - 2))

    y_f = bandpass(y, fs=fs, f_lo=args.min_hz, f_hi=args.max_hz, order=3)

    # Beat power for paralysis
    tc_pow, pow_rms = sliding_rms(t, y_f, win_s=args.power_win_s, step_s=args.power_step_s)
    thr = adaptive_power_threshold(pow_rms, quantile_ref=args.power_quantile_ref, frac=args.power_frac)

    is_beating, paralysis_segments, par_det_stats = detect_paralysis_segments(
        tc_pow,
        pow_rms,
        thr,
        min_duration_s=args.min_paralysis_s,
        slope_window_s=args.slope_window_s,
        slope_factor=args.slope_factor,
    )

    # Peaks
    # Use the dominant period to set the initial minimum separation between events.
    period_samp = autocorr_period_samples_bandlimited(y_f, fs=fs, f_lo=args.min_hz, f_hi=args.max_hz)
    min_dist = max(1, int(args.distance_frac * period_samp))
    prom = args.prom_factor * robust_mad(y_f)

    mode, pk_idx, props, used_dist, used_prom = choose_peaks_or_troughs(
        y_f, distance=min_dist, prominence=prom, min_peaks=args.min_peaks
    )
    if len(pk_idx) == 0:
        raise RuntimeError(
            "Too few peaks detected (0). Try lowering --prom_factor (e.g. 0.3), widening bandpass, or reducing --distance_frac."
        )

    strengths = props.get("prominences", None)
    if strengths is None or len(strengths) != len(pk_idx):
        strengths = np.abs(y_f[pk_idx])

    pk_idx = adaptive_prune_peaks(t, pk_idx, strengths=strengths, k_history=args.k_history, alpha=args.alpha)
    t_peaks = t[pk_idx]

    # Frequency
    dt_peaks = np.diff(t_peaks)
    f_inst = 1.0 / dt_peaks if len(dt_peaks) > 0 else np.array([])
    t_inst = (t_peaks[:-1] + t_peaks[1:]) / 2.0 if len(t_peaks) > 1 else np.array([])

    tN, fN = moving_window_freq_from_peaks(t_peaks, n_cycles=args.window_cycles)

    # Gate by beat mask
    # Keep ungated estimates for inspection and mask the estimates during called arrest.
    good_inst = gate_by_mask(t_inst, tc_pow, is_beating) if len(t_inst) > 0 else np.array([])
    f_inst_gated = np.where(good_inst, f_inst, np.nan) if len(f_inst) > 0 else np.array([])

    if len(tN) > 0:
        good_N = gate_by_mask(tN, tc_pow, is_beating)
        fN_gated = np.where(good_N, fN, np.nan)
    else:
        fN_gated = np.array([])

    # Summary metrics excluding first N seconds
    # The initial window is omitted from aggregate statistics, but retained in trace outputs.
    start_stats = float(args.exclude_first_s)
    par_stats = paralysis_stats_after(tc_pow, is_beating, start_time=start_stats)

    if len(t_inst) > 0 and len(f_inst_gated) > 0:
        m_freq = (t_inst >= start_stats) & np.isfinite(f_inst_gated)
        avg_freq = float(np.nanmean(f_inst_gated[m_freq])) if np.any(m_freq) else float("nan")
    else:
        avg_freq = float("nan")

    # Save outputs
    pfx = out_prefix

    pd.DataFrame({"t_peak_s": t_peaks}).to_csv(out_dir / f"{pfx}_peak_times.csv", index=False)
    pd.DataFrame({"time_s": t_inst, "freq_hz": f_inst, "freq_hz_gated": f_inst_gated}).to_csv(
        out_dir / f"{pfx}_freq_instant.csv", index=False
    )
    if len(tN) > 0:
        pd.DataFrame(
            {
                "time_s": tN,
                f"freq_hz_{args.window_cycles}cycle": fN,
                f"freq_hz_{args.window_cycles}cycle_gated": fN_gated,
            }
        ).to_csv(out_dir / f"{pfx}_freq_{args.window_cycles}cycle.csv", index=False)

    pd.DataFrame(
        {
            "time_s": tc_pow,
            "beat_power_rms": pow_rms,
            "is_beating": is_beating.astype(int),
            "power_threshold": np.full_like(pow_rms, thr, dtype=float),
        }
    ).to_csv(out_dir / f"{pfx}_beat_power.csv", index=False)

    # Per-file summary TXT
    summary_lines = [
        f"Input CSV: {csv_path}",
        f"Columns used: x='{x_col}', y='{y_col}'",
        f"x_scale: {args.x_scale} (x * x_scale = seconds)",
        f"Sampling dt: {dt:.6g} s, fs: {fs:.3f} Hz",
        f"Bandpass: {args.min_hz}–{args.max_hz} Hz (order 3)",
        f"Autocorr period estimate: {period_samp} samples (~{period_samp * dt:.6g} s)",
        f"find_peaks mode: {mode}",
        f"Initial distance: {min_dist} samples; used distance after backoff: {used_dist} samples",
        f"Initial prominence: {prom:.6g}; used prominence after backoff: {used_prom:.6g}",
        f"Adaptive pruning: alpha={args.alpha}, k_history={args.k_history}",
        f"Detected peaks (after pruning): {len(t_peaks)}",
        "",
        "Paralysis detection (beat power):",
        f"  Beat power RMS window: {args.power_win_s}s, step: {args.power_step_s}s",
        f"  Beat power threshold: {thr:.6g}",
        f"  min_paralysis_s: {args.min_paralysis_s:.3g}",
        f"  slope_window_s: {args.slope_window_s:.3g}",
        f"  slope_factor: {args.slope_factor:.3g}",
        f"  slope_threshold_used: {par_det_stats.get('slope_threshold_used', float('nan')):.6g}",
        f"  reference_power_used: {par_det_stats.get('pref_reference_power', float('nan')):.6g}",
        "",
        f"Summary statistics (excluding first {start_stats:.3g} s):",
        f"  Paralysis events: {par_stats['n_paralysis_events']}",
        f"  Percent time paralyzed: {par_stats['pct_time_paralyzed']:.2f}%",
        f"  Total paralysis time (s): {par_stats['total_paralysis_time_s']:.3f}",
        f"  Mean paralysis duration (s): {par_stats['mean_paralysis_dur_s']:.3f}",
        f"  Median paralysis duration (s): {par_stats['median_paralysis_dur_s']:.3f}",
        f"  Max paralysis duration (s): {par_stats['max_paralysis_dur_s']:.3f}",
        f"  Avg beat frequency during non-paralyzed time (Hz): {avg_freq:.3f}",
    ]
    (out_dir / f"{pfx}_summary.txt").write_text("\n".join(summary_lines) + "\n", encoding="utf-8")

    # Plots (saved)
    fig1 = plt.figure(figsize=(12, 4))
    plt.plot(t, y_f, linewidth=1)
    plt.plot(t_peaks, y_f[pk_idx], "o", markersize=2.5)
    plt.title(f"Detected {mode} on filtered signal")
    plt.xlabel("time (s)")
    plt.ylabel("filtered intensity (a.u.)")
    plt.tight_layout()
    fig1.savefig(out_dir / f"{pfx}_plot_detected_events.png", dpi=args.plot_dpi)

    fig2 = plt.figure(figsize=(12, 4))
    if len(t_inst) > 0:
        plt.plot(t_inst, f_inst_gated, ".", markersize=2.5, label="instantaneous (gated)")
    if len(tN) > 0:
        plt.plot(tN, fN_gated, "-", linewidth=1, label=f"{args.window_cycles}-cycle window (gated)")
    plt.title("Beat frequency vs time (gated by beat power)")
    plt.xlabel("time (s)")
    plt.ylabel("frequency (Hz)")
    plt.legend()
    plt.tight_layout()
    fig2.savefig(out_dir / f"{pfx}_plot_frequency.png", dpi=args.plot_dpi)

    fig3 = plt.figure(figsize=(12, 4))
    plt.plot(tc_pow, pow_rms, linewidth=1, label="beat power (RMS)")
    plt.axhline(thr, linestyle="--", label="threshold")
    if start_stats > 0:
        plt.axvspan(0, start_stats, alpha=0.1, label=f"excluded first {start_stats:g}s")
    for (s0, s1) in paralysis_segments:
        plt.axvspan(s0, s1, color="red", alpha=0.12)
    plt.title("Beat-band power (RMS) with detected paralysis bouts")
    plt.xlabel("time (s)")
    plt.ylabel("beat power (a.u.)")
    plt.legend()
    plt.tight_layout()
    fig3.savefig(out_dir / f"{pfx}_plot_beat_power.png", dpi=args.plot_dpi)

    if args.show_plots:
        plt.show()
    else:
        plt.close("all")

    # Dataset-level summary row
    row: Dict[str, object] = {
        "csv_path": str(csv_path),
        "output_dir": str(out_dir),
        "prefix": pfx,
        "x_col": x_col,
        "y_col": y_col,
        "x_scale": float(args.x_scale),
        "dt_s": float(dt),
        "fs_hz": float(fs),
        "min_hz": float(args.min_hz),
        "max_hz": float(args.max_hz),
        "mode": str(mode),
        "n_peaks": int(len(t_peaks)),
        "exclude_first_s": float(start_stats),
        "avg_freq_hz_nonparalyzed": float(avg_freq),
        "beat_power_threshold": float(thr),
        "min_paralysis_s": float(args.min_paralysis_s),
        "slope_window_s": float(args.slope_window_s),
        "slope_factor": float(args.slope_factor),
        "n_paralysis_events": int(par_stats["n_paralysis_events"]),
        "pct_time_paralyzed": float(par_stats["pct_time_paralyzed"]),
        "total_paralysis_time_s": float(par_stats["total_paralysis_time_s"]),
        "mean_paralysis_dur_s": float(par_stats["mean_paralysis_dur_s"]),
        "median_paralysis_dur_s": float(par_stats["median_paralysis_dur_s"]),
        "max_paralysis_dur_s": float(par_stats["max_paralysis_dur_s"]),
    }
    return row


# ----------------------------
# CLI
# ----------------------------

def main():
    ap = argparse.ArgumentParser()
    group = ap.add_mutually_exclusive_group(required=True)
    group.add_argument("--csv", help="Single CSV path")
    group.add_argument("--csv_list", help="Text file with one CSV path per line")
    group.add_argument("--csv_dir", help="Directory containing CSV files to analyze")

    ap.add_argument("--recursive", action="store_true", help="When using --csv_dir, search recursively for *.csv")

    ap.add_argument("--x_scale", type=float, default=1.0,
                    help="Multiply x by this to convert to seconds. Use 1.0 if CSV already in seconds.")
    ap.add_argument("--min_hz", type=float, default=10.0, help="Bandpass low cutoff (Hz)")
    ap.add_argument("--max_hz", type=float, default=80.0, help="Bandpass high cutoff (Hz)")

    ap.add_argument("--savgol", action="store_true", help="Apply Savitzky-Golay smoothing before bandpass")
    ap.add_argument("--savgol_window", type=int, default=21, help="Savgol window length (odd)")
    ap.add_argument("--savgol_poly", type=int, default=3, help="Savgol poly order")

    ap.add_argument("--prom_factor", type=float, default=0.45,
                    help="Initial prominence = prom_factor * MAD(filtered). Lower finds more candidates.")
    ap.add_argument("--distance_frac", type=float, default=0.6,
                    help="Initial min distance = distance_frac * estimated period (samples)")
    ap.add_argument("--alpha", type=float, default=0.6,
                    help="Adaptive pruning strictness (higher => fewer peaks). Typical 0.55–0.70")
    ap.add_argument("--k_history", type=int, default=7,
                    help="Adaptive pruning history (cycles). Smaller adapts faster (5–9 typical).")

    ap.add_argument("--window_cycles", type=int, default=10, help="Cycles for sliding-window frequency")

    ap.add_argument("--power_win_s", type=float, default=0.5, help="Window length for beat power RMS (s)")
    ap.add_argument("--power_step_s", type=float, default=0.05, help="Step for beat power RMS (s)")
    ap.add_argument("--power_quantile_ref", type=float, default=0.8, help="Quantile for power reference")
    ap.add_argument("--power_frac", type=float, default=0.25, help="Threshold = frac * reference power")

    ap.add_argument("--min_paralysis_s", type=float, default=0.25,
                    help="Minimum duration (s) for low-power to count as paralysis (default 0.25s)")
    ap.add_argument("--slope_window_s", type=float, default=0.2,
                    help="Window (s) to evaluate onset slope for paralysis detection (default 0.2s)")
    ap.add_argument("--slope_factor", type=float, default=0.4,
                    help="Fraction of reference power used to set slope threshold (default 0.4)")

    ap.add_argument("--min_peaks", type=int, default=30, help="Minimum peaks target for backoff logic")
    ap.add_argument("--exclude_first_s", type=float, default=10.0,
                    help="Exclude first N seconds from summary stats (default 10s)")

    ap.add_argument("--plot_dpi", type=int, default=200, help="DPI for saved PNG plots")
    ap.add_argument("--show_plots", action="store_true", help="Display plots interactively (optional)")

    ap.add_argument("--out_prefix", default=None, help="Output prefix (default: CSV filename stem)")
    ap.add_argument("--out_dir", default=None, help="Output directory for single-CSV mode (default: current directory)")

    ap.add_argument("--out_root", default="results", help="Root directory for batch outputs (default: results)")
    ap.add_argument("--folder_name_mode", choices=["stem", "stem_parent", "index_stem"], default="stem",
                    help="How to name each per-CSV output folder in batch mode")
    ap.add_argument("--dataset_summary_name", default="dataset_summary.csv",
                    help="Filename for dataset-level summary (batch mode)")

    args = ap.parse_args()

    # Single mode
    if args.csv:
        csv_path = Path(args.csv).expanduser()
        if not csv_path.exists():
            raise FileNotFoundError(f"CSV not found: {csv_path}")
        out_dir = Path(args.out_dir).expanduser() if args.out_dir else Path.cwd()
        out_dir.mkdir(parents=True, exist_ok=True)
        out_prefix = args.out_prefix or safe_stem(csv_path.stem)
        print(f"[1/1] Analyzing {csv_path} -> {out_dir}")
        analyze_one(csv_path, out_dir, out_prefix, args)
        return

    # Batch: collect CSVs
    if args.csv_list:
        list_path = Path(args.csv_list).expanduser()
        if not list_path.exists():
            raise FileNotFoundError(f"csv_list not found: {list_path}")
        csv_paths = read_csv_list(list_path)
    else:
        csv_dir = Path(args.csv_dir).expanduser()
        if not csv_dir.exists():
            raise FileNotFoundError(f"csv_dir not found: {csv_dir}")
        csv_paths = list_csvs_in_dir(csv_dir, recursive=args.recursive)

    if len(csv_paths) == 0:
        raise RuntimeError("No CSV files found to analyze.")

    out_root = Path(args.out_root).expanduser()
    out_root.mkdir(parents=True, exist_ok=True)

    failures: List[Tuple[str, str]] = []
    rows: List[Dict[str, object]] = []

    for i, csv_path in enumerate(csv_paths, start=1):
        try:
            if not csv_path.exists():
                raise FileNotFoundError(f"CSV not found: {csv_path}")
            out_dir = make_out_dir(csv_path, out_root, args.folder_name_mode, i)
            out_prefix = args.out_prefix or safe_stem(csv_path.stem)
            print(f"[{i}/{len(csv_paths)}] Analyzing {csv_path} -> {out_dir}")
            row = analyze_one(csv_path, out_dir, out_prefix, args)
            rows.append(row)
        except Exception as e:
            failures.append((str(csv_path), str(e)))
            print(f"[{i}/{len(csv_paths)}] FAILED {csv_path}: {e}")

    if rows:
        pd.DataFrame(rows).to_csv(out_root / args.dataset_summary_name, index=False)

    if failures:
        fail_path = out_root / "failures.txt"
        fail_lines = ["Failures:"]
        for p, msg in failures:
            fail_lines.append(f"{p}\t{msg}")
        fail_path.write_text("\n".join(fail_lines) + "\n", encoding="utf-8")
        print(f"\nCompleted with {len(failures)} failures. See: {fail_path}")
    else:
        print("\nCompleted all files successfully.")


if __name__ == "__main__":
    main()

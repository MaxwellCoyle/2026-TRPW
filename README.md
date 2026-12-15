# TRPW analysis code

Custom analysis code for *An ancient receptor lineage illuminates the evolution of animal sensation* by Coyle and colleagues. The repository covers GCaMP plate-reader assays, flagellar beating and arrest, flagellar immunofluorescence profiles, and protein domain analysis in the TRPW study.

## Setup

Use Python 3.10 or newer. Python dependencies include numpy, pandas, scipy, matplotlib, openpyxl, and jupyterlab. The comparative genomics workflows require HMMER (`hmmsearch` on your PATH). The paths in the examples should be replaced by your local inputs.

Use Fiji/ImageJ with Bio-Formats for the CZI macros.

## Workflow index

| Workflow | Code | Related panels |
| --- | --- | --- |
| GCaMP plate-reader analysis | [calcium_plate_reader/](calcium_plate_reader/) | Figs. 1F, 2A–B, 2E, 5C, S1G–J, S2A–D, and S5D–E |
| Flagellar beating and arrest | [flagella_beat_analysis/](flagella_beat_analysis/) | Fig. 3D–G |
| Flagellar localization profiles | [normalize_roi_profiles_for_prism.py](normalize_roi_profiles_for_prism.py) | Fig. 3C |
| Domain searches, filtering, and diagrams | [bioinformatics/](bioinformatics/) | Figs. 1C, 5F, S1E, S7C, and S8 |

## GCaMP plate-reader assays

[`plate_reader_analysis.py`](calcium_plate_reader/plate_reader_analysis.py) takes an Excel plate reader export with a `Time` column and 96-well labels such as `A1`, plus a CSV mapping wells to treatments. The data in the paper used a BioTek Synergy Neo2 plate reader. The CSV can have `well,condition` columns or an A–H by 1–12 plate layout. Different genotypes in the same plate are organized by column. E.g. two genotype labeels assign assign columns 1–6 to the first genotype and 7–12 to the second genotype.

```bash
python calcium_plate_reader/plate_reader_analysis.py \
  --xlsx inputs/plate.xlsx --conditions inputs/conditions.csv \
  --genotypes WT Mutant --prefix plate1 --output-dir results
```

By default, the script averages the first seven acquisition points for each well's baseline and skips the next seven points, when addition of 1% DMSO vehicle can cause transient GCaMP signal increase. The script then finds the largest percent change from baseline among the remaining points. The two output files are `plate1_well_summary.csv` and `plate1_grouped_by_genotype_treatment.csv`. The group summary treats wells as replicate columns within the plate.

[`combine_pivot.py`](calcium_plate_reader/combine_pivot.py) combines the grouped output from one or more plates. It writes an unnormalized condition-by-genotype table and a second table relative to the corresponding wild-type mean for each condition. Use genotype labels without underscores when these scripts are run together, because the pivot script splits the group label at its first underscore.

```bash
python calcium_plate_reader/combine_pivot.py \
  results/plate1_grouped_by_genotype_treatment.csv \
  --wt-label WT --prefix combined --output-dir results
```

## Flagellar beating and arrest

1. In Fiji, run [`create_czi_previews.ijm`](flagella_beat_analysis/create_czi_previews.ijm) on the folder of original time-series CZI movies. It saves subsampled TIFF stacks in `PREVIEWS/`.
2. Run [`pick_preview_rois.ijm`](flagella_beat_analysis/pick_preview_rois.ijm) for one line ROI per movie or [`pick_preview_rois_multi.ijm`](flagella_beat_analysis/pick_preview_rois_multi.ijm) for multiple ROIs. Draw a line perpendicularly to the axis of each flagellum. Aim for a region of maximal contrast of flagellar pixel intensity with background pixel intensity. ROIs will be saved in `ROIS/`.
3. Run the corresponding extraction macro on the **original CZI movies** and the ROI ZIPs. [`extract_intensity.ijm`](flagella_beat_analysis/extract_intensity.ijm) uses the first ROI and writes `<basename>_intensity.csv`. [`extract_intensity_multi_rois_separate_csvs.ijm`](flagella_beat_analysis/extract_intensity_multi_rois_separate_csvs.ijm) writes `<basename>_roi_001_intensity.csv` and subsequent numbered files. Enter the original frame interval in seconds, using the acquisition metadata. The dialog default of 0.0025 s corresponds to 400 fps. Each output has `time_s,intensity` columns.
4. Run [`beat_freq_vs_time_batch_v6.py`](flagella_beat_analysis/beat_freq_vs_time_batch_v6.py) on the intensity CSVs. It detects periodic events after bandpass filtering, estimates instantaneous and rolling frequency, and uses low beat power and onset criteria to call arrest.

```bash
python flagella_beat_analysis/beat_freq_vs_time_batch_v6.py \
  --csv_dir inputs/intensity_traces --out_root results/flagella
```

The command above uses the built-in defaults. For the settings described in the Supplementary Methods, specify `--power_frac 0.30 --min_paralysis_s 0.5 --slope_window_s 0.35 --slope_factor 0.35`. The default `--exclude_first_s 10` omits the first 10 seconds from summary statistics. Use `--window_cycles 20` for the 20-cycle frequency display.

Outputs include event times, frequency and beat-power CSVs, per-trace summaries and diagnostic PNGs, and a batch summary CSV. Compare the diagnostic plots with the previews when reviewing arrest calls. The batch tool analyzes individual ROI traces. The Supplementary Methods describe the subsequent scoring of coordination across rosette cells.

## Flagellar localization

Export one Fiji/ImageJ line-profile CSV per flagellum, consistently oriented from base to tip, with distance and intensity columns such as `Distance_(microns)` and `Gray_Value`. The script rescales distance to 0–100% of the sampled flagellum, applies per-ROI min–max intensity normalization, and linearly interpolates onto a common grid of 101 positions by default.

```bash
python normalize_roi_profiles_for_prism.py inputs/roi_profiles \
  --output_dir results/localization
```

Use `prism_xy_normalized_profiles.csv` for plotting in Prism.

## Comparative genomics and domain diagrams

- [`hmmer_searches.ipynb`](bioinformatics/hmmer_searches.ipynb) searches Pfam profiles against EukProt proteomes  and summarizes co-occurring domain hits. Set the directory of proteome `.fasta` files and provide the headerless accession list `accessory.txt`, including the target domain (e.g. PF00520 for the voltage-gated ion channel superfamily) and any other domains of interest. For the exact combination analysis, also provide the taxon and accessory-domain CSVs named in that cell. The initial search downloads profiles from InterPro and writes HMMER tables and per-protein hit lists to `hmm_results/`. Later cells generate counts and FASTA subsets.
- [`filter_domain_architecture.py`](bioinformatics/filter_domain_architecture.py) runs local HMMER searches and filters a candidate FASTA using the positions and coverage of domain hits. By default a retained protein has exactly one target hit with HMM coverage of at least 0.5 and at least one accessory hit entirely N-terminal to it. The script saves retained sequences, kept and rejected hit tables, and HMMER logs.
- [`pfam_domain_svg.py`](bioinformatics/pfam_domain_svg.py) draws to-scale, editable SVG domain diagrams from a protein FASTA and a comma-separated list of local HMM paths or a file containing one path per line. It can also write a TSV of retained hits.

```bash
python bioinformatics/filter_domain_architecture.py \
  --fasta inputs/candidates.fasta --target-hmm inputs/PF00520.hmm \
  --accessory-hmm inputs/PF00400.hmm --output-dir results/domain_filter

python bioinformatics/pfam_domain_svg.py \
  --proteins inputs/proteins.fasta --hmms inputs/pfam_profiles.txt \
  --out domains.svg --tsv domains.tsv
```


The last two analysis cells in [`hmmer_searches.ipynb`](bioinformatics/hmmer_searches.ipynb) prepare protein and domain FASTAs for downstream phylogenetic analyses.

1. **Select one full-length sequence per taxon.** Supply a candidate FASTA and a corresponding CSV with `taxon` and `protein_id` columns. Protein IDs must match the first token of their FASTA headers. The cell selects the observed protein closest to the median protein length in each taxon. Ties favor the longer sequence, then ascending protein ID. The matching FASTA and CSV have the suffix `_one_median_length_per_taxon`.
2. **Extract the best domain hit per protein.** Supply the full-length FASTA to search and a local HMM profile in `hmm_dir`. The notebook example uses `PF00520.hmm` and a minimum HMM coverage fraction of 0.50. Among hits passing the minimum coverage, ranking is done by descending domain bit score, ascending independent E-value, then descending HMM coverage. The script extracts the aligned protein residues using the inclusive alignment coordinates and writes a domain-only FASTA, all-hit and best-hit CSVs, and HMMER tables and logs to the configured output directory.

## Data, citation, and license

The manuscript’s Data, Code, and Materials Availability statement identifies the associated source data deposit and the archived code version.

Cite the associated article and the archived code release used for the analysis. The code is released under [Creative Commons Zero v1.0 Universal (CC0 1.0)](https://creativecommons.org/publicdomain/zero/1.0/).

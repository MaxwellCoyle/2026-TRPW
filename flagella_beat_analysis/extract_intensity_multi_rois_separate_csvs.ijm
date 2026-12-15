// extract_intensity_multi_rois_separate_csvs.ijm
// Applies all ROIs in each <basename>_roi.zip to the original full-length CZI movie.
// Writes one CSV per ROI:
//   <basename>_roi_001_intensity.csv
//   <basename>_roi_002_intensity.csv
//   ...
//
// Each CSV contains:
//   time_s,intensity
//
// Expected workflow:
//   1. create_czi_previews.ijm
//   2. pick_preview_rois_multi.ijm  (saves one or more line ROIs per preview)
//   3. this script
//
// Notes:
// - Opens CZI files as virtual hyperstacks to avoid loading the whole movie into RAM.
// - Selects each ROI once before its time loop, then only changes frame.
//   This avoids repeatedly re-selecting ROIs, which can cause ImageJ to jump
//   back to a stored ROI position/timepoint.

czi_dir = getDirectory("Choose directory containing .czi movies");
if (czi_dir == "") exit("Canceled");

roi_dir = getDirectory("Choose directory containing <basename>_roi.zip files");
if (roi_dir == "") exit("Canceled");

out_dir = getDirectory("Choose output directory for per-ROI CSV traces");
if (out_dir == "") exit("Canceled");

Dialog.create("Extraction Options");
// Use the original recording interval rather than the preview's frame interval.
Dialog.addNumber("Seconds per frame (dt_s)", 0.0025);
Dialog.addCheckbox("Recursive (search subfolders)", false);
Dialog.addCheckbox("Overwrite existing ROI CSV files", true);
Dialog.addCheckbox("Verbose debug output", true);
Dialog.show();

dt_s = Dialog.getNumber();
recursive = Dialog.getCheckbox();
overwrite = Dialog.getCheckbox();
verbose = Dialog.getCheckbox();
if (dt_s <= 0) exit("dt_s must be > 0");

File.makeDirectory(out_dir);
setBatchMode(true);

// -------- recursive listing helper --------
function listCZIsRecursive(folder) {
    out = newArray();
    list = getFileList(folder);
    for (i = 0; i < list.length; i++) {
        name = list[i];
        full = folder + name;
        if (endsWith(toLowerCase(name), ".czi"))
            out = Array.concat(out, newArray(full));
        else if (File.isDirectory(full))
            out = Array.concat(out, listCZIsRecursive(full + "/"));
    }
    return out;
}

// -------- gather CZI files --------
if (recursive)
    allFiles = listCZIsRecursive(czi_dir);
else {
    allFiles = newArray();
    list = getFileList(czi_dir);
    for (i = 0; i < list.length; i++) {
        name = list[i];
        if (endsWith(toLowerCase(name), ".czi"))
            allFiles = Array.concat(allFiles, newArray(czi_dir + name));
    }
}

if (allFiles.length == 0) exit("No .czi files found.");

// -------- main loop --------
for (idx = 0; idx < allFiles.length; idx++) {

    filepath = allFiles[idx];
    base = replace(replace(File.getName(filepath), ".czi", ""), ".CZI", "");
    print("Processing: " + base);

    roi_zip = roi_dir + base + "_roi.zip";
    if (!File.exists(roi_zip)) {
        print("  Missing ROI: " + roi_zip);
        continue;
    }

    // Open CZI as virtual hyperstack
    run("Bio-Formats Importer",
        "open=[" + filepath + "] " +
        "color_mode=Grayscale view=Hyperstack stack_order=XYCZT " +
        "series_index=0 use_virtual_stack");

    getDimensions(width, height, channels, slices, frames);
    if (verbose) {
        print("  Dimensions: W=" + width + " H=" + height +
              " C=" + channels + " Z=" + slices + " T=" + frames);
    }

    if (frames <= 1) {
        print("  ERROR: This file did not open with T>1 (T=" + frames + "). Skipping.");
        close();
        continue;
    }

    // Load all ROIs into ROI Manager
    run("ROI Manager...");
    roiManager("Reset");
    roiManager("Open", roi_zip);
    nRois = roiManager("count");
    if (nRois < 1) {
        print("  ERROR: ROI zip contained no ROIs: " + roi_zip);
        close();
        roiManager("Reset");
        continue;
    }

    print("  Found " + nRois + " ROI(s).");

    // Loop over ROIs. Select each ROI once, then loop across all timepoints.
    for (r = 0; r < nRois; r++) {

        // ROI numbering follows the order saved in the ROI Manager ZIP.
        roi_label = "roi_" + IJ.pad(r + 1, 3);
        out_csv = out_dir + base + "_" + roi_label + "_intensity.csv";

        if (File.exists(out_csv)) {
            if (overwrite)
                File.delete(out_csv);
            else {
                print("   Skipping existing file: " + out_csv);
                continue;
            }
        }

        roiManager("Select", r);

        // Start at frame 1 after selecting the ROI once.
        Stack.setFrame(1);

        if (verbose)
            print("   Extracting " + roi_label + " (" + (r + 1) + " / " + nRois + ")");

        File.append("time_s,intensity\n", out_csv);

        for (t = 1; t <= frames; t++) {

            Stack.setFrame(t);
            // Do NOT re-select ROI from ROI Manager here.

            profile = getProfile();
            sum = 0;
            n = profile.length;
            for (k = 0; k < n; k++)
                sum += profile[k];
            meanVal = sum / n;

            time_s = (t - 1) * dt_s;
            File.append(time_s + "," + meanVal + "\n", out_csv);

            if (verbose && t % 2000 == 0)
                print("     " + roi_label + ": frame " + t + " / " + frames);
        }

        print("   Wrote: " + out_csv + " (" + frames + " rows plus header)");
    }

    close();
    roiManager("Reset");
}

setBatchMode(false);
print("Done.");

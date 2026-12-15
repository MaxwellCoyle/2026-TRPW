// apply_roi_to_full_czi_extract_line_mean_gui_Tonly.ijm
// For movies that open as: C=1, Z=1, T=52000 (time in T)
// Run via: Plugins → Macros → Run...

czi_dir = getDirectory("Choose directory containing .czi movies");
if (czi_dir == "") exit("Canceled");

roi_dir = getDirectory("Choose directory containing <basename>_roi.zip files");
if (roi_dir == "") exit("Canceled");

out_dir = getDirectory("Choose output directory for CSV traces");
if (out_dir == "") exit("Canceled");

Dialog.create("Extraction Options");
// Use the original recording interval rather than the preview's frame interval.
Dialog.addNumber("Seconds per frame (dt_s)", 0.0025);
Dialog.addCheckbox("Recursive (search subfolders)", false);
Dialog.addCheckbox("Verbose debug output", true);
Dialog.show();

dt_s = Dialog.getNumber();
recursive = Dialog.getCheckbox();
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

    out_csv = out_dir + base + "_intensity.csv";
    if (File.exists(out_csv))
        File.delete(out_csv);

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

    // Load ROI into ROI Manager
    run("ROI Manager...");
    roiManager("Reset");
    roiManager("Open", roi_zip);
    if (roiManager("count") < 1) {
        print("  ERROR: ROI zip contained no ROIs: " + roi_zip);
        close();
        roiManager("Reset");
        continue;
    }

    // CRITICAL: select ROI ONCE (prevents jumping to stored timepoint)
    roiManager("Select", 0);

    // Start at frame 1
    Stack.setFrame(1);

    // Prepare CSV
    // One row per original frame. Time zero is the first frame.
    File.append("time_s,intensity\n", out_csv);

    // Loop across all timepoints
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

        if (t % 2000 == 0)
            print("   frame " + t + " / " + frames);
    }

    close();
    roiManager("Reset");
    print("  Wrote: " + out_csv + " (" + frames + " rows)");
}

setBatchMode(false);
print("Done.");
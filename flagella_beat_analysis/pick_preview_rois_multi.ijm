// czi_pick_line_rois_on_previews_multi.ijm
// Interactively load preview TIFF stacks, draw one or more LINE ROIs, save ROI zip per video.
// Uses waitForUser so the user can scroll and draw while dialog is open.
//
// Input:
//   <INPUT_DIR>/PREVIEWS/*_preview.tif
//
// Output:
//   <INPUT_DIR>/ROIS/<basename>_roi.zip
//
// Notes:
// - Draw a straight line with the Line tool, or a segmented line with Polyline.
// - Add each selection to the ROI Manager (Ctrl+T) before clicking OK in the dialog.
// - You may add multiple ROIs per preview, e.g. one line per flagellum.
// - If you click OK with no ROI in the ROI Manager, that file is skipped.

inputDir = getDirectory("Choose folder (must contain PREVIEWS/)");
prevDir = inputDir + "PREVIEWS" + File.separator;
roiDir  = inputDir + "ROIS" + File.separator;

if (!File.isDirectory(prevDir)) exit("No PREVIEWS/ folder found.");
File.makeDirectory(roiDir);

list = getFileList(prevDir);

for (i = 0; i < list.length; i++) {
    name = list[i];
    nameLower = toLowerCase(name);
    if (!endsWith(nameLower, "_preview.tif") && !endsWith(nameLower, "_preview.tiff")) continue;

    fullPath = prevDir + name;

    base = name;
    base = replace(base, "_preview.tif", "");
    base = replace(base, "_preview.tiff", "");

    roiPath = roiDir + base + "_roi.zip";

    if (File.exists(roiPath)) {
        print("ROI exists, skipping: " + roiPath);
        continue;
    }

    open(fullPath);

    // Reset and show ROI Manager so user can add selections.
    roiManager("reset");
    roiManager("Show All");

    // Provide instructions in status bar and console.
    print("===> Draw one or more LINE ROIs for: " + base);
    showStatus("Draw one or more line ROIs for: " + base + ". Add each to ROI Manager (Ctrl+T). Click OK when ready.");

    // waitForUser allows interaction with the image while the dialog is open.
    // In this workflow, skipping is done by clicking OK without adding ROIs.
    waitForUser("Draw LINE ROI(s) for " + base,
        "Draw one or more LINE ROIs on this preview stack. Use the Line tool for straight lines, or Polyline for segmented lines.\n\n" +
        "You can scroll through the frames while drawing to check line suitability.\n\n" +
        "For multiple flagella, draw one line per flagellum and add each one to the ROI Manager (Ctrl+T or 'Add').\n\n" +
        "Click OK when finished. To skip this file, click OK without adding any ROIs.");

    n = roiManager("count");
    if (n == 0) {
        print("No ROI saved for: " + base + " (skipped)");
        close();
        continue;
    }

    // Deselect first so ROI Manager Save writes all ROIs in the manager to the zip.
    // With no item selected, ROI Manager saves the full set for this preview.
    roiManager("Deselect");
    roiManager("Save", roiPath);

    close();
    print("Saved " + n + " ROI(s): " + roiPath);
}

showMessage("Done", "ROI selection complete.");

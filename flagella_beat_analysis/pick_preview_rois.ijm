// czi_pick_line_rois_on_previews_wait.ijm
// Interactively load preview TIFF stacks, draw LINE ROI, save ROI zip per video.
// Uses waitForUser so the user can scroll and draw while dialog is open.
//
// Input:
//   <INPUT_DIR>/PREVIEWS/*_preview.tif
//
// Output:
//   <INPUT_DIR>/ROIS/<basename>_roi.zip
//
// Notes:
// - Draw a straight line with the Line tool (or segmented line with Polyline).
// - Add the selection to the ROI Manager (Ctrl+T) before clicking OK in the dialog.
// - If you click OK with no ROI in the ROI Manager, the file is skipped.

inputDir = getDirectory("Choose folder (must contain PREVIEWS/)");
prevDir = inputDir + "PREVIEWS" + File.separator;
roiDir  = inputDir + "ROIS" + File.separator;

if (!File.isDirectory(prevDir)) exit("No PREVIEWS/ folder found.");
File.makeDirectory(roiDir);

list = getFileList(prevDir);

for (i = 0; i < list.length; i++) {
    name = list[i];
    if (!endsWith(toLowerCase(name), "_preview.tif") && !endsWith(toLowerCase(name), "_preview.tiff")) continue;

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

    // Reset and show ROI Manager so user can add selection
    roiManager("reset");
    roiManager("Show All");

    // Provide instructions in status bar and console
    print("===> Draw LINE ROI for: " + base);
    showStatus("Draw LINE ROI for: " + base + ". Add it to ROI Manager (Ctrl+T). Click OK when ready.");

    // waitForUser allows you to interact with the image while dialog is open
    waitForUser("Draw LINE ROI for " + base,
        "Draw a LINE ROI (Line tool) or segmented line (Polyline) on this preview stack.\n\n" +
        "You can scroll through the frames while drawing to check the line suitability.\n\n" +
        "Add the selection to the ROI Manager (Ctrl+T or 'Add') and then click OK in this dialog to save.\n" +
        "Click Cancel to skip this file.");

    // After user presses OK (or Cancel), proceed
    n = roiManager("count");
    if (n == 0) {
        print("No ROI saved for: " + base);
        close();
        continue;
    }

    // Save the first ROI in the manager
    // Save only the first ROI for the single-ROI extraction workflow.
    roiManager("Select", 0);
    roiManager("Save", roiPath);

    close();
    print("Saved ROI: " + roiPath);
}

showMessage("Done", "ROI selection complete.");

// czi_make_previews_subsample_v4.ijm
// Batch-generate preview TIFF stacks from large .czi files
// Allows subsampling in time.
//
// User provides:
//   START_T         = first frame index (1-based)
//   INTERVAL_T      = step between frames (e.g. 100, 1000)
//   N_FRAMES_OUT    = total number of frames to sample
//
// Example:
//   START_T = 5000
//   INTERVAL_T = 100
//   N_FRAMES_OUT = 300
// → will extract frames: 5000, 5100, 5200, ... (300 frames total)
//
// Output:
//   <INPUT_DIR>/PREVIEWS/<basename>_preview.tif


// -------- Prompt user for parameters --------
Dialog.create("Preview Sampling Parameters");
Dialog.addNumber("Start frame (1-based T index):", 5000);
Dialog.addNumber("Frame interval (step size):", 100);
Dialog.addNumber("Number of frames to extract:", 300);
Dialog.show();

START_T = Dialog.getNumber();
INTERVAL_T = Dialog.getNumber();
N_FRAMES_OUT = Dialog.getNumber();

if (START_T < 1) exit("Start frame must be >= 1");
if (INTERVAL_T < 1) exit("Interval must be >= 1");
if (N_FRAMES_OUT < 1) exit("Number of frames must be >= 1");


// -------- Choose input directory --------
inputDir = getDirectory("Choose folder with .czi files");
prevDir = inputDir + "PREVIEWS" + File.separator;
File.makeDirectory(prevDir);

list = getFileList(inputDir);
setBatchMode(true);

for (i = 0; i < list.length; i++) {

    name = list[i];
    fullPath = inputDir + name;

    if (File.isDirectory(fullPath)) continue;
    if (!endsWith(toLowerCase(name), ".czi")) continue;

    base = replace(name, ".czi", "");
    outPath = prevDir + base + "_preview.tif";

    if (File.exists(outPath)) {
        print("Preview exists, skipping: " + outPath);
        continue;
    }

    print("Opening (virtual): " + name);

    options = "open=[" + fullPath + "] autoscale color_mode=Default " +
              "view=Hyperstack stack_order=XYCZT use_virtual_stack";
    run("Bio-Formats Importer", options);

    srcTitle = getTitle();

    getDimensions(w, h, c, z, t);

    if (t <= 1) {
        t = nSlices();
        isTimeAsSlices = true;
    } else {
        isTimeAsSlices = false;
    }

    // Determine how many frames are actually available
    maxPossible = floor((t - START_T) / INTERVAL_T) + 1;
    if (maxPossible < 1) {
        print("Start frame beyond movie length; skipping: " + name);
        selectWindow(srcTitle);
        close();
        continue;
    }

    nOut = N_FRAMES_OUT;
    if (nOut > maxPossible) nOut = maxPossible;

    // Keep the full frame dimensions so preview ROI coordinates map to the original movie.
    newImage("PREVIEW", "16-bit black", w, h, nOut);

    for (k = 0; k < nOut; k++) {

        srcIndex = START_T + k * INTERVAL_T;

        selectWindow(srcTitle);

        if (isTimeAsSlices) {
            setSlice(srcIndex);
        } else {
            Stack.setPosition(1, 1, srcIndex); // C=1, Z=1, T=srcIndex
        }

        run("Copy");

        selectWindow("PREVIEW");
        setSlice(k + 1);
        run("Paste");
    }

    selectWindow("PREVIEW");
    saveAs("Tiff", outPath);
    close();

    selectWindow(srcTitle);
    close();

    print("Saved preview: " + outPath);
}

setBatchMode(false);
showMessage("Done", "Subsampled preview generation complete.");

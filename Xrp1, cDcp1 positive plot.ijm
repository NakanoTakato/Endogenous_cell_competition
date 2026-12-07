// --- Settings ---
numPouchPoints = 24; 
saveDir = getDirectory("Choose a folder for the coordinate CSV file");
csvPath = saveDir + "all_samples_coords.csv";

run("Set Measurements...", "display x y redirect=None decimal=3");

if (!File.exists(csvPath)) {
    f = File.open(csvPath);
    print(f, "sample,type,x,y");
    File.close(f);
}

print("\\Clear");
print("--- Analysis started ---");

ids = getList("image.titles");

for (k = 0; k < ids.length; k++) {
    selectImage(ids[k]);
    imgName = getTitle(); 
    print("Processing: " + imgName);

    // 1. Check image orientation
    setTool("hand");
    waitForUser("Orientation Check", "Check the anterior-posterior and dorsal-ventral orientation of the image, then click OK.");
    Dialog.create("Flip Options");
    Dialog.addCheckbox("Flip Vertically", false);
    Dialog.addCheckbox("Flip Horizontally", false);
    Dialog.show();
    if (Dialog.getCheckbox()) run("Flip Vertically");
    if (Dialog.getCheckbox()) run("Flip Horizontally");

    // 2. Mark 24 landmarks along the wing pouch boundary on a single slice
    success = false;
    while (!success) {
        setTool("multipoint");
        run("Select None");
        run("Clear Results"); 
        waitForUser("Pouch Edge", "Select the slice where the wing pouch boundary is clearest. Mark " + numPouchPoints + " points along the boundary, then click OK.");
        run("Measure"); 
        if (nResults == numPouchPoints) {
            success = true;
        } else {
            showMessage("Error", numPouchPoints + " points are required. Please mark the landmarks again.");
        }
    }
    px = newArray(nResults); py = newArray(nResults);
    print("[" + imgName + "] type: pouch_edge");
    for (i = 0; i < nResults; i++) {
        px[i] = getResult("X", i);
        py[i] = getResult("Y", i);
        print(px[i] + ", " + py[i]);
    }

    // 3. Select the slice range for the maximum-intensity projection
    waitForUser("Z-Range", "Display the first slice to include in the projection, then click OK.");
    Stack.getPosition(dummyC, startS, dummyF);
    waitForUser("Z-Range", "Display the last slice to include in the projection, then click OK.");
    Stack.getPosition(dummyC, endS, dummyF);
    run("Z Project...", "start=" + startS + " stop=" + endS + " projection=[Max Intensity]");
    projName = getTitle();

    // 4. Mark Xrp1-positive cells on the projection (optional, disabled below)
    run("Clear Results");
    setTool("multipoint");
    run("Select None");
    waitForUser("Xrp1 Points", "Mark all Xrp1-positive cells, then click OK.");
    run("Measure");
    ax = newArray(nResults); ay = newArray(nResults);
    print("[" + imgName + "] type: Xrp1_pos");
    for (i = 0; i < nResults; i++) {
        ax[i] = getResult("X", i);
        ay[i] = getResult("Y", i);
        print(ax[i] + ", " + ay[i]);
    }

    // 5. Mark cDcp1-positive cells on the projection
    run("Clear Results");
    setTool("multipoint");
    run("Select None");
    waitForUser("cDcp1 Points", "Mark all cDcp1-positive cells, then click OK.");
    run("Measure");
    dx = newArray(nResults); dy = newArray(nResults);
    print("[" + imgName + "] type: cdcp1_pos");
    for (i = 0; i < nResults; i++) {
        dx[i] = getResult("X", i);
        dy[i] = getResult("Y", i);
        print(dx[i] + ", " + dy[i]);
    }

    // --- Append coordinates to the CSV file ---
    for (i = 0; i < px.length; i++) File.append(imgName + ",pouch_edge," + px[i] + "," + py[i], csvPath);
    for (j = 0; j < ax.length; j++) File.append(imgName + ",xrp1_pos," + ax[j] + "," + ay[j], csvPath);
    for (m = 0; m < dx.length; m++) File.append(imgName + ",cdcp1_pos," + dx[m] + "," + dy[m], csvPath);
    
    close(); // Close the projection
    if (isOpen(imgName)) { selectImage(imgName); close(); } 
    print("--- Done: " + imgName + " ---\n");
}
showMessage("Analysis complete.");

# CSF_GUI_v2

MATLAB GUI for reviewing 4D-flow CSF velocity data, segmenting local flow patches, and saving flow waveforms.

Run with:
```matlab
CSF_GUI_v2
```

Currently mainly tested on MacOS (Windows may handle .gz files differently, etc.) and on Sagittal, Cartesian-GRE 4D flow scans. 

vikner@wisc.edu 

## Input data

### CIMA / Philips

Load via the **Load CIMA** / **Load Philips** buttons. Select the `velocity-*/` folder itself — it must directly contain (no subfolders):

| File            | Contents                                   |
|-----------------|---------------------------------------------|
| `vx.nii(.gz)`   | LR (left-right) velocity                    |
| `vy.nii(.gz)`   | AP (anterior-posterior) velocity             |
| `vz.nii(.gz)`   | SI (superior-inferior) velocity              |
| `MAG.nii(.gz)`  | 4D flow magnitude                            |
| `T2.nii(.gz)`   | T2-weighted scan, used to support CSF segmentation |

`.nii` is used in preference to `.nii.gz` if both are present. T2 is resampled onto the velocity grid at load time (header-based, no coregistration).

### GE

TBD. Currently runs on a mix of local/server data. 

Note: the **Load Mode** button (Masked/Full/None) currently only applies to GE data.

## Flow direction

The **ArrowDir** button cycles through three modes for determining local CSF flow direction:

- **PCA-NoLR** (default) — PCA on the clicked voxel's vy/vz velocity only (excludes the left-right component).
- **PCA-Full** — PCA on the clicked voxel's vx/vy/vz velocity.
- **Manual** — direction set explicitly via the X/Y/Z fields in the top right of the window.

The **WF-Vis** button determines what's plotted alongside the arrow: **Flow only** shows just the through-plane flow waveform, while **Flow + PCA** also plots the voxel- and volume-based PCA waveforms.

## Segmentation volume (SegVol)

The **SegVol** button cycles the volume used for local segmentation thresholding:

- **T2 x VSTD** (default) — narrow, fast-flowing ROIs (e.g. cerebral aqueduct).
- **T2** — larger ROIs.
- **VSTD** — velocity standard deviation only, no T2 involved.
- **VSTD/MAG**

T2 or T2 x VSTD are usually preferred, depending on whether a larger ROI or a narrow fast-flow ROI is wanted.

## Shape and Local CS

Two more buttons further constrain the local segmentation patch:

- **Shape** — constrains the segmented patch's shape: **Circular**, **Rectangular**, or **Any** (no shape constraint).
- **Local CS** — when thresholding produces multiple disconnected local segments, chooses which to keep: **Full** (all included), **Largest** (largest segment only), or **Central** (most central segment only).

## Pre-processing

Before loading data into the tool, it is preferred to have already performed:

- Background (BG) phase correction
- Anti-aliasing
- Bias-correction of the 4D flow magnitude (for better coreg T2 to Mag) 
- Co-registration of T2 to the 4D flow magnitude

If this hasn't been done beforehand, registration can also be performed inside the tool after loading, using the **AutoReg-3D** and **ManuReg-3D** buttons. **Restore T2-w** resets the T2-weighted volumes back to their state immediately after loading, undoing any AutoReg-3D/ManuReg-3D adjustments.

## Closing the tool

Use the **Close GUI** button rather than the window's own close control. Close GUI stops the playback timer and deletes listeners/figure to release memory; closing the window directly skips that cleanup and can leave memory allocated.

**Reset GUI** is unrelated to this — it just resets the window back to its initial size/position.

## Right-side controls

- **Slice slider** (far right, vertical) — selects the currently displayed/clickable axial slice.
- **SegWidth / Threshold / VelScale / ClipVal / Dilate / EdgeMask** dropdowns — control local segmentation of the clicked patch.
- **Set X/Y/Z** (top right) — manual flow-direction vector, used when ArrowDir is set to Manual.

## Saving (bottom-right buttons)

Six buttons, one per anatomical location (3rd Vent, Upper/Lower Aqueduct, 4th Vent, C2/C3 Spinal Canal), each save the current click's waveforms, local ROI segmentation, and velocity data to a `.mat` file under the loaded folder's `processed/<OUTFOLDER>` subfolder.

The tool does currently not compute many flow metrics itself — saved waveforms are expected to be loaded and analyzed in separate scripts.

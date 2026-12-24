# Cropopticon

Cropopticon is a Julia package for interactively labelling agricultural field segments. It overlays segmentation results on satellite and aerial imagery, and lets you mark, merge, and export field boundaries with a point-and-click UI.

---

## Requirements

- [Julia 1.11 or later](https://julialang.org/downloads/)

---

## Installation

1. **Install Julia.**  
   Download and install the latest stable release from [julialang.org/downloads](https://julialang.org/downloads/).

2. **Clone or open the project.**  
   ```bash
   git clone <repo-url>
   cd Cropopticon
   ```

3. **Install dependencies.**  
   Start Julia with the project environment and instantiate all packages:
   ```bash
   julia --project=.
   ```
   Then in the Julia REPL:
   ```julia
   ] instantiate
   ```
   Press `Backspace` to exit package mode when done.

---

## Usage

Start a Julia REPL with the project environment:

```bash
julia --project=.
```

Import the package and run the labelling tool:

```julia
using Cropopticon
import Rasters
Rasters.checkmem!(false)  # skip Rasters' free-memory check, which can be overly cautious on low-RAM machines
fig = Cropopticon.run_labelling("config.yaml")
display(fig)
```

`run_labelling` reads all paths and settings from the YAML config file, loads the imagery and segments for the specified sample, and opens an interactive labelling window. Set `sample_id` to `random` to automatically pick an unlabelled sample from `segment_dir` (one that has no corresponding file yet in `dst_dir`).

Once the window is open, use the **Next** button to save the current sample and load the next unlabelled one in the same window, so there is no need to call `run_labelling` again for each image.

> **Note:** Julia does not reload a package's code in an already-running session. After editing the source, restart Julia (or use [Revise.jl](https://github.com/timholy/Revise.jl)) to pick up the changes.

---

## Configuration

All settings are stored in a YAML file. See [`config.yaml`](config.yaml) for a full example.

```yaml
figsize: 800
naip_dir: /path/to/naip
cdl_dir: /path/to/cdl
ae_dir: /path/to/alpha_earth
segment_dir: /path/to/sam_segments
dst_dir: /path/to/output
sample_id: california_2018_tile_005_patch_238
```

| Key | Type | Description |
|-----|------|-------------|
| `figsize` | Integer | Width and height (in pixels) of each image panel in the figure. |
| `naip_dir` | String | Directory containing NAIP GeoTIFF files. Each file must be named `<sample_id>.tif`. |
| `cdl_dir` | String | Directory containing USDA Cropland Data Layer (CDL) GeoTIFF files. Each file must be named `<sample_id>.tif`. |
| `ae_dir` | String | Directory containing AlphaEarth GeoTIFF files. Each file must be named `<sample_id>.tif`. |
| `segment_dir` | String | Directory containing SAM segmentation GeoTIFFs. Each file must be named `<sample_id>.tif`. |
| `dst_dir` | String | Directory where the output labelled raster will be written. The output file is named `<sample_id>.tif`. |
| `sample_id` | String | Identifier of the sample to label, or `random` to pick an unlabelled sample automatically. |

Only `.tif` files are considered when picking samples, so sidecar files such as `.tif.aux.xml` or `.DS_Store` are ignored.

---

## Labelling UI

The window displays the NAIP image alongside the Cropland Data Layer (CDL) and AlphaEarth panels, with coloured polygon overlays for each segment drawn on top of the NAIP image.

### Mouse and Keyboard Controls

| Action | Effect |
|--------|--------|
| **Left click** on a segment | Toggle the segment as a field. Field segments are highlighted in red. |
| **Shift + Left click** on a segment | Toggle the segment for merging. Merge-selected segments are highlighted in blue. |
| **Ctrl + Left click** | Add a point to the line/polygon currently being drawn. |
| **Ctrl + Right click** | Close the points already placed into a polygon (used by **Fill** and **Erase**). Requires at least three points. The cursor position is not added as an extra vertex. |
| **Hold Space + move mouse** | Pan the image. No click is needed. |
| **Scroll wheel** | Zoom in and out. |

All image panels are linked — panning or zooming one panel moves all others simultaneously.

Left clicks are ignored while Space is held, so panning never toggles a segment.

### Live Polygon Preview

Once you have placed a point with Ctrl + Left click, a yellow preview follows the cursor:

- a solid yellow line from the last placed point to the cursor,
- a dashed yellow line from the cursor back to the first point, and
- from the second point onward, a translucent yellow fill showing the area the polygon would cover if it were closed at the cursor.

The preview is display-only. It does not change the labels, the undo history, or the saved output, and it clears when you close the polygon or press **Split**. As the preview treats the cursor as a candidate vertex, the final polygon (built only from the placed points) may differ slightly from the preview on its last edge.

### Buttons

| Button | Description |
|--------|-------------|
| **Show/Hide** | Toggle the visibility of all polygon overlays. |
| **Merge** | Merge all blue-highlighted segments into a single region. The merged segments are morphologically closed to fill small gaps between them. |
| **Split** | Split segments along the line currently drawn with Ctrl+Left click. |
| **Fill** | Add the drawn polygon to the segment it overlaps most, and cut it out of any other overlapping segments. Requires a closed polygon (Ctrl+Right click). |
| **Erase** | Cut the drawn polygon out of any overlapping segments. Requires a closed polygon (Ctrl+Right click). |
| **Undo** | Revert the last merge, split, fill, or erase operation. |
| **Save** | Write the current field labels to `<dst_dir>/<sample_id>.tif`. If no segments are marked as field, an all-zero raster is written so the sample still counts as labelled. |
| **Next** | Save the current sample (exactly as **Save** does), then load a random unlabelled sample into the same window. If saving fails, an error is logged and the current sample stays open. If no unlabelled samples remain, a message is logged and the current sample stays open. |

### Workflow

1. Hold Space and move the mouse to pan, and scroll to zoom, while exploring the image.
2. Left-click segments that correspond to agricultural fields to mark them red.
3. If two adjacent segments belong to the same field, Shift+click each one to highlight them blue, then press **Merge**.
4. Use Ctrl+Left click to place points and watch the yellow preview. Use **Split** on a line, or Ctrl+Right click to close a polygon of at least three points and then **Fill** or **Erase** to adjust segment boundaries.
5. Use **Undo** to revert an edit if needed.
6. Press **Save** when labelling is complete, or press **Next** to save and move straight on to the next sample. The output raster is written to `dst_dir`.
# TSR & TIL analysis with circular ROIs (QuPath script)

`TSR_TIL_CircularROI_Analysis.groovy` is a single QuPath script. It measures the tumour-stroma ratio (TSR) and tumour-infiltrating lymphocyte (TIL) metrics in fixed-size circular regions of interest (ROIs) on H&E whole-slide images. It can also draw the circles, with colour-coded TILs, for figures.

- Repository: https://github.com/kbsmc-path/TSR-TIL-CircularROI-QuPath
- Version 1.1.0
- Requires QuPath v0.6.0 or later
- Tested on QuPath v0.6.0.

## Contents

- [Overview](#overview)
- [Requirements](#requirements)
- [Input annotations and cell objects](#input-annotations-and-cell-objects)
- [How to run](#how-to-run)
- [Settings](#settings)
- [Eligibility rules](#eligibility-rules)
- [Metric definitions](#metric-definitions)
- [Output columns](#output-columns)
- [Figure display](#figure-display)
- [Known behaviours and limitations](#known-behaviours-and-limitations)
- [How to cite](#how-to-cite)
- [References](#references)
- [License](#license)

## Overview

Needle-biopsy cores are narrow, so a whole-slide TSR estimate can mix tumour and non-tumour regions. The script uses small circular ROIs instead, with a diameter you choose to fit the core width (for example 0.5, 0.8 or 1.0 mm):

1. Circles of one diameter are placed on a square grid across each tissue annotation. The grid step is diameter × (1 − overlap ratio).
2. A circle is kept only if it meets the tissue, tumour, exclusion and peripheral-tumour rules ([Eligibility rules](#eligibility-rules)).
3. For every eligible circle, the script computes the TSR, five cell-count TIL metrics (eTILs, etTILs, esTILs, eaTILs, easTILs) and the stromal TIL area fraction ([Metric definitions](#metric-definitions)).
4. It writes per-image summaries (MAX, MEAN, MIN, MEDIAN and SD over eligible circles) to a TSV file, and per-circle values to a CSV file.
5. It marks the circle with the highest TSR (`TSR_MAX`) and the circle with the highest easTILs (`easTIL_MAX`) in the image.

The script does not detect tissue, tumour or cells. It uses annotations and classified cell objects that are already in the image.

## Requirements

- QuPath v0.6.0 or later.
- A QuPath project. Output files are written inside the project directory.
- For each image:
  - region annotations (tissue, tumour and excluded regions)
  - classified cell objects
  - the pixel size (µm per pixel) set in the image metadata

## Input annotations and cell objects

All class names are variables in the `PARAMETERS CONFIGURATION` section. Change them there to match your project.

| Role | Variable | Default | Object type |
|---|---|---|---|
| Tissue | `TISSUE_CLASS_NAME` | `Tissue` | area annotation (≥ 10,000 px²) |
| Tumour | `TUMOR_CLASS_NAME` | `Tumor_HR` | area annotation. **Use one annotation per image** ([Known behaviours](#known-behaviours-and-limitations)) |
| Excluded regions | `EXCLUDE_CLASSES` | `["BG", "Necrosis"]` | area annotations, subtracted from the stroma |
| Background / necrosis (separate limits) | `BG_CLASS_NAME`, `NECROSIS_CLASS_NAME` | `BG`, `Necrosis` | the same annotations, named one by one |
| TILs | `IMMUNE_CELL_CLASS` | `lymphocyte,plasma-cell` | cell objects |
| Tumour cells | `TUMOR_CELL_CLASS` | `epithelial-cell` | cell objects |
| Stromal cells | `STROMA_CELL_CLASS` | `connective-tissue-cell` | cell objects |
| Other cells | `OTHER_CELL_CLASS` | `neutrophil,eosinophil,mitosis` | cell objects |

- Cell objects can be detections, point annotations, or both (`CELL_OBJECT_TYPE`). The default cell class names are those of the HoVer-NeXt breast model (Baumann et al. 2024).
- Cell classes are matched by **case-insensitive substring**. For example, `plasma-cell` also matches a class called `Plasma-cell (manual)`. The order is TIL, tumour cell, stromal cell, other. Cells with any other class are not counted.
- A cell belongs to a circle if its centroid lies inside the circle. A detection whose shape crosses the circle edge is also included.

## How to run

The run mode is chosen with `RUN_MODE`, in the `RUN MODE AND FIGURE DISPLAY SETTINGS` block that follows the parameters.

| `RUN_MODE` | What it does |
|---|---|
| `"ANALYSIS"` (default) | Runs the analysis on the current image. Writes the TSV and per-ROI CSV, and adds the `TSR_MAX` and `easTIL_MAX` annotations. Use this with *Run for Project* for many images. |
| `"ANALYSIS_AND_DISPLAY"` | Runs the analysis, then draws the figure display on the current image. |
| `"DISPLAY"` | Draws the figure display without re-running the analysis. It uses circles already in the image: `TSR_MAX` / `easTIL_MAX` from an earlier run, the selected annotation, or the circle centred on `DISPLAY_CENTER`. |
| `"CLEAR"` | Removes all display objects (classes starting with `FIG_`) and shows the hidden classes again. |

Steps:

1. Open the project, then open the script in *Automate → Script editor*.
2. Check the class names and settings.
3. Run the analysis:
   - For one image: open the image, then *Run*.
   - For many images: *Run → Run for Project*.
4. Each run uses one circle diameter. To analyse several diameters, run the script once per `CIRCLE_DIAMETER_MM`, with a different `EXPORT_FOLDER` for each.
   - The script has no option to run several diameters in one pass.
   - In `"Annotation"` output mode, a new run replaces the `TSR_MAX` / `easTIL_MAX` annotations of the previous run.
5. Save the image data only if you want to keep these annotations.
   - The analysis adds them to the hierarchy.
   - The display does not save anything. After using it, close the image without saving, or run `CLEAR`.

The script can also be run from the command line with the QuPath `script` command. Arguments can override the mode and some display settings; see the comment above the `args` block in the script.

## Settings

Defaults are the settings used in the accompanying study.

| Variable | Default | Meaning |
|---|---|---|
| `CIRCLE_DIAMETER_MM` | 0.8 | Circle diameter (mm). Circle area 0.503 mm² at 0.8 mm. |
| `OVERLAP_RATIO` | 0.9 | Overlap between neighbouring circles. Grid step = diameter × (1 − overlap), i.e. 80 µm at 0.8 mm. |
| `MIN_TISSUE_PERCENTAGE` | 90 | Minimum tissue area, % of the circle. |
| `MIN_TUMOR_PERCENTAGE` | 5 | Minimum tumour area, % of the tissue area in the circle. Also used in the 4-side check. |
| `MIN_TUMOR_AREA_UM2` | 500 | Minimum tumour area (µm²) in each of the four peripheral sub-circles. |
| `USE_ADVANCED_DETECTION`, `USE_METHOD1` | true | 4-side peripheral tumour check ([Eligibility rules](#eligibility-rules)). |
| `PERIPHERAL_DISTANCE_RATIO`, `ELLIPSE_RADIUS_RATIO` | 0.65, 0.35 | Position and radius of the four peripheral sub-circles, as fractions of the circle radius R. |
| `MAX_EXCLUDE_PERCENTAGE` | 10 | Maximum excluded area (BG + necrosis), % of the tissue area in the circle. ≤ 0 disables the limit. |
| `MAX_BG_PERCENTAGE`, `MAX_NECROSIS_PERCENTAGE` | −1 | Optional separate limits. < 0 means not used. |
| `AVERAGE_TIL_DIAMETER_MICRONS` | 6 | Assumed TIL diameter (µm), used only for the `TIL_area_mm2` / `TIL_Area_mm2_*` columns (π(d/2)²). |
| `EFFECTIVE_TIL_AREA_UM2` | 28.27 | Area per TIL (µm²; π·3², a 6 µm disc) for easTILs and the TIL area fractions. |
| `MIN_STROMA_FRACTION_FOR_TIL_AREA` | 0.10 | Stroma-area floor for easTILs and the TIL area fractions, as a fraction of the circle area. |
| `OUTPUT_METHOD` | `"Annotation"` | `"Annotation"` adds the `TSR_MAX` and `easTIL_MAX` circles. `"Detection"` adds all eligible circles as detections of class `TSR`, with measurements, for QuPath measurement maps. |
| `CELL_OBJECT_TYPE` | `"Both"` | `"Detection"`, `"PointAnnotation"` or `"Both"`. |
| `EXPORT_FOLDER` | `Results_TSR_TIL` | Output folder inside the project directory. |
| `TIL_ANALYSIS_MODE` | `"All"` | Written to the TSV only; it does not change the calculation. |

The remaining parameters cover tissue detection, performance and debugging. They are described in the script comments.

## Eligibility rules

They are applied in this order. All areas are areas of overlap with the circle.

1. **Early rejection.** The circle must intersect a tissue annotation and a tumour annotation.
2. **Tissue.** The tissue area must be at least `MIN_TISSUE_PERCENTAGE` (90%) of the circle area.
3. **Tumour.** The tumour area must be at least `MIN_TUMOR_PERCENTAGE` (5%) of the tissue area in the circle.
4. **Excluded regions.** The BG + necrosis area must be at most `MAX_EXCLUDE_PERCENTAGE` (10%) of the tissue area in the circle. If `MAX_BG_PERCENTAGE` or `MAX_NECROSIS_PERCENTAGE` is ≥ 0, that limit is also applied.
5. **Tumour on four sides.** Four sub-circles of radius 0.35 R are placed at 0.65 R to the right, left, top and bottom of the centre.
   - Each sub-circle reaches the circle edge.
   - Each must contain at least `MIN_TUMOR_AREA_UM2` (500 µm²) of tumour, and the tumour must cover at least `MIN_TUMOR_PERCENTAGE` (5%) of the sub-circle area.
   - With the default settings, the 5% rule is the binding one: 5% of a sub-circle is larger than 500 µm² for diameters of 0.5 mm and above.
6. **Stroma.** The stroma area (below) must not be negative.

## Metric definitions

Sources:

- **TSR**: source Carvalho et al. 2025 [3].
- **Cell-count TIL metrics** (eTILs, etTILs, esTILs, eaTILs, easTILs): source Bai et al. 2021 [4].
- **Stromal TIL area fraction**: defined in this study.

All definitions below describe the metrics **as implemented here**. Differences from the source articles are listed after the table. Where this README does not state what an article defines, it has not been checked here.

Notation, per circle:

- **N_TIL**: TIL cells (lymphocytes and plasma cells) in the circle.
- **N_T, N_S, N_O**: tumour cells, stromal cells and other cells in the circle.
- **N_all** = N_TIL + N_T + N_S + N_O.
- **Areas**, taken inside the circle:
  - *tissue* = sum over tissue annotations
  - *tumour* = the tumour annotation with the largest overlap
  - *excluded* = sum over BG and necrosis annotations
- **Stroma area** = tissue − tumour − excluded.
- **Region area A** = tissue − excluded. This is the TSR denominator and the "tumour region area analysed" of eaTILs.
- **a** = area per TIL, `EFFECTIVE_TIL_AREA_UM2` = 28.27 µm² (a 6 µm disc).

| Metric | Formula | Numerator | Denominator | Unit | Script variable (per ROI / TSV) |
|---|---|---|---|---|---|
| **TSR** (tumour-stroma ratio) | stroma area / A | stroma area | region area A | ratio 0–1; higher = more stroma | `TSR` / `TSR_*` |
| **eTILs** | 100 × N_TIL / (N_T + N_TIL) | all TILs in the circle | tumour cells + TILs | % | `eTILs_percent` / `eTILs_Percent_*` |
| **etTILs** | 100 × N_TIL / N_all | all TILs | all cells | % | `etTILs_percent` / `etTILs_Percent_*` |
| **esTILs** | 100 × N_TIL / (N_all − N_T) | all TILs | all cells except tumour cells | % | `esTILs_percent` / `esTILs_Percent_*` |
| **eaTILs** | N_TIL / A (mm²) | all TILs | region area A | cells/mm² | `eaTILs_per_mm2` / `eaTILs_per_mm2_*` |
| **easTILs** | 100 × N_TIL × a / stroma area (µm²) | TIL area (all TILs × a) | stroma area | % (can exceed 100) | `easTILs_percent` / `easTILs_Percent_*` |
| **Stromal TIL area fraction** | 100 × N_sTIL × a / stroma area (µm²) | stromal TILs × `EFFECTIVE_TIL_AREA_UM2` | stroma area | % (0–100 in practice) | `sTIL_area_fraction_percent` / `sTIL_AreaFrac_Percent_*` |
| All-TIL area fraction | same value as easTILs | | | % | `TIL_area_fraction_all_percent` / `TIL_AreaFrac_All_Percent_*` |
| TIL area | N_TIL × π(`AVERAGE_TIL_DIAMETER_MICRONS`/2)² | | | mm² | `TIL_area_mm2` / `TIL_Area_mm2_*` |
| Region area | A | | | mm² | `Region_area_mm2` (per ROI only) |

Notes:

- All five TIL metrics include intratumoral TILs, as in the article. There is no distance-from-boundary rule.
- **easTILs** is TIL area over stroma area, as in the article, with two differences in how the areas are obtained (see the list below the notes). It has the same NA rule and the same value as the all-TIL area fraction (`TIL_area_fraction_all_percent`), which is kept as a column.
  - Its numerator includes intratumoral TILs but its denominator is the stroma area only, so easTILs is highest in circles with little stroma and can exceed 100%.
  - `a` enters only the numerator: changing `EFFECTIVE_TIL_AREA_UM2` multiplies every easTILs value by the same factor (a / 28.27 µm²) and does not change which circles are NA or how circles rank.
- **Stromal TILs** (N_sTIL) are TILs whose centroid lies inside a tissue annotation and outside every tumour, BG and necrosis annotation.
- If the stroma area is below `MIN_STROMA_FRACTION_FOR_TIL_AREA` × circle area, easTILs and both TIL area fractions are NA.
  - The circle stays eligible for the TSR and the other metrics.
  - Summary statistics of the area fractions use the non-NA circles only; their number is `TIL_AreaFrac_n_ROIs`.
- If the denominator of eTILs, etTILs, esTILs or eaTILs is 0 or below, that metric is NA for the circle. For example, a circle with no cells has eTILs, etTILs and esTILs = NA, eaTILs = 0, and easTILs = 0 (NA if the stroma area is below the floor).
- **Per-image summaries** are MAX, MEAN, MIN, MEDIAN and SD over the eligible circles with a value (NA left out). The SD is the population SD (divided by n). The number of circles used for each of the five TIL metrics is in `<metric>_n_ROIs`.
- `Stroma_area_mm2` is the stroma annotation area (tissue − tumour − excluded). It is the numerator of the TSR and the denominator of easTILs and the TIL area fractions.

As implemented here (these choices belong to this script):

- All metrics are computed per circular ROI on a grid, and images are summarised over the eligible circles. The article computes its variables over the whole tumour region analysed.
- TILs are the cells of `IMMUNE_CELL_CLASS`, i.e. lymphocytes and plasma cells by default.
- easTILs differs from the article in three ways:
  1. **TIL area.** Cells are points here, so the TIL area is N_TIL × a, with a = 28.27 µm² (a 6 µm disc). The article used the areas of the detected cells.
  2. **Stroma area.** The article obtained it by subtracting the summed tumour cell area from the region area. Here it is the stroma annotation area (region area minus the tumour annotation), the same area as in the TSR.
  3. **Extent.** It is computed in each circle, not over the whole tumour region.
- The other four metrics use the article's formulas, computed per circle.
- Tumour, stroma, background and necrosis come from region annotations. Cells come from a separate cell classifier (by default, HoVer-NeXt class names).
- The TSR is reported as a ratio from 0 to 1, where a higher value means more stroma.

## Output columns

### Per-image TSV

File: `<project>/<EXPORT_FOLDER>/<image>_<Annotation|Detection>_<yyyyMMdd_HHmmss>_TSR_TIL_results.tsv`. There is one row per image.

| Columns | Content |
|---|---|
| `Image_Name`, `ROI_Count`, `Analysis_Mode` | Image name, number of eligible circles, analysis mode label |
| `TSR_MAX`, `TSR_MEAN`, `TSR_MIN`, `TSR_MEDIAN`, `TSR_SD` | TSR summary |
| `Tissue_Percent_MEAN`, `Tumor_Percent_MEAN`, `Exclude_Percent_MEAN`, `Exclude_Percent_MAX` | Area percentages |
| `TIL_Count_*`, `Tumor_Cell_Count_MEAN`, `Stroma_Cell_Count_MEAN`, `Other_Cell_Count_MEAN` | Cell counts |
| `eTILs_Percent_*`, `etTILs_Percent_*`, `esTILs_Percent_*`, `eaTILs_per_mm2_*`, `easTILs_Percent_*` | TIL metric summaries. `*` = MAX, MEAN, MIN, MEDIAN, SD, over the circles with a value. |
| `eTILs_n_ROIs`, `etTILs_n_ROIs`, `esTILs_n_ROIs`, `eaTILs_n_ROIs`, `easTILs_n_ROIs` | Number of circles with a value (not NA) for each metric; each column follows the metric's SD column |
| `TIL_Area_mm2_*`, `Stroma_Area_mm2_*` | Area summaries (TIL area from `AVERAGE_TIL_DIAMETER_MICRONS`; stroma annotation area) |
| `Valid_ROIs` … `Processing_Time_s` | Parameters used, and the processing time |
| `BG_Percent_MEAN`, `BG_Percent_MAX`, `Necrosis_Percent_MEAN`, `Necrosis_Percent_MAX` | BG and necrosis percentages |
| `sTIL_Count_*`, `sTIL_AreaFrac_Percent_*`, `TIL_AreaFrac_All_Percent_*`, `TIL_AreaFrac_n_ROIs` | Stromal TIL counts and area fractions (`TIL_AreaFrac_All_Percent_*` = `easTILs_Percent_*`, rounded to 4 instead of 2 decimals) |
| `Max_BG_Percent`, `Max_Necrosis_Percent`, `Effective_TIL_Area_um2`, `Min_Stroma_Fraction_TIL_Area`, `Script_Version` | Parameters and script version |

Rounding:

- TSR: 4 decimals
- percentages and densities: 2 decimals
- area fractions: 4 decimals
- areas in mm²: 6 decimals

If an image has no eligible circle, the statistic columns (including `<metric>_n_ROIs`) are `NA`. A statistic is also `NA` when no circle has a value for that metric.

### Per-ROI CSV

File: `<project>/<EXPORT_FOLDER>_perROI/<image>_perROI.csv`. There is one row per eligible circle, sorted by y and then x.

| Columns | Content |
|---|---|
| `Image_Name`, `ROI_index` | Image name and circle number |
| `Circle_Diameter_mm` … `Min_Stroma_Fraction_TIL_Area` | Parameters used |
| `pixel_um`, `center_x_px`, `center_y_px`, `circle_area_px` | Geometry, in full-resolution pixels |
| `tissue_area_px`, `tumor_area_px`, `excluded_area_px`, `stroma_area_px` | Areas (px²) |
| `tissue_pct`, `tumor_pct`, `exclude_pct`, `bg_pct`, `necrosis_pct`, `TSR` | Percentages and TSR |
| `TILs_count`, `Tumor_count`, `Stroma_count`, `Other_count`, `Total_count` | Cell counts |
| `TILs_inTumor_count` | TILs inside the tumour annotation (informative only) |
| `eTILs_percent`, `etTILs_percent`, `esTILs_percent`, `eaTILs_per_mm2`, `easTILs_percent` | TIL metrics (empty = NA) |
| `TIL_area_mm2`, `Stroma_area_mm2`, `Region_area_mm2` | TIL area, stroma annotation area and region area A (mm²) |
| `sTILs_count`, `sTIL_area_fraction_percent`, `TIL_area_fraction_all_percent`, `TIL_area_fraction_eligible` | Stromal TILs and area fractions (empty = NA) |

### Annotations

In `"Annotation"` mode the script adds:

- `TSR_MAX`: the eligible circle with the highest TSR
- `easTIL_MAX`: the eligible circle with the highest easTILs (circles with easTILs = NA are not candidates), if it is a different circle

There is one of each per tissue annotation, and each carries its measurements. Earlier result annotations of these classes (and `TSR`, `PASS`, `FAIL_ADVANCED`) are removed first.

## Figure display

In the display modes, the script recomputes the values of the target circle(s) with the same functions and area rules as the analysis. It then draws locked annotations whose class names start with `FIG_`. Existing objects are only read.

- **Target** (`DISPLAY_TARGET`): `MAX_BOTH`, `TSR_MAX`, `easTIL_MAX`, `SELECTED` or `CENTER` (with `DISPLAY_CENTER = [x_px, y_px]`).
- **View** (`METRIC_VIEW`): `ALL`, `eTILs`, `etTILs`, `esTILs`, `eaTILs`, `easTILs` or `sTIL_AreaFrac`. Run once per view.
- **Label:** a label above each circle shows its key values, which are inside-circle values.
  - In the `ALL` view, the label is the circle name followed by the metrics listed in `FIG_LABEL_METRICS`, for example `easTIL_MAX | TSR 0.57 | eTILs 67.5% | easTILs 8.4% | stromal TIL area 6.7%`.
    - Allowed entries: `TSR`, `eTILs`, `etTILs`, `esTILs`, `eaTILs`, `easTILs`, `sTIL_AreaFrac` (shown as "stromal TIL area"). `[]` shows the name only. A missing value is shown as `NA`.
    - Default: `["TSR", "eTILs", "easTILs", "sTIL_AreaFrac"]`. Percentages have `FIG_LABEL_DECIMALS` (1) decimals, the TSR 2 and eaTILs 0.
    - The label is one line (QuPath draws object names on one line). If it is too long for the picture, list fewer metrics or set `FIG_LABEL_FONT_SIZE`.
  - In a metric view, the label reads "metric = value (numerator / denominator)".
  - Labels show only the circle type, the metric names and the values.
- In the viewer, the original cell, region and result classes are hidden while the display is shown (`FIG_HIDE_ORIGINALS`). This is a viewer setting only; `CLEAR` shows them again.

Colour legend, `ALL` view (all colours can be changed as hex values in `FIG_COLORS`):

| Item | Colour | Class |
|---|---|---|
| Intratumoral lymphocyte | blue `#1060FF` | `FIG_L_tumor` |
| Intratumoral plasma cell | purple `#9B1FE8` | `FIG_P_tumor` |
| Stromal lymphocyte | red `#E3101B` | `FIG_L_stroma` |
| Stromal plasma cell | vermilion `#FF8000` | `FIG_P_stroma` |
| TIL in BG / necrosis / outside tissue (`STROMA_AREA` rule only) | grey `#9C9C9C` | `FIG_TIL_excluded` |
| Tumour annotation outline | black `#191919` (`FIG_TUMOR_OUTLINE_COLOR`) | `FIG_tumor_outline` |
| BG annotation outline | grey `#9C9C9C` | `FIG_BG_outline` |
| Necrosis annotation outline | dark grey `#666666` | `FIG_necrosis_outline` |
| Circles | magenta `#C2185B` (circles are told apart by their labels) | `FIG_circle_*` |
| Optional scale bar | black `#191919` | `FIG_scalebar` |

Display options:

- **Lymphocyte vs plasma cell** (`FIG_PLASMA_CLASS_KEY`): TIL classes whose name contains `plasma` are drawn as plasma cells; all other TILs are drawn as lymphocytes.
- **Stromal vs intratumoral rule** (`FIG_STROMAL_RULE`):
  - `TUMOR_ANNOTATION` (default): a TIL inside the circle's tumour annotation is intratumoral; any other TIL is stromal, including TILs in BG or necrosis.
  - `STROMA_AREA` is the stromal TIL area fraction rule. TILs in BG, in necrosis or outside the tissue are shown in grey.
- **Alternative colours:** a commented-out line in `FIG_COLORS` (stromal plasma cell yellow, intratumoral plasma cell cyan) makes plasma cells easier to tell apart at low magnification.
- **White rings** (`FIG_POINT_HALO_UM`): white rings around TIL points. 0 = off, for low-magnification pictures; 5 µm is recommended for zoomed pictures.
- **TILs outside the circle** (`FIG_SHOW_OUTSIDE`, `ALL` view only): draws them with the same colour rule. This is display only: labels and values stay inside-circle values. Scope (`FIG_OUTSIDE_SCOPE`):
  - `RADIUS`: within `FIG_OUTSIDE_RADIUS_D` diameters of the centre
  - `VIEW`: the area shown in the viewer
  - `IMAGE`: the whole image
- **Metric views:** gold = numerator, aqua = denominator. The numerator of the five TIL metrics is every TIL in the circle.
  - `eTILs`: aqua = tumour cells (the denominator is tumour cells + TILs).
  - `etTILs`: aqua = tumour, stromal and other cells (the denominator is all cells, TILs included).
  - `esTILs`: aqua = stromal and other cells (the denominator is all cells except tumour cells, TILs included).
  - `eaTILs`: the region area A is filled aqua.
  - `easTILs`: all TILs are drawn as discs of area `EFFECTIVE_TIL_AREA_UM2`; the stroma area is filled aqua.
  - `sTIL_AreaFrac`: stromal TILs as discs of area `EFFECTIVE_TIL_AREA_UM2`, the stroma area filled aqua, other TILs light grey.
- **Scale bar** (`FIG_SCALEBAR_UM`, default 0 = off): the display draws no scale bar by default; use the scale bar of the QuPath viewer (*View → Show scalebar*). A value above 0 draws a line of that length (µm) under each circle, labelled with its length. The circle diameter itself is also a scale.
- **Viewer settings** (`FIG_POINT_RADIUS`, `FIG_LINE_THICKNESS`, `FIG_LABEL_FONT_SIZE`, 0 = unchanged): these change QuPath preferences (point radius, annotation line thickness, font size of object names). The previous values are restored by `CLEAR`.

Settings used for the figure of the accompanying article (all other settings at their defaults):

| Setting | Value |
|---|---|
| `RUN_MODE` | `"ANALYSIS_AND_DISPLAY"` for the first run on an image. `"DISPLAY"` works only when the image already holds the `TSR_MAX` / `easTIL_MAX` annotations of an earlier analysis. |
| `DISPLAY_TARGET` | `"MAX_BOTH"` |
| `METRIC_VIEW` | `"ALL"` |
| `FIG_LABEL_METRICS` | `["TSR", "eTILs", "easTILs", "sTIL_AreaFrac"]` |
| `FIG_SCALEBAR_UM` | 100 for the high-power panels (the default is 0 = off); the low-power panel also shows the QuPath viewer scale bar |
| Magnification | one circle and its label fill most of the viewer (about 10× for a 0.8 mm circle) |

If the log says `no target circle for DISPLAY_TARGET = MAX_BOTH`, the image has no result annotations yet: run with `"ANALYSIS_AND_DISPLAY"`.

After capturing the picture, run `"CLEAR"`, and close the image without saving unless you want to keep the result annotations.

Set `RUN_MODE` back to `"ANALYSIS"` for batch runs; the display settings have no effect in that mode.

## Known behaviours and limitations

These behaviours are kept as they are so that published results can be reproduced.

- **Tumour area** comes from the single tumour annotation that overlaps the circle most.
  - If an image has several tumour annotations, they are not summed: tumour in the other annotations is counted as stroma.
  - Merge the tumour into one annotation per image before running.
  - The 4-side check is the exception: it sums all tumour annotations.
- **Excluded area** is the sum of the BG and necrosis overlaps with the circle.
  - It is not intersected with the tissue or tumour annotations, and overlaps are not removed.
  - Excluded regions that overlap each other or the tumour are therefore subtracted twice. Circles where this makes the stroma area negative are rejected (rule 6).
- **easTILs** follows Bai et al. 2021: its numerator includes intratumoral TILs while its denominator is the stroma area. It mimics, but is not, the stromal TIL percentage of the International TILs Working Group.
  - It is therefore high in circles whose stroma area is small, just above the `MIN_STROMA_FRACTION_FOR_TIL_AREA` floor. The `easTIL_MAX` circle can be such a circle, and its stromal TIL area fraction can then be low.
- **Cell classes** are matched by substring ([Input](#input-annotations-and-cell-objects)).
- **Grid:** circle centres run from (left − R) to (right + R) in x, but only from (top − R) to bottom in y. Circles at the bottom edge are not tried; they would mostly fail the 90% tissue rule anyway.
- **Several tissue annotations:** the tissue area of a circle is cached on a grid key. If an image has two or more tissue annotations of at least 10,000 px², circles from different annotations can share a key and reuse a cached value.
  - Use one tissue annotation per image, or set `USE_TISSUE_AREA_CACHE = false`.
  - The validation below used images with one tissue annotation.
- **Ties:** if two eligible circles share the highest TSR (or easTILs), which one becomes `TSR_MAX` (or `easTIL_MAX`) can change between runs because of parallel processing. Summary values are not affected.
- **QuPath versions:**
  - The numerical validation below was run on QuPath v0.6.0 (headless).
  - It has not yet been run on QuPath v0.7.0.
  - Not systematically tested: `FIG_OUTSIDE_SCOPE = "VIEW"`, `FIG_LINE_THICKNESS` and `FIG_POINT_RADIUS` (and their restore by `CLEAR`), and the scale bar.

### Validation

The script was run on QuPath v0.6.0 (headless) on two images at diameters of 0.5, 0.8 and 1.0 mm (overlap 0.9, excluded ≤ 10%):

- The eligible circles (3,220 / 908 / 410 and 2,825 / 1,070 / 614) were the same as in the analysis data of the accompanying study, matched one to one by centre.
- The five TIL metrics were compared with a recomputation of the formulas from the per-circle cell counts and areas. The largest relative difference was 9 × 10⁻¹⁰, from the 10-significant-digit formatting of the CSV, and the NA circles were the same.
- easTILs was identical to the script's own `TIL_area_fraction_all_percent` in every circle.
- The TSR, the stromal TIL area fraction, the cell counts and the areas were identical to the analysis data.
- The per-image summaries agreed with summaries recomputed from the per-circle values, with NA circles left out.
- In the display modes (one image at 0.5 and 1.0 mm, both at 0.8 mm), the values recomputed for the drawn circles matched the analysis results, the `ALL`-view labels matched the per-circle CSV values, and `CLEAR` returned each image to its state after the analysis.

## How to cite

The citation for the accompanying article will be added upon publication.

Please also cite:

- QuPath (Bankhead et al. 2017) [1]
- the TSR and TIL metric sources (Carvalho et al. 2025 [3]; Bai et al. 2021 [4])
- HoVer-NeXt (Baumann et al. 2024) [2], if you use its cell classes

## References

1. Bankhead P, Loughrey MB, Fernández JA, Dombrowski Y, McArt DG, Dunne PD, McQuaid S, Gray RT, Murray LJ, Coleman HG, James JA, Salto-Tellez M, Hamilton PW. QuPath: Open source software for digital pathology image analysis. Sci Rep. 2017;7(1):16878. doi:10.1038/s41598-017-17204-5
2. Baumann E, Dislich B, Rumberger JL, Nagtegaal ID, Rodriguez Martinez M, Zlobec I. HoVer-NeXt: A fast nuclei segmentation and classification pipeline for next generation histopathology. In: Proceedings of the 7th International Conference on Medical Imaging with Deep Learning. PMLR. 2024;250:61–86. https://proceedings.mlr.press/v250/baumann24a.html
3. Carvalho R, Zander T, Barroso VM, Bekisoglu A, Zerbe N, Klein S, Büttner R, Quaas A, Tolkach Y. AI-based tumor-stroma ratio quantification algorithm: comprehensive evaluation of prognostic role in primary colorectal cancer. Virchows Arch. 2025;487(4):799–813. doi:10.1007/s00428-025-04048-y. PMID: 39948241
4. Bai Y, Cole K, Martinez-Morilla S, Ahmed FS, Zugazagoitia J, Staaf J, Bosch A, Ehinger A, Nimeus E, Hartman J, Acs B, Rimm DL. An open-source, automated tumor-infiltrating lymphocyte algorithm for prognosis in triple-negative breast cancer. Clin Cancer Res. 2021;27(20):5557–5565. doi:10.1158/1078-0432.CCR-21-0325. PMID: 34088723
5. van Pelt GW, Kjær-Frifeldt S, van Krieken JHJM, Al Dieri R, Morreau H, Tollenaar RAEM, Sørensen FB, Mesker WE. Scoring the tumor-stroma ratio in colon cancer: procedure and recommendations. Virchows Arch. 2018;473(4):405–412. doi:10.1007/s00428-018-2408-z
6. Hagenaars SC, Vangangelt KMH, Van Pelt GW, Karancsi Z, Tollenaar RAEM, Green AR, Rakha EA, Kulka J, Mesker WE. Standardization of the tumor-stroma ratio scoring method for breast cancer research. Breast Cancer Res Treat. 2022;193(3):545–553. doi:10.1007/s10549-022-06587-3
7. Valenza C, Taurelli Salimbeni B, Santoro C, Trapani D, Antonarelli G, Curigliano G. Tumor infiltrating lymphocytes across breast cancer subtypes: current issues for biomarker assessment. Cancers (Basel). 2023;15(3):767. doi:10.3390/cancers15030767

## License

GNU General Public License v3.0 (GPL-3.0). See `LICENSE`.

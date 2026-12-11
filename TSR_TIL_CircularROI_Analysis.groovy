// =====================================================
// TSR & TIL analysis with circular ROIs for H&E whole-slide images (QuPath script)
// Version 1.1.0. Requires QuPath v0.6.0 or later.
// =====================================================
// Purpose
//   Places overlapping circular regions of interest (ROIs) of a fixed diameter on a grid across the annotated tissue
//   (the diameter can be chosen to fit the width of needle-biopsy cores), keeps the ROIs that meet the tissue, tumour,
//   exclusion and peripheral-tumour criteria, and computes for every eligible ROI the tumour-stroma ratio (TSR) and the
//   TIL metrics eTILs, etTILs, esTILs, eaTILs, easTILs and the stromal TIL area fraction. Per-image summaries
//   (MAX / MEAN / MIN / MEDIAN / SD over eligible ROIs) are written to a TSV file and per-ROI values to a CSV file.
//   An optional display mode draws the circles with colour-coded TILs and the numerator / denominator of each metric
//   for figure capture.
//
// Input (per image)
//   Annotations (class names are set in the PARAMETERS section):
//     TISSUE_CLASS_NAME  ("Tissue")    tissue outline
//     TUMOR_CLASS_NAME   ("Tumor_HR")  tumour region (merge the tumour into ONE annotation per image; see README)
//     EXCLUDE_CLASSES    ("BG", "Necrosis")  background / necrosis, excluded from the stroma area
//   Cell objects (detections and / or point annotations; CELL_OBJECT_TYPE) classified as
//     TUMOR_CELL_CLASS, STROMA_CELL_CLASS, IMMUNE_CELL_CLASS (TILs) and OTHER_CELL_CLASS
//     (default class names follow the HoVer-NeXt breast model output).
//
// Output (inside the project directory)
//   <EXPORT_FOLDER>/<image>_..._TSR_TIL_results.tsv   one row per image: ROI count, summary statistics, parameters
//   <EXPORT_FOLDER>_perROI/<image>_perROI.csv          one row per eligible ROI
//   Annotations TSR_MAX and easTIL_MAX (OUTPUT_METHOD = "Annotation") or all circles as detections ("Detection").
//
// Usage
//   Set the parameters below. RUN_MODE = "ANALYSIS" (default) runs the analysis on the current image; use
//   "Run for Project" for many images. Display modes: see RUN MODE AND FIGURE DISPLAY SETTINGS. Run once per diameter.
//
// Definitions
//   Stroma area = Tissue - Tumor - Excluded classes (BG, Necrosis), within the circle
//   TSR         = Stroma area / (Tissue area - Excluded area)
//   TIL metrics per circle (Bai et al. 2021; N_TIL, N_T = TIL and tumour cell counts, Total = all classified cells,
//   A = Tissue area - Excluded area = the TSR denominator; a denominator <= 0 gives NA):
//     eTILs (%)      = 100 * N_TIL / (N_T + N_TIL)
//     etTILs (%)     = 100 * N_TIL / Total
//     esTILs (%)     = 100 * N_TIL / (Total - N_T)
//     eaTILs (/mm2)  = N_TIL / A
//     easTILs (%)    = 100 * N_TIL * a / Stroma area, a = EFFECTIVE_TIL_AREA_UM2 (area per TIL; cells are points);
//                      NA when the stroma area is below MIN_STROMA_FRACTION_FOR_TIL_AREA x circle area
//                      (= TIL_AreaFrac_All, the all-TIL area fraction)
//   Stromal TIL area fraction: as easTILs, but only TILs in the stroma (see the PARAMETERS section and README.md).
//
// Metric sources (see README.md for how they are implemented here)
//   TSR: Carvalho R, et al. Virchows Arch. 2025;487(4):799-813. doi:10.1007/s00428-025-04048-y
//   eTILs, etTILs, esTILs, eaTILs, easTILs: Bai Y, et al. Clin Cancer Res. 2021;27(20):5557-5565. doi:10.1158/1078-0432.CCR-21-0325
//   Stromal TIL area fraction: defined in this study.
// Repository: https://github.com/kbsmc-path/TSR-TIL-CircularROI-QuPath
// License: GPL-3.0 (see LICENSE)
// =====================================================

import java.util.concurrent.*
import java.util.concurrent.atomic.AtomicInteger
import java.util.concurrent.atomic.AtomicLong
import java.time.LocalDateTime
import java.time.format.DateTimeFormatter
import java.util.concurrent.ConcurrentHashMap

import qupath.lib.objects.PathAnnotationObject
import qupath.lib.objects.PathDetectionObject
import qupath.lib.objects.PathObjects
import qupath.lib.objects.classes.PathClass
import qupath.lib.roi.EllipseROI
import qupath.lib.roi.PointsROI
import qupath.lib.roi.RoiTools
import qupath.lib.roi.ROIs
import qupath.lib.roi.interfaces.ROI
import qupath.lib.regions.ImagePlane
import qupath.lib.images.ImageData
import qupath.lib.regions.RegionRequest
import qupath.lib.common.ColorTools
import qupath.lib.measurements.MeasurementList
import org.locationtech.jts.geom.util.AffineTransformation
import qupath.lib.roi.GeometryTools
import org.locationtech.jts.index.strtree.STRtree
import org.locationtech.jts.geom.Envelope
import java.awt.Color
import java.nio.file.Files
import java.nio.file.Paths
import static qupath.lib.gui.scripting.QPEx.*

// =====================================================
// PARAMETERS CONFIGURATION
// =====================================================
// Set all parameters in this section

// --- TSR Basic Settings ---
double CIRCLE_DIAMETER_MM = 0.8                    // Circular ROI diameter (mm); run the script once per diameter (e.g. 0.5 / 0.8 / 1.0)
double MIN_TUMOR_PERCENTAGE = 5                  // Minimum tumor percentage (%)
double MIN_TISSUE_PERCENTAGE = 90.0                // Minimum tissue percentage (%)
double OVERLAP_RATIO = 0.9                         // Overlap ratio between adjacent ROIs (0.0 - 1.0); grid step = diameter x (1 - overlap)
int MAX_ROIS_PER_IMAGE = 100000                    // Maximum number of ROIs per image

// --- Minimum Tumor Area Settings for 4-side Detection ---
double MIN_TUMOR_AREA_UM2 = 500.0                  // Minimum tumor area in each of the 4 peripheral regions (μm²); 0 disables the check
boolean USE_AND_CONDITION_FOR_AREA = true          // true: each peripheral region must meet both MIN_TUMOR_PERCENTAGE and MIN_TUMOR_AREA_UM2
                                                    // false: the per-region percentage check uses MIN_TUMOR_PERCENTAGE only

// --- Output Method Settings ---
String OUTPUT_METHOD = "Annotation"                // "Annotation" (Best TSR per tissue) or "Detection" (All circles for heatmap)
boolean CREATE_HEATMAP_DATA = true                 // Not used - QuPath Measurement Maps handle visualization
boolean KEEP_ALL_ANNOTATIONS = false               // Keep all circle annotations (false = keep only MAX values)


// --- Class Names ---
String TISSUE_CLASS_NAME = "Tissue"                // Tissue class name
String TUMOR_CLASS_NAME = "Tumor_HR"               // Tumor class name
String RESULT_CLASS_NAME = "TSR"                   // Class name assigned to result objects
List<String> EXCLUDE_CLASSES = ["BG", "Necrosis"]  // Classes excluded from the stroma area
double MAX_EXCLUDE_PERCENTAGE = 10.0               // Maximum allowed percentage of excluded classes (BG + Necrosis) within an ROI (% of tissue in ROI); ROIs above this are rejected
                                                    // <= 0 disables the combined limit
// Optional separate limits (% of tissue area in the ROI); < 0 = not used
double MAX_BG_PERCENTAGE = -1.0                    // limit for class BG_CLASS_NAME alone (-1 = not used)
double MAX_NECROSIS_PERCENTAGE = -1.0              // limit for class NECROSIS_CLASS_NAME alone (-1 = not used)
String BG_CLASS_NAME = "BG"
String NECROSIS_CLASS_NAME = "Necrosis"

// --- Cell Detection Settings ---
String TUMOR_CELL_CLASS = "epithelial-cell"        // Tumor cell class
String STROMA_CELL_CLASS = "connective-tissue-cell"  // Stromal cell class
String IMMUNE_CELL_CLASS = "lymphocyte,plasma-cell"  // Immune cell classes (comma-separated)
String OTHER_CELL_CLASS = "neutrophil,eosinophil,mitosis"  // Other cell classes (comma-separated)

// --- Cell Object Type Selection ---
String CELL_OBJECT_TYPE = "Both"                   // "Detection", "PointAnnotation", or "Both"
                                                    // Detection: use detection objects only (e.g. HoVer-NeXt output)
                                                    // PointAnnotation: use point annotations only (manual marking)
                                                    // Both: use both object types

// --- TIL Analysis Settings ---
boolean ENABLE_TIL_ANALYSIS = true                 // Enable TIL analysis
String TIL_ANALYSIS_MODE = "All"                   // "All", "eTILs", "etTILs", "esTILs", "eaTILs", "easTILs"

double AVERAGE_TIL_DIAMETER_MICRONS = 6.0          // Assumed TIL diameter (μm): TIL_Area column and TIL discs of the display (easTILs uses EFFECTIVE_TIL_AREA_UM2)
// Stromal TIL area fraction:
//   sTIL_AreaFrac (%) = 100 * N_sTIL * EFFECTIVE_TIL_AREA_UM2 / stroma area (um2)
//   N_sTIL = TIL points (IMMUNE_CELL_CLASS) whose centroid lies in Tissue and outside Tumor and outside BG/Necrosis (= stroma).
//   Supplementary: TIL_AreaFrac_All uses all TIL points in the circle (incl. intratumoral) with the same denominator.
//   ROIs whose stroma area < MIN_STROMA_FRACTION_FOR_TIL_AREA * circle area get NA for both (the ROI stays eligible for TSR
//   and the other metrics).
double EFFECTIVE_TIL_AREA_UM2 = 28.27               // effective area per TIL point (um2); 28.27 = pi * 3^2 (6 um disc)
double MIN_STROMA_FRACTION_FOR_TIL_AREA = 0.10      // stroma-area floor as a fraction (0-1) of the circle area


// --- Tissue/Tumor Detection Settings ---
String TISSUE_DETECTION_METHOD = "Annotation"      // "Annotation" (use existing) or "Manual" (auto-detect)
double MANUAL_EXPANSION_MICRONS = 100.0            // Expansion distance in Manual mode (μm)
double TISSUE_THRESHOLD = 250                      // Tissue detection threshold (0-255)
double DOWNSAMPLE = 16.0                           // Downsample factor

// --- Advanced Detection Algorithm Settings ---
boolean USE_ADVANCED_DETECTION = true             // Use Advanced Peripheral 4-side Detection
boolean USE_METHOD1 = true                         // Method 1: Peripheral elliptical quadrants (MANDATORY)
boolean USE_METHOD2 = false                         // Method 2: Radial peripheral sectors  
boolean USE_METHOD3 = false                         // Method 3: Ring-based detection
boolean USE_CENTRAL_CONCENTRATION_CHECK = false     // Central concentration check

// Advanced Algorithm Parameters
double PERIPHERAL_DISTANCE_RATIO = 0.65            // Peripheral Distance Ratio (0.0-1.0)
double ELLIPSE_RADIUS_RATIO = 0.35                 // Ellipse Radius Ratio (0.0-1.0)
double CENTRAL_RADIUS_RATIO = 0.40                 // Central Radius Ratio (0.0-1.0)
double CENTRAL_CONCENTRATION_LIMIT = 0.80          // Central Concentration Limit (0.0-1.0)
double RING_INNER_RATIO = 0.60                     // Ring Inner Ratio (0.0-1.0)
double RING_OUTER_RATIO = 0.90                     // Ring Outer Ratio (0.0-1.0)
double RADIAL_INNER_RATIO = 0.70                   // Radial Inner Ratio (0.0-1.0)
double RADIAL_OUTER_RATIO = 0.95                   // Radial Outer Ratio (0.0-1.0)
int REQUIRED_RING_SECTORS = 8                      // Required Ring Sectors (1-12)
int REQUIRED_RADIAL_DIRECTIONS = 4                 // Required Radial Directions (1-8)


// --- Output Settings ---
String EXPORT_FOLDER = "Results_TSR_TIL"      // Output folder name (created inside the project directory)
boolean INCLUDE_TIMESTAMP = true                   // Append a timestamp to the output file name
boolean CREATE_VISUAL_ANNOTATIONS = true           // Create result objects in the image hierarchy
boolean SHOW_ALGORITHM_VALIDATION_ANNOTATIONS = false  // Show PASS/FAIL validation annotations (for debugging)
boolean DEBUG_MODE = false                         // Debug mode (verbose logging)

// --- Performance Settings ---
boolean USE_PARALLEL_PROCESSING = true             // Use parallel processing
int NUM_THREADS = Math.min(Runtime.runtime.availableProcessors(), 16)  // Number of threads
boolean CALCULATE_STATISTICS = true                // Print summary statistics to the console
boolean SHOW_DETAILED_PROGRESS = true              // Show detailed progress

// --- WSI Performance Settings ---
int BATCH_SIZE = 50                                // Batch size (grid positions per task)
int UPDATE_INTERVAL = 10                           // Progress update interval

// --- Optimization Settings ---
boolean FAST_APPROXIMATION = true                  // Reserved; not used by the current implementation
int BATCH_PARALLEL_THREADS = 4                     // Number of worker threads for batch processing
boolean ENABLE_EARLY_REJECTION = true              // Enable early rejection of ROIs without tissue or tumor
double SAMPLING_RATIO = 1.0                        // Fraction of grid positions to evaluate (0.1 - 1.0)
boolean USE_SPATIAL_INDEX = true                   // Use a spatial index for tumor annotations
boolean USE_TISSUE_AREA_CACHE = true               // Cache tissue areas

// =====================================================
// END OF PARAMETER CONFIGURATION
// =====================================================

// =====================================================
// RUN MODE AND FIGURE DISPLAY SETTINGS
// =====================================================
// RUN_MODE
//   "ANALYSIS"             : run the analysis only (default; use this with "Run for Project")
//   "ANALYSIS_AND_DISPLAY" : run the analysis, then draw the figure display for DISPLAY_TARGET on the current image
//   "DISPLAY"              : no analysis; draw the display on circles already in the image (TSR_MAX / easTIL_MAX from an
//                            earlier run, the selected annotation, or DISPLAY_CENTER)
//   "CLEAR"                : remove all display objects (class names starting with "FIG_") and show the hidden classes again
// The display only READS the image hierarchy and ADDS / REMOVES its own objects (class names starting with "FIG_",
// metadata key "fig_display"). It recomputes the circle values with the same functions and area rules as the analysis.
// Nothing is saved by the display: close the image without saving, or run CLEAR, if the display objects should not be kept.
//
// DISPLAY_TARGET
//   "MAX_BOTH"   : the TSR_MAX and easTIL_MAX circles
//   "TSR_MAX" / "easTIL_MAX" : one of them
//   "SELECTED"   : the selected annotation(s); an ellipse of the analysis diameter is used as is, any other shape is
//                  replaced by a circle of the analysis diameter centred on its centroid
//   "CENTER"     : one circle centred on DISPLAY_CENTER = [x_px, y_px] (full-resolution pixel coordinates)
// METRIC_VIEW (one view at a time)
//   "ALL"           : TIL points in 4 colours = lymphocyte / plasma cell x stromal / intratumoral
//   The numerator of the five TIL metrics is every TIL in the circle.
//   "eTILs"         : TILs (gold) / (tumour cells (aqua) + TILs)
//   "etTILs"        : TILs (gold) / all cells (aqua = tumour, stromal and other cells; the TILs count in both)
//   "esTILs"        : TILs (gold) / (all cells - tumour cells) (aqua = stromal and other cells; the TILs count in both)
//   "eaTILs"        : TILs (gold) / region area A = tissue - BG / necrosis in the circle (filled aqua)
//   "easTILs"       : all TILs as discs of area EFFECTIVE_TIL_AREA_UM2 (gold) / stroma area (filled aqua)
//   "sTIL_AreaFrac" : stromal TILs as discs of area EFFECTIVE_TIL_AREA_UM2 (gold) / stroma area (filled aqua);
//                     light grey = TILs not in the numerator
// =====================================================
String RUN_MODE = "ANALYSIS"
String DISPLAY_TARGET = "MAX_BOTH"
List<Double> DISPLAY_CENTER = []                   // for DISPLAY_TARGET = "CENTER": [x_px, y_px]
String METRIC_VIEW = "ALL"
String FIG_STROMAL_RULE = "TUMOR_ANNOTATION"       // ALL view: "TUMOR_ANNOTATION" = intratumoral if inside the circle's tumour annotation, otherwise
                                                   //   stromal (TILs in BG / necrosis are shown as stromal);
                                                   //   "STROMA_AREA" = stromal if inside Tissue and outside Tumor / BG / Necrosis (rule of the
                                                   //   stromal TIL area fraction); TILs in BG / necrosis / outside tissue are shown in grey
String FIG_PLASMA_CLASS_KEY = "plasma"             // TIL classes whose name contains this text are drawn as plasma cells, the others as lymphocytes
boolean FIG_SHOW_OUTSIDE = false                   // ALL view: also show the TILs OUTSIDE the target circle(s), same colour rule, display only
                                                   //   (the label values and counts stay those of the circle)
String FIG_OUTSIDE_SCOPE = "RADIUS"                // "RADIUS" = within FIG_OUTSIDE_RADIUS_D circle diameters of each circle centre;
                                                   //   "VIEW" = area shown in the viewer now (falls back to RADIUS without a viewer); "IMAGE" = whole image
double FIG_OUTSIDE_RADIUS_D = 1.0                  // RADIUS scope, in circle diameters from the centre
double FIG_POINT_HALO_UM = 0                       // > 0: white ring of this diameter (um) around every TIL point in the ALL view (contrast on H&E);
                                                   //   0 = off (default, for low-magnification pictures). For zoomed pictures 5 is recommended.
int FIG_HALO_MAX = 20000                           // no rings when more TIL points than this would get one (e.g. FIG_OUTSIDE_SCOPE = "IMAGE")
String FIG_TUMOR_OUTLINE_COLOR = "#191919"         // colour of the tumour outline copy (no fill)
double FIG_LINE_THICKNESS = 0                      // viewer only: annotation line thickness (QuPath preference, applies to all annotation lines);
                                                   //   0 = unchanged; the previous value is restored by CLEAR
int FIG_POINT_RADIUS = 0                           // viewer only: point radius (QuPath preference); 0 = unchanged; restored by CLEAR
double FIG_LABEL_FONT_SIZE = 0                     // viewer only: font size of object names, i.e. the circle labels (QuPath overlay option);
                                                   //   0 = unchanged; restored by CLEAR. The label is one line; use a smaller size for long labels.
List<String> FIG_LABEL_METRICS = ["TSR", "eTILs", "easTILs", "sTIL_AreaFrac"]
                                                   // ALL view: metrics in the circle label, in this order, after the circle name
                                                   //   (TSR_MAX / easTIL_MAX). Allowed: "TSR", "eTILs", "etTILs", "esTILs", "eaTILs",
                                                   //   "easTILs", "sTIL_AreaFrac". [] = name only. NA values are shown as "NA".
int FIG_LABEL_DECIMALS = 1                         // decimals of the % metrics in the label (TSR: 2, eaTILs: 0)
double FIG_SCALEBAR_UM = 0                         // 0 = off (use the QuPath viewer scale bar); > 0: draw a scale bar of this length (um) for each target circle
String FIG_SCALEBAR_POS = "BELOW_LEFT"             // "BELOW_LEFT" / "BELOW_RIGHT" = under the circle; "XY" = left end at FIG_SCALEBAR_XY = [x_px, y_px]
List<Double> FIG_SCALEBAR_XY = []
boolean FIG_SHOW_OTHER_CELLS = false               // ALL view: also draw tumour / stromal / other cell points inside the circle
boolean FIG_SHOW_REGION_COPIES = true              // outline copies of the tumour (FIG_TUMOR_OUTLINE_COLOR), BG and necrosis (greys) annotations
boolean FIG_HIDE_ORIGINALS = true                  // viewer only: hide the original cell, region and TSR_MAX / easTIL_MAX classes while the display
                                                   //   is shown (display setting only; objects are not changed). CLEAR shows them again.
boolean FIG_SET_VIEWER = true                      // viewer only: show names; fill annotations in the eaTILs / easTILs / sTIL_AreaFrac views
Map<String, String> FIG_COLORS = [
    // ALL view: stromal = red / vermilion, intratumoral = blue / purple
    FIG_L_stroma: '#E3101B', FIG_P_stroma: '#FF8000', FIG_L_tumor: '#1060FF', FIG_P_tumor: '#9B1FE8',
    // alternative (plasma cells easier to tell apart at low magnification): replace the line above with
    // FIG_L_stroma: '#E3101B', FIG_P_stroma: '#FFD400', FIG_L_tumor: '#1060FF', FIG_P_tumor: '#00B8C8',
    FIG_TIL_excluded: '#9C9C9C', FIG_halo: '#FFFFFF',                                                  // STROMA_AREA rule: TILs in BG / necrosis / outside tissue
    FIG_num: '#E6AB02', FIG_den: '#00B894', FIG_notcounted: '#BDBDBD',                                // metric views
    FIG_stroma_area: '#00B894', FIG_region_area: '#00B894',
    FIG_tumorcell: '#F47230', FIG_stromacell: '#00B894', FIG_othercell: '#5A5A5A',                    // ALL view, FIG_SHOW_OTHER_CELLS
    FIG_tumor_outline: '#191919', FIG_BG_outline: '#9C9C9C', FIG_necrosis_outline: '#666666',
    FIG_scalebar: '#191919',
    FIG_circle_TSR_MAX: '#C2185B', FIG_circle_easTIL_MAX: '#C2185B', FIG_circle_other: '#C2185B']   // circles are told apart by their labels
def FIG = [mode: RUN_MODE, target: DISPLAY_TARGET, center: DISPLAY_CENTER, view: METRIC_VIEW, stromalRule: FIG_STROMAL_RULE,
           plasmaKey: FIG_PLASMA_CLASS_KEY.toLowerCase(),
           other: FIG_SHOW_OTHER_CELLS, regionCopies: FIG_SHOW_REGION_COPIES, hide: FIG_HIDE_ORIGINALS,
           viewer: FIG_SET_VIEWER, a: EFFECTIVE_TIL_AREA_UM2, floor: MIN_STROMA_FRACTION_FOR_TIL_AREA, colors: FIG_COLORS,
           outside: FIG_SHOW_OUTSIDE, outsideScope: FIG_OUTSIDE_SCOPE, outsideRadiusD: FIG_OUTSIDE_RADIUS_D, halo: FIG_POINT_HALO_UM,
           haloMax: FIG_HALO_MAX, pointRadius: FIG_POINT_RADIUS, lineThickness: FIG_LINE_THICKNESS, labelFont: FIG_LABEL_FONT_SIZE,
           labelMetrics: FIG_LABEL_METRICS, labelDecimals: FIG_LABEL_DECIMALS,
           scalebar: FIG_SCALEBAR_UM, scalebarPos: FIG_SCALEBAR_POS, scalebarXY: FIG_SCALEBAR_XY]
FIG.colors = FIG.colors + [FIG_tumor_outline: FIG_TUMOR_OUTLINE_COLOR]
// Command-line use (QuPath "script" command): args = [mode, target, view, (x_px, y_px), (key=value ...)]
//   mode = ANALYSIS | ANALYSIS_AND_DISPLAY | DISPLAY | CLEAR; key=value: outside=RADIUS|VIEW|IMAGE|off, radiusD=, outline=#hex,
//   halo=um, color=FIG_class:#hex, rule=TUMOR_ANNOTATION|STROMA_AREA, scalebar=um, scalebarPos=BELOW_LEFT|BELOW_RIGHT
if (binding.hasVariable('args') && args && args.length >= 3 && args[0] in ['ANALYSIS', 'ANALYSIS_AND_DISPLAY', 'DISPLAY', 'CLEAR']) {
    FIG.mode = args[0]; FIG.target = args[1]; FIG.view = args[2]
    def pos = args.drop(3).findAll { !it.contains('=') }
    if (pos.size() >= 2) FIG.center = [pos[0] as double, pos[1] as double]
    args.drop(3).findAll { it.contains('=') }.each { kv ->
        def (k, v) = kv.split('=', 2) as List
        switch (k) {
            case 'outside': FIG.outside = v != 'off'; if (v != 'off') FIG.outsideScope = v; break
            case 'radiusD': FIG.outsideRadiusD = v as double; break
            case 'outline': FIG.colors = FIG.colors + [FIG_tumor_outline: v]; break
            case 'halo': FIG.halo = v as double; break
            case 'color': def (ck, cv) = v.split(':', 2) as List; FIG.colors = FIG.colors + [(ck): cv]; break
            case 'rule': FIG.stromalRule = v; break
            case 'scalebar': FIG.scalebar = v as double; break
            case 'scalebarPos': FIG.scalebarPos = v; break
        }
    }
}
if (!(FIG.mode in ['ANALYSIS', 'ANALYSIS_AND_DISPLAY', 'DISPLAY', 'CLEAR'])) throw new IllegalArgumentException("RUN_MODE must be ANALYSIS, ANALYSIS_AND_DISPLAY, DISPLAY or CLEAR")
def badLabel = (FIG.labelMetrics ?: []).findAll { !(it in figLabelAllowed()) }
if (!badLabel.isEmpty()) throw new IllegalArgumentException("FIG_LABEL_METRICS: unknown ${badLabel} (allowed: ${figLabelAllowed().join(', ')})")

println "==================================================="
println "TSR & TIL Integrated Analysis"
println "==================================================="
println "Starting analysis with the following parameters:"
println "  Circle Diameter: ${CIRCLE_DIAMETER_MM} mm"
println "  Min Tumor %: ${MIN_TUMOR_PERCENTAGE}%"
println "  Min Tissue %: ${MIN_TISSUE_PERCENTAGE}%"
println "  Output Method: ${OUTPUT_METHOD}"
if (OUTPUT_METHOD == "Annotation") {
    println "    - Keep only MAX values per tissue region"
} else if (OUTPUT_METHOD == "Detection") {
    println "    - Create all circles as detections"
    println "    - Use QuPath Measurement Maps for heatmap visualization"
}
println "  TIL Analysis: ${ENABLE_TIL_ANALYSIS ? 'Enabled' : 'Disabled'}"
if (ENABLE_TIL_ANALYSIS) {
    println "    - Cell Object Type: ${CELL_OBJECT_TYPE}"
    println "    - Mode: ${TIL_ANALYSIS_MODE}"
    println "    - TIL area for easTILs and the TIL area fractions: ${EFFECTIVE_TIL_AREA_UM2} µm²"
}
if (MIN_TUMOR_AREA_UM2 > 0) {
    println "  ★ Min Tumor Area (4-SIDE CHECK): ${MIN_TUMOR_AREA_UM2} μm²"
    println "    → Automatically performs 4-side peripheral detection"
    println "    → ALL 4 quadrants must have >= ${MIN_TUMOR_AREA_UM2} μm² tumor"
    if (MIN_TUMOR_PERCENTAGE > 0 && USE_AND_CONDITION_FOR_AREA) {
        println "    → Combined with Min Tumor %: ${MIN_TUMOR_PERCENTAGE}% (AND condition)"
    } else if (MIN_TUMOR_PERCENTAGE == 0) {
        println "    → Using ONLY area criterion (Min Tumor % = 0)"
    }
}
println "  Advanced Detection: ${USE_ADVANCED_DETECTION ? 'Enabled' : 'Disabled'}"
if (USE_ADVANCED_DETECTION) {
    println "    - Additional validation methods beyond 4-side check"
    println "    - Methods: ${[USE_METHOD1 ? 'Method1' : null, USE_METHOD2 ? 'Method2' : null, USE_METHOD3 ? 'Method3' : null].findAll{it != null}.join(', ')}"
}
println "  Parallel Processing: ${USE_PARALLEL_PROCESSING ? 'Enabled' : 'Disabled'}"
if (USE_PARALLEL_PROCESSING) {
    println "    - Threads: ${NUM_THREADS}"
    println "    - Batch Size: ${BATCH_SIZE}"
}
println "  Performance Mode: ${FAST_APPROXIMATION ? 'Fast Approximation' : 'Standard'}"
println "==================================================="

// =====================================================
// TISSUE AREA CACHE
// =====================================================

class OptimizedTissueAreaCache {
    private final ConcurrentHashMap<String, Double> cache = new ConcurrentHashMap<>()
    private final int gridSize
    
    OptimizedTissueAreaCache(int gridSize) {
        this.gridSize = gridSize
    }
    
    String generateKey(ROI roi) {
        double x = roi.getCentroidX()
        double y = roi.getCentroidY()
        int gridX = (int)(x / gridSize)
        int gridY = (int)(y / gridSize)
        return "${gridX}_${gridY}"
    }
    
    Double get(String key) {
        return cache.get(key)
    }
    
    void put(String key, Double value) {
        cache.put(key, value)
    }
    
    void clear() {
        cache.clear()
    }
}

// =====================================================
// SPATIAL INDEX
// =====================================================

class OptimizedSpatialIndex {
    private final STRtree index = new STRtree()
    private final Map<Object, PathAnnotationObject> geometryToObject = [:]
    
    void insert(PathAnnotationObject obj) {
        def geom = obj.getROI().getGeometry()
        index.insert(geom.getEnvelopeInternal(), obj)
        geometryToObject[geom] = obj
    }
    
    void build() {
        index.build()
    }
    
    List<PathAnnotationObject> query(ROI roi) {
        def envelope = roi.getGeometry().getEnvelopeInternal()
        return index.query(envelope)
    }
    
    boolean hasAnyIntersection(ROI roi) {
        def geom = roi.getGeometry()
        def candidates = query(roi)
        return candidates.any { candidate ->
            candidate.getROI().getGeometry().intersects(geom)
        }
    }
}

// =====================================================
// INTEGRATED CONFIGURATION CLASS
// =====================================================

class IntegratedConfig {
    double circleDiameterMm
    double minTumorPercentage
    double minTissuePercentage
    double overlapRatio
    int maxROIsPerImage
    int tissueThreshold
    double downsample
    String tissueClassName
    String tumorClassName
    String resultClassName
    List<String> excludeClasses
    double maxExcludePercentage
    String exportFolder
    boolean includeTimestamp
    boolean createVisualAnnotations
    boolean showDetailedProgress
    boolean useParallelProcessing
    int numThreads
    boolean calculateStatistics
    boolean debugMode
    boolean showAlgorithmValidationAnnotations
    
    // Output Method Settings
    String outputMethod
    boolean createHeatmapData
    boolean keepAllAnnotations
    
    // Advanced Detection Algorithm Settings
    boolean useAdvancedDetection
    boolean useMethod1
    boolean useMethod2
    boolean useMethod3
    boolean useCentralConcentrationCheck
    double peripheralDistanceRatio
    double ellipseRadiusRatio
    double centralRadiusRatio
    double centralConcentrationLimit
    double ringInnerRatio
    double ringOuterRatio
    double radialInnerRatio
    double radialOuterRatio
    int requiredRingSectors
    int requiredRadialDirections
    
    // Minimum Tumor Area Settings
    double minTumorAreaUm2
    boolean useAndConditionForArea
    
    // TIL Configuration
    boolean enableTILAnalysis
    String tilAnalysisMode
    double averageTILDiameterMicrons
    double maxBgPercentage
    double maxNecrosisPercentage
    String bgClassName
    String necrosisClassName
    double effectiveTilAreaUm2
    double minStromaFractionForTilArea
    def stromaLocators = null   // point-in-area locators (tissue / tumor / exclude), built per image before the parallel loop
    String tumorCellClass
    String stromaCellClass
    String immuneCellClass
    String otherCellClass
    String cellObjectType
    String tissueDetectionMethod
    double manualExpansionMicrons
    
    // Performance Settings
    int batchSize
    int updateInterval
    boolean fastApproximation
    int batchParallelThreads
    boolean enableEarlyRejection
    double samplingRatio
    boolean useSpatialIndex
    boolean useTissueAreaCache
}

// Create configuration
def config = new IntegratedConfig()
config.circleDiameterMm = CIRCLE_DIAMETER_MM
config.minTumorPercentage = MIN_TUMOR_PERCENTAGE
config.minTissuePercentage = MIN_TISSUE_PERCENTAGE
config.overlapRatio = OVERLAP_RATIO
config.maxROIsPerImage = MAX_ROIS_PER_IMAGE
config.tissueThreshold = TISSUE_THRESHOLD
config.downsample = DOWNSAMPLE
config.tissueClassName = TISSUE_CLASS_NAME
config.tumorClassName = TUMOR_CLASS_NAME
config.resultClassName = RESULT_CLASS_NAME
config.excludeClasses = EXCLUDE_CLASSES
config.maxExcludePercentage = MAX_EXCLUDE_PERCENTAGE
config.exportFolder = EXPORT_FOLDER
config.includeTimestamp = INCLUDE_TIMESTAMP
config.createVisualAnnotations = CREATE_VISUAL_ANNOTATIONS
config.showDetailedProgress = SHOW_DETAILED_PROGRESS
config.useParallelProcessing = USE_PARALLEL_PROCESSING
config.numThreads = NUM_THREADS
config.calculateStatistics = CALCULATE_STATISTICS
config.debugMode = DEBUG_MODE
config.showAlgorithmValidationAnnotations = SHOW_ALGORITHM_VALIDATION_ANNOTATIONS

// Output Method Settings
config.outputMethod = OUTPUT_METHOD
config.createHeatmapData = CREATE_HEATMAP_DATA
config.keepAllAnnotations = KEEP_ALL_ANNOTATIONS

// Advanced Detection Algorithm Settings
config.useAdvancedDetection = USE_ADVANCED_DETECTION
config.useMethod1 = USE_METHOD1
config.useMethod2 = USE_METHOD2
config.useMethod3 = USE_METHOD3
config.useCentralConcentrationCheck = USE_CENTRAL_CONCENTRATION_CHECK
config.peripheralDistanceRatio = PERIPHERAL_DISTANCE_RATIO
config.ellipseRadiusRatio = ELLIPSE_RADIUS_RATIO
config.centralRadiusRatio = CENTRAL_RADIUS_RATIO
config.centralConcentrationLimit = CENTRAL_CONCENTRATION_LIMIT
config.ringInnerRatio = RING_INNER_RATIO
config.ringOuterRatio = RING_OUTER_RATIO
config.radialInnerRatio = RADIAL_INNER_RATIO
config.radialOuterRatio = RADIAL_OUTER_RATIO
config.requiredRingSectors = REQUIRED_RING_SECTORS
config.requiredRadialDirections = REQUIRED_RADIAL_DIRECTIONS

// Minimum Tumor Area Settings
config.minTumorAreaUm2 = MIN_TUMOR_AREA_UM2
config.useAndConditionForArea = USE_AND_CONDITION_FOR_AREA

config.enableTILAnalysis = ENABLE_TIL_ANALYSIS
config.tilAnalysisMode = TIL_ANALYSIS_MODE
config.averageTILDiameterMicrons = AVERAGE_TIL_DIAMETER_MICRONS
config.tumorCellClass = TUMOR_CELL_CLASS
config.stromaCellClass = STROMA_CELL_CLASS
config.immuneCellClass = IMMUNE_CELL_CLASS
config.otherCellClass = OTHER_CELL_CLASS
config.cellObjectType = CELL_OBJECT_TYPE
config.tissueDetectionMethod = TISSUE_DETECTION_METHOD
config.manualExpansionMicrons = MANUAL_EXPANSION_MICRONS

config.batchSize = BATCH_SIZE
config.updateInterval = UPDATE_INTERVAL
config.fastApproximation = FAST_APPROXIMATION
config.batchParallelThreads = BATCH_PARALLEL_THREADS
config.enableEarlyRejection = ENABLE_EARLY_REJECTION
config.samplingRatio = SAMPLING_RATIO
config.useSpatialIndex = USE_SPATIAL_INDEX
config.useTissueAreaCache = USE_TISSUE_AREA_CACHE
config.maxBgPercentage = MAX_BG_PERCENTAGE
config.maxNecrosisPercentage = MAX_NECROSIS_PERCENTAGE
config.bgClassName = BG_CLASS_NAME
config.necrosisClassName = NECROSIS_CLASS_NAME
config.effectiveTilAreaUm2 = EFFECTIVE_TIL_AREA_UM2
config.minStromaFractionForTilArea = MIN_STROMA_FRACTION_FOR_TIL_AREA
def undecided = [MAX_EXCLUDE_PERCENTAGE: MAX_EXCLUDE_PERCENTAGE, MAX_BG_PERCENTAGE: MAX_BG_PERCENTAGE,
                 MAX_NECROSIS_PERCENTAGE: MAX_NECROSIS_PERCENTAGE, EFFECTIVE_TIL_AREA_UM2: EFFECTIVE_TIL_AREA_UM2,
                 MIN_STROMA_FRACTION_FOR_TIL_AREA: MIN_STROMA_FRACTION_FOR_TIL_AREA].findAll { k, v -> Double.isNaN(v as double) }
if (!undecided.isEmpty()) {
    throw new IllegalArgumentException("parameter value(s) not set (NaN): ${undecided.keySet().join(', ')} - set them in the PARAMETERS section")
}
if (ENABLE_TIL_ANALYSIS && !(EFFECTIVE_TIL_AREA_UM2 > 0)) {
    throw new IllegalArgumentException("EFFECTIVE_TIL_AREA_UM2 must be > 0")
}

// =====================================================
// ADVANCED DETECTION VALIDATION FUNCTION
// =====================================================

boolean validateWithAdvancedDetection(
    def testROI,
    double tumorArea,
    def tumorAnnotations,
    IntegratedConfig config,
    def imageData  // Used for pixel size calculation
) {
    if (!config.useAdvancedDetection) {
        return true  // Skip validation if not using advanced detection
    }
    
    def centerX = testROI.getCentroidX()
    def centerY = testROI.getCentroidY()
    def radius = testROI.getBoundsWidth() / 2.0
    
    // Get pixel size for area conversion
    def pixelWidth = imageData.getServer().getPixelCalibration().getPixelWidthMicrons()
    def pixelHeight = imageData.getServer().getPixelCalibration().getPixelHeightMicrons()
    def pixelAreaUm2 = pixelWidth * pixelHeight
    
    def validationResults = []
    
    // Method 1: Peripheral elliptical quadrants (with minimum area check)
    if (config.useMethod1) {
        def peripheralDistance = radius * config.peripheralDistanceRatio
        def ellipseRadius = radius * config.ellipseRadiusRatio
        def quadrantCount = 0
        def quadrantAreaCount = 0  // Count quadrants meeting area criteria
        
        // Check 4 quadrants
        def quadrantCenters = [
            [centerX + peripheralDistance, centerY],  // Right
            [centerX - peripheralDistance, centerY],  // Left
            [centerX, centerY + peripheralDistance],  // Bottom
            [centerX, centerY - peripheralDistance]   // Top
        ]
        
        quadrantCenters.each { qCenter ->
            def ellipseROI = ROIs.createEllipseROI(
                qCenter[0] - ellipseRadius,
                qCenter[1] - ellipseRadius,
                ellipseRadius * 2,
                ellipseRadius * 2,
                ImagePlane.getDefaultPlane()
            )
            
            // Calculate tumor area in this quadrant
            def quadrantTumorArea = 0
            def hasTumor = false
            
            tumorAnnotations.each { tumor ->
                def tumorGeometry = tumor.getROI().getGeometry()
                def ellipseGeometry = ellipseROI.getGeometry()
                
                if (tumorGeometry.intersects(ellipseGeometry)) {
                    hasTumor = true
                    try {
                        def intersection = tumorGeometry.intersection(ellipseGeometry)
                        quadrantTumorArea += intersection.getArea()
                    } catch (Exception e) {
                        // Handle topology exceptions
                        hasTumor = true
                    }
                }
            }
            
            // Check if tumor exists (basic presence check)
            if (hasTumor) quadrantCount++
            
            // Convert area to μm² and check against minimum area threshold
            def quadrantTumorAreaUm2 = quadrantTumorArea * pixelAreaUm2
            
            // Apply area criteria based on configuration
            boolean meetsAreaCriteria = false
            if (config.minTumorPercentage > 0 && config.minTumorAreaUm2 > 0) {
                // Both criteria must be met (AND condition)
                if (config.useAndConditionForArea) {
                    // Calculate percentage for this quadrant
                    def ellipseArea = ellipseROI.getArea()
                    def quadrantTumorPercentage = (quadrantTumorArea / ellipseArea) * 100
                    meetsAreaCriteria = (quadrantTumorAreaUm2 >= config.minTumorAreaUm2) && 
                                       (quadrantTumorPercentage >= config.minTumorPercentage)
                } else {
                    // Use percentage if available, otherwise use absolute area
                    def ellipseArea = ellipseROI.getArea()
                    def quadrantTumorPercentage = (quadrantTumorArea / ellipseArea) * 100
                    meetsAreaCriteria = (quadrantTumorPercentage >= config.minTumorPercentage)
                }
            } else if (config.minTumorPercentage == 0 && config.minTumorAreaUm2 > 0) {
                // Only absolute area criterion
                meetsAreaCriteria = (quadrantTumorAreaUm2 >= config.minTumorAreaUm2)
            } else if (config.minTumorPercentage > 0 && config.minTumorAreaUm2 == 0) {
                // Only percentage criterion (original behavior)
                def ellipseArea = ellipseROI.getArea()
                def quadrantTumorPercentage = (quadrantTumorArea / ellipseArea) * 100
                meetsAreaCriteria = (quadrantTumorPercentage >= config.minTumorPercentage)
            } else {
                // No additional criteria beyond presence
                meetsAreaCriteria = hasTumor
            }
            
            if (meetsAreaCriteria) quadrantAreaCount++
            
            if (config.debugMode) {
                println "Quadrant at (${qCenter[0].round(2)}, ${qCenter[1].round(2)}): " +
                        "hasTumor=${hasTumor}, area=${quadrantTumorAreaUm2.round(2)} μm², " +
                        "meetsAreaCriteria=${meetsAreaCriteria}"
            }
        }
        
        // Use area-based count if area criteria are specified
        if (config.minTumorAreaUm2 > 0) {
            validationResults.add(quadrantAreaCount >= 4)
        } else {
            validationResults.add(quadrantCount >= 4)
        }
    }
    
    // Method 2: Radial peripheral sectors
    if (config.useMethod2) {
        def innerRadius = radius * config.radialInnerRatio
        def outerRadius = radius * config.radialOuterRatio
        def sectorCount = 0
        
        for (int i = 0; i < 4; i++) {
            def angle = i * Math.PI / 2
            def testX = centerX + Math.cos(angle) * (innerRadius + outerRadius) / 2
            def testY = centerY + Math.sin(angle) * (innerRadius + outerRadius) / 2
            
            def hasTumor = tumorAnnotations.any { tumor ->
                tumor.getROI().contains(testX, testY)
            }
            
            if (hasTumor) sectorCount++
        }
        
        validationResults.add(sectorCount >= config.requiredRadialDirections)
    }
    
    // Method 3: Ring-based detection
    if (config.useMethod3) {
        def innerRadius = radius * config.ringInnerRatio
        def outerRadius = radius * config.ringOuterRatio
        def ringSectorCount = 0
        
        for (int i = 0; i < 8; i++) {
            def angle = i * Math.PI / 4
            def testX = centerX + Math.cos(angle) * (innerRadius + outerRadius) / 2
            def testY = centerY + Math.sin(angle) * (innerRadius + outerRadius) / 2
            
            def hasTumor = tumorAnnotations.any { tumor ->
                tumor.getROI().contains(testX, testY)
            }
            
            if (hasTumor) ringSectorCount++
        }
        
        validationResults.add(ringSectorCount >= config.requiredRingSectors)
    }
    
    // Central concentration check (optional)
    if (config.useCentralConcentrationCheck) {
        def centralRadius = radius * config.centralRadiusRatio
        def centralROI = ROIs.createEllipseROI(
            centerX - centralRadius,
            centerY - centralRadius,
            centralRadius * 2,
            centralRadius * 2,
            ImagePlane.getDefaultPlane()
        )
        
        def centralTumorArea = 0
        tumorAnnotations.each { tumor ->
            def tumorGeometry = tumor.getROI().getGeometry()
            def centralGeometry = centralROI.getGeometry()
            if (tumorGeometry.intersects(centralGeometry)) {
                def intersection = tumorGeometry.intersection(centralGeometry)
                centralTumorArea += intersection.getArea()
            }
        }
        
        def centralConcentration = tumorArea > 0 ? (centralTumorArea / tumorArea) : 0
        validationResults.add(centralConcentration <= config.centralConcentrationLimit)
    }
    
    // All enabled methods must pass
    return validationResults.isEmpty() || validationResults.every { it == true }
}

// =====================================================
// COLLECT CELLS FUNCTION
// =====================================================

List collectCells(ROI testROI, def hierarchy, IntegratedConfig config) {
    def cells = []
    def roiGeometry = testROI.getGeometry()
    
    // Collect Detection objects if requested
    if (config.cellObjectType == "Detection" || config.cellObjectType == "Both") {
        def allDetections = hierarchy.getDetectionObjects()
        
        allDetections.each { detection ->
            def detectionROI = detection.getROI()
            if (detectionROI != null) {
                // Check if detection centroid is within test ROI
                if (testROI.contains(detectionROI.getCentroidX(), detectionROI.getCentroidY())) {
                    cells.add(detection)
                } else {
                    // For non-point detections, check geometry intersection
                    try {
                        def detectionGeometry = detectionROI.getGeometry()
                        if (roiGeometry.intersects(detectionGeometry)) {
                            cells.add(detection)
                        }
                    } catch (Exception e) {
                        // Skip invalid geometries
                    }
                }
            }
        }
    }
    
    // Collect Point annotations if requested
    if (config.cellObjectType == "PointAnnotation" || config.cellObjectType == "Both") {
        def pointAnnotations = hierarchy.getAnnotationObjects().findAll {
            it.getROI() instanceof qupath.lib.roi.PointsROI
        }
        
        pointAnnotations.each { annotation ->
            def pointROI = annotation.getROI()
            // For PointsROI, check if centroid is within test ROI
            if (testROI.contains(pointROI.getCentroidX(), pointROI.getCentroidY())) {
                cells.add(annotation)
            }
        }
    }
    
    return cells
}

// =====================================================
// ANALYZE TIL FUNCTION
// =====================================================

Map<String, Object> analyzeTILs(
    List cells,
    PathAnnotationObject tumorAnnotation,
    PathAnnotationObject tissueBounds,
    double regionAreaPixels,
    IntegratedConfig config,
    def hierarchy,
    def imageData,
    double stromaAreaPixels
) {
    def results = [:]
    
    if (cells.isEmpty()) {
        results['TILs_count'] = 0
        results['Tumor_count'] = 0
        results['Stroma_count'] = 0
        results['Other_count'] = 0
        results['Total_count'] = 0
        def pc = imageData.getServer().getPixelCalibration()
        double pa = pc.getPixelWidthMicrons() * pc.getPixelHeightMicrons()
        results.putAll(baiTILMetrics(0, 0, 0, regionAreaPixels * pa, stromaAreaPixels * pa, tissueBounds.getROI().getArea() * pa, config))
        return results
    }
    
    // Categorize cells by class
    def tilCells = []
    def tumorCells = []
    def stromaCells = []
    def otherCells = []
    
    // Parse immune cell classes
    def immuneClasses = config.immuneCellClass.split(',').collect { it.trim().toLowerCase() }
    def otherClasses = config.otherCellClass.split(',').collect { it.trim().toLowerCase() }
    
    cells.each { cell ->
        def cellClass = cell.getPathClass()?.toString()?.toLowerCase()
        if (!cellClass) return
        
        if (immuneClasses.any { cellClass.contains(it) }) {
            tilCells.add(cell)
        } else if (cellClass.contains(config.tumorCellClass.toLowerCase())) {
            tumorCells.add(cell)
        } else if (cellClass.contains(config.stromaCellClass.toLowerCase())) {
            stromaCells.add(cell)
        } else if (otherClasses.any { cellClass.contains(it) }) {
            otherCells.add(cell)
        }
    }
    
    def pixelWidth = imageData.getServer().getPixelCalibration().getPixelWidthMicrons()
    def pixelHeight = imageData.getServer().getPixelCalibration().getPixelHeightMicrons()

    // Stroma annotation area in mm² (Tissue - Tumor - Excluded; output column Stroma_area_mm2; denominator of easTILs)
    def stromaAreaMm2 = stromaAreaPixels * pixelWidth * pixelHeight / 1_000_000.0
    def totalCells = tilCells.size() + tumorCells.size() + stromaCells.size() + otherCells.size()

    results['TILs_count'] = tilCells.size()
    results['Tumor_count'] = tumorCells.size()
    results['Stroma_count'] = stromaCells.size()
    results['Other_count'] = otherCells.size()
    results['Total_count'] = totalCells
    // eTILs, etTILs, esTILs, eaTILs, easTILs, Region_area_mm2, TIL_area_mm2 (Bai et al. 2021; see baiTILMetrics)
    results.putAll(baiTILMetrics(tilCells.size(), tumorCells.size(), totalCells, regionAreaPixels * pixelWidth * pixelHeight,
                                 stromaAreaPixels * pixelWidth * pixelHeight, tissueBounds.getROI().getArea() * pixelWidth * pixelHeight, config))
    results['Stroma_area_mm2'] = stromaAreaMm2
    // stromal TILs and TIL area fractions
    int nStromalTILs = tilCells.count { isStromalPoint(it.getROI().getCentroidX(), it.getROI().getCentroidY(), config) } as int
    results['TILs_inTumor_count'] = (tumorAnnotation == null) ? 0 : tilCells.count { tumorAnnotation.getROI().contains(it.getROI().getCentroidX(), it.getROI().getCentroidY()) }
    results.putAll(tilAreaFractions(tilCells.size(), nStromalTILs, stromaAreaPixels, tissueBounds.getROI().getArea(), pixelWidth, pixelHeight, config))

    return results
}

// Five TIL variables of Bai et al. (Clin Cancer Res 2021;27:5557), computed for one circle.
//   nTIL, nTumor, nTotal = TIL, tumour cell and all classified cell counts in the circle
//   regionAreaUm2 (A)    = tissue area - excluded (BG / necrosis) area in the circle (= the TSR denominator)
//   stromaUm2 (S)        = stroma annotation area in the circle (tissue - tumour - excluded; the TSR numerator)
//   circleUm2            = circle area
//   easTILs: TIL area = nTIL x EFFECTIVE_TIL_AREA_UM2 (cells are points); stroma area = S. NaN when S <= 0 or
//   S < MIN_STROMA_FRACTION_FOR_TIL_AREA x circle area - the rule and expression of tilAreaFractions, so easTILs equals
//   TIL_area_fraction_all_percent. Other metrics: a denominator <= 0 gives NaN. NaN is written as NA / empty and left out of
//   the summaries. TIL_area_mm2 uses AVERAGE_TIL_DIAMETER_MICRONS (pi*(d/2)^2), unchanged.
Map baiTILMetrics(int nTIL, int nTumor, int nTotal, double regionAreaUm2, double stromaUm2, double circleUm2, IntegratedConfig config) {
    def ratio = { num, den -> (den as double) > 0 ? (num as double) / (den as double) : Double.NaN }
    boolean stromaOk = stromaUm2 > 0 && stromaUm2 >= config.minStromaFractionForTilArea * circleUm2
    double a = config.effectiveTilAreaUm2
    return [eTILs_percent  : 100.0 * ratio(nTIL, nTumor + nTIL),
            etTILs_percent : 100.0 * ratio(nTIL, nTotal),
            esTILs_percent : 100.0 * ratio(nTIL, nTotal - nTumor),
            eaTILs_per_mm2 : ratio(nTIL, regionAreaUm2 / 1_000_000.0),
            easTILs_percent: stromaOk ? 100.0 * nTIL * a / stromaUm2 : Double.NaN,
            Region_area_mm2: regionAreaUm2 / 1_000_000.0,
            TIL_area_mm2   : nTIL * Math.PI * Math.pow(config.averageTILDiameterMicrons / 2.0, 2) / 1_000_000.0]
}

// point lies in stroma = inside a Tissue annotation, outside every Tumor annotation and every BG/Necrosis annotation
boolean isStromalPoint(double x, double y, IntegratedConfig config) {
    def L = config.stromaLocators
    if (L == null) return false
    def c = new org.locationtech.jts.geom.Coordinate(x, y)
    def EXT = org.locationtech.jts.geom.Location.EXTERIOR
    if (!L.tissue.any { it.locate(c) != EXT }) return false
    if (L.tumor.any { it.locate(c) != EXT }) return false
    if (L.exclude.any { it.locate(c) != EXT }) return false
    return true
}

// TIL area fractions of the stroma; NA (NaN) when the stroma area is below the floor
Map tilAreaFractions(int nAllTILs, int nStromalTILs, double stromaAreaPx, double circleAreaPx, double pw, double ph, IntegratedConfig config) {
    double stromaUm2 = stromaAreaPx * pw * ph
    double circleUm2 = circleAreaPx * pw * ph
    boolean ok = stromaUm2 > 0 && stromaUm2 >= config.minStromaFractionForTilArea * circleUm2
    double a = config.effectiveTilAreaUm2
    return [sTILs_count                   : nStromalTILs,
            sTIL_area_fraction_percent    : ok ? 100.0 * nStromalTILs * a / stromaUm2 : Double.NaN,
            TIL_area_fraction_all_percent : ok ? 100.0 * nAllTILs * a / stromaUm2 : Double.NaN,
            TIL_area_fraction_eligible    : ok ? 1 : 0]
}

// MAX/MEAN/MIN/MEDIAN/SD(population) of the non-NaN values; NA x5 when none
List statsOrNA(List<Double> values, String fmt) {
    def v = values.findAll { it != null && !Double.isNaN(it as double) }.collect { it as double }
    if (v.isEmpty()) return ["NA", "NA", "NA", "NA", "NA"]
    double mean = v.sum() / v.size()
    double sd = Math.sqrt(v.collect { (it - mean) ** 2 }.sum() / v.size())
    return [String.format(fmt, v.max()), String.format(fmt, mean), String.format(fmt, v.min()),
            String.format(fmt, calculateMedian(new ArrayList<Double>(v))), String.format(fmt, sd)]
}

// =====================================================
// MEDIAN CALCULATION
// =====================================================

double calculateMedian(List<Double> values) {
    if (values.isEmpty()) return 0
    def sorted = values.sort()
    int n = sorted.size()
    if (n % 2 == 0) {
        return (sorted[n/2 - 1] + sorted[n/2]) / 2.0
    } else {
        return sorted[n/2]
    }
}

// =====================================================
// MAIN RUN INTEGRATED ANALYSIS FUNCTION
// =====================================================

def runIntegratedAnalysis(IntegratedConfig config) {
    def imageData = getCurrentImageData()
    if (!imageData) {
        println "ERROR: No image loaded"
        return
    }
    
    def server = imageData.getServer()
    def hierarchy = imageData.getHierarchy()
    def pixelWidth = server.getPixelCalibration().getPixelWidthMicrons()
    def pixelHeight = server.getPixelCalibration().getPixelHeightMicrons()
    
    def log = { msg ->
        if (config.showDetailedProgress || config.debugMode) {
            println msg
        }
    }
    
    log "Image: ${server.getMetadata().getName()}"
    log "Pixel size: ${pixelWidth} x ${pixelHeight} µm"
    
    // Get tissue annotations
    def tissueAnnotations = hierarchy.getAnnotationObjects().findAll {
        if (it.getROI() instanceof PointsROI) return false
        if (it.getROI().getArea() < 10000) return false
        def className = it.getPathClass()?.toString()
        return className?.equalsIgnoreCase(config.tissueClassName)
    }
    
    if (tissueAnnotations.isEmpty()) {
        log "ERROR: No tissue annotations with class '${config.tissueClassName}' found"
        log "Available classes: ${hierarchy.getAnnotationObjects().collect{it.getPathClass()?.toString()}.unique()}"
        return
    }
    
    log "Found ${tissueAnnotations.size()} tissue annotation(s)"
    
    // Get tumor annotations
    def tumorAnnotations = hierarchy.getAnnotationObjects().findAll {
        if (it.getROI() instanceof PointsROI) return false
        def className = it.getPathClass()?.toString()
        return className?.equalsIgnoreCase(config.tumorClassName)
    }
    
    if (tumorAnnotations.isEmpty()) {
        log "WARNING: No tumor annotations with class '${config.tumorClassName}' found"
        log "Will proceed with TSR = 1.0 for all ROIs"
    } else {
        log "Found ${tumorAnnotations.size()} tumor annotation(s)"
    }
    
    // Get exclude annotations (BG, Necrosis)
    def excludeAnnotations = hierarchy.getAnnotationObjects().findAll {
        if (it.getROI() instanceof PointsROI) return false
        def className = it.getPathClass()?.toString()
        return config.excludeClasses.any { excludeClass -> 
            className?.equalsIgnoreCase(excludeClass)
        }
    }
    
    // point-in-area locators for the stromal-TIL test; warmed up here so that the lazily built indexes exist
    // before the parallel loop (afterwards they are only read)
    def mkLoc = { ann ->
        def loc = new org.locationtech.jts.algorithm.locate.IndexedPointInAreaLocator(ann.getROI().getGeometry())
        loc.locate(new org.locationtech.jts.geom.Coordinate(ann.getROI().getCentroidX(), ann.getROI().getCentroidY()))
        return loc
    }
    config.stromaLocators = [tissue : tissueAnnotations.collect { mkLoc(it) },
                             tumor  : tumorAnnotations.collect { mkLoc(it) },
                             exclude: excludeAnnotations.collect { mkLoc(it) }]

    if (!excludeAnnotations.isEmpty()) {
        def excludeClassesFound = excludeAnnotations.collect { it.getPathClass()?.toString() }.unique()
        log "Found ${excludeAnnotations.size()} exclude annotation(s): ${excludeClassesFound.join(', ')}"
        log "These areas will be excluded from Stroma calculation"
        log "Max allowed exclude percentage in ROI: ${config.maxExcludePercentage}%"
    } else {
        log "No exclude annotations (BG, Necrosis) found - proceeding without exclusion"
    }
    
    // Check for cell detections/annotations if TIL analysis is enabled
    if (config.enableTILAnalysis) {
        def allDetections = hierarchy.getDetectionObjects()
        def pointAnnotations = hierarchy.getAnnotationObjects().findAll {
            it.getROI() instanceof PointsROI
        }
        
        println "==================================================="
        println "TIL Analysis Configuration:"
        println "  - Cell Object Type: ${config.cellObjectType}"
        println "  - Detection objects found: ${allDetections.size()}"
        println "  - Point annotation objects found: ${pointAnnotations.size()}"
        
        if (config.cellObjectType == "Detection" && allDetections.isEmpty()) {
            println "  ★ WARNING: No detection objects found!"
            println "    Cell Object Type is set to 'Detection' but no detections exist."
            println "    Consider setting CELL_OBJECT_TYPE to 'PointAnnotation' or 'Both'"
        } else if (config.cellObjectType == "PointAnnotation" && pointAnnotations.isEmpty()) {
            println "  ★ WARNING: No point annotation objects found!"
            println "    Cell Object Type is set to 'PointAnnotation' but no point annotations exist."
            println "    Consider setting CELL_OBJECT_TYPE to 'Detection' or 'Both'"
        } else if (config.cellObjectType == "Both" && allDetections.isEmpty() && pointAnnotations.isEmpty()) {
            println "  ★ WARNING: No cell objects found (neither detections nor point annotations)!"
            println "    TIL analysis will return 0 for all metrics."
        }
        
        // Display cell class information
        if (!allDetections.isEmpty()) {
            def detectionClasses = allDetections.collect { it.getPathClass()?.toString() }.findAll { it != null }.unique()
            println "  - Detection classes found: ${detectionClasses.join(', ')}"
        }
        if (!pointAnnotations.isEmpty()) {
            def pointClasses = pointAnnotations.collect { it.getPathClass()?.toString() }.findAll { it != null }.unique()
            println "  - Point annotation classes found: ${pointClasses.join(', ')}"
        }
        
        println "  - Immune cell classes to detect: ${config.immuneCellClass}"
        println "  - Tumor cell class to detect: ${config.tumorCellClass}"
        println "  - Stroma cell class to detect: ${config.stromaCellClass}"
        println "==================================================="
    }
    
    // Calculate circle parameters
    def circleDiameterPixels = config.circleDiameterMm * 1000 / pixelWidth
    def circleRadius = circleDiameterPixels / 2
    def stepSize = circleDiameterPixels * (1 - config.overlapRatio)
    
    log "Circle diameter: ${circleDiameterPixels.round(2)} pixels (${config.circleDiameterMm} mm)"
    log "Step size: ${stepSize.round(2)} pixels (${config.overlapRatio * 100}% overlap)"
    
    // Prepare optimizations
    OptimizedSpatialIndex spatialIndex = null
    OptimizedTissueAreaCache tissueCache = null
    
    if (config.useSpatialIndex && !tumorAnnotations.isEmpty()) {
        spatialIndex = new OptimizedSpatialIndex()
        tumorAnnotations.each { spatialIndex.insert(it) }
        spatialIndex.build()
        log "Spatial index built for ${tumorAnnotations.size()} tumor annotations"
    }
    
    if (config.useTissueAreaCache) {
        tissueCache = new OptimizedTissueAreaCache((int)stepSize)
        log "Tissue area cache initialized with grid size: ${(int)stepSize}"
    }
    
    // Generate positions
    def positions = []
    tissueAnnotations.each { tissue ->
        def bounds = tissue.getROI().getBoundsX()
        def minX = bounds - circleRadius
        def maxX = bounds + tissue.getROI().getBoundsWidth() + circleRadius
        def minY = tissue.getROI().getBoundsY() - circleRadius
        def maxY = minY + tissue.getROI().getBoundsHeight() + circleRadius
        
        for (double y = minY; y <= maxY; y += stepSize) {
            for (double x = minX; x <= maxX; x += stepSize) {
                if (config.samplingRatio < 1.0 && Math.random() > config.samplingRatio) {
                    continue
                }
                positions.add([x, y])
            }
        }
    }
    
    log "Generated ${positions.size()} positions to test"
    
    // Process positions
    def validResults = Collections.synchronizedList([])
    def validationAnnotations = Collections.synchronizedList([])
    def processedCount = new AtomicInteger(0)
    def rejectedCount = new AtomicInteger(0)
    def startTime = System.currentTimeMillis()
    
    def processBatch = { batch ->
        batch.each { pos ->
            if (validResults.size() >= config.maxROIsPerImage) {
                return
            }
            
            double x = pos[0]
            double y = pos[1]
            
            def testROI = ROIs.createEllipseROI(
                x - circleRadius,
                y - circleRadius,
                circleDiameterPixels,
                circleDiameterPixels,
                ImagePlane.getDefaultPlane()
            )
            
            def testGeometry = testROI.getGeometry()
            
            // Early rejection optimization
            if (config.enableEarlyRejection) {
                def hasAnyTissue = tissueAnnotations.any { tissue ->
                    tissue.getROI().getGeometry().intersects(testGeometry)
                }
                
                if (!hasAnyTissue) {
                    rejectedCount.incrementAndGet()
                    return
                }
                
                if (spatialIndex != null && !spatialIndex.hasAnyIntersection(testROI)) {
                    rejectedCount.incrementAndGet()
                    return
                }
            }
            
            // Calculate tissue area
            double tissueArea = 0
            String cacheKey = tissueCache?.generateKey(testROI)
            
            if (tissueCache != null && cacheKey != null) {
                Double cachedArea = tissueCache.get(cacheKey)
                if (cachedArea != null) {
                    tissueArea = cachedArea
                }
            }
            
            if (tissueArea == 0) {
                tissueAnnotations.each { tissue ->
                    def tissueGeometry = tissue.getROI().getGeometry()
                    if (tissueGeometry.intersects(testGeometry)) {
                        def intersection = tissueGeometry.intersection(testGeometry)
                        tissueArea += intersection.getArea()
                    }
                }
                
                if (tissueCache != null && cacheKey != null) {
                    tissueCache.put(cacheKey, tissueArea)
                }
            }
            
            double totalArea = testROI.getArea()
            double tissuePercentage = (tissueArea / totalArea) * 100
            
            if (tissuePercentage < config.minTissuePercentage) {
                rejectedCount.incrementAndGet()
                return
            }
            
            // Calculate tumor area
            double tumorArea = 0
            PathAnnotationObject intersectingTumor = null
            
            if (spatialIndex != null) {
                def candidates = spatialIndex.query(testROI)
                candidates.each { tumor ->
                    def tumorGeometry = tumor.getROI().getGeometry()
                    if (tumorGeometry.intersects(testGeometry)) {
                        def intersection = tumorGeometry.intersection(testGeometry)
                        double area = intersection.getArea()
                        if (area > tumorArea) {
                            tumorArea = area
                            intersectingTumor = tumor
                        }
                    }
                }
            } else {
                tumorAnnotations.each { tumor ->
                    def tumorGeometry = tumor.getROI().getGeometry()
                    if (tumorGeometry.intersects(testGeometry)) {
                        def intersection = tumorGeometry.intersection(testGeometry)
                        double area = intersection.getArea()
                        if (area > tumorArea) {
                            tumorArea = area
                            intersectingTumor = tumor
                        }
                    }
                }
            }
            
            double tumorPercentage = (tumorArea / tissueArea) * 100
            
            // Check tumor percentage criteria (if specified)
            if (config.minTumorPercentage > 0 && tumorPercentage < config.minTumorPercentage) {
                rejectedCount.incrementAndGet()
                return
            }
            
            // Calculate excluded area (BG + Necrosis)
            double excludedArea = 0
            double bgArea = 0
            double necrosisArea = 0
            if (!excludeAnnotations.isEmpty()) {
                excludeAnnotations.each { exclude ->
                    def excludeGeometry = exclude.getROI().getGeometry()
                    if (excludeGeometry.intersects(testGeometry)) {
                        def intersection = excludeGeometry.intersection(testGeometry)
                        excludedArea += intersection.getArea()
                        // split by class (same intersection area as above)
                        def exCls = exclude.getPathClass()?.toString()
                        if (exCls?.equalsIgnoreCase(config.bgClassName)) bgArea += intersection.getArea()
                        else if (exCls?.equalsIgnoreCase(config.necrosisClassName)) necrosisArea += intersection.getArea()
                    }
                }
            }
            double bgPercentage = (bgArea / tissueArea) * 100
            double necrosisPercentage = (necrosisArea / tissueArea) * 100
            
            // Check exclude percentage criteria
            double excludePercentage = (excludedArea / tissueArea) * 100
            if (config.maxExcludePercentage > 0 && excludePercentage > config.maxExcludePercentage) {
                if (config.debugMode) {
                    log "ROI rejected: Exclude percentage (${String.format('%.2f', excludePercentage)}%) exceeds maximum (${config.maxExcludePercentage}%)"
                }
                rejectedCount.incrementAndGet()
                return
            }
            
            // separate limits (not used when < 0)
            if ((config.maxBgPercentage >= 0 && bgPercentage > config.maxBgPercentage) ||
                (config.maxNecrosisPercentage >= 0 && necrosisPercentage > config.maxNecrosisPercentage)) {
                rejectedCount.incrementAndGet()
                return
            }

            // Check minimum tumor area with 4-side peripheral detection
            // When MIN_TUMOR_AREA_UM2 > 0, ALWAYS perform 4-side check
            // This ensures tumor is distributed around the ROI, not concentrated in one area
            if (config.minTumorAreaUm2 > 0) {
                def pixelAreaUm2 = pixelWidth * pixelHeight
                
                // Perform 4-side peripheral detection
                def radius = testROI.getBoundsWidth() / 2.0
                def peripheralDistance = radius * 0.65  // Use default peripheral distance ratio
                def ellipseRadius = radius * 0.35       // Use default ellipse radius ratio
                
                def quadrantCenters = [
                    [x + peripheralDistance, y],  // Right
                    [x - peripheralDistance, y],  // Left
                    [x, y + peripheralDistance],  // Bottom
                    [x, y - peripheralDistance]   // Top
                ]
                
                int quadrantsPassingAreaCheck = 0
                
                quadrantCenters.eachWithIndex { qCenter, idx ->
                    def ellipseROI = ROIs.createEllipseROI(
                        qCenter[0] - ellipseRadius,
                        qCenter[1] - ellipseRadius,
                        ellipseRadius * 2,
                        ellipseRadius * 2,
                        ImagePlane.getDefaultPlane()
                    )
                    
                    // Calculate tumor area in this quadrant
                    def quadrantTumorArea = 0
                    
                    tumorAnnotations.each { tumor ->
                        def tumorGeometry = tumor.getROI().getGeometry()
                        def ellipseGeometry = ellipseROI.getGeometry()
                        
                        if (tumorGeometry.intersects(ellipseGeometry)) {
                            try {
                                def intersection = tumorGeometry.intersection(ellipseGeometry)
                                quadrantTumorArea += intersection.getArea()
                            } catch (Exception e) {
                                // Handle topology exceptions - assume some tumor presence
                                quadrantTumorArea += ellipseROI.getArea() * 0.01
                            }
                        }
                    }
                    
                    // Convert to μm² and check against threshold
                    def quadrantTumorAreaUm2 = quadrantTumorArea * pixelAreaUm2
                    
                    if (quadrantTumorAreaUm2 >= config.minTumorAreaUm2) {
                        quadrantsPassingAreaCheck++
                    }
                    
                    if (config.debugMode) {
                        def direction = ['Right', 'Left', 'Bottom', 'Top'][idx]
                        println "  Quadrant ${direction}: tumor area = ${quadrantTumorAreaUm2.round(2)} μm² " +
                                "(threshold: ${config.minTumorAreaUm2} μm²) - " +
                                (quadrantTumorAreaUm2 >= config.minTumorAreaUm2 ? "PASS" : "FAIL")
                    }
                }
                
                // ALL 4 quadrants must meet the minimum tumor area requirement
                if (quadrantsPassingAreaCheck < 4) {
                    rejectedCount.incrementAndGet()
                    if (config.debugMode) {
                        println "  ROI REJECTED: Only ${quadrantsPassingAreaCheck}/4 quadrants have sufficient tumor area"
                    }
                    return
                }
                
                if (config.debugMode) {
                    println "  ROI PASSED: All 4 quadrants have sufficient tumor area (>= ${config.minTumorAreaUm2} μm²)"
                }
            }
            
            // Advanced Detection Algorithm Validation (optional additional checks)
            if (config.useAdvancedDetection) {
                def isValid = validateWithAdvancedDetection(testROI, tumorArea, tumorAnnotations, config, imageData)
                if (!isValid) {
                    rejectedCount.incrementAndGet()
                    if (config.showAlgorithmValidationAnnotations || config.debugMode) {
                        def annotation = PathObjects.createAnnotationObject(testROI)
                        annotation.setPathClass(PathClass.fromString("FAIL_ADVANCED"))
                        validationAnnotations.add(annotation)
                        
                        if (config.debugMode) {
                            log "Advanced Detection rejected ROI at (${x.round(2)}, ${y.round(2)})"
                        }
                    }
                    return
                }
            }
            
            // Calculate stroma area
            // Stroma = Tissue - Tumor - Excluded(BG + Necrosis)
            double stromaArea = tissueArea - tumorArea - excludedArea
            
            // Ensure stromaArea is not negative
            if (stromaArea < 0) {
                if (config.debugMode) {
                    log "ROI rejected: Negative stroma area (Tissue: ${tissueArea}, Tumor: ${tumorArea}, Excluded: ${excludedArea})"
                }
                rejectedCount.incrementAndGet()
                return
            }
            
            double tsr = (tissueArea - excludedArea) > 0 ? stromaArea / (tissueArea - excludedArea) : 0
            
            // TIL analysis if enabled
            Map<String, Object> tilMetrics = null
            if (config.enableTILAnalysis) {
                // Collect cell objects within the ROI
                def cells = collectCells(testROI, hierarchy, config)
                
                if (!cells.isEmpty()) {
                    if (config.debugMode) {
                        println "  Found ${cells.size()} cells in ROI at (${x.round(2)}, ${y.round(2)})"
                        
                        // Count cell types for debugging
                        def detectionCount = cells.count { it instanceof PathDetectionObject }
                        def pointAnnotationCount = cells.count { 
                            it instanceof PathAnnotationObject && it.getROI() instanceof PointsROI 
                        }
                        println "    - Detection objects: ${detectionCount}"
                        println "    - Point annotation objects: ${pointAnnotationCount}"
                    }
                    
                    tilMetrics = analyzeTILs(
                        cells,
                        intersectingTumor,
                        PathObjects.createAnnotationObject(testROI),
                        tissueArea - excludedArea,
                        config,
                        hierarchy,
                        imageData,
                        stromaArea
                    )
                } else {
                    if (config.debugMode) {
                        println "  WARNING: No cells found in ROI at (${x.round(2)}, ${y.round(2)})"
                    }
                    // No cells: counts 0; ratios with a zero denominator are NA
                    tilMetrics = [
                        TILs_count: 0,
                        Tumor_count: 0,
                        Stroma_count: 0,
                        Other_count: 0,
                        Total_count: 0,
                        Stroma_area_mm2: stromaArea * pixelWidth * pixelHeight / 1000000.0
                    ]
                    tilMetrics.putAll(baiTILMetrics(0, 0, 0, (tissueArea - excludedArea) * pixelWidth * pixelHeight,
                                                    stromaArea * pixelWidth * pixelHeight, testROI.getArea() * pixelWidth * pixelHeight, config))
                    tilMetrics.putAll(tilAreaFractions(0, 0, stromaArea, testROI.getArea(), pixelWidth, pixelHeight, config))
                }
            }
            
            def result = [
                roi: testROI,
                tsr: tsr,
                tissuePercentage: tissuePercentage,
                tumorPercentage: tumorPercentage,
                excludePercentage: excludePercentage,
                bgPercentage: bgPercentage,
                necrosisPercentage: necrosisPercentage,
                tumorArea: tumorArea,
                stromaArea: stromaArea,
                excludedArea: excludedArea,
                tissueArea: tissueArea,
                tilMetrics: tilMetrics
            ]
            
            validResults.add(result)
            
            // Create validation annotation if enabled
            if (config.showAlgorithmValidationAnnotations) {
                def annotation = PathObjects.createAnnotationObject(testROI)
                annotation.setPathClass(PathClass.fromString("PASS"))
                validationAnnotations.add(annotation)
            }
            
            processedCount.incrementAndGet()
            
            if (processedCount.get() % config.updateInterval == 0) {
                log "Processed: ${processedCount.get()}, Valid: ${validResults.size()}, Rejected: ${rejectedCount.get()}"
            }
            
            if (validResults.size() >= config.maxROIsPerImage) {
                return
            }
        }
    }
    
    // Process in batches
    if (config.useParallelProcessing) {
        def executor = Executors.newFixedThreadPool(config.batchParallelThreads)
        def futures = []
        
        // Capture imageData for parallel processing
        final def currentImageData = imageData
        final def currentServer = server
        
        positions.collate(config.batchSize).each { batch ->
            futures.add(executor.submit { 
                // Use captured imageData in parallel threads
                processBatch(batch) 
            })
        }
        
        futures.each { it.get() }
        executor.shutdown()
        executor.awaitTermination(1, TimeUnit.HOURS)
    } else {
        positions.collate(config.batchSize).each { batch ->
            processBatch(batch)
        }
    }
    
    log "=========================================="
    log "Analysis complete: ${validResults.size()} valid ROIs"
    log "Output Method: ${config.outputMethod}"
    if (config.outputMethod == "Annotation") {
        log "Will keep only MAX values per tissue region"
    } else if (config.outputMethod == "Detection") {
        log "Creating all circles as detections for heatmap"
    }
    if (config.showAlgorithmValidationAnnotations || config.debugMode) {
        log "Rejected ROIs: ${rejectedCount.get()}"
        log "Total processed: ${processedCount.get()}"
        if (config.minTumorAreaUm2 > 0) {
            log "★ 4-SIDE DETECTION ACTIVE: Min Tumor Area = ${config.minTumorAreaUm2} μm²"
            log "  → ALL 4 quadrants must have >= ${config.minTumorAreaUm2} μm² tumor"
            if (config.minTumorPercentage > 0 && config.useAndConditionForArea) {
                log "  → Combined with Min Tumor %: ${config.minTumorPercentage}% (AND condition)"
            } else if (config.minTumorPercentage == 0) {
                log "  → Using ONLY area criterion"
            }
        }
        if (config.useAdvancedDetection) {
            log "Advanced Detection: ENABLED (additional validation)"
            log "Methods: ${[config.useMethod1 ? 'Method1' : null, config.useMethod2 ? 'Method2' : null, config.useMethod3 ? 'Method3' : null].findAll{it != null}.join(', ')}"
        }
    }
    
    // Add diagnostic info if no valid ROIs found
    if (validResults.isEmpty()) {
        log "WARNING: No valid ROIs found!"
        log "Diagnostic information:"
        log "  - Total positions checked: ${positions.size()}"
        log "  - Total processed: ${processedCount.get()}"
        log "  - Total rejected: ${rejectedCount.get()}"
        log "  - Min tumor %: ${config.minTumorPercentage}%"
        log "  - Min tissue %: ${config.minTissuePercentage}%"
        if (config.minTumorAreaUm2 > 0) {
            log "  - ★ 4-SIDE DETECTION: Min tumor area = ${config.minTumorAreaUm2} μm²"
            log "    (ALL 4 quadrants must have >= ${config.minTumorAreaUm2} μm² tumor)"
        }
        log "  - Advanced Detection enabled: ${config.useAdvancedDetection}"
        log "Consider:"
        log "  - Reducing minimum tumor percentage"
        log "  - Reducing minimum tissue percentage"
        if (config.minTumorAreaUm2 > 0) {
            log "  - Reducing minimum tumor area threshold (currently very strict: all 4 sides required)"
            log "  - Or set MIN_TUMOR_AREA_UM2 = 0 to disable 4-side detection"
        }
        log "  - Disabling Advanced Detection"
        log "  - Checking tissue/tumor annotation overlap"
    }
    
    log "=========================================="
    
    // Create visual annotations based on output method
    if (config.createVisualAnnotations && !validResults.isEmpty()) {
        log "Creating visual annotations..."
        
        if (config.outputMethod == "Annotation") {
            // Annotation mode: Keep only MAX TSR and MAX easTILs per tissue region
            log "Output Method: Annotation - Creating best TSR circle per tissue region"
            
            // Re-fetch tissue annotations for grouping
            def tissueAnnotationsForGrouping = hierarchy.getAnnotationObjects().findAll {
                if (it.getROI() instanceof PointsROI) return false
                if (it.getROI().getArea() < 10000) return false
                def className = it.getPathClass()?.toString()
                return className?.equalsIgnoreCase(config.tissueClassName)
            }
            
            // Group results by tissue annotation
            def tissueGroups = [:]
            validResults.each { result ->
                // Find which tissue annotation this ROI belongs to
                def belongsToTissue = null
                tissueAnnotationsForGrouping.each { tissue ->
                    if (tissue.getROI().getGeometry().contains(result.roi.getGeometry())) {
                        belongsToTissue = tissue
                    }
                }
                
                if (belongsToTissue == null) {
                    // Check for intersection if not fully contained
                    tissueAnnotationsForGrouping.each { tissue ->
                        if (tissue.getROI().getGeometry().intersects(result.roi.getGeometry())) {
                            belongsToTissue = tissue
                        }
                    }
                }
                
                if (belongsToTissue != null) {
                    def tissueId = System.identityHashCode(belongsToTissue)
                    if (!tissueGroups.containsKey(tissueId)) {
                        tissueGroups[tissueId] = []
                    }
                    tissueGroups[tissueId].add(result)
                }
            }
            
            // Find MAX TSR and MAX easTILs for each tissue region
            def bestAnnotations = []
            tissueGroups.each { tissueId, results ->
                if (!results.isEmpty()) {
                    // Find MAX TSR
                    def maxTSRResult = results.max { it.tsr }
                    def annotation = PathObjects.createAnnotationObject(maxTSRResult.roi)
                    
                    // Set name with TSR value
                    def tsrValue = String.format("%.4f", maxTSRResult.tsr as double)
                    annotation.setName("TSR_MAX(${tsrValue})")
                    annotation.setPathClass(PathClass.fromString("TSR_MAX"))
                    
                    // Add measurements
                    def measurements = annotation.getMeasurementList()
                    measurements.put("TSR", maxTSRResult.tsr as double)
                    measurements.put("Tissue_percent", maxTSRResult.tissuePercentage as double)
                    measurements.put("Tumor_percent", maxTSRResult.tumorPercentage as double)
                    measurements.put("Tumor_area_pixels", maxTSRResult.tumorArea as double)
                    measurements.put("Stroma_area_pixels", maxTSRResult.stromaArea as double)
                    measurements.put("Tissue_area_pixels", maxTSRResult.tissueArea as double)
                    
                    // Add metadata for direct viewing in annotation properties
                    def metadata = annotation.getMetadata()
                    metadata.put("TSR", String.format("%.4f", maxTSRResult.tsr as double))
                    metadata.put("Tissue_%", String.format("%.2f", maxTSRResult.tissuePercentage as double))
                    metadata.put("Tumor_%", String.format("%.2f", maxTSRResult.tumorPercentage as double))
                    metadata.put("Tumor_area_px", String.format("%.0f", maxTSRResult.tumorArea as double))
                    metadata.put("Stroma_area_px", String.format("%.0f", maxTSRResult.stromaArea as double))
                    metadata.put("Tissue_area_px", String.format("%.0f", maxTSRResult.tissueArea as double))
                    
                    if (config.enableTILAnalysis && maxTSRResult.tilMetrics != null) {
                        maxTSRResult.tilMetrics.each { key, value ->
                            measurements.put(key, value as double)
                            // Add key TIL metrics to metadata for easy viewing
                            if (key in ["TILs_count", "eTILs_percent", "easTILs_percent", "Stroma_TILs_per_mm2"]) {
                                metadata.put(key, String.format("%.2f", value as double))
                            }
                        }
                    }
                    
                    measurements.close()  // Close to finalize measurements and avoid duplicates
                    bestAnnotations.add(annotation)
                    
                    // Find MAX easTILs if TIL analysis is enabled
                    if (config.enableTILAnalysis) {
                        // circles with easTILs = NA (stroma below the floor) are not candidates
                        def easCandidates = results.findAll { def v = it.tilMetrics?.easTILs_percent; v != null && !Double.isNaN(v as double) }
                        def maxEasTILResult = easCandidates.isEmpty() ? null : easCandidates.max { it.tilMetrics.easTILs_percent as double }
                        
                        // Only create separate annotation if it's different from MAX TSR
                        if (maxEasTILResult != null && maxEasTILResult != maxTSRResult) {
                            def tilAnnotation = PathObjects.createAnnotationObject(maxEasTILResult.roi)
                            
                            // Set name with easTILs_percent value
                            def easTILValue = maxEasTILResult.tilMetrics?.easTILs_percent ?: 0.0
                            tilAnnotation.setName("easTIL_MAX(${String.format('%.2f', easTILValue)}%)")
                            tilAnnotation.setPathClass(PathClass.fromString("easTIL_MAX"))
                            
                            // Add measurements
                            def tilMeasurements = tilAnnotation.getMeasurementList()
                            tilMeasurements.put("TSR", maxEasTILResult.tsr as double)
                            tilMeasurements.put("Tissue_percent", maxEasTILResult.tissuePercentage as double)
                            tilMeasurements.put("Tumor_percent", maxEasTILResult.tumorPercentage as double)
                            
                            // Add metadata for direct viewing in annotation properties
                            def tilMetadata = tilAnnotation.getMetadata()
                            tilMetadata.put("TSR", String.format("%.4f", maxEasTILResult.tsr as double))
                            tilMetadata.put("Tissue_%", String.format("%.2f", maxEasTILResult.tissuePercentage as double))
                            tilMetadata.put("Tumor_%", String.format("%.2f", maxEasTILResult.tumorPercentage as double))
                            
                            if (maxEasTILResult.tilMetrics != null) {
                                maxEasTILResult.tilMetrics.each { key, value ->
                                    tilMeasurements.put(key, value as double)
                                    // Add key TIL metrics to metadata for easy viewing
                                    if (key in ["TILs_count", "eTILs_percent", "easTILs_percent", "Stroma_TILs_per_mm2"]) {
                                        tilMetadata.put(key, String.format("%.2f", value as double))
                                    }
                                }
                            }
                            
                            tilMeasurements.close()  // Close to finalize measurements and avoid duplicates
                            bestAnnotations.add(tilAnnotation)
                        }
                    }
                }
            }
            
            // Clear existing TSR and easTIL annotations
            def existingAnnotations = hierarchy.getAnnotationObjects().findAll {
                def className = it.getPathClass()?.toString()
                return className in ["TSR_MAX", "easTIL_MAX", "TSR", config.resultClassName, "PASS", "FAIL_ADVANCED"]
            }
            hierarchy.removeObjects(existingAnnotations, true)
            
            // Add best annotations
            hierarchy.addObjects(bestAnnotations)
            
            log "Created ${bestAnnotations.size()} best annotations"
            
        } else if (config.outputMethod == "Detection") {
            // Detection mode: Create all circles as detections
            log "Output Method: Detection - Creating ${validResults.size()} detection objects"
            
            def detections = []
            validResults.each { result ->
                def detection = PathObjects.createDetectionObject(result.roi)
                detection.setPathClass(PathClass.fromString(config.resultClassName))
                
                // Add measurements
                def measurements = detection.getMeasurementList()
                measurements.put("TSR", result.tsr as double)
                measurements.put("Tissue_percent", result.tissuePercentage as double)
                measurements.put("Tumor_percent", result.tumorPercentage as double)
                
                if (config.enableTILAnalysis && result.tilMetrics != null) {
                    result.tilMetrics.each { key, value ->
                        measurements.put(key, value as double)
                    }
                }
                
                measurements.close()  // Close to finalize measurements and avoid duplicates
                detections.add(detection)
            }
            
            // Clear existing TSR detections and annotations
            def existingObjects = []
            existingObjects.addAll(hierarchy.getDetectionObjects().findAll {
                it.getPathClass()?.toString() == config.resultClassName
            })
            existingObjects.addAll(hierarchy.getAnnotationObjects().findAll {
                def className = it.getPathClass()?.toString()
                return className in ["TSR_MAX", "easTIL_MAX", "TSR", config.resultClassName, "PASS", "FAIL_ADVANCED"]
            })
            hierarchy.removeObjects(existingObjects, true)
            
            // Add new detections
            hierarchy.addObjects(detections)
            
            log "Created ${detections.size()} detection objects with TSR values"
            log "Use 'Measure' -> 'Show measurements' -> 'Show measurement maps' to visualize heatmap"
        }
        
        // Add validation annotations if enabled
        if (config.showAlgorithmValidationAnnotations && !validationAnnotations.isEmpty()) {
            hierarchy.addObjects(validationAnnotations)
            log "Added ${validationAnnotations.size()} validation annotations"
        }
    }
    
    // Export results
    exportResultsToTSV(validResults, config, imageData, startTime)
    exportPerROI(validResults, config, imageData)  // per-ROI CSV (output only)
    
    // Clean up
    if (tissueCache != null) {
        tissueCache.clear()
    }
    
    hierarchy.fireHierarchyChangedEvent(this)
    log "TSR & TIL Integrated Analysis complete!"
}

// =====================================================
// EXPORT RESULTS TO TSV
// =====================================================

void exportResultsToTSV(validResults, config, imageData, startTime) {
    def server = imageData.getServer()
    def imageName = server.getMetadata().getName()
    
    // Sanitize image name for Windows file system - remove problematic characters
    // Replace: < > : " / \ | ? * , with underscore
    def sanitizedImageName = imageName.replaceAll(/[<>:\"\/\\|?*,]/, '_')
    
    // Get or create project directory
    def project = getProject()
    def projectDir = null
    
    if (project != null) {
        def projectPath = project.getPath()
        if (projectPath != null) {
            def projectFile = projectPath.toFile()
            // If project path points to a .qpproj file, use its parent directory
            if (projectFile.isFile() && projectFile.getName().endsWith('.qpproj')) {
                projectDir = projectFile.getParentFile()
            } else if (projectFile.isDirectory()) {
                projectDir = projectFile
            } else {
                // Use parent directory as fallback
                projectDir = projectFile.getParentFile()
            }
        }
    }
    
    // Fallback to user home if project directory not found
    if (projectDir == null || !projectDir.exists()) {
        projectDir = new File(System.getProperty("user.home"), "QuPath_Results")
        println "Using fallback directory: ${projectDir.absolutePath}"
    }
    
    println "Project directory: ${projectDir.absolutePath}"
    
    // Create export folder WITHOUT timestamp (use EXPORT_FOLDER as-is)
    def exportDir = new File(projectDir, config.exportFolder)
    
    // Ensure directory exists
    if (!exportDir.exists()) {
        def created = exportDir.mkdirs()
        if (!created) {
            println "ERROR: Failed to create export directory: ${exportDir.absolutePath}"
            return
        }
    }
    println "Export directory: ${exportDir.absolutePath}"
    
    // Create TSV file with mode (Detection/Annotation) and optional timestamp in filename
    def outputMode = config.outputMethod  // "Detection" or "Annotation"
    def timestampStr = ""
    if (config.includeTimestamp) {
        timestampStr = "_" + LocalDateTime.now().format(DateTimeFormatter.ofPattern("yyyyMMdd_HHmmss"))
    }
    def tsvFile = new File(exportDir, "${sanitizedImageName.replaceAll(/\.[^\.]+$/, '')}_${outputMode}${timestampStr}_TSR_TIL_results.tsv")
    
    // Write header and data
    tsvFile.withWriter { writer ->
        def tab = "\t"
        
        // Write header
        def header = ["Image_Name", "ROI_Count", "Analysis_Mode"]
        
        // TSR Statistics
        header.addAll(["TSR_MAX", "TSR_MEAN", "TSR_MIN", "TSR_MEDIAN", "TSR_SD"])
        header.addAll(["Tissue_Percent_MEAN", "Tumor_Percent_MEAN", "Exclude_Percent_MEAN", "Exclude_Percent_MAX"])
        
        // TIL Statistics (if enabled)
        if (config.enableTILAnalysis) {
            header.addAll([
                "TIL_Count_MAX", "TIL_Count_MEAN", "TIL_Count_MIN", "TIL_Count_MEDIAN", "TIL_Count_SD",
                "Tumor_Cell_Count_MEAN", "Stroma_Cell_Count_MEAN", "Other_Cell_Count_MEAN",
                "eTILs_Percent_MAX", "eTILs_Percent_MEAN", "eTILs_Percent_MIN", "eTILs_Percent_MEDIAN", "eTILs_Percent_SD", "eTILs_n_ROIs",
                "etTILs_Percent_MAX", "etTILs_Percent_MEAN", "etTILs_Percent_MIN", "etTILs_Percent_MEDIAN", "etTILs_Percent_SD", "etTILs_n_ROIs",
                "esTILs_Percent_MAX", "esTILs_Percent_MEAN", "esTILs_Percent_MIN", "esTILs_Percent_MEDIAN", "esTILs_Percent_SD", "esTILs_n_ROIs",
                "eaTILs_per_mm2_MAX", "eaTILs_per_mm2_MEAN", "eaTILs_per_mm2_MIN", "eaTILs_per_mm2_MEDIAN", "eaTILs_per_mm2_SD", "eaTILs_n_ROIs",
                "easTILs_Percent_MAX", "easTILs_Percent_MEAN", "easTILs_Percent_MIN", "easTILs_Percent_MEDIAN", "easTILs_Percent_SD", "easTILs_n_ROIs",
                "TIL_Area_mm2_MAX", "TIL_Area_mm2_MEAN", "TIL_Area_mm2_MIN", "TIL_Area_mm2_MEDIAN", "TIL_Area_mm2_SD",
                "Stroma_Area_mm2_MAX", "Stroma_Area_mm2_MEAN", "Stroma_Area_mm2_MIN", "Stroma_Area_mm2_MEDIAN", "Stroma_Area_mm2_SD"
            ])
        }
        
        // Algorithm Parameters
        header.addAll([
            "Valid_ROIs", "Output_Method", "Circle_Diameter_mm", "Overlap_Ratio",
            "Min_Tumor_Percent", "Min_Tissue_Percent", "Max_Exclude_Percent",
            "TIL_Analysis_Enabled", "TIL_Analysis_Mode",
            "Avg_TIL_Diameter_um",
            "Tissue_Detection_Method", "Performance_Mode", "Advanced_Detection"
        ])
        
        // Advanced Detection Parameters (if enabled)
        if (config.useAdvancedDetection) {
            header.addAll([
                "Method1", "Method2", "Method3", "Central_Check",
                "Peripheral_Distance_Ratio", "Ellipse_Radius_Ratio",
                "Central_Radius_Ratio", "Central_Concentration_Limit",
                "Ring_Inner_Ratio", "Ring_Outer_Ratio",
                "Radial_Inner_Ratio", "Radial_Outer_Ratio",
                "Required_Ring_Sectors", "Required_Radial_Directions",
                "Min_Tumor_Area_um2", "Area_Condition"
            ])
        }
        
        header.addAll([
            "Tissue_Threshold", "Downsample",
            "Parallel_Processing", "Thread_Count", "Processing_Time_s"
        ])
        // appended columns
        def nStatCols = header.indexOf("Valid_ROIs")
        def statNames = { p -> ["MAX", "MEAN", "MIN", "MEDIAN", "SD"].collect { p + "_" + it } }
        def addHeader = ["BG_Percent_MEAN", "BG_Percent_MAX", "Necrosis_Percent_MEAN", "Necrosis_Percent_MAX"] +
                        statNames("sTIL_Count") + statNames("sTIL_AreaFrac_Percent") + statNames("TIL_AreaFrac_All_Percent") +
                        ["TIL_AreaFrac_n_ROIs", "Max_BG_Percent", "Max_Necrosis_Percent", "Effective_TIL_Area_um2",
                         "Min_Stroma_Fraction_TIL_Area", "Script_Version"]
        header.addAll(addHeader)
                
        writer.writeLine(header.join(tab))
        
        // Write data row
        def row = []
        row.add(imageName)
        row.add(validResults.size().toString())
        row.add(config.tilAnalysisMode)
        
        // Calculate and add statistics
        if (!validResults.isEmpty()) {
            // TSR Statistics
            def tsrValues = validResults.collect { it.tsr }
            def tsrMax = tsrValues.max()
            def tsrMin = tsrValues.min()
            def tsrMean = tsrValues.sum() / tsrValues.size()
            def tsrMedian = calculateMedian(tsrValues)
            def tsrSD = Math.sqrt(tsrValues.collect { (it - tsrMean) ** 2 }.sum() / tsrValues.size())
            
            row.add(String.format("%.4f", tsrMax))
            row.add(String.format("%.4f", tsrMean))
            row.add(String.format("%.4f", tsrMin))
            row.add(String.format("%.4f", tsrMedian))
            row.add(String.format("%.4f", tsrSD))
            
            // Tissue and Tumor percentages
            def tissuePercents = validResults.collect { it.tissuePercentage }
            def tumorPercents = validResults.collect { it.tumorPercentage }
            def excludePercents = validResults.collect { it.excludePercentage }
            row.add(String.format("%.2f", tissuePercents.sum() / tissuePercents.size()))
            row.add(String.format("%.2f", tumorPercents.sum() / tumorPercents.size()))
            row.add(String.format("%.2f", excludePercents.sum() / excludePercents.size()))
            row.add(String.format("%.2f", excludePercents.max()))
            
            // TIL Statistics (if enabled)
            if (config.enableTILAnalysis && validResults[0].tilMetrics != null) {
                // TIL Count
                def tilCounts = validResults.collect { it.tilMetrics.TILs_count as Double }
                def tilMean = tilCounts.sum() / tilCounts.size()
                row.add(tilCounts.max().round().toString())
                row.add(String.format("%.2f", tilMean))
                row.add(tilCounts.min().round().toString())
                row.add(String.format("%.0f", calculateMedian(tilCounts)))
                row.add(String.format("%.2f", Math.sqrt(tilCounts.collect { (it - tilMean) ** 2 }.sum() / tilCounts.size())))
                
                // Other cell counts
                def tumorCellCounts = validResults.collect { it.tilMetrics.Tumor_count as Double }
                def stromaCellCounts = validResults.collect { it.tilMetrics.Stroma_count as Double }
                def otherCellCounts = validResults.collect { it.tilMetrics.Other_count as Double }
                row.add(String.format("%.2f", tumorCellCounts.sum() / tumorCellCounts.size()))
                row.add(String.format("%.2f", stromaCellCounts.sum() / stromaCellCounts.size()))
                row.add(String.format("%.2f", otherCellCounts.sum() / otherCellCounts.size()))
                
                // eTILs, etTILs, esTILs, eaTILs, easTILs: statistics over the circles with a value (NA excluded) + number of those circles
                ['eTILs_percent', 'etTILs_percent', 'esTILs_percent', 'eaTILs_per_mm2', 'easTILs_percent'].each { k ->
                    def vals = validResults.collect { it.tilMetrics[k] as Double }
                    row.addAll(statsOrNA(vals, "%.2f"))
                    row.add(vals.count { it != null && !Double.isNaN(it as double) }.toString())
                }

                // TIL Area mm2
                def tilAreaMm2 = validResults.collect { it.tilMetrics.TIL_area_mm2 as Double }
                def tilAreaMean = tilAreaMm2.sum() / tilAreaMm2.size()
                row.add(String.format("%.6f", tilAreaMm2.max()))
                row.add(String.format("%.6f", tilAreaMean))
                row.add(String.format("%.6f", tilAreaMm2.min()))
                row.add(String.format("%.6f", calculateMedian(tilAreaMm2)))
                row.add(String.format("%.6f", Math.sqrt(tilAreaMm2.collect { (it - tilAreaMean) ** 2 }.sum() / tilAreaMm2.size())))
                
                def stromaAreaMm2 = validResults.collect { it.tilMetrics.Stroma_area_mm2 as Double }
                def stromaAreaMean = stromaAreaMm2.sum() / stromaAreaMm2.size()
                row.add(String.format("%.6f", stromaAreaMm2.max()))
                row.add(String.format("%.6f", stromaAreaMean))
                row.add(String.format("%.6f", stromaAreaMm2.min()))
                row.add(String.format("%.6f", calculateMedian(stromaAreaMm2)))
                row.add(String.format("%.6f", Math.sqrt(stromaAreaMm2.collect { (it - stromaAreaMean) ** 2 }.sum() / stromaAreaMm2.size())))
            }
        }
        
        // With 0 valid ROIs there are no statistics: pad with NA so that the parameter columns stay under their headers.
        while (row.size() < nStatCols) row.add("NA")

        // Algorithm Parameters
        row.add(validResults.size().toString())
        row.add(config.outputMethod)
        row.add(String.format("%.1f", config.circleDiameterMm))
        row.add(String.format("%.2f", config.overlapRatio))
        row.add(String.format("%.2f", config.minTumorPercentage))
        row.add(String.format("%.2f", config.minTissuePercentage))
        row.add(String.format("%.2f", config.maxExcludePercentage))
        row.add(config.enableTILAnalysis.toString())
        row.add(config.tilAnalysisMode)
        row.add(String.format("%.1f", config.averageTILDiameterMicrons))
        row.add(config.tissueDetectionMethod)
        row.add(config.fastApproximation ? "Fast_Approximation" : "Standard")
        row.add(config.useAdvancedDetection.toString())
        
        // Advanced Detection Parameters (if enabled)
        if (config.useAdvancedDetection) {
            row.add(config.useMethod1.toString())
            row.add(config.useMethod2.toString())
            row.add(config.useMethod3.toString())
            row.add(config.useCentralConcentrationCheck.toString())
            row.add(String.format("%.2f", config.peripheralDistanceRatio))
            row.add(String.format("%.2f", config.ellipseRadiusRatio))
            row.add(String.format("%.2f", config.centralRadiusRatio))
            row.add(String.format("%.2f", config.centralConcentrationLimit))
            row.add(String.format("%.2f", config.ringInnerRatio))
            row.add(String.format("%.2f", config.ringOuterRatio))
            row.add(String.format("%.2f", config.radialInnerRatio))
            row.add(String.format("%.2f", config.radialOuterRatio))
            row.add(config.requiredRingSectors.toString())
            row.add(config.requiredRadialDirections.toString())
            row.add(String.format("%.1f", config.minTumorAreaUm2))
            row.add(config.minTumorPercentage > 0 && config.minTumorAreaUm2 > 0 ? "AND" : "Single")
        }
        
        row.add(config.tissueThreshold.toString())
        row.add(String.format("%.1f", config.downsample))
        row.add(config.useParallelProcessing.toString())
        row.add(config.numThreads.toString())
        
        def endTime = System.currentTimeMillis()
        def elapsedSeconds = (endTime - startTime) / 1000.0
        row.add(String.format("%.2f", elapsedSeconds))

        // appended values
        if (!validResults.isEmpty()) {
            def bgP = validResults.collect { it.bgPercentage as double }
            def neP = validResults.collect { it.necrosisPercentage as double }
            row.add(String.format("%.2f", bgP.sum() / bgP.size())); row.add(String.format("%.2f", bgP.max()))
            row.add(String.format("%.2f", neP.sum() / neP.size())); row.add(String.format("%.2f", neP.max()))
        } else {
            4.times { row.add("NA") }
        }
        if (!validResults.isEmpty() && config.enableTILAnalysis && validResults[0].tilMetrics != null) {
            row.addAll(statsOrNA(validResults.collect { it.tilMetrics.sTILs_count as Double }, "%.2f"))
            row.addAll(statsOrNA(validResults.collect { it.tilMetrics.sTIL_area_fraction_percent as Double }, "%.4f"))
            row.addAll(statsOrNA(validResults.collect { it.tilMetrics.TIL_area_fraction_all_percent as Double }, "%.4f"))
            row.add(validResults.count { (it.tilMetrics.TIL_area_fraction_eligible as int) == 1 }.toString())
        } else {
            16.times { row.add("NA") }
        }
        row.add(String.format("%.2f", config.maxBgPercentage))
        row.add(String.format("%.2f", config.maxNecrosisPercentage))
        row.add(String.format("%.4f", config.effectiveTilAreaUm2))
        row.add(String.format("%.4f", config.minStromaFractionForTilArea))
        row.add("1.1.0")
        if (row.size() != header.size()) {
            throw new IllegalStateException("TSV row has ${row.size()} fields but header has ${header.size()}")
        }

        writer.writeLine(row.join(tab))
    }
    
    println "Results exported to: ${tsvFile.absolutePath}"
    println "Format: Tab-separated values (TSV) with comprehensive statistics"
    
    // Also display statistics in console if enabled
    if (config.calculateStatistics && !validResults.isEmpty()) {
        println "=========================================="
        println "Statistics Summary:"
        println "=========================================="
        
        // Recalculate statistics for console output
        def tsrValuesForDisplay = validResults.collect { it.tsr }
        def tsrMaxDisplay = tsrValuesForDisplay.max()
        def tsrMinDisplay = tsrValuesForDisplay.min()
        def tsrMeanDisplay = tsrValuesForDisplay.sum() / tsrValuesForDisplay.size()
        def tsrMedianDisplay = calculateMedian(tsrValuesForDisplay)
        def tsrSDDisplay = Math.sqrt(tsrValuesForDisplay.collect { (it - tsrMeanDisplay) ** 2 }.sum() / tsrValuesForDisplay.size())
        
        println "TSR - MAX: ${String.format('%.4f', tsrMaxDisplay)}, MEAN: ${String.format('%.4f', tsrMeanDisplay)}, MEDIAN: ${String.format('%.4f', tsrMedianDisplay)}, MIN: ${String.format('%.4f', tsrMinDisplay)}, SD: ${String.format('%.4f', tsrSDDisplay)}"
        
        if (config.enableTILAnalysis && validResults[0].tilMetrics != null) {
            def tilCounts = validResults.collect { it.tilMetrics.TILs_count as Double }
            def tilMean = tilCounts.sum() / tilCounts.size()
            def tilMedian = calculateMedian(tilCounts)
            println "TIL Count - MAX: ${tilCounts.max().round()}, MEAN: ${tilMean.round(2)}, MEDIAN: ${tilMedian.round()}, MIN: ${tilCounts.min().round()}"
            
            ['eTILs_percent': 'eTILs %', 'easTILs_percent': 'easTILs %'].each { k, lab ->
                def s = statsOrNA(validResults.collect { it.tilMetrics[k] as Double }, '%.2f')
                def n = validResults.count { def v = it.tilMetrics[k]; v != null && !Double.isNaN(v as double) }
                println "${lab} - MAX: ${s[0]}, MEAN: ${s[1]}, MEDIAN: ${s[3]}, MIN: ${s[2]} (circles with a value: ${n})"
            }

            if (validResults[0].tilMetrics.containsKey('TIL_area_mm2')) {
                println "  Note: easTILs uses ${config.effectiveTilAreaUm2} µm² per TIL and the stroma annotation area (NA below the stroma floor)"
            }
        }
        
        println "----------------------------------------"
        println "Total valid ROIs analyzed: ${validResults.size()}"
        if (config.outputMethod == "Annotation") {
            println "Output: Best annotations (TSR_MAX${config.enableTILAnalysis ? ' + easTIL_MAX' : ''}) per tissue region"
        } else if (config.outputMethod == "Detection") {
            println "Output: ${validResults.size()} detection objects for heatmap"
        }
    } else if (validResults.isEmpty()) {
        println "=========================================="
        println "Statistics Summary:"
        println "=========================================="
        println "No valid ROIs found - no statistics available"
        println "Possible reasons:"
        println "  - Min Tumor %: ${config.minTumorPercentage}% may be too high"
        println "  - Min Tissue %: ${config.minTissuePercentage}% may be too high"
        if (config.minTumorAreaUm2 > 0) {
            println "  - ★ 4-SIDE DETECTION: Min Tumor Area = ${config.minTumorAreaUm2} μm²"
            println "    This is VERY STRICT - ALL 4 quadrants must have >= ${config.minTumorAreaUm2} μm² tumor"
            println "    Consider reducing this value or setting to 0 to disable"
            if (config.minTumorPercentage == 0) {
                println "    (Currently using ONLY area criterion since Min Tumor % = 0)"
            }
        }
        if (config.useAdvancedDetection) {
            println "  - Advanced Detection is filtering all ROIs"
            println "    Consider disabling Advanced Detection or adjusting its parameters"
        }
        println "  - Circle diameter (${config.circleDiameterMm} mm) may not match tissue size"
        println "  - Check tissue and tumor annotations exist and have correct class names"
    }
}

// Display modes that do not run the analysis
if (!(FIG.mode in ['ANALYSIS', 'ANALYSIS_AND_DISPLAY'])) { figMain(config, FIG); return }

// =====================================================
// RUN ANALYSIS
// =====================================================

runIntegratedAnalysis(config)

println "TSR & TIL Analysis completed!"
println "Output Method: ${OUTPUT_METHOD}"
if (OUTPUT_METHOD == "Annotation") {
    println "Created best TSR and easTIL circles per tissue region"
} else if (OUTPUT_METHOD == "Detection") {
    println "Created all circles as detections"
    println "Use 'Measure' -> 'Show measurements' -> 'Show measurement maps' to visualize TSR heatmap"
}
println "This is a single-image processing script."
println "Use 'Run for Project' in QuPath to apply this script to multiple images."
println "Each image will be processed and saved independently."

// =====================================================
// Per-ROI CSV: one row per valid ROI (output only)
// =====================================================

void exportPerROI(validResults, config, imageData) {
    def server = imageData.getServer()
    def imageName = server.getMetadata().getName()
    def pw = server.getPixelCalibration().getPixelWidthMicrons()
    def ph = server.getPixelCalibration().getPixelHeightMicrons()
    def projectDir = getProject().getPath().toFile().getParentFile()
    def outDir = new File(projectDir, config.exportFolder + "_perROI")
    outDir.mkdirs()
    def safe = imageName.replaceAll(/[<>:\"\/\\|?*,]/, '_').replaceAll(/\.[^\.]+$/, '')
    def f = new File(outDir, safe + "_perROI.csv")
    def tilKeys = ["TILs_count", "Tumor_count", "Stroma_count", "Other_count", "Total_count",
                   "TILs_inTumor_count",
                   "eTILs_percent", "etTILs_percent", "esTILs_percent", "eaTILs_per_mm2", "easTILs_percent",
                   "TIL_area_mm2", "Stroma_area_mm2", "Region_area_mm2",
                   "sTILs_count", "sTIL_area_fraction_percent", "TIL_area_fraction_all_percent", "TIL_area_fraction_eligible"]
    def rows = validResults.collect { r -> [r.roi.getCentroidX(), r.roi.getCentroidY(), r] }.sort { a, b -> a[1] <=> b[1] ?: a[0] <=> b[0] }
    def q = { s -> '"' + s.toString().replace('"', '""') + '"' }
    def fmt = { v -> (v == null || Double.isNaN(v as double)) ? "" : String.format(java.util.Locale.ROOT, "%.10g", v as double) }
    f.withWriter("UTF-8") { w ->
        w.writeLine((["Image_Name", "ROI_index", "Circle_Diameter_mm", "Overlap_Ratio", "Max_Exclude_Percent", "Max_BG_Percent",
                      "Max_Necrosis_Percent", "Avg_TIL_Diameter_um", "Effective_TIL_Area_um2", "Min_Stroma_Fraction_TIL_Area",
                      "pixel_um", "center_x_px", "center_y_px", "circle_area_px",
                      "tissue_area_px", "tumor_area_px", "excluded_area_px", "stroma_area_px",
                      "tissue_pct", "tumor_pct", "exclude_pct", "bg_pct", "necrosis_pct", "TSR"] + tilKeys).join(","))
        rows.eachWithIndex { row, i ->
            def r = row[2]
            def m = r.tilMetrics ?: [:]
            def vals = [q(imageName), i + 1, config.circleDiameterMm, config.overlapRatio, config.maxExcludePercentage, config.maxBgPercentage,
                        config.maxNecrosisPercentage, config.averageTILDiameterMicrons, config.effectiveTilAreaUm2, config.minStromaFractionForTilArea,
                        fmt(Math.sqrt(pw * ph)), fmt(row[0]), fmt(row[1]), fmt(r.roi.getArea()),
                        fmt(r.tissueArea), fmt(r.tumorArea), fmt(r.excludedArea), fmt(r.stromaArea),
                        fmt(r.tissuePercentage), fmt(r.tumorPercentage), fmt(r.excludePercentage), fmt(r.bgPercentage), fmt(r.necrosisPercentage),
                        fmt(r.tsr)] +
                       tilKeys.collect { k -> fmt(m.containsKey(k) ? m[k] : 0) }
            w.writeLine(vals.join(","))
        }
    }
    println "Per-ROI CSV exported to: ${f.absolutePath} (${rows.size()} rows)"
}

// Figure display after the analysis (RUN_MODE = "ANALYSIS_AND_DISPLAY")
if (FIG.mode == 'ANALYSIS_AND_DISPLAY') figMain(config, FIG)

// =====================================================
// FIGURE DISPLAY FUNCTIONS (read the hierarchy, add / remove FIG_ objects only)
// =====================================================

int figRgb(String hex) { Integer.parseInt(hex.replace('#', ''), 16) }

boolean figIsFig(def o) {
    def c = o.getPathClass()?.toString()
    return (c != null && c.startsWith('FIG_')) || (o.getMetadata() != null && o.getMetadata().containsKey('fig_display'))
}

def figObj(ROI roi, String cls, Map FIG, String name = null) {
    def o = PathObjects.createAnnotationObject(roi, PathClass.fromString(cls))
    def hex = FIG.colors[cls] ?: FIG.colors[cls.replace('FIG_out_', 'FIG_')] ?: '#191919'   // outside-circle classes reuse the inside colours
    int c = figRgb(hex)
    o.setColor((c >> 16) & 255, (c >> 8) & 255, c & 255)
    if (name != null) o.setName(name)
    o.setLocked(true)
    o.getMetadata().put('fig_display', '1')
    return o
}

// outline (polyline) copies so that only real areas are filled when "fill annotations" is on
List figOutlines(def geometry, String cls, Map FIG) {
    def out = []
    def b = geometry.getBoundary()
    for (int i = 0; i < b.getNumGeometries(); i++) {
        def ls = b.getGeometryN(i)
        def pts = ls.getCoordinates().collect { new qupath.lib.geom.Point2(it.x, it.y) }
        if (pts.size() >= 2) out << figObj(ROIs.createPolylineROI(pts, ImagePlane.getDefaultPlane()), cls, FIG)
    }
    return out
}

def figPoints(List recs, String cls, Map FIG) {
    if (recs.isEmpty()) return null
    return figObj(ROIs.createPointsROI(recs.collect { new qupath.lib.geom.Point2(it.x as double, it.y as double) }, ImagePlane.getDefaultPlane()), cls, FIG)
}

List figDiscs(List recs, double diamUm, double pw, String cls, Map FIG) {
    double r = diamUm / 2.0 / pw
    return recs.collect { figObj(ROIs.createEllipseROI((it.x as double) - r, (it.y as double) - r, 2 * r, 2 * r, ImagePlane.getDefaultPlane()), cls, FIG) }
}

void figSetViewer(List<String> classes, boolean hide, Boolean fill, boolean names) {
    try {
        def gui = qupath.lib.gui.QuPathGUI.getInstance()
        def v = gui?.getViewer()
        if (v == null) { println "[FIGURE] no QuPath viewer (headless run): viewer settings not changed"; return }
        def o = v.getOverlayOptions()
        classes.each { o.setPathClassHidden(PathClass.fromString(it), hide) }
        if (fill != null) o.setFillAnnotations(fill)
        if (names) o.setShowNames(true)
        v.repaint()
        println "[FIGURE] viewer: ${hide ? 'hidden' : 'shown'} classes ${classes}; fill annotations ${fill}; show names ${names}"
    } catch (Throwable e) {
        println "[FIGURE] could not change viewer settings (${e.class.simpleName}: ${e.message}); objects are drawn anyway"
    }
}

Map figRegions(def hierarchy, IntegratedConfig config) {
    def ann = hierarchy.getAnnotationObjects().findAll { !(it.getROI() instanceof PointsROI) && !figIsFig(it) }
    def ofCls = { String c -> ann.findAll { it.getPathClass()?.toString()?.equalsIgnoreCase(c) } }
    return [tissue: ann.findAll { it.getROI().getArea() >= 10000 && it.getPathClass()?.toString()?.equalsIgnoreCase(config.tissueClassName) },  // as runIntegratedAnalysis
            tissueAll: ofCls(config.tissueClassName),                                                                                         // as the stromal TIL area fraction rule
            tumor: ofCls(config.tumorClassName),
            excl: ann.findAll { def c = it.getPathClass()?.toString(); config.excludeClasses.any { e -> c?.equalsIgnoreCase(e) } }]
}

// Measures one circle with the analysis rules: area terms as in runIntegratedAnalysis (tissue = sum over Tissue annotations
// of area >= 10000 px, tumour = the single Tumor annotation with the largest overlap, excluded = sum over BG / Necrosis),
// eligibility checks as in processBatch, TIL metrics from collectCells + analyzeTILs (same functions), stromal-TIL area
// fraction as in tilAreaFractions (stromal TIL = inside Tissue, outside Tumor / BG / Necrosis).
Map figMeasure(ROI roi, Map R, def hierarchy, def imageData, IntegratedConfig config, Map FIG) {
    def server = imageData.getServer()
    double pw = server.getPixelCalibration().getPixelWidthMicrons(), ph = server.getPixelCalibration().getPixelHeightMicrons()
    def g = roi.getGeometry()
    double tissueArea = 0, tumorArea = 0, excludedArea = 0
    PathAnnotationObject tumor = null
    R.tissue.each { t -> def tg = t.getROI().getGeometry(); if (tg.intersects(g)) tissueArea += tg.intersection(g).getArea() }
    R.tumor.each { t -> def tg = t.getROI().getGeometry(); if (tg.intersects(g)) { double a = tg.intersection(g).getArea(); if (a > tumorArea) { tumorArea = a; tumor = t } } }
    R.excl.each { e -> def eg = e.getROI().getGeometry(); if (eg.intersects(g)) excludedArea += eg.intersection(g).getArea() }
    double totalArea = roi.getArea()
    double tissuePct = (tissueArea / totalArea) * 100
    double tumorPct = tissueArea > 0 ? (tumorArea / tissueArea) * 100 : 0
    double exclPct = tissueArea > 0 ? (excludedArea / tissueArea) * 100 : 0
    double stromaArea = tissueArea - tumorArea - excludedArea
    double tsr = (tissueArea - excludedArea) > 0 ? stromaArea / (tissueArea - excludedArea) : 0
    double cx = roi.getCentroidX(), cy = roi.getCentroidY()
    // eligibility (processBatch order)
    def fail = []
    if (tissuePct < config.minTissuePercentage) fail << 'tissue<min'
    if (config.minTumorPercentage > 0 && tumorPct < config.minTumorPercentage) fail << 'tumour<min'
    if (config.maxExcludePercentage > 0 && exclPct > config.maxExcludePercentage) fail << 'excluded>max'
    if (config.minTumorAreaUm2 > 0) {
        double radius = roi.getBoundsWidth() / 2.0, pd = radius * 0.65, er = radius * 0.35
        int pass = 0
        [[cx + pd, cy], [cx - pd, cy], [cx, cy + pd], [cx, cy - pd]].each { q ->
            def eg = ROIs.createEllipseROI(q[0] - er, q[1] - er, er * 2, er * 2, ImagePlane.getDefaultPlane()).getGeometry()
            double qa = 0
            R.tumor.each { t -> def tg = t.getROI().getGeometry(); if (tg.intersects(eg)) { try { qa += tg.intersection(eg).getArea() } catch (Exception e) { qa += 0 } } }
            if (qa * pw * ph >= config.minTumorAreaUm2) pass++
        }
        if (pass < 4) fail << "4-side(${pass}/4)"
    }
    if (config.useAdvancedDetection && !validateWithAdvancedDetection(roi, tumorArea, R.tumor, config, imageData)) fail << 'advanced'
    if (stromaArea < 0) fail << 'stroma<0'
    // TIL metrics with the script's own functions
    def cells = collectCells(roi, hierarchy, config)
    Map til
    if (!cells.isEmpty()) {
        til = analyzeTILs(cells, tumor, PathObjects.createAnnotationObject(roi), tissueArea - excludedArea, config, hierarchy, imageData, stromaArea)
    } else {
        til = [TILs_count: 0, Tumor_count: 0, Stroma_count: 0, Other_count: 0, Total_count: 0, Stroma_area_mm2: stromaArea * pw * ph / 1000000.0] +
              baiTILMetrics(0, 0, 0, (tissueArea - excludedArea) * pw * ph, stromaArea * pw * ph, totalArea * pw * ph, config)
    }
    // the same cell grouping as analyzeTILs, kept for drawing
    def immune = config.immuneCellClass.split(',').collect { it.trim().toLowerCase() }
    def other = config.otherCellClass.split(',').collect { it.trim().toLowerCase() }
    def tils = [], tumCells = [], strCells = [], othCells = []
    cells.each { c ->
        def cc = c.getPathClass()?.toString()?.toLowerCase()
        if (!cc) return
        if (immune.any { cc.contains(it) }) tils << c
        else if (cc.contains(config.tumorCellClass.toLowerCase())) tumCells << c
        else if (cc.contains(config.stromaCellClass.toLowerCase())) strCells << c
        else if (other.any { cc.contains(it) }) othCells << c
    }
    double p2m = Math.sqrt(pw * ph)
    def loc = { list -> list.collect { new org.locationtech.jts.algorithm.locate.IndexedPointInAreaLocator(it.getROI().getGeometry()) } }
    def Lt = loc(R.tissueAll), Lu = loc(R.tumor), Le = loc(R.excl)
    def EXT = org.locationtech.jts.geom.Location.EXTERIOR
    def xy = { c -> [x: c.getROI().getCentroidX(), y: c.getROI().getCentroidY()] }
    def recs = tils.collect { t ->
        def p = xy(t); def co = new org.locationtech.jts.geom.Coordinate(p.x, p.y)
        boolean inT = tumor != null && tumor.getROI().contains(p.x, p.y)
        boolean ta = Lu.any { it.locate(co) != EXT }
        boolean sv = Lt.any { it.locate(co) != EXT } && !ta && !Le.any { it.locate(co) != EXT }
        p + [plasma: t.getPathClass().toString().toLowerCase().contains(FIG.plasmaKey), inTumor: inT, stromalArea: sv, inTumAny: ta]
    }
    int nS = recs.count { it.stromalArea }
    double stromaUm2 = stromaArea * pw * ph, circUm2 = totalArea * pw * ph
    boolean el = stromaUm2 > 0 && stromaUm2 >= FIG.floor * circUm2
    double sfrac = el ? 100.0 * nS * FIG.a / stromaUm2 : Double.NaN
    double afrac = el ? 100.0 * (til.TILs_count as double) * FIG.a / stromaUm2 : Double.NaN
    // consistency of the drawn counts with the script's percentages
    def chk = []
    def same = { double a, double b -> (Double.isNaN(a) && Double.isNaN(b)) || Math.abs(a - b) <= 1e-9 * Math.max(1.0, Math.abs(b)) }
    def drawn = baiTILMetrics(recs.size(), tumCells.size(), recs.size() + tumCells.size() + strCells.size() + othCells.size(),
                              (tissueArea - excludedArea) * pw * ph, stromaArea * pw * ph, totalArea * pw * ph, config)
    ['eTILs_percent', 'etTILs_percent', 'esTILs_percent', 'eaTILs_per_mm2', 'easTILs_percent'].each { k ->
        if (!same(drawn[k] as double, til[k] as double)) chk << k
    }
    if (recs.size() != (til.TILs_count as int)) chk << 'TILs_count'
    def M = [center_x_px: cx, center_y_px: cy, TSR: tsr, tissue_pct: tissuePct, tumor_pct: tumorPct, exclude_pct: exclPct,
             eligible: fail.isEmpty() ? 1 : 0,
             TILs_count: til.TILs_count, Tumor_count: til.Tumor_count, Stroma_count: til.Stroma_count, Other_count: til.Other_count,
             Total_count: til.Total_count,
             eTILs_percent: til.eTILs_percent, etTILs_percent: til.etTILs_percent, esTILs_percent: til.esTILs_percent,
             eaTILs_per_mm2: til.eaTILs_per_mm2, easTILs_percent: til.easTILs_percent, TIL_area_mm2: til.TIL_area_mm2,
             Stroma_area_mm2: til.Stroma_area_mm2, Region_area_mm2: til.Region_area_mm2, sTILs_count: nS, sTIL_area_fraction_percent: sfrac, TIL_area_fraction_all_percent: afrac,
             n_lymphocyte_stromal: recs.count { !it.plasma && !it.inTumor }, n_plasma_stromal: recs.count { it.plasma && !it.inTumor },
             n_lymphocyte_intratumoral: recs.count { !it.plasma && it.inTumor }, n_plasma_intratumoral: recs.count { it.plasma && it.inTumor }]
    return [M: M, fail: fail, chk: chk, roi: roi, tumor: tumor, recs: recs, tumCells: tumCells.collect { xy(it) },
            strCells: strCells.collect { xy(it) }, othCells: othCells.collect { xy(it) }, pw: pw, p2m: p2m, stromaUm2: stromaUm2]
}

String figF(def v, int d) { (v == null || (v instanceof Double && ((Double) v).isNaN())) ? 'NA' : String.format(Locale.ROOT, "%,.${d}f", v as double) }
String figI(def v) { String.format(Locale.ROOT, '%,d', (v as double) as long) }

// ALL-view label parts from FIG_LABEL_METRICS (values of the circle; NA when missing)
List<String> figLabelAllowed() { ['TSR', 'eTILs', 'etTILs', 'esTILs', 'eaTILs', 'easTILs', 'sTIL_AreaFrac'] }
List<String> figLabelParts(Map M, Map FIG) {
    int d = FIG.labelDecimals as int
    def pct = { v -> def t = figF(v, d); t == 'NA' ? t : t + '%' }
    return (FIG.labelMetrics ?: []).collect { String k ->
        switch (k) {
            case 'TSR': return "TSR ${figF(M.TSR, 2)}"
            case 'eTILs': return "eTILs ${pct(M.eTILs_percent)}"
            case 'etTILs': return "etTILs ${pct(M.etTILs_percent)}"
            case 'esTILs': return "esTILs ${pct(M.esTILs_percent)}"
            case 'eaTILs': def t = figF(M.eaTILs_per_mm2, 0); return "eaTILs ${t == 'NA' ? t : t + '/mm²'}"
            case 'easTILs': return "easTILs ${pct(M.easTILs_percent)}"
            case 'sTIL_AreaFrac': return "stromal TIL area ${pct(M.sTIL_area_fraction_percent)}"
            default: throw new IllegalArgumentException("FIG_LABEL_METRICS: unknown metric '${k}' (allowed: ${figLabelAllowed().join(', ')})")
        }
    }
}

String figLabel(String view, String kind, Map m, IntegratedConfig config, Map FIG) {
    def M = m.M
    switch (view) {
        case 'eTILs': return "eTILs = ${figF(M.eTILs_percent, 2)}% (TILs ${figI(M.TILs_count)} / (tumour cells ${figI(M.Tumor_count)} + TILs ${figI(M.TILs_count)}))"
        case 'etTILs': return "etTILs = ${figF(M.etTILs_percent, 2)}% (TILs ${figI(M.TILs_count)} / all cells ${figI(M.Total_count)})"
        case 'esTILs': return "esTILs = ${figF(M.esTILs_percent, 2)}% (TILs ${figI(M.TILs_count)} / (all cells ${figI(M.Total_count)} - tumour cells ${figI(M.Tumor_count)}))"
        case 'eaTILs': return "eaTILs = ${figF(M.eaTILs_per_mm2, 1)} /mm² (TILs ${figI(M.TILs_count)} / region area ${figF(M.Region_area_mm2, 4)} mm²)"
        case 'easTILs': return "easTILs = ${figF(M.easTILs_percent, 2)}% (TILs ${figI(M.TILs_count)} × ${figF(FIG.a, 2)} µm² / stroma area ${figF(m.stromaUm2, 0)} µm²)" +
                               (Double.isNaN(M.easTILs_percent as double) ? ' [stroma < 10% of circle]' : '')
        case 'sTIL_AreaFrac': return "stromal TIL area fraction = ${figF(M.sTIL_area_fraction_percent, 2)}% (stromal TILs ${figI(M.sTILs_count)} × ${figF(FIG.a, 2)} µm² / stroma area ${figF(m.stromaUm2, 0)} µm²)" +
                                     (Double.isNaN(M.sTIL_area_fraction_percent as double) ? ' [stroma < 10% of circle]' : '')
        default: return ([kind] + figLabelParts(M, FIG)).join(' | ') + (FIG.outside ? ' (values: inside circle only)' : '')
    }
}

List figDraw(String view, String kind, Map m, IntegratedConfig config, Map FIG, String circleCls) {
    def objs = []
    def recs = m.recs
    def add = { o -> if (o != null) objs << o }
    double pw = m.pw
    // circle outline (carries the name and all measurements) + a label point just above the circle
    def outl = figOutlines(m.roi.getGeometry(), circleCls, FIG)
    def circ = outl[0]
    circ.setName(kind)
    def ml = circ.getMeasurementList()
    m.M.each { k, v -> ml.put(k as String, v as double) }
    ml.close()
    circ.getMetadata().put('fig_kind', kind)
    objs.addAll(outl)
    double r = m.roi.getBoundsHeight() / 2.0
    add(figObj(ROIs.createPointsROI(m.M.center_x_px as double, (m.M.center_y_px as double) - r - 60.0 / pw, ImagePlane.getDefaultPlane()), circleCls, FIG, figLabel(view, kind, m, config, FIG)))
    def regionGeom = { R ->   // tissue - BG / necrosis inside the circle (= region area A)
        def g = m.roi.getGeometry()
        def t = R.tissue.collect { it.getROI().getGeometry() }.findAll { it.intersects(g) }
        if (t.isEmpty()) return null
        def s = t.collect { it.intersection(g) }.inject { a, b -> a.union(b) }
        R.excl.each { e -> def eg = e.getROI().getGeometry(); if (eg.intersects(s)) s = s.difference(eg) }
        return s
    }
    def stromaGeom = { R ->
        def g = m.roi.getGeometry()
        def t = R.tissue.collect { it.getROI().getGeometry() }.findAll { it.intersects(g) }
        if (t.isEmpty()) return null
        def s = t.collect { it.intersection(g) }.inject { a, b -> a.union(b) }
        if (m.tumor != null) s = s.difference(m.tumor.getROI().getGeometry())
        R.excl.each { e -> def eg = e.getROI().getGeometry(); if (eg.intersects(s)) s = s.difference(eg) }
        return s
    }
    switch (view) {
        case 'eTILs':
        case 'etTILs':
        case 'esTILs':
            def den = view == 'eTILs' ? m.tumCells : (view == 'etTILs' ? (m.tumCells + m.strCells + m.othCells) : (m.strCells + m.othCells))
            add(figPoints(den, 'FIG_den', FIG))
            add(figPoints(recs, 'FIG_num', FIG))
            break
        case 'eaTILs':
            def rg = regionGeom(m.R); if (rg != null && !rg.isEmpty()) add(figObj(GeometryTools.geometryToROI(rg, ImagePlane.getDefaultPlane()), 'FIG_region_area', FIG))
            add(figPoints(recs, 'FIG_num', FIG))
            break
        case 'easTILs':
            def sg1 = stromaGeom(m.R); if (sg1 != null && !sg1.isEmpty()) add(figObj(GeometryTools.geometryToROI(sg1, ImagePlane.getDefaultPlane()), 'FIG_stroma_area', FIG))
            objs.addAll(figDiscs(recs, Math.sqrt(FIG.a / Math.PI) * 2.0, pw, 'FIG_num', FIG))
            break
        case 'sTIL_AreaFrac':
            def sg2 = stromaGeom(m.R); if (sg2 != null && !sg2.isEmpty()) add(figObj(GeometryTools.geometryToROI(sg2, ImagePlane.getDefaultPlane()), 'FIG_stroma_area', FIG))
            add(figPoints(recs.findAll { !it.stromalArea }, 'FIG_notcounted', FIG))
            objs.addAll(figDiscs(recs.findAll { it.stromalArea }, Math.sqrt(FIG.a / Math.PI) * 2.0, pw, 'FIG_num', FIG))
            break
        default:   // ALL
            objs.addAll(figTilPoints(recs, 'FIG_', pw, FIG))
            if (FIG.other) { add(figPoints(m.tumCells, 'FIG_tumorcell', FIG)); add(figPoints(m.strCells, 'FIG_stromacell', FIG)); add(figPoints(m.othCells, 'FIG_othercell', FIG)) }
    }
    return objs
}

// ALL view group of one TIL record: 'stroma' | 'tumor' | 'excl'
//   TUMOR_ANNOTATION rule: intratumoral = inside the tumour annotation, everything else stromal (incl. BG / necrosis)
//   STROMA_AREA rule: stromal = inside Tissue and outside Tumor/BG/Necrosis (sTIL_AreaFrac rule); intratumoral = inside a Tumor annotation;
//                the rest (BG, necrosis, outside tissue) = 'excl' (grey)
String figTilGroup(Map r, Map FIG) {
    if (FIG.stromalRule == 'STROMA_AREA') return r.stromalArea ? 'stroma' : (r.inTumAny ? 'tumor' : 'excl')
    return r.inTumor ? 'tumor' : 'stroma'
}

// TIL points of the ALL view (4 colours + grey for STROMA_AREA 'excl'), one multipoint object per colour; optional white rings
List figTilPoints(List recs, String prefix, double pw, Map FIG) {
    def objs = []
    def g = recs.groupBy { (it.plasma ? 'P_' : 'L_') + figTilGroup(it, FIG) }
    def cls = [L_stroma: 'L_stroma', P_stroma: 'P_stroma', L_tumor: 'L_tumor', P_tumor: 'P_tumor', L_excl: 'TIL_excluded', P_excl: 'TIL_excluded']
    if ((FIG.halo as double) > 0) {
        if (recs.size() <= (FIG.haloMax as int)) objs.addAll(figDiscs(recs, FIG.halo as double, pw, prefix + 'halo', FIG))
        else println "[FIGURE] ${recs.size()} TIL points > FIG_HALO_MAX ${FIG.haloMax}: no white rings for ${prefix == 'FIG_' ? 'the circle' : 'the outside points'}"
    }
    ['L_stroma', 'P_stroma', 'L_tumor', 'P_tumor'].each { k -> def o = figPoints(g[k] ?: [], prefix + cls[k], FIG); if (o != null) objs << o }
    def ex = (g['L_excl'] ?: []) + (g['P_excl'] ?: [])
    def oe = figPoints(ex, prefix + 'TIL_excluded', FIG); if (oe != null) objs << oe
    return objs
}

// Lymphocytes / plasma cells OUTSIDE the target circles, classified with the same rule; display only (not in any value)
List figOutside(List targets, Map R, def hierarchy, IntegratedConfig config, Map FIG, double d, double pw) {
    long t0 = System.currentTimeMillis()
    def circles = targets.collect { it[0] }
    String scope = FIG.outsideScope
    def rect = null
    if (scope == 'VIEW') {
        try { rect = qupath.lib.gui.QuPathGUI.getInstance()?.getViewer()?.getDisplayedRegionShape()?.getBounds2D() } catch (Throwable e) { rect = null }
        if (rect == null) { println '[FIGURE] FIG_OUTSIDE_SCOPE = VIEW needs the QuPath viewer; using RADIUS'; scope = 'RADIUS' }
    }
    double rr = (FIG.outsideRadiusD as double) * d
    def centres = circles.collect { [it.getCentroidX(), it.getCentroidY()] }
    def inScope = scope == 'IMAGE' ? { x, y -> true } :
                  (scope == 'VIEW' ? { x, y -> rect.contains(x, y) } : { x, y -> centres.any { c -> Math.hypot(x - c[0], y - c[1]) <= rr } })
    def immune = config.immuneCellClass.split(',').collect { it.trim().toLowerCase() }
    def loc = { list -> list.collect { new org.locationtech.jts.algorithm.locate.IndexedPointInAreaLocator(it.getROI().getGeometry()) } }
    def Lt = loc(R.tissueAll), Lu = loc(R.tumor), Le = loc(R.excl)
    def EXT = org.locationtech.jts.geom.Location.EXTERIOR
    def cand = hierarchy.getDetectionObjects() + hierarchy.getAnnotationObjects().findAll { it.getROI() instanceof PointsROI && !figIsFig(it) }
    def recs = []
    cand.each { c ->
        def cc = c.getPathClass()?.toString()?.toLowerCase()
        if (!cc || !immune.any { cc.contains(it) }) return
        double x = c.getROI().getCentroidX(), y = c.getROI().getCentroidY()
        if (!inScope(x, y) || circles.any { it.contains(x, y) }) return
        def co = new org.locationtech.jts.geom.Coordinate(x, y)
        boolean ta = Lu.any { it.locate(co) != EXT }
        boolean sv = Lt.any { it.locate(co) != EXT } && !ta && !Le.any { it.locate(co) != EXT }
        recs << [x: x, y: y, plasma: cc.contains(FIG.plasmaKey), inTumor: ta, inTumAny: ta, stromalArea: sv]
    }
    def objs = figTilPoints(recs, 'FIG_out_', pw, FIG)
    objs.each { it.getMetadata().put('fig_outside', '1') }
    def n = recs.countBy { (it.plasma ? 'plasma ' : 'lymphocyte ') + figTilGroup(it, FIG) }
    println "[FIGURE] outside the circle(s), display only: ${recs.size()} TIL points (scope ${scope}${scope == 'RADIUS' ? ' ' + FIG.outsideRadiusD + ' D' : ''}) ${n}; ${System.currentTimeMillis() - t0} ms"
    return objs
}

// GUI display preferences (QuPath, persistent): point radius, annotation line thickness and name font size. Set while FIG_ objects are shown; the previous
// values are stored on the FIG_ objects (metadata) and restored by CLEAR or by a later run with the setting 0.
void figViewerPrefs(Map prev, List objs, Map FIG) {
    try {
        if (qupath.lib.gui.QuPathGUI.getInstance() == null) return
        def items = [[key: 'fig_prev_point_radius', prop: qupath.lib.gui.prefs.PathPrefs.pointRadiusProperty(), want: FIG.pointRadius as double, asInt: true],
                     [key: 'fig_prev_line_thickness', prop: qupath.lib.gui.prefs.PathPrefs.annotationStrokeThicknessProperty(), want: FIG.lineThickness as double, asInt: false],
                     [key: 'fig_prev_label_font', prop: qupath.lib.gui.QuPathGUI.getInstance().getOverlayOptions().fontSizeProperty(), want: (FIG.labelFont ?: 0) as double, asInt: false]]
        items.each { it2 ->
            def p = prev[it2.key]
            if (it2.want > 0 && objs != null) {
                def keep = p != null ? p : it2.prop.get().toString()
                objs.each { it.getMetadata().put(it2.key, keep.toString()) }
                if (it2.asInt) it2.prop.set(it2.want as int) else it2.prop.set(it2.want as float)
                println "[FIGURE] viewer ${it2.key - 'fig_prev_'} ${it2.want} (previous ${keep}, restored by CLEAR)"
            } else if (p != null) {
                if (it2.asInt) it2.prop.set((p as double) as int) else it2.prop.set((p as double) as float)
                println "[FIGURE] viewer ${it2.key - 'fig_prev_'} restored to ${p}"
            }
        }
    } catch (Throwable e) { println "[FIGURE] could not change viewer preferences (${e.class.simpleName})" }
}

// Scale bar (display only): a horizontal line of FIG.scalebar um named with its length, placed under the circle (or at FIG.scalebarXY).
def figScaleBar(ROI circle, double pw, Map FIG) {
    double L = FIG.scalebar / pw, D = circle.getBoundsWidth()
    double x, y
    if (FIG.scalebarPos == 'XY' && FIG.scalebarXY?.size() >= 2) { x = FIG.scalebarXY[0] as double; y = FIG.scalebarXY[1] as double }
    else {
        y = circle.getBoundsY() + circle.getBoundsHeight() + 0.08 * D
        x = FIG.scalebarPos == 'BELOW_RIGHT' ? circle.getBoundsX() + D - L : circle.getBoundsX()
    }
    String txt = FIG.scalebar >= 1000 && FIG.scalebar % 1000 == 0 ? "${(FIG.scalebar / 1000) as int} mm" : "${FIG.scalebar % 1 == 0 ? (FIG.scalebar as int) : FIG.scalebar} µm"
    def pts = [new qupath.lib.geom.Point2(x, y), new qupath.lib.geom.Point2(x + L, y)]
    return figObj(ROIs.createPolylineROI(pts, ImagePlane.getDefaultPlane()), 'FIG_scalebar', FIG, txt)
}

void figMain(IntegratedConfig config, Map FIG) {
    def imageData = getCurrentImageData()
    if (imageData == null) { println '[FIGURE] no image open'; return }
    def hierarchy = imageData.getHierarchy()
    def hideList = [config.tumorCellClass, config.stromaCellClass] + config.immuneCellClass.split(',').collect { it.trim() } +
                   config.otherCellClass.split(',').collect { it.trim() } + ['TSR_MAX', 'easTIL_MAX'] +
                   (FIG.regionCopies ? [config.tumorClassName] + config.excludeClasses : [])
    def old = hierarchy.getAnnotationObjects().findAll { figIsFig(it) }
    def prevPrefs = ['fig_prev_point_radius', 'fig_prev_line_thickness', 'fig_prev_label_font'].collectEntries { k -> [(k): old.collect { it.getMetadata()?.get(k) }.find { it != null }] }
    if (!old.isEmpty()) hierarchy.removeObjects(old, true)
    println "[FIGURE] removed ${old.size()} previous FIG_ object(s)"
    if (FIG.mode == 'CLEAR') { figSetViewer(hideList, false, false, false); figViewerPrefs(prevPrefs, null, FIG); hierarchy.fireHierarchyChangedEvent(this); println '[FIGURE] CLEAR done. Not saved.'; return }

    def server = imageData.getServer()
    double pw = server.getPixelCalibration().getPixelWidthMicrons()
    double d = config.circleDiameterMm * 1000 / pw
    def circleAt = { double x, double y -> ROIs.createEllipseROI(x - d / 2, y - d / 2, d, d, ImagePlane.getDefaultPlane()) }
    def ann = hierarchy.getAnnotationObjects().findAll { !figIsFig(it) }
    def tsrMax = ann.findAll { it.getPathClass()?.toString() == 'TSR_MAX' }
    def easMax = ann.findAll { it.getPathClass()?.toString() == 'easTIL_MAX' }
    def targets = []   // [roi, kind, scriptAnnotation, circleClass]
    switch (FIG.target) {
        case 'TSR_MAX': tsrMax.each { targets << [it.getROI(), easMax.isEmpty() ? 'TSR_MAX = easTIL_MAX' : 'TSR_MAX', it, 'FIG_circle_TSR_MAX'] }; break
        case 'easTIL_MAX':
            if (!easMax.isEmpty()) easMax.each { targets << [it.getROI(), 'easTIL_MAX', it, 'FIG_circle_easTIL_MAX'] }
            else tsrMax.each { targets << [it.getROI(), 'easTIL_MAX = TSR_MAX', it, 'FIG_circle_easTIL_MAX'] }
            break
        case 'SELECTED':
            hierarchy.getSelectionModel().getSelectedObjects().findAll { it.isAnnotation() && !figIsFig(it) && it.getROI() != null && it.getROI().isArea() }.each { o ->
                def r = o.getROI()
                boolean asIs = r instanceof EllipseROI && Math.abs(r.getBoundsWidth() - d) <= 0.01 * d && Math.abs(r.getBoundsHeight() - d) <= 0.01 * d
                targets << [asIs ? r : circleAt(r.getCentroidX(), r.getCentroidY()), 'selected circle', null, 'FIG_circle_other']
            }
            break
        case 'CENTER':
            if (FIG.center != null && FIG.center.size() == 2) targets << [circleAt(FIG.center[0] as double, FIG.center[1] as double), 'circle', null, 'FIG_circle_other']
            break
        default:   // MAX_BOTH
            tsrMax.each { targets << [it.getROI(), easMax.isEmpty() ? 'TSR_MAX = easTIL_MAX' : 'TSR_MAX', it, 'FIG_circle_TSR_MAX'] }
            easMax.each { targets << [it.getROI(), 'easTIL_MAX', it, 'FIG_circle_easTIL_MAX'] }
    }
    if (targets.isEmpty()) {
        println "[FIGURE] no target circle for DISPLAY_TARGET = ${FIG.target} (run with RUN_MODE = ANALYSIS_AND_DISPLAY, select an annotation, or set DISPLAY_CENTER)"
        return
    }
    def R = figRegions(hierarchy, config)
    def objs = []
    if (FIG.regionCopies) {
        R.tumor.each { objs.addAll(figOutlines(it.getROI().getGeometry(), 'FIG_tumor_outline', FIG)) }
        R.excl.each { e -> objs.addAll(figOutlines(e.getROI().getGeometry(), e.getPathClass().toString().equalsIgnoreCase(config.bgClassName) ? 'FIG_BG_outline' : 'FIG_necrosis_outline', FIG)) }
    }
    def keys = ['TSR', 'Tumor_percent', 'Tissue_percent', 'TILs_count', 'Tumor_count', 'Stroma_count', 'Other_count', 'Total_count',
                'eTILs_percent', 'etTILs_percent', 'esTILs_percent', 'eaTILs_per_mm2', 'easTILs_percent']
    def mine = [TSR: 'TSR', Tumor_percent: 'tumor_pct', Tissue_percent: 'tissue_pct']
    targets.each { t ->
        def m = figMeasure(t[0], R, hierarchy, imageData, config, FIG)
        m.R = R
        // compare with the measurements the analysis itself stored on TSR_MAX / easTIL_MAX
        if (t[2] != null) {
            def ml = t[2].getMeasurementList()
            def diff = keys.findAll { k -> ml.containsKey(k) }.findAll { k ->
                double a = ml.get(k), b = m.M[mine[k] ?: k] as double
                !((Double.isNaN(a) && Double.isNaN(b)) || Math.abs(a - b) <= 1e-9 * Math.max(1.0, Math.abs(a)))
            }
            println "[FIGURE] ${t[1]}: values vs the analysis' own annotation measurements: ${diff.isEmpty() ? 'all equal' : 'DIFFERENT ' + diff}"
        }
        println "[FIGURE] ${t[1]}: eligible ${m.fail.isEmpty() ? 'yes' : 'NO ' + m.fail}; drawn counts vs script percentages: ${m.chk.isEmpty() ? 'consistent' : 'INCONSISTENT ' + m.chk}"
        println "FIGVAL\t${t[1]}\t" + m.M.collect { k, v -> "${k}=${v instanceof Number ? String.format(Locale.ROOT, '%.10g', v as double) : v}" }.join(';')
        println "[FIGURE] label: ${figLabel(FIG.view, t[1], m, config, FIG)}"
        objs.addAll(figDraw(FIG.view, t[1], m, config, FIG, t[3]))
        if ((FIG.scalebar ?: 0) > 0) objs.add(figScaleBar(t[0], pw, FIG))
    }
    if (FIG.outside) {
        if (FIG.view == 'ALL') objs.addAll(figOutside(targets, R, hierarchy, config, FIG, d, pw))
        else println "[FIGURE] FIG_SHOW_OUTSIDE applies to the ALL view only; not drawn for ${FIG.view}"
    }
    figViewerPrefs(prevPrefs, objs, FIG)
    hierarchy.addObjects(objs)
    hierarchy.fireHierarchyChangedEvent(this)
    println "[FIGURE] added ${objs.size()} FIG_ object(s); view ${FIG.view}, target ${FIG.target}. NOT SAVED - close without saving or run RUN_MODE = \"CLEAR\"."
    figSetViewer(hideList, FIG.hide, FIG.viewer ? (FIG.view in ['eaTILs', 'easTILs', 'sTIL_AreaFrac']) : null, FIG.viewer)
}

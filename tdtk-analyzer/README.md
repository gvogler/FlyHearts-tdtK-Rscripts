# tdtK Heart Analyzer (standalone)

A standalone desktop app that runs the same analysis as
`tdtK_Full_Analysis_script_v0.7.6.R`, **without R, RStudio, Fiji/ImageJ, Java or bftools**.
It reads movies from most fluorescence microscopes, not only Hamamatsu `.cxd` (see *Movie formats*).
It is a Python port with a graphical interface, and it can be packaged as a double-clickable
app for Windows, macOS and Linux.

> **Status: 1.0.0 alpha.** Compared with stored R results on 33 real `.cxd` recordings
> (101 kymographs): kymographs, background subtraction, wall traces and quality classes are
> identical, and diameters, fractional shortening, heart rate and velocities agree (see
> *Comparison with R on real recordings*). Other microscope formats have not been compared with R.
>
> **Versions before 1.0.0a2 wrote 8-bit kymographs** and gave slightly different results from R.
> To redo such an analysis, delete the `..._peak_...tiff` files next to the movies and use a new
> output folder. The app warns when it finds 8-bit kymographs.

![Analysis tab](docs/screenshot-analysis.png)

## What it does

The same three stages as the R script, with the same folder layout and output files:

| Step | R script part | What happens |
|---|---|---|
| 1 | Script No.1 | Imports every movie (any supported format, sub-folders included), finds the heart stripes, writes kymograph TIFFs, `…_SD and peaklines.tiff`, `…_new_meta_data.csv` and `…_directionmarks.csv` next to each movie |
| 2 | Fiji macro, Scripts No.2 and No.3 | Copies the kymographs to `<output>/TIFFs`, subtracts the background (ImageJ rolling ball, radius 50), traces the heart edges, writes `.tiff.csv` and `_traced.jpg`, and sorts traces into *excellent*, *good* and *bad traces* (quality control) |
| 3 | Scripts No.4 and No.5 | Finds beats, fits splines, calculates intervals, arrhythmia index, diameters, fractional shortening, velocities and direction, and writes all summary tables into `<output>/balled/excellent traces` |

Files that already exist are not recomputed, as in the R script, so an interrupted run can
simply be started again.

## Movie formats

| Microscope software / format | Extensions | Frame interval | Pixel size | Tested here with |
|---|---|---|---|---|
| Hamamatsu HCImage / SimplePCI | `.cxd` | ✓ | ✓ | 33 real recordings, generated CXD files |
| OME-TIFF (Bio-Formats, Micro-Manager, ZEN/NIS/LAS exports) | `.ome.tif(f)` | ✓ | ✓ | files written by tifffile |
| ImageJ / Fiji TIFF (hyperstacks) | `.tif`, `.tiff` | ✓ (`finterval`) | ✓ (calibration) | files written by tifffile |
| Micro-Manager TIFF | `.tif` | ✓ | ✓ | – |
| Zeiss LSM | `.lsm` | ✓ | ✓ | – |
| Zeiss ZEN | `.czi` (scenes = separate movies) | if stored | ✓ | files written by pylibCZIrw |
| Nikon NIS-Elements | `.nd2` (XY positions = separate movies) | ✓ | ✓ | – (library only) |
| Leica LAS X | `.lif` (every image = separate movie) | ✓ | ✓ | – (library only) |
| Olympus FluoView | `.oib`, `.oif` | ✓ | ✓ | – (library only) |
| MetaMorph | `.stk` | ✓ | ✓ | – |
| Plain TIFF stacks (e.g. camera software) | `.tif` | enter it | enter it | files written by tifffile |
| AVI (see below) | `.avi` | playback rate - check it | enter it | uncompressed grey/RGB, ImageJ/Fiji 8-bit palette, MJPEG, PNG, FFV1 16-bit, H.264 |
| Other video | `.mp4`, `.mov`, `.mkv` | playback rate - check it | enter it | H.264 files written by PyAV |
| Everything else Bio-Formats reads (`.ims`, `.dv`, `.vsi`, `.ics`, `.oir`, …) | | ✓ | ✓ | only if Bio-Formats' `bftools` (Java) is installed |

"–" means the reader uses the format's standard Python library but has **not been tried on a real
file yet**. Please test one movie per microscope before analysing a whole experiment.

How a recording becomes the movie the analysis needs:

- **Channel:** *auto* picks a channel named like tdTomato/mCherry/RFP/DsRed/561/594…, otherwise
  the first. You can also give an index (`0`, `1`, …) or part of a name.
- **Z planes:** plane 0 by default, or `max` for a maximum projection. Stacks that have no time
  axis but many Z/image planes (for example ImageJ stacks saved as slices) are read as time.
- **Rotation:** the analysis expects the heart to run left to right. Rotate by 90/180/270°, or
  choose *auto*, which detects a vertical heart from where the movement is.
- **Missing metadata:** plain TIFF stacks and videos often have no frame interval or pixel size.
  Enter them for all movies ("… if missing") or per movie in the import table. Movies without
  them are not analysed.
- **Multi-movie files** (`.lif`, `.nd2` positions, `.czi` scenes): each movie gets its own output
  name. If a series is named like the flies (for example `MAYO0001_1_1wf`), that name is used;
  otherwise it is `<file>_<series>`.
- **Output names** keep the movie's extension (`fly.nd2_peak_1_at Xpos_120.tiff`), and the
  `cxd_file` column of the tables holds the movie file name for every format.

### AVI files

- **Supported AVI types:**
  - uncompressed 8-bit grey or RGB, including ImageJ/Fiji's *Save As > AVI* (palette-based grey)
  - MJPEG, PNG, H.264
  - FFV1, 16-bit grey included, read without loss
- **Grey movies saved as colour** are recognised and read as one channel.
- **Frame rate:** an AVI only stores a *playback* frame rate. Fiji's export, for example,
  defaults to 7 fps, which is not the camera frame rate. The app therefore always asks you to
  confirm the frame interval of video files; the usual playback rates (7, 10, 15, 24, 25, 30,
  60 fps …) are flagged explicitly.
- **Pixel size:** AVIs never store one, so it must be entered.
- **Compression:** lossy codecs (MJPEG, H.264, …) are flagged. Prefer uncompressed or TIFF
  exports.

### Metadata checks

The import step checks every movie's metadata and shows where each value came from. The
possible sources are: the file, the per-frame time stamps, an assumption, the file's
modification date, the video playback rate, a default setting, or *entered by you*.

| Check | Level |
|---|---|
| Frame interval or pixel size missing | red: the movie cannot be analysed until you enter it |
| Frame interval from a video playback rate; header interval differing from the frame time stamps | amber |
| Irregular frame timing, or dropped frames (gaps in the time stamps) | amber |
| Implausible values (interval outside 0.05 ms–10 s, pixel size outside 0.02–30 µm, exactly 1 µm "uncalibrated") | amber |
| Assumed calibration (`.cxd` with factor = 1 → 0.65 µm, as in the R script) | amber |
| Recording date unknown or implausible | amber |
| Several channels without names, or no tdTomato-like channel | amber |
| Time taken from a Z/image axis; lossy video | amber |
| Date only from the file's modification time | information |

The analysis assumes evenly spaced frames, so a warning is shown when the time stamps have gaps.
For `.cxd` files the mean interval is used, as in the R script: gaps then make all times too long,
by up to 16 % in the recordings tested. For OME-TIFF files the typical (median) interval is used.

### Correcting metadata

- **In the table:**
  - Red cells are missing values and amber cells are doubtful ones.
  - Values you entered are shown in **bold blue**.
  - The status tooltip lists every problem.
  - Double-click a cell to edit it. Frame intervals accept `5`, `5 ms`, `0.005 s` or `200 fps`;
    pixel sizes accept `0.65`, `0.65 um` or `650 nm`; dates accept `YYYY-MM-DD [HH:MM]`.
- **In the metadata editor** below the table:
  - It shows every value of the selected movie with its source (for example
    *entered by you (file: 142.9 ms)*) and the list of problems.
  - **Apply to all selected** writes the fields you changed to every selected row, for example
    the frame rate and pixel size of all AVIs from one microscope.
  - **Reset to file values** undoes your corrections.
  - **Calculator…** computes the pixel size from camera pixel × binning / magnification.
- **Where corrections go:** they are saved immediately to `movie_import.csv` and survive a
  rescan. Each movie's `…_new_meta_data.csv` records whether its values came from the file or
  were entered.

![Correcting metadata](docs/screenshot-import-corrected.png)

### The import table

**Import** tab → *Scan movie folder* lists every movie with the format, size, channels, frame
interval, pixel size and a status:

- green: ready
- amber: ready, with a note
- red: something is missing
- grey: skipped (too short, or frame interval above the limit)

You can edit the output name, channel, rotation, frame interval and pixel size, or untick a
movie. *Preview* shows the first frame and the movement map, so you can check the channel and
that the heart runs left to right. The choices are saved as `movie_import.csv` in the output
folder. That file can also be edited in Excel, and step 1 always uses it.

![Import tab](docs/screenshot-import.png)

## Using the app

1. Start *tdtK Heart Analyzer* (or `python -m tdtk_analyzer` from this folder).
2. **Movie folder**: the folder with the movies (R: `movie_dir`).
   **Output folder**: R's `target_dir`.
   **Genotype mappings**: `mappings.xlsx` or `mappings.csv`, in the same format as before.
3. Optionally check the movies on the **Import** tab (recommended for formats other than `.cxd`).
4. Tick the steps to run. These replace R's two "reprocess CXD/TIFF files?" questions.
5. Click **Run analysis**. The progress bars, the log and the elapsed time update live.
   **Cancel** stops after the files that are currently being processed.
6. The **Results** tab shows how long each step took, all the summary tables and a preview of
   every traced kymograph. Double-click a file to open it.

The **Settings** tab has the number of parallel workers and the skip rules used by the R script
(at least 200 frames, frame interval of at most 10 ms, and for `.cxd` files a minimum size of
150 MB), plus the rolling-ball radius. The defaults are the R script's values.

![Results tab](docs/screenshot-results.png)

### Reviewing traces (adding M-modes the automatic QC rejected)

Step 2's quality control puts every traced kymograph (M-mode) into *excellent*, *good* or *bad
traces*, and only *excellent traces* are analysed in step 3. (Good traces of a movie without any
excellent trace are already added automatically, as in the R script; they are marked
"rescued".) Some rejected traces are still perfectly usable, and occasionally an excellent one
is not. The **Review traces** tab lets you decide:

1. Click **Load traces**. Choose what to list: *Good traces*, *Bad traces*, *In the analysis*,
   *Not in the analysis*, *Your decisions* or *All*. You can also filter by movie.
2. Select a trace to see the traced kymograph (green = detected heart walls) and the heart
   diameter over time, next to its QC numbers.
3. **Add to analysis** (key **A**) copies the trace into *excellent traces*. **Remove from
   analysis** (**R**) takes it out. **Back to automatic** (**U**) forgets your decision. Ticking
   or unticking the *In analysis* box does the same. After a decision the next trace is
   selected, so a folder can be reviewed quickly with the keyboard. Several rows can be selected
   and decided together.
4. A yellow notice appears until you click **Re-run beat analysis (step 3)**, which updates all
   summary tables with your selection.

Your decisions are saved in `balled/manual_curation.csv` (trace, decision, automatic class,
date). They are applied again whenever step 2 runs, so re-tracing does not undo them.

![Review tab](docs/screenshot-review.png)

### Command line

```bash
# list the movies and write the editable import table (movie_import.csv)
python -m tdtk_analyzer scan --movies /data/movies --output /data/analysis
python -m tdtk_analyzer run --movies /data/movies --output /data/analysis \
       --mappings /data/movies/mappings.xlsx --workers 8
# defaults for movies without metadata / other channels:
python -m tdtk_analyzer run ... --channel mCherry --rotate auto --interval-ms 5 --pixel-um 0.65
# only redo the summary tables:
python -m tdtk_analyzer run --output /data/analysis --mappings mappings.xlsx --steps 3
```

Every run appends to `tdtk_analyzer_log.txt` and writes `timing.csv` into the output folder.

## Installing

See [Installation](../README.md#installation) in the main README: download the ready-made app
from the GitHub Actions artifacts (no Python needed), install with `pip install .` (Python 3.10
or newer), or build the app with PyInstaller (`pip install -e ".[dev]"`, then
`cd packaging && pyinstaller tdtk-analyzer.spec --noconfirm`).

## Speed

- Scanning reads only the metadata, never the pixel data. Reading a `.cxd` file's metadata takes
  time proportional to its frame count (about 0.5 s for 6000 frames), and AVI files are not read
  through. The results are cached in `<output>/import_cache`, so a re-scan, or step 1 of a later
  run, opens only the files that are new or have changed.
- The CXD reader loads a movie as 16-bit integers (R used 8-byte doubles), so a movie needs
  about a quarter of the memory it needed in R.
- A 157 MB synthetic movie (512×128 px, 1200 frames) goes through step 1 in about 2 s.
- Tracing, quality control and beat analysis run in parallel across all CPU cores.
- Movies are processed one at a time by default, because each is held in memory. Increase
  *Movies processed at the same time* only if you have enough RAM.

## Output files

The same names and columns as the R script, including the column order of `final_all_data.csv`,
`final_all_data_per_fly*.csv`, `all_data_table.csv`, `master_table.csv`, `EDD/ESD/FS/HR_table.csv`,
`min_velocity_data.csv`, `max_velocity_table.csv`, `meta_data_all.csv` and `Quality_control.csv`.

The R script also saved intermediate `.Rdata` files. Instead, the app writes:

| R | App |
|---|---|
| `intervals_final.Rdata` | `intervals_final.csv` |
| `final_transients.Rdata` | `final_transients.csv` |
| `transients_final.Rdata` | `transients_final.csv.gz` |
| `metrics_all_splined.Rdata`, `spline_all.Rdata`, `z.Rdata`, other `.Rdata` | not written (their content is in the tables above) |

## How the R dependencies were replaced

| R / external tool | Replacement | Validation |
|---|---|---|
| bftools `showinf`, RBioFormats `read.image` (CXD) | `cxd.py`: reads the OLE2 file directly, following Bio-Formats' `PCIReader` (frame order, padded rows, timestamps, calibration) | Kymographs pixel-identical to R on 33 real recordings; round-trip test with generated CXD files |
| (other microscope formats) | `movies/`: one reader per format (tifffile, nd2, readlif, pylibCZIrw, oiffile, PyAV), optional Bio-Formats fallback | Tests with OME-TIFF, ImageJ, plain TIFF, CZI and MP4 files, and a full analysis on a folder of mixed formats |
| Fiji macro `Subtract Background… rolling=50` | `background.py`: port of ImageJ's `BackgroundSubtracter` (3×3 smoothing, shrink ×4, ball, bilinear enlarge) | Pixel-identical to Fiji on 101 real kymographs; equal to a line-by-line port of ImageJ's Java loops (tests) |
| `stats::smooth.spline` (GCV) | `rstats.SmoothSpline`: R's knot rule, R's penalty matrix (including sgram's `.3330` constant) and R's Brent search for `spar` | Matches R on the test curves (`spar` to 1e-6, predictions to 1e-8; reference data in `tests/data`). On real beats R can choose a different `spar`, see *Differences from the R script* |
| `baseline::rollingBall(wm=20, ws=20)` | line-by-line port | Matches real R to 1e-15 |
| `EBImage::gblur`, `writeImage`, zoo, pracma, `lm`, `quantile`, `mad`, … | NumPy/SciPy equivalents with R's definitions | Unit tests against values produced by R |

## Differences from the R script

- **Problem files are skipped, not fatal.** A file that would have stopped the whole R run with
  an error (for example no calibration in the CXD file, no complete beats, edges that cannot be
  traced, or a missing direction file) is skipped and reported in the log instead.
- The loops that adapt the peak-window size are capped at 1000 rounds. In R the second loop
  could run forever when the window size reached 0.
- **Contraction wave: speed and direction (corrected in 1.0.0a3 and in R v0.7.6).** R up to v0.7.5
  and the app up to 1.0.0a2 contain three mistakes:
  - The distance was `X2 - X1 * resolution` instead of `(X2 - X1) * resolution`, so
    `anterograde_speed` and `retrograde_speed` were wrong. Old values can be corrected per movie by
    multiplying them by `(X2 - X1) * resolution / (X2 - X1 * resolution)`. X1 and X2 are the first two
    column names of `…_directionmarks.csv`, the resolution is in `…_new_meta_data.csv`.
  - For beats without a measurable delay whose direction was taken from the slope, anterograde and
    retrograde were swapped.
  - Beats without a measurable delay and without a clear slope (adjusted R² ≤ 0.15) counted as
    retrograde. Their direction is now unknown (`NA`), and they are left out of
    `anterograde_percent`.

  Step 3 also corrects direction tables written by the older versions, so re-running step 3 is
  enough. Anterograde means from right to left in the movie: **the head must be on the left**.
- **Two corrections after the first 1.0.0a3 builds (30 December 2026).** The app now agrees with R here:
  - For contraction waves that take only a few frames, `slope` and `rsq` in `…_directionmarks.csv`
    were placeholders. In 222 recordings this changed `anterograde_percent` for 5, by at most
    2 percentage points. To correct old results, delete the `…_directionmarks.csv` files beside the
    movies and run all steps with a new output folder; step 3 alone is not enough.
  - Rounding in the baseline correction moved the peak or the end of single beats. This changed
    beat readouts such as heart rate for 10 of 290 kymographs, heart rate by at most 2 %. Repeat step 3.
- **Smoothing of single beats.** For 790 of 1584 real beats the app chose a clearly different
  smoothing parameter (`spar`) than R. Close to a perfect fit, rounding errors in R's `smooth.spline`
  can make an almost unsmoothed curve look best. Checked with high-precision arithmetic, the app's
  choice had the lower GCV score for 370 of these beats and tied with R's for the other 420
  (relative difference below 0.0001 %).
  Only the beat timings (`peaked`, `tt10p` … `tt10r`, `relaxtime`, `MAD_tt10r`) are affected, by
  at most 1.5 ms in the medians per kymograph.
- An unknown recording date is left empty; R wrote 1970-01-01.
- Genotype groups are sorted case-insensitively, which approximates R's locale sorting. This
  only affects the row order.
- **R quirks that are kept on purpose, so the numbers stay comparable:**
  - The magnification-2 calibration "fix" has no effect.
  - `final_all_data_per_fly_anterior/posterior.csv` contain `anterograde_speed.x/.y`, where the
    main table has `stocks`.

## How to compare with the R script

1. Copy a few `.cxd` movies into two separate folders.
2. Run R v0.7.6 on one copy and this app on the other, with the same `mappings` file.
3. Compare `Quality_control.csv` (were the same traces classified the same way?), then
   `final_all_data.csv` and `master_table.csv`.

Expect small differences in the beat timings (see *Differences from the R script*). Please report
anything larger.

Quality control compares each trace with the other traces of the run, so a trace's class depends
on which movies are analysed together. Neither R nor the app removes earlier copies from
*excellent traces*: when movies are added to an existing output folder, traces accepted in an
earlier run stay in the analysis. For a clean comparison, analyse all movies in one run with a
new output folder.

### Comparison with R on real recordings

Two sets of recordings, analysed with R between 2022 and 2024 and with app version 1.0.0a2 from the raw
`.cxd` files:

| | Set A | Set B |
|---|---|---|
| Movies / kymographs | 9 / 38 | 24 / 63 |
| Kymographs identical to R (every pixel) | 38 | 63 |
| Background-subtracted images identical to Fiji (every pixel) | 38 | 63 |
| Wall traces identical (every time point) | 38 | 63 |
| Same quality class | 38 | 63 |
| Kymographs analysed, R / app | 17 / 17 | 39 / 36 |
| Largest difference in a per-kymograph beat timing | 0.8 ms | 1.5 ms |

The 3 additional kymographs of set B in R were left over from earlier R runs with fewer movies; R's
own final quality control does not class them as excellent.

## Code overview

```
tdtk_analyzer/
  movies/        import: one reader per format, scanning, import table, rotation/channel
  cxd.py         CXD file parser (no Java)
  kymograph.py   step 1
  background.py  ImageJ rolling-ball background subtraction
  tracing.py     step 2 (tracing + quality control)
  transients.py  step 3, per kymograph (beats, splines, metrics)
  aggregate.py   step 3, summary tables
  rstats.py      R-compatible numerics (smooth.spline, rollingBall, quantile, lm, ...)
  rio.py         R-style CSV/TIFF/JPEG writing, R-style file naming helpers
  pipeline.py    runs the steps: parallel workers, progress, cancel, log, timing
  curation.py    manual review: decisions to add/remove traces (manual_curation.csv)
  gui.py, gui_import.py, gui_review.py / cli.py
  resources/     app icon (PNG, one per size)
tests/           pytest suite (synthetic CXD writer, R reference values)
packaging/       PyInstaller spec, app icon (.ico/.icns); make_icon.py redraws all icon files
```

# GP surface analysis

Gaussian process response-surface analysis for experimental screening data.
Fits homoscedastic Gaussian processes, compares regression models, finds
local maxima, and generates static figures, interactive HTML reports, and CSV
summaries. Interactive reports work offline.

## Installation

Requires Python 3.10 or newer. From the repository root:

```sh
python -m venv .venv
source .venv/bin/activate
python -m pip install -e .
```

All runtime dependencies, including Plotly and the Excel reader, are declared
in `pyproject.toml` and installed automatically.

## Usage

```sh
gp-surface-analysis --xlsx_path path/to/data.xlsx --output-folder path/to/reports
# Short output-folder option:
gp-surface-analysis --xlsx_path path/to/data.xlsx -o path/to/reports
# Equivalent module entry point:
python -m gp_surface_analysis --xlsx_path path/to/data.xlsx --output-folder path/to/reports
```

Both `--xlsx_path` and `--output-folder` (or `-o`) are required. Pass the input
workbook using `--xlsx_path`; a positional workbook path is not accepted.
Reports are written to the specified output folder, which is created if
necessary. There is no automatic workbook selection or default output folder.

Required spreadsheet columns:

- `Sample`
- `Normalized Sum`
- `Surfactant pH`
- `10MAG Concentration (mM)`
- `W0`
- `Hexanol Concentration (mM)`

Optional columns include `Date Collected`, `Exp No.`, and `[ecDHFR] (uM)`.
Accepted header aliases, analysis settings, and detailed descriptions of every
output are documented in `src/gp_surface_analysis/analysis.py`.

For programmatic use:

```python
from gp_surface_analysis.analysis import main

results = main("data.xlsx", n_repeats=400)
maxima = results.tables["gp_surface_maxima.csv"]  # pandas DataFrame
figure = results.figures["gp_surface_static.png"]  # Matplotlib Figure
html = results.html["gp_surface_interactive.html"]  # self-contained HTML string
```

`main` returns an `AnalysisResults` object without writing output files. It also
exposes `gp`, `grid`, `optima`, `maxima_df`, `reg_df`, and `neighbor_results` as
attributes. Responses from all collection runs are used exactly as measured;
collection dates are retained for display only. Plot functions return figures
or HTML strings. The CLI saves tables as CSV,
figures as PNG plus SVG with editable text, and interactive reports as HTML.

The original standalone `gp_surface_analysis.py` now lives in the installed
package as `gp_surface_analysis.analysis`. Use the commands above instead of
running the old script path.

## Output files

The CLI writes the following reports to the selected output folder. Every
static `.png` figure also has an `.svg` copy with the same basename. SVG text
remains editable in tools such as Illustrator or Inkscape; the colored surface
layers are embedded raster images. Both HTML reports are self-contained and
can be opened locally without an internet connection.

### Fitted surface and four-variable maxima

| File | Contents and use |
| --- | --- |
| `gp_surface_maxima.csv` | Distinct local maxima found by bounded, multi-start optimization over all four independent variables, ranked by predicted `Normalized Sum`. Includes the condition, prediction, uncertainty, probability of being best among the listed maxima, and a flag for optima on the boundary of the tested range. The nearest measured sample is identified using distance in standardized variable space, with its measured response and date/experiment metadata when available. These optima can lie between measured conditions and between the levels shown in the panel plots. |
| `gp_surface_static.png` / `.svg` | Predicted mean response as pH × Hexanol contour panels, arranged by 10MAG and W0 levels, with measured conditions and the four-variable maxima overlaid. Use this to see the shape of the fitted surface and where promising conditions lie. |
| `gp_surface_static_std.png` / `.svg` | The corresponding map of `sd_true_value`: the model's uncertainty about the underlying response surface. Higher values indicate less certainty about the true response, rather than a higher predicted response. |
| `gp_surface_interactive.html` | An interactive 2-D view of the mean surface. Hover over markers for sample IDs, exact conditions, measured values, available date/experiment metadata, and model predictions with uncertainty. Exact replicates share a split marker, with each slice colored by that replicate's measured value. |

### Sensitivity to the collected data

| File | Contents and use |
| --- | --- |
| `gp_robustness_summary.csv` | Results from repeated refits that each randomly omit approximately 15% of the fitted measurements (400 refits by default). Each refit that finds an optimum contributes its repeat index, number of held-out rows, best condition, predicted response, and learned length scale for each variable. Use the variation across rows to assess how stable the preferred condition and variable importance are. Length scales are in standardized input units; shorter scales indicate faster changes along that variable. |
| `gp_robustness_refit_variability.png` / `.svg` | Pointwise standard deviation of predicted mean responses across the hold-out refits. Highlights parts of the surface that change when some measurements are removed. This measures sensitivity to the collected dataset, distinct from the uncertainty reported by a single fitted GP in `gp_surface_static_std.png`. |

### Peaks within panels and follow-up screening

| File | Contents and use |
| --- | --- |
| `panel_local_maxima.csv` | Local peaks found on each panel's pH × Hexanol prediction grid while holding 10MAG and W0 fixed. Includes `rank_in_panel`, predicted response, both uncertainty measures, `at_panel_edge`, and probabilities of being the best listed peak within the panel and across all panels. This search can reveal secondary peaks that the four-variable optimization does not report. |
| `panel_local_maxima.png` / `.svg` | Mean-response panels with the panel-specific peaks numbered by rank, allowing direct comparison with `panel_local_maxima.csv`. |
| `followup_screening_regions.csv` | One row per panel summarizing regions with high acquisition score: `predicted_mean + kappa * sd_true_value`. Defaults are `kappa=1.5` and the top 10% of scores across all panels' tested ranges. Includes `region_present`, the fraction of the panel's tested range selected, pH/Hexanol ranges, and the highest acquisition score with its location, prediction, and uncertainties. The coordinate ranges bound the selected cells; they do not imply that every point in the resulting rectangle is selected. Panels without a selected region have `region_present=False` and blank region statistics. |
| `followup_screening_regions.png` / `.svg` | Panels with high-acquisition regions lightly shaded and outlined by dashed boundaries. Use these as leads for further screening: the score rewards both high predicted response and uncertainty, so the selected regions need not coincide with the highest predicted mean. |

### Measured-grid comparison and interactive 3-D surface

| File | Contents and use |
| --- | --- |
| `grid_maxima_results.csv` | Model-free comparison of measured conditions, with exact replicates averaged into one grid node. Includes joined sample IDs, mean response, replicate count, ordinal axis indices, neighbor counts and sample IDs, and local-maximum flags for two neighborhoods. Moore neighbors can differ by one ordinal level on any combination of axes (up to 80 positions); von Neumann neighbors differ by one level on exactly one axis (up to 8). A condition is a maximum only if its mean response strictly exceeds every sampled neighbor's; a blank flag means it has no sampled neighbors and cannot be evaluated. Ordinal adjacency uses the ordered tested levels, regardless of their physical spacing. |
| `grid_maxima_static.png` / `.svg` | Plot of the measured-grid results using the Moore neighborhood. Provides a comparison with the GP-based maxima, especially where the sampled design is sparse or irregular. |
| `grid_maxima_interactive.html` | Rotatable, zoomable 3-D panels of the same GP mean surface shown in the 2-D reports, with response represented as height. Despite the filename, this is a fitted GP surface, not the model-free grid-neighbor analysis. Purple diamonds reuse the peaks from `panel_local_maxima.csv`; measured points are overlaid, with replicates shown in orange and connected vertically to show their spread. Measurements can lie above or below the smoothed surface. |

### Reading the reports

Predictions and standard deviations are in the original `Normalized Sum`
units. `sd_true_value` measures uncertainty about the underlying response;
`sd_new_measurement` also includes the shared measurement-noise variance and
describes the expected spread of one new measurement. The `prob_best` fields
compare only the listed candidate peaks under the fitted model, accounting
for correlations between predictions; they do not measure the probability
that the model itself is correct. Boundary flags identify peaks at the edge
of the search range, where better conditions could exist beyond the data.

By default, pH × Hexanol figures cover pH 7–8 and Hexanol 0–200 mM, widening
if needed to include measured conditions. Areas outside the dataset's tested
axis ranges are hatched in 2-D or faded in 3-D to indicate extrapolation.
Panel peak searches and follow-up region selection stay within those tested
ranges; this does not mean every combination inside the ranges was measured.
The response color scale defaults to 0–1. When protein concentrations are
available, concentric marker rings distinguish them; rows held out of the GP
fit are shown for comparison in the surface plots.

Kernel parameters, variable-importance and noise diagnostics, and the
leave-one-out R²/RMSE comparison against linear and quadratic regression are
printed to the terminal; they are not saved as separate report files.

## Development

```sh
python -m pip install -e '.[dev]'
python -m unittest discover -s tests
python -m build
```

Package code lives under `src/gp_surface_analysis/`; CLI tests live in `tests/`.
The scientific analysis and its shared configuration remain in `analysis.py`.

# GP surface analysis

Gaussian process response-surface analysis for experimental screening data.
Fits heteroscedastic Gaussian processes, compares regression models, finds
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
gp-surface-analysis path/to/data.xlsx
gp-surface-analysis path/to/data.xlsx --output-folder path/to/reports
# Equivalent module entry point:
python -m gp_surface_analysis path/to/data.xlsx
```

With no path, the command uses the only `.xlsx` file in the current directory,
ignoring Excel lock files. It reports an error if there are zero or multiple
workbooks. Reports are written to `--output-folder` (or `-o`), which is created
if necessary. The default is the current working directory.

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
attributes. Plot functions return figures or HTML strings, and
`report_session_offsets` returns a DataFrame. The CLI saves tables as CSV,
figures as PNG plus SVG with editable text, and interactive reports as HTML.

The original standalone `gp_surface_analysis.py` now lives in the installed
package as `gp_surface_analysis.analysis`. Use the commands above instead of
running the old script path.

## Development

```sh
python -m pip install -e '.[dev]'
python -m unittest discover -s tests
python -m build
```

Package code lives under `src/gp_surface_analysis/`; CLI tests live in `tests/`.
The scientific analysis and its shared configuration remain in `analysis.py`.

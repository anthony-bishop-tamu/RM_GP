"""Command-line interface for the response-surface analysis."""

import argparse
from pathlib import Path
from typing import Sequence


def _write_outputs(results, output_folder: Path) -> None:
    """Serialize the in-memory reports returned by analysis.main."""
    import matplotlib.pyplot as plt

    output_folder.mkdir(parents=True, exist_ok=True)
    for filename, table in results.tables.items():
        path = output_folder / filename
        table.to_csv(path, index=False)
        print(f"Saved -> {path}")
    for filename, figure in results.figures.items():
        path = output_folder / filename
        dpi = 160 if filename == "grid_maxima_static.png" else 150
        figure.savefig(path, dpi=dpi)
        svg_path = path.with_suffix(".svg")
        with plt.rc_context({"svg.fonttype": "none"}):
            figure.savefig(svg_path, dpi=dpi)
        print(f"Saved -> {path} and {svg_path}")
    for filename, html in results.html.items():
        path = output_folder / filename
        path.write_text(html, encoding="utf-8")
        print(f"Saved -> {path}")


def _find_input_xlsx() -> Path:
    """Find the single Excel workbook in the current working directory."""
    candidates = sorted(
        path for path in Path.cwd().iterdir()
        if path.is_file() and path.suffix.lower() == ".xlsx"
        and not path.name.startswith("~$")
    )
    if len(candidates) == 1:
        print("No input file given on the command line -- using the only "
              f".xlsx file found in this directory: {candidates[0].name}\n")
        return candidates[0]
    if not candidates:
        raise ValueError("no input file given, and no .xlsx file found in this directory")
    raise ValueError(
        "no input file given, and more than one .xlsx file sits in this "
        "directory, so it's not clear which one you mean:\n  "
        + "\n  ".join(path.name for path in candidates)
    )


def main(argv: Sequence[str] | None = None) -> int:
    """Run the analysis and write its reports to the requested output folder."""
    parser = argparse.ArgumentParser(
        prog="gp-surface-analysis",
        description="Fit and visualize Gaussian process response surfaces from Excel data.",
    )
    parser.add_argument(
        "xlsx_path", nargs="?", type=Path, required=True,
        help="input workbook (default: the only .xlsx file in the current directory)",
    )
    parser.add_argument(
        "-o", "--output-folder", type=Path, required=True,
        help="folder for generated reports (default: current directory)",
    )
    args = parser.parse_args(argv)
    try:
        path = args.xlsx_path if args.xlsx_path is not None else _find_input_xlsx()
        if not path.is_file():
            raise ValueError(f"input workbook does not exist or is not a file: {path}")
    except ValueError as exc:
        parser.error(str(exc))

    # Keep help and input validation independent of the scientific imports.
    from .analysis import main as run_analysis

    results = run_analysis(path)
    _write_outputs(results, args.output_folder)
    return 0

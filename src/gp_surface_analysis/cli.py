"""Command-line interface for the response-surface analysis."""

import argparse
from pathlib import Path
from typing import Sequence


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
    """Parse arguments and run the analysis, writing reports to the current directory."""
    parser = argparse.ArgumentParser(
        prog="gp-surface-analysis",
        description="Fit and visualize Gaussian process response surfaces from Excel data.",
    )
    parser.add_argument(
        "xlsx_path", nargs="?", type=Path,
        help="input workbook (default: the only .xlsx file in the current directory)",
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

    run_analysis(path)
    return 0

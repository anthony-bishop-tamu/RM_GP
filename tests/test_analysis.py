"""Check report collection without running expensive GP fits or hold-out refits."""

from contextlib import ExitStack, redirect_stdout
from io import StringIO
import unittest
from unittest.mock import Mock, patch

import numpy as np
import pandas as pd
from matplotlib.figure import Figure

from gp_surface_analysis import analysis


class AnalysisOutputTests(unittest.TestCase):
    def test_main_collects_outputs_without_writing(self):
        grid = pd.DataFrame({
            analysis.SAMPLE_COL: ["sample"],
            analysis.RESPONSE_COL: [1.0], analysis.MEASURED_COL: [1.0],
            **{column: [1.0] for column in analysis.IV_COLS},
        })
        gp = Mock()
        fit = (gp, Mock(), 0.0, 1.0, np.ones((1, 4)), np.ones(1),
               np.ones(1), None, 0.0, gp)
        levels = ([1.0], [1.0])
        ranges = ((0.0, 2.0), (0.0, 2.0))
        lin = np.array([0.0, 2.0])
        panels = {(1.0, 1.0): {
            "acq": np.ones((2, 2)), "tested": np.ones((2, 2), dtype=bool),
        }}
        plot_names = {
            "plot_static": "gp_surface_static.png",
            "plot_static_std": "gp_surface_static_std.png",
            "plot_robustness_variability": "gp_robustness_refit_variability.png",
            "plot_panel_local_maxima": "panel_local_maxima.png",
            "plot_followup_regions": "followup_screening_regions.png",
            "plot_neighbor_static": "grid_maxima_static.png",
        }
        figures = {name: Figure() for name in plot_names}
        replacements = {
            "load_and_prepare": grid,
            "fit_heteroscedastic_gp": fit,
            "find_surface_maxima": ([], None),
            "annotate_nearest_sample": [],
            "panel_levels": levels,
            "plot_window": ranges,
            "run_robustness_analysis": ({}, pd.DataFrame({"std": [0.1]}), lin, lin),
            "build_panels": (panels, *levels, *ranges, lin, lin, None, None),
            "find_panel_local_maxima": pd.DataFrame(),
            "compute_acquisition": panels,
            "region_summary": pd.DataFrame({"region": [1]}),
            "read_screen_excel": grid,
            "plot_interactive": "<html>mean</html>",
            "plot_gp_interactive_surface": "<html>3D</html>",
            **figures,
        }
        with ExitStack() as stack:
            for name, value in replacements.items():
                stack.enter_context(patch.object(analysis, name, return_value=value))
            for name in ("report_plot_window", "report_panel_levels", "report_ard_importance",
                         "report_noise_diagnostic", "report_heteroscedastic_diagnostic",
                         "compare_models", "report_robustness_summary"):
                stack.enter_context(patch.object(analysis, name))
            savefig = stack.enter_context(patch.object(Figure, "savefig"))
            to_csv = stack.enter_context(patch.object(pd.DataFrame, "to_csv"))
            file_open = stack.enter_context(patch("builtins.open"))
            stack.enter_context(redirect_stdout(StringIO()))
            results = analysis.main("data.xlsx", session_offsets=False, n_repeats=2)
            savefig.assert_not_called()
            to_csv.assert_not_called()
            file_open.assert_not_called()

        self.assertIs(results.gp, gp)
        self.assertIs(results.grid, grid)
        self.assertEqual(set(results.tables), {
            "gp_surface_maxima.csv", "gp_robustness_summary.csv", "panel_local_maxima.csv",
            "followup_screening_regions.csv", "grid_maxima_results.csv",
        })
        for function, filename in plot_names.items():
            self.assertIs(results.figures[filename], figures[function])
        self.assertEqual(results.html, {
            "gp_surface_interactive.html": "<html>mean</html>",
            "grid_maxima_interactive.html": "<html>3D</html>",
        })
        self.assertIs(results.maxima_df, results.tables["panel_local_maxima.csv"])
        self.assertIs(results.reg_df, results.tables["followup_screening_regions.csv"])

    def test_session_report_returns_table_without_writing(self):
        info = {
            "reference": "day 1", "counts": {"day 1": 3, "day 2": 2},
            "others": ["day 2"], "beta": [0.5], "se": [0.1],
            "n_bridge_conditions": 1, "n_iter": 2, "converged": True,
        }
        with patch.object(pd.DataFrame, "to_csv") as to_csv, redirect_stdout(StringIO()):
            table = analysis.report_session_offsets(info)
        to_csv.assert_not_called()
        self.assertEqual(list(table["session"]), ["day 1", "day 2"])
        self.assertEqual(list(table["offset_vs_reference"]), [0.0, 0.5])


if __name__ == "__main__":
    unittest.main()

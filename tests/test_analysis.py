"""Check report collection without running expensive GP fits or hold-out refits."""

from contextlib import ExitStack, redirect_stdout
from io import StringIO
import unittest
from unittest.mock import Mock, patch

import numpy as np
import pandas as pd
from matplotlib.figure import Figure
from sklearn.gaussian_process import GaussianProcessRegressor

from gp_surface_analysis import analysis


class AnalysisOutputTests(unittest.TestCase):
    def test_main_collects_outputs_without_writing(self):
        grid = pd.DataFrame({
            analysis.SAMPLE_COL: ["sample"],
            analysis.RESPONSE_COL: [1.0],
            **{column: [1.0] for column in analysis.IV_COLS},
        })
        gp = Mock()
        fit = (gp, Mock(), 0.0, 1.0, np.ones((1, 4)), np.ones(1),
               np.ones(1))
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
            "fit_gp": fit,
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
            compare = stack.enter_context(patch.object(analysis, "compare_models"))
            for name in ("report_plot_window", "report_panel_levels", "report_ard_importance",
                         "report_noise_diagnostic",
                         "report_robustness_summary"):
                stack.enter_context(patch.object(analysis, name))
            savefig = stack.enter_context(patch.object(Figure, "savefig"))
            to_csv = stack.enter_context(patch.object(pd.DataFrame, "to_csv"))
            file_open = stack.enter_context(patch("builtins.open"))
            stack.enter_context(redirect_stdout(StringIO()))
            results = analysis.main("data.xlsx", n_repeats=2)
            savefig.assert_not_called()
            to_csv.assert_not_called()
            file_open.assert_not_called()

        self.assertIs(results.gp, gp)
        compared_fits = compare.call_args.args[2]
        self.assertEqual(len(compared_fits), 1)
        self.assertIn("homoscedastic", compared_fits[0][0])
        self.assertIs(compared_fits[0][1], gp)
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


class HomoscedasticModelTests(unittest.TestCase):
    def setUp(self):
        self.grid = pd.DataFrame({
            analysis.SAMPLE_COL: ["A1", "A2", "A3"] * 2,
            analysis.PH: [7.0, 7.2, 7.4, 7.0, 7.2, 7.4],
            analysis.MAG: [50.0] * 6,
            analysis.W0: [10.0] * 6,
            analysis.HEX: [0.0, 50.0, 100.0] * 2,
            analysis.RESPONSE_COL: [0.2, 0.5, 0.3, 0.3, 0.6, 0.4],
            analysis.DATE_COL: ["01.01.26"] * 3 + ["01.02.26"] * 3,
        })
        # Exercise real fits and predictions with fixed kernel parameters so
        # the tests check variance accounting without expensive optimization.
        constructor = patch.object(
            analysis, "GaussianProcessRegressor",
            side_effect=lambda **kwargs: GaussianProcessRegressor(**{
                **kwargs, "optimizer": None,
            }),
        )
        constructor.start()
        self.addCleanup(constructor.stop)

    def test_measurement_noise_is_constant_and_prediction_variances_agree(self):
        gp, scaler, mean, std, X, _, _ = analysis.fit_gp(self.grid)
        model = analysis.SurfaceModel(gp, scaler, mean, std)
        points = X[[0, 1, 2]].copy()
        points[-1, 0] = 8.0
        noise = gp.kernel_.k2.noise_level * std ** 2
        np.testing.assert_allclose(model.local_noise_var(points), noise)
        mu, sd_true, sd_new = model.predict(points)
        raw_mu, raw_sd = gp.predict(scaler.transform(points), return_std=True)
        np.testing.assert_allclose(mu, raw_mu * std + mean)
        np.testing.assert_allclose(sd_new, raw_sd * std)
        np.testing.assert_allclose(sd_new ** 2 - sd_true ** 2, noise)
        _, covariance = model.latent_cov(points)
        np.testing.assert_allclose(np.diag(covariance), sd_true ** 2)
        self.assertEqual(gp.alpha, 0.0)

    def test_loading_multiple_runs_preserves_responses_and_displays_dates(self):
        with patch.object(analysis, "read_screen_excel", return_value=self.grid.copy()), \
                redirect_stdout(StringIO()):
            grid = analysis.load_and_prepare("data.xlsx")
        np.testing.assert_array_equal(grid[analysis.RESPONSE_COL],
                                      self.grid[analysis.RESPONSE_COL])
        group = grid.iloc[[0, 3]]
        text = "\n".join(analysis._condition_tooltip_lines(group, 50.0, 10.0, None))
        self.assertIn("01.01.26", text)
        self.assertIn("01.02.26", text)
        self.assertIn("0.200", text)
        self.assertIn("0.300", text)
        self.assertIn("Replicate mean 0.250", text)

    def test_comparison_scores_unmodified_responses(self):
        gp, _, mean, std, X, y_raw, y = analysis.fit_gp(self.grid)
        expected = analysis.analytic_gp_loo(gp, y, mean, std)
        with redirect_stdout(StringIO()):
            rows = analysis.compare_models(X, y_raw, [("GP", gp, y, mean, std)])
        self.assertEqual(len(rows), 3)
        self.assertAlmostEqual(rows[-1][2], np.sqrt(np.mean((y_raw - expected) ** 2)))

    def test_plots_accept_responses_and_dates_without_internal_session_columns(self):
        gp, scaler, mean, std = analysis.fit_gp(self.grid)[:4]
        model = analysis.SurfaceModel(gp, scaler, mean, std)
        with patch.dict(analysis._PROTEIN_STATE, {"overlay": None, "levels": []}):
            figure = analysis.plot_static_std(
                self.grid, gp, scaler, mean, std, [], n_grid=4, model=model)
            html = analysis.plot_interactive(
                self.grid, gp, scaler, mean, std, [], n_grid=4, model=model)
            panels, mags, w0s, ph_range, hex_range, ph_lin, hex_lin, _, _ = (
                analysis.build_panels(self.grid, gp, scaler, mean, std, n_grid=4, model=model))
            html_3d = analysis.plot_gp_interactive_surface(
                self.grid, panels, pd.DataFrame(columns=[analysis.MAG, analysis.W0]),
                mags, w0s, ph_range, hex_range, ph_lin, hex_lin, model=model)
        self.assertIsInstance(figure, Figure)
        for report in (html, html_3d):
            self.assertIn("01.01.26", report)
            self.assertIn("01.02.26", report)


if __name__ == "__main__":
    unittest.main()

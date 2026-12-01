"""Exercise input discovery and CLI dispatch without running expensive GP fits."""

from contextlib import redirect_stderr, redirect_stdout
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
from types import ModuleType, SimpleNamespace
import unittest
from unittest.mock import Mock, patch

from gp_surface_analysis.cli import _find_input_xlsx, _write_outputs, main


class InputDiscoveryTests(unittest.TestCase):
    def setUp(self):
        self.directory = TemporaryDirectory()
        self.addCleanup(self.directory.cleanup)
        self.root = Path(self.directory.name)
        cwd = patch("gp_surface_analysis.cli.Path.cwd", return_value=self.root)
        cwd.start()
        self.addCleanup(cwd.stop)

    def test_finds_workbook_ignoring_lock_files_and_directories(self):
        workbook = self.root / "data.XLSX"
        workbook.touch()
        (self.root / "~$data.xlsx").touch()
        (self.root / "folder.xlsx").mkdir()
        with redirect_stdout(StringIO()):
            self.assertEqual(_find_input_xlsx(), workbook)

    def test_no_workbooks(self):
        with self.assertRaisesRegex(ValueError, "no .xlsx file found"):
            _find_input_xlsx()

    def test_multiple_workbooks_listed_in_sorted_order(self):
        (self.root / "b.xlsx").touch()
        (self.root / "a.xlsx").touch()
        with self.assertRaisesRegex(ValueError, "a.xlsx\n  b.xlsx"):
            _find_input_xlsx()


class CliTests(unittest.TestCase):
    def test_help_exits_successfully_without_importing_analysis(self):
        with patch.dict("sys.modules", {"gp_surface_analysis.analysis": None}):
            with redirect_stdout(StringIO()) as output:
                with self.assertRaises(SystemExit) as error:
                    main(["--help"])
        self.assertEqual(error.exception.code, 0)
        self.assertIn("xlsx_path", output.getvalue())

    def test_missing_explicit_input_reports_usage(self):
        with TemporaryDirectory() as directory:
            missing = str(Path(directory) / "missing.xlsx")
            with redirect_stderr(StringIO()) as output:
                with self.assertRaises(SystemExit) as error:
                    main([missing])
        self.assertEqual(error.exception.code, 2)
        self.assertIn("input workbook does not exist", output.getvalue())

    def test_ambiguous_discovery_reports_usage(self):
        with patch("gp_surface_analysis.cli._find_input_xlsx", side_effect=ValueError("ambiguous input")):
            with redirect_stderr(StringIO()) as output:
                with self.assertRaises(SystemExit) as error:
                    main([])
        self.assertEqual(error.exception.code, 2)
        self.assertIn("ambiguous input", output.getvalue())

    def test_dispatches_explicit_and_discovered_input(self):
        analysis = ModuleType("gp_surface_analysis.analysis")
        results = SimpleNamespace(tables={}, figures={}, html={})
        analysis.main = Mock(return_value=results)
        with TemporaryDirectory() as directory:
            workbook = Path(directory) / "data.xlsx"
            workbook.touch()
            with patch.dict("sys.modules", {"gp_surface_analysis.analysis": analysis}), \
                    patch("gp_surface_analysis.cli._write_outputs") as write_outputs:
                self.assertEqual(main([str(workbook)]), 0)
                analysis.main.assert_called_once_with(workbook)
                write_outputs.assert_called_once_with(results, Path("."))
                analysis.main.reset_mock()
                with patch("gp_surface_analysis.cli._find_input_xlsx", return_value=workbook):
                    self.assertEqual(main([]), 0)
                analysis.main.assert_called_once_with(workbook)

    def test_output_folder_is_passed_to_writer(self):
        analysis = ModuleType("gp_surface_analysis.analysis")
        analysis.main = Mock(return_value=object())
        with TemporaryDirectory() as directory:
            workbook = Path(directory) / "data.xlsx"
            workbook.touch()
            output_folder = Path(directory) / "reports"
            with patch.dict("sys.modules", {"gp_surface_analysis.analysis": analysis}), \
                    patch("gp_surface_analysis.cli._write_outputs") as writer:
                self.assertEqual(main([str(workbook), "--output-folder", str(output_folder)]), 0)
            writer.assert_called_once_with(analysis.main.return_value, output_folder)

    def test_writes_tables_figures_and_html_to_new_folder(self):
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        import pandas as pd

        figure, axis = plt.subplots()
        axis.plot([0, 1], [0, 1])
        plt.close(figure)
        results = SimpleNamespace(
            tables={"summary.csv": pd.DataFrame({"value": [1, 2]})},
            figures={"surface.png": figure},
            html={"interactive.html": "<html>Report \u03bc</html>"},
        )
        with TemporaryDirectory() as directory:
            folder = Path(directory) / "nested" / "reports"
            with redirect_stdout(StringIO()):
                _write_outputs(results, folder)
            self.assertEqual({path.name for path in folder.iterdir()}, {
                "summary.csv", "surface.png", "surface.svg", "interactive.html",
            })
            self.assertEqual((folder / "summary.csv").read_text(), "value\n1\n2\n")
            self.assertEqual((folder / "interactive.html").read_text(encoding="utf-8"),
                             results.html["interactive.html"])
            self.assertTrue((folder / "surface.png").read_bytes().startswith(b"\x89PNG"))
            self.assertIn("<svg", (folder / "surface.svg").read_text())


if __name__ == "__main__":
    unittest.main()

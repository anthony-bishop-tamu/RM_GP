"""Exercise input discovery and CLI dispatch without running expensive GP fits."""

from contextlib import redirect_stderr, redirect_stdout
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
from types import ModuleType
import unittest
from unittest.mock import Mock, patch

from gp_surface_analysis.cli import _find_input_xlsx, main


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
        analysis.main = Mock()
        with TemporaryDirectory() as directory:
            workbook = Path(directory) / "data.xlsx"
            workbook.touch()
            with patch.dict("sys.modules", {"gp_surface_analysis.analysis": analysis}):
                self.assertEqual(main([str(workbook)]), 0)
                analysis.main.assert_called_once_with(workbook)
                analysis.main.reset_mock()
                with patch("gp_surface_analysis.cli._find_input_xlsx", return_value=workbook):
                    self.assertEqual(main([]), 0)
                analysis.main.assert_called_once_with(workbook)


if __name__ == "__main__":
    unittest.main()

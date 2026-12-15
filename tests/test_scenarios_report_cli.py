import io
import json
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path

from exoplanet_transit_lab.cli import main
from exoplanet_transit_lab.io import (
    load_json, load_light_curve_csv, save_json, save_light_curve_csv)
from exoplanet_transit_lab.report import (
    analyze_light_curve, render_markdown_report, summarise_report)
from exoplanet_transit_lab.scenarios import SCENARIOS, get_scenario


class TestScenarios(unittest.TestCase):
    def test_all_scenarios_build(self):
        for name in SCENARIOS:
            curve = get_scenario(name).build()
            self.assertEqual(curve.label, name)
            self.assertTrue(curve.meta["synthetic"])
            self.assertGreater(len(curve), 1000)

    def test_unknown_scenario_rejected(self):
        with self.assertRaises(ValueError):
            get_scenario("kepler_186f")


class TestReport(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        scenario = get_scenario("hot_jupiter")
        cls.report = analyze_light_curve(
            scenario.build(),
            min_period_days=scenario.search_min_period,
            max_period_days=scenario.search_max_period,
            min_duty_cycle=scenario.search_min_duty_cycle,
            n_bootstrap=8)

    def test_report_structure_and_recovery(self):
        report = self.report
        self.assertTrue(report["synthetic_data"])
        self.assertIn("not a real exoplanet", report["disclaimer"])
        self.assertLess(abs(report["recovery"]["period_error_days"]), 0.002)
        self.assertLess(abs(report["recovery"]["depth_error_ppm"]), 1000)
        self.assertEqual(report["vetting"]["verdict"],
                         "planet_candidate_synthetic")

    def test_markdown_report_contents(self):
        markdown = render_markdown_report(self.report)
        for needle in ("# Transit analysis report", "BLS detection",
                       "Trapezoid fit", "Vetting", "Ground-truth recovery",
                       "Synthetic light curve"):
            self.assertIn(needle, markdown)

    def test_summary_line(self):
        line = summarise_report(self.report)
        self.assertIn("hot_jupiter", line)
        self.assertIn("SDE=", line)


class TestIOAndCLI(unittest.TestCase):
    def test_csv_round_trip(self):
        curve = get_scenario("hot_jupiter").build()
        with tempfile.TemporaryDirectory() as tmp:
            path = save_light_curve_csv(curve, Path(tmp) / "lc.csv")
            loaded = load_light_curve_csv(path)
            self.assertEqual(len(loaded), len(curve))
            self.assertAlmostEqual(float(loaded.flux[10]),
                                   float(curve.flux[10]), places=7)

    def test_json_round_trip(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = save_json({"a": 1.5}, Path(tmp) / "x.json")
            self.assertEqual(load_json(path), {"a": 1.5})

    def test_cli_generate_and_detect(self):
        with tempfile.TemporaryDirectory() as tmp:
            out_csv = str(Path(tmp) / "lc.csv")
            with redirect_stdout(io.StringIO()):
                self.assertEqual(main(
                    ["generate", "--scenario", "hot_jupiter",
                     "--out", out_csv]), 0)
            self.assertTrue(Path(out_csv).exists())
            buffer = io.StringIO()
            with redirect_stdout(buffer):
                self.assertEqual(main(
                    ["detect", "--scenario", "hot_jupiter"]), 0)
            payload = json.loads(buffer.getvalue())
            self.assertLess(abs(payload["period_days"] - 3.524) / 3.524,
                            0.005)

    def test_cli_report_writes_files(self):
        with tempfile.TemporaryDirectory() as tmp:
            with redirect_stdout(io.StringIO()):
                self.assertEqual(main(
                    ["report", "--scenario", "eclipsing_binary",
                     "--out-dir", tmp, "--bootstrap", "4"]), 0)
            report = load_json(Path(tmp) / "eclipsing_binary_report.json")
            self.assertEqual(report["vetting"]["verdict"],
                             "false_positive_suspect")
            self.assertTrue(
                (Path(tmp) / "eclipsing_binary_report.md").exists())


if __name__ == "__main__":
    unittest.main()

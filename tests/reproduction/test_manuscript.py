"""Check that manuscript scopes preserve the published inputs and figure meaning."""
import copy
import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from benchmarks.paper.analysis import load_index, processed_cases, save_tables
from benchmarks.paper.manuscript import select_index


ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "benchmarks/paper/data"


def case_keys(cases):
    return {(case["model"], case["id"]) for case in cases}


class ManuscriptTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.index = load_index(DATA)

    def test_published_scans_and_notation_map_to_the_same_hamiltonians(self):
        groups = {}
        for case in self.index["cases"]:
            groups.setdefault(case["manuscript"]["benchmark"], []).append(case)
        self.assertEqual(set(groups), {"repulsive_u", "pairing_delta", "historical_u2"})
        expected = {
            "repulsive_u": ([0, .25, .5, .75, 1, 1.25, 1.5, 2], "U", "U1", "main", "benchmark_combined", 0, "a-d", -3.5, 4),
            "pairing_delta": ([0, .05, .1, .15, .2, .25, .3], "Delta", "Delta", "main", "benchmark_combined", 1, "e-h", -5, 4),
            "historical_u2": ([-.6, -.5, -.4, -.3, -.2, -.1, 0], "U2", "U2", "historical", "benchmark_historical_u2", 0, "a-d", -7, 1),
        }
        for group, (grid, scan_parameter, solver_parameter, section, figure, row, panels, mu, beta) in expected.items():
            with self.subTest(benchmark=group):
                cases = groups[group]
                self.assertEqual([case["parameters"][solver_parameter] for case in cases], grid)
                for case in cases:
                    params, mapping = case["parameters"], case["manuscript"]
                    self.assertEqual((params["Lx"], params["Ly"], params["t"], params["mu"], params["beta"]), (3, 3, 1, mu, beta))
                    self.assertEqual((mapping["section"], mapping["figure"], mapping["figure_row"], mapping["panels"]), (section, figure, row, panels))
                    self.assertEqual(mapping["scan_parameter"], scan_parameter)
                    self.assertEqual(mapping["solver_parameter"], solver_parameter)
                    self.assertEqual(case["x"], params[solver_parameter])
                    if section == "main":
                        self.assertEqual(params["U2"], 0)
                        self.assertLess(params["mu"], -3 * params["t"] - abs(params.get("Delta", 0)))
                    else:
                        self.assertEqual(params["U1"], 1)
                    if group == "repulsive_u":
                        self.assertEqual(params["U2"], 0)
                    if group == "pairing_delta":
                        self.assertEqual((params["nmax"], params["ncut"]), (3, 4))
                    else:
                        self.assertEqual(params.get("Delta", 0), 0)

    def test_main_and_historical_partition_the_archived_campaign(self):
        all_cases = select_index(self.index, scope="all")["cases"]
        main_default = select_index(self.index)["cases"]
        main = select_index(self.index, scope="main")["cases"]
        historical = select_index(self.index, scope="historical")["cases"]
        self.assertEqual(main_default, main)
        self.assertEqual((len(all_cases), len(main), len(historical)), (22, 15, 7))
        self.assertEqual(case_keys(main) | case_keys(historical), case_keys(all_cases))
        self.assertFalse(case_keys(main) & case_keys(historical))
        self.assertEqual(len(select_index(self.index, models=("number_conserving",), scope="main")["cases"]), 8)
        self.assertEqual(len(select_index(self.index, models=("pairing",), scope="main")["cases"]), 7)
        with self.assertRaises(ValueError):
            select_index(self.index, models=("pairing",), scope="historical")

    def test_selection_preserves_source_inputs_seeds_and_numeric_records(self):
        original = json.loads((DATA / "index.json").read_text())
        before = copy.deepcopy(original)
        selected = select_index(original, scope="main")
        source_by_key = {(case["model"], case["id"]): case for case in original["cases"]}
        for case in selected["cases"]:
            source = source_by_key[(case["model"], case["id"])]
            self.assertEqual({key: value for key, value in case.items() if key != "manuscript"}, source)
            if case["model"] == "pairing":
                seed_file = DATA / case["input_dir"] / "seeds.txt"
                self.assertEqual(seed_file, DATA / source["input_dir"] / "seeds.txt")
                self.assertEqual(len(seed_file.read_text().splitlines()), 128)
        selected["cases"][0]["parameters"]["U2"] = 99
        selected["cases"][0]["observables"]["density_total"]["dqmc"] = 99
        self.assertEqual(original, before)

    def test_processed_blocks_follow_case_selection_within_each_solver(self):
        for scope, count, block_count in (("main", 15, 600), ("historical", 7, 280), ("all", 22, 880)):
            with self.subTest(scope=scope):
                index = select_index(self.index, scope=scope)
                cases, blocks = processed_cases(index, DATA)
                self.assertEqual((len(cases), len(blocks)), (count, block_count))
                self.assertEqual({(block["model"], block["case"]) for block in blocks}, case_keys(cases))

    def test_plan_validates_scope_before_creating_output(self):
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "not-created"
            command = [sys.executable, str(ROOT / "reproduce.py"), "--plan", "--output", str(output)]
            default = subprocess.run(command, capture_output=True, text=True)
            self.assertEqual(default.returncode, 0, default.stderr)
            self.assertIn("Mode: full", default.stdout)
            self.assertIn("Scope: main; 15 paper points.", default.stdout)
            self.assertIn("U scan, 8 points -> benchmark_combined.pdf (a-d)", default.stdout)
            self.assertIn("Delta scan, 7 points -> benchmark_combined.pdf (e-h)", default.stdout)
            paired = subprocess.run(command + ["--scope", "main", "--model", "pairing"], capture_output=True, text=True)
            self.assertEqual(paired.returncode, 0, paired.stderr)
            self.assertIn("benchmark_combined_pairing.pdf (e-h)", paired.stdout)
            historical = subprocess.run(command + ["--scope", "historical"], capture_output=True, text=True)
            self.assertEqual(historical.returncode, 0, historical.stderr)
            self.assertIn("historical", historical.stdout)
            self.assertIn("7 points", historical.stdout)
            invalid = subprocess.run(command + ["--scope", "historical", "--model", "pairing"], capture_output=True, text=True)
            self.assertNotEqual(invalid.returncode, 0)
            self.assertFalse(output.exists())

    def test_exported_tables_carry_the_current_manuscript_coordinates(self):
        cases, blocks = processed_cases(self.index, DATA)
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary)
            save_tables(cases, blocks, output)
            with (output / "observables.csv").open(newline="") as handle:
                rows = list(csv.DictReader(handle))
            self.assertEqual(len(rows), 88)
            by_key = {(case["model"], case["id"]): case for case in cases}
            fields = ("benchmark", "section", "figure", "figure_row", "panels", "scan_parameter", "solver_parameter")
            for row in rows:
                mapping = by_key[(row["model"], row["case"])]["manuscript"]
                for field in fields:
                    expected = "" if mapping[field] is None else str(mapping[field])
                    self.assertEqual(row[field], expected)
            exported = json.loads((output / "records.json").read_text())
            self.assertEqual([case["manuscript"] for case in exported], [case["manuscript"] for case in cases])


if __name__ == "__main__":
    unittest.main()

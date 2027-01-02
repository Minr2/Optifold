#tests for coverage.py - so run with python3 test_coverage.py.
import csv
import json
import subprocess

import sys

import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

SCRIPT = Path(__file__).with_name("coverage.py").resolve()
class CoverageTests(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.folder = Path(temp.name)

        # Same AGST reference in both reports. B has no partner for G.
        ref = "0,0,0,4,0,0,8,0,0,12,0,0"
        self.a = {
            "entries": [
                {"aa": "A-GST", "ca": ref},
                {"aa": "ALGST", "ca": "0,0,0,2,0,0,4,0,0,10,0,0,12,0,0"},
            ],
            "scores": [0.9, -1, 1, 0.84, 0.9],
            "statistics": {"msaLDDT": 0.728},
        }
        self.b = {
            "entries": [
                {"aa": "A-ST", "ca": "1,0,0,9,0,0,13,0,0"},
                {"aa": "AGST", "ca": ref},
            ],
            "scores": [0.8, -1, 0.8, 0.8],
            "statistics": {"msaLDDT": 0.6},
        }

    def run_tool(self, *args):
        # Use temporary files so running the tests never changes your own reports.
        (self.folder / "a.json").write_text(json.dumps(self.a))
        (self.folder / "b.json").write_text(json.dumps(self.b))
        return subprocess.run(
            [sys.executable, "-B", SCRIPT, "a.json", "b.json", *args],
            cwd=self.folder, capture_output=True, text=True, timeout=15,
        )

    def test_original_and_shared_rankings(self):
        result = self.run_tool()
        self.assertEqual(result.returncode, 0, result.stderr)
        lines = [" ".join(line.split()) for line in result.stdout.splitlines()]
        self.assertIn("Shared positions 3 (75.0%)", lines)
        self.assertIn("Optifold separate 62.5 100.0 B", lines)
        self.assertIn("Optifold shared 50.0 100.0 B", lines)
        self.assertIn("Original vs shared Ranking changed (A to B)", lines)
        self.assertIn("Coverage effect Same leader (B)", lines)

    def test_ftsy_example(self):
        result = subprocess.run(
            [sys.executable, "-B", SCRIPT, "a.json", "b.json"],
            cwd=SCRIPT.parent, capture_output=True, text=True, timeout=15,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        lines = result.stdout.splitlines()
        plain = [" ".join(line.split()) for line in lines]
        self.assertIn("Shared positions 270 (89.1%)", plain)
        self.assertIn("Coverage effect Ranking changed (B to A)", plain)
        self.assertNotIn("\t", result.stdout)
        header = next(i for i, line in enumerate(lines) if line.startswith("Comparison"))
        for row in lines[header + 1:header + 5]:
            self.assertIn(row[lines[header].index("Leads"):], ("A", "B"))

    def test_coverage_alone_changes_the_ranking(self):
        # Move G away from its neighbors in A. Only A's separate score uses G.
        self.a["entries"][1]["ca"] = "0,0,0,2,0,0,40,0,0,8,0,0,12,0,0"
        self.b["entries"][0]["ca"] = "1,0,0,10,0,0,13,0,0"
        result = self.run_tool()
        self.assertEqual(result.returncode, 0, result.stderr)
        lines = [" ".join(line.split()) for line in result.stdout.splitlines()]
        self.assertIn("Original vs shared Same leader (A)", lines)
        self.assertIn("Coverage effect Ranking changed (B to A)", lines)

    def test_galaxy_outputs(self):
        # The first residue scores zero. The second has no score at all.
        self.b["scores"][0] = 0
        self.b["statistics"]["msaLDDT"] = 0.4
        result = self.run_tool("--out-dir", "results")
        self.assertEqual(result.returncode, 0, result.stderr)
        folder = self.folder / "results"
        self.assertIn("Coverage effect Same leader (B)", (folder / "report.html").read_text())
        with (folder / "positions.tsv").open() as file:
            rows = list(csv.DictReader(file, delimiter="\t"))
        self.assertEqual([r["aa"] for r in rows], list("AGST"))
        self.assertEqual(float(rows[0]["b_fm_pct"]), 0)
        self.assertEqual(rows[1]["b_fm_pct"], "NA")
        self.assertEqual(rows[1]["b_pos"], "NA")
        self.assertEqual(rows[2]["a_col"], "4")
        self.assertEqual(rows[2]["b_col"], "3")
        self.assertEqual(rows[2]["neighbors"], "2")
        self.assertEqual(float(rows[2]["a_shared_pct"]), 25)


    def test_runtime_flags_and_refinement(self):
        self.a["statistics"]["cmdString"] = "--threads 4 -v 2 --guide-tree 'job A/tree' --fast 0"
        self.b["statistics"]["cmdString"] = "--threads=8 -v 3 --guide-tree=treeB --fast 0"
        result = self.run_tool()
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertNotIn("Warning", result.stdout)

        self.b["statistics"]["cmdString"] += " --refine-iters 2"
        result = self.run_tool("--out-dir", "results")
        self.assertEqual(result.returncode, 0, result.stderr)
        html = (self.folder / "results/report.html").read_text()
        self.assertIn("Warning: FoldMason settings differ", html)

    def test_aligned_residue_without_a_column_score(self):
        # A is aligned but unscored in report B. G is a real gap.
        self.b["scores"][0] = -1
        self.b["statistics"]["msaLDDT"] = 0.4
        self.b["entries"][0]["ca"] = "45,0,0,9,0,0,13,0,0"
        result = self.run_tool()
        self.assertEqual(result.returncode, 0, result.stderr)
        lines = [" ".join(line.split()) for line in result.stdout.splitlines()]
        self.assertIn("Shared positions 3 (75.0%)", lines)
        self.assertIn("Reuse shared scores 88.0 80.0 A", lines)
        self.assertIn("Optifold shared 50.0 33.333333 A", lines)

    def test_distance_cutoff(self):
        # A to S is exactly 15 Å. S to T is 16 Å.
        ref = "-1,0,0,4,0,0,14,0,0,30,0,0"
        self.a["entries"][0]["ca"] = ref
        self.b["entries"][1]["ca"] = ref
        result = self.run_tool("--out-dir", "results")
        self.assertEqual(result.returncode, 0, result.stderr)

        with (self.folder / "results/positions.tsv").open() as file:
            rows = list(csv.DictReader(file, delimiter="\t"))
            
        self.assertEqual([r["neighbors"] for r in rows], ["1", "0", "1", "0"])
        self.assertEqual(rows[3]["a_shared_pct"], "NA")

    def test_three_structures_are_rejected(self):
        self.a["entries"].append({"aa": "AGST-", "ca": "1,0,0,2,0,0,3,0,0,4,0,0"})
        result = self.run_tool("--out-dir", "results")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("exactly two structures", result.stderr)
        self.assertFalse((self.folder / "results").exists())


if __name__ == "__main__":
    unittest.main(verbosity=2)

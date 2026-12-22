"""Regression tests for the replication bundle. No network access required."""
import csv
import json
import re
from pathlib import Path
from shutil import copytree
from tempfile import TemporaryDirectory
import unittest

from check_notebook import ROOT, OUTPUTS, compare_reference, compare_runs

REFERENCE = ROOT / "reference"


class OutputChecks(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.copy = Path(tmp.name) / "copy"
        copytree(REFERENCE, self.copy)

    def change(self, name, column, value, index=0):
        with (REFERENCE / name).open(encoding="utf-8", newline="") as f:
            rows = list(csv.DictReader(f))
        self.assertNotEqual(rows[index][column], value)
        rows[index][column] = value
        with (self.copy / name).open("w", encoding="utf-8", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=rows[0].keys())
            writer.writeheader()
            writer.writerows(rows)

    def test_unchanged_outputs_pass(self):
        self.assertEqual(set(OUTPUTS), {p.name for p in REFERENCE.iterdir() if p.suffix in (".csv", ".txt")})
        compare_runs(self.copy, REFERENCE)
        compare_reference(self.copy, REFERENCE)

    def test_single_field_changes_fail(self):
        # Keep the reported status intact when changing a numerical result.
        for name, column, value, index in [
            ("comparison.csv", "computed", "999.000000000000", 0),
            ("comparison.csv", "reported", "999", 0),
            ("comparison.csv", "computed_minus_reported", "+1e-9", 0),
            ("checks.csv", "status", "REVIEW", 0),
            ("table5_certificates.csv", "enclosure_hi", "999", 0),
            ("table5_certificates.csv", "enclosure_lo", "NaN", 0),
            ("table5_matrices.csv", "x13", "999", 0),
            ("table5_matrices.csv", "x26", "0.000000000", 1),
            ("table5_matrices.csv", "delta_cs", "inf", 2),
            ("table7_networks.csv", "CS", "999", 0),
            ("table7_networks.csv", "min_post_q", "0", 17),
        ]:
            with self.subTest(name=name, column=column):
                self.change(name, column, value, index)
                with self.assertRaisesRegex(ValueError, name):
                    compare_runs(self.copy, REFERENCE)
                with self.assertRaises(ValueError):
                    compare_reference(REFERENCE, self.copy)
                (self.copy / name).write_bytes((REFERENCE / name).read_bytes())

    def test_table5_estimate_must_come_from_saved_endpoints(self):
        name = "comparison.csv"
        with (REFERENCE / name).open(encoding="utf-8", newline="") as f:
            rows = list(csv.DictReader(f))
        index = next(i for i, row in enumerate(rows) if row["case"] == "T5")
        self.change(name, "computed", "-0.474999999999", index)
        with self.assertRaisesRegex(ValueError, "Inconsistent Table 5"):
            compare_reference(self.copy, REFERENCE)

    def test_missing_or_truncated_output(self):
        path = self.copy / "table7_networks.csv"
        path.write_bytes(path.read_bytes().splitlines(keepends=True)[0])
        with self.assertRaises(ValueError):
            compare_reference(self.copy, REFERENCE)
        path.unlink()
        with self.assertRaises(FileNotFoundError):
            compare_runs(self.copy, REFERENCE)

    def test_summary_versions_can_differ_only_across_environments(self):
        path = self.copy / "summary.txt"
        text = path.read_text(encoding="utf-8")
        path.write_text(re.sub(r"Python [0-9.]+", "Python 3.99.0", text), encoding="utf-8")
        compare_reference(self.copy, REFERENCE)
        with self.assertRaisesRegex(ValueError, "summary.txt"):
            compare_runs(self.copy, REFERENCE)
        path.write_text(text.replace("48/48", "47/48"), encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "summary.txt"):
            compare_reference(self.copy, REFERENCE)


class ReleaseLinks(unittest.TestCase):
    def test_colab_and_download_links_use_citation_version(self):
        citation = (ROOT / "CITATION.cff").read_text(encoding="utf-8")
        tag = "v" + re.search(r"^version: ([0-9.]+)$", citation, re.M)[1]
        readme = (ROOT / "README.md").read_text(encoding="utf-8")
        links = re.findall(r"https://colab\.research\.google\.com/github/[^)\s]+", readme)
        target = ("https://colab.research.google.com/github/kotamurayama/network-merger/"
                  f"blob/{tag}/Network_Merger.ipynb")
        self.assertEqual(links, [target, target])
        self.assertIn(f"/archive/refs/tags/{tag}.zip", readme)

    def test_bound_notes_identify_the_implementation(self):
        notebook = json.loads((ROOT / "Network_Merger.ipynb").read_text(encoding="utf-8"))
        cells = ["".join(c["source"]) for c in notebook["cells"]]
        heading = next(i for i, s in enumerate(cells) if s.startswith("## Table 5 · Global bounds"))
        for name in ("upper_enclosure", "run_certificates"):
            self.assertIn("def " + name + "(", cells[heading + 1])
            for source in ("verify.py", "Certificates.md", "Report.html"):
                self.assertIn(name, (ROOT / source).read_text(encoding="utf-8"))
        for note in ("Certificates.md", "Report.html"):
            self.assertIn("verify.py", (ROOT / note).read_text(encoding="utf-8"))
        self.assertIn("verify.py", cells[-1])


if __name__ == "__main__":
    unittest.main()

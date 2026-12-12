"""Ensure a stale replay cannot pass the numerical comparison in CI."""

import tempfile
import unittest
from pathlib import Path

from validation.compare import TABLES, compare

SOURCE = "run,case,hits,p,integrated_or_exact\ntop,repeat,12,0.12,\n"


class CompareTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.archive = Path(tmp.name) / "archive"
        self.replay = Path(tmp.name) / "replay"
        for folder in (self.archive, self.replay):
            for name in TABLES:
                table = folder / name
                table.parent.mkdir(parents=True, exist_ok=True)
                table.write_text(SOURCE, encoding="utf8")

    def test_allow_roundoff_but_check_each_table(self):
        for name in TABLES:
            table = self.replay / name
            with self.subTest(name=name):
                table.write_text(SOURCE.replace("0.12", "0.13"), encoding="utf8")
                with self.assertRaisesRegex(ValueError, "line 2 p"):
                    compare(self.archive, self.replay)
                table.write_text(SOURCE.replace("0.12", "0.12000000001"), encoding="utf8")
        compare(self.archive, self.replay)

    def test_exact_schema_labels_counts_and_missing_estimates(self):
        for changed in (
            SOURCE.replace("case", "name"),
            SOURCE.replace("repeat", "void"),
            SOURCE.replace(",12,", ",12.000000001,"),
            SOURCE.replace("0.12,", "0.12,0"),
            SOURCE.replace("0.12", "nan"),
            SOURCE.replace("0.12,", "0.12"),
            SOURCE.splitlines()[0],
            SOURCE + "top,repeat,12,0.12,\n",
        ):
            with self.subTest(changed=changed), self.assertRaises(ValueError):
                (self.replay / "exits/histograms.csv").write_text(changed, encoding="utf8")
                compare(self.archive, self.replay)

    def test_missing_output_and_self_comparison_fail(self):
        with self.assertRaises(ValueError):
            compare(self.archive, self.archive)
        (self.replay / "early/summary.csv").rename(self.replay / "misplaced.csv")
        with self.assertRaises(FileNotFoundError):
            compare(self.archive, self.replay)

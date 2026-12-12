"""Try corrupted copies and check that the pipeline rejects them before publication."""

import csv
import gzip
import io
import json
import shutil
import tempfile
import unittest
from pathlib import Path

from excursion_bias import analyze, bounds, confidence, void_stats
from validation.verify import MANIFEST, digest, verify

ROOT = Path(__file__).resolve().parents[1] / "results"


def change(table, field, value):
    lines = table.splitlines()
    row = lines[1].split(",")
    row[lines[0].split(",").index(field)] = str(value)
    lines[1] = ",".join(row)
    return "\n".join(lines) + "\n"


class IntegrityTests(unittest.TestCase):
    def test_manifest_covers_numerical_files_and_detects_changed_byte(self):
        files = {
            p.relative_to(ROOT).as_posix()
            for p in ROOT.rglob("*")
            if p.suffix in (".csv", ".gz", ".json")
        }
        entries = {s.split("  ")[1] for s in MANIFEST.read_text().splitlines()}
        self.assertEqual(files, entries)
        self.assertEqual(verify(ROOT), len(files))
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / "results"
            shutil.copytree(ROOT, root, ignore=shutil.ignore_patterns("*.pdf", "*.png"))
            path = root / "exits" / "top.json"
            meta = json.loads(path.read_text())
            meta["size"] *= 2
            path.write_text(json.dumps(meta))
            with self.assertRaisesRegex(ValueError, "top.json"):
                verify(root)

    def test_hash_checks_content_not_line_endings_or_gzip_metadata(self):
        with tempfile.TemporaryDirectory() as tmp:
            a, b = Path(tmp) / "a.csv", Path(tmp) / "b.csv.gz"
            a.write_bytes(b"test\n")
            b.write_bytes(gzip.compress(b"test\r\n"))
            self.assertEqual(digest(a), digest(b))
            b.write_bytes(gzip.compress(b"test2\r\n"))
            self.assertNotEqual(digest(a), digest(b))

    def test_invalid_halo_confirmations_fail_before_computing_signs(self):
        good = (ROOT / "confirmation.csv").read_text()
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)
            shutil.copy(ROOT / "path-moments.csv", path)
            for key, bad in (("p", 100), ("p", -1), ("p", "nan"), ("d1", 2), ("d2", -20)):
                with self.subTest(key=key, value=bad):
                    text = change(good, key, bad)
                    (path / "confirmation.csv").write_text(text)
                    with self.assertRaises(ValueError):
                        bounds.report(io.StringIO(text))
                    with self.assertRaises(ValueError):
                        confidence.report(path)

    def test_invalid_first_hit_mass_does_not_enter_summary(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            shutil.copy(ROOT / "early/run.json", root)
            good = (ROOT / "early/batches.csv").read_text()
            for key, bad in (("p", -1), ("p", 1), ("sample_p", 0.00001)):
                (root / "batches.csv").write_text(change(good, key, bad))
                with self.assertRaises(ValueError):
                    analyze.analyze(root)
            self.assertFalse((root / "summary.csv").exists())

    def test_invalid_input_preserves_both_existing_summaries(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for name in ("top.csv.gz", "top.json"):
                shutil.copy(ROOT / "exits" / name, root)
            tables = [root / f for f in ("responses.csv", "histograms.csv")]
            for table in tables:
                table.write_text("existing")
            with self.assertRaises(FileNotFoundError):
                void_stats.summarize(root)
            self.assertEqual([f.read_text() for f in tables], ["existing", "existing"])

    def test_reject_wrong_stream_or_mesh(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            meta = json.loads((ROOT / "exits/top.json").read_text())
            for key, bad in (("seed", -1), ("step", 5), ("anchor", 4), ("engine", "other")):
                (root / "top.json").write_text(json.dumps({**meta, key: bad}))
                with self.subTest(key=key), self.assertRaises(ValueError):
                    void_stats.read(root, "top")

    def test_zero_hits_still_have_uncertainty(self):
        with (ROOT / "exits/histograms.csv").open() as stream:
            zeros = [r for r in csv.DictReader(stream) if r["hits"] == "0"]
        self.assertTrue(zeros)
        for r in zeros:
            self.assertEqual(float(r["wilson_low"]), 0)
            self.assertGreater(float(r["wilson_high"]), 0)

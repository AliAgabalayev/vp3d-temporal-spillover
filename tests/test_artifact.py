import json
from pathlib import Path
import shutil
import tempfile
import unittest
from src.artifact import ROOT, specimens, write_tables
from src.demo import response, clean_neighbours

class EvidenceTests(unittest.TestCase):
    def test_matches_reference_numbers_and_flags(self):
        summary, lags = specimens()
        self.assertEqual(23, summary["support"]["sequences"])
        self.assertEqual(153840, summary["support"]["cells"])
        self.assertEqual(8, len(lags))
        self.assertFalse(lags["pre", "0-50ms"]["interpretable"])
        self.assertFalse(lags["post", "0-50ms"]["interpretable"])
        rows = summary["spillover"]
        self.assertEqual([8.85, 6.66], [round(r["registered"]["estimate"], 2) for r in rows])
        self.assertEqual([4.21, 2.91], [round(r["matched"]["adjusted"]["estimate"], 2) for r in rows])

    def test_tampered_input_is_refused(self):
        with tempfile.TemporaryDirectory() as d:
            data = Path(d) / "data"
            shutil.copytree(ROOT / "data", data)
            path = data / "v1_summary.json"
            path.write_bytes(path.read_bytes() + b" ")
            with self.assertRaisesRegex(ValueError, "Checksum mismatch"):
                specimens(data)

    def test_outputs(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d)
            write_tables(*specimens(), p)
            answer = json.loads((p / "findings.json").read_text())
            self.assertFalse(answer["tangent_reaches_target"])
            self.assertTrue(answer["both_auroc_intervals_include_zero"])
            self.assertEqual(1250, answer["matched_frames_per_arm"])
            self.assertEqual(4, len(list(p.glob("*.csv"))))

class DemoTests(unittest.TestCase):
    def test_no_residual_no_change(self):
        self.assertEqual((0., 0., 0.), response([1.] * 5, [0.] * 5))

    def test_centred_window_changes_both_sides(self):
        rows = clean_neighbours()
        for i in (-2, -1, 1, 2):
            self.assertNotEqual(rows[i][0], 0.)

    def test_input_shape(self):
        with self.assertRaises(ValueError):
            response([0.], [0.] * 5)

if __name__ == "__main__":
    unittest.main()

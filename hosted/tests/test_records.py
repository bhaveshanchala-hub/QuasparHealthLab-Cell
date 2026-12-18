"""The hosted record-correctness scorecard runs clean on small cases and counts every category it names."""
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from hosted.bench import records   # noqa: E402


class HostedRecordScorecard(unittest.TestCase):
    def test_no_record_defect_through_two_labs_a_freeze_outcomes_and_a_restart(self):
        result = records.run([1, 3, 20])
        self.assertEqual(result["defects"], 0, result["defect_list"][:5])
        for c in result["categories"]:
            self.assertGreater(c["checked"], 0, c["name"])
        self.assertEqual((result["labs"], result["restarts"]), (2, 1))
        self.assertEqual(result["refused_sizes"], [{"targets": 1001, "status": 422}])


if __name__ == "__main__":
    unittest.main(verbosity=1)

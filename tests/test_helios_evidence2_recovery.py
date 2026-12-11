"""Backup and restore checks for the private evidence-library-2 cache, on a synthetic folder (no private data)."""
import json
import sys
import tarfile
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import helios_evidence2_recovery as hr  # noqa: E402


class Recovery(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        root = Path(self.tmp.name)
        self.build, self.out = root / "evlib2", root / "backups"
        (self.build / "tmp_x").mkdir(parents=True)
        (self.build / "questions_dev_0.json").write_text(json.dumps([{"qid": "dev_0_0"}]))
        (self.build / "judge_map_dev.json").write_text(json.dumps({"dev_0_0": {"A": "d0"}}))
        (self.build / "WRITING.md").write_text("instructions\n")
        (self.build / "tmp_x" / "scratch.txt").write_text("scratch\n")

    def tearDown(self):
        self.tmp.cleanup()

    def test_inventory_counts_and_kinds(self):
        inv = hr.inventory(self.build)
        self.assertEqual(inv["n_files"], 4)
        self.assertEqual({f["path"] for f in inv["files"]},
                         {"questions_dev_0.json", "judge_map_dev.json", "WRITING.md", "tmp_x/scratch.txt"})

    def test_backup_restores_exactly_and_leaves_source_unchanged(self):
        before = hr.inventory(self.build)["files"]
        b = hr.backup(self.build, self.out, stamp="T")
        v = hr.verify_backup(b["archive"], self.build)
        self.assertTrue(v["restore_ok"], v["problems"])
        self.assertEqual((v["files_in_manifest"], v["files_restored"]), (4, 4))
        self.assertEqual(v["compared_with_live_cache"],
                         {"only_in_live_cache": [], "only_in_backup": [], "changed_since_backup": []})
        after = hr.inventory(self.build)["files"]
        self.assertEqual([(f["path"], f["sha256"]) for f in before], [(f["path"], f["sha256"]) for f in after])

    def test_corrupted_archive_is_detected(self):
        b = hr.backup(self.build, self.out, stamp="T")
        with open(b["archive"], "ab") as f:
            f.write(b"\0")
        self.assertFalse(hr.verify_backup(b["archive"], self.build)["restore_ok"])

    def test_live_change_after_backup_is_reported(self):
        b = hr.backup(self.build, self.out, stamp="T")
        (self.build / "judge_map_dev.json").write_text("{}")
        (self.build / "judge_dev_0.json").write_text("[]")
        d = hr.verify_backup(b["archive"], self.build)["compared_with_live_cache"]
        self.assertEqual(d["changed_since_backup"], ["evlib2/judge_map_dev.json"])
        self.assertEqual(d["only_in_live_cache"], ["evlib2/judge_dev_0.json"])

    def test_unsafe_member_is_refused(self):
        bad = Path(self.tmp.name) / "bad.tar.gz"
        src = self.build / "WRITING.md"
        with tarfile.open(bad, "w:gz") as tar:
            tar.add(src, arcname="../escape.md")
        with self.assertRaises(SystemExit):
            hr.verify_backup(bad, self.build)

    def test_empty_cache_refuses_backup(self):
        with self.assertRaises(SystemExit):
            hr.backup(Path(self.tmp.name) / "missing", self.out)


if __name__ == "__main__":
    unittest.main(verbosity=1)

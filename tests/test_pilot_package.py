"""Build the versioned researcher-pilot package and check it is safe to distribute.

    python -I tests/test_pilot_package.py

Standard library only. Builds into a temporary directory (nothing is left in the
tree) and asserts: the expected layout, a self-consistent MANIFEST + SHA256SUMS,
the launchers and their pinned install, that participant materials carry no
answers, and that no forbidden/private artifact is present.
"""
import hashlib
import json
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "pilot"))
sys.dont_write_bytecode = True
import make_pilot_package as mpp  # noqa: E402


class PilotPackage(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls._tmp = tempfile.TemporaryDirectory()
        cls.info = mpp.build(ROOT, cls._tmp.name)
        cls.pkg = Path(cls.info["staging"])

    @classmethod
    def tearDownClass(cls):
        cls._tmp.cleanup()

    def test_layout_present(self):
        for rel in ("MANIFEST.json", "SHA256SUMS.txt", "START-HERE.md",
                    "src/workspace.py", "src/vaccine_case.py", "src/vaccine_cases.html",
                    "examples/vaccine-cases/pilot-tasks/task-A/candidates.csv",
                    "examples/vaccine-cases/pilot-tasks/task-B/candidates.csv",
                    "docs/pilot/participant/task-A.md", "docs/pilot/participant/task-B.md",
                    "docs/pilot/coordinator/answer-key.md",
                    "pilot/launch.sh", "pilot/launch-macos.command", "pilot/launch-windows.bat",
                    "pilot/QUICKSTART.md"):
            self.assertTrue((self.pkg / rel).exists(), f"missing {rel}")

    def test_manifest_pins_numpy_and_python(self):
        m = json.loads((self.pkg / "MANIFEST.json").read_text())
        self.assertEqual(m["python"], "3.12")
        self.assertIn("numpy==1.26.4", m["dependencies"])
        self.assertEqual(m["file_count"], len(m["files"]))
        self.assertGreater(m["file_count"], 50)

    def test_sha256sums_match_files(self):
        for line in (self.pkg / "SHA256SUMS.txt").read_text().splitlines():
            if not line.strip():
                continue
            digest, rel = line.split("  ", 1)
            data = (self.pkg / rel).read_bytes()
            self.assertEqual(hashlib.sha256(data).hexdigest(), digest, f"checksum mismatch for {rel}")

    def test_participant_materials_have_no_answers(self):
        part = self.pkg / "docs/pilot/participant"
        for md in part.rglob("*.md"):
            text = md.read_text(encoding="utf-8")
            for leak in ("A = HIT", "B = INDETERMINATE", "Task A = HIT", "Task B = INDETERMINATE"):
                self.assertNotIn(leak, text, f"{md.name} leaks an answer: {leak}")
        # The answer key ships only under coordinator/.
        self.assertFalse((part / "answer-key.md").exists())
        self.assertTrue((self.pkg / "docs/pilot/coordinator/answer-key.md").exists())

    def test_no_forbidden_artifacts(self):
        for p in self.pkg.rglob("*"):
            if p.is_file():
                rel = str(p.relative_to(self.pkg))
                self.assertNotIn(".data-cache", rel)
                self.assertFalse(rel.endswith((".npz", ".npy", ".pt", ".ckpt", ".xlsx", ".xls")),
                                 f"forbidden artifact in package: {rel}")
                self.assertNotEqual(rel, "experiments/evidence-library-2/model.json")

    def test_launchers_pin_the_minimal_install(self):
        sh = (self.pkg / "pilot/launch.sh").read_text()
        bat = (self.pkg / "pilot/launch-windows.bat").read_text()
        for blob in (sh, bat):
            self.assertIn("numpy==1.26.4", blob)
            self.assertIn("workspace.py", blob)
            self.assertIn("serve", blob)
        self.assertIn("3.12", sh)
        self.assertIn("-3.12", bat)


def main():
    unittest.main(verbosity=2, exit=False)
    print("All pilot-package tests passed.")


if __name__ == "__main__":
    main()

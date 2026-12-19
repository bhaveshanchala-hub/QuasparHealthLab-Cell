"""Build the versioned researcher-pilot package and check it is safe to distribute.

    python -I tests/test_pilot_package.py

Standard library only. Builds into a temporary directory (nothing is left in the
tree) and asserts: the expected layout, a self-consistent MANIFEST + SHA256SUMS,
the launchers and their pinned install, that participant materials carry no
answers, and that no forbidden/private artifact is present.
"""
import contextlib
import hashlib
import io
import json
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "pilot"))
sys.dont_write_bytecode = True
import launch_studio  # noqa: E402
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
            self.assertIn("launch_studio.py", blob)
        self.assertEqual(launch_studio.NUMPY, "numpy==1.26.4")
        self.assertIn(launch_studio.NUMPY, json.loads((self.pkg / "MANIFEST.json").read_text())["dependencies"])
        self.assertIn("3.12", sh)
        self.assertIn("-3.12", bat)

    def test_launch_defaults_and_workspace_isolation(self):
        self.assertEqual(vars(launch_studio.options([])), {"code": "Studio", "port": 8787})
        for code in ("P1", "REHEARSAL"):
            self.assertEqual(vars(launch_studio.options([code, "8899"])), {"code": code, "port": 8899})
        for args in (["/other"], [r"..\outside"], [".."], ["CON"], ["P1", "0"], ["P1", "65536"]):
            with self.subTest(args=args), contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
                launch_studio.options(args)


def main():
    unittest.main(verbosity=2)


    def test_cases_folder_is_helios_and_an_earlier_folder_is_kept_in_use(self):
        with tempfile.TemporaryDirectory() as d:
            home = Path(d)
            self.assertEqual(launch_studio.work_folder(home, "Studio"), home / "Helios" / "Studio")
            (home / "qhl-pilot" / "Studio").mkdir(parents=True)
            (home / "qhl-pilot" / "Studio" / "case.json").write_text("{}")
            self.assertEqual(launch_studio.work_folder(home, "Studio"), home / "qhl-pilot" / "Studio",
                             "cases made by an earlier version stay where they are and stay in use")
            self.assertEqual(launch_studio.work_folder(home, "P2"), home / "Helios" / "P2",
                             "another workspace code is not affected by it")
            (home / "Helios" / "Studio").mkdir(parents=True)
            self.assertEqual(launch_studio.work_folder(home, "Studio"), home / "Helios" / "Studio",
                             "once a Helios folder exists it is the one in use")
            self.assertTrue((home / "qhl-pilot" / "Studio" / "case.json").is_file(), "nothing was moved or deleted")

if __name__ == "__main__":
    main()

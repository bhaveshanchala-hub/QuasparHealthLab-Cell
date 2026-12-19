"""The brand separation holds: Helios Lab where a person reads, recorded identifiers untouched.

Run directly:  python tests/test_brand.py
The rule and the full list of what was kept are in docs/independence/BRAND.md.
"""
import pathlib
import re
import subprocess
import sys
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[1]

# The former name used as a word (not inside an identifier such as qhl_studio, X-QHL-Workspace,
# qhl-evidence-library/2 or QHL-DEMO-0001), and the former company name (not the repository's address).
PROSE = re.compile(r"(?<![A-Za-z0-9_/.-])QHL(?![A-Za-z0-9_-])|Quaspar(?!HealthLab-Cell)")
FORMER_HOSTS = re.compile(r"quaspar\.com|helios\.quaspar", re.I)

# Dated write-ups of experiments as they were done and named at the time.
DATED = {
    "blind-comparison", "blind-reveal", "chembl-index", "ctrpv2-feasibility", "cycle-response",
    "dataset-coverage", "e2-scale-experiment", "external-test-1", "helios-decision", "helios-shortlist",
    "interaction-network", "literature-evidence", "mechanism-check", "milestone-final-acceptance",
    "pilot-rehearsal-acceptance", "reporter-check", "within-tissue-rna",
}
# What a researcher or an operator sees, installs or runs.
SURFACES = ("src/studio", "hosted", "website", "pilot", ".github", "index.html",
            "src/workspace.html", "src/cases.html", "src/vaccine_cases.html", "src/review.html", "src/viewer.html")
TEXT = {".py", ".md", ".html", ".js", ".cjs", ".mjs", ".css", ".json", ".yml", ".yaml", ".txt", ".sh", ".bat",
        ".csv", ".example", ".toml", ".cfg", ""}


def files(*prefixes):
    done = subprocess.run(("git", "-C", str(ROOT), "ls-files", "-z", "--") + prefixes,
                          capture_output=True, text=True)
    if done.returncode == 0 and done.stdout:
        names = [name for name in done.stdout.split("\0") if name]
    else:  # an unpacked copy without Git
        names = []
        for prefix in prefixes or (".",):
            base = ROOT / prefix
            found = [base] if base.is_file() else base.rglob("*")
            names += [str(path.relative_to(ROOT)).replace("\\", "/") for path in found if path.is_file()]
    return [name for name in names
            if pathlib.Path(name).suffix.lower() in TEXT and "__pycache__" not in name and ".git/" not in name]


def hits(names, pattern):
    out = []
    for name in names:
        try:
            text = (ROOT / name).read_text(encoding="utf-8")
        except (UnicodeDecodeError, OSError):
            continue
        for number, line in enumerate(text.splitlines(), 1):
            if pattern.search(line):
                out.append(f"{name}:{number}: {line.strip()[:120]}")
    return out


class Brand(unittest.TestCase):
    def test_no_former_host_anywhere(self):
        mine = pathlib.Path(__file__).name
        found = [hit for hit in hits(files(), FORMER_HOSTS)
                 if mine not in hit and "docs/independence/" not in hit]
        self.assertEqual(found, [])

    def test_surfaces_read_helios(self):
        self.assertEqual(hits(files(*SURFACES), PROSE), [])

    def test_surfaces_name_the_company_and_product(self):
        for name, phrase in (("src/workspace.html", "Helios Lab"), ("website/shell.html", "Helios Lab"),
                             ("website/pages/home.html", "Launch Studio"), ("README.md", "# Helios Lab"),
                             ("src/studio/index.html", "Helios Studio")):
            with self.subTest(name=name):
                self.assertIn(phrase, (ROOT / name).read_text(encoding="utf-8"))

    def test_current_guides_read_helios(self):
        names = [name for name in files("docs")
                 if not name.startswith("docs/independence/") and pathlib.Path(name).stem not in DATED]
        self.assertEqual(hits(names, PROSE), [])

    def test_readme_mentions_the_former_name_only_to_explain_it(self):
        found = hits(["README.md"], PROSE)
        self.assertLessEqual(len(found), 2, found)

    def test_licence_is_untouched(self):
        self.assertIn("Copyright (c) 2026 QuasparHealthLab contributors",
                      (ROOT / "LICENSE").read_text(encoding="utf-8"))

    def test_old_settings_still_work(self):
        sys.path.insert(0, str(ROOT / "src"))
        sys.path.insert(0, str(ROOT / "pilot"))
        import os
        import tempfile
        import helios_evidence2_integrity as integrity
        import launch_studio
        saved = {key: os.environ.pop(key, None) for key in ("QHL_REQUIRE_HUMAN_KEYS", "HELIOS_REQUIRE_HUMAN_KEYS")}
        try:
            for key in saved:
                os.environ[key] = "1"
                self.assertTrue(integrity.human_keys_required(), key)
                del os.environ[key]
        finally:
            for key, value in saved.items():
                if value is not None:
                    os.environ[key] = value
        with tempfile.TemporaryDirectory() as home:
            home = pathlib.Path(home)
            self.assertEqual(launch_studio.work_folder(home, "P1"), home / "Helios" / "P1")
            (home / "qhl-pilot" / "P1").mkdir(parents=True)
            self.assertEqual(launch_studio.work_folder(home, "P1"), home / "qhl-pilot" / "P1")
            (home / "Helios" / "P1").mkdir(parents=True)
            self.assertEqual(launch_studio.work_folder(home, "P1"), home / "Helios" / "P1")


class Provenance(unittest.TestCase):
    def test_recorded_commits_and_hashes_still_resolve(self):
        if not (ROOT / ".git").exists():
            self.skipTest("needs the Git history")
        shallow = subprocess.run(("git", "-C", str(ROOT), "rev-parse", "--is-shallow-repository"),
                                 capture_output=True, text=True).stdout.strip() == "true"
        done = subprocess.run((sys.executable, str(ROOT / "docs/independence/check_provenance.py"), "--json"),
                              capture_output=True, text=True)
        import json
        report = json.loads(done.stdout)
        self.assertEqual([item["file"] for item in report["hash_bound_files"] if not item["matches"]], [])
        self.assertGreaterEqual(len(report["hash_bound_files"]), 92)
        if not shallow:
            self.assertEqual(report["commits_missing"], [])


if __name__ == "__main__":
    unittest.main(verbosity=2)

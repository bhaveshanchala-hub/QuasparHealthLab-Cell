"""Read coded tables with the desktop engine and print one line of JSON: for every candidate, the state
of its three measurements, in the words the Studio table puts on them.

    python -I tests/desktop_case_states.py FILE [FILE ...]

It exists so a browser check can compare what the engine in the tab shows against what the desktop
product makes of the same bytes. It writes its case into a temporary folder and removes it again.
"""
import json
import os
import shutil
import sys
import tempfile

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))

import qhl_studio            # noqa: E402
import studio_drafts         # noqa: E402
import studio_intake         # noqa: E402
import vaccine_case          # noqa: E402

# The three measurements the Studio table shows, by the keys the evidence matrix uses for them.
FIELDS = ("expressed", "displayed", "recognized_before")
TITLES = ("Tumor RNA", "Surface display", "T-cell recognition")


def shown(cell):
    """The word the Studio table puts on one measurement. The same rule as studio.js state()."""
    state = (cell or {}).get("state")
    call = (cell or {}).get("call")
    if state == "withheld":
        return "Withheld"
    if state == "group":
        return "Pooled"
    if state == "conflicting":
        return "Conflict"
    if state == "predicted":
        return "Predicted"
    if state == "measured":
        return {"positive": "Positive", "negative": "Negative"}.get(call, "Measured")
    return "Unknown"


def main(paths):
    work = tempfile.mkdtemp(prefix="helios-parity-")
    try:
        store = vaccine_case.VaccineCaseStore(os.path.join(work, "case"))
        files = []
        for path in paths:
            with open(path, "r", encoding="utf-8") as handle:
                files.append({"name": os.path.basename(path), "text": handle.read()})
        # The same three steps the products take: check the columns, map them, then ingest.
        preview = studio_intake.inspect(files)
        if not preview["ok"]:
            problems = [i["message"] for i in preview["issues"] if i["level"] == "error"]
            raise SystemExit("the desktop engine refused these files: " + "; ".join(problems))
        prepared = studio_intake.mapped(files)
        view = studio_drafts.present(qhl_studio.ingest(store, {
            "files": prepared["files"], "patient": preview["case"]["patient"][0],
            "specimen": preview["case"]["specimen"][0], "study_mode": "blinded", "synthetic": False}))
        # The same join the Studio page makes: a row of the table against its row of the evidence matrix.
        matrix = {row["candidate_id"]: row for row in view["view"]["matrix"]["candidates"]}
        out = {}
        for row in view["rows"]:
            cells = matrix.get(row["id"], {})
            out[row["id"]] = [f"{title} \u00b7 {shown(cells.get(field))}"
                              for field, title in zip(FIELDS, TITLES)]
        json.dump(out, sys.stdout)
    finally:
        shutil.rmtree(work, ignore_errors=True)


if __name__ == "__main__":
    if len(sys.argv) < 2:
        print(__doc__.strip(), file=sys.stderr)
        raise SystemExit(2)
    main(sys.argv[1:])

"""Field-by-field parity between an independent intake prototype and the Helios Studio importer.

    python tests/kit_parity.py --kit FOLDER [--size 6]

FOLDER is an extracted copy of the Helios Intake kit. Nothing from it is stored in this repository;
the folder is read at run time and named on the command line, so the kit's own files, fixtures and
answer keys stay outside Git.

The kit ships its own parity.py, which drives the ordinary import path with no origin declared. That
script is left exactly as it was delivered. On the ordinary path Helios now refuses files that carry
the example codes and says how to open them as an example, so the kit's script stops with that
refusal; this check reproduces the refusal deliberately and then runs the same comparison through the
explicit synthetic mode, where the import is expected to succeed and to record where the records came
from. Its assertions are the kit's, not weaker ones, with the provenance checks added.

Every record here is invented by the kit's own fixtures. Nothing in this file measures research
accuracy, and no real patient, specimen or sequence is involved.
"""
import argparse
import json
import sys
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO / "src"))
import studio_local                                                      # noqa: E402
import qhl_studio as studio                                              # noqa: E402

checks = []


def ok(name, detail=""):
    checks.append(name)
    print("ok  " + name + ("  — " + detail if detail else ""))


def load_kit(folder):
    """Import the prototype's modules from the extracted kit.

    The folder is appended to the end of sys.path, never the front, so a file in the extracted
    archive cannot shadow a module of the standard library or of this repository.
    """
    folder = folder.resolve()
    if not (folder / "intake.py").is_file() or not (folder / "fixtures.py").is_file():
        raise SystemExit("--kit must name the folder holding the kit's intake.py and fixtures.py")
    sys.path.append(str(folder))
    import intake
    import fixtures
    return intake, fixtures


def expected(intake, fixtures, size):
    """The prototype's own reading of its own files — the reference this check compares against."""
    return intake.reconcile(fixtures.invented(size))


def rows_of(data):
    by_id = {r["id"]: r for r in data["rows"]}
    assert len(by_id) == len(data["rows"]), "duplicate identifier in the Studio rows"
    return by_id


def compare(report, data):
    """The kit's own field comparison, unchanged."""
    actual = rows_of(data)
    assert len(actual) == len(report["rows"]), (len(actual), len(report["rows"]))
    for row in report["rows"]:
        r = actual[row["id"]]
        assert r["binding_nm"] == (float(row["binding"]) if row["binding"] else None), row["id"]
        assert r["expression"] == (float(row["tpm"]) if row["tpm"] is not None else None), row["id"]
        assert r["expression_units"] == ("TPM" if row["tpm"] is not None else None), row["id"]
        assert r["allele"] == row["hla"], row["id"]
        states = {v["key"]: v for group in r["evidence"]["by_state"].values() for v in group}
        for key in ("displayed", "recognized_before", "induced_after", "autologous_recognition", "killing"):
            assert states[key]["state"] == "unknown", states[key]
        assert states["expressed"]["call"] == {"yes": "positive", "no": "negative", None: None}[row["call"]]
    return actual


def kernel(root):
    return studio_local.Kernel(Path(root))


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--kit", type=Path, required=True, help="folder holding the extracted intake kit")
    p.add_argument("--size", type=int, default=6, help="how many candidates the fixtures should invent")
    args = p.parse_args()

    intake, fixtures = load_kit(args.kit)
    report = expected(intake, fixtures, args.size)
    table = intake.studio_csv(report)
    patient = report["meta"]["patient"]
    files = [{"name": "SYNTHETIC-candidates.csv", "text": table}]

    # ---- the ordinary path refuses, and says what to do instead -------------------------------------
    with tempfile.TemporaryDirectory() as temp:
        try:
            kernel(temp).import_case({"files": files})
            raise AssertionError("the ordinary import accepted files carrying the example codes")
        except studio_local.Refused as refusal:
            message = str(refusal)
            assert patient in message, message
            assert "example" in message.lower(), message
            assert refusal.extra.get("open_as") == "synthetic", refusal.extra
            codes = [m["code"] for m in refusal.extra["example_codes"]]
            assert patient in codes, codes
        ok("the ordinary import refuses the example and names the codes it found",
           message.split(".")[0][:120])

    # ---- the explicit synthetic mode opens it, and records where it came from -----------------------
    with tempfile.TemporaryDirectory() as temp:
        k = kernel(temp)
        data = k.import_case({"files": files, "origin": "synthetic"})
        actual = compare(report, data)
        meta = data["view"]["meta"]
        assert meta["synthetic"] is True, meta["synthetic"]
        assert meta["data_origin"] == "synthetic", meta["data_origin"]
        assert patient in (meta["origin_basis"] or ""), meta["origin_basis"]
        assert data["local"]["data_origin"] == "synthetic", data["local"]
        ok("the explicit synthetic mode opens the same records and marks them synthetic",
           f"{len(actual)} candidates, including missing calls")

        # Every surface the researcher can reach has to agree with the recorded origin, not with the
        # codes in the file: the case list, the Sample Map, the export and the removal receipt.
        listed = {c["case_id"]: c for c in k.shelf.list()}
        key = data["local"]["key"]
        assert listed[key]["data_origin"] == "synthetic", listed[key]
        # The Sample Map links researcher records only, and never mixes an example into them.
        import sample_map as smap
        assert key not in [c["case_id"] for c in smap.eligible_cases(k.shelf, smap.RESEARCH)]
        assert key in [c["case_id"] for c in smap.eligible_cases(k.shelf, smap.SYNTHETIC)]
        ok("the case list records the origin and the Sample Map offers the example to neither side of research",
           "eligible as synthetic only")

        # ---- save, reopen, and check the origin is still there ------------------------------------
        project = k.save_project()
        text = project["text"] if isinstance(project, dict) and "text" in project else json.dumps(project)
        saved = json.loads(text)
        assert [c["origin"] for c in saved["cases"]] == ["synthetic"], saved["cases"]
        with tempfile.TemporaryDirectory() as second:
            again = kernel(second)
            again.open_project({"text": text})
            reopened = again.load(key)
            assert reopened["local"]["data_origin"] == "synthetic", reopened["local"]
            assert reopened["view"]["meta"]["synthetic"] is True
            compare(report, reopened)
            ok("the origin and every value survive save and reopen in a fresh workspace",
               f"{len(rows_of(reopened))} candidates")
            # Deleting the case says what was deleted, origin included, so a removal can be told apart
            # from the removal of a researcher's own records.
            receipt = again.remove_case(key)
            assert receipt["data_origin"] == "synthetic", receipt
            ok("the removal receipt names the origin of what was removed", receipt["removed"])

    # ---- a renamed example is not research, and is not silently treated as either -------------------
    renamed = table.replace(patient, "LB-2291").replace(report["meta"]["specimen"], "LB-2291-T1")
    assert patient not in renamed
    with tempfile.TemporaryDirectory() as temp:
        k = kernel(temp)
        data = k.import_case({"files": [{"name": "candidates.csv", "text": renamed}],
                              "origin": "research"})
        meta = data["view"]["meta"]
        assert meta["data_origin"] == "research", meta["data_origin"]
        assert meta["synthetic"] is False, meta["synthetic"]
        # The declaration is the record. Nothing about the renamed file says it was ever an example,
        # which is exactly why a code can never stand in for the researcher's answer.
        assert "no example codes" in (meta["origin_basis"] or "").lower(), meta["origin_basis"]
        compare(report, data)
        ok("renaming the example does not make it research by itself — the declaration is what is recorded",
           "opened as research, basis records that no example codes were found")

    with tempfile.TemporaryDirectory() as temp:
        k = kernel(temp)
        data = k.import_case({"files": [{"name": "candidates.csv", "text": renamed}],
                              "origin": "synthetic"})
        assert data["view"]["meta"]["data_origin"] == "synthetic"
        assert "only record" in (data["view"]["meta"]["origin_basis"] or ""), data["view"]["meta"]
        ok("the same renamed file opened as an example is recorded as one, with the declaration as the basis")

    print(f"\nPASS {len(checks)} parity checks against the kit prototype. Invented records only; "
          f"nothing here measures research accuracy.")


if __name__ == "__main__":
    main()

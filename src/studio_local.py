"""The local research workspace: the desktop engine behind one entry point.

This is what a browser worker runs. Files a researcher opens are read by ``studio_intake`` and built into a
case by ``qhl_studio.ingest``, the same importer the desktop product uses, against a folder that exists only
in the worker's memory. Nothing here opens a network connection, and nothing is written anywhere the
researcher did not ask for: a project leaves the worker only as the text of a file they chose to save.

One case is one coded case and one specimen. Opening corrected files for the same codes adds an evidence
revision next to the earlier one; an earlier revision is never rewritten, so two revisions can be compared.
"""
import hashlib
import json
import re
import shutil
from collections import OrderedDict
from datetime import datetime, timezone
from pathlib import Path

import candidate_handoff as handoff
import candidate_review as review
import candidate_validation as validation
import processed_intake as processed
import qhl_studio as studio
import sample_map as smap
import spatial_case as spatial
import spatial_review as spatial_store
import spatial_volume as sv
import studio_drafts
import studio_intake as intake
import vaccine_case as vc

PROJECT_FORMAT = "helios-studio-project/1"
# Where a case's records came from. The names live in qhl_studio, next to the importer that records them.
RESEARCH, SYNTHETIC, UNKNOWN = studio.ORIGIN_RESEARCH, studio.ORIGIN_SYNTHETIC, studio.ORIGIN_UNKNOWN
MIXED_REVISION = {
    RESEARCH: "This case holds your own research records. A revision opened as an example would mix "
              "invented data into them, so it is refused. Open the example as a case of its own.",
    SYNTHETIC: "This case holds an example. A revision of your own research records would mix them with "
               "invented data, so it is refused. Open your records as a case of their own.",
    UNKNOWN: "This case was restored from a project saved before Helios recorded where a case's records "
             "came from, so a revision cannot be matched to it. Open the corrected files as a new case.",
}
MAX_PROJECT_BYTES = 120_000_000
MAX_CASES = 24
MAX_REVISIONS = 12
# How many described evidence revisions the workspace keeps in memory at once. Two are enough for a
# comparison of two revisions; four leave room for a second case without holding the whole workspace.
VIEW_MEMORY = 4
VALUE_FIELDS = OrderedDict([("binding_nm", ("Predicted binding (nM)", "predicted_binding_nm")),
                            ("binding_rank", ("Predicted binding (%Rank)", "predicted_binding_rank")),
                            ("expression", ("Tumor expression", "tumor_expression")),
                            ("expression_units", ("Expression units", "tumor_expression_units")),
                            ("allele", ("HLA label", "mhc_allele"))])


class Refused(ValueError):
    """A refusal the researcher can act on. May carry the row-level findings of the preview."""

    def __init__(self, message, **extra):
        super().__init__(message)
        self.extra = extra


def _now():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def _write(path, obj):
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(json.dumps(obj), encoding="utf-8")
    tmp.replace(path)


def ledger_targets(ledger):
    """Candidate id -> the mutation that row belongs to, read from a reconciliation record.

    A mutation predicted on two transcripts or two HLAs is two candidate rows of one target: the tumour
    measurements behind them are one set of measurements of one variant. The comparison screen already
    reads the record that way, and the draft has to start from the same reading, or three draft slots
    can cover two targets. The grouping rule is ``candidate_review.target_key`` - one definition, used
    by the comparison and by the order.

    A candidate table opened without a reconciliation record carries no variant coordinates, so it gets
    no mapping and every row is its own target, which is what the simple CSV path has always reported.
    """
    if not isinstance(ledger, dict):
        return {}
    out = {}
    for row in ledger.get("candidates") or []:
        try:
            out[row["candidate_id"]] = review.target_label(review.target_key(row))
        except (KeyError, TypeError):
            continue
    return out


class Shelf:
    """The cases of one workspace, by key. One folder per evidence revision."""

    def __init__(self, root):
        self.root = Path(root)
        self.root.mkdir(parents=True, exist_ok=True)
        self.path = self.root / "index.json"

    def index(self):
        if not self.path.exists():
            return OrderedDict()
        return json.loads(self.path.read_text(encoding="utf-8"), object_pairs_hook=OrderedDict)

    def entry(self, key):
        entry = self.index().get(key) if isinstance(key, str) else None
        if entry is None:
            raise Refused("That case is not in this workspace.")
        return entry

    def store(self, key, n):
        return vc.VaccineCaseStore(self.root / key / f"r{n}")

    def case(self, key, n=None):
        entry = self.entry(key)
        n = len(entry["revisions"]) if n is None else n
        if type(n) is not int or not 1 <= n <= len(entry["revisions"]):
            raise Refused("That evidence revision is not in this workspace.")
        store = self.store(key, n)
        return store.open(store.list()[0]["case_id"]), entry, n

    def payload(self, key, n):
        return json.loads((self.root / key / f"r{n}.json").read_text(encoding="utf-8"))

    def ledger(self, key, n):
        """The reconciliation record written with one revision, or None for an import without one."""
        path = self.root / key / f"r{n}.ledger.json"
        if not path.exists():
            return None
        return json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=OrderedDict)

    # What the Sample Map needs from a case store: the latest revision of each case, under its key.
    def list(self):
        out = []
        for key, entry in self.index().items():
            last = entry["revisions"][-1]
            out.append(OrderedDict([
                ("case_id", key), ("patient", entry["patient"]), ("specimen", entry["specimen"]),
                ("title", entry["title"]), ("tumour_type", entry.get("tumour_type", "")),
                ("origin", "coded"), ("synthetic", entry["synthetic"]),
                ("data_origin", entry.get("data_origin") or UNKNOWN),
                ("origin_basis", entry.get("origin_basis")), ("created", entry["created"]),
                ("revisions", len(entry["revisions"])), ("targets", last["targets"]),
                ("updated", last["imported"])]))
        return out

    def open(self, key):
        return self.case(key)[0]


class Pending:
    """The reviewed contexts waiting for a candidate report, by key.

    A context is what a variants-and-RNA review leaves behind: the confirmed manifest, the
    fingerprints of the two files it was confirmed against, and what is missing. No file contents and
    no candidates — there are none. One context per coded specimen, replaced when that specimen is
    reviewed again, and gone the moment its report is added or the researcher drops it.
    """

    def __init__(self, root):
        self.root = Path(root)
        self.root.mkdir(parents=True, exist_ok=True)

    def _path(self, key):
        if not isinstance(key, str) or not re.fullmatch(r"await-[0-9a-f]{16}", key):
            raise Refused("That is not a reviewed context in this workspace.")
        return self.root / (key + ".json")

    def get(self, key):
        path = self._path(key)
        if not path.exists():
            raise Refused("That reviewed context is not in this workspace. It may have been opened as "
                          "a case already, or the workspace may have been cleared.")
        return json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=OrderedDict)

    def put(self, record):
        _write(self._path(record["key"]), record)
        return record

    def drop(self, key):
        path = self._path(key)
        if path.exists():
            path.unlink()
        return {"removed": True}

    def list(self):
        out = [json.loads(p.read_text(encoding="utf-8"), object_pairs_hook=OrderedDict)
               for p in sorted(self.root.glob("await-*.json"))]
        return sorted(out, key=lambda r: r["created"])


class Kernel:
    def __init__(self, root):
        self.root = Path(root)
        self._files = None
        self.reset()

    def reset(self):
        """Forget everything. The folder lives in memory; removing it leaves nothing behind."""
        if self.root.exists():
            shutil.rmtree(self.root)
        self.root.mkdir(parents=True)
        self.shelf = Shelf(self.root / "cases")
        self.pending = Pending(self.root / "pending")
        self.maps = smap.SampleMapStore(self.root / "sample-maps", data=smap.RESEARCH)
        # Imaging is held in memory only, so clearing the workspace drops it with everything else. The
        # store is replaced rather than emptied, and the old one's voxels go with it.
        if getattr(self, "spatial", None) is not None:
            self.spatial.close()
        self.spatial = spatial_store.SpatialStore()
        self.awaiting_spatial = []
        self._views = OrderedDict()
        return {"cleared": True}

    # ------------------------------------------------------------------- one reading of one revision
    def _described(self, key, n=None):
        """(case, entry, n, data) for one evidence revision, described once while the workspace is open.

        An evidence revision never changes after the files are opened: the same reading of it is the same
        answer every time, and reading it again costs as much as the first time - which is what made the
        comparison of two revisions read four of them. The saved drafts are not part of that reading and
        are taken from the case on every call, because a researcher does change those.

        What is held is the records the workspace already has in memory, and it goes when the workspace
        is cleared, which discards the whole folder with it.
        """
        case, entry, n = self.shelf.case(key, n)
        spot = (key, n)
        held = self._views.get(spot)
        if held is None:
            held = studio_drafts.present(studio.describe(case, targets=self._targets(key, n)))
            held.pop("drafts", None)
            self._views[spot] = held
            while len(self._views) > VIEW_MEMORY:
                self._views.popitem(last=False)
        else:
            self._views.move_to_end(spot)
        data = dict(held)
        path = case.dir / "studio-drafts.json"
        data["drafts"] = json.loads(path.read_text(encoding="utf-8")) if path.exists() else []
        return case, entry, n, data

    def _targets(self, key, n):
        """Which mutation each candidate row of this revision belongs to, or none.

        A record whose digest no longer matches is not read here; the review surface refuses it in its
        own words, and the draft falls back to one target per row rather than to a drifted reading.
        """
        try:
            held = self.case_ledger(key, n)
        except Refused:
            return {}
        return ledger_targets(held.get("ledger"))

    def _forget_views(self, key):
        for spot in [s for s in self._views if s[0] == key]:
            del self._views[spot]

    # ------------------------------------------------------------------------------------- one door
    def handle(self, method, path, payload=None, files=None):
        """(status, body) for one request, in the shape the local desktop server answers with."""
        self._files = files
        try:
            return 200, self._route(method, path.split("?")[0], path.partition("?")[2], payload)
        except Refused as error:
            return 409, dict({"error": str(error)}, **error.extra)
        except (vc.CaseError, smap.MapError, validation.Refused) as error:
            return 409, {"error": str(error)}
        except (spatial.SpatialRefused, sv.SpatialError) as error:
            # A refused scan says why in a sentence about the file's own geometry or identity. It never
            # repeats a voxel, a header field, a file name chosen by the researcher or a case identifier
            # that was not already in the request.
            return 409, {"error": str(error)}
        except Exception:
            # No detail: a parser message could repeat part of a file.
            return 400, {"error": "Could not read the request."}
        finally:
            # The bytes of a chosen file are not kept between requests.
            self._files = None

    def call(self, text, files=None):
        """One request as text in, one reply as text out.

        ``files`` is the binary side channel: the raw bytes of files a researcher chose, handed over
        without being turned into text first. Imaging is far too large for JSON and would be damaged by
        a text round trip, so it travels beside the request and never through it.
        """
        request = json.loads(text)
        status, body = self.handle(request.get("method", "GET"), request["path"], request.get("body"),
                                   files=files)
        return json.dumps({"status": status, "body": body}, default=str)

    def _route(self, method, path, query, payload):
        parts = [p for p in path.split("/") if p]
        if parts[:2] == ["api", "vaccine-cases"]:
            return self._cases(method, parts[2:], query, payload)
        if parts[:2] == ["api", "sample-map"]:
            return self._sample_map(method, parts[2:], payload)
        if parts[:2] == ["api", "spatial"]:
            return self._spatial(method, parts[2:], payload)
        if parts[:2] == ["api", "project"] and method == "POST":
            if parts[2:] == ["save"]:
                return self.save_project()
            if parts[2:] == ["open"]:
                return self.open_project(payload)
            if parts[2:] == ["clear"]:
                return self.reset()
        raise Refused("Not found")

    # ------------------------------------------------------------------------------------- cases
    def _cases(self, method, parts, query, payload):
        if method == "GET":
            if not parts:
                return {"cases": self.shelf.list()}
            if parts == ["templates"]:
                return intake.templates()
            if parts == ["entry-paths"]:
                return self.entry_paths()
            if parts == ["pending"]:
                return {"handoff": handoff.HANDOFF, "pending": self.pending.list()}
            if len(parts) == 2 and parts[1] == "studio":
                found = re.fullmatch(r"rev=(\d+)", query or "")
                return self.load(parts[0], int(found.group(1)) if found else None)
            if len(parts) == 2 and parts[1] == "ledger":
                found = re.fullmatch(r"rev=(\d+)", query or "")
                return self.case_ledger(parts[0], int(found.group(1)) if found else None)
            if len(parts) == 2 and parts[1] == "assessment":
                found = re.fullmatch(r"rev=(\d+)", query or "")
                return self.assessment(parts[0], int(found.group(1)) if found else None)
            if len(parts) == 2 and parts[1] == "validation":
                found = re.fullmatch(r"rev=(\d+)", query or "")
                return self.validation_state(parts[0], int(found.group(1)) if found else None)
            raise Refused("Not found")
        if not isinstance(payload, dict):
            raise Refused("Expected a request object.")
        # Keys the workspace sets for itself when it reopens a saved project - the import time, and the
        # origin a project recorded. A request from the page never carries them.
        payload = {k: v for k, v in payload.items() if not k.startswith("_")}
        if len(parts) == 2 and parts[1] == "compare":
            return self.compare_targets(parts[0], payload)
        if len(parts) == 2 and parts[1] == "swap":
            return self.swap_target(parts[0], payload)
        if len(parts) == 2 and parts[1] == "validation-lock":
            return self.validation_lock(parts[0], payload)
        if len(parts) == 2 and parts[1] == "validation-outcomes":
            return self.validation_outcomes(parts[0], payload)
        if parts == ["inspect"]:
            return self.inspect(payload)
        if parts == ["studio-import"]:
            return self.import_case(payload)
        if parts == ["processed-inspect"]:
            return self.processed_inspect(payload)
        if parts == ["processed-import"]:
            return self.processed_import(payload)
        if len(parts) == 3 and parts[0] == "pending":
            key, action = parts[1], parts[2]
            if action == "job":
                return self.context_job(key)
            if action == "preflight":
                return self.context_preflight(key, payload)
            if action == "report":
                return self.context_report(key, payload)
            if action == "remove":
                return self.pending.drop(key)
        if parts == ["open-demo"]:
            raise Refused("The fictional sample opens in its own tour, apart from your records.")
        if len(parts) == 2:
            key, action = parts
            if action == "studio-drafts":
                case, entry, n, data = self._described(key)
                return studio_drafts.save(case, payload, current=data)
            if action == "studio-ask":
                return self.ask(key, payload)
            if action == "changes":
                return self.case_changes(key, payload)
            if action == "export":
                return self.case_export(key, payload)
            if action == "remove":
                return self.remove_case(key)
        raise Refused("Not found")

    def inspect(self, payload):
        preview = intake.inspect(payload.get("files"), payload.get("mapping"), self._declared(payload))
        preview.pop("where", None)
        codes = preview.get("case") or {}
        if len(codes.get("patient", [])) == 1 and len(codes.get("specimen", [])) == 1:
            key = self._key_of(codes["patient"][0], codes["specimen"][0])
            if key:
                entry = self.shelf.entry(key)
                preview["existing"] = OrderedDict([("key", key), ("title", entry["title"]),
                                                   ("revisions", len(entry["revisions"]))])
        return preview

    # ------------------------------------------------------- processed results from a pipeline
    @staticmethod
    def _dropped(payload):
        """The dropped files as (name, bytes). The page sends text, because these are text exports."""
        files = payload.get("files")
        if not isinstance(files, list) or not files:
            raise Refused("Choose the processed files for one specimen.")
        if len(files) > 8:
            raise Refused("This profile reads four files for one specimen. Choose those four.")
        out = []
        for item in files:
            if not isinstance(item, dict) or not isinstance(item.get("name"), str):
                raise Refused("Each file needs a name and its text.")
            text = item.get("text")
            if not isinstance(text, str):
                raise Refused(f"{item['name']} was not read as text. This profile reads text exports.")
            out.append((item["name"], text.encode("utf-8")))
        return out

    def processed_inspect(self, payload):
        """What each dropped file looks like, and every question the manifest still needs answered.

        Nothing is opened here and nothing is decided: a role is a proposal and a proposed value is
        what a file declares about itself. The researcher confirms all of it before a case exists.
        """
        try:
            review = processed.suggest(self._dropped(payload))
        except processed.ProfileError as problem:
            raise Refused(str(problem)) from None
        codes = [q["proposed"][0] for q in review["questions"]
                 if q["field"] in ("patient", "specimen") and len(q["proposed"]) == 1]
        if len(codes) == 2:
            key = self._key_of(*codes)
            if key:
                entry = self.shelf.entry(key)
                review["existing"] = OrderedDict([("key", key), ("title", entry["title"]),
                                                  ("revisions", len(entry["revisions"]))])
        return review

    def processed_import(self, payload):
        """Reconcile the four confirmed files into one case, keeping the whole ledger with it."""
        manifest = payload.get("manifest")
        if not isinstance(manifest, dict):
            raise Refused("Confirm the case details before opening these files.")
        roles = payload.get("roles")
        if not isinstance(roles, dict):
            raise Refused("Confirm which file is which before opening them.")
        dropped = dict(self._dropped(payload))
        # The review step showed a digest for every file. If the bytes behind one of those names have
        # changed since, the researcher confirmed roles and answers against a file that is no longer
        # the file being read, so nothing is opened: the import is refused and names what moved.
        seen = payload.get("seen")
        if isinstance(seen, dict):
            moved = sorted(name for name, held in seen.items()
                           if isinstance(held, str) and name in dropped
                           and processed.digest(dropped[name]) != held)
            if moved:
                raise Refused(f"{', '.join(moved[:3])} changed after you reviewed it. Nothing was "
                              "opened. Drop the files again so the review matches what is read.")
        unknown = [name for name in roles.values() if name not in dropped]
        if unknown:
            raise Refused(f"These files were not among the ones chosen: {', '.join(sorted(unknown)[:4])}.")
        by_role = {role: dropped[name] for role, name in roles.items() if role in processed.ROLE_TITLES}
        by_role.pop(processed.MANIFEST, None)
        try:
            result = processed.reconcile(by_role, manifest=manifest)
            table = processed.studio_table(result)
        except processed.ProfileError as problem:
            raise Refused(str(problem), profile=processed.PROFILE) from None
        if not result["candidates"]:
            # No candidates exist, so no case is opened and none are invented: a case is a reviewed
            # candidate shortlist, and there is nothing here to shortlist. What was read is still
            # worth reading, so the variants, the tumour RNA, the counts and the missing input come
            # back as a review the page can show. No case is opened and no revision is created.
            #
            # What is kept is the reviewed context: the confirmed answers and the fingerprints of the
            # two files they were confirmed against, so the researcher can add the report to this same
            # context later instead of setting the case up again. It holds no file contents and no
            # candidates, because there are none.
            names = OrderedDict((r, n) for r, n in sorted(roles.items()))
            context = self.pending.put(handoff.context_record(result, names, _now()))
            return OrderedDict([("review", self._variants_and_rna(result, roles)),
                                ("context", context),
                                ("generation", handoff.generation_status())])
        reviewed = result["manifest"]
        return self.import_case({
            "files": [{"name": "candidates.csv", "text": table["text"]}],
            "patient": reviewed["patient"], "specimen": reviewed["specimen"],
            "title": payload.get("title"), "tumour_type": reviewed["diagnosis"] or "",
            "data_origin": reviewed["data_origin"], "revise": payload.get("revise"),
        }, ledger=OrderedDict([("profile", result["profile"]), ("rules", result["rules"]),
                               ("manifest", reviewed),
                               ("file_sha256", result["file_sha256"]),
                               ("file_names", OrderedDict((r, n) for r, n in sorted(roles.items()))),
                               ("candidates", result["candidates"]), ("variants", result["variants"]),
                               ("genes", result["genes"]),
                               ("unlinked_variant_rows", result["unlinked_variant_rows"]),
                               ("unlinked_gene_rows", result["unlinked_gene_rows"]),
                               ("counts", result["counts"]), ("inputs", result["inputs"]),
                               ("issues", result["issues"]), ("more_issues", result["more_issues"]),
                               ("omitted_from_table", table["omitted"])]))

    @staticmethod
    def _variants_and_rna(result, roles):
        """The review a reconciliation without candidates can still be read as.

        It carries the same record a stored case's ledger carries, so the page renders it with the
        same code, with two differences a reader must not miss: nothing was stored, and the export
        that would turn it into a candidate review is named.
        """
        report = result["inputs"][processed.EPITOPES]
        return OrderedDict([
            ("profile", result["profile"]),
            ("rules", result["rules"]),
            ("review_kind", result["review_kind"]),
            ("stored", False),
            ("manifest", result["manifest"]),
            ("file_sha256", result["file_sha256"]),
            ("file_names", OrderedDict((r, n) for r, n in sorted(roles.items()))),
            ("candidates", []),
            ("variants", result["variants"]),
            ("genes", result["genes"]),
            ("unlinked_variant_rows", result["unlinked_variant_rows"]),
            ("unlinked_gene_rows", result["unlinked_gene_rows"]),
            ("counts", result["counts"]),
            ("inputs", result["inputs"]),
            ("issues", result["issues"]),
            ("more_issues", result["more_issues"]),
            ("needed_export", report.get("needed_export") or
             "a pVACseq all_epitopes.tsv whose rows this profile can read"),
        ])

    # ----------------------------------------- the two entry paths, and the wait for a report
    def entry_paths(self):
        """The two ways into a review, said out loud, with what this workspace is holding right now."""
        return OrderedDict([
            ("handoff", handoff.HANDOFF),
            ("profile", processed.PROFILE),
            ("paths", [OrderedDict([(k, list(v) if isinstance(v, tuple) else v) for k, v in path.items()])
                       for path in handoff.ENTRY_PATHS]),
            ("roles", OrderedDict((r, t) for r, t in processed.ROLE_TITLES.items()
                                  if r != processed.MANIFEST)),
            ("generation", handoff.generation_status()),
            ("pending", self.pending.list()),
        ])

    def context_job(self, key):
        """The coded job manifest for one reviewed context, as a file the researcher downloads."""
        context = self.pending.get(key)
        body = handoff.job_manifest(context, _now())
        text = json.dumps(body, indent=1)
        return OrderedDict([
            ("filename", f"Helios-candidate-job-{context['specimen']}.json"),
            ("mime", "application/json"), ("text", text),
            ("sha256", hashlib.sha256(text.encode("utf-8")).hexdigest()),
            ("job", body), ("generation", handoff.generation_status()),
        ])

    def _preflight(self, key, payload):
        context = self.pending.get(key)
        try:
            checked = handoff.preflight(context, self._dropped(payload), payload.get("run"))
        except processed.ProfileError as problem:
            raise Refused(str(problem), profile=processed.PROFILE) from None
        return context, checked

    def context_preflight(self, key, payload):
        """Whether the files in hand belong to this reviewed context. Nothing is opened or stored."""
        context, checked = self._preflight(key, payload)
        out = OrderedDict(checked)
        out["patient"], out["specimen"] = context["patient"], context["specimen"]
        out["needed_export"] = context["needed_export"]
        return out

    def context_report(self, key, payload):
        """Add a candidate report to a reviewed context, and open the case it completes.

        The manifest is not asked for again: it is the one that was confirmed, read back from the
        context. Nothing else is taken on trust. The two earlier files have to be the same bytes the
        context was reviewed from, and the report goes through the same profile as any other import,
        so a disagreeing identifier, build or allele is refused here exactly as it would be there.
        """
        context, checked = self._preflight(key, payload)
        if not checked["ready"]:
            raise Refused("This report was not added. " + " ".join(
                c["text"] for c in checked["checks"] if not c["ok"]), checks=checked["checks"],
                context=context["key"])
        dropped = dict(self._dropped(payload))
        by_role = {role: dropped[name] for role, name in checked["roles"].items()}
        try:
            result = processed.reconcile(by_role, manifest=context["manifest"])
            table = processed.studio_table(result)
        except processed.ProfileError as problem:
            raise Refused(str(problem), profile=processed.PROFILE) from None
        if not result["candidates"]:
            # The report was readable and belongs to this context, and still yielded no candidate this
            # profile can read. The context is kept as it was: nothing is opened and nothing invented.
            raise Refused("No candidate row in this report could be read into this case, so no case was "
                          "opened and the review you had is unchanged. " + " ".join(
                              i["message"] for i in result["issues"][:2] if isinstance(i, dict)
                              and i.get("message")), profile=processed.PROFILE, context=context["key"])
        reviewed = result["manifest"]
        opened = self.import_case({
            "files": [{"name": "candidates.csv", "text": table["text"]}],
            "patient": reviewed["patient"], "specimen": reviewed["specimen"],
            "title": payload.get("title") or context.get("title"),
            "tumour_type": reviewed["diagnosis"] or "",
            "data_origin": reviewed["data_origin"], "revise": payload.get("revise"),
        }, ledger=OrderedDict([("profile", result["profile"]), ("rules", result["rules"]),
                               ("manifest", reviewed),
                               ("file_sha256", result["file_sha256"]),
                               ("file_names", OrderedDict((r, n) for r, n
                                                          in sorted(checked["roles"].items()))),
                               # Where this case came from: a review that was held, the report that
                               # completed it, and what the researcher declared about the run that
                               # produced the report. Helios ran none of it.
                               ("from_context", OrderedDict([
                                   ("handoff", handoff.HANDOFF), ("context", context["key"]),
                                   ("reviewed", context["created"]),
                                   ("inputs_unchanged", list(context["file_sha256"])),
                                   ("checks", checked["checks"])])),
                               ("run", checked["run"]),
                               ("candidates", result["candidates"]), ("variants", result["variants"]),
                               ("genes", result["genes"]),
                               ("unlinked_variant_rows", result["unlinked_variant_rows"]),
                               ("unlinked_gene_rows", result["unlinked_gene_rows"]),
                               ("counts", result["counts"]), ("inputs", result["inputs"]),
                               ("issues", result["issues"]), ("more_issues", result["more_issues"]),
                               ("omitted_from_table", table["omitted"])]))
        # The wait is over, so the context goes: it exists only to let a report join a review later.
        self.pending.drop(key)
        opened["from_context"] = context["key"]
        opened["run_declared"] = checked["run"] is not None
        return opened

    def case_ledger(self, key, n=None):
        """The reconciliation record of one revision, verified against the digest stored with it.

        The record is not rebuilt from the case: it is read back exactly as it was written when the
        files were reconciled, and a record that no longer matches its digest is refused rather than
        shown, because a ledger that has drifted is worse than none.
        """
        entry = self.shelf.entry(key)
        n = len(entry["revisions"]) if n is None else n
        if type(n) is not int or not 1 <= n <= len(entry["revisions"]):
            raise Refused("That evidence revision is not in this workspace.")
        revision = entry["revisions"][n - 1]
        ledger = self.shelf.ledger(key, n)
        if ledger is None:
            return OrderedDict([("key", key), ("revision", n), ("profile", None), ("ledger", None),
                               ("why", "This revision was opened as a candidate table, so there is no "
                                       "reconciliation record behind it. The files it was built from are "
                                       "listed with the revision.")])
        held = revision.get("ledger_sha256")
        found = processed.digest(json.dumps(ledger, sort_keys=True, default=str).encode("utf-8"))
        if held and held != found:
            raise Refused("The reconciliation record of this revision does not match the digest saved with "
                          "it. It is not shown. Open the files again to rebuild the case.")
        # An earlier revision is never rewritten, so a revision read under earlier rules keeps the
        # reading it was given. What the workspace can do is say so, and name the rows to re-check.
        return OrderedDict([("key", key), ("revision", n), ("profile", revision.get("profile")),
                            ("ledger_sha256", found), ("ledger", ledger),
                            ("revalidation", processed.ambiguity_risk(ledger))])

    def _verified_ledger(self, key, payload):
        """The reconciliation record of one revision, read back through the digest check.

        The comparison is built from this record and nothing else, so a record that has drifted from
        the digest stored with it is refused here exactly as it is refused on the review surface.
        """
        wanted = payload.get("revision")
        if wanted is not None and type(wanted) is not int:
            raise Refused("A revision is a whole number.")
        held = self.case_ledger(key, wanted)
        if held["ledger"] is None:
            raise Refused(held.get("why") or "This revision has no reconciliation record behind it.")
        return held

    def compare_targets(self, key, payload):
        """Up to three distinct assay targets of one case, side by side."""
        held = self._verified_ledger(key, payload)
        wanted = payload.get("candidate_ids")
        if wanted is None:
            raise Refused("Comparing targets needs the candidate identifiers to compare.")
        try:
            out = review.compare(held["ledger"], wanted)
        except processed.ProfileError as problem:
            raise Refused(str(problem)) from None
        out["key"], out["revision"] = key, held["revision"]
        out["ledger_sha256"] = held["ledger_sha256"]
        return out

    def swap_target(self, key, payload):
        """What a shortlist gains and loses by swapping one target for another."""
        held = self._verified_ledger(key, payload)
        for field in ("candidate_ids", "out", "in"):
            if payload.get(field) is None:
                raise Refused("A swap needs the shortlist, the target leaving and the one arriving.")
        try:
            out = review.swap(held["ledger"], payload["candidate_ids"], payload["out"], payload["in"])
        except processed.ProfileError as problem:
            raise Refused(str(problem)) from None
        out["key"], out["revision"] = key, held["revision"]
        # The two comparisons inside a swap are read from the same record, so they carry the same
        # case and revision. They say so themselves rather than relying on the page to remember.
        for side in ("before", "after"):
            out[side]["key"], out[side]["revision"] = key, held["revision"]
            out[side]["ledger_sha256"] = held["ledger_sha256"]
        return out

    @staticmethod
    def _origin(payload):
        """The origin one request declares. A request may say only research or synthetic; a case of
        unknown provenance is something Helios records, never something a request can claim."""
        try:
            return studio.declared_origin(payload) or RESEARCH
        except studio.CaseError as error:
            raise Refused(str(error)) from None

    # ------------------------------------------------------- testing a shortlist in a laboratory
    def _validation_paths(self, key, n):
        case = self.shelf.case(key, n)[0]
        return case, case.dir / "validation-manifest.json", case.dir / "validation-outcomes.json"

    @staticmethod
    def _read(path):
        if not path.exists():
            return None
        return json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=OrderedDict)

    def validation_state(self, key, n=None):
        """Where this revision stands between a locked shortlist and a measured answer.

        Four states, and the page can tell them apart: nothing recorded, a shortlist recorded but not
        frozen, frozen with a manifest exported and no outcomes yet, and outcomes read back. The score
        appears only in the last one, because there is nothing to score before it.
        """
        entry = self.shelf.entry(key)
        n = len(entry["revisions"]) if n is None else n
        case, manifest_path, outcomes_path = self._validation_paths(key, n)
        manifest = self._read(manifest_path)
        accepted = self._read(outcomes_path) or []
        latest = accepted[-1] if accepted else None
        out = OrderedDict([
            ("profile", validation.PROFILE), ("key", key), ("revision", n),
            ("recorded", case.recorded_ranking()), ("frozen", case.ranking_frozen()),
            ("frozen_inputs", case.frozen_inputs_status()),
            ("manifest", manifest), ("template", validation.template(manifest) if manifest else None),
            ("outcomes", latest),
            ("versions", [OrderedDict([("version", a.get("version")), ("reason", a.get("reason")),
                                       ("content_sha256", a.get("content_sha256"))]) for a in accepted]),
            ("score", None),
            ("induced_response", validation.induced_requirements()),
            ("contribution", validation.CONTRIBUTION),
        ])
        if manifest and latest:
            out["score"] = validation.score(manifest, latest)
        return out

    def validation_lock(self, key, payload):
        """Freeze a shortlist and export its coded testing manifest and blinded outcome template.

        The freeze is the case engine's own, not a second one: ``record_ranking`` and ``freeze_ranking``
        write the same write-once lock the rest of Helios reads, so outcomes stay refused until it
        exists and the digest of the design inputs is captured at that moment. The manifest carries
        that digest, so the two files can be checked against each other afterwards.
        """
        held = self._verified_ledger(key, payload)
        n = held["revision"]
        case, manifest_path, outcomes_path = self._validation_paths(key, n)
        chosen = payload.get("candidate_ids")
        if not isinstance(chosen, list) or not chosen:
            raise Refused("Choose the shortlist to lock before exporting a testing manifest.")
        endpoint = payload.get("endpoint")
        if endpoint is not None and (not isinstance(endpoint, str) or not endpoint.strip()):
            raise Refused("An endpoint is the assay question the laboratory will answer.")
        # Checked before anything is frozen: a freeze is write-once, so a shortlist this workspace
        # cannot build a manifest for must be refused while there is still nothing to refuse.
        validation.check(held["ledger"], chosen)
        if not case.ranking_frozen():
            case.record_ranking(chosen, note=payload.get("note") or None)
            case.freeze_ranking(endpoint=endpoint or None)
        lock = case.recorded_ranking()
        if lock.get("case_ranking") != [str(c) for c in chosen]:
            raise Refused("A shortlist is already frozen for this revision, and it is not this one. The "
                          "frozen shortlist is the one that was tested; it is not replaced.")
        ordering = self._described(key, n)[3].get("ordering") or {}
        manifest = self._read(manifest_path)
        if manifest is None:
            given = payload.get("manifest")
            # A workspace that was cleared, or a project reopened tomorrow, no longer holds the
            # manifest - but the researcher does: it is a file they exported and kept, and the outcomes
            # their laboratory filled in were collected against it. A kept manifest is re-attached here
            # rather than rebuilt, so those outcomes still have the file they were written for. It is
            # accepted only against the revision and the shortlist its own digests name.
            manifest = (self._reattached(given, held, lock) if given is not None else
                        validation.plan(held["ledger"], ordering, chosen, lock,
                                        endpoint or (lock.get("evaluation_plan") or {}).get("endpoint"),
                                        ledger_sha256=held["ledger_sha256"]))
            _write(manifest_path, manifest)
        return OrderedDict([("profile", validation.PROFILE), ("key", key), ("revision", n),
                            ("lock", lock), ("manifest", manifest),
                            ("template", validation.template(manifest)),
                            ("outcomes_accepted", len(self._read(outcomes_path) or []))])

    @staticmethod
    def _reattached(given, held, lock):
        """A testing manifest the researcher kept, checked against this revision and this freeze.

        Three things have to agree before it is read again: it has to be a Helios manifest, its
        reconciliation digest has to be this revision's, and its ranking digest has to be the one the
        freeze here produced. Those digests are what make the file checkable rather than merely
        plausible, and a file that fails any of them is not repaired.
        """
        if isinstance(given, str):
            try:
                given = json.loads(given, object_pairs_hook=OrderedDict)
            except ValueError:
                raise Refused("That is not a Helios testing manifest.") from None
        if not isinstance(given, dict) or given.get("profile") != validation.PROFILE:
            raise Refused("That is not a Helios testing manifest.")
        if given.get("ledger_sha256") != held.get("ledger_sha256"):
            raise Refused("That testing manifest was written for a different evidence revision. Outcomes "
                          "are read against the revision their manifest came from.")
        if given.get("ranking_sha256") != lock.get("ranking_sha256"):
            raise Refused("That testing manifest was exported for a different locked shortlist, so the "
                          "outcomes collected against it are not this comparison's.")
        return given

    def validation_outcomes(self, key, payload):
        """Read a filled-in outcome template back, and score what it supports.

        Every accepted set is kept: a correction does not overwrite the answer it corrects, and it needs
        a reason of its own. Nothing read here is a prediction input, and nothing read here trains
        anything.
        """
        entry = self.shelf.entry(key)
        wanted = payload.get("revision")
        if wanted is not None and type(wanted) is not int:
            raise Refused("A revision is a whole number.")
        n = len(entry["revisions"]) if wanted is None else wanted
        case, manifest_path, outcomes_path = self._validation_paths(key, n)
        manifest = self._read(manifest_path)
        if manifest is None:
            raise Refused("Lock a shortlist and export its testing manifest first. Outcomes are read "
                          "against the manifest they were collected for.")
        accepted = self._read(outcomes_path) or []
        read = validation.read_outcomes(payload.get("text"), manifest, reason=payload.get("reason"),
                                        previous=accepted[-1] if accepted else None)
        if not read.get("unchanged"):
            accepted.append(read)
            _write(outcomes_path, accepted)
        return OrderedDict([("profile", validation.PROFILE), ("key", key), ("revision", n),
                            ("outcomes", read), ("score", validation.score(manifest, read)),
                            ("versions", len(accepted))])

    @staticmethod
    def _declared(payload):
        return {k: payload.get(k) for k in ("patient", "specimen", "kinds") if payload.get(k)}

    def _key_of(self, patient, specimen):
        for key, entry in self.shelf.index().items():
            if (entry["patient"], entry["specimen"]) == (patient, specimen):
                return key
        return None

    def import_case(self, payload, fixed=None, restored=None, ledger=None):
        """Open checked files as a new case, or as a later evidence revision of one that is open. Either the
        whole import succeeds or the workspace is exactly as it was.

        ``restored`` is the origin a project file recorded for records being reopened. It is set only by
        ``open_project``, never by a request, so nothing reachable from the page can claim that records of
        unknown provenance are a researcher's own.

        ``ledger`` is the full reconciliation record of a processed-results import: every value with the
        file, row, column, unit and method behind it, everything that was refused and why, and the
        mappings and conflicts. It is written with the revision and never rewritten, so a saved case can
        be reopened and the ledger verified against it.
        """
        files, mapping, declared = payload.get("files"), payload.get("mapping"), self._declared(payload)
        origin = restored if restored in (RESEARCH, SYNTHETIC, UNKNOWN) else self._origin(payload)
        preview = intake.inspect(files, mapping, declared)
        marks = preview.get("example_codes") or []
        if marks and origin == RESEARCH:
            # Before this check an example opened as if it were research and was recorded as neither.
            raise Refused(studio.EXAMPLE_REFUSAL.format(
                codes=", ".join(sorted({m["code"] for m in marks}))[:200]),
                example_codes=marks, open_as=SYNTHETIC)
        if not preview["ok"]:
            first = next((i["message"] for i in preview["issues"] if i["level"] == "error"),
                         "Confirm what each column is before opening the files.")
            preview.pop("where", None)
            raise Refused(first, preview=preview)
        prepared = intake.mapped(files, mapping, declared)
        patient, specimen = preview["case"]["patient"][0], preview["case"]["specimen"][0]
        if ledger is not None:
            # A ledger can also arrive from a saved project, which is a file the workspace does not
            # control. It is kept only if it still describes this case; it is never trusted to say what
            # the case is.
            reviewed = ledger.get("manifest") if isinstance(ledger, dict) else None
            if (not isinstance(reviewed, dict) or ledger.get("profile") != processed.PROFILE
                    or (reviewed.get("patient"), reviewed.get("specimen")) != (patient, specimen)
                    or reviewed.get("data_origin") != origin):
                raise Refused("The reconciliation record offered with these files describes a different "
                              "case. Nothing was opened.")
        index = self.shelf.index()
        key = self._key_of(patient, specimen)
        revise = payload.get("revise")
        if revise and revise != key:
            entry = self.shelf.entry(revise)
            raise Refused(f"These files name case {patient} and specimen {specimen}. The open case is "
                          f"{entry['patient']} and {entry['specimen']}. A revision has to carry the same codes.")
        if key and not revise:
            raise Refused(f"A case with case code {patient} and specimen code {specimen} is already open. "
                          "To compare corrected records with it, use Add revised data on that case.",
                          existing=key)
        fingerprint = hashlib.sha256(json.dumps(
            [[f["name"], f["kind"], f["sha256"], f["columns"]] for f in prepared["record"]],
            sort_keys=True).encode("utf-8")).hexdigest()
        if key is None:
            if len(index) >= MAX_CASES:
                raise Refused(f"This workspace holds up to {MAX_CASES} cases. Save the project and clear the "
                              "workspace, or remove a case, before opening another.")
            # The key names a case inside this workspace and nothing else. It is deliberately not made
            # from the patient and specimen codes: it travels in request paths and export field names,
            # and a researcher's own codes belong only where the researcher put them.
            key = fixed or ""
            if not key or key in index or not smap.OK_CODE.fullmatch(key):
                key = "K" + str(1 + max([int(k[1:]) for k in index if re.fullmatch(r"K\d+", k)] or [0]))
            entry = OrderedDict([("patient", patient), ("specimen", specimen), ("title", patient),
                                 ("tumour_type", ""), ("synthetic", origin == SYNTHETIC),
                                 ("data_origin", origin),
                                 ("origin_basis", studio.origin_basis(
                                     origin, [(m["field"], m["code"]) for m in marks])),
                                 ("created", _now()), ("revisions", [])])
        else:
            entry = index[key]
            # An evidence revision is read next to the earlier ones. Records of one kind are never added
            # to a case of the other, whichever direction the mixing would go.
            held = entry.get("data_origin") or UNKNOWN
            if held != origin:
                raise Refused(MIXED_REVISION[held], data_origin=held, offered=origin)
            if len(entry["revisions"]) >= MAX_REVISIONS:
                raise Refused(f"A case keeps up to {MAX_REVISIONS} evidence revisions.")
            if entry["revisions"][-1]["fingerprint"] == fingerprint:
                raise Refused("These files are identical to the current evidence revision. Nothing was added.")
        n = len(entry["revisions"]) + 1
        folder = self.shelf.root / key
        staged = folder / f"r{n}.staged"
        if staged.exists():
            shutil.rmtree(staged)
        # Revisions 1..len are the ones this workspace records. Anything already on disk at `n` was
        # left by a process that died between writing the files and recording the revision: it belongs
        # to no revision, nothing can read it, and leaving it would block every later import of this
        # case. It is cleared, not read.
        shutil.rmtree(folder / f"r{n}", ignore_errors=True)
        (folder / f"r{n}.json").unlink(missing_ok=True)
        (folder / f"r{n}.ledger.json").unlink(missing_ok=True)
        staged.mkdir(parents=True)
        try:
            result = studio.ingest(vc.VaccineCaseStore(staged), {
                "files": prepared["files"], "patient": patient, "specimen": specimen,
                "tumour_type": payload.get("tumour_type"), "title": payload.get("title"),
                "study_mode": "blinded", "_origin": origin,
                "_targets": ledger_targets(ledger)})
            data = studio_drafts.present(result)
            meta = data["view"]["meta"]
            revision = OrderedDict([
                ("n", n), ("imported", payload.get("_imported") or _now()), ("basis", data["basis"]),
                ("fingerprint", fingerprint), ("targets", len(data["rows"])), ("files", prepared["record"]),
                ("profile", (ledger or {}).get("profile")),
                ("ledger_sha256", None if ledger is None else processed.digest(
                    json.dumps(ledger, sort_keys=True, default=str).encode("utf-8")))])
            if ledger is not None:
                # Written beside the revision, not inside the case, so an earlier ledger is never
                # rewritten by a later revision and both can be read back and compared.
                (folder / f"r{n}.ledger.json").write_text(
                    json.dumps(ledger, default=str), encoding="utf-8")
            (folder / f"r{n}.json").write_text(json.dumps({
                "files": [{"name": f["name"], "text": f["text"], "kind": p["kind"]}
                          for f, p in zip(files, prepared["record"])],
                "mapping": mapping or {}, "declared": declared, "title": payload.get("title"),
                "tumour_type": payload.get("tumour_type"),
                "where": preview["where"]}), encoding="utf-8")
            staged.rename(folder / f"r{n}")
        except Exception:
            shutil.rmtree(staged, ignore_errors=True)
            (folder / f"r{n}.json").unlink(missing_ok=True)
            (folder / f"r{n}.ledger.json").unlink(missing_ok=True)
            if not entry["revisions"] and folder.exists():
                shutil.rmtree(folder, ignore_errors=True)
            raise
        entry["revisions"].append(revision)
        entry.update(title=meta.get("title") or patient, tumour_type=meta.get("tumour_type") or "",
                     synthetic=bool(meta.get("synthetic")), data_origin=meta.get("data_origin") or UNKNOWN,
                     origin_basis=meta.get("origin_basis") or entry.get("origin_basis"))
        index[key] = entry
        _write(self.shelf.path, index)
        # The files have just been read and described to build this revision. Keep that reading rather
        # than doing the whole of it again to answer the same request.
        self._views[(key, n)] = {k: v for k, v in data.items() if k != "drafts"}
        while len(self._views) > VIEW_MEMORY:
            self._views.popitem(last=False)
        return self.load(key)

    # Parts of a described revision that no screen reads, and that therefore do not travel to the page.
    #
    # The engine's reading of a revision carries the whole scientific assessment, the model-versus-binding
    # comparison and the per-target evidence cards among it. The Studio screens read the case header, the
    # table, the reconciliation questions, the Sample Map and the drafts; they never read these two. At a
    # thousand targets they are about 2 MB of a 7.4 MB answer, and every byte is serialized by the engine,
    # copied out of the worker and parsed again by the page before the first row appears.
    #
    # They are left out of the page's copy, never out of the engine's: `assessment` below returns them in
    # full from the same held reading, the export carries them, and the payload says so in place of the
    # part it does not send, so nothing is quietly missing.
    PAGE_OMITS = ("shortlist", "coverage")
    ASSESSMENT_NOTE = ("Not sent to the page: no screen reads it. Ask the engine for "
                       "/api/vaccine-cases/<key>/assessment?rev=<n> to read it in full.")

    def _for_the_page(self, data):
        """The described revision as the page receives it, without the parts no screen reads."""
        view = dict(data.get("view") or {})
        left_out = [k for k in self.PAGE_OMITS if k in view]
        for k in left_out:
            view[k] = None
        if left_out:
            view["not_sent_to_the_page"] = OrderedDict([("parts", left_out),
                                                        ("where", self.ASSESSMENT_NOTE)])
        out = dict(data)
        out["view"] = view
        return out

    def assessment(self, key, n=None):
        """The parts of a revision the page does not carry: the shortlist comparison and the coverage."""
        case, entry, n, data = self._described(key, n)
        view = data.get("view") or {}
        return OrderedDict([("key", key), ("revision", n)]
                           + [(k, view.get(k)) for k in self.PAGE_OMITS])

    def load(self, key, n=None):
        case, entry, n, data = self._described(key, n)
        data = self._for_the_page(data)
        stored = self.shelf.payload(key, n)
        data["local"] = OrderedDict([
            ("key", key), ("revision", n), ("latest", n == len(entry["revisions"])),
            # `profile` names the input profile a revision was reconciled under, so the page knows
            # which revisions have a reconciliation record behind them without asking for each one.
            ("revisions", [OrderedDict([(k, r[k]) for k in ("n", "imported", "basis", "targets", "files")]
                                       + [("profile", r.get("profile"))])
                           for r in entry["revisions"]]),
            ("where", stored["where"]),
            ("data", smap.SYNTHETIC if entry["synthetic"] else smap.RESEARCH),
            ("data_label", "Synthetic IDs" if entry["synthetic"] else smap.DATA_LABELS[smap.RESEARCH]),
            ("data_origin", entry.get("data_origin") or UNKNOWN),
            ("origin_basis", entry.get("origin_basis") or studio.origin_basis(entry.get("data_origin"))),
            ("drafts_by_revision", [len(self._drafts(key, r["n"])) for r in entry["revisions"]]),
        ])
        return data

    def _drafts(self, key, n):
        path = self.shelf.case(key, n)[0].dir / "studio-drafts.json"
        return json.loads(path.read_text(encoding="utf-8")) if path.exists() else []

    def ask(self, key, payload):
        """Literature and case-record questions. The library is part of the page; nothing is looked up
        anywhere else, and a question never carries case contents out of the worker."""
        import studio_research
        case = self.shelf.open(key)
        view, ids = {}, None
        if payload.get("kind") == "gaps":
            view = case.view()
            ids = payload.get("ids", [])
            known = {row["candidate_id"] for row in view["matrix"]["candidates"]}
            if (not isinstance(ids, list) or len(ids) > len(known) or len(set(ids)) != len(ids)
                    or any(not isinstance(i, str) or i not in known for i in ids)):
                raise Refused("Choose each target at most once from this case.")
        return studio_research.ask(view, payload.get("kind"), question=payload.get("question"), ids=ids)

    def remove_case(self, key):
        index = self.shelf.index()
        gone = self.shelf.entry(key)
        for meta in self.maps.list():
            if any(r["record_id"] == key for r in self.maps.load(meta["map_id"])["records"]):
                raise Refused("A Sample Map links this case. Clear the workspace to remove everything.")
        shutil.rmtree(self.shelf.root / key)
        self._forget_views(key)              # a later case may be given this key; nothing of this one stays
        del index[key]
        _write(self.shelf.path, index)
        # What was removed, and which kind of records it held. The key may be given to a later case, so
        # the answer travels with the removal rather than staying behind in the workspace.
        return {"removed": key, "data_origin": gone.get("data_origin") or UNKNOWN,
                "patient": gone["patient"], "cases": self.shelf.list()}

    # ------------------------------------------------------------------------------------- what changed?
    def _locate(self, key, n):
        where = self.shelf.payload(key, n)["where"]
        return lambda cid: [where.get(cid, {}).get(field) for field in smap.FIELDS]

    def _document(self, key, n):
        """One evidence revision of a case as a one-specimen map, so the same rule compares revisions."""
        case, entry, n, data = self._described(key, n)
        info = smap.read_case(case, key, data=data)
        return smap.case_document(info, n, entry["revisions"][n - 1]["imported"], self._locate(key, n))

    def case_changes(self, key, payload):
        entry = self.shelf.entry(key)
        last = len(entry["revisions"])
        if last < 2:
            raise Refused("This case has one evidence revision. Add revised data to see what changed.")
        first, second = payload.get("from", last - 1), payload.get("to", last)
        if type(first) is not int or type(second) is not int:
            raise Refused("Choose two evidence revisions.")
        first, second = sorted((first, second))
        before, after = self._document(key, first), self._document(key, second)
        ids = payload.get("ids", [])
        out = OrderedDict([("key", key), ("from", first), ("to", second), ("selection", ids)])
        # A draft in a case may hold any of its targets, so the comparison holds all of them fixed
        # rather than the three a Sample Map's vaccine draft is limited to. The records of both revisions
        # are read once and the four measurements are answered from that one reading.
        scan = smap.compare_scan(before, after)
        out["measurements"] = [smap.changes(before, after, ids, m, limit=None, scan=scan)
                               for m in range(len(smap.FIELDS))]
        out["states"], out["change_kinds"] = smap.STATES, smap.CHANGE_KINDS
        # Values that are not yes/no calls: binding, expression, units and HLA labels.
        rows = [{r["id"]: r for r in self._described(key, n)[3]["rows"]} for n in (first, second)]
        where = [self.shelf.payload(key, n)["where"] for n in (first, second)]
        values = []
        for cid in list(rows[1]) + [c for c in rows[0] if c not in rows[1]]:
            for name, (title, field) in VALUE_FIELDS.items():
                a, b = (rows[0].get(cid) or {}).get(name), (rows[1].get(cid) or {}).get(name)
                if a in ("", None) and b in ("", None) or a == b:
                    continue
                kind = ("removed" if cid not in rows[1] else "added" if cid not in rows[0] else
                        "supplied" if a in ("", None) else "withdrawn" if b in ("", None) else "corrected")
                values.append(OrderedDict([
                    ("target", cid), ("field", field), ("title", title), ("before", a), ("after", b),
                    ("kind", kind), ("in_selection", cid in ids),
                    ("before_source", where[0].get(cid, {}).get(field)),
                    ("after_source", where[1].get(cid, {}).get(field))]))
        out["values"] = values
        saved = []
        changed_records = out["measurements"][0]["records"] if out["measurements"] else []
        for n in (first, second):
            for draft in self._drafts(key, n):
                moved = [smap.TITLES[m] for m in range(len(smap.FIELDS))
                         if smap.evaluate(before, [i for i in draft["ids"] if i in before["cells"]], 0, m)["status"]
                         != smap.evaluate(after, [i for i in draft["ids"] if i in after["cells"]], 0, m)["status"]]
                gone = [i for i in draft["ids"] if i not in after["cells"]]
                touched = [v["target"] for v in values if v["target"] in draft["ids"]]
                under = sorted({r["target"] for r in changed_records if r["target"] in draft["ids"]})
                needs = bool(moved or gone or touched or under)
                saved.append(OrderedDict([
                    ("revision", n), ("draft", draft["revision"]), ("name", draft["name"]),
                    ("needs_review", needs), ("measurements", moved), ("missing_targets", gone),
                    ("reason", "; ".join(filter(None, [
                        "Calls changed for " + ", ".join(moved) if moved else "",
                        "No longer in the records: " + ", ".join(gone) if gone else "",
                        "Records changed for " + ", ".join(under) + (" (its calls are the same)" if not moved else "")
                        if under else "",
                        "Values changed for " + ", ".join(sorted(set(touched))) if touched else ""])) + "."
                     if needs else "Its evidence is the same in both revisions.")]))
        out["saved"] = saved
        calls = sum(len(m["records"]) for m in out["measurements"][:1]) if out["measurements"] else 0
        out["identical"] = bool(out["measurements"]) and out["measurements"][0]["identical"] and not values
        out["records_changed"], out["values_changed"] = calls, len(values)
        return out

    def case_export(self, key, payload):
        kind = payload.get("format")
        case, entry, n = self.shelf.case(key, payload.get("revision"))
        label = entry.get("data_origin") or UNKNOWN
        if kind == "changes":
            result = self.case_changes(key, payload)
            before, after = self._document(key, result["from"]), self._document(key, result["to"])
            modality = smap._modality(payload.get("modality", 1))
            text = smap.changes_csv(before, after, result["measurements"][modality])
            if result["values"]:
                import csv
                import io
                out = io.StringIO()
                writer = csv.writer(out, lineterminator="\r\n")
                writer.writerow(["comparison", "data", "patient", "row_type", "candidate_id", "in_selection",
                                 "field", "value_before", "value_after", "change", "before_file", "before_row",
                                 "after_file", "after_row", "before_revision", "after_revision"])
                for v in result["values"]:
                    a, b = v["before_source"] or {}, v["after_source"] or {}
                    writer.writerow([smap._safe(x) for x in (
                        "What changed?", smap.DATA_LABELS[smap.data_of(after)], entry["patient"], "value",
                        v["target"], "true" if v["in_selection"] else "false", v["field"],
                        "" if v["before"] is None else v["before"], "" if v["after"] is None else v["after"],
                        smap.CHANGE_KINDS[v["kind"]], a.get("file", ""), a.get("row", ""), b.get("file", ""),
                        b.get("row", ""), result["from"], result["to"])])
                text += "\r\n" + out.getvalue()
            return {"filename": f"Helios-{label}-what-changed-{key}-r{result['from']}-r{result['to']}.csv",
                    "mime": "text/csv", "text": text}
        raise Refused("Choose what to export.")

    # ------------------------------------------------------------------------------------- sample map
    def _sample_map(self, method, parts, payload):
        maps, cases = self.maps, self.shelf
        locate = lambda key, cid: self._locate(key, len(cases.entry(key)["revisions"]))(cid)
        if method == "GET":
            if not parts:
                return {"maps": maps.list(), "linkable_cases": smap.eligible_cases(cases, smap.RESEARCH),
                        "data": smap.RESEARCH}
            if parts == ["crosswalk-template"]:
                return smap.crosswalk_template(cases, data=smap.RESEARCH)
            if len(parts) == 1:
                return maps.view(parts[0], cases)
            raise Refused("Not found")
        if parts == ["link"]:
            return maps.view(maps.link(cases, payload, locate)["map_id"], cases)
        if parts in (["example"], ["import"], ["example-revision"]):
            raise smap.MapError(smap.REVIEWED_RESEARCH)
        if len(parts) == 2:
            map_id, action = parts
            if action == "drafts":
                return maps.save_draft(map_id, payload)
            if action == "export":
                return maps.export(map_id, payload)
            if action == "changes":
                return maps.changes(map_id, payload)
            if action == "revise":
                return maps.view(maps.revise(map_id, payload, cases, locate)["map_id"], cases)
        raise Refused("Not found")

    # ------------------------------------------------------------------------------------- spatial
    def _spatial(self, method, parts, payload):
        """The optional spatial review. Nothing here runs unless a researcher opens it.

        The evidence it shows is the Sample Map already reviewed in this workspace: this view reads that
        document and never re-reads the measurements from somewhere else.
        """
        if method == "GET" and parts == ["awaiting"]:
            return {"awaiting": self.awaiting_spatial}
        if method == "POST" and parts == ["reattach"]:
            payload = payload if isinstance(payload, dict) else {}
            waiting = next((w for w in self.awaiting_spatial if w["id"] == payload.get("id")), None)
            if waiting is None:
                raise Refused("That saved spatial review is not one this workspace is waiting for.")
            document = (self._map_document(waiting.get("map_id"))
                        if waiting.get("evidence_from") == "sample_map" else None)
            opened = self.spatial.reattach(waiting, self._files or payload.get("files"),
                                           document=document)
            self.awaiting_spatial = [w for w in self.awaiting_spatial if w["id"] != waiting["id"]]
            return opened
        return spatial_store.route(self.spatial, method, parts, payload, files=self._files,
                                   document_for=self._map_document,
                                   released_for=self._released_outcomes)

    def _released_outcomes(self, case_name):
        """Observed results this workspace has released for a case, or the reason there are none.

        There is one road to an outcome in Helios and the spatial review does not build a second: a
        shortlist is frozen, a coded manifest and a blinded template are exported, the laboratory fills
        the template in, and the researcher reads it back. Only the last step puts a result in reach of
        this view, and only for the case it was read back against.
        """
        wanted = str(case_name or "").strip().lower()
        if not wanted:
            return None
        for row in self.shelf.list():
            if wanted not in (str(row["case_id"]).lower(), str(row["patient"]).lower(),
                              str(row["specimen"]).lower()):
                continue
            key, revision = row["case_id"], row["revisions"]
            case, manifest_path, outcomes_path = self._validation_paths(key, revision)
            manifest = self._read(manifest_path)
            accepted = self._read(outcomes_path) or []
            if not manifest:
                return OrderedDict([("key", key), ("revision", revision), ("outcomes", None),
                                    ("why", "This case has no frozen shortlist yet, so no outcome has "
                                            "been released. Freeze the shortlist and export its "
                                            "manifest first.")])
            if not accepted:
                return OrderedDict([("key", key), ("revision", revision), ("outcomes", None),
                                    ("why", "This case is frozen and its template exported, but no "
                                            "filled-in results have been read back yet.")])
            return OrderedDict([("key", key), ("revision", revision), ("kind", "outcome_release"),
                                ("outcomes", accepted[-1]), ("why", None)])
        return None

    def _map_document(self, map_id):
        """The reviewed Sample Map this spatial review reads its evidence from."""
        if not map_id:
            return None
        try:
            return self.maps.load(map_id)
        except (smap.MapError, OSError):
            raise Refused("That Sample Map is not open in this workspace. Open the evidence first, then "
                          "explore it in 3D.") from None

    # ------------------------------------------------------------------------------------- project file
    def save_project(self):
        """Everything in the workspace as one file the researcher keeps. It holds the records they opened."""
        cases = []
        for key, entry in self.shelf.index().items():
            revisions = []
            for r in entry["revisions"]:
                stored = self.shelf.payload(key, r["n"])
                revisions.append(OrderedDict([
                    ("n", r["n"]), ("imported", r["imported"]), ("basis", r["basis"]),
                    ("files", stored["files"]), ("mapping", stored["mapping"]),
                    ("declared", stored["declared"]), ("title", stored.get("title")),
                    ("tumour_type", stored.get("tumour_type")), ("drafts", self._drafts(key, r["n"])),
                    # The reconciliation record travels with the revision it belongs to, so a reopened
                    # project can still answer which file, row, column and unit every value came from.
                    ("ledger", self.shelf.ledger(key, r["n"]))]))
            cases.append(OrderedDict([("key", key), ("created", entry["created"]),
                                      # Where these records came from travels in the project file itself,
                                      # so reopening it cannot turn an example into research.
                                      ("origin", entry.get("data_origin") or UNKNOWN),
                                      ("origin_basis", entry.get("origin_basis")),
                                      ("revisions", revisions)]))
        maps = [OrderedDict([("map", self.maps.load(m["map_id"])), ("drafts", self.maps.drafts(m["map_id"]))])
                for m in sorted(self.maps.list(), key=lambda m: m["created"])]
        # A reviewed context waiting for its candidate report is part of the workspace too: it is the
        # answers a researcher already confirmed. Saving it means the report can still be added to the
        # same context tomorrow. It carries no file contents, only the fingerprints.
        waiting = self.pending.list()
        # A spatial review is saved as the record a reviewer needs to recognise it again - the case, the
        # frame, the transform, the checksums, the counts and the measured volume. The imaging itself is
        # not in the file: reopening asks for the same files back and checks them before drawing anything.
        spatial_records = self.spatial.saved() + self.awaiting_spatial
        if not cases and not waiting and not spatial_records:
            raise Refused("There is nothing to save yet. Open your data first.")
        body = OrderedDict([
            ("format", PROJECT_FORMAT), ("saved", _now()), ("application", "Helios Studio"),
            ("notice", "This file contains the research records you opened in Helios Studio and the drafts "
                       "you saved. Helios did not send it anywhere. Store it as you would store the records."),
            ("cases", cases), ("maps", maps), ("pending", waiting), ("spatial", spatial_records)])
        text = json.dumps(body, indent=1)
        stamp = datetime.now(timezone.utc).strftime("%Y%m%d-%H%M")
        return {"filename": f"Helios-project-{stamp}.helios.json", "mime": "application/json", "text": text,
                "sha256": hashlib.sha256(text.encode("utf-8")).hexdigest(),
                "cases": len(cases), "maps": len(maps), "pending": len(waiting),
                "spatial": len(spatial_records),
                "imaging": "No imaging is in this file. A saved spatial review names the files it was "
                           "drawn from by checksum and asks for them again." if spatial_records else None}

    def open_project(self, payload):
        """Rebuild a saved workspace by running every stored file through the importer again. A project
        that no longer reproduces its own evidence is refused and the workspace is left empty."""
        text = payload.get("text") if isinstance(payload, dict) else None
        if not isinstance(text, str) or len(text) > MAX_PROJECT_BYTES:
            raise Refused("Choose a Helios project file.")
        if self.shelf.index() or self.pending.list():
            raise Refused("Save or clear the open workspace before reopening a project.")
        try:
            body = json.loads(text)
        except ValueError:
            raise Refused("This is not a Helios project file.") from None
        if not isinstance(body, dict) or body.get("format") != PROJECT_FORMAT:
            raise Refused("This is not a Helios project file, or it was made by a version this one cannot read.")
        try:
            for item in body.get("cases") or []:
                key = item["key"]
                if not isinstance(key, str) or not smap.OK_CODE.fullmatch(key):
                    raise Refused("The project names a case in a way this version does not accept.")
                # A project saved before Helios recorded where a case's records came from says nothing
                # here. That is kept as unknown rather than assumed to be the researcher's own records.
                origin = item.get("origin")
                if origin not in (RESEARCH, SYNTHETIC, UNKNOWN):
                    if origin is not None:
                        raise Refused("A case in this project records its origin in a way this version "
                                      "does not accept.")
                    origin = UNKNOWN
                for r in item["revisions"]:
                    data = self.import_case({
                        "files": r["files"], "mapping": r.get("mapping"), "title": r.get("title"),
                        "tumour_type": r.get("tumour_type"), "revise": key if r["n"] > 1 else None,
                        "kinds": {f["name"]: f.get("kind") for f in r["files"]},
                        "_imported": r.get("imported"), **(r.get("declared") or {})},
                        fixed=key, restored=origin, ledger=r.get("ledger"))
                    if data["local"]["key"] != key or data["basis"] != r.get("basis"):
                        raise Refused("A case in this project no longer matches the evidence it was saved "
                                      "with. The file was changed outside Helios or made by another version.")
                    drafts = r.get("drafts") or []
                    known = {row["id"] for row in data["rows"]}
                    for place, draft in enumerate(drafts, 1):
                        if (not isinstance(draft, dict) or draft.get("basis") != data["basis"]
                                or draft.get("revision") != place or not isinstance(draft.get("ids"), list)
                                or any(i not in known for i in draft["ids"])
                                or not isinstance(draft.get("name"), str) or len(draft["name"]) > 80
                                or not isinstance(draft.get("note", ""), str) or len(draft.get("note", "")) > 1500):
                            raise Refused("A saved draft in this project does not match its case.")
                    if drafts:
                        case = self.shelf.case(key, r["n"])[0]
                        _write(case.dir / "studio-drafts.json", [
                            {k: d.get(k, "") for k in ("ids", "name", "note", "basis", "revision", "saved")}
                            for d in drafts])
            bases = {r["basis"] for e in self.shelf.index().values() for r in e["revisions"]}
            for item in body.get("maps") or []:
                doc, drafts = item["map"], item.get("drafts") or []
                map_id = doc.get("map_id")
                folder = self.maps._dir(map_id)
                if folder.exists() or smap.data_of(doc) != smap.RESEARCH or doc.get("origin") != "studio_cases":
                    raise Refused("A Sample Map in this project is not one this workspace can hold.")
                folder.mkdir(parents=True)
                smap._write(folder / "map.json", doc)
                loaded = self.maps.load(map_id)  # refuses a map whose contents do not match its digest
                if any(r["revision"] not in bases for r in loaded["records"]):
                    raise Refused("A Sample Map in this project links a case revision the project does not hold.")
                for place, draft in enumerate(drafts, 1):
                    smap._selection(loaded, draft.get("baseline"), "baseline")
                    smap._selection(loaded, draft.get("draft"), "draft")
                    smap._modality(draft.get("modality"))
                    if draft.get("revision") != place or draft.get("map_digest") != loaded["digest"]:
                        raise Refused("A saved comparison in this project does not match its map.")
                smap._write(folder / "drafts.json", drafts)
            # A reviewed context is restored only if it still is one: its key has to be the one its own
            # codes produce, its manifest has to be readable by the profile that wrote it, and its
            # fingerprints have to be fingerprints. A context that fails any of that is not repaired.
            for item in body.get("pending") or []:
                if not isinstance(item, dict) or item.get("handoff") != handoff.HANDOFF:
                    raise Refused("This project holds a reviewed context this version cannot read.")
                try:
                    reviewed = processed.read_manifest(dict(item.get("manifest") or {}))
                except processed.ProfileError as problem:
                    raise Refused("A reviewed context in this project no longer holds the answers it was "
                                  f"confirmed with. {problem}") from None
                digests = item.get("file_sha256")
                if (item.get("key") != handoff.context_key(reviewed["patient"], reviewed["specimen"])
                        or not isinstance(digests, dict) or set(digests) != {processed.VCF, processed.RNA}
                        or not all(isinstance(d, str) and re.fullmatch(r"[0-9a-f]{64}", d)
                                   for d in digests.values())):
                    raise Refused("A reviewed context in this project does not match its own records.")
                restored = OrderedDict(item)
                restored["manifest"] = reviewed
                self.pending.put(restored)
            # A spatial review comes back as a record waiting for its files. Nothing is drawn, and no
            # measurement is read from the project file itself: the geometry is recomputed from the
            # segmentation once the researcher hands the same file back.
            self.awaiting_spatial = self.spatial.awaiting(body.get("spatial"))
            held = {m["map_id"] for m in self.maps.list()}
            for item in self.awaiting_spatial:
                if item.get("evidence_from") == "sample_map" and item.get("map_id") not in held:
                    raise Refused("A spatial review in this project points at a Sample Map the project "
                                  "does not hold.")
        except Refused:
            self.reset()
            raise
        except smap.MapError as error:
            self.reset()
            raise Refused(str(error)) from None
        except Exception:
            self.reset()
            raise Refused("This project file could not be reopened. Nothing was opened.") from None
        return {"opened": True, "cases": self.shelf.list(), "maps": self.maps.list(),
                "pending": self.pending.list(), "awaiting_spatial": self.awaiting_spatial,
                "saved": body.get("saved")}


def warm_literature():
    """Prepare the literature search inside the worker.

    Studio's search is word match only: it reads the lexical side of the library index. The index class
    also builds an entity graph that Studio never consults and that is slow to build without native
    code, so the worker builds the same index without that one unused part. The library module itself is
    untouched, and ``tests/test_studio_local.py`` checks that every answer equals the desktop product's.
    """
    import studio_research as research
    try:
        with research._INDEX_LOCK:
            if "pair" not in research._CACHE:
                ev = research._lib()

                class LexicalIndex(ev.Index):
                    def _graph(self):
                        return None

                lib = ev.load_library()
                research._CACHE["pair"] = (LexicalIndex(lib, None), lib)
        return True
    except Exception:
        return False

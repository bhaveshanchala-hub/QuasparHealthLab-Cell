"""One bounded, verified input profile: processed somatic results read into a reviewable case.

What this reads, and nothing else
---------------------------------
Profile 1 accepts four files for one patient and one specimen:

    case.json                 the reviewed manifest (built in the workspace, not typed by hand)
    a paired somatic VCF      tumor and matched-normal DNA in one file, PASS rows only
    a tumor RNA table         gene-level expression with the unit written in the file
    an all_epitopes.tsv       a pVACseq class I report the researcher already ran

and supports exactly one variant class: a single reference base replaced by a single alternate
base, in one of the confirmed class I HLA alleles. Everything else is refused row by row with the
reason, and counted, so a researcher can see how much of their file was not read and why.

What was verified independently
-------------------------------
The column names and the coordinate convention were checked against the pVACtools documentation and
against the report pVACtools itself ships, not against the example kit:

  * pVACtools 7.1.7, "Output Files", all_epitopes.tsv and filtered.tsv Report Columns. Start and
    Stop are documented as "the start/stop position of this variant in the zero-based, half-open
    coordinate system".
  * tests/test_data/aggregate_all_epitopes/Test.all_epitopes.tsv at tag v7.1.7
    (sha256 10496ad9bf0edc43ce3cd9a25c5ef36a59c5c2c3e4bc457124a5e1dadd6d8882, 842 rows). In that
    real report every `missense` row has Stop == Start + 1, while insertions write Stop == Start.
    So the half-open single-base interval holds for the class this profile supports, and an
    insertion's convention is a reason to refuse a row, not to adjust it.
  * That same shipped report writes `Tumor Depth` and `Median MT Percentile`, which the 7.1.7
    documentation does not list; the documentation lists `Tumor DNA Depth` and
    `Median MT IC50 Percentile`. A real export therefore does not always match the current
    documentation, so each accepted spelling is declared in COLUMNS below with the source it was
    seen in, and the spelling actually found is recorded against every value it produced. Nothing
    is renamed silently.
  * That report carries BOTH percentile spellings at once, and the documented one
    (`Median MT IC50 Percentile`) is empty in all 842 rows while `Median MT Percentile` holds every
    value. Preferring a spelling by name therefore loses real measurements. Where a file carries
    several accepted spellings for one field, Helios reads all of them, records which column each
    value came from, and refuses a row on which two of them disagree rather than choosing one.

Documented gap: neither the output-files page nor the filtering page states the unit of the IC50
columns. Helios does not assume it. The unit is the one the researcher confirms in the manifest, it
travels with every value, and no value is ever converted. A percentile is a separate measurement
with its own column and its own unit; a percentile is never treated as an affinity, and an affinity
is never turned into a percentile.

This module reads bytes and returns records. It writes nothing, opens no network connection, keeps
no state, and holds no peptide or nucleotide sequence longer than the row it is checking.
"""
import hashlib
import json
import re
from collections import OrderedDict
from decimal import Decimal, InvalidOperation

PROFILE = "helios-processed-intake/1"

# The rule set that decides what a repeated key means. Recorded with every reconciliation so a case
# opened earlier can say which rules read it. Under "first-row-wins" a repeated key whose facts
# disagreed was resolved by position; under this set it stops the import and names both source rows.
# A ledger that carries an earlier name, or none, was read by rules that could not tell an
# equivalent repeat from a conflicting one, so its repeats are reported as worth re-checking.
RULES = "duplicate-conflict-refusal/1"

# The refusal reasons a repeated key produces. Under the current rules these mean the rows agreed;
# under the earlier rules they could also mean the rows disagreed and the first one was kept.
REPEAT_REASONS = ("duplicate variant", "duplicate gene", "repeated candidate")

# The four roles. The researcher confirms them in the workspace; recognize() only proposes.
MANIFEST, VCF, RNA, EPITOPES = "manifest", "somatic_vcf", "rna_expression", "epitope_predictions"
ROLE_TITLES = OrderedDict([
    (MANIFEST, "Case manifest"),
    (VCF, "Paired somatic VCF"),
    (RNA, "Tumor RNA expression"),
    (EPITOPES, "Candidate predictions (all_epitopes.tsv)"),
])

MAX_BYTES = 20_000_000          # one file
MAX_ROWS = 200_000              # rows read from one table before the profile stops
MAX_CANDIDATES = 20_000         # candidate rows kept from the predictions report
MAX_ISSUES = 200
MISSING = ("", "NA", "N/A", "na", ".", "null", "None", "-")

CODE = re.compile(r"[A-Za-z0-9](?:[A-Za-z0-9_.\-]{0,46}[A-Za-z0-9_\-])?")
HLA_CLASS_I = re.compile(r"HLA-[ABC]\*[0-9]{2,3}:[0-9]{2,3}[A-Z]?")
BASE = re.compile(r"[ACGT]")
# Chromosome labels are read exactly as written. The naming convention is recorded, never changed.
CHROM = re.compile(r"(chr)?([0-9]{1,2}|[XYxy]|MT|M)")
BUILDS = ("GRCh37", "GRCh38", "hg19", "hg38")
# Builds that name the same assembly under a different convention. Helios reports the pairing and
# never rewrites a build label.
SAME_ASSEMBLY = {frozenset(("GRCh37", "hg19")), frozenset(("GRCh38", "hg38"))}


class ProfileError(ValueError):
    """A whole file, or the set of files, cannot be read at all. Row problems are reported, not raised."""


# ----------------------------------------------------------------- the declared column vocabulary
# field -> (accepted spellings in order of preference, where each spelling was seen, required?)
COLUMNS = OrderedDict([
    ("chromosome", (("Chromosome",), "pVACtools 7.1.7 docs; v7.1.7 shipped report", True)),
    ("start", (("Start",), "pVACtools 7.1.7 docs; v7.1.7 shipped report", True)),
    ("stop", (("Stop",), "pVACtools 7.1.7 docs; v7.1.7 shipped report", True)),
    ("reference", (("Reference",), "pVACtools 7.1.7 docs; v7.1.7 shipped report", True)),
    ("alternate", (("Variant",), "pVACtools 7.1.7 docs; v7.1.7 shipped report", True)),
    ("transcript", (("Transcript",), "pVACtools 7.1.7 docs; v7.1.7 shipped report", True)),
    ("gene_id", (("Ensembl Gene ID",), "pVACtools 7.1.7 docs; v7.1.7 shipped report", True)),
    ("gene", (("Gene Name",), "pVACtools 7.1.7 docs; v7.1.7 shipped report", True)),
    ("allele", (("HLA Allele",), "pVACtools 7.1.7 docs; v7.1.7 shipped report", True)),
    ("epitope", (("MT Epitope Seq",), "pVACtools 7.1.7 docs; v7.1.7 shipped report", True)),
    ("binding", (("Median MT IC50 Score",), "pVACtools 7.1.7 docs; v7.1.7 shipped report", True)),
    # A percentile is its own measurement. The 7.1.7 documentation renamed this column; the report
    # shipped with 7.1.7 still uses the older spelling, so both are accepted and the one found is
    # recorded. They are never mixed with the affinity column above.
    ("binding_percentile", (("Median MT IC50 Percentile", "Median MT Percentile"),
                            "7.1.7 docs name the first; the v7.1.7 shipped report writes the second", False)),
    ("variant_type", (("Variant Type",), "pVACtools 7.1.7 docs; v7.1.7 shipped report", False)),
    ("protein_change", (("Mutation",), "pVACtools 7.1.7 docs; v7.1.7 shipped report", False)),
    ("protein_position", (("Protein Position",), "pVACtools 7.1.7 docs; v7.1.7 shipped report", False)),
    ("peptide_length", (("Peptide Length",), "pVACtools 7.1.7 docs; v7.1.7 shipped report", False)),
    ("biotype", (("Biotype",), "pVACtools 7.1.7 docs; v7.1.7 shipped report", False)),
    ("transcript_support", (("Transcript Support Level",), "pVACtools 7.1.7 docs; v7.1.7 shipped report", False)),
    ("tumor_dna_depth", (("Tumor DNA Depth", "Tumor Depth"),
                         "7.1.7 docs name the first; the v7.1.7 shipped report writes the second", False)),
    ("tumor_dna_vaf", (("Tumor DNA VAF",), "pVACtools 7.1.7 docs; v7.1.7 shipped report", False)),
    ("rna_depth", (("Tumor RNA Depth",), "pVACtools 7.1.7 docs; v7.1.7 shipped report", False)),
    ("rna_vaf", (("Tumor RNA VAF",), "pVACtools 7.1.7 docs; v7.1.7 shipped report", False)),
    ("normal_dna_depth", (("Normal Depth",), "pVACtools 7.1.7 docs; v7.1.7 shipped report", False)),
    ("normal_dna_vaf", (("Normal VAF",), "pVACtools 7.1.7 docs; v7.1.7 shipped report", False)),
    ("reported_gene_expression", (("Gene Expression",), "pVACtools 7.1.7 docs; v7.1.7 shipped report", False)),
    ("reported_transcript_expression", (("Transcript Expression",),
                                        "pVACtools 7.1.7 docs; v7.1.7 shipped report", False)),
    ("index", (("Index",), "pVACtools 7.1.7 docs; v7.1.7 shipped report", False)),
])
REQUIRED_COLUMNS = tuple(f for f, (_, _, need) in COLUMNS.items() if need)

# The tumor RNA table. These are Helios's own column names, because no single upstream tool owns
# this file; the unit is read from the file and never assumed.
RNA_COLUMNS = OrderedDict([
    ("gene_id", (("gene_id", "Ensembl Gene ID", "gene"), "Helios expression table", True)),
    ("expression", (("tumor_expression", "expression", "TPM", "tpm"), "Helios expression table", True)),
    ("units", (("units", "unit", "expression_units"), "Helios expression table", True)),
    ("call", (("gene_expressed", "expressed", "call"), "Helios expression table", False)),
    ("patient", (("patient",), "Helios expression table", False)),
    ("specimen", (("specimen",), "Helios expression table", False)),
])
# Units are recorded as the file writes them. Helios compares and reports; it never rescales.
KNOWN_UNITS = ("TPM", "FPKM", "RPKM", "CPM", "counts", "log2(TPM+1)")


def digest(data):
    return hashlib.sha256(data).hexdigest()


def _text(name, data):
    if not isinstance(data, (bytes, bytearray)):
        raise ProfileError(f"{name}: expected the file's bytes.")
    if not data:
        raise ProfileError(f"{name} is empty.")
    if len(data) > MAX_BYTES:
        raise ProfileError(f"{name} is larger than {MAX_BYTES // 1_000_000} MB, which this profile does not read.")
    if b"\0" in data:
        raise ProfileError(f"{name} is not plain text. This profile reads text exports, not binary or compressed files.")
    try:
        return bytes(data).decode("utf-8-sig")
    except UnicodeDecodeError:
        raise ProfileError(f"{name} is not UTF-8 text. Export it as UTF-8 and choose it again.") from None


def _issue(out, message, file=None, row=None, field=None, level="error", reason=None):
    out.append(OrderedDict([("level", level), ("file", file), ("row", row), ("field", field),
                            ("message", message), ("reason", reason)]))


def _missing(value):
    return value is None or (isinstance(value, str) and value.strip() in MISSING)


def _decimal(value):
    try:
        out = Decimal(str(value).strip())
    except (InvalidOperation, ValueError):
        return None
    return None if not out.is_finite() else out


# ----------------------------------------------------------------------------- reading the header
class _Disagree(Exception):
    """Two columns of one file report the same thing and do not agree on a row."""

    def __init__(self, field, readings):
        self.field = field
        self.readings = readings
        super().__init__(field)


def _header(name, line, vocabulary, delimiter="\t"):
    """Match a header against the declared vocabulary.

    Returns (chosen, unmapped, notes). `chosen` maps each recognized field to every column of this
    file that the vocabulary accepts for it, in the order the vocabulary declares them, each with its
    index and the spelling as written, so every value can name the column it came from. A spelling
    that is not in the vocabulary is left unmapped and reported; it is never guessed at.

    One file can carry several accepted spellings for one field. The report pVACtools 7.1.7 ships
    writes both 'Median MT IC50 Percentile' and 'Median MT Percentile', and in that file the
    documented spelling is empty in every row while the other carries the values. Helios therefore
    keeps all of them rather than picking one by name, and _cell() resolves a row across them.
    """
    headers = line.split(delimiter)
    if len(headers) != len(set(headers)):
        duplicates = sorted({h for h in headers if headers.count(h) > 1})
        raise ProfileError(f"{name} repeats the column {', '.join(duplicates[:4])}. "
                           f"Helios cannot tell which one a value belongs to.")
    index = {h: i for i, h in enumerate(headers)}
    chosen, notes = OrderedDict(), []
    for field, (spellings, source, _need) in vocabulary.items():
        found = [OrderedDict([("column", s), ("at", index[s]), ("known_from", source)])
                 for s in spellings if s in index]
        if not found:
            continue
        chosen[field] = found
        if len(found) > 1:
            notes.append(f"{name} carries {len(found)} columns this profile accepts for {field}: "
                         f"{', '.join(repr(c['column']) for c in found)}. Helios reads all of them, records "
                         f"which one each value came from, and refuses a row where two of them disagree.")
        elif found[0]["column"] != spellings[0]:
            notes.append(f"{name}: read {found[0]['column']!r} as {field}. The current documentation calls "
                         f"this column {spellings[0]!r}; both spellings ship with the tool, and Helios "
                         f"records the one your file uses.")
    taken = {c["column"] for columns in chosen.values() for c in columns}
    unmapped = [h for h in headers if h not in taken]
    return chosen, unmapped, notes


def _rows(name, text, chosen, delimiter="\t"):
    """Physical rows, in order, as lists of cells. The row number is the line in the file."""
    lines = text.splitlines()
    width = len(lines[0].split(delimiter)) if lines else 0
    for n, line in enumerate(lines[1:], start=2):
        if n - 1 > MAX_ROWS:
            raise ProfileError(f"{name} holds more than {MAX_ROWS:,} rows, which this profile does not read.")
        if not line.strip():
            continue
        cells = line.split(delimiter)
        yield n, cells, len(cells) == width


def _cell(cells, chosen, field):
    """One field of one row, with the column it was actually read from.

    Where a file carries several accepted spellings for the field, a value present in exactly one of
    them is that row's reading and names its own column. Values that agree are one reading. Values
    that disagree are not resolved: the row is refused, naming both columns.
    """
    columns = chosen.get(field)
    if not columns:
        return None, None
    readings = [(cells[c["at"]].strip(), c["column"]) for c in columns if c["at"] < len(cells)]
    if not readings:
        return None, columns[0]["column"]
    present = [(v, col) for v, col in readings if not _missing(v)]
    if not present:
        return readings[0][0], readings[0][1]
    if len({v for v, _ in present}) > 1:
        raise _Disagree(field, present)
    return present[0]


def _resolve(cells, chosen):
    """Every recognized field of one row, resolved across the columns that name it."""
    return {field: _cell(cells, chosen, field) for field in chosen}


def _disagreement(clash):
    return (f"This file has more than one column for {clash.field.replace('_', ' ')}, and on this row they "
            f"do not agree: " + "; ".join(f"{col} says {value!r}" for value, col in clash.readings)
            + ". Helios does not choose between two columns of one file.")


# ------------------------------------------------------------------------------- the file manifest
MANIFEST_FIELDS = ("patient", "specimen", "tumor_dna", "normal_dna", "normal_source", "tumor_rna",
                   "primary_site", "biopsy_site", "time_point", "diagnosis", "context_source",
                   "build", "hla", "predictor", "predictor_version", "binding_units", "data_origin",
                   "confirmed")
NORMAL_SOURCES = OrderedDict([
    ("blood_cell_dna", "Blood cell DNA"),
    ("matched_normal_tissue_dna", "Matched normal tissue DNA"),
])
UNKNOWN = "unknown"


def read_manifest(payload):
    """The reviewed manifest. Unknown is a valid answer for the clinical context fields.

    Nothing here is inferred from a sequence. A site, a diagnosis or a time point is only ever the
    label the researcher reported, carried through as reported.
    """
    if isinstance(payload, (bytes, bytearray)):
        try:
            payload = json.loads(_text("case.json", payload))
        except ValueError:
            raise ProfileError("case.json is not valid JSON. Build the manifest in the workspace "
                               "instead of writing it by hand.") from None
    if not isinstance(payload, dict):
        raise ProfileError("The case manifest must be a single object.")
    unknown_keys = sorted(set(payload) - set(MANIFEST_FIELDS) - {"schema", "sha256", "synthetic"})
    if unknown_keys:
        raise ProfileError(f"The case manifest holds fields this profile does not read: "
                           f"{', '.join(unknown_keys[:6])}.")
    out = OrderedDict()
    for key in ("patient", "specimen", "tumor_dna", "normal_dna", "tumor_rna"):
        value = payload.get(key)
        if not isinstance(value, str) or not CODE.fullmatch(value.strip()):
            raise ProfileError(f"The manifest needs a short code for {key.replace('_', ' ')}. "
                               f"Codes hold no names or record numbers.")
        out[key] = value.strip()
    samples = [out["tumor_dna"], out["normal_dna"], out["tumor_rna"]]
    if len(set(samples)) != 3:
        raise ProfileError("Tumor DNA, matched-normal DNA and tumor RNA must be three different sample codes. "
                           "Helios will not guess which sample a measurement belongs to.")
    source = payload.get("normal_source")
    if source not in NORMAL_SOURCES:
        raise ProfileError("Say where the matched-normal DNA came from: blood cell DNA, or matched normal "
                           "tissue DNA. This profile needs a matched normal.")
    out["normal_source"] = source
    for key in ("primary_site", "biopsy_site", "time_point", "diagnosis", "context_source"):
        value = payload.get(key)
        if value is None or (isinstance(value, str) and value.strip().lower() in ("", UNKNOWN)):
            out[key] = None                   # Unknown is valid and stays unknown.
            continue
        if not isinstance(value, str) or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9 ,.\-/()+]{0,79}", value.strip()):
            raise ProfileError(f"{key.replace('_', ' ').capitalize()} must be a short reported label, or unknown.")
        out[key] = value.strip()
    build = payload.get("build")
    if build not in BUILDS:
        raise ProfileError(f"Confirm the reference build. This profile reads {', '.join(BUILDS)}.")
    out["build"] = build
    hla = payload.get("hla")
    if (not isinstance(hla, list) or not 1 <= len(hla) <= 6
            or not all(isinstance(a, str) and HLA_CLASS_I.fullmatch(a) for a in hla) or len(set(hla)) != len(hla)):
        raise ProfileError("List the confirmed class I HLA alleles, as two-field HLA-A, HLA-B or HLA-C labels. "
                           "This profile reads class I only.")
    out["hla"] = list(hla)
    for key in ("predictor", "predictor_version"):
        value = payload.get(key)
        if not isinstance(value, str) or not CODE.fullmatch(value.strip()):
            raise ProfileError("Record which predictor produced the candidate report, and its version, "
                               "as it appears in your own run record.")
        out[key] = value.strip()
    units = payload.get("binding_units")
    if not isinstance(units, str) or not units.strip():
        raise ProfileError("Confirm the unit of the predicted affinity column. The predictor's own "
                           "documentation does not state it, so Helios records the unit you confirm and "
                           "never converts a value.")
    out["binding_units"] = units.strip()
    if payload.get("confirmed") is not True:
        raise ProfileError("Confirm the sample roles, the codes, the build, the allele list and the units "
                           "before a case is opened.")
    out["confirmed"] = True
    # Where these records came from is the researcher's declaration, exactly as everywhere else in
    # Helios. A code is never evidence of it.
    origin = payload.get("data_origin", "synthetic" if payload.get("synthetic") is True else None)
    if origin not in ("research", "synthetic"):
        raise ProfileError("Say whether these are your own research records or synthetic example data.")
    out["data_origin"] = origin
    return out


# ------------------------------------------------------------------------------- the paired somatic VCF
def read_vcf(text, manifest, issues):
    """PASS, biallelic, single-base substitutions, with the tumor and normal read counts.

    Returns (variants, summary). Each variant key is (chromosome as written, 1-based position,
    reference, alternate). Rows outside the profile are refused individually, with the reason, and
    counted. The chromosome label is never rewritten.
    """
    lines = text.splitlines()
    if not lines or not lines[0].startswith("##fileformat=VCF"):
        raise ProfileError("This is not a VCF. The first line of a VCF names its format version.")
    version = lines[0].split("=", 1)[1].strip()
    if version not in ("VCFv4.1", "VCFv4.2", "VCFv4.3"):
        raise ProfileError(f"This profile reads VCF 4.1, 4.2 and 4.3. This file says {version}.")
    samples, references, naming = None, [], set()
    variants, refused = OrderedDict(), OrderedDict()
    counted = 0

    def refuse(row, reason, detail):
        refused.setdefault(reason, []).append(row)
        if len(refused[reason]) <= 3:
            _issue(issues, detail, file="the somatic VCF", row=row, level="warning", reason=reason)

    for n, line in enumerate(lines, start=1):
        if line.startswith("##"):
            if samples is not None:
                raise ProfileError(f"The somatic VCF has a metadata line at row {n}, after the sample header.")
            if line.startswith("##reference="):
                references.append(line.split("=", 1)[1].strip())
            continue
        if line.startswith("#CHROM"):
            fields = line.split("\t")
            if fields[:8] != ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"]:
                raise ProfileError("The somatic VCF header does not have the standard eight columns.")
            if len(fields) < 10 or fields[8] != "FORMAT":
                raise ProfileError("This profile needs a VCF with genotype columns: a FORMAT column "
                                   "followed by the tumor and matched-normal samples.")
            samples = fields[9:]
            wanted = {manifest["tumor_dna"], manifest["normal_dna"]}
            if set(samples) != wanted:
                raise ProfileError(
                    f"The somatic VCF carries the samples {', '.join(samples) or 'none'}, but the manifest "
                    f"names {manifest['tumor_dna']} as tumor DNA and {manifest['normal_dna']} as matched-normal "
                    f"DNA. Helios does not decide which column is which; correct the manifest or the file.")
            continue
        if not line.strip():
            continue
        if samples is None:
            raise ProfileError(f"The somatic VCF has a data row at line {n} before its #CHROM header.")
        counted += 1
        fields = line.split("\t")
        if len(fields) != 9 + len(samples):
            refuse(n, "malformed row", "This row does not have one value per column.")
            continue
        chrom, pos_text, _id, ref, alt, _qual, filt, _info, fmt = fields[:9]
        if not CHROM.fullmatch(chrom):
            refuse(n, "unsupported chromosome", f"Chromosome {chrom!r} is outside the autosomes, X, Y and MT.")
            continue
        naming.add("chr-prefixed" if chrom.lower().startswith("chr") else "plain")
        if not re.fullmatch(r"[0-9]{1,10}", pos_text) or int(pos_text) < 1:
            refuse(n, "unsupported coordinate", "The position is not a whole number of at least one.")
            continue
        if "," in alt:
            refuse(n, "multi-allelic row",
                   f"This row reports more than one alternate allele ({alt}). Split multi-allelic rows "
                   f"upstream; Helios will not choose one for you.")
            continue
        if not (BASE.fullmatch(ref) and BASE.fullmatch(alt)) or ref == alt:
            refuse(n, "not a single-base substitution",
                   f"{ref}>{alt} is not one reference base replaced by one different base. This profile "
                   f"supports single-base substitutions only.")
            continue
        if filt != "PASS":
            refuse(n, "not PASS", f"The FILTER column says {filt!r}. This profile reads PASS rows only.")
            continue
        keys = fmt.split(":")
        if "AD" not in keys or len(keys) != len(set(keys)):
            refuse(n, "no allele depths", "This row has no AD field, so tumor and normal read counts "
                                          "cannot be read from it.")
            continue
        depths, bad = {}, False
        for sample, cell in zip(samples, fields[9:]):
            values = cell.split(":")
            if len(values) != len(keys):
                bad = True
                break
            allele_depth = values[keys.index("AD")].split(",")
            if len(allele_depth) != 2 or not all(re.fullmatch(r"[0-9]{1,10}", a) for a in allele_depth):
                bad = True
                break
            depths[sample] = [int(a) for a in allele_depth]
        if bad:
            refuse(n, "unreadable allele depths", "The reference and alternate read counts could not be read.")
            continue
        key = (chrom, int(pos_text), ref, alt)
        if key in variants:
            prior = variants[key]
            old_counts = [prior[f"{sample}_dna_{kind}_reads"]
                          for sample in ("tumor", "normal") for kind in ("ref", "alt")]
            new_counts = depths[manifest["tumor_dna"]] + depths[manifest["normal_dna"]]
            if old_counts != new_counts:
                raise ProfileError(
                    f"Conflicting allele depths for one variant in VCF rows {prior['row']} and {n}. "
                    f"Tumor and matched-normal counts (ref, alt) are {old_counts[:2]}, {old_counts[2:]} "
                    f"and {new_counts[:2]}, {new_counts[2:]}. Resolve the source rows before importing.")
            refuse(n, "duplicate variant", f"{chrom}:{pos_text} {ref}>{alt} appears more than once. "
                                           f"Helios does not merge duplicate rows.")
            continue
        variants[key] = OrderedDict([
            ("row", n), ("chromosome", chrom), ("position", int(pos_text)),
            ("reference", ref), ("alternate", alt),
            ("tumor_dna_ref_reads", depths[manifest["tumor_dna"]][0]),
            ("tumor_dna_alt_reads", depths[manifest["tumor_dna"]][1]),
            ("normal_dna_ref_reads", depths[manifest["normal_dna"]][0]),
            ("normal_dna_alt_reads", depths[manifest["normal_dna"]][1]),
        ])
    if samples is None:
        raise ProfileError("The somatic VCF has no #CHROM header, so its sample columns are unknown.")
    declared = manifest["build"]
    for reference in references:
        named = next((b for b in BUILDS if b.lower() in reference.lower()), None)
        if named and named != declared and frozenset((named, declared)) not in SAME_ASSEMBLY:
            raise ProfileError(
                f"The somatic VCF says its reference is {reference!r}, which names {named}, but the manifest "
                f"confirms {declared}. Coordinates from two builds are not comparable, and Helios will not "
                f"translate them. Correct whichever is wrong.")
    if len(naming) > 1:
        raise ProfileError("The somatic VCF uses both chr-prefixed and plain chromosome names. "
                           "Helios does not rewrite chromosome names; make the file consistent upstream.")
    summary = OrderedDict([
        ("rows", counted), ("accepted", len(variants)),
        ("refused", OrderedDict((reason, len(rows)) for reason, rows in refused.items())),
        ("refused_rows", OrderedDict((reason, rows[:50]) for reason, rows in refused.items())),
        ("samples", OrderedDict([("tumor_dna", manifest["tumor_dna"]), ("normal_dna", manifest["normal_dna"])])),
        ("reference_lines", references),
        ("chromosome_naming", next(iter(naming), None)),
    ])
    return variants, summary


# --------------------------------------------------------------------------- the tumor RNA table
def read_expression(text, manifest, issues):
    """Gene-level tumor RNA, with the unit as the file wrote it. No threshold is applied here."""
    lines = text.splitlines()
    if not lines:
        raise ProfileError("The tumor RNA table is empty.")
    delimiter = "\t" if lines[0].count("\t") > lines[0].count(",") else ","
    chosen, unmapped, notes = _header("the tumor RNA table", lines[0], RNA_COLUMNS, delimiter)
    for note in notes:
        _issue(issues, note, file="the tumor RNA table", level="note")
    for field, (spellings, _src, need) in RNA_COLUMNS.items():
        if need and field not in chosen:
            raise ProfileError(f"The tumor RNA table needs a {spellings[0]!r} column. Helios will not guess "
                               f"which column holds the {field.replace('_', ' ')}.")
    genes, refused, units_seen, counted = OrderedDict(), OrderedDict(), OrderedDict(), 0

    def refuse(row, reason, detail):
        refused.setdefault(reason, []).append(row)
        if len(refused[reason]) <= 3:
            _issue(issues, detail, file="the tumor RNA table", row=row, level="warning", reason=reason)

    for n, cells, complete in _rows("the tumor RNA table", text, chosen, delimiter):
        counted += 1
        if not complete:
            refuse(n, "malformed row", "This row does not have one value per column.")
            continue
        try:
            resolved = _resolve(cells, chosen)
        except _Disagree as clash:
            refuse(n, "two columns disagree", _disagreement(clash))
            continue
        gene_id, gene_column = resolved["gene_id"]
        if not gene_id or not CODE.fullmatch(gene_id):
            refuse(n, "unreadable gene identifier", "This row has no usable gene identifier.")
            continue
        for key in ("patient", "specimen"):
            value, _col = resolved.get(key, (None, None))
            if value and value != manifest[key]:
                raise ProfileError(
                    f"Row {n} of the tumor RNA table is labelled {key} {value!r}, but this case is "
                    f"{manifest[key]!r}. Records of two specimens are not read into one case.")
        unit, unit_column = resolved["units"]
        if _missing(unit):
            refuse(n, "no unit", "This row gives no unit for its expression value. A number with no unit "
                                 "is not a measurement.")
            continue
        units_seen[unit] = units_seen.get(unit, 0) + 1
        raw, value_column = resolved["expression"]
        value = None if _missing(raw) else _decimal(raw)
        if not _missing(raw) and (value is None or value < 0):
            refuse(n, "unreadable expression value", f"{raw!r} is not a non-negative number.")
            continue
        call_raw, call_column = resolved.get("call", (None, None))
        call = None
        if not _missing(call_raw):
            lowered = call_raw.strip().lower()
            if lowered in ("yes", "true", "expressed", "positive"):
                call = "yes"
            elif lowered in ("no", "false", "not_expressed", "negative"):
                call = "no"
            else:
                refuse(n, "unreadable gene call", f"{call_raw!r} is not a yes or no call. A value Helios "
                                                  f"cannot read is left unknown, never read as negative.")
                continue
        if gene_id in genes:
            prior = genes[gene_id]
            old_value = _decimal(prior["expression"]) if prior["expression"] is not None else None
            if (old_value, prior["units"], prior["call"]) != (value, unit, call):
                raise ProfileError(
                    f"Conflicting gene expression in tumor RNA rows {prior['row']} and {n}. "
                    f"Expression, units and call are {old_value}, {prior['units']}, {prior['call']} "
                    f"and {value}, {unit}, {call}. Resolve the source rows before importing.")
            refuse(n, "duplicate gene", f"{gene_id} appears more than once. Helios does not combine "
                                        f"two expression values for one gene.")
            continue
        genes[gene_id] = OrderedDict([
            ("row", n), ("gene_id", gene_id), ("gene_id_column", gene_column),
            ("expression", None if value is None else str(value)), ("expression_column", value_column),
            ("units", unit), ("units_column", unit_column),
            ("call", call), ("call_column", call_column if call is not None else None),
        ])
    if len(units_seen) > 1:
        raise ProfileError(f"The tumor RNA table mixes the units {', '.join(sorted(units_seen))}. "
                           f"Helios does not rescale one unit into another; export one unit per table.")
    unit = next(iter(units_seen), None)
    if unit and unit not in KNOWN_UNITS:
        _issue(issues, f"The tumor RNA table reports {unit!r}. Helios records that unit as written and "
                       f"compares nothing across units; it does not know how to interpret it.",
               file="the tumor RNA table", level="note")
    summary = OrderedDict([
        ("rows", counted), ("accepted", len(genes)),
        ("refused", OrderedDict((reason, len(rows)) for reason, rows in refused.items())),
        ("refused_rows", OrderedDict((reason, rows[:50]) for reason, rows in refused.items())),
        ("units", unit), ("unmapped_columns", unmapped),
        ("with_value", sum(1 for g in genes.values() if g["expression"] is not None)),
        ("with_call", sum(1 for g in genes.values() if g["call"] is not None)),
    ])
    return genes, summary


# ------------------------------------------------------------------- the candidate predictions report
def read_epitopes(text, manifest, variants, genes, issues):
    """One candidate per accepted row, joined to its VCF variant and its gene's RNA.

    An ambiguous join stops the import: a transcript that names two genes, a gene identifier under
    two names, or one variant reported with two different RNA measurements.
    """
    lines = text.splitlines()
    if not lines:
        raise ProfileError("The candidate predictions report is empty.")
    chosen, unmapped, notes = _header("the candidate report", lines[0], COLUMNS)
    for note in notes:
        _issue(issues, note, file="the candidate report", level="note")
    absent = [COLUMNS[f][0][0] for f in REQUIRED_COLUMNS if f not in chosen]
    if absent:
        raise ProfileError(
            f"The candidate report has no {', '.join(absent[:6])} column. This profile reads a pVACseq "
            f"all_epitopes.tsv; a report from another tool, or a filtered or aggregated report, has "
            f"different columns and is not read here.")
    rows, refused, counted = [], OrderedDict(), 0
    seen_ids, gene_names, transcript_gene, rna_by_variant = {}, {}, {}, {}
    alleles_used, matched_variants, matched_genes, naming = set(), set(), set(), set()

    def refuse(row, reason, detail):
        refused.setdefault(reason, []).append(row)
        if len(refused[reason]) <= 3:
            _issue(issues, detail, file="the candidate report", row=row, level="warning", reason=reason)

    for n, cells, complete in _rows("the candidate report", text, chosen):
        counted += 1
        if not complete:
            refuse(n, "malformed row", "This row does not have one value per column.")
            continue
        if len(rows) >= MAX_CANDIDATES:
            raise ProfileError(f"The candidate report holds more than {MAX_CANDIDATES:,} usable rows, "
                               f"which this profile does not read. Nothing was imported.")
        try:
            resolved = _resolve(cells, chosen)
        except _Disagree as clash:
            refuse(n, "two columns disagree", _disagreement(clash))
            continue
        get = lambda field: resolved.get(field, (None, None))                            # noqa: E731
        chrom, chrom_col = get("chromosome")
        start_raw, start_col = get("start")
        stop_raw, stop_col = get("stop")
        ref, ref_col = get("reference")
        alt, alt_col = get("alternate")
        if not (chrom and CHROM.fullmatch(chrom)):
            refuse(n, "unsupported chromosome", f"Chromosome {chrom!r} is outside the autosomes, X, Y and MT.")
            continue
        naming.add("chr-prefixed" if chrom.lower().startswith("chr") else "plain")
        if not (re.fullmatch(r"[0-9]{1,10}", start_raw or "") and re.fullmatch(r"[0-9]{1,10}", stop_raw or "")):
            refuse(n, "unreadable coordinate", "Start and Stop must both be whole numbers.")
            continue
        start, stop = int(start_raw), int(stop_raw)
        # Documented as zero-based and half-open, and the report pVACtools ships writes
        # Stop == Start + 1 for a single-base substitution. Anything else is a different variant
        # class or a different coordinate system, and is refused rather than adjusted.
        if stop != start + 1:
            kind = (get("variant_type")[0] or "").strip() or "unstated"
            refuse(n, "unsupported variant class",
                   f"Start {start} and Stop {stop} do not describe one base in the zero-based, half-open "
                   f"coordinate system this report documents; the variant type is {kind}. This profile reads "
                   f"single-base substitutions only, and does not shift coordinates to make a row fit.")
            continue
        if not (BASE.fullmatch(ref or "") and BASE.fullmatch(alt or "")) or ref == alt:
            refuse(n, "not a single-base substitution",
                   f"{ref}>{alt} is not one reference base replaced by one different base.")
            continue
        key = (chrom, start + 1, ref, alt)
        if key not in variants:
            same_position = [k for k in variants if k[1] == start + 1 and (k[0], k[2], k[3]) != (chrom, ref, alt)]
            naming_clash = [k for k in variants if k[1] == start + 1
                            and k[0].lower().lstrip("chr") == chrom.lower().lstrip("chr") and k[0] != chrom]
            if naming_clash:
                raise ProfileError(
                    f"Row {n} of the candidate report names chromosome {chrom!r}, while the somatic VCF names "
                    f"the same chromosome {naming_clash[0][0]!r}. Helios does not rename chromosomes to make "
                    f"two files agree; export both with the same naming convention.")
            refuse(n, "no matching variant",
                   f"{chrom}:{start + 1} {ref}>{alt} is not a PASS row of the somatic VCF"
                   + (f"; the VCF reports {same_position[0][2]}>{same_position[0][3]} at that position."
                      if same_position else "."))
            continue
        gene_id, gene_id_col = get("gene_id")
        gene, gene_col = get("gene")
        transcript, transcript_col = get("transcript")
        if not all(v and CODE.fullmatch(v) for v in (gene_id, gene, transcript)):
            refuse(n, "unreadable gene or transcript", "The gene identifier, gene name or transcript is missing.")
            continue
        if gene_names.setdefault(gene_id, gene) != gene:
            raise ProfileError(
                f"Row {n}: the gene {gene_id} is called {gene!r} here and {gene_names[gene_id]!r} earlier in "
                f"the same report. Helios stops rather than choose a name for a gene.")
        if transcript_gene.setdefault(transcript, gene_id) != gene_id:
            raise ProfileError(
                f"Row {n}: the transcript {transcript} is assigned to {gene_id} here and to "
                f"{transcript_gene[transcript]} earlier in the same report. A transcript belonging to two "
                f"genes is an ambiguous join, so nothing was imported.")
        allele, allele_col = get("allele")
        if not (allele and HLA_CLASS_I.fullmatch(allele)):
            refuse(n, "unsupported allele",
                   f"{allele!r} is not a two-field class I HLA-A, HLA-B or HLA-C label. This profile reads "
                   f"the class I subset.")
            continue
        if allele not in manifest["hla"]:
            refuse(n, "allele not confirmed",
                   f"{allele} is not in the confirmed allele list for this case "
                   f"({', '.join(manifest['hla'])}). Helios does not add an allele to a case from a report.")
            continue
        alleles_used.add(allele)
        epitope, epitope_col = get("epitope")
        if not epitope or not re.fullmatch(r"[A-Za-z_0-9]{1,64}", epitope):
            refuse(n, "unreadable epitope field", "The mutant epitope column is empty or unreadable.")
            continue
        binding_raw, binding_col = get("binding")
        binding = None if _missing(binding_raw) else _decimal(binding_raw)
        if not _missing(binding_raw) and (binding is None or binding <= 0):
            refuse(n, "unreadable predicted affinity",
                   f"{binding_raw!r} is not a positive predicted affinity. Helios leaves it missing rather "
                   f"than treat an unreadable value as a measurement.")
            continue
        percentile_raw, percentile_col = get("binding_percentile")
        percentile = None if _missing(percentile_raw) else _decimal(percentile_raw)
        if not _missing(percentile_raw) and (percentile is None or not 0 <= percentile <= 100):
            refuse(n, "unreadable percentile", f"{percentile_raw!r} is not a percentile between 0 and 100.")
            continue
        depth_raw, depth_col = get("rna_depth")
        depth = None if _missing(depth_raw) else _decimal(depth_raw)
        if not _missing(depth_raw) and (
                depth is None or depth < 0 or depth != depth.to_integral_value()):
            refuse(n, "unreadable variant RNA depth", f"{depth_col} must be a non-negative integer.")
            continue
        vaf_raw, vaf_col = get("rna_vaf")
        vaf = None if _missing(vaf_raw) else _decimal(vaf_raw)
        if not _missing(vaf_raw) and vaf is None:
            refuse(n, "unreadable variant RNA fraction", f"{vaf_col} must be a finite fraction.")
            continue
        if vaf is not None and not (0 <= vaf <= 1):
            refuse(n, "variant RNA fraction out of range",
                   f"{vaf_raw!r} is not a fraction between 0 and 1. If your pipeline writes a percentage, "
                   f"export it as a fraction; Helios does not divide a value by 100 on its own.")
            continue
        if vaf is not None and (depth is None or depth <= 0):
            refuse(n, "fraction without depth",
                   "A variant-specific RNA fraction was reported with no positive RNA depth behind it.")
            continue
        expression = genes.get(gene_id)
        reported_raw, reported_col = get("reported_gene_expression")
        reported = None if _missing(reported_raw) else _decimal(reported_raw)
        if not _missing(reported_raw) and (reported is None or reported < 0):
            refuse(n, "unreadable reported gene expression",
                   f"{reported_col} must be a non-negative finite number.")
            continue
        first_row, old_depth, old_vaf = rna_by_variant.setdefault(key, (n, depth, vaf))
        if (old_depth, old_vaf) != (depth, vaf):
            raise ProfileError(
                f"Conflicting RNA depth and fraction in candidate report rows {first_row} and {n}. "
                f"Values are {old_depth}, {old_vaf} and {depth}, {vaf}. "
                f"Helios stops on an ambiguous join. Resolve the source rows before importing.")
        conflicts = []
        if reported is not None:
            if expression is None or expression["expression"] is None:
                conflicts.append(OrderedDict([
                    ("field", "gene expression"),
                    ("note", f"The candidate report gives {reported_raw} for {gene_id}, but the tumor RNA "
                             f"table has no value for that gene. Both are kept as reported."),
                    ("in_report", reported_raw), ("in_rna_table", None)]))
            elif Decimal(expression["expression"]) != reported:
                conflicts.append(OrderedDict([
                    ("field", "gene expression"),
                    ("note", f"The candidate report gives {reported_raw} for {gene_id} and the tumor RNA "
                             f"table gives {expression['expression']}. Helios shows both and changes neither."),
                    ("in_report", reported_raw), ("in_rna_table", expression["expression"])]))
        identity = [manifest["patient"], manifest["specimen"], manifest["build"],
                    chrom, start + 1, ref, alt, gene_id, transcript, allele, epitope]
        prefix = "SYN-" if manifest["data_origin"] == "synthetic" else "H-"
        candidate_id = prefix + digest(json.dumps(identity, sort_keys=True,
                                                  separators=(",", ":")).encode())[:16].upper()
        facts = (binding, percentile, reported, get("variant_type")[0], get("protein_change")[0])
        if candidate_id in seen_ids:
            first_row, prior = seen_ids[candidate_id]
            if prior != facts:
                fields = ("predicted affinity", "percentile", "reported gene expression",
                          "variant type", "protein change")
                differences = ", ".join(f"{name} ({old} vs {new})"
                                        for name, old, new in zip(fields, prior, facts) if old != new)
                raise ProfileError(
                    f"Conflicting duplicate candidate in report rows {first_row} and {n}. "
                    f"Check {differences}. Resolve the source rows before importing.")
            refuse(n, "repeated candidate",
                   "This variant, transcript, allele and epitope have already been read from this report.")
            continue
        seen_ids[candidate_id] = (n, facts)
        matched_variants.add(key)
        if expression is not None:
            matched_genes.add(gene_id)
        variant = variants[key]
        rows.append(OrderedDict([
            ("candidate_id", candidate_id), ("row", n),
            ("chromosome", chrom), ("position", start + 1), ("reference", ref), ("alternate", alt),
            ("gene_id", gene_id), ("gene", gene), ("transcript", transcript), ("allele", allele),
            ("epitope_length", len(epitope)),
            ("variant_type", (get("variant_type")[0] or None)),
            ("protein_change", (get("protein_change")[0] or None)),
            # A predicted affinity and a percentile are two separate measurements with two separate
            # units. Neither is derived from the other anywhere in Helios.
            ("predicted_affinity", None if binding is None else str(binding)),
            ("predicted_affinity_units", None if binding is None else manifest["binding_units"]),
            ("predicted_percentile", None if percentile is None else str(percentile)),
            ("predicted_percentile_units", None if percentile is None else "percentile"),
            ("predictor", manifest["predictor"]), ("predictor_version", manifest["predictor_version"]),
            ("variant_rna_depth", None if depth is None else str(depth)),
            ("variant_rna_fraction", None if vaf is None else str(vaf)),
            ("gene_expression", None if expression is None else expression["expression"]),
            ("gene_expression_units", None if expression is None else expression["units"]),
            ("gene_expressed_call", None if expression is None else expression["call"]),
            ("tumor_dna_ref_reads", variant["tumor_dna_ref_reads"]),
            ("tumor_dna_alt_reads", variant["tumor_dna_alt_reads"]),
            ("normal_dna_ref_reads", variant["normal_dna_ref_reads"]),
            ("normal_dna_alt_reads", variant["normal_dna_alt_reads"]),
            ("conflicts", conflicts),
            ("sources", OrderedDict([
                ("variant", OrderedDict([("file", VCF), ("row", variant["row"]),
                                         ("columns", "CHROM, POS, REF, ALT, FORMAT/AD")])),
                ("candidate", OrderedDict([
                    ("file", EPITOPES), ("row", n),
                    ("columns", OrderedDict([(k, v) for k, v in (
                        ("chromosome", chrom_col), ("start", start_col), ("stop", stop_col),
                        ("reference", ref_col), ("alternate", alt_col), ("gene_id", gene_id_col),
                        ("gene", gene_col), ("transcript", transcript_col), ("allele", allele_col),
                        ("epitope", epitope_col), ("predicted_affinity", binding_col),
                        ("predicted_percentile", percentile_col), ("variant_rna_depth", depth_col),
                        ("variant_rna_fraction", vaf_col),
                        ("reported_gene_expression", reported_col if reported is not None else None),
                    ) if v])),
                ])),
                ("expression", None if expression is None else OrderedDict([
                    ("file", RNA), ("row", expression["row"]),
                    ("columns", OrderedDict([("gene_id", expression["gene_id_column"]),
                                             ("expression", expression["expression_column"]),
                                             ("units", expression["units_column"]),
                                             ("call", expression["call_column"])])),
                ])),
            ])),
        ]))
    if len(naming) > 1:
        raise ProfileError("The candidate report uses both chr-prefixed and plain chromosome names. "
                           "Helios does not rewrite chromosome names.")
    summary = OrderedDict([
        ("present", True),
        ("rows", counted), ("accepted", len(rows)),
        ("refused", OrderedDict((reason, len(r)) for reason, r in refused.items())),
        ("refused_rows", OrderedDict((reason, r[:50]) for reason, r in refused.items())),
        ("unmapped_columns", unmapped),
        ("columns_read", OrderedDict((f, [c["column"] for c in columns]) for f, columns in chosen.items())),
        ("alleles_in_report", sorted(alleles_used)),
        ("alleles_confirmed", list(manifest["hla"])),
        ("alleles_unused", [a for a in manifest["hla"] if a not in alleles_used]),
        ("chromosome_naming", next(iter(naming), None)),
    ])
    return rows, summary, matched_variants, matched_genes


def _no_epitope_report(manifest):
    """The candidate-report summary when no such report was chosen.

    It has the same shape as a report that was read, with zeroes where the counts would be, so a
    reader of the ledger never has to guess whether a figure is missing or absent. `present` is the
    field that says which it is.
    """
    return OrderedDict([
        ("present", False),
        ("rows", 0), ("accepted", 0),
        ("refused", OrderedDict()), ("refused_rows", OrderedDict()),
        ("unmapped_columns", []), ("columns_read", OrderedDict()),
        ("alleles_in_report", []),
        ("alleles_confirmed", list(manifest["hla"])),
        ("alleles_unused", list(manifest["hla"])),
        ("chromosome_naming", None),
        ("needed_export", "a pVACseq all_epitopes.tsv for this specimen, run on these variants with "
                          "the confirmed class I alleles"),
    ])


# ------------------------------------------------------------------------------------ recognition
def recognize(files):
    """What each dropped file looks like, from its header and structure, and why.

    This proposes; the researcher confirms. A file Helios does not recognize is explained in terms of
    what this profile needs, never silently ignored.
    """
    out = []
    for name, data in files:
        # The digest is computed here, from the bytes, so the review step can show it before anything
        # is opened and nobody has to type or paste one.
        row = OrderedDict([("name", name), ("bytes", len(data or b"")),
                           ("sha256", digest(data or b"")), ("role", None),
                           ("because", None), ("explanation", None)])
        try:
            text = _text(name, data)
        except ProfileError as problem:
            row["explanation"] = str(problem)
            out.append(row)
            continue
        head = text.lstrip()[:4096]
        first = text.splitlines()[0] if text.splitlines() else ""
        if head.startswith("{"):
            row.update(role=MANIFEST, because="the file holds one JSON object")
        elif first.startswith("##fileformat=VCF"):
            row.update(role=VCF, because=f"the first line declares {first.split('=', 1)[1].strip()}")
        elif "\t" in first and all(c in first.split("\t") for c in ("Chromosome", "HLA Allele", "MT Epitope Seq")):
            row.update(role=EPITOPES, because="the header carries the pVACseq epitope columns")
        elif re.search(r"(?i)(^|[,\t])(gene_id|tumor_expression|tpm|units)([,\t]|$)", first):
            row.update(role=RNA, because="the header names a gene identifier and an expression column")
        elif first.startswith("#CHROM"):
            row["explanation"] = ("This looks like a VCF body with no header lines. A VCF must begin with "
                                  "##fileformat so Helios can tell which version it is.")
        elif re.search(r"(?i)^>(.+)$", first):
            row["explanation"] = ("This is a sequence file (FASTA). Helios Studio does not read raw sequence. "
                                  "Processed somatic calls, a tumor RNA table and a candidate report are "
                                  "what this profile reads.")
        elif name.lower().endswith((".bam", ".cram", ".fastq", ".fq", ".gz", ".bz2", ".zip", ".xlsx", ".pdf")):
            row["explanation"] = (f"{name} is not plain text that this profile reads. Raw reads, alignments, "
                                  f"archives, spreadsheets and documents are all unsupported here.")
        else:
            row["explanation"] = ("Helios could not tell what this file is. This profile needs four files: a "
                                  "case manifest, a paired somatic VCF, a tumor RNA table with a unit column, "
                                  "and a pVACseq all_epitopes.tsv.")
        if row["role"]:
            row["explanation"] = f"Read as the {ROLE_TITLES[row['role']].lower()}, because {row['because']}."
        out.append(row)
    return out


# ------------------------------------------------------- what the files themselves already declare
# Each question the workspace asks, so the manifest is answered in the page and never typed as JSON.
# `from_files` names where a proposed answer came from; an empty proposal means the researcher
# supplies it. Nothing here is an answer: every one of them is confirmed before a case is opened.
QUESTIONS = OrderedDict([
    ("patient", ("Case code", "Your own short code for this donor. No names and no record numbers.")),
    ("specimen", ("Specimen code", "The biopsy these files were produced from.")),
    ("tumor_dna", ("Tumor DNA sample", "The sample column in the VCF that holds the tumor.")),
    ("normal_dna", ("Matched-normal DNA sample", "The other sample column in the VCF.")),
    ("normal_source", ("Matched normal came from", "Blood cell DNA, or matched normal tissue DNA.")),
    ("tumor_rna", ("Tumor RNA sample", "The sample code the RNA table was produced from.")),
    ("primary_site", ("Primary cancer site", "As reported in your own records. Unknown is a valid answer.")),
    ("biopsy_site", ("Biopsy site", "Where this specimen was taken. Unknown is a valid answer.")),
    ("time_point", ("Time point", "As your records label it. Unknown is a valid answer.")),
    ("diagnosis", ("Diagnosis", "As reported. Helios never derives one from a sequence.")),
    ("context_source", ("Source record", "The record these labels were read from.")),
    ("build", ("Reference build", "The build the coordinates in these files are on.")),
    ("hla", ("Confirmed class I alleles", "The alleles your HLA typing confirmed, two fields each.")),
    ("predictor", ("Predictor", "Which tool produced the candidate report.")),
    ("predictor_version", ("Predictor version", "Its version, as your run record gives it.")),
    ("binding_units", ("Unit of the predicted affinity",
                       "The predictor's documentation does not state it, so Helios records the unit you "
                       "confirm and never converts a value.")),
    ("data_origin", ("Where these records come from",
                     "Your own research records, or synthetic example data.")),
])


def _declares(role, data):
    """What one file says about itself. Read-only, and never treated as an answer."""
    found = OrderedDict()
    try:
        text = _text(ROLE_TITLES[role], data)
    except ProfileError:
        return found
    lines = text.splitlines()
    if role == VCF:
        for line in lines:
            if not line.startswith("#"):
                break
            if line.startswith("##reference="):
                reference = line.split("=", 1)[1].strip()
                named = next((b for b in BUILDS if b.lower() in reference.lower()), None)
                if named:
                    found["build"] = [named]
            if line.startswith("#CHROM"):
                columns = line.split("\t")
                if len(columns) > 9 and columns[8] == "FORMAT":
                    # Two sample columns, in the order the file writes them. Which is the tumor is
                    # the researcher's answer, not the column order's.
                    found["samples"] = columns[9:]
    elif role == RNA and lines:
        delimiter = "\t" if lines[0].count("\t") > lines[0].count(",") else ","
        try:
            chosen, _unmapped, _notes = _header(ROLE_TITLES[role], lines[0], RNA_COLUMNS, delimiter)
        except ProfileError:
            return found
        for field in ("patient", "specimen"):
            if field in chosen:
                at = chosen[field][0]["at"]
                seen = {row[at].strip() for _n, row, ok in _rows(ROLE_TITLES[role], text, chosen, delimiter)
                        if ok and at < len(row) and row[at].strip()}
                if len(seen) == 1:
                    found[field] = sorted(seen)
        if "units" in chosen:
            at = chosen["units"][0]["at"]
            found["expression_units"] = sorted({row[at].strip() for _n, row, ok
                                                in _rows(ROLE_TITLES[role], text, chosen, delimiter)
                                                if ok and at < len(row) and row[at].strip()})
    elif role == EPITOPES and lines:
        try:
            chosen, unmapped, notes = _header(ROLE_TITLES[role], lines[0], COLUMNS)
        except ProfileError:
            return found
        if "allele" in chosen:
            at = chosen["allele"][0]["at"]
            found["hla"] = sorted({row[at].strip() for _n, row, ok in _rows(ROLE_TITLES[role], text, chosen)
                                   if ok and at < len(row) and HLA_CLASS_I.fullmatch(row[at].strip())})
        found["columns_read"] = [c["column"] for columns in chosen.values() for c in columns]
        found["columns_not_read"] = unmapped
        found["notes"] = notes
    return found


def suggest(files):
    """The whole review step's data: a proposed role per file, and what the files declare.

    `files` is a list of (name, bytes). Every question is listed whether or not a file proposes an
    answer, because the researcher confirms all of them. Helios proposes; it never decides.
    """
    proposed = recognize(files)
    roles, declared = OrderedDict(), OrderedDict()
    for guess, (_name, data) in zip(proposed, files):
        if guess["role"] and guess["role"] not in roles:
            roles[guess["role"]] = guess["name"]
            declared[guess["role"]] = _declares(guess["role"], data)
    questions = []
    for field, (label, help_text) in QUESTIONS.items():
        proposal, where = [], None
        for role, found in declared.items():
            if field == "tumor_dna" or field == "normal_dna":
                values = found.get("samples") or []
            else:
                values = found.get(field) or []
            if values:
                proposal, where = list(values), ROLE_TITLES[role]
                break
        questions.append(OrderedDict([
            ("field", field), ("label", label), ("help", help_text),
            ("proposed", proposal), ("from_file", where),
            ("unknown_allowed", field in ("primary_site", "biopsy_site", "time_point", "diagnosis",
                                          "context_source")),
        ]))
    missing = [ROLE_TITLES[r] for r in ROLE_TITLES if r != MANIFEST and r not in roles]
    # A candidate review needs the predictor report. A variants-and-RNA review does not, and is what
    # a researcher who has not run a predictor yet can still open; it holds no candidates.
    reviewable = VCF in roles and RNA in roles
    return OrderedDict([
        ("profile", PROFILE),
        ("files", proposed),
        ("roles", roles),
        ("declares", declared),
        ("questions", questions),
        ("missing_roles", missing),
        ("ready", not missing),
        ("variants_and_rna_ready", reviewable and EPITOPES not in roles),
        ("review_kind", "candidates" if not missing else
                        ("variants_and_rna" if reviewable else None)),
    ])


# ------------------------------------------------------------------------------------- reconciling
def reconcile(files, manifest=None):
    """Read one case from the four files. Returns the records, the ledger and what was not read.

    `files` maps a role to the file's bytes, or is a list of (name, bytes) whose roles are proposed by
    recognize(). `manifest` overrides the manifest file, for a manifest the workspace just built.
    """
    if isinstance(files, (list, tuple)):
        proposed = recognize(files)
        by_role, names = {}, {}
        for guess, (name, data) in zip(proposed, files):
            if guess["role"] is None:
                raise ProfileError(guess["explanation"])
            if guess["role"] in by_role:
                raise ProfileError(f"Two files look like the {ROLE_TITLES[guess['role']].lower()} "
                                   f"({names[guess['role']]} and {name}). This profile reads one of each.")
            by_role[guess["role"]], names[guess["role"]] = data, name
        files = by_role
    else:
        files, names = dict(files), {}
    if manifest is not None:
        files = dict(files)
        files.pop(MANIFEST, None)
    # The predictor report is the one input a researcher may legitimately not have yet. Without it
    # there are no candidates, and none are invented: what can still be read — the variants, their
    # read counts and the tumour RNA — is read and reviewed, and the review names the exact export
    # that would turn it into a candidate review.
    needed = {VCF, RNA} | (set() if manifest is not None else {MANIFEST})
    absent = sorted(needed - set(files))
    if absent:
        raise ProfileError("This profile needs " + ", ".join(ROLE_TITLES[r].lower() for r in absent)
                           + ". Nothing was read.")
    extra = sorted(set(files) - needed - {EPITOPES})
    if extra:
        raise ProfileError(f"These files are not part of the profile: {', '.join(extra)}.")

    issues = []
    reviewed = read_manifest(files[MANIFEST] if manifest is None else manifest)
    fingerprints = OrderedDict((role, digest(bytes(files[role]))) for role in sorted(files))
    variants, vcf_summary = read_vcf(_text("the somatic VCF", files[VCF]), reviewed, issues)
    genes, rna_summary = read_expression(_text("the tumor RNA table", files[RNA]), reviewed, issues)
    if EPITOPES in files:
        rows, epitope_summary, matched_variants, matched_genes = read_epitopes(
            _text("the candidate report", files[EPITOPES]), reviewed, variants, genes, issues)
    else:
        rows, matched_variants, matched_genes = [], set(), set()
        epitope_summary = _no_epitope_report(reviewed)
        _issue(issues, "No candidate predictions report was chosen, so this case has no candidates and "
                       "none were invented. The variants and the tumour RNA below were read and can be "
                       "reviewed. To review candidates, add the pVACseq all_epitopes.tsv that was run on "
                       "this specimen's variants with the confirmed alleles.",
               file="the candidate report", level="warning", reason="no candidate report")

    if (vcf_summary["chromosome_naming"] and epitope_summary["chromosome_naming"]
            and vcf_summary["chromosome_naming"] != epitope_summary["chromosome_naming"]):
        raise ProfileError(
            f"The somatic VCF uses {vcf_summary['chromosome_naming']} chromosome names and the candidate "
            f"report uses {epitope_summary['chromosome_naming']} ones. Helios does not rename chromosomes to "
            f"join two files; export both with the same convention.")

    unlinked_variants = [variants[k]["row"] for k in variants if k not in matched_variants]
    unlinked_genes = [genes[g]["row"] for g in genes if g not in matched_genes]
    if not rows:
        _issue(issues, "No candidate rows in this report could be read into this case. The variants and the "
                       "tumor RNA below were still read, and the review shows which inputs are missing.",
               file="the candidate report", level="warning", reason="no candidates")

    counts = OrderedDict([
        ("variant_rows_read", vcf_summary["rows"]),
        ("variants_accepted", vcf_summary["accepted"]),
        ("variants_refused", sum(vcf_summary["refused"].values())),
        ("variants_with_no_candidate", len(unlinked_variants)),
        ("expression_rows_read", rna_summary["rows"]),
        ("genes_accepted", rna_summary["accepted"]),
        ("genes_refused", sum(rna_summary["refused"].values())),
        ("genes_with_no_candidate", len(unlinked_genes)),
        ("candidate_rows_read", epitope_summary["rows"]),
        ("candidates_accepted", epitope_summary["accepted"]),
        ("candidates_refused", sum(epitope_summary["refused"].values())),
        ("candidates_with_affinity", sum(1 for r in rows if r["predicted_affinity"] is not None)),
        ("candidates_with_percentile", sum(1 for r in rows if r["predicted_percentile"] is not None)),
        ("candidates_with_variant_rna", sum(1 for r in rows if r["variant_rna_fraction"] is not None)),
        ("candidates_with_gene_expression", sum(1 for r in rows if r["gene_expression"] is not None)),
        ("candidates_with_conflicts", sum(1 for r in rows if r["conflicts"])),
    ])
    return OrderedDict([
        ("profile", PROFILE),
        # Which rules read these files. Stored with the case so a revision opened earlier can be
        # told apart from one read under the current rules, without rewriting either.
        ("rules", RULES),
        # What this reconciliation can be reviewed as. A case of candidates, or — when no candidate
        # predictions exist — the variants and the tumour RNA on their own. The caller reads this
        # rather than inferring it from an empty candidate list.
        ("review_kind", "candidates" if rows else "variants_and_rna"),
        ("manifest", reviewed),
        ("file_sha256", fingerprints),
        ("file_names", OrderedDict((r, names[r]) for r in sorted(names)) if names else OrderedDict()),
        ("candidates", rows),
        ("variants", [variants[k] for k in variants]),
        ("genes", [genes[g] for g in genes]),
        ("unlinked_variant_rows", sorted(unlinked_variants)),
        ("unlinked_gene_rows", sorted(unlinked_genes)),
        ("counts", counts),
        ("inputs", OrderedDict([(VCF, vcf_summary), (RNA, rna_summary), (EPITOPES, epitope_summary)])),
        ("issues", issues[:MAX_ISSUES]),
        ("more_issues", max(0, len(issues) - MAX_ISSUES)),
    ])


# ------------------------------------------------------------- the view the existing Studio opens
STUDIO_COLUMNS = ("candidate_id", "patient", "specimen", "mhc_allele", "predicted_binding_nm",
                  "predicted_binding_predictor", "tumor_expression", "tumor_expression_units",
                  "gene_expressed", "hla_class")


def ambiguity_risk(ledger):
    """Whether a stored reconciliation was read by rules that could resolve a conflict by position.

    Reads the record as it was written; it never re-reads the files and never changes the revision.
    A revision read under the current rules is settled: a repeated key there means the rows agreed,
    because disagreeing rows would have stopped the import. A revision read under earlier rules kept
    the first row of a repeated key whatever the later rows said, so the repeats it recorded are
    reported as worth re-checking against the files, with the rows to look at.

    Reporting one is not a finding of error. The record cannot say which way a repeat went, which is
    the point: only the files can, and only a new revision can carry the answer.
    """
    rules = (ledger or {}).get("rules")
    settled = rules == RULES
    repeats = OrderedDict()
    for role, summary in ((ledger or {}).get("inputs") or {}).items():
        for reason, rows in (summary.get("refused_rows") or {}).items():
            if reason in REPEAT_REASONS and rows:
                repeats[f"{ROLE_TITLES.get(role, role)}: {reason}"] = list(rows)
    warning = None
    if not settled and repeats:
        warning = ("This case was read before Helios refused a repeated key whose facts disagree. Where "
                   "a key repeated, the first row was kept and the later ones were set aside, so a "
                   "disagreement between them would not have been reported. The rows below are the "
                   "repeats this record names. To settle them, open the same files again: a new "
                   "reviewed revision is created and this one is left as it is.")
    return OrderedDict([
        ("rules", rules), ("current_rules", RULES),
        ("read_under_current_rules", settled),
        ("repeated_keys", repeats),
        ("rows_to_check", sorted({n for rows in repeats.values() for n in rows})),
        ("warning", warning),
    ])


def studio_table(result):
    """The candidate rows in the field names the existing Studio importer already reads.

    This view is lossy on purpose: the per-variant RNA evidence, the read counts, the percentiles,
    the conflicts and every source reference stay in the ledger, which travels with the revision.
    `omitted` names exactly what this table cannot carry, so nothing is quietly dropped.
    """
    manifest, rows = result["manifest"], result["candidates"]
    nm = manifest["binding_units"].strip().lower() in ("nm", "nanomolar")
    out = [",".join(STUDIO_COLUMNS)]
    for row in rows:
        out.append(",".join([
            row["candidate_id"], manifest["patient"], manifest["specimen"], row["allele"],
            # The Studio column is named for nanomolar. A value in any other confirmed unit is left
            # out of it rather than written under the wrong unit.
            (row["predicted_affinity"] or "") if nm and row["predicted_affinity"] else "",
            f"{manifest['predictor']} {manifest['predictor_version']}" if row["predicted_affinity"] else "",
            row["gene_expression"] or "", row["gene_expression_units"] or "",
            row["gene_expressed_call"] or "", "I",
        ]))
    omitted = ["the per-variant RNA depth and fraction", "the tumor and matched-normal read counts",
               "the predicted percentile, which is not an affinity and has no column here",
               "the transcript and gene identifiers behind each candidate",
               "every file, row, column and unit reference", "the reported conflicts"]
    if not nm:
        omitted.insert(0, f"the predicted affinity, because this case reports {manifest['binding_units']} "
                          f"and this table's only affinity column is named for nanomolar")
    return OrderedDict([("text", "\r\n".join(out) + "\r\n"), ("rows", len(rows)), ("omitted", omitted)])

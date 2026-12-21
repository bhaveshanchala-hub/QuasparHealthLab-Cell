"""The processed-results input profile, checked against expectations the intake kit does not set.

Run it directly:

    python tests/test_processed_intake.py

Two sources of truth are used here and they are kept apart on purpose.

  * tests/fixtures/processed/ holds the labelled synthetic example: four invented files that Helios
    ships so a researcher can walk the whole path without any records of their own.
  * tests/external/pvactools-v7.1.7/Test.all_epitopes.tsv is a real report, redistributed under its
    own licence, that Helios did not write. It is the only check here on real header conventions,
    real coordinates and real variant classes. Its README records where it came from and what it
    does and does not establish.

Every expectation about refusal, counting and provenance is written from the build requirements, not
from the kit prototype's behaviour.
"""
import hashlib
import json
import os
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
import processed_intake as pi                                                         # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
EXAMPLE = os.path.join(HERE, "fixtures", "processed")
REFERENCE = os.path.join(HERE, "external", "pvactools-v7.1.7", "Test.all_epitopes.tsv")
REFERENCE_SHA256 = "10496ad9bf0edc43ce3cd9a25c5ef36a59c5c2c3e4bc457124a5e1dadd6d8882"

ROLE_FILES = {pi.MANIFEST: "case.json", pi.VCF: "paired.vcf",
              pi.RNA: "expression.csv", pi.EPITOPES: "results.all_epitopes.tsv"}


def shipped(role):
    with open(os.path.join(EXAMPLE, ROLE_FILES[role]), "rb") as handle:
        return handle.read()


def case(**edits):
    """The shipped example as a role -> bytes map, with any role replaced for one test."""
    files = {role: shipped(role) for role in ROLE_FILES}
    for role, data in edits.items():
        if data is None:
            files.pop(role, None)
        else:
            files[role] = data if isinstance(data, bytes) else data.encode()
    return files


def manifest(**edits):
    reviewed = json.loads(shipped(pi.MANIFEST).decode())
    reviewed.update(edits)
    return reviewed


def lines(role):
    return shipped(role).decode().splitlines()


def rebuild(role, body_lines, header=None):
    source = lines(role)
    return ("\n".join([header or source[0]] + list(body_lines)) + "\n").encode()


def read(files=None, **edits):
    return pi.reconcile(files if files is not None else case(**edits))


def refusal(test, files=None, **edits):
    with test.assertRaises(pi.ProfileError) as caught:
        read(files, **edits)
    return str(caught.exception)


def reasons(result, role=pi.EPITOPES):
    return result["inputs"][role]["refused"]


# --------------------------------------------------------------------------------------------
class TheShippedExample(unittest.TestCase):
    """The labelled synthetic example reconciles, and every input is counted."""

    def test_the_four_files_are_recognized_from_their_contents(self):
        proposed = pi.recognize([(ROLE_FILES[r], shipped(r)) for r in ROLE_FILES])
        self.assertEqual([p["role"] for p in proposed], list(ROLE_FILES))
        for row in proposed:
            self.assertTrue(row["because"], row["name"])
            self.assertIn("Read as", row["explanation"])

    def test_the_example_opens_as_one_reviewed_case(self):
        result = read()
        self.assertEqual(result["profile"], pi.PROFILE)
        self.assertEqual(result["manifest"]["patient"], "SYNTHETIC-017")
        self.assertEqual(result["manifest"]["data_origin"], "synthetic")
        self.assertEqual(len(result["candidates"]), 6)
        self.assertEqual(result["issues"], [])

    def test_every_input_row_is_accounted_for(self):
        counts = read()["counts"]
        self.assertEqual(counts["variant_rows_read"], 7)
        self.assertEqual(counts["variants_accepted"], 7)
        self.assertEqual(counts["variants_with_no_candidate"], 2)
        self.assertEqual(counts["expression_rows_read"], 4)
        self.assertEqual(counts["genes_accepted"], 4)
        self.assertEqual(counts["candidate_rows_read"], 6)
        self.assertEqual(counts["candidates_accepted"], 6)
        self.assertEqual(counts["candidates_refused"], 0)
        # Not every candidate carries every kind of evidence, and the counts say which.
        self.assertEqual(counts["candidates_with_affinity"], 5)
        self.assertEqual(counts["candidates_with_variant_rna"], 5)
        self.assertEqual(counts["candidates_with_gene_expression"], 6)
        self.assertEqual(counts["candidates_with_percentile"], 0)

    def test_unlinked_records_are_named_by_their_physical_row(self):
        result = read()
        self.assertEqual(result["unlinked_variant_rows"], [9, 12])
        self.assertEqual(result["unlinked_gene_rows"], [])

    def test_the_first_two_candidates_share_gene_expression_and_differ_in_variant_rna(self):
        """The question the example exists to answer."""
        first, second = read()["candidates"][:2]
        self.assertEqual(first["gene_id"], second["gene_id"])
        self.assertEqual((first["gene_expression"], first["gene_expression_units"]),
                         (second["gene_expression"], second["gene_expression_units"]))
        self.assertEqual((first["variant_rna_depth"], first["variant_rna_fraction"]), ("40", "0.25"))
        self.assertEqual((second["variant_rna_depth"], second["variant_rna_fraction"]), (None, None))
        # The two measurements come from different files, which is why they can differ.
        self.assertEqual(first["sources"]["expression"]["file"], pi.RNA)
        self.assertEqual(first["sources"]["candidate"]["file"], pi.EPITOPES)
        self.assertNotEqual(first["position"], second["position"])

    def test_one_variant_under_two_alleles_stays_two_candidates(self):
        same = [c for c in read()["candidates"] if c["position"] == 710001]
        self.assertEqual(len(same), 2)
        self.assertEqual({c["allele"] for c in same}, {"HLA-A*02:01", "HLA-B*07:02"})
        self.assertNotEqual(same[0]["candidate_id"], same[1]["candidate_id"])

    def test_consecutive_variants_in_one_gene_stay_separate(self):
        gene_one = [c for c in read()["candidates"] if c["gene"] == "GENE-01"]
        self.assertEqual(sorted({c["position"] for c in gene_one}), [710001, 710002])
        self.assertEqual({c["transcript"] for c in gene_one}, {"TX-01"})

    def test_candidate_identifiers_are_stable_across_runs(self):
        self.assertEqual([c["candidate_id"] for c in read()["candidates"]],
                         [c["candidate_id"] for c in read()["candidates"]])
        self.assertTrue(all(c["candidate_id"].startswith("SYN-") for c in read()["candidates"]))


# --------------------------------------------------------------------------------------------
class EveryValueNamesItsSource(unittest.TestCase):

    def test_each_candidate_names_the_file_row_and_column_of_every_value(self):
        candidate = read()["candidates"][0]
        sources = candidate["sources"]
        self.assertEqual(sorted(sources), ["candidate", "expression", "variant"])
        self.assertEqual(sources["variant"]["file"], pi.VCF)
        self.assertEqual(sources["variant"]["row"], 6)
        self.assertEqual(sources["candidate"]["row"], 2)
        self.assertEqual(sources["candidate"]["columns"]["predicted_affinity"], "Median MT IC50 Score")
        self.assertEqual(sources["expression"]["columns"]["units"], "units")

    def test_the_file_digests_are_recorded_for_every_input(self):
        files = case()
        result = read(files)
        for role, data in files.items():
            self.assertEqual(result["file_sha256"][role], hashlib.sha256(data).hexdigest())

    def test_editing_one_byte_of_a_file_changes_its_recorded_digest(self):
        before = read()["file_sha256"][pi.RNA]
        edited = shipped(pi.RNA).replace(b",42,", b",43,")
        self.assertNotEqual(edited, shipped(pi.RNA))
        after = read(case(rna_expression=edited))["file_sha256"][pi.RNA]
        self.assertNotEqual(before, after)

    def test_columns_the_profile_does_not_read_are_reported_not_dropped(self):
        header = lines(pi.EPITOPES)[0] + "\tCorresponding WT IC50 Score\tBest MT Percentile Method"
        padded = [row + "\tNA\tNA" for row in lines(pi.EPITOPES)[1:]]
        result = read(case(epitope_predictions=rebuild(pi.EPITOPES, padded, header)))
        self.assertEqual(result["inputs"][pi.EPITOPES]["unmapped_columns"],
                         ["Corresponding WT IC50 Score", "Best MT Percentile Method"])
        self.assertEqual(len(result["candidates"]), 6)


# --------------------------------------------------------------------------------------------
class RealHeaderConventions(unittest.TestCase):
    """Checks against the report pVACtools itself ships, not against the example kit."""

    @classmethod
    def setUpClass(cls):
        with open(REFERENCE, "rb") as handle:
            cls.raw = handle.read()
        cls.text = cls.raw.decode()
        cls.lines = cls.text.splitlines()
        cls.header = cls.lines[0].split("\t")
        cls.at = {name: i for i, name in enumerate(cls.header)}
        cls.rows = [line.split("\t") for line in cls.lines[1:]]

    def test_the_reference_export_is_the_version_it_claims_to_be(self):
        self.assertEqual(hashlib.sha256(self.raw).hexdigest(), REFERENCE_SHA256)
        self.assertEqual(len(self.rows), 842)

    def test_a_real_report_does_not_match_its_own_documentation(self):
        """The finding that made the declared vocabulary necessary."""
        self.assertIn("Tumor Depth", self.at)
        self.assertNotIn("Tumor DNA Depth", self.at)          # the spelling the 7.1.7 docs list
        self.assertIn("Median MT Percentile", self.at)
        self.assertIn("Median MT IC50 Percentile", self.at)

    def test_an_undocumented_spelling_is_read_and_the_substitution_is_recorded(self):
        chosen, _unmapped, notes = pi._header("report", self.lines[0], pi.COLUMNS, "\t")
        self.assertEqual([c["column"] for c in chosen["tumor_dna_depth"]], ["Tumor Depth"])
        note = next(n for n in notes if "tumor_dna_depth" in n)
        self.assertIn("'Tumor Depth'", note)
        self.assertIn("'Tumor DNA Depth'", note)

    def test_two_accepted_spellings_in_one_file_are_both_read(self):
        """Preferring one by name would have lost all 842 percentiles."""
        documented = [r[self.at["Median MT IC50 Percentile"]] for r in self.rows]
        other = [r[self.at["Median MT Percentile"]] for r in self.rows]
        self.assertEqual(set(documented), {"NA"})
        self.assertTrue(all(v not in ("NA", "") for v in other))
        chosen, _unmapped, notes = pi._header("report", self.lines[0], pi.COLUMNS, "\t")
        self.assertEqual([c["column"] for c in chosen["binding_percentile"]],
                         ["Median MT IC50 Percentile", "Median MT Percentile"])
        self.assertTrue(any("2 columns this profile accepts for binding_percentile" in n for n in notes))

    def test_start_and_stop_are_zero_based_and_half_open_for_the_class_we_read(self):
        by_kind = {}
        for row in self.rows:
            start, stop = int(row[self.at["Start"]]), int(row[self.at["Stop"]])
            by_kind.setdefault(row[self.at["Variant Type"]], set()).add(stop - start)
        self.assertEqual(by_kind["missense"], {1})
        self.assertEqual(by_kind["inframe_ins"], {0})
        self.assertEqual(by_kind["inframe_del"], {21})

    def test_chromosomes_in_a_real_report_carry_no_prefix(self):
        self.assertEqual(sorted({r[self.at["Chromosome"]] for r in self.rows}), ["2", "22", "4", "6"])

    def test_the_real_report_reconciles_and_refuses_exactly_the_classes_it_should(self):
        result = pi.reconcile(self.as_profile_files(), manifest=self.as_manifest())
        counts = result["counts"]
        self.assertEqual(counts["candidate_rows_read"], 842)
        self.assertEqual(counts["candidates_accepted"], 688)          # every missense row
        self.assertEqual(reasons(result), {"unsupported variant class": 74,   # 68 ins + 6 del
                                           "not a single-base substitution": 80})   # the FS rows
        self.assertEqual(counts["candidates_accepted"] + counts["candidates_refused"], 842)
        self.assertEqual(counts["candidates_with_percentile"], 688)

    def test_a_report_with_no_rna_evidence_at_all_still_opens(self):
        """Missing is missing: it is never read as a measurement and never read as a negative."""
        for column in ("Tumor RNA Depth", "Tumor RNA VAF", "Gene Expression"):
            self.assertEqual({r[self.at[column]] for r in self.rows}, {"NA"})
        result = pi.reconcile(self.as_profile_files(), manifest=self.as_manifest())
        self.assertEqual(result["counts"]["candidates_with_variant_rna"], 0)
        self.assertEqual(result["counts"]["candidates_with_gene_expression"], 0)
        self.assertEqual(result["counts"]["candidates_with_conflicts"], 0)
        self.assertTrue(all(c["variant_rna_fraction"] is None for c in result["candidates"]))
        self.assertTrue(all(c["gene_expressed_call"] is None for c in result["candidates"]))

    def test_real_transcript_versions_are_kept_exactly_as_written(self):
        result = pi.reconcile(self.as_profile_files(), manifest=self.as_manifest())
        written = {r[self.at["Transcript"]] for r in self.rows}
        for candidate in result["candidates"]:
            self.assertIn(candidate["transcript"], written)
            self.assertRegex(candidate["transcript"], r"^ENST[0-9]+\.[0-9]+$")

    # -- the supporting files this report does not ship with -----------------------------------
    def as_manifest(self):
        return {"patient": "REF-7177", "specimen": "BX-01", "tumor_dna": "TUMOR-1",
                "normal_dna": "NORMAL-1", "normal_source": "blood_cell_dna", "tumor_rna": "RNA-1",
                "primary_site": "unknown", "biopsy_site": "unknown", "time_point": "unknown",
                "diagnosis": "unknown", "context_source": "unknown", "build": "GRCh38",
                "hla": sorted({r[self.at["HLA Allele"]] for r in self.rows}),
                "predictor": "pVACseq", "predictor_version": "7.1.7", "binding_units": "nM",
                "data_origin": "synthetic", "confirmed": True}

    def as_profile_files(self):
        """A VCF holding the single-base variants this report itself names.

        The coordinates come from the report, so this is a check on reading real conventions, not an
        independent check of the join. The README beside the file says the same.
        """
        found = {}
        for row in self.rows:
            start, stop = int(row[self.at["Start"]]), int(row[self.at["Stop"]])
            ref, alt = row[self.at["Reference"]], row[self.at["Variant"]]
            if stop == start + 1 and pi.BASE.fullmatch(ref) and pi.BASE.fullmatch(alt):
                found[(row[self.at["Chromosome"]], start + 1, ref, alt)] = True
        body = ["\t".join([chrom, str(pos), ".", ref, alt, ".", "PASS", ".", "AD", "60,0", "40,20"])
                for chrom, pos, ref, alt in sorted(found, key=lambda k: (k[0], k[1]))]
        vcf = "\n".join(["##fileformat=VCFv4.2", "##reference=GRCh38",
                         '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">',
                         "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO",
                                    "FORMAT", "NORMAL-1", "TUMOR-1"])] + body) + "\n"
        rna = "patient,specimen,gene_id,tumor_expression,units,gene_expressed\n"
        return {pi.VCF: vcf.encode(), pi.RNA: rna.encode(), pi.EPITOPES: self.raw}


# --------------------------------------------------------------------------------------------
class RowsAreRefusedWithAReason(unittest.TestCase):
    """A row this profile cannot read is refused by itself, named, counted and explained."""

    def vcf_with(self, *extra):
        return rebuild(pi.VCF, lines(pi.VCF)[5:] + list(extra), None) if False else (
            ("\n".join(lines(pi.VCF) + list(extra)) + "\n").encode())

    def test_a_multi_allelic_row_is_refused_and_not_split(self):
        row = "7\t710010\t.\tC\tT,G\t.\tPASS\t.\tAD\t50,0\t30,16"
        result = read(case(somatic_vcf=self.vcf_with(row)))
        self.assertEqual(reasons(result, pi.VCF), {"multi-allelic row": 1})
        self.assertEqual(result["counts"]["variants_accepted"], 7)
        self.assertIn("will not choose one for you",
                      next(i["message"] for i in result["issues"] if i["reason"] == "multi-allelic row"))

    def test_an_insertion_or_deletion_row_is_refused(self):
        rows = ["7\t710011\t.\tC\tCT\t.\tPASS\t.\tAD\t50,0\t30,16",
                "7\t710012\t.\tCA\tC\t.\tPASS\t.\tAD\t50,0\t30,16"]
        result = read(case(somatic_vcf=self.vcf_with(*rows)))
        self.assertEqual(reasons(result, pi.VCF), {"not a single-base substitution": 2})

    def test_a_row_that_did_not_pass_is_refused(self):
        row = "7\t710013\t.\tC\tT\t.\tweak_evidence\t.\tAD\t50,0\t30,16"
        result = read(case(somatic_vcf=self.vcf_with(row)))
        self.assertEqual(reasons(result, pi.VCF), {"not PASS": 1})

    def test_a_duplicate_variant_row_is_refused_not_merged(self):
        result = read(case(somatic_vcf=self.vcf_with(lines(pi.VCF)[-1])))
        self.assertEqual(reasons(result, pi.VCF), {"duplicate variant": 1})
        self.assertEqual(result["counts"]["variants_accepted"], 7)
        self.assertEqual(result["counts"]["variant_rows_read"], 8)

    def test_a_chromosome_outside_the_supported_set_is_refused(self):
        row = "GL000220.1\t710014\t.\tC\tT\t.\tPASS\t.\tAD\t50,0\t30,16"
        result = read(case(somatic_vcf=self.vcf_with(row)))
        self.assertEqual(reasons(result, pi.VCF), {"unsupported chromosome": 1})

    def test_zero_alternate_reads_is_a_value_and_not_a_refusal(self):
        """A valid negative. Zero is a measurement; it is never read as missing."""
        row = "7\t710015\t.\tC\tT\t.\tPASS\t.\tAD\t50,0\t44,0"
        result = read(case(somatic_vcf=self.vcf_with(row)))
        self.assertEqual(reasons(result, pi.VCF), {})
        zero = next(v for v in result["variants"] if v["position"] == 710015)
        self.assertEqual((zero["tumor_dna_ref_reads"], zero["tumor_dna_alt_reads"]), (44, 0))

    def test_a_zero_expression_value_is_kept_and_an_empty_call_stays_unresolved(self):
        result = read()
        unresolved = next(g for g in result["genes"] if g["gene_id"] == "EG-05")
        self.assertIsNone(unresolved["call"])
        with_zero = read(case(rna_expression=rebuild(
            pi.RNA, ["SYNTHETIC-017,BX-02,EG-01,0,TPM,no"] + lines(pi.RNA)[2:])))
        first = next(g for g in with_zero["genes"] if g["gene_id"] == "EG-01")
        self.assertEqual((first["expression"], first["call"]), ("0", "no"))

    def test_a_candidate_row_whose_interval_is_not_one_base_is_refused(self):
        body = lines(pi.EPITOPES)[1:]
        body[0] = body[0].replace("\t710000\t710001\t", "\t710000\t710021\t", 1)
        result = read(case(epitope_predictions=rebuild(pi.EPITOPES, body)))
        self.assertEqual(reasons(result), {"unsupported variant class": 1})
        self.assertIn("does not shift coordinates",
                      next(i["message"] for i in result["issues"] if i["reason"] == "unsupported variant class"))

    def test_a_candidate_with_no_matching_variant_is_refused(self):
        body = lines(pi.EPITOPES)[1:]
        body[0] = body[0].replace("\t710000\t710001\t", "\t799000\t799001\t", 1)
        result = read(case(epitope_predictions=rebuild(pi.EPITOPES, body)))
        self.assertEqual(reasons(result), {"no matching variant": 1})

    def test_a_candidate_whose_bases_contradict_the_vcf_says_so(self):
        body = lines(pi.EPITOPES)[1:]
        body[0] = body[0].replace("\t710000\t710001\tC\tT\t", "\t710000\t710001\tC\tG\t", 1)
        result = read(case(epitope_predictions=rebuild(pi.EPITOPES, body)))
        message = next(i["message"] for i in result["issues"] if i["reason"] == "no matching variant")
        self.assertIn("the VCF reports C>T at that position", message)

    def test_an_allele_outside_the_confirmed_list_is_refused(self):
        body = [row.replace("HLA-A*02:01", "HLA-C*07:02") for row in lines(pi.EPITOPES)[1:]]
        result = read(case(epitope_predictions=rebuild(pi.EPITOPES, body)))
        self.assertEqual(reasons(result), {"allele not confirmed": 4})
        self.assertIn("does not add an allele to a case from a report",
                      next(i["message"] for i in result["issues"] if i["reason"] == "allele not confirmed"))

    def test_a_class_two_allele_is_refused_as_out_of_profile(self):
        body = [row.replace("HLA-A*02:01", "HLA-DRB1*15:01") for row in lines(pi.EPITOPES)[1:]]
        result = read(case(epitope_predictions=rebuild(pi.EPITOPES, body)))
        self.assertEqual(reasons(result), {"unsupported allele": 4})

    def test_a_variant_rna_fraction_above_one_is_refused_and_never_divided(self):
        body = lines(pi.EPITOPES)[1:]
        body[0] = body[0].replace("\t0.25", "\t25.0", 1)
        result = read(case(epitope_predictions=rebuild(pi.EPITOPES, body)))
        self.assertEqual(reasons(result), {"variant RNA fraction out of range": 1})
        self.assertIn("does not divide a value by 100",
                      next(i["message"] for i in result["issues"]
                           if i["reason"] == "variant RNA fraction out of range"))

    def test_a_fraction_with_no_depth_behind_it_is_refused(self):
        body = lines(pi.EPITOPES)[1:]
        body[0] = body[0].replace("\t40\t0.25", "\tNA\t0.25", 1)
        result = read(case(epitope_predictions=rebuild(pi.EPITOPES, body)))
        self.assertEqual(reasons(result), {"fraction without depth": 1})

    def test_an_unreadable_affinity_is_refused_not_guessed(self):
        body = lines(pi.EPITOPES)[1:]
        body[0] = body[0].replace("\t72\t", "\t<50\t", 1)
        result = read(case(epitope_predictions=rebuild(pi.EPITOPES, body)))
        self.assertEqual(reasons(result), {"unreadable predicted affinity": 1})

    def test_a_duplicate_gene_row_is_refused_not_combined(self):
        result = read(case(rna_expression=rebuild(pi.RNA, lines(pi.RNA)[1:] + [lines(pi.RNA)[1]])))
        self.assertEqual(reasons(result, pi.RNA), {"duplicate gene": 1})
        self.assertIn("does not combine",
                      next(i["message"] for i in result["issues"] if i["reason"] == "duplicate gene"))

    def test_an_expression_value_with_no_unit_is_refused(self):
        body = [lines(pi.RNA)[1].replace(",TPM,", ",,")] + lines(pi.RNA)[2:]
        result = read(case(rna_expression=rebuild(pi.RNA, body)))
        self.assertEqual(reasons(result, pi.RNA), {"no unit": 1})
        self.assertIn("A number with no unit is not a measurement",
                      next(i["message"] for i in result["issues"] if i["reason"] == "no unit"))

    def test_two_columns_of_one_file_that_disagree_refuse_the_row(self):
        header = lines(pi.EPITOPES)[0] + "\tMedian MT Percentile"
        body = [row + "\t5.0" for row in lines(pi.EPITOPES)[1:]]
        ok = read(case(epitope_predictions=rebuild(pi.EPITOPES, body, header)))
        self.assertEqual(ok["counts"]["candidates_with_percentile"], 6)
        header = header + "\tMedian MT IC50 Percentile"
        clash = [row + "\t91.0" for row in body]
        result = read(case(epitope_predictions=rebuild(pi.EPITOPES, clash, header)))
        self.assertEqual(reasons(result), {"two columns disagree": 6})
        self.assertIn("does not choose between two columns",
                      next(i["message"] for i in result["issues"] if i["reason"] == "two columns disagree"))


# --------------------------------------------------------------------------------------------
class NothingIsReadOnAnAmbiguousJoin(unittest.TestCase):
    """Where two readings cannot both be true, the whole import stops. No partial case is written."""

    def test_a_build_the_manifest_does_not_confirm_stops_the_import(self):
        edited = shipped(pi.VCF).replace(b"##reference=GRCh38", b"##reference=GRCh37")
        message = refusal(self, case(somatic_vcf=edited))
        self.assertIn("GRCh37", message)
        self.assertIn("will not translate them", message)

    def test_an_equivalent_assembly_name_is_not_treated_as_a_mismatch(self):
        edited = shipped(pi.VCF).replace(b"##reference=GRCh38", b"##reference=/refs/hg38.fa")
        self.assertEqual(len(read(case(somatic_vcf=edited))["candidates"]), 6)

    def test_sample_columns_are_read_by_name_so_their_order_does_not_matter(self):
        source = lines(pi.VCF)
        header = source[4].replace("\tN17\tT17", "\tT17\tN17")
        body = []
        for row in source[5:]:
            cells = row.split("\t")
            cells[9], cells[10] = cells[10], cells[9]
            body.append("\t".join(cells))
        swapped = ("\n".join(source[:4] + [header] + body) + "\n").encode()
        self.assertNotEqual(swapped, shipped(pi.VCF))
        expected = read()["variants"]
        reversed_order = read(case(somatic_vcf=swapped))["variants"]
        for one, other in zip(expected, reversed_order):
            self.assertEqual((one["tumor_dna_ref_reads"], one["tumor_dna_alt_reads"]),
                             (other["tumor_dna_ref_reads"], other["tumor_dna_alt_reads"]))
            self.assertEqual((one["normal_dna_ref_reads"], one["normal_dna_alt_reads"]),
                             (other["normal_dna_ref_reads"], other["normal_dna_alt_reads"]))

    def test_a_vcf_whose_samples_are_not_the_declared_ones_stops_the_import(self):
        edited = shipped(pi.VCF).replace(b"\tN17\tT17", b"\tNORMAL\tTUMOR")
        message = refusal(self, case(somatic_vcf=edited))
        self.assertIn("does not decide which column is which", message)

    def test_a_row_labelled_with_another_specimen_stops_the_import(self):
        body = [lines(pi.RNA)[1].replace("BX-02", "BX-07")] + lines(pi.RNA)[2:]
        message = refusal(self, case(rna_expression=rebuild(pi.RNA, body)))
        self.assertIn("BX-07", message)
        self.assertIn("Records of two specimens are not read into one case", message)

    def test_mixed_chromosome_naming_inside_one_file_stops_the_import(self):
        body = [lines(pi.VCF)[5].replace("7\t", "chr7\t", 1)] + lines(pi.VCF)[6:]
        message = refusal(self, case(somatic_vcf=rebuild(pi.VCF, body, "\n".join(lines(pi.VCF)[:5]))))
        self.assertIn("does not rewrite chromosome names", message)

    def test_two_files_that_name_chromosomes_differently_stop_the_import(self):
        body = [row.replace("7\t", "chr7\t", 1) for row in lines(pi.EPITOPES)[1:]]
        message = refusal(self, case(epitope_predictions=rebuild(pi.EPITOPES, body)))
        self.assertIn("does not rename chromosomes", message)

    def test_one_gene_under_two_names_stops_the_import(self):
        body = lines(pi.EPITOPES)[1:]
        body[1] = body[1].replace("\tGENE-01\t", "\tGENE-1A\t", 1)
        message = refusal(self, case(epitope_predictions=rebuild(pi.EPITOPES, body)))
        self.assertIn("rather than choose a name for a gene", message)

    def test_one_transcript_under_two_genes_stops_the_import(self):
        body = lines(pi.EPITOPES)[1:]
        body[1] = body[1].replace("\tEG-01\t", "\tEG-09\t", 1).replace("\tGENE-01\t", "\tGENE-09\t", 1)
        message = refusal(self, case(epitope_predictions=rebuild(pi.EPITOPES, body)))
        self.assertIn("ambiguous join", message)

    def test_one_variant_with_two_different_rna_readings_stops_the_import(self):
        body = lines(pi.EPITOPES)[1:]
        body[3] = body[3].replace("\t40\t0.25", "\t12\t0.04", 1)        # same variant, other allele
        message = refusal(self, case(epitope_predictions=rebuild(pi.EPITOPES, body)))
        self.assertIn("stops on an ambiguous join", message)

    def test_a_table_that_mixes_units_stops_the_import(self):
        body = [lines(pi.RNA)[1].replace(",TPM,", ",FPKM,")] + lines(pi.RNA)[2:]
        message = refusal(self, case(rna_expression=rebuild(pi.RNA, body)))
        self.assertIn("does not rescale one unit into another", message)

    def test_a_header_that_repeats_a_column_stops_the_import(self):
        header = lines(pi.EPITOPES)[0] + "\tChromosome"
        body = [row + "\t7" for row in lines(pi.EPITOPES)[1:]]
        message = refusal(self, case(epitope_predictions=rebuild(pi.EPITOPES, body, header)))
        self.assertIn("cannot tell which one a value belongs to", message)


# --------------------------------------------------------------------------------------------
class WhatTheProfileWillNotAccept(unittest.TestCase):

    def test_a_missing_file_names_what_is_needed_and_reads_nothing(self):
        message = refusal(self, case(rna_expression=None))
        self.assertIn("tumor rna expression", message)
        self.assertIn("Nothing was read", message)

    def test_raw_sequence_is_explained_rather_than_guessed_at(self):
        guess = pi.recognize([("tumor.fasta", b">chr7 fragment\nACGTACGTACGT\n")])[0]
        self.assertIsNone(guess["role"])
        self.assertIn("does not read raw sequence", guess["explanation"])

    def test_an_archive_or_alignment_says_which_export_is_needed(self):
        for name in ("reads.bam", "run.fastq.gz", "table.xlsx", "report.pdf"):
            guess = pi.recognize([(name, b"\x00\x01binary bytes")])[0]
            self.assertIsNone(guess["role"], name)
            self.assertTrue(guess["explanation"], name)

    def test_a_vcf_body_with_no_header_lines_is_explained(self):
        guess = pi.recognize([("calls.vcf", b"#CHROM\tPOS\tID\tREF\tALT\n7\t1\t.\tC\tT\n")])[0]
        self.assertIsNone(guess["role"])
        self.assertIn("must begin with ##fileformat", guess["explanation"])

    def test_an_unrecognized_file_names_the_four_files_this_profile_reads(self):
        guess = pi.recognize([("notes.txt", b"collected on Tuesday\n")])[0]
        self.assertIn("four files", guess["explanation"])

    def test_two_files_proposed_for_one_role_stop_before_anything_is_read(self):
        pair = [(ROLE_FILES[pi.VCF], shipped(pi.VCF)), ("again.vcf", shipped(pi.VCF))]
        with self.assertRaises(pi.ProfileError) as caught:
            pi.reconcile(pair + [(ROLE_FILES[r], shipped(r)) for r in (pi.MANIFEST, pi.RNA, pi.EPITOPES)])
        self.assertIn("Two files look like", str(caught.exception))

    def test_a_file_over_the_size_limit_is_refused_before_it_is_parsed(self):
        oversize = b"x" * (pi.MAX_BYTES + 1)
        self.assertIn("MB", refusal(self, case(rna_expression=oversize)))

    def test_a_truncated_file_is_refused_rather_than_half_read(self):
        """An interrupted copy loses the header or leaves a short row; neither is read as a case."""
        head_only = b"\n".join(shipped(pi.EPITOPES).split(b"\n")[:1]) + b"\n"
        empty = read(case(epitope_predictions=head_only))
        self.assertEqual(empty["candidates"], [])
        self.assertEqual(empty["counts"]["candidate_rows_read"], 0)
        self.assertTrue(any(i["reason"] == "no candidates" for i in empty["issues"]))
        cut = shipped(pi.EPITOPES)[: len(shipped(pi.EPITOPES)) - 30]
        result = read(case(epitope_predictions=cut))
        self.assertEqual(reasons(result), {"malformed row": 1})

    def test_a_manifest_that_was_not_confirmed_is_refused(self):
        message = refusal(self, case(manifest=json.dumps(manifest(confirmed=False)).encode()))
        self.assertIn("Confirm the sample roles", message)

    def test_a_manifest_with_fields_this_profile_does_not_read_is_refused(self):
        payload = manifest()
        payload["patient_name"] = "Not a code"
        self.assertIn("does not read", refusal(self, case(manifest=json.dumps(payload).encode())))

    def test_handwritten_json_that_does_not_parse_points_at_the_workspace(self):
        message = refusal(self, case(manifest=b'{"patient": "SYNTHETIC-017",}'))
        self.assertIn("Build the manifest in the workspace", message)


# --------------------------------------------------------------------------------------------
class UnitsAndPredictionsStaySeparate(unittest.TestCase):

    def test_an_affinity_and_a_percentile_are_two_measurements(self):
        header = lines(pi.EPITOPES)[0] + "\tMedian MT IC50 Percentile"
        body = [row + "\t12.5" for row in lines(pi.EPITOPES)[1:]]
        candidate = read(case(epitope_predictions=rebuild(pi.EPITOPES, body, header)))["candidates"][0]
        self.assertEqual((candidate["predicted_affinity"], candidate["predicted_affinity_units"]),
                         ("72", "nM"))
        self.assertEqual((candidate["predicted_percentile"], candidate["predicted_percentile_units"]),
                         ("12.5", "percentile"))
        self.assertNotEqual(candidate["predicted_affinity_units"],
                            candidate["predicted_percentile_units"])

    def test_a_percentile_is_never_written_into_the_affinity_field(self):
        body = [row.replace("\t72\t", "\tNA\t", 1) for row in lines(pi.EPITOPES)[1:]]
        header = lines(pi.EPITOPES)[0] + "\tMedian MT IC50 Percentile"
        body = [row + "\t12.5" for row in body]
        candidate = read(case(epitope_predictions=rebuild(pi.EPITOPES, body, header)))["candidates"][0]
        self.assertIsNone(candidate["predicted_affinity"])
        self.assertEqual(candidate["predicted_percentile"], "12.5")

    def test_the_confirmed_unit_travels_with_every_value_and_is_not_converted(self):
        other = json.dumps(manifest(binding_units="IC50 rank")).encode()
        result = read(case(manifest=other))
        self.assertTrue(all(c["predicted_affinity_units"] == "IC50 rank"
                            for c in result["candidates"] if c["predicted_affinity"]))
        self.assertEqual(result["candidates"][0]["predicted_affinity"], "72")   # the same digits

    def test_a_non_nanomolar_unit_is_left_out_of_the_studio_table_and_the_omission_is_named(self):
        table = pi.studio_table(read(case(manifest=json.dumps(manifest(binding_units="IC50 rank")).encode())))
        header, first = table["text"].splitlines()[:2]
        self.assertEqual(header.split(",").index("predicted_binding_nm"), 4)
        self.assertEqual(first.split(",")[4], "")
        self.assertTrue(any("named for nanomolar" in note for note in table["omitted"]))

    def test_the_studio_table_names_everything_it_cannot_carry(self):
        table = pi.studio_table(read())
        self.assertEqual(table["rows"], 6)
        self.assertEqual(table["text"].splitlines()[1].split(",")[4], "72")
        joined = " ".join(table["omitted"])
        for lost in ("RNA depth", "read counts", "percentile", "unit", "conflicts"):
            self.assertIn(lost, joined)

    def test_an_unknown_expression_unit_is_recorded_as_written_with_a_note(self):
        body = [row.replace(",TPM,", ",arbitrary,") for row in lines(pi.RNA)[1:]]
        result = read(case(rna_expression=rebuild(pi.RNA, body)))
        self.assertEqual(result["inputs"][pi.RNA]["units"], "arbitrary")
        self.assertTrue(any("does not know how to interpret it" in i["message"] for i in result["issues"]))


# --------------------------------------------------------------------------------------------
class NothingIsInferredFromASequence(unittest.TestCase):

    def test_unknown_clinical_context_stays_unknown(self):
        blank = manifest(primary_site="unknown", biopsy_site=None, time_point="", diagnosis="unknown")
        reviewed = pi.read_manifest(json.dumps(blank).encode())
        for field in ("primary_site", "biopsy_site", "time_point", "diagnosis"):
            self.assertIsNone(reviewed[field], field)

    def test_a_reported_site_is_carried_through_exactly_as_reported(self):
        reviewed = read()["manifest"]
        self.assertEqual((reviewed["primary_site"], reviewed["biopsy_site"]), ("Skin", "Liver"))
        self.assertEqual(reviewed["context_source"], "SYNTHETIC-PATH-01")

    def test_the_matched_normal_source_is_recorded_and_required(self):
        self.assertEqual(read()["manifest"]["normal_source"], "blood_cell_dna")
        message = refusal(self, case(manifest=json.dumps(manifest(normal_source="rna")).encode()))
        self.assertIn("needs a matched normal", message)

    def test_no_record_claims_a_normal_expression_baseline(self):
        """Blood RNA is not an organ baseline, so the profile has no field that could hold one."""
        result = read()
        self.assertNotIn("normal_rna", result["manifest"])
        for candidate in result["candidates"]:
            self.assertFalse([k for k in candidate if "normal" in k and "rna" in k])
            self.assertFalse([k for k in candidate if "baseline" in k or "fold" in k])

    def test_the_three_dna_and_rna_samples_must_be_distinct(self):
        message = refusal(self, case(manifest=json.dumps(manifest(tumor_rna="T17")).encode()))
        self.assertIn("three different sample codes", message)

    def test_no_candidate_holds_a_nucleotide_or_peptide_sequence(self):
        for candidate in read()["candidates"]:
            self.assertNotIn("epitope", candidate)
            self.assertIsInstance(candidate["epitope_length"], int)
            self.assertEqual(set(json.dumps(candidate).split()) & {"SYNTHETIC_1"}, set())


# --------------------------------------------------------------------------------------------
class WhereTheseRecordsCameFrom(unittest.TestCase):
    """The same declaration Helios records everywhere else. A code is never evidence of it."""

    def test_an_undeclared_origin_is_refused(self):
        payload = manifest()
        payload.pop("data_origin")
        message = refusal(self, case(manifest=json.dumps(payload).encode()))
        self.assertIn("your own research records or synthetic example data", message)

    def test_the_declaration_decides_the_candidate_prefix_not_the_patient_code(self):
        synthetic = read()["candidates"][0]["candidate_id"]
        self.assertTrue(synthetic.startswith("SYN-"))
        own = read(case(manifest=json.dumps(manifest(data_origin="research")).encode()))
        self.assertTrue(own["candidates"][0]["candidate_id"].startswith("H-"))
        self.assertEqual(own["manifest"]["data_origin"], "research")

    def test_the_prototype_synthetic_flag_is_still_read_as_a_declaration(self):
        payload = manifest()
        payload.pop("data_origin")
        payload["synthetic"] = True
        self.assertEqual(pi.read_manifest(json.dumps(payload).encode())["data_origin"], "synthetic")


if __name__ == "__main__":
    unittest.main(verbosity=1)

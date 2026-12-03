"""Offline checks for cohort, source and refit integrity in the reader workflow."""

import csv
import gzip
import importlib.util
import json
import subprocess
import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import Mock, patch

RELEASE = Path(__file__).resolve().parents[1] / "runtime"
sys.path.insert(0, str(RELEASE))
SPEC = importlib.util.spec_from_file_location("geo", RELEASE / "geo.py")
geo = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(geo)
COLLECT_SPEC = importlib.util.spec_from_file_location(
    "collect", Path(__file__).resolve().parent / "live-retrieval" / "collect.py")
collect = importlib.util.module_from_spec(COLLECT_SPEC)
COLLECT_SPEC.loader.exec_module(collect)


class WorkflowTests(unittest.TestCase):
    def setUp(self):
        temporary = TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.work = Path(temporary.name)
        self.series = self.work / "series.soft"
        self.samples = self.work / "samples.soft"
        self.counts = self.work / "counts.tsv.gz"
        self.study = self.work / "study.json"
        self.plan = self.work / "plan.json"
        ids = [f"GSM{number}" for number in range(1, 7)]
        self.series.write_text(f"^SERIES = GSE1\n!Series_type = {geo.SEQUENCING}\n", encoding="utf-8")
        self.samples.write_text("".join(
            f"^SAMPLE = {sample}\n!Sample_organism_ch1 = Homo sapiens\n"
            f"!Sample_characteristics_ch1 = patient: {index // 2 + 1}\n"
            f"!Sample_characteristics_ch1 = visit: {'After' if index % 2 else 'Before'}\n"
            for index, sample in enumerate(ids)
        ), encoding="utf-8")
        with gzip.open(self.counts, "wt", encoding="utf-8") as matrix:
            matrix.write("GeneID\t" + "\t".join(ids) + "\n")
        geo.write_json(self.study, {
            "accession": "GSE1", "title": "Paired fixture", "question": "", "sources": {},
            "same_within_pair": [], "input_blocker": "", "count_columns": ids,
            "sample_annotations": geo.sample_records(self.samples),
            "source_sha256": {path.name: geo.digest(path) for path in (self.series, self.samples)},
            "counts_sha256": geo.digest(self.counts),
        })
        geo.write_json(self.plan, {
            "accession": "GSE1", "decision": "fit", "unit_field": "patient",
            "condition_field": "visit", "numerator": "After", "denominator": "Before",
        })

    def test_worked_example_hold_uses_saved_reason_without_a_fit(self):
        report = self.work / "report"
        report.mkdir()
        output = self.work / "worked-example"
        geo.write_json(report / "cohort.json", {"accession": "GSE1", "question": "Which genes changed?"})
        geo.write_json(report / "summary.json", {"status": "hold", "reason": "No complete <pairs>."})
        subprocess.run([sys.executable, "-B", str(RELEASE / "geo.py"), "export", str(report),
                        "--out", str(output)], check=True, capture_output=True)
        self.assertIn("No complete &lt;pairs&gt;.", (output / "index.html").read_text())
        self.assertIn("Analysis held", (output / "index.md").read_text())
        self.assertFalse((output / "results.tsv.gz").exists())

    def test_review_pairs_exports_only_the_supported_comparison(self):
        matrix = self.work / "external.tsv"
        ledger = self.work / "reviewed-samples.tsv"
        matrix.write_text("gene\tB1\tA1\tB2\tA2\tB3\tA3\tB4\tA4\tUNKNOWN\n"
                          "g1\t1\t2\t3\t4\t5\t6\t7\t8\t9\n", encoding="utf-8")
        tuples = [
            ("B1", "center", "one", "before"), ("A1", "center", "one", "after"),
            ("B2", "center", "two", "before"), ("A2", "center", "three", "after"),
            ("B3", "edge", "one", "before"), ("A3", "edge", "one", "after"),
            ("B4", "edge", "two", "before"), ("A4", "edge", "two", "after"),
        ]
        ledger.write_text("matrix_column\tsample\tsource\tsource_label\tregion\tunit\tvisit\n" + "".join(
            f"{column}\tGSM{i}\thttps://example.org/{i}\t{region} {unit} {visit}\t{region}\t{unit}\t{visit}\n"
            for i, (column, region, unit, visit) in enumerate(tuples, 1)), encoding="utf-8")
        base = {"accession": "GSE1", "decision": "fit", "unit_field": "unit", "condition_field": "visit",
                "denominator": "before", "numerator": "after"}
        for region in ("edge", "center"):
            geo.write_json(self.plan, {**base, "filters": {"region": region}})
            output = self.work / region
            review = geo.export_reviewed_pairs(matrix, ledger, self.plan, output)
            self.assertEqual(review["unmapped_matrix_columns"], ["UNKNOWN"])
            if region == "edge":
                self.assertEqual(review["decision"], "fit")
                self.assertEqual((output / "matrix.tsv").read_text(), "gene\tB3\tA3\tB4\tA4\ng1\t5\t6\t7\t8\n")
            else:
                self.assertEqual(review["decision"], "hold")
                self.assertEqual(len(review["verified_pairs"]), 1)
                self.assertFalse((output / "matrix.tsv").exists())

    def test_worked_example_null_keeps_eligible_and_modeled_denominators(self):
        cohort = {"accession": "GSE1", "comparison": {
            "numerator": "After", "denominator": "Before", "unit_field": "patient",
            "condition_field": "visit"}, "samples": []}
        summary = {"status": "fit", "method": "DESeq2", "pairs": 3, "modeled": 400,
                   "adjusted_p_values": 291, "fdr_hits": 0}
        _, blocks = geo.worked_example.report_blocks(cohort, summary, {"pair-effects.png", "volcano.png"})
        html, markdown = geo.worked_example.render_blocks(blocks)
        for doc in (html, markdown):
            self.assertIn("No individual genes met 5% FDR among 291 tested", doc)
            self.assertIn("Exploratory gene plots", doc)
        self.assertIn('href="volcano.png"', html)
        self.assertNotIn('src="volcano.png"', html)
        for doc in (html, markdown):
            self.assertIn("400 genes", doc)
            self.assertNotIn("kept their direction", doc)

    def test_worked_example_headlines_the_strongest_sets_in_either_direction(self):
        cohort = {"accession": "GSE1", "comparison": {
            "numerator": "After", "denominator": "Before", "unit_field": "patient",
            "condition_field": "visit"}, "samples": []}
        summary = {"status": "fit", "method": "DESeq2", "pairs": 3, "modeled": 400,
                   "adjusted_p_values": 291, "fdr_hits": 120}
        pathway = {"full_fit": [
            {"gene_set": "HALLMARK_E2F_TARGETS", "normalized_enrichment_score": -3.1, "fdr_q_value": .01},
            {"gene_set": "HALLMARK_COMPLEMENT", "normalized_enrichment_score": .9, "fdr_q_value": .06},
        ], "stable": [], "refits_requested": 3, "refits_completed": 3}
        _, blocks = geo.worked_example.report_blocks(cohort, summary, set(), pathway)
        html, markdown = geo.worked_example.render_blocks(blocks)
        for doc in (html, markdown):
            self.assertIn("E2F targets ranked higher in Before.", doc)
            self.assertIn("−3.10", doc)
            self.assertNotIn("kept their direction", doc)
        self.assertNotIn("Bar lengths", markdown)

    def test_figure_notes_render_with_their_figures_in_both_formats(self):
        source = self.work / "notes.json"
        geo.write_json(source, {"pathways": {"text": "E2F & G2/M ranked higher.",
                                             "sources": [{"label": "Study", "url": "https://example.org/study"}]},
                                "volcano": {"text": "The labeled genes differed."}})
        notes = geo.worked_example.read_figure_notes(source)
        chart = geo.worked_example.pathway_figure(
            [[{"gene_set": "HALLMARK_E2F_TARGETS", "normalized_enrichment_score": 2.0}], []],
            "After", "Before", notes["pathways"])
        html, markdown = geo.worked_example.render_blocks([
            ("chart", chart), ("figure", ("volcano.png", "Volcano plot", notes["volcano"]))])
        for output in (html, markdown):
            self.assertIn("E2F &amp; G2/M ranked higher.", output)
            self.assertIn("https://example.org/study", output)
            self.assertIn("The labeled genes differed.", output)
        self.assertEqual(html.count('<p class="figure-note">'), 2)
        geo.write_json(source, {"pathways": {"text": "Note", "sources": [{"label": "Bad", "url": "data:text/html"}]}})
        with self.assertRaisesRegex(ValueError, "Use a web URL"):
            geo.worked_example.read_figure_notes(source)

    def test_volcano_labels_prioritize_adjusted_p_and_use_saved_symbols(self):
        points = [(.02, 1.4, 1.7, "10"), (.01, 1.1, 2., "20"),
                  (.01, 2., 2., "30")]
        labels = geo.worked_example.volcano_labels(points, {"30": "GENE30"})
        self.assertEqual(labels, [(2., 2., "GENE30"), (1.1, 2., "Gene 20")])
        extended = geo.worked_example.volcano_labels(points, {"30": "GENE30", "10": "GENE10"}, ("10",))
        self.assertEqual(extended, [(2., 2., "GENE30"), (1.1, 2., "Gene 20"), (1.4, 1.7, "GENE10")])
        self.assertEqual(geo.worked_example.volcano_labels([], {}), [])

    def annotate_batch(self, batches):
        path = self.work / "batch.tsv"
        path.write_text("sample\tsource\tbatch\n" + "".join(
            f"GSM{index}\thttps://example.org/paper\t{batch}\n"
            for index, batch in enumerate(batches, 1)
        ), encoding="utf-8")
        geo.annotate(self.work, path)
        plan = geo.read_json(self.plan)
        plan["nuisance_fields"] = ["batch"]
        geo.write_json(self.plan, plan)

    def test_partial_overlap_holds_fit(self):
        self.annotate_batch(("A", "B", "A", "A", "B", "B"))
        _, cohort, _ = geo.resolve_cohort(self.work, self.plan)
        self.assertEqual(cohort["decision"], "hold")
        self.assertEqual(cohort["comparison"]["nuisance_changes"], {"batch": ["1"]})
        self.assertTrue(cohort["comparison"]["nuisance_identifiability"]["estimable"])
        self.assertEqual(cohort["comparison"]["nuisance_identifiability"]["residual_df"], 1)
        self.assertIn("within 1 of 3 eligible pairs", cohort["reason"])
        self.assertIn("review-pairs", cohort["reason"])

    def test_complete_confounding_holds_both_bundled_and_external_cohort(self):
        self.annotate_batch(("A", "B", "A", "B", "A", "B"))
        _, cohort, _ = geo.resolve_cohort(self.work, self.plan)
        self.assertEqual(cohort["decision"], "hold")
        self.assertFalse(cohort["comparison"]["nuisance_identifiability"]["estimable"])
        self.assertTrue(cohort["comparison"]["nuisance_identifiability"]["confounded"])
        self.assertIsNone(cohort["comparison"]["nuisance_identifiability"]["residual_df"])
        self.assertIn("completely confounded", cohort["reason"])

        matrix = self.work / "confounded.tsv"
        ledger = self.work / "confounded-samples.tsv"
        matrix.write_text("gene\tB1\tA1\tB2\tA2\tB3\tA3\ng1\t1\t2\t3\t4\t5\t6\n", encoding="utf-8")
        ledger.write_text(
            "matrix_column\tsample\tsource\tsource_label\tpatient\tvisit\tprep\n"
            "B1\tGSM1\thttps://example.org/1\tBefore 1\t1\tBefore\tA\n"
            "A1\tGSM2\thttps://example.org/2\tAfter 1\t1\tAfter\tB\n"
            "B2\tGSM3\thttps://example.org/3\tBefore 2\t2\tBefore\tA\n"
            "A2\tGSM4\thttps://example.org/4\tAfter 2\t2\tAfter\tB\n"
            "B3\tGSM5\thttps://example.org/5\tBefore 3\t3\tBefore\tA\n"
            "A3\tGSM6\thttps://example.org/6\tAfter 3\t3\tAfter\tB\n",
            encoding="utf-8",
        )
        plan = {**geo.read_json(self.plan), "nuisance_fields": ["prep"]}
        geo.write_json(self.plan, plan)
        output = self.work / "confounded-review"
        review = geo.export_reviewed_pairs(matrix, ledger, self.plan, output)
        self.assertEqual(review["decision"], "hold")
        self.assertFalse(review["comparison"]["nuisance_identifiability"]["estimable"])
        self.assertIn("completely confounded", review["reason"])
        self.assertTrue((output / "pairs.tsv").exists())
        self.assertFalse((output / "matrix.tsv").exists())

    def test_multi_batch_confounding_is_detected_and_estimable_three_pair_batch_exports(self):
        matrix = self.work / "batches.tsv"
        matrix.write_text("gene\tB1\tA1\tB2\tA2\tB3\tA3\ng1\t1.5\t2.5\t3.5\t4.5\t5.5\t6.5\n", encoding="utf-8")
        # Baseline always in {A, B}, follow-up always in {C, D}: jointly collinear with visit
        confounded = self.work / "multi-confounded.tsv"
        confounded.write_text(
            "matrix_column\tsample\tsource\tsource_label\tpatient\tvisit\tbatch\n"
            "B1\tGSM1\thttps://example.org/1\tBefore 1\t1\tBefore\tA\n"
            "A1\tGSM2\thttps://example.org/2\tAfter 1\t1\tAfter\tC\n"
            "B2\tGSM3\thttps://example.org/3\tBefore 2\t2\tBefore\tB\n"
            "A2\tGSM4\thttps://example.org/4\tAfter 2\t2\tAfter\tD\n"
            "B3\tGSM5\thttps://example.org/5\tBefore 3\t3\tBefore\tA\n"
            "A3\tGSM6\thttps://example.org/6\tAfter 3\t3\tAfter\tC\n",
            encoding="utf-8",
        )
        plan = {**geo.read_json(self.plan), "nuisance_fields": ["batch"]}
        geo.write_json(self.plan, plan)
        review_conf = geo.export_reviewed_pairs(matrix, confounded, self.plan, self.work / "multi-conf")
        self.assertEqual(review_conf["decision"], "hold")
        self.assertTrue(review_conf["comparison"]["nuisance_identifiability"]["confounded"])

        # Partial batch change with positive residual df exports cleanly (e.g. array or RNA-seq)
        estimable = self.work / "multi-estimable.tsv"
        estimable.write_text(
            "matrix_column\tsample\tsource\tsource_label\tpatient\tvisit\tbatch\n"
            "B1\tGSM1\thttps://example.org/1\tBefore 1\t1\tBefore\tA\n"
            "A1\tGSM2\thttps://example.org/2\tAfter 1\t1\tAfter\tB\n"
            "B2\tGSM3\thttps://example.org/3\tBefore 2\t2\tBefore\tA\n"
            "A2\tGSM4\thttps://example.org/4\tAfter 2\t2\tAfter\tA\n"
            "B3\tGSM5\thttps://example.org/5\tBefore 3\t3\tBefore\tB\n"
            "A3\tGSM6\thttps://example.org/6\tAfter 3\t3\tAfter\tB\n",
            encoding="utf-8",
        )
        review_est = geo.export_reviewed_pairs(matrix, estimable, self.plan, self.work / "multi-est")
        self.assertEqual(review_est["decision"], "fit")
        self.assertTrue(review_est["comparison"]["nuisance_identifiability"]["estimable"])
        self.assertEqual(review_est["comparison"]["nuisance_identifiability"]["residual_df"], 1)
        self.assertTrue((self.work / "multi-est" / "matrix.tsv").exists())

    def test_skill_install_and_non_rigid_routing_guidance(self):
        workflow_root = RELEASE.parent
        repo_root = workflow_root.parent
        intake = (workflow_root / "skills/geo-study-intake/references/intake.md").read_text(encoding="utf-8")
        design = (workflow_root / "skills/geo-analysis-design/SKILL.md").read_text(encoding="utf-8")
        agents_md = (repo_root / "AGENTS.md").read_text(encoding="utf-8")
        self.assertNotIn("Hold the bulk fit.", intake)
        self.assertIn("limma", intake)
        self.assertIn("technical lanes", design)
        self.assertIn("workflow/README.md", agents_md)
        for skill in ("geo-study-intake", "geo-analysis-design", "geo-paired-fit",
                      "geo-analysis-report", "geo-report-review"):
            self.assertTrue((workflow_root / "skills" / skill / "SKILL.md").is_file())
            self.assertIn(skill, agents_md)

    def test_external_cohort_exports_batch_with_verified_pairs(self):
        matrix = self.work / "external.tsv"
        ledger = self.work / "reviewed-samples.tsv"
        matrix.write_text("gene\tA2\tB2\tA1\tB1\ng1\t4\t3\t2\t1\n", encoding="utf-8")
        ledger.write_text(
            "matrix_column\tsample\tsource\tsource_label\tpatient\tvisit\tbatch\n"
            "B1\tGSM1\thttps://example.org/1\tBefore 1\t1\tBefore\tA\n"
            "A1\tGSM2\thttps://example.org/2\tAfter 1\t1\tAfter\tB\n"
            "B2\tGSM3\thttps://example.org/3\tBefore 2\t2\tBefore\tA\n"
            "A2\tGSM4\thttps://example.org/4\tAfter 2\t2\tAfter\tA\n",
            encoding="utf-8",
        )
        plan = {**geo.read_json(self.plan), "nuisance_fields": ["batch"]}
        geo.write_json(self.plan, plan)
        output = self.work / "reviewed"
        review = geo.export_reviewed_pairs(matrix, ledger, self.plan, output)
        self.assertEqual(review["decision"], "fit")
        self.assertEqual(review["scope"], "cohort_only")
        self.assertEqual(review["comparison"]["nuisance_changes"], {"batch": ["1"]})
        self.assertEqual((output / "matrix.tsv").read_text(), "gene\tB1\tA1\tB2\tA2\ng1\t1\t2\t3\t4\n")
        with (output / "samples.tsv").open() as selected:
            rows = list(csv.DictReader(selected, delimiter="\t"))
        self.assertEqual([row["matrix_column"] for row in rows], ["B1", "A1", "B2", "A2"])
        self.assertEqual([row["batch"] for row in rows], ["A", "B", "A", "A"])
        self.assertEqual(review["selected_samples_sha256"], geo.digest(output / "samples.tsv"))

        geo.write_json(self.plan, {**plan, "proposed_pairs": [["GSM1", "GSM4"], ["GSM3", "GSM2"]]})
        rejected = self.work / "rejected"
        review = geo.export_reviewed_pairs(matrix, ledger, self.plan, rejected)
        self.assertEqual(review["decision"], "hold")
        self.assertFalse((rejected / "matrix.tsv").exists())
        self.assertFalse((rejected / "samples.tsv").exists())

    def test_constant_within_pair_passes(self):
        self.annotate_batch(("A", "A", "B", "B", "A", "A"))
        _, cohort, _ = geo.resolve_cohort(self.work, self.plan)
        self.assertEqual(cohort["decision"], "fit")
        self.assertEqual(cohort["included"], [f"GSM{number}" for number in range(1, 7)])

    def test_handoff_uses_selected_preview_and_refuses_unverified_trials(self):
        _, preview, _ = geo.resolve_cohort(self.work, self.plan)
        preview["handoff_markdown"] = geo.review_markdown(preview)
        receipt = {
            "accession": preview["accession"], "client": "codex", "exit_code": 0,
            "timeout": False, "tool_calls": ["geo:preview_workflow"],
            "tools": [{"ok": True, "tool": "preview_workflow", "result": preview}],
            "reply": json.dumps({"review_id": preview["review_id"], "decision": "hold",
                                 "pairs": [["GSM7", "GSM2"]]}),
        }
        handoff = collect.verified_handoff(receipt)
        self.assertEqual(handoff["decision"], "fit")
        self.assertEqual(handoff["pairs"], [["GSM1", "GSM2"], ["GSM3", "GSM4"], ["GSM5", "GSM6"]])
        self.assertIn("| 1 | GSM1 (Before) | GSM2 (After) |", handoff["markdown"])
        self.assertNotIn("GSM7", handoff["markdown"])
        with self.assertRaisesRegex(ValueError, "did not select"):
            collect.verified_handoff({**receipt, "reply": '{"review_id":"unknown"}'})
        with self.assertRaisesRegex(ValueError, "GEO-only"):
            collect.verified_handoff({**receipt, "tool_calls": ["geo:preview_workflow", "command_execution"]})

    def test_cached_labels_and_crosswalk_are_replayed(self):
        self.annotate_batch(("A",) * 6)
        original = geo.read_json(self.study)
        for field, value in (("visit", "Before"), ("batch", "B")):
            with self.subTest(field=field):
                changed = geo.read_json(self.study)
                changed["sample_annotations"]["GSM2"][field] = value
                geo.write_json(self.study, changed)
                with self.assertRaisesRegex(ValueError, "sample labels or source links differ"):
                    geo.resolve_cohort(self.work, self.plan)
                geo.write_json(self.study, original)

    def test_source_note_accepts_verified_count_hash_and_rejects_stale_hash(self):
        study = geo.read_json(self.study)
        paper = "https://example.org/paper"
        study["sources"]["papers"] = [paper]
        author_hash = "a" * 64
        notes = [{"url": paper, "label": "Table 1", "text": "Deposited counts."}]
        plan = {"source_review": {"counts_sha256": author_hash, "notes": notes}}
        self.assertEqual(geo.source_review(study, plan, (author_hash,)), notes)
        with self.assertRaisesRegex(ValueError, "does not match a staged count file"):
            geo.source_review(study, plan)

    def test_display_labels_leave_executable_sample_selection_unchanged(self):
        _, base, _ = geo.resolve_cohort(self.work, self.plan)
        plan = geo.read_json(self.plan)
        plan["display_labels"] = {"denominator": "Baseline", "numerator": "Follow-up"}
        geo.write_json(self.plan, plan)
        _, labeled, _ = geo.resolve_cohort(self.work, self.plan)
        self.assertEqual(labeled["comparison"]["display_labels"], plan["display_labels"])
        self.assertEqual(labeled["included"], base["included"])
        self.assertEqual(labeled["comparison"]["denominator"], "Before")
        self.assertEqual(labeled["comparison"]["numerator"], "After")

    def test_array_cannot_reach_bulk_fit_or_author_count_ingest(self):
        self.series.write_text(f"^SERIES = GSE1\n!Series_type = {geo.ARRAY}\n", encoding="utf-8")
        study = geo.read_json(self.study)
        study["source_sha256"]["series.soft"] = geo.digest(self.series)
        geo.write_json(self.study, study)
        plan = geo.read_json(self.plan)
        plan["author_counts"] = {"units": "raw_counts"}
        geo.write_json(self.plan, plan)
        _, cohort, _ = geo.resolve_cohort(self.work, self.plan)
        self.assertEqual(cohort["decision"], "hold")
        self.assertEqual(cohort["assay_review"]["kind"], "array_labeled")
        with self.assertRaisesRegex(ValueError, "outside the paired bulk RNA-seq fit"):
            geo.stage_author(self.work, self.plan)

    def test_one_rna_library_can_have_coding_and_noncoding_series_labels(self):
        series = {"type": [geo.SEQUENCING, "Non-coding RNA profiling by high throughput sequencing"]}
        samples = {"GSM1": {"library strategy": "ncRNA-Seq"}}
        self.assertEqual(geo.assay_review(series, samples)["kind"], "bulk_rna_candidate")
        samples["GSM2"] = {"library strategy": "ATAC-seq"}
        self.assertEqual(geo.assay_review(series, samples)["kind"], "mixed")

    def test_bulk_library_can_have_noncoding_only_series_label(self):
        series = {"type": [geo.NONCODING]}
        samples = {"GSM1": {"library strategy": "RNA-Seq"}}
        self.assertEqual(geo.assay_review(series, samples)["kind"], "bulk_rna_candidate")
        samples["GSM1"]["library strategy"] = "miRNA-Seq"
        self.assertEqual(geo.assay_review(series, samples)["kind"], "other")

    def test_proposed_pairs_verify_the_condition_and_entire_roster(self):
        study = geo.verified_study(self.work)
        study["sample_annotations"]["GSM7"] = {"patient": "1", "visit": "Later"}
        study["count_columns"].append("GSM7")
        plan = geo.read_json(self.plan)
        plan["proposed_pairs"] = [["GSM7", "GSM2"], ["GSM3", "GSM4"]]
        review = geo.compile_cohort(study, plan)
        self.assertEqual(review["decision"], "hold")
        self.assertEqual(review["proposed_pair_check"]["unexpected"][0]["observed_units"], ["1", "1"])
        self.assertEqual(review["proposed_pair_check"]["unexpected"][0]["observed_conditions"], ["Later", "After"])
        self.assertEqual(review["proposed_pair_check"]["omitted"], [("GSM1", "GSM2"), ("GSM5", "GSM6")])
        self.assertIn("GSM7 (Later)", review["reason"])
        self.assertIn("GSM2 (After)", review["reason"])
        plan["proposed_pairs"] = [[row["denominator"], row["numerator"]] for row in review["verified_pairs"]]
        self.assertEqual(geo.compile_cohort(study, plan)["decision"], "fit")

    def test_synthetic_count_fixture_retains_the_original_public_hash(self):
        study = geo.read_json(self.study)
        original = study["counts_sha256"]
        study["count_sources"] = {"ncbi": {"sha256": original}}
        with gzip.open(self.counts, "at", encoding="utf-8") as matrix:
            matrix.write("1\t0\t1\t1\t1\t1\t1\n")
        study["counts_sha256"] = geo.digest(self.counts)
        geo.write_json(self.study, study)
        with self.assertRaisesRegex(ValueError, "recorded NCBI matrix"):
            geo.verified_study(self.work)
        study["count_fixture"] = {"parent_sha256": original, "description": "One empty test library."}
        geo.write_json(self.study, study)
        _, preview, _ = geo.resolve_cohort(self.work, self.plan)
        self.assertIn("Synthetic test matrix", geo.review_markdown(preview))
        self.assertEqual(preview["count_fixture"]["parent_sha256"], original)

    def test_missing_count_hold_requires_both_source_audit_and_checks_ncbi_fit(self):
        study = geo.verified_study(self.work)
        plan = {**geo.read_json(self.plan), "decision": "hold", "hold_kind": "missing_counts",
                "reason": "An author supplement has unlabeled columns."}
        with self.assertRaisesRegex(ValueError, "check both count sources"):
            geo.compile_cohort(study, plan)
        study["count_sources"] = {"ncbi": {"status": "verified"},
                                  "author": [{"status": "prefix_inspected"}]}
        with self.assertRaisesRegex(ValueError, "NCBI matrix supports this contrast"):
            geo.compile_cohort(study, plan)
        study.update(input_blocker=geo.NO_NCBI_COUNTS, count_columns=[],
                     count_sources={**study["count_sources"], "ncbi": {"status": "absent"}})
        self.assertEqual(geo.compile_cohort(study, plan)["decision"], "hold")

    def test_author_import_can_use_reviewed_implicit_gene_id(self):
        matrix = self.work / "author.tsv"
        matrix.write_text("GSM1\tGSM2\ngene1\t20\t30\n", encoding="utf-8")
        destination = self.work / "normalized.tsv.gz"
        spec = {"gene_id_column": "", "units": "raw_counts", "implicit_gene_id": True}
        geo.convert_author_counts(matrix, destination, spec, geo.verified_study(self.work)["sample_annotations"])
        with gzip.open(destination, "rt") as handle:
            self.assertEqual(handle.read(), "GeneID\tGSM1\tGSM2\ngene1\t20\t30\n")

    def test_author_import_reads_space_delimited_quoted_text(self):
        matrix = self.work / "author.txt"
        matrix.write_text('"Geneid" "gene_name" "GSM1"  "GSM2"\n'
                          '"1" "gene1" "Symbol with spaces" 20 30\n', encoding="utf-8")
        destination = self.work / "normalized.tsv.gz"
        spec = {"gene_id_column": "Geneid", "gene_symbol_column": "gene_name", "units": "raw_counts"}
        records = geo.verified_study(self.work)["sample_annotations"]
        self.assertIn("Ragged author count row at line 2", geo.scan_author_counts(matrix, spec, records)["issues"])
        spec["implicit_row_names"] = True
        inspection = geo.scan_author_counts(matrix, spec, records)
        self.assertEqual(inspection["issue_count"], 0)
        self.assertEqual(inspection["sample_columns"], ["GSM1", "GSM2"])
        geo.convert_author_counts(matrix, destination, spec, records)
        with gzip.open(destination, "rt") as handle:
            self.assertEqual(handle.read(), "GeneID\tGeneSymbol\tGSM1\tGSM2\ngene1\tSymbol with spaces\t20\t30\n")

    def test_author_inspection_and_staging_use_the_same_join_and_row_rules(self):
        url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSEnnn/GSE1/suppl/counts.tsv"
        study = geo.read_json(self.study)
        study["sources"]["supplements"] = [url]
        geo.write_json(self.study, study)
        plan = geo.read_json(self.plan)
        spec = {"url": url, "units": "raw_counts", "gene_id_column": "GeneID",
                "sample_columns": [2, 3], "sample_key": ["matrix label"]}
        plan["author_counts"] = spec
        geo.write_json(self.plan, plan)
        rows = "GeneID\tBefore_1\tAfter_1\nvalid\t10\t20\n1-Mar\t10\t20\n1-Mar\t30\t40\n"

        with patch.object(geo, "download", side_effect=lambda _url, path: path.write_text(rows, encoding="utf-8")):
            initial = geo.inspect_author(self.work, self.plan)
            self.assertEqual(initial["sample_join"][0], {"column": 2, "header": "Before_1", "matches": []})
            self.assertIn("Duplicate gene ID '1-Mar' at lines 3 and 4", initial["issues"])
            with self.assertRaisesRegex(ValueError, "exactly one matching GEO sample.*inspect-author"):
                geo.stage_author(self.work, self.plan)
            self.assertFalse((self.work / "author-counts").exists())

            annotations = self.work / "labels.tsv"
            annotations.write_text("sample\tsource\tmatrix label\n"
                                   "GSM1\thttps://example.org/metadata\tBefore_1\n"
                                   "GSM2\thttps://example.org/metadata\tAfter_1\n", encoding="utf-8")
            geo.annotate(self.work, annotations)
            spec.update(sha256=initial["source_sha256"], exclude_gene_ids={"1-Mar": "Unresolved duplicate ID"})
            geo.write_json(self.plan, plan)
            checked = geo.inspect_author(self.work, self.plan)
            self.assertEqual(checked["issue_count"], 0)
            self.assertEqual(checked["sample_columns"], ["GSM1", "GSM2"])
            geo.stage_author(self.work, self.plan)
            source = geo.read_json(self.work / "author-counts/source.json")
            self.assertEqual(source["excluded_rows"], {"1-Mar": [3, 4]})
            for field in ("sample_columns", "genes", "excluded_rows", "source_sha256"):
                self.assertEqual(source[field], checked[field])

    def test_corrected_annotations_preserve_the_original_preview_and_inputs(self):
        self.annotate_batch(("A", "A", "B", "B", "C", "C"))
        _, original, _ = geo.resolve_cohort(self.work, self.plan)
        preview = self.work / "preview.json"
        geo.write_json(preview, original)
        annotations = self.work / "batch.tsv"
        annotations.write_text("sample\tsource\tbatch\nGSM1\thttps://example.org/review\tD\n", encoding="utf-8")
        revised = self.work / "revised"
        geo.annotate(self.work, annotations, revised)
        self.assertEqual(geo.verified_study(self.work)["sample_annotations"]["GSM1"]["batch"], "A")
        self.assertEqual(geo.read_json(preview), original)
        new_study = geo.verified_study(revised)
        self.assertEqual(new_study["sample_annotations"]["GSM1"]["batch"], "D")
        self.assertNotIn("batch", new_study["sample_annotations"]["GSM2"])
        self.assertEqual(geo.digest(revised / "counts.tsv.gz"), geo.digest(self.counts))
        self.assertFalse((revised / "preview.json").exists())
        self.assertFalse((revised / "plan.json").exists())
        _, new_preview, _ = geo.resolve_cohort(revised, self.plan)
        self.assertNotEqual(new_preview["review_id"], original["review_id"])

    def test_sequencing_quality_distinguishes_reported_and_missing_evidence(self):
        plan = geo.read_json(self.plan)
        plan["sequencing_qc"] = {
            "rna_integrity": {"status": "reported", "finding": "Sample-level RIN values.",
                              "source": "https://example.org/supplement"},
            "rrna": {"status": "unavailable", "finding": "The deposit lacks per-library fractions."},
        }
        geo.write_json(self.plan, plan)
        _, cohort, _ = geo.resolve_cohort(self.work, self.plan)
        self.assertEqual(cohort["decision"], "fit")
        self.assertEqual([row["status"] for row in cohort["sequencing_qc"]], ["reported", "unavailable"])
        preview = geo.review_markdown(cohort)
        self.assertIn("### Sequencing quality", preview)
        self.assertIn("Sample-level RIN values. [Source](<https://example.org/supplement>)", preview)
        self.assertIn("The deposit lacks per-library fractions.", preview)
        plan["sequencing_qc"]["rna_integrity"]["source"] = "file:///tmp/unreviewed.csv"
        geo.write_json(self.plan, plan)
        with self.assertRaisesRegex(ValueError, "public HTTPS source"):
            geo.resolve_cohort(self.work, self.plan)

    def test_method_choice_is_bound_to_the_reviewed_cohort(self):
        _, baseline, _ = geo.resolve_cohort(self.work, self.plan)
        self.assertEqual(baseline["method_choice"]["primary"], "DESeq2")
        self.assertEqual(baseline["method_choice"]["sensitivity"], ["edgeR", "limma-voom"])
        plan = geo.read_json(self.plan)
        plan["method_choice"] = {"primary": "edgeR", "reason": "Match the prespecified primary method."}
        geo.write_json(self.plan, plan)
        _, preview, _ = geo.resolve_cohort(self.work, self.plan)
        self.assertEqual(preview["verified_pairs"], baseline["verified_pairs"])
        self.assertEqual(preview["comparison"], baseline["comparison"])
        self.assertEqual(preview["method_choice"]["primary"], "edgeR")
        self.assertEqual(preview["method_choice"]["sensitivity"], ["DESeq2", "limma-voom"])
        self.assertIn(plan["method_choice"]["reason"], geo.review_markdown(preview))
        with self.assertRaisesRegex(ValueError, "differ from the approved preview"):
            geo.render(self.work, self.plan, slides=False, approved_review=baseline["review_id"])

    def test_fractional_estimates_only_run_edger(self):
        source = {"fractional_values": 2}
        decision = geo.resolve_method({}, source)
        self.assertEqual(decision["primary"], "edgeR")
        self.assertEqual(decision["sensitivity"], [])
        with self.assertRaisesRegex(ValueError, "Fractional estimated counts require edgeR"):
            geo.resolve_method({"method_choice": {"primary": "DESeq2", "reason": "Requested."}}, source)
        with self.assertRaisesRegex(ValueError, "Choose DESeq2 or edgeR"):
            geo.resolve_method({"method_choice": {"primary": "limma-voom", "reason": "Requested."}}, None)

    def test_saved_preview_rejects_changes_even_with_the_original_id(self):
        saved = self.work / "preview.json"
        args = [sys.executable, "-B", str(RELEASE / "geo.py"), "review", str(self.work),
                "--plan", str(self.plan), "--save-preview", str(saved), "--format", "markdown"]
        shown = subprocess.run(args, check=True, text=True, capture_output=True)
        preview = geo.read_json(saved)
        self.assertEqual(shown.stdout, geo.review_markdown(preview))
        self.assertIn(preview["review_id"], shown.stdout)
        duplicate = subprocess.run(args, text=True, capture_output=True)
        self.assertNotEqual(duplicate.returncode, 0)
        self.assertEqual(preview, geo.read_json(saved))

        with patch.object(geo, "runtime", side_effect=RuntimeError("start runtime")):
            with self.assertRaisesRegex(RuntimeError, "start runtime"):
                geo.render(self.work, self.plan, slides=False, approved_preview=saved)
        preview["verified_pairs"][0]["numerator"] = "GSM4"
        geo.write_json(saved, preview)
        with patch.object(geo, "runtime") as runtime:
            with self.assertRaisesRegex(ValueError, "saved preview differs"):
                geo.render(self.work, self.plan, slides=False, approved_preview=saved)
            runtime.assert_not_called()

    def test_recap_from_older_audit_keeps_modeled_and_adjusted_counts_separate(self):
        summary = {
            "status": "fit", "method": "edgeR", "pairs": 3, "modeled": 100,
            "method_comparison": {
                "status": "complete", "panel": {"status": "complete", "methods": [
                    {"method": "DESeq2", "adjusted": 65, "hits": 8},
                    {"method": "edgeR", "modeled": 100, "adjusted": 100, "hits": 7},
                    {"method": "limma-voom", "adjusted": 100, "hits": 6},
                ]},
            },
        }
        audit = self.work / "analysis-tables.zip"
        with geo.ZipFile(audit, "w") as archive:
            archive.writestr("summary.json", json.dumps(summary))
        shown = subprocess.run([sys.executable, "-B", str(RELEASE / "geo.py"), "recap", str(audit)],
                               check=True, text=True, capture_output=True)
        self.assertIn("| Method | Genes modeled | Genes with adjusted p-values | Genes at 5% FDR |", shown.stdout)
        self.assertIn("| DESeq2 | 100 | 65 | 8 |", shown.stdout)
        self.assertIn("| edgeR | 100 | 100 | 7 |", shown.stdout)
        self.assertIn("| limma-voom | 100 | 100 | 6 |", shown.stdout)

    def test_stale_preview_cannot_start_a_fit(self):
        _, cohort, _ = geo.resolve_cohort(self.work, self.plan)
        plan = geo.read_json(self.plan)
        plan["numerator"], plan["denominator"] = plan["denominator"], plan["numerator"]
        geo.write_json(self.plan, plan)
        with self.assertRaisesRegex(ValueError, "differ from the approved preview"):
            geo.render(self.work, self.plan, slides=False, approved_review=cohort["review_id"])
        self.assertFalse((self.work / "report").exists())

    def test_fit_requires_an_approved_preview(self):
        result = subprocess.run(
            [sys.executable, "-B", str(RELEASE / "geo.py"), "run", str(self.work), "--plan", str(self.plan)],
            text=True, capture_output=True,
        )
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("A fit requires --approved-preview or --approved-review", result.stderr)
        self.assertFalse((self.work / "report").exists())

    def test_hold_can_render_without_fit_approval(self):
        geo.write_json(self.plan, {"accession": "GSE1", "decision": "hold", "reason": "Unresolved pairing."})
        with patch.object(geo, "runtime", side_effect=RuntimeError("render hold")):
            with self.assertRaisesRegex(RuntimeError, "render hold"):
                geo.render(self.work, self.plan, slides=False)


class RefitTests(unittest.TestCase):
    def test_resume_preserves_good_checkpoint_and_retries_failed_omission(self):
        with TemporaryDirectory() as temporary:
            report = Path(temporary)
            checkpoints = report / ".sensitivity"
            checkpoints.mkdir()
            saved = checkpoints / "1.rds"
            saved.write_bytes(b"completed fit")
            rows = [
                {"omitted_unit": 'Patient "A"', "status": "complete", "elapsed_seconds": "1.0",
                 "error": "", "checkpoint_sha256": geo.digest(saved)},
                {"omitted_unit": "Patient B", "status": "failed", "elapsed_seconds": "2.0",
                 "error": "R process interrupted", "checkpoint_sha256": ""},
                {"omitted_unit": "Patient C", "status": "pending", "elapsed_seconds": "",
                 "error": "", "checkpoint_sha256": ""},
            ]
            ledger = report / "refit-status.tsv"
            geo.save_refit_status(ledger, rows)
            attempted = []

            def finish(command, **kwargs):
                attempted.append(int(command[-2]))
                Path(command[-1]).write_bytes(b"new result")
                process = Mock()
                process.poll.return_value = 0
                return process

            with patch.object(geo.subprocess, "Popen", side_effect=finish):
                geo.run_refits(report, checkpoints, "Rscript", {}, workers=2, runtime_sha="saved-runtime")
            result = geo.read_refit_status(ledger)
            self.assertEqual(attempted, [2, 3])
            self.assertEqual(result[0], rows[0])
            self.assertEqual([row["status"] for row in result], ["complete"] * 3)
            self.assertEqual(saved.read_bytes(), b"completed fit")
            events = [geo.json.loads(line) for line in (report / "refit-attempts.jsonl").read_text().splitlines()]
            self.assertEqual([event["status"] for event in events], ["started", "started", "complete", "complete"])
            self.assertEqual({event["runtime_sha256"] for event in events}, {"saved-runtime"})


class QCRuntimeTests(unittest.TestCase):
    def test_qc_runtime_is_present_and_exported(self):
        self.assertIn("pair-qc.tsv", geo.worked_example.ASSETS)
        self.assertIn("qc-sheet.png", geo.worked_example.ASSETS)
        self.assertTrue((RELEASE / "qc.R").exists())

    def test_qc_r_flags_planted_faults_and_ignores_mt_rrna(self):
        import shutil
        rscript = "/opt/homebrew/opt/r/bin/Rscript" if Path("/opt/homebrew/opt/r/bin/Rscript").exists() else shutil.which("Rscript")
        if not rscript:
            self.skipTest("Rscript unavailable")
        qc_r = str(RELEASE / "qc.R")
        script = f"""
source({json.dumps(qc_r)})
set.seed(1)
# 6 matched pairs (12 samples): P1=high nuclear rRNA, P2=shallow, P3=sex swap, P4=reversed, P5-P6=clean (P5 has 50% MT-RNR2)
units <- paste0("P", 1:6)
samples <- unlist(lapply(units, function(u) c(paste0(u, "_den"), paste0(u, "_num"))))
selected <- data.frame(
  sample = samples,
  label = rep(c("Before", "After"), 6),
  unit = rep(units, each = 2),
  group = rep(c("denominator", "numerator"), 6),
  stringsAsFactors = FALSE
)
genes <- c("RNA28SN5", "MT-RNR2", "XIST", "RPS4Y1", paste0("G", 1:60))
mat <- matrix(50000L, nrow = length(genes), ncol = length(samples), dimnames = list(genes, samples))
# Baseline expression shift (positive on G1..G30, negative on G31..G60)
for (u in units) {{
  s_den <- paste0(u, "_den"); s_num <- paste0(u, "_num")
  mat[paste0("G", 1:30), s_num] <- 180000L
  mat[paste0("G", 31:60), s_num] <- 15000L
  # Default clean male sex markers & low rRNA
  mat["RNA28SN5", c(s_den, s_num)] <- 5000L
  mat["MT-RNR2", c(s_den, s_num)] <- 5000L
  mat["XIST", c(s_den, s_num)] <- 0L
  mat["RPS4Y1", c(s_den, s_num)] <- 3000L
}}
# P1: severe nuclear rRNA failure (~85% nuclear rRNA)
mat["RNA28SN5", "P1_num"] <- 30000000L
# P2: shallow library (< 3M total counts)
mat[, "P2_num"] <- as.integer(round(mat[, "P2_num"] * 0.1))
# P3: cross-sex swap (den male, num female)
mat["XIST", "P3_num"] <- 5000L
mat["RPS4Y1", "P3_num"] <- 0L
# P4: reversed direction on treatment genes
mat[paste0("G", 1:30), "P4_num"] <- 15000L
mat[paste0("G", 31:60), "P4_num"] <- 180000L
# P5: clean skeletal-muscle-like high MT-RNR2 (~50% MT-RNR2, ~0% nuclear rRNA) -> must NOT flag high_rrna
mat["MT-RNR2", c("P5_den", "P5_num")] <- 5000000L

sq <- compute_sample_qc_metrics(mat, selected)
expr <- log2(edgeR::cpm(mat) + 1)
pca <- prcomp(t(expr), rank. = 2L)
pca_df <- data.frame(sample = samples, unit = selected$unit, role = selected$group,
                     PC1 = pca$x[, 1], PC2 = pca$x[, 2], stringsAsFactors = FALSE)
pq <- compute_pair_qc_metrics(expr, pca_df, sq, selected)
cat(jsonlite::toJSON(setNames(as.list(pq$qc_flag), pq$unit), auto_unbox = TRUE))
"""
        proc = subprocess.run([rscript, "-e", script], capture_output=True, text=True)
        if proc.returncode != 0 and "there is no package called" in proc.stderr:
            self.skipTest("R dependencies unavailable in system R")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        flags = json.loads(proc.stdout.strip())
        self.assertIn("high_rrna", flags["P1"])
        self.assertIn("shallow_library", flags["P2"])
        self.assertIn("sex_discordant", flags["P3"])
        self.assertIn("reversed_pair", flags["P4"])
        self.assertEqual(flags["P5"], "ok")
        self.assertEqual(flags["P6"], "ok")


if __name__ == "__main__":
    unittest.main()

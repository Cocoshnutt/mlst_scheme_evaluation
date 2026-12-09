"""Exercise intrinsic notebook run gates and download with a synthetic scheme."""

import io
import json
import tempfile
import unittest
import zipfile
from pathlib import Path
from unittest.mock import patch

import marimo as mo

from notebooks.intrinsic import app
from scheme.alignment import LocusAlignmentStatistics, SchemeAlignmentAnalysis
from scheme.bsr import (
    AlleleBlastScoreRatio,
    InterLocusBlastScoreRatio,
    LocusRepresentativeBsrMeasurements,
    SchemeRepresentativeBsrAnalysis,
)
from scheme.export import _sha256_file
from scheme.similarity import CrossLocusSimilarityMatch, SchemeSimilarityAnalysis


class IntrinsicNotebookWorkflowTest(unittest.TestCase):
    def test_selection_runs_static_checks_and_exports_only_available_stages(
        self,
    ) -> None:
        # Avoid replacing dataclasses imported by other tests in this process.
        self.enterContext(patch("importlib.reload", side_effect=lambda module: module))
        extract = self.enterContext(patch("scheme.cache.cache_archive"))
        align = self.enterContext(
            patch("scheme.alignment.get_scheme_alignment_analysis")
        )
        similarity = self.enterContext(
            patch("scheme.similarity.get_scheme_similarity_analysis")
        )
        coverage = self.enterContext(
            patch("scheme.bsr.get_scheme_representative_bsr_analysis")
        )
        download = self.enterContext(patch.object(mo, "download", wraps=mo.download))
        archive_digest = self.enterContext(
            patch("scheme.export._sha256_file", wraps=_sha256_file)
        )

        _, definitions = app.run()
        self.assertNotIn("scheme_path", definitions)
        extract.assert_not_called()
        download.assert_not_called()

        # The app records archive paths relative to its repository root.
        root = Path(__file__).resolve().parents[1]
        work = Path(self.enterContext(tempfile.TemporaryDirectory(dir=root)))
        archive = work / "fixture.tar.gz"
        archive.write_bytes(b"synthetic archive bytes")
        extracted = work / "scheme"
        extracted.mkdir()
        (extracted / "locus_a.fasta").write_text(
            ">a\nATGAAATAA\n>b\nATGCCCTAA\n", encoding="utf-8"
        )
        (extracted / "locus_b.fasta").write_text(">c\nATGAAGTAA\n", encoding="utf-8")
        extract.return_value = extracted

        original_dropdown = mo.ui.dropdown

        def selected_dropdown(*args, **kwargs):
            if kwargs.get("label") == "Scheme archive":
                kwargs.update(
                    options={"Synthetic scheme": archive}, value="Synthetic scheme"
                )
            return original_dropdown(*args, **kwargs)

        with patch.object(mo.ui, "dropdown", side_effect=selected_dropdown):
            outputs, definitions = app.run()

        rendered = "\n".join(getattr(output, "text", "") for output in outputs)
        headings = (
            "1. Choose a scheme",
            "2. Review the basics",
            "3. Run optional checks",
            "4. Download",
        )
        positions = [rendered.index(heading) for heading in headings]
        self.assertEqual(positions, sorted(positions))
        for panel in ("More views", "Advanced settings", "Run provenance"):
            self.assertRegex(
                rendered, rf"<marimo-accordion[^>]*{panel}[^>]*data-expanded='\[\]'"
            )
        self.assertEqual(definitions["scheme_information"].locus_count, 2)
        align.assert_not_called()
        similarity.assert_not_called()
        coverage.assert_not_called()
        archive_digest.assert_not_called()
        download.assert_called_once()
        with zipfile.ZipFile(io.BytesIO(download.call_args.kwargs["data"]())) as bundle:
            manifest = json.loads(bundle.read("manifest.json"))
            self.assertEqual(manifest["stage_status"]["static"], "complete")
            self.assertEqual(manifest["stage_status"]["alignment"], "not_run")
            self.assertIn("input_provenance.json", bundle.namelist())

        align.return_value = SchemeAlignmentAnalysis(
            mafft_version="test MAFFT",
            alignment_method_identifier="test alignment",
            locus_statistics=(
                LocusAlignmentStatistics(
                    locus_name="locus_a",
                    total_allele_count=2,
                    nucleotide_aligned_sequence_count=2,
                    nucleotide_excluded_sequence_count=0,
                    nucleotide_alignment_status="failed",
                    nucleotide_alignment_length=None,
                    nucleotide_gap_character_count=0,
                    nucleotide_gap_proportion_percentage=None,
                    nucleotide_callable_site_count=None,
                    nucleotide_polymorphic_site_count=None,
                    nucleotide_polymorphic_site_percentage=None,
                    nucleotide_alignment_error="test failure",
                    amino_acid_aligned_sequence_count=0,
                    amino_acid_excluded_sequence_count=2,
                    amino_acid_alignment_status="insufficient_sequences",
                    amino_acid_alignment_length=None,
                    amino_acid_gap_character_count=0,
                    amino_acid_gap_proportion_percentage=None,
                    amino_acid_alignment_error=None,
                ),
            ),
        )
        original_button = mo.ui.run_button

        def run_check(label_prefix):
            def run_button(*args, **kwargs):
                button = original_button(*args, **kwargs)
                if kwargs.get("label", "").lower().startswith(label_prefix):
                    button._update(1)
                return button

            download.reset_mock()
            with (
                patch.object(mo.ui, "dropdown", side_effect=selected_dropdown),
                patch.object(mo.ui, "run_button", side_effect=run_button),
            ):
                return app.run()[1]

        definitions = run_check("run alignment")

        align.assert_called_once()
        self.assertEqual(align.call_args.args, (extracted,))
        similarity.assert_not_called()
        coverage.assert_not_called()
        summary = definitions["scheme_alignment_summary"]
        self.assertEqual(summary.nucleotide_failed_locus_count, 1)
        self.assertEqual(summary.amino_acid_unavailable_locus_count, 1)
        download.assert_called_once()
        with zipfile.ZipFile(io.BytesIO(download.call_args.kwargs["data"]())) as bundle:
            manifest = json.loads(bundle.read("manifest.json"))
            self.assertEqual(manifest["stage_status"]["alignment"], "complete")
            self.assertIn(b"test failure", bundle.read("alignment_loci.tsv"))

        similarity.return_value = SchemeSimilarityAnalysis(
            locus_count=2,
            nucleotide_selected_locus_count=2,
            amino_acid_selected_locus_count=2,
            nucleotide_possible_directed_pair_count=2,
            amino_acid_possible_directed_pair_count=2,
            matches=(
                CrossLocusSimilarityMatch(
                    sequence_level="amino_acid",
                    query_locus_name="locus_a",
                    subject_locus_name="locus_b",
                    query_allele_identifier="a",
                    subject_allele_identifier="c",
                    identity_percentage=100.0,
                    alignment_length=2,
                    query_coverage_percentage=100.0,
                    subject_coverage_percentage=100.0,
                    minimum_coverage_percentage=100.0,
                    raw_score=10.0,
                    blast_score_ratio=1.0,
                    nucleotide_subject_strand=None,
                ),
            ),
            blastn_version="test BLASTn",
            blastp_version="test BLASTp",
            method_identifier="test similarity",
            blast_evalue=1e-3,
            reused_from_cache=False,
        )
        coverage.return_value = SchemeRepresentativeBsrAnalysis(
            locus_measurements=(
                LocusRepresentativeBsrMeasurements(
                    locus_name="locus_a",
                    representative_allele_identifier="a",
                    representative_self_score=10.0,
                    total_allele_count=2,
                    valid_translated_allele_count=2,
                    allele_measurements=(
                        AlleleBlastScoreRatio("a", 1.0),
                        AlleleBlastScoreRatio("b", None),
                    ),
                ),
            ),
            inter_locus_measurements=(
                InterLocusBlastScoreRatio(
                    query_locus_name="locus_a",
                    subject_locus_name="locus_b",
                    representative_allele_identifier="a",
                    subject_allele_identifier="c",
                    raw_score=10.0,
                    blast_score_ratio=1.0,
                ),
            ),
            blastp_version="test BLASTp",
            method_identifier="test coverage",
            blast_evalue=1e-3,
            reused_from_cache=False,
        )
        align.reset_mock()
        run_check(("run all", "run complete"))
        align.assert_called_once()
        similarity.assert_called_once()
        coverage.assert_called_once()
        for check in (align, similarity, coverage):
            self.assertEqual(check.call_args.args, (extracted,))
        download.assert_called_once()
        with zipfile.ZipFile(io.BytesIO(download.call_args.kwargs["data"]())) as bundle:
            manifest = json.loads(bundle.read("manifest.json"))
            self.assertEqual(set(manifest["stage_status"].values()), {"complete"})

        similarity.side_effect = RuntimeError("tool could not finish")
        definitions = run_check(("run all", "run complete"))
        self.assertIsNone(definitions["scheme_similarity_analysis"])
        self.assertIsNotNone(definitions["scheme_representative_bsr_analysis"])
        download.assert_called_once()
        with zipfile.ZipFile(io.BytesIO(download.call_args.kwargs["data"]())) as bundle:
            manifest = json.loads(bundle.read("manifest.json"))
            self.assertEqual(manifest["stage_status"]["similarity"], "not_run")
            self.assertEqual(manifest["stage_status"]["representative_bsr"], "complete")

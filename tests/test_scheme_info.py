"""Tests for scheme-wide nucleotide-composition statistics."""

import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from scheme import static_analysis
from scheme.info import (
    SCHEME_INFORMATION_CACHE_FILENAME,
    SCHEME_INFORMATION_CACHE_FILENAMES,
    SCHEME_INFORMATION_CACHE_VERSION,
    count_nucleotide_base_composition,
    get_scheme_information,
)


class NucleotideBaseCompositionTest(unittest.TestCase):
    """Test the canonical-base GC-content definition."""

    def test_whitespace_case_and_noncanonical_characters_are_handled(self) -> None:
        """Ignore whitespace and exclude ambiguous characters from the denominator."""
        nucleotide_base_composition = count_nucleotide_base_composition(
            "aC gT\nN-"
        )

        self.assertEqual(
            nucleotide_base_composition.guanine_cytosine_base_count,
            2,
        )
        self.assertEqual(
            nucleotide_base_composition.canonical_nucleotide_base_count,
            4,
        )
        self.assertEqual(
            nucleotide_base_composition.excluded_nucleotide_base_count,
            2,
        )
        self.assertEqual(
            nucleotide_base_composition.guanine_cytosine_content_percentage,
            50.0,
        )

    def test_no_canonical_bases_has_unavailable_percentage(self) -> None:
        """Do not represent an undefined GC denominator as zero percent."""
        nucleotide_base_composition = count_nucleotide_base_composition("NN--")

        self.assertIsNone(
            nucleotide_base_composition.guanine_cytosine_content_percentage
        )
        self.assertEqual(
            nucleotide_base_composition.excluded_nucleotide_base_count,
            4,
        )


class SchemeGuanineCytosineContentTest(unittest.TestCase):
    """Test pooled scheme-wide GC content and cache reuse."""

    def test_scheme_content_pools_canonical_bases_across_loci(self) -> None:
        """Weight the scheme value by bases instead of averaging locus values."""
        with tempfile.TemporaryDirectory() as temporary_directory:
            scheme_directory_path = Path(temporary_directory)
            (scheme_directory_path / "first.fasta").write_text(
                ">allele_1\nACGTNN\n>allele_2\nGG\n",
                encoding="utf-8",
            )
            (scheme_directory_path / "second.fasta").write_text(
                ">allele_1\nAAAA\n",
                encoding="utf-8",
            )

            scheme_information = get_scheme_information(scheme_directory_path)

        self.assertEqual(scheme_information.canonical_nucleotide_base_count, 10)
        self.assertEqual(scheme_information.excluded_nucleotide_base_count, 2)
        self.assertEqual(scheme_information.guanine_cytosine_content_percentage, 40.0)

    def test_cached_composition_is_reused_without_rescanning_fasta(self) -> None:
        """Persist raw base counts so later summary requests stay inexpensive."""
        with tempfile.TemporaryDirectory() as temporary_directory:
            scheme_directory_path = Path(temporary_directory)
            (scheme_directory_path / "cached.fasta").write_text(
                ">allele_1\nACGTN\n",
                encoding="utf-8",
            )
            get_scheme_information(scheme_directory_path)
            legacy_cache_file_path = (
                scheme_directory_path / SCHEME_INFORMATION_CACHE_FILENAMES[1]
            )
            (scheme_directory_path / SCHEME_INFORMATION_CACHE_FILENAME).replace(
                legacy_cache_file_path
            )

            with patch.object(
                static_analysis,
                "get_shared_scheme_static_analysis",
                side_effect=AssertionError("FASTA should not be rescanned"),
            ):
                cached_scheme_information = get_scheme_information(
                    scheme_directory_path,
                    minimum_sequence_length=100,
                )

            cached_data = json.loads(
                legacy_cache_file_path.read_text(encoding="utf-8")
            )

        self.assertEqual(cached_scheme_information.canonical_nucleotide_base_count, 4)
        self.assertEqual(cached_scheme_information.excluded_nucleotide_base_count, 1)
        self.assertEqual(cached_data["cache_version"], SCHEME_INFORMATION_CACHE_VERSION)
        self.assertEqual(cached_data["guanine_cytosine_base_count"], 2)


if __name__ == "__main__":
    unittest.main()

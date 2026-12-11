"""Calculate and cache chewBBACA-style allele information per locus.

This library analyzes every FASTA locus in an extracted MLST scheme and
returns the integrity and diversity fields used by the chewBBACA Scheme
Evaluator allele-analysis table. Static sequence metrics and allele lengths are
stored inside the extracted scheme. Changing the minimum allele length
therefore recalculates only the per-locus short-allele counts and does not
reread FASTA sequences.

The public :func:`get_scheme_allele_information` function is intended for the
Marimo table in ``notebooks/intrinsic.py`` and can also be imported by other
Python code.
"""

import argparse
import json
from dataclasses import asdict, dataclass
from pathlib import Path

from .cache_io import write_json_atomically
from .fasta import (
    create_fasta_source_signature,
    find_locus_fasta_paths,
    resolve_scheme_directory_path,
)
from .sequence import (
    CODON_TO_AMINO_ACID,
    AlleleSequenceValidation,
    evaluate_allele_strands,
)

SCHEME_ALLELE_INFORMATION_CACHE_FILENAME = ".scheme-allele-information-cache.json"
SCHEME_ALLELE_INFORMATION_CACHE_FILENAMES = (
    SCHEME_ALLELE_INFORMATION_CACHE_FILENAME,
)
SCHEME_ALLELE_INFORMATION_CACHE_VERSION = 7

__all__ = [
    "CODON_TO_AMINO_ACID",
    "SCHEME_ALLELE_INFORMATION_CACHE_FILENAME",
    "SCHEME_ALLELE_INFORMATION_CACHE_FILENAMES",
    "SCHEME_ALLELE_INFORMATION_CACHE_VERSION",
    "LocusAlleleInformation",
    "get_scheme_allele_information",
]


@dataclass(frozen=True)
class LocusAlleleInformation:
    """Integrity and diversity metrics for one locus.

    Attributes:
        locus_name: Scheme-relative locus name without a FASTA suffix.
        total_allele_count: Total number of FASTA records in the locus. Each
            record is treated as one nucleotide allele because the current
            scheme collection is expected to contain distinct allele records.
        valid_allele_count: Alleles satisfying every coding-sequence rule.
        invalid_allele_count: Sum of the four invalidity category counts.
        validated_allele_proportion: Valid alleles divided by total alleles.
        distinct_protein_allele_count: Unique protein sequences translated
            from valid allele sequences. Synonymous nucleotide alleles that
            encode the same protein contribute one distinct translation.
        incomplete_orf_allele_count: Alleles whose size is not divisible by
            three.
        ambiguous_bases_allele_count: Alleles containing non-ACGT bases.
        missing_start_or_stop_codon_allele_count: Alleles missing a recognized
            start codon, terminal stop codon, or both.
        in_frame_stop_codon_allele_count: Alleles with a stop codon before the
            terminal codon.
        alleles_below_minimum_length_count: Alleles shorter than
            ``minimum_sequence_length``.
        minimum_sequence_length: Minimum length used for the short-allele
            count, in nucleotides.
        alleles_below_mode_threshold_count: Alleles strictly below 80% of the
            locus's modal allele length.
        alleles_above_mode_threshold_count: Alleles strictly above 120% of the
            locus's modal allele length.
    """

    locus_name: str
    total_allele_count: int
    valid_allele_count: int
    invalid_allele_count: int
    validated_allele_proportion: float
    distinct_protein_allele_count: int
    incomplete_orf_allele_count: int
    ambiguous_bases_allele_count: int
    missing_start_or_stop_codon_allele_count: int
    in_frame_stop_codon_allele_count: int
    alleles_below_minimum_length_count: int
    minimum_sequence_length: int
    alleles_below_mode_threshold_count: int
    alleles_above_mode_threshold_count: int


_AlleleSequenceValidation = AlleleSequenceValidation


@dataclass(frozen=True)
class _CachedLocusAlleleInformation:
    """Static per-locus metrics and lengths stored in the persistent cache."""

    locus_name: str
    total_allele_count: int
    valid_allele_count: int
    distinct_protein_allele_count: int
    incomplete_orf_allele_count: int
    ambiguous_bases_allele_count: int
    missing_start_or_stop_codon_allele_count: int
    in_frame_stop_codon_allele_count: int
    alleles_below_mode_threshold_count: int
    alleles_above_mode_threshold_count: int
    allele_lengths: tuple[int, ...]

    @property
    def invalid_allele_count(self) -> int:
        """Return the sum of all four invalidity category counts."""
        return (
            self.incomplete_orf_allele_count
            + self.ambiguous_bases_allele_count
            + self.missing_start_or_stop_codon_allele_count
            + self.in_frame_stop_codon_allele_count
        )


@dataclass(frozen=True)
class _CachedSchemeAlleleAnalysis:
    """Complete threshold-independent allele analysis stored in one cache."""

    locus_information: tuple[_CachedLocusAlleleInformation, ...]


_resolve_scheme_directory_path = resolve_scheme_directory_path
_find_allele_file_paths = find_locus_fasta_paths
def _evaluate_allele_sequence(normalized_allele_sequence: str) -> AlleleSequenceValidation:
    return evaluate_allele_strands(normalized_allele_sequence)[1]
_create_source_signature = create_fasta_source_signature


def _read_cached_analysis(
    scheme_directory_path: Path,
    source_signature: tuple[tuple[str, int, int], ...],
) -> _CachedSchemeAlleleAnalysis | None:
    """Read a compatible cached allele analysis, or return ``None``."""
    cache_file_path = (
        scheme_directory_path / SCHEME_ALLELE_INFORMATION_CACHE_FILENAME
    )
    try:
        cached_data = json.loads(cache_file_path.read_text(encoding="utf-8"))
        if (
            cached_data["cache_version"]
            != SCHEME_ALLELE_INFORMATION_CACHE_VERSION
        ):
            return None
        cached_source_signature = tuple(
            (str(relative_path), int(file_size), int(modification_time))
            for relative_path, file_size, modification_time in cached_data[
                "source_signature"
            ]
        )
        if cached_source_signature != source_signature:
            return None

        locus_information = tuple(
            _CachedLocusAlleleInformation(
                locus_name=str(locus_data["locus_name"]),
                total_allele_count=int(locus_data["total_allele_count"]),
                valid_allele_count=int(locus_data["valid_allele_count"]),
                distinct_protein_allele_count=int(
                    locus_data["distinct_protein_allele_count"]
                ),
                incomplete_orf_allele_count=int(
                    locus_data["incomplete_orf_allele_count"]
                ),
                ambiguous_bases_allele_count=int(
                    locus_data["ambiguous_bases_allele_count"]
                ),
                missing_start_or_stop_codon_allele_count=int(
                    locus_data["missing_start_or_stop_codon_allele_count"]
                ),
                in_frame_stop_codon_allele_count=int(
                    locus_data["in_frame_stop_codon_allele_count"]
                ),
                alleles_below_mode_threshold_count=int(
                    locus_data["alleles_below_mode_threshold_count"]
                ),
                alleles_above_mode_threshold_count=int(
                    locus_data["alleles_above_mode_threshold_count"]
                ),
                allele_lengths=tuple(
                    int(allele_length)
                    for allele_length in locus_data["allele_lengths"]
                ),
            )
            for locus_data in cached_data["locus_information"]
        )
    except (KeyError, OSError, TypeError, ValueError, json.JSONDecodeError):
        return None

    return _CachedSchemeAlleleAnalysis(
        locus_information=locus_information,
    )


def _write_cached_analysis(
    scheme_directory_path: Path,
    source_signature: tuple[tuple[str, int, int], ...],
    cached_analysis: _CachedSchemeAlleleAnalysis,
) -> None:
    """Atomically persist static allele-analysis results as JSON."""
    cached_data = {
        "cache_version": SCHEME_ALLELE_INFORMATION_CACHE_VERSION,
        "source_signature": source_signature,
        "locus_information": [
            asdict(locus_information_item)
            for locus_information_item in cached_analysis.locus_information
        ],
    }
    write_json_atomically(
        scheme_directory_path / SCHEME_ALLELE_INFORMATION_CACHE_FILENAME,
        cached_data,
    )


def _get_or_create_cached_analysis(
    scheme_directory_path: Path,
) -> _CachedSchemeAlleleAnalysis:
    """Return cached static metrics, scanning FASTA files only when needed."""
    allele_file_paths = _find_allele_file_paths(scheme_directory_path)
    source_signature = _create_source_signature(
        scheme_directory_path,
        allele_file_paths,
    )
    cached_analysis = _read_cached_analysis(
        scheme_directory_path,
        source_signature,
    )
    if cached_analysis is not None:
        return cached_analysis

    from .static_analysis import get_shared_scheme_static_analysis

    shared_static_analysis = get_shared_scheme_static_analysis(
        scheme_directory_path
    )
    cached_analysis = _CachedSchemeAlleleAnalysis(
        locus_information=tuple(
            _CachedLocusAlleleInformation(
                locus_name=locus_analysis.locus_name,
                total_allele_count=locus_analysis.allele_count,
                valid_allele_count=locus_analysis.valid_allele_count,
                distinct_protein_allele_count=(
                    locus_analysis.distinct_protein_allele_count
                ),
                incomplete_orf_allele_count=(
                    locus_analysis.incomplete_orf_allele_count
                ),
                ambiguous_bases_allele_count=(
                    locus_analysis.ambiguous_bases_allele_count
                ),
                missing_start_or_stop_codon_allele_count=(
                    locus_analysis.missing_start_or_stop_codon_allele_count
                ),
                in_frame_stop_codon_allele_count=(
                    locus_analysis.in_frame_stop_codon_allele_count
                ),
                alleles_below_mode_threshold_count=(
                    locus_analysis.alleles_below_mode_threshold_count
                ),
                alleles_above_mode_threshold_count=(
                    locus_analysis.alleles_above_mode_threshold_count
                ),
                allele_lengths=locus_analysis.allele_lengths,
            )
            for locus_analysis in shared_static_analysis.loci
        ),
    )
    try:
        _write_cached_analysis(
            scheme_directory_path,
            source_signature,
            cached_analysis,
        )
    except OSError:
        # Read-only scheme directories can still be analyzed without caching.
        pass
    return cached_analysis


def get_scheme_allele_information(
    scheme_directory_path: str | Path,
    minimum_sequence_length: int = 0,
) -> tuple[LocusAlleleInformation, ...]:
    """Return chewBBACA-style allele-analysis fields for every locus.

    Args:
        scheme_directory_path: Directory containing an extracted MLST scheme.
        minimum_sequence_length: Minimum accepted allele length in nucleotides.
            Only the short-allele counts depend on this value.

    Returns:
        Per-locus allele information ordered by scheme-relative FASTA path.

    Raises:
        FileNotFoundError: If ``scheme_directory_path`` does not exist.
        NotADirectoryError: If ``scheme_directory_path`` is not a directory.
        ValueError: If ``minimum_sequence_length`` is negative.
        OSError: If a FASTA file cannot be read or decompressed.
        UnicodeError: If a FASTA file is not valid UTF-8 text.
    """
    if minimum_sequence_length < 0:
        raise ValueError("minimum_sequence_length cannot be negative")

    resolved_scheme_directory_path = _resolve_scheme_directory_path(
        scheme_directory_path
    )
    cached_analysis = _get_or_create_cached_analysis(
        resolved_scheme_directory_path
    )
    return tuple(
        LocusAlleleInformation(
            locus_name=cached_locus_information.locus_name,
            total_allele_count=cached_locus_information.total_allele_count,
            valid_allele_count=cached_locus_information.valid_allele_count,
            invalid_allele_count=(
                cached_locus_information.invalid_allele_count
            ),
            validated_allele_proportion=(
                cached_locus_information.valid_allele_count
                / cached_locus_information.total_allele_count
                if cached_locus_information.total_allele_count
                else 0.0
            ),
            distinct_protein_allele_count=(
                cached_locus_information.distinct_protein_allele_count
            ),
            incomplete_orf_allele_count=(
                cached_locus_information.incomplete_orf_allele_count
            ),
            ambiguous_bases_allele_count=(
                cached_locus_information.ambiguous_bases_allele_count
            ),
            missing_start_or_stop_codon_allele_count=(
                cached_locus_information.missing_start_or_stop_codon_allele_count
            ),
            in_frame_stop_codon_allele_count=(
                cached_locus_information.in_frame_stop_codon_allele_count
            ),
            alleles_below_minimum_length_count=sum(
                allele_length < minimum_sequence_length
                for allele_length in cached_locus_information.allele_lengths
            ),
            minimum_sequence_length=minimum_sequence_length,
            alleles_below_mode_threshold_count=(
                cached_locus_information.alleles_below_mode_threshold_count
            ),
            alleles_above_mode_threshold_count=(
                cached_locus_information.alleles_above_mode_threshold_count
            ),
        )
        for cached_locus_information in cached_analysis.locus_information
    )


def _parse_non_negative_integer(argument_value: str) -> int:
    """Parse a non-negative integer command-line argument."""
    parsed_integer = int(argument_value)
    if parsed_integer < 0:
        raise argparse.ArgumentTypeError("value must be zero or greater")
    return parsed_integer


def main() -> None:
    """Print per-locus allele information as JSON."""
    argument_parser = argparse.ArgumentParser(
        description="Calculate per-locus allele information for an MLST scheme."
    )
    argument_parser.add_argument(
        "scheme_directory",
        type=Path,
        help="directory containing an extracted MLST scheme",
    )
    argument_parser.add_argument(
        "--ml",
        type=_parse_non_negative_integer,
        default=0,
        dest="minimum_sequence_length",
        metavar="BASE_PAIRS",
        help="minimum allele length in nucleotides (default: 0)",
    )
    command_line_arguments = argument_parser.parse_args()
    locus_information = get_scheme_allele_information(
        command_line_arguments.scheme_directory,
        minimum_sequence_length=command_line_arguments.minimum_sequence_length,
    )
    print(
        json.dumps(
            [asdict(locus_information_item) for locus_information_item in locus_information],
            indent=2,
            sort_keys=True,
        )
    )


if __name__ == "__main__":
    main()

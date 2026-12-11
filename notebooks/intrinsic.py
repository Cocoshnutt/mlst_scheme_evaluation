import marimo

__generated_with = "0.25.2"
app = marimo.App(width="full")


@app.cell
def _():
    import importlib as _importlib
    import sys as _sys
    from pathlib import Path

    repository_root_directory_path = Path(__file__).resolve().parents[1]
    _repository_root_text = str(repository_root_directory_path)
    if _repository_root_text not in _sys.path:
        _sys.path.insert(0, _repository_root_text)
    scheme_cache_root_directory_path = (
        repository_root_directory_path / ".cache" / "schemes"
    )

    import marimo as mo

    from scheme import alignment as _alignment
    from scheme import allele_info as _allele_info
    from scheme import blast as _blast
    from scheme import bsr as _bsr
    from scheme import cache as _cache
    from scheme import cache_io as _cache_io
    from scheme import charts as _charts
    from scheme import export as _export
    from scheme import fasta as _fasta
    from scheme import info as _info
    from scheme import overview as _overview
    from scheme import resources as _resources
    from scheme import selection as _selection
    from scheme import sequence as _sequence
    from scheme import similarity as _similarity
    from scheme import static_analysis as _static_analysis
    from scheme import stats as _stats

    _alignment_source_file = mo.watch.file(
        repository_root_directory_path / "scheme" / "alignment.py"
    )
    _allele_info_source_file = mo.watch.file(
        repository_root_directory_path / "scheme" / "allele_info.py"
    )
    _blast_source_file = mo.watch.file(
        repository_root_directory_path / "scheme" / "blast.py"
    )
    _bsr_source_file = mo.watch.file(
        repository_root_directory_path / "scheme" / "bsr.py"
    )
    _cache_source_file = mo.watch.file(
        repository_root_directory_path / "scheme" / "cache.py"
    )
    _cache_io_source_file = mo.watch.file(
        repository_root_directory_path / "scheme" / "cache_io.py"
    )
    _charts_source_file = mo.watch.file(
        repository_root_directory_path / "scheme" / "charts.py"
    )
    _export_source_file = mo.watch.file(
        repository_root_directory_path / "scheme" / "export.py"
    )
    _fasta_source_file = mo.watch.file(
        repository_root_directory_path / "scheme" / "fasta.py"
    )
    _info_source_file = mo.watch.file(
        repository_root_directory_path / "scheme" / "info.py"
    )
    _overview_source_file = mo.watch.file(
        repository_root_directory_path / "scheme" / "overview.py"
    )
    _resources_source_file = mo.watch.file(
        repository_root_directory_path / "scheme" / "resources.py"
    )
    _selection_source_file = mo.watch.file(
        repository_root_directory_path / "scheme" / "selection.py"
    )
    _sequence_source_file = mo.watch.file(
        repository_root_directory_path / "scheme" / "sequence.py"
    )
    _similarity_source_file = mo.watch.file(
        repository_root_directory_path / "scheme" / "similarity.py"
    )
    _static_analysis_source_file = mo.watch.file(
        repository_root_directory_path / "scheme" / "static_analysis.py"
    )
    _stats_source_file = mo.watch.file(
        repository_root_directory_path / "scheme" / "stats.py"
    )
    _alignment_source_file.read_bytes()
    _allele_info_source_file.read_bytes()
    _blast_source_file.read_bytes()
    _bsr_source_file.read_bytes()
    _cache_source_file.read_bytes()
    _cache_io_source_file.read_bytes()
    _charts_source_file.read_bytes()
    _export_source_file.read_bytes()
    _fasta_source_file.read_bytes()
    _info_source_file.read_bytes()
    _overview_source_file.read_bytes()
    _resources_source_file.read_bytes()
    _selection_source_file.read_bytes()
    _sequence_source_file.read_bytes()
    _similarity_source_file.read_bytes()
    _static_analysis_source_file.read_bytes()
    _stats_source_file.read_bytes()

    _cache = _importlib.reload(_cache)
    _cache_io = _importlib.reload(_cache_io)
    _charts = _importlib.reload(_charts)
    _fasta = _importlib.reload(_fasta)
    _sequence = _importlib.reload(_sequence)
    _selection = _importlib.reload(_selection)
    _info = _importlib.reload(_info)
    _allele_info = _importlib.reload(_allele_info)
    _stats = _importlib.reload(_stats)
    _static_analysis = _importlib.reload(_static_analysis)
    _resources = _importlib.reload(_resources)
    _alignment = _importlib.reload(_alignment)
    _blast = _importlib.reload(_blast)
    _similarity = _importlib.reload(_similarity)
    _bsr = _importlib.reload(_bsr)
    _overview = _importlib.reload(_overview)
    _export = _importlib.reload(_export)

    IntrinsicOperationalSettings = _export.IntrinsicOperationalSettings
    load_scheme_source_record = _export.load_scheme_source_record
    calculate_scheme_alignment_summary = _alignment.calculate_scheme_alignment_summary
    classify_representative_bsr_analysis = _bsr.classify_representative_bsr_analysis
    cache_archive = _cache.cache_archive
    clear_cache = _cache.clear_cache
    count_alleles_below_minimum_length = _info.count_alleles_below_minimum_length
    create_intrinsic_scheme_overview = _overview.create_intrinsic_scheme_overview
    create_intrinsic_evaluation_bundle = _export.create_intrinsic_evaluation_bundle
    intrinsic_evaluation_bundle_filename = _export.intrinsic_evaluation_bundle_filename
    create_scheme_statistics_charts = _charts.create_scheme_statistics_charts
    create_similarity_scatter_chart = _charts.create_similarity_scatter_chart
    default_amino_acid_gap_warning_threshold_percentage = (
        _alignment.DEFAULT_AMINO_ACID_GAP_WARNING_THRESHOLD_PERCENTAGE
    )
    default_alignment_strategy = _alignment.DEFAULT_ALIGNMENT_STRATEGY
    alignment_strategy_labels = _alignment.ALIGNMENT_STRATEGY_LABELS
    get_scheme_allele_information = _allele_info.get_scheme_allele_information
    get_scheme_information = _info.get_scheme_information
    get_scheme_alignment_analysis = _alignment.get_scheme_alignment_analysis
    get_scheme_representative_bsr_analysis = _bsr.get_scheme_representative_bsr_analysis
    get_scheme_similarity_analysis = _similarity.get_scheme_similarity_analysis
    classify_candidate_paralogous_locus_pairs = (
        _similarity.classify_candidate_paralogous_locus_pairs
    )
    CandidateParalogThresholds = _similarity.CandidateParalogThresholds
    default_candidate_paralog_amino_acid_identity_threshold_percentage = (
        _similarity.DEFAULT_CANDIDATE_PARALOG_AMINO_ACID_IDENTITY_THRESHOLD_PERCENTAGE
    )
    default_repeated_homology_nucleotide_identity_threshold_percentage = (
        _similarity.DEFAULT_REPEATED_HOMOLOGY_NUCLEOTIDE_IDENTITY_THRESHOLD_PERCENTAGE
    )
    default_repeated_homology_nucleotide_alignment_length_threshold = (
        _similarity.DEFAULT_REPEATED_HOMOLOGY_NUCLEOTIDE_ALIGNMENT_LENGTH_THRESHOLD
    )
    default_same_gene_blast_score_ratio_threshold = (
        _similarity.DEFAULT_SAME_GENE_BLAST_SCORE_RATIO_THRESHOLD
    )
    default_representative_bsr_threshold = (
        _bsr.DEFAULT_SAME_GENE_BLAST_SCORE_RATIO_THRESHOLD
    )
    default_frequent_peak_relative_threshold_percentage = (
        _stats.DEFAULT_FREQUENT_PEAK_RELATIVE_THRESHOLD_PERCENTAGE
    )
    available_cpu_count = _resources.get_available_cpu_count()
    default_worker_count = _resources.calculate_default_worker_count(
        available_cpu_count
    )
    get_scheme_statistics = _stats.get_scheme_statistics
    mafft_progress_output_stream = _sys.__stdout__ or _sys.stdout
    representative_bsr_progress_output_stream = _sys.__stdout__ or _sys.stdout
    similarity_progress_output_stream = _sys.__stdout__ or _sys.stdout
    analysis_cache_filename_groups = (
        _alignment.SCHEME_ALIGNMENT_CACHE_FILENAMES,
        _bsr.SCHEME_REPRESENTATIVE_BSR_CACHE_FILENAMES,
        (
            _info.SCHEME_INFORMATION_CACHE_FILENAMES
            + _static_analysis.SCHEME_STATIC_ANALYSIS_CACHE_FILENAMES
        ),
        _similarity.SCHEME_SIMILARITY_CACHE_FILENAMES,
        (
            _stats.SCHEME_STATISTICS_CACHE_FILENAMES
            + _static_analysis.SCHEME_STATIC_ANALYSIS_CACHE_FILENAMES
        ),
        (
            _allele_info.SCHEME_ALLELE_INFORMATION_CACHE_FILENAMES
            + _static_analysis.SCHEME_STATIC_ANALYSIS_CACHE_FILENAMES
        ),
    )

    return (
        CandidateParalogThresholds,
        IntrinsicOperationalSettings,
        alignment_strategy_labels,
        analysis_cache_filename_groups,
        available_cpu_count,
        calculate_scheme_alignment_summary,
        cache_archive,
        classify_candidate_paralogous_locus_pairs,
        classify_representative_bsr_analysis,
        clear_cache,
        count_alleles_below_minimum_length,
        create_intrinsic_evaluation_bundle,
        create_intrinsic_scheme_overview,
        load_scheme_source_record,
        create_scheme_statistics_charts,
        create_similarity_scatter_chart,
        default_candidate_paralog_amino_acid_identity_threshold_percentage,
        default_amino_acid_gap_warning_threshold_percentage,
        default_alignment_strategy,
        default_frequent_peak_relative_threshold_percentage,
        default_worker_count,
        default_repeated_homology_nucleotide_alignment_length_threshold,
        default_repeated_homology_nucleotide_identity_threshold_percentage,
        default_representative_bsr_threshold,
        default_same_gene_blast_score_ratio_threshold,
        get_scheme_allele_information,
        get_scheme_alignment_analysis,
        get_scheme_information,
        get_scheme_representative_bsr_analysis,
        get_scheme_similarity_analysis,
        get_scheme_statistics,
        intrinsic_evaluation_bundle_filename,
        mafft_progress_output_stream,
        mo,
        representative_bsr_progress_output_stream,
        repository_root_directory_path,
        scheme_cache_root_directory_path,
        similarity_progress_output_stream,
    )


@app.cell(hide_code=True)
def _(mo):
    mo.Html(r"""
    <style>
    @import url("https://fonts.googleapis.com/css2?family=Inter:wght@400;500;600;700&display=swap");

    :root,
    .marimo {
        --marimo-text-font: "Inter", sans-serif;
        --marimo-heading-font: "Inter", sans-serif;
    }
    </style>
    """)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # Scheme Evaluation

    A typing scheme lists DNA regions to compare (*loci*) and the known
    sequence versions at each region (*alleles*). This notebook checks what's
    in the scheme, not how well it types new genomes. Basic results appear
    after you select a scheme. Run the optional analyses to compare sequences
    within or between loci. For technical details, open **Run provenance** or
    download the results bundle.
    """)


@app.cell
def _(mo):
    get_scheme_reset, set_scheme_reset = mo.state(0)
    return get_scheme_reset, set_scheme_reset


@app.cell
def _(get_scheme_reset, mo, repository_root_directory_path):
    get_scheme_reset()
    scheme_paths = sorted(
        archive_file_path
        for archive_file_path in (repository_root_directory_path / "archive").rglob(
            "*.tar.*"
        )
        if "BUSCO_bac" not in archive_file_path.parts
    )
    scheme_options = {
        archive_file_path.relative_to(repository_root_directory_path).as_posix(): (
            archive_file_path
        )
        for archive_file_path in scheme_paths
    }

    scheme = mo.ui.dropdown(
        options=scheme_options,
        label="Scheme archive",
        searchable=True,
    )
    mo.vstack([mo.md("## 1. Choose a scheme"), scheme])
    return (scheme,)


@app.cell
def _(
    analysis_cache_filename_groups,
    cache_archive,
    mo,
    scheme,
    scheme_cache_root_directory_path,
):
    mo.stop(scheme.value is None, mo.md("Select a scheme archive to continue."))

    with mo.status.spinner(
        title="Loading selected scheme archive",
    ):
        scheme_path = cache_archive(
            scheme.value,
            scheme_cache_root_directory_path,
        )
    unavailable_analysis_cache_count = sum(
        not any(
            (scheme_path / cache_filename).is_file()
            for cache_filename in cache_filename_group
        )
        for cache_filename_group in analysis_cache_filename_groups
    )
    return scheme_path, unavailable_analysis_cache_count


@app.cell(hide_code=True)
def _(mo, unavailable_analysis_cache_count):
    if unavailable_analysis_cache_count:
        mo.output.append(
            mo.callout(
                "First-time calculations may take longer. Basic results load "
                "automatically. Alignment and similarity checks only run when "
                "you request them.",
                kind="warn",
            )
        )


@app.cell
def _(mo):
    minimum_sequence_length_input = mo.ui.number(
        start=0,
        step=1,
        value=0,
        debounce=True,
        label="Minimum allele length (bp)",
    )
    return (minimum_sequence_length_input,)


@app.cell
def _(get_scheme_information, mo, scheme_path):
    with mo.status.spinner(
        title="Calculating scheme summary",
        subtitle=(
            "Loading the shared static analysis or scanning every allele record once."
        ),
    ):
        scheme_information = get_scheme_information(scheme_path)
    return (scheme_information,)


@app.cell
def _(
    count_alleles_below_minimum_length,
    minimum_sequence_length_input,
    scheme_information,
    scheme_path,
):
    minimum_sequence_length = int(minimum_sequence_length_input.value or 0)
    alleles_below_minimum_length_count = count_alleles_below_minimum_length(
        scheme_path,
        minimum_sequence_length=minimum_sequence_length,
    )
    return alleles_below_minimum_length_count, minimum_sequence_length


@app.cell
def _(
    candidate_paralog_analysis,
    create_intrinsic_scheme_overview,
    frequent_peak_relative_threshold_percentage,
    locus_statistics,
    minimum_sequence_length,
    representative_bsr_classification,
    scheme_alignment_analysis,
    scheme_alignment_summary,
    scheme_allele_information,
    scheme_information,
    scheme_representative_bsr_analysis,
    scheme_similarity_analysis,
    alleles_below_minimum_length_count,
):
    intrinsic_scheme_overview = create_intrinsic_scheme_overview(
        scheme_information=scheme_information,
        locus_statistics=locus_statistics,
        scheme_allele_information=scheme_allele_information,
        minimum_sequence_length=minimum_sequence_length,
        alleles_below_minimum_length_count=(alleles_below_minimum_length_count),
        frequent_peak_relative_threshold_percentage=(
            frequent_peak_relative_threshold_percentage
        ),
        scheme_alignment_analysis=scheme_alignment_analysis,
        scheme_alignment_summary=scheme_alignment_summary,
        scheme_similarity_analysis=scheme_similarity_analysis,
        candidate_paralog_analysis=candidate_paralog_analysis,
        scheme_representative_bsr_analysis=(scheme_representative_bsr_analysis),
        representative_bsr_classification=(representative_bsr_classification),
    )
    return (intrinsic_scheme_overview,)


@app.cell(hide_code=True)
def _(intrinsic_scheme_overview, mo):
    _static = intrinsic_scheme_overview.static
    _scheme = _static.scheme_information
    _gc = _scheme.guanine_cytosine_content_percentage
    _minimum_length_note = (
        f"**Custom length cutoff:** {_static.alleles_below_minimum_length_count:,} "
        f"records in {_static.short_allele_locus_count:,} loci are shorter than "
        f"{_static.minimum_sequence_length:,} bp."
        if _static.minimum_sequence_length
        else ""
    )
    mo.md(f"""
    ## 2. Review the basics

    **{_scheme.locus_count:,} loci** · **{_scheme.allele_count:,} allele records** ·
    **{_static.no_valid_allele_locus_count:,} loci without a valid coding allele** ·
    **{_static.length_outlier_locus_count:,} loci with unusual lengths**

    **Pooled GC:** {f"{_gc:.2f}%" if _gc is not None else "unavailable (no A/C/G/T bases)"}.
    **Length outliers:** {_scheme.alleles_below_locus_mode_threshold_count:,}
    allele records below 80% of their locus's most common length and
    {_scheme.alleles_above_locus_mode_threshold_count:,} above 120%.
    {_minimum_length_note}

    Use a table's column menu for supporting measurements, or download the full ZIP.
    """)


@app.cell(hide_code=True)
def _(
    default_frequent_peak_relative_threshold_percentage,
    mo,
    scheme_information,
):
    frequent_peak_relative_threshold_input = mo.ui.number(
        start=0,
        stop=100,
        step=0.1,
        value=default_frequent_peak_relative_threshold_percentage,
        debounce=True,
        label="Frequent peak minimum relative height (%)",
    )
    return (frequent_peak_relative_threshold_input,)


@app.cell
def _(
    create_scheme_statistics_charts,
    frequent_peak_relative_threshold_input,
    get_scheme_statistics,
    mo,
    scheme_path,
):
    with mo.status.spinner(
        title="Calculating locus statistics",
        subtitle="Loading per-locus allele-count and length distributions.",
    ):
        frequent_peak_relative_threshold_percentage = float(
            frequent_peak_relative_threshold_input.value
        )
        locus_statistics = get_scheme_statistics(
            scheme_path,
            frequent_peak_relative_threshold_percentage=(
                frequent_peak_relative_threshold_percentage
            ),
        )
        scheme_statistics_charts = create_scheme_statistics_charts(locus_statistics)
    return (
        frequent_peak_relative_threshold_percentage,
        locus_statistics,
        scheme_statistics_charts,
    )


@app.cell(hide_code=True)
def _(
    frequent_peak_relative_threshold_percentage,
    locus_statistics,
    mo,
    scheme_statistics_charts,
):
    total_alleles_chart = mo.ui.altair_chart(
        scheme_statistics_charts.total_alleles_chart,
        chart_selection=False,
        legend_selection=False,
    )
    allele_mode_size_chart = mo.ui.altair_chart(
        scheme_statistics_charts.allele_mode_size_chart,
        chart_selection=False,
        legend_selection=False,
    )
    locus_statistics_chart = mo.ui.altair_chart(
        scheme_statistics_charts.locus_statistics_chart,
        chart_selection=False,
        legend_selection=False,
    )
    allele_size_variation_chart = mo.ui.altair_chart(
        scheme_statistics_charts.allele_size_variation_chart,
        chart_selection=False,
        legend_selection=False,
    )
    guanine_cytosine_content_chart = mo.ui.altair_chart(
        scheme_statistics_charts.guanine_cytosine_content_chart,
        chart_selection=False,
        legend_selection=False,
    )
    _length_distribution_categories = (
        "Empty",
        "Single-mode",
        "Single-mode with outliers",
        "Multimodal",
        "Multimodal with outliers",
    )
    _category_counts = {
        category: sum(
            locus_information.length_distribution_category == category
            for locus_information in locus_statistics
        )
        for category in _length_distribution_categories
    }
    _maximum_length_value_preview_count = 10

    def _format_length_value_preview(formatted_values):
        _visible_values = formatted_values[:_maximum_length_value_preview_count]
        _preview = "; ".join(_visible_values)
        if len(_visible_values) < len(formatted_values):
            _preview += (
                f" … (showing {len(_visible_values)} of {len(formatted_values):,})"
            )
        return _preview or None

    _locus_length_distribution_rows = [
        {
            "Locus": locus_information.locus_name,
            "Allele records": locus_information.allele_count,
            "Mean Length (bp)": (
                round(locus_information.mean_allele_length, 3)
                if locus_information.mean_allele_length is not None
                else None
            ),
            "Common length (bp)": locus_information.modal_allele_length,
            "Tied Mode Count": len(locus_information.modal_allele_lengths),
            "Tied Modes Preview (bp)": _format_length_value_preview(
                [
                    f"{allele_length:,}"
                    for allele_length in locus_information.modal_allele_lengths
                ]
            ),
            "Frequent Peak Count": len(locus_information.frequent_allele_length_peaks),
            "Frequent Peaks Preview": _format_length_value_preview(
                [
                    f"{peak.allele_length:,} bp: {peak.allele_count:,} "
                    f"({peak.allele_percentage:.2f}%)"
                    for peak in sorted(
                        locus_information.frequent_allele_length_peaks,
                        key=lambda peak: (
                            -peak.allele_count,
                            peak.allele_length,
                        ),
                    )
                ]
            ),
            "Below 80%": (locus_information.alleles_below_mode_threshold_count),
            "Above 120%": (locus_information.alleles_above_mode_threshold_count),
            "Length Distribution Category": (
                locus_information.length_distribution_category
            ),
            "GC %": (
                round(
                    locus_information.guanine_cytosine_content_percentage,
                    3,
                )
                if locus_information.guanine_cytosine_content_percentage is not None
                else None
            ),
            "Canonical Bases": (locus_information.canonical_nucleotide_base_count),
            "Excluded Noncanonical Bases": (
                locus_information.excluded_nucleotide_base_count
            ),
        }
        for locus_information in locus_statistics
    ]
    if _locus_length_distribution_rows:
        locus_length_distribution_table = mo.ui.table(
            _locus_length_distribution_rows,
            label=(
                "Table 1. Allele lengths and DNA composition by locus. Compare "
                "typical lengths, unusually short or long alleles, and the share "
                "of DNA bases that are G or C."
            ),
            visible_columns=[
                "Locus",
                "Allele records",
                "Common length (bp)",
                "Below 80%",
                "Above 120%",
                "GC %",
            ],
            column_widths={
                "Locus": 190,
                "Allele records": 110,
                "Common length (bp)": 150,
                "Below 80%": 95,
                "Above 120%": 95,
                "GC %": 85,
            },
            pagination=True,
            page_size=50,
            selection=None,
            show_column_summaries=False,
            show_data_types=False,
            freeze_columns_left=["Locus"],
            text_justify_columns={
                column_name: "right"
                for column_name in (
                    "Allele records",
                    "Mean Length (bp)",
                    "Common length (bp)",
                    "Tied Mode Count",
                    "Frequent Peak Count",
                    "Below 80%",
                    "Above 120%",
                    "GC %",
                    "Canonical Bases",
                    "Excluded Noncanonical Bases",
                )
            },
            header_tooltip={
                "Mean Length (bp)": (
                    "Arithmetic mean across every allele record in the locus."
                ),
                "Common length (bp)": (
                    "Shortest length among all lengths tied for the highest frequency."
                ),
                "Tied Mode Count": (
                    "Number of exact allele lengths tied for the highest frequency."
                ),
                "Tied Modes Preview (bp)": (
                    "Up to ten tied modes in ascending order. The full count "
                    "is reported separately."
                ),
                "Frequent Peak Count": (
                    "Number of exact lengths meeting the selected percentage "
                    "of the dominant length count."
                ),
                "Frequent Peaks Preview": (
                    "Exact lengths meeting the selected percentage of the "
                    "dominant length count, ordered by count then length. Up "
                    "to ten values are shown."
                ),
                "Length Distribution Category": (
                    "Single-mode or multimodal under the selected peak rule, "
                    "plus whether strict 80/120% modal-length outliers exist."
                ),
                "GC %": (
                    "Pooled (G + C) / (A + C + G + T) across every allele "
                    "record in the locus."
                ),
                "Canonical Bases": (
                    "A/C/G/T bases used as the locus GC-content denominator."
                ),
                "Excluded Noncanonical Bases": (
                    "Non-whitespace characters excluded from the GC-content "
                    "denominator because they are not A, C, G, or T."
                ),
            },
            show_search=True,
            show_download=False,
            max_columns=None,
            max_height=600,
        )
    else:
        locus_length_distribution_table = mo.callout(
            "No locus FASTA files are available for the length-distribution table.",
            kind="info",
        )
    mo.vstack(
        [
            mo.md(f"""
        ### Length and composition

        **Which loci have unusually short or long alleles?** We compare each
        allele with its locus's most common length. Review outlier counts as
        leads, not defects. GC % is the share of A/C/G/T bases that are G or C,
        not a quality score. A blank GC value means no A/C/G/T bases.

        At the **{frequent_peak_relative_threshold_percentage:g}%** frequent-peak
        setting: {(_category_counts["Single-mode"] + _category_counts["Single-mode with outliers"]):,}
        single-mode, {(_category_counts["Multimodal"] + _category_counts["Multimodal with outliers"]):,}
        multimodal, and {_category_counts["Empty"]:,} empty loci.
        """),
            allele_size_variation_chart,
            mo.md(
                "**Figure 4 (Panel D). Length variation within loci.** Each box "
                "spans the middle half of allele lengths; the orange mark is "
                "the median. Taller boxes show more spread. Drag across the "
                "lower plot to zoom in on a range of loci."
            ),
            locus_length_distribution_table,
            mo.accordion(
                {
                    "More views": mo.vstack(
                        [
                            total_alleles_chart,
                            mo.md(
                                "**Figure 1 (Panel A). Alleles per locus.** Each bar counts loci "
                                "in a range of allele counts. Look for whether most loci have "
                                "few known versions or many."
                            ),
                            allele_mode_size_chart,
                            mo.md(
                                "**Figure 2 (Panel B). Most common allele lengths.** Each bar "
                                "counts loci whose most common length falls in that range. "
                                "When lengths tie, the shortest is plotted."
                            ),
                            locus_statistics_chart,
                            mo.md(
                                "**Figure 3 (Panel C). Allele length versus allele count.** Each "
                                "dot shows one length summary for a locus: shortest, longest, "
                                "mean, or median. Higher dots represent loci with more alleles."
                            ),
                            guanine_cytosine_content_chart,
                            mo.md(
                                "**Figure 5. DNA base composition across loci.** Each bar "
                                "counts loci in a range of GC percentages (G or C out of all "
                                "A, C, G and T bases). Loci with none of those bases are omitted."
                            ),
                        ]
                    ),
                    "How this is measured": mo.md("""
                If multiple lengths are equally common, the shortest is the
                primary mode. Outliers are strictly below 80% or above 120% of
                that mode; values on the boundaries do not count. Mean length
                uses every record. A frequent peak is an exact length whose
                count reaches the selected percentage of the highest count.
                One peak is single-mode; more than one is multimodal. This is
                a descriptive heuristic, not a quality threshold.

                GC % is `(G + C) / (A + C + G + T) × 100`, pooled across
                allele records (including duplicates) for each locus or across
                the scheme. Other bases are excluded, not treated as A/T.

                Use the table's column menu for supporting fields. In each
                preview cell, at most ten tied modes or frequent peaks are
                shown, with the full count next to each preview. The ZIP has
                all values in `locus_statistics.tsv`.
            """),
                },
                multiple=True,
            ),
        ],
        gap=1,
    )


@app.cell
def _(
    get_scheme_allele_information,
    minimum_sequence_length,
    mo,
    scheme_path,
):
    with mo.status.spinner(
        title="Calculating allele analysis",
        subtitle="Loading per-locus integrity and diversity measurements.",
    ):
        scheme_allele_information = get_scheme_allele_information(
            scheme_path,
            minimum_sequence_length=minimum_sequence_length,
        )
    return (scheme_allele_information,)


@app.cell(hide_code=True)
def _(
    minimum_sequence_length,
    mo,
    scheme_allele_information,
):
    minimum_length_column_name = f"Alleles <{minimum_sequence_length}bp"
    allele_information_rows = [
        {
            "Locus": locus_information.locus_name,
            "Allele records": locus_information.total_allele_count,
            "Valid coding": locus_information.valid_allele_count,
            "Coding problems": locus_information.invalid_allele_count,
            "Proportion of Validated Alleles": round(
                locus_information.validated_allele_proportion,
                3,
            ),
            "Distinct proteins": (locus_information.distinct_protein_allele_count),
            "Incomplete ORF": locus_information.incomplete_orf_allele_count,
            "Ambiguous Bases": (locus_information.ambiguous_bases_allele_count),
            "Missing Start/Stop Codon": (
                locus_information.missing_start_or_stop_codon_allele_count
            ),
            "In-frame Stop Codon": (locus_information.in_frame_stop_codon_allele_count),
            minimum_length_column_name: (
                locus_information.alleles_below_minimum_length_count
            ),
        }
        for locus_information in scheme_allele_information
    ]
    _allele_information_table_columns = [
        "Locus",
        "Allele records",
        "Valid coding",
        "Distinct proteins",
        "Coding problems",
    ]
    allele_information_table = (
        mo.ui.table(
            [
                {key: row[key] for key in _allele_information_table_columns} | row
                for row in allele_information_rows
            ],
            label=(
                "Table 2. Allele diversity and coding checks by locus. Compare "
                "known DNA versions with the distinct proteins they encode. "
                "‘Coding problems’ counts problems, not unique records."
            ),
            visible_columns=_allele_information_table_columns,
            column_widths={
                "Locus": 190,
                "Allele records": 110,
                "Valid coding": 110,
                "Distinct proteins": 130,
                "Coding problems": 140,
            },
            pagination=True,
            page_size=50,
            selection=None,
            show_column_summaries=False,
            show_data_types=False,
            format_mapping={
                "Coding problems": "{:d}",
                "Proportion of Validated Alleles": "{:.3f}",
            },
            freeze_columns_left=["Locus"],
            text_justify_columns={
                column_name: "right"
                for column_name in allele_information_rows[0]
                if column_name != "Locus"
            }
            if allele_information_rows
            else None,
            header_tooltip={
                "Coding problems": (
                    "Total coding problems across all four categories. An allele "
                    "with several problems contributes to several categories."
                ),
                "Allele records": (
                    "FASTA records in this locus. Records are treated as distinct "
                    "nucleotide alleles; no sequence-deduplication criterion is "
                    "applied."
                ),
                "Distinct proteins": (
                    "Unique protein sequences translated from alleles that pass "
                    "the existing CDS-validity rules. Synonymous nucleotide "
                    "alleles can encode the same protein."
                ),
            },
            show_search=True,
            show_download=False,
            max_columns=None,
            max_height=600,
        )
        if allele_information_rows
        else mo.md("No loci to show.")
    )
    mo.vstack(
        [
            mo.md("""
        ### Coding quality and diversity

        **Which alleles can encode a protein?** We check each DNA record and
        translate those that pass. Different DNA versions can encode the same
        protein. One allele can contribute more than one coding problem.
        """),
            allele_information_table,
            mo.accordion(
                {
                    "How this is measured": mo.md("""
            A valid coding allele uses only A/C/G/T and has a length divisible
            by three, a bacterial start codon (ATG, GTG or TTG), a terminal
            stop codon and no earlier in-frame stop. An intact record can pass
            as stored or on its reverse complement, without trimming or shifting
            the frame. We count each FASTA record once as DNA and use the passing
            strand for protein translation. A pass does not verify gene function.
            Records that fail both ways retain their as-stored problem flags.
            The minimum length setting does not affect these coding checks.

            Use the table's column menu or ZIP for individual problem categories.
        """)
                }
            ),
        ],
        gap=1,
    )


@app.cell
def _(scheme_information):
    static_analysis_ready = True
    return (static_analysis_ready,)


@app.cell(hide_code=True)
def _(
    available_cpu_count,
    default_worker_count,
    mo,
    static_analysis_ready,
):
    run_complete_evaluation_button = mo.ui.run_button(
        kind="success",
        label="Run all optional checks",
        tooltip=(
            "Run all three cached external-tool analyses for the selected scheme."
        ),
    )
    worker_budget_input = mo.ui.number(
        start=1,
        stop=available_cpu_count,
        step=1,
        value=default_worker_count,
        debounce=True,
        label="Maximum workers / BLAST threads",
    )
    return (run_complete_evaluation_button, worker_budget_input)


@app.cell
def _(worker_budget_input):
    maximum_worker_count = int(worker_budget_input.value or 1)
    return (maximum_worker_count,)


@app.cell
def _(
    alignment_strategy_labels,
    default_amino_acid_gap_warning_threshold_percentage,
    default_alignment_strategy,
    mo,
    static_analysis_ready,
):
    amino_acid_gap_warning_threshold_input = mo.ui.number(
        start=0,
        stop=100,
        step=0.1,
        value=default_amino_acid_gap_warning_threshold_percentage,
        debounce=True,
        label="Advisory amino-acid gap threshold (%)",
    )
    alignment_strategy_input = mo.ui.dropdown(
        options={
            alignment_strategy_label: alignment_strategy
            for alignment_strategy, alignment_strategy_label in (
                alignment_strategy_labels.items()
            )
        },
        value=alignment_strategy_labels[default_alignment_strategy],
        label="MAFFT alignment strategy",
    )
    run_alignment_analysis_button = mo.ui.run_button(
        label="Run alignment analysis",
        tooltip="Run or refresh the selected MAFFT alignment strategy.",
    )
    return (
        alignment_strategy_input,
        amino_acid_gap_warning_threshold_input,
        run_alignment_analysis_button,
    )


@app.cell(hide_code=True)
def _(mo, static_analysis_ready):
    run_similarity_analysis_button = mo.ui.run_button(
        label="Run cross-locus similarity analysis",
        tooltip="Run or refresh the cached nucleotide and protein BLAST analysis.",
    )
    return (run_similarity_analysis_button,)


@app.cell(hide_code=True)
def _(
    default_candidate_paralog_amino_acid_identity_threshold_percentage,
    default_repeated_homology_nucleotide_alignment_length_threshold,
    default_repeated_homology_nucleotide_identity_threshold_percentage,
    default_same_gene_blast_score_ratio_threshold,
    mo,
    static_analysis_ready,
):
    candidate_amino_acid_identity_threshold_input = mo.ui.number(
        start=0,
        stop=100,
        step=0.1,
        value=(default_candidate_paralog_amino_acid_identity_threshold_percentage),
        debounce=True,
        label="Amino-acid identity threshold (%)",
    )
    candidate_nucleotide_identity_threshold_input = mo.ui.number(
        start=0,
        stop=100,
        step=0.1,
        value=(default_repeated_homology_nucleotide_identity_threshold_percentage),
        debounce=True,
        label="Nucleotide identity threshold (%)",
    )
    candidate_nucleotide_alignment_length_threshold_input = mo.ui.number(
        start=0,
        step=1,
        value=(default_repeated_homology_nucleotide_alignment_length_threshold),
        debounce=True,
        label="Nucleotide alignment-length threshold (bp)",
    )
    candidate_blast_score_ratio_threshold_input = mo.ui.number(
        start=0,
        step=0.01,
        value=default_same_gene_blast_score_ratio_threshold,
        debounce=True,
        label="Supplementary directional BSR threshold",
    )
    return (
        candidate_amino_acid_identity_threshold_input,
        candidate_blast_score_ratio_threshold_input,
        candidate_nucleotide_alignment_length_threshold_input,
        candidate_nucleotide_identity_threshold_input,
    )


@app.cell(hide_code=True)
def _(
    default_representative_bsr_threshold,
    mo,
    static_analysis_ready,
):
    representative_bsr_threshold_input = mo.ui.number(
        start=0,
        step=0.01,
        value=default_representative_bsr_threshold,
        debounce=True,
        label="Representative-to-allele BSR threshold",
    )
    run_representative_bsr_analysis_button = mo.ui.run_button(
        label="Run representative BSR analysis",
        tooltip="Run or refresh the cached representative-to-allele BLASTp analysis.",
    )
    return (
        representative_bsr_threshold_input,
        run_representative_bsr_analysis_button,
    )


@app.cell
def _(mo, static_analysis_ready):
    clear_cache_button = mo.ui.run_button(
        kind="danger",
        label="Clear scheme cache",
    )
    return (clear_cache_button,)


@app.cell(hide_code=True)
def _(
    alignment_strategy_input,
    amino_acid_gap_warning_threshold_input,
    candidate_amino_acid_identity_threshold_input,
    candidate_blast_score_ratio_threshold_input,
    candidate_nucleotide_alignment_length_threshold_input,
    candidate_nucleotide_identity_threshold_input,
    clear_cache_button,
    frequent_peak_relative_threshold_input,
    minimum_sequence_length_input,
    mo,
    representative_bsr_threshold_input,
    run_complete_evaluation_button,
    worker_budget_input,
):
    mo.vstack(
        [
            mo.md("""
        ## 3. Run optional checks

        These checks compare sequences, not typing performance in new
        genomes. First runs may take time; compatible cached results are reused.
        """),
            run_complete_evaluation_button,
            mo.accordion(
                {
                    "Advanced settings": mo.vstack(
                        [
                            mo.md(
                                "**Basic result settings** — filters and summaries, not eligibility rules."
                            ),
                            minimum_sequence_length_input,
                            frequent_peak_relative_threshold_input,
                            mo.md(
                                "**Compute settings** — used on the next requested run."
                            ),
                            worker_budget_input,
                            alignment_strategy_input,
                            mo.md(
                                "**Screening cutoffs** — changing these reclassifies results without rerunning tools."
                            ),
                            amino_acid_gap_warning_threshold_input,
                            candidate_amino_acid_identity_threshold_input,
                            candidate_nucleotide_identity_threshold_input,
                            candidate_nucleotide_alignment_length_threshold_input,
                            candidate_blast_score_ratio_threshold_input,
                            representative_bsr_threshold_input,
                            mo.callout(
                                "Clearing the cache removes extracted schemes and cached results, "
                                "resets the selection, and makes the next evaluation slower.",
                                kind="warn",
                            ),
                            clear_cache_button,
                        ],
                        gap=0.5,
                    )
                }
            ),
        ],
        gap=1,
    )


@app.cell
def _(
    alignment_strategy_input,
    default_alignment_strategy,
    get_scheme_alignment_analysis,
    mafft_progress_output_stream,
    maximum_worker_count,
    mo,
    run_alignment_analysis_button,
    run_complete_evaluation_button,
    scheme_information,
    scheme_path,
):
    _alignment_requested = (
        run_alignment_analysis_button.value or run_complete_evaluation_button.value
    )
    scheme_alignment_analysis = None
    alignment_run_error = None
    if _alignment_requested:
        try:
            selected_alignment_strategy = (
                alignment_strategy_input.value or default_alignment_strategy
            )
            _completed_locus_count = [0]
            with mo.status.progress_bar(
                total=scheme_information.locus_count,
                title="Preparing DNA and protein alignments",
                subtitle="Preparing locus analyses.",
                completion_title="Alignment analysis complete",
                completion_subtitle="See results for aligned, unavailable, and failed loci.",
                show_rate=True,
                show_eta=True,
                remove_on_exit=True,
            ) as _alignment_progress_bar:

                def _update_alignment_progress(alignment_progress):
                    progress_increment = max(
                        0,
                        alignment_progress.completed_locus_count
                        - _completed_locus_count[0],
                    )
                    if alignment_progress.current_locus_name is None:
                        progress_subtitle = "Preparing locus alignments."
                    else:
                        progress_rate = (
                            " at "
                            f"{alignment_progress.newly_completed_loci_per_second:.2f} "
                            "loci/s"
                            if alignment_progress.newly_completed_loci_per_second
                            is not None
                            else ""
                        )
                        progress_subtitle = (
                            f"Processed {alignment_progress.current_locus_name}"
                            f"{progress_rate}; elapsed "
                            f"{alignment_progress.elapsed_seconds:.1f}s."
                        )
                    _alignment_progress_bar.update(
                        increment=progress_increment,
                        subtitle=progress_subtitle,
                    )
                    _completed_locus_count[0] = alignment_progress.completed_locus_count

                scheme_alignment_analysis = get_scheme_alignment_analysis(
                    scheme_path,
                    alignment_strategy=selected_alignment_strategy,
                    maximum_parallel_loci=maximum_worker_count,
                    progress_output_stream=mafft_progress_output_stream,
                    progress_callback=_update_alignment_progress,
                )
        except (OSError, RuntimeError) as _error:
            alignment_run_error = str(_error) or type(_error).__name__
    return scheme_alignment_analysis, alignment_run_error


@app.cell
def _(
    amino_acid_gap_warning_threshold_input,
    calculate_scheme_alignment_summary,
    scheme_alignment_analysis,
):
    amino_acid_gap_warning_threshold_percentage = float(
        amino_acid_gap_warning_threshold_input.value or 0
    )
    scheme_alignment_summary = (
        calculate_scheme_alignment_summary(
            scheme_alignment_analysis,
            amino_acid_gap_warning_threshold_percentage=(
                amino_acid_gap_warning_threshold_percentage
            ),
        )
        if scheme_alignment_analysis is not None
        else None
    )
    return (
        amino_acid_gap_warning_threshold_percentage,
        scheme_alignment_summary,
    )


@app.cell(hide_code=True)
def _(alignment_run_error, mo, run_alignment_analysis_button, scheme_alignment_summary):
    if alignment_run_error:
        _status = "Failed"
    elif scheme_alignment_summary is None:
        _status = "Not run"
    else:
        _summary = scheme_alignment_summary
        _status = (
            f"Complete · DNA: {_summary.nucleotide_aligned_locus_count:,} aligned, "
            f"{_summary.nucleotide_unavailable_locus_count:,} unavailable, "
            f"{_summary.nucleotide_failed_locus_count:,} failed · "
            f"Protein: {_summary.amino_acid_aligned_locus_count:,} aligned, "
            f"{_summary.amino_acid_unavailable_locus_count:,} unavailable, "
            f"{_summary.amino_acid_failed_locus_count:,} failed"
        )
    mo.vstack(
        [
            mo.md("### Within-locus alignment"),
            mo.hstack(
                [mo.md(f"**Status:** {_status}"), run_alignment_analysis_button],
                justify="space-between",
                align="center",
                wrap=True,
            ),
            mo.accordion({"Failure details": mo.plain_text(alignment_run_error)})
            if alignment_run_error
            else None,
            mo.md("""
        **Where do versions of a locus differ?** We align DNA and proteins
        separately so corresponding positions can be compared. Read DNA base
        substitutions separately from gaps; missing measurements are not zero.
        """),
            mo.accordion(
                {
                    "How this is measured": mo.md("""
            MAFFT aligns nonempty IUPAC DNA sequences and, separately, valid
            coding translations; duplicates are retained. Fewer than two
            eligible sequences means unavailable. Identical eligible sequences
            give an exact zero-gap result. Failed runs are not reused.

            A DNA column is comparable (callable) with at least two A/C/G/T
            observations, ignoring gaps and ambiguous bases. It is variable
            when at least two distinct bases occur. The substitution percentage
            divides variable by comparable sites. Gap % divides all gaps,
            including terminal gaps, by sequence count × alignment length.

            The protein gap flag is strictly above the chosen threshold
            (Guglielmini et al., 2021); it is not the Savin et al. (2019)
            contiguous-gap criterion or a universal pass/fail rule. One
            thread per locus is used. FFT-NS-2 is the default, FFT-NS-1 uses
            a rougher guide tree, and Auto can choose slower methods.
        """)
                }
            ),
        ],
        gap=0.5,
    )


@app.cell(hide_code=True)
def _(
    amino_acid_gap_warning_threshold_percentage,
    mo,
    scheme_alignment_analysis,
    scheme_alignment_summary,
):
    mo.stop(scheme_alignment_analysis is None or scheme_alignment_summary is None)
    _status_labels = {
        "aligned": "Aligned",
        "insufficient_sequences": "Unavailable",
        "failed": "Failed",
    }
    alignment_information_rows = [
        {
            "Locus": locus_statistics.locus_name,
            "Nucleotide Sequences Aligned": (
                locus_statistics.nucleotide_aligned_sequence_count
            ),
            "Nucleotide Sequences Excluded": (
                locus_statistics.nucleotide_excluded_sequence_count
            ),
            "DNA status": _status_labels[locus_statistics.nucleotide_alignment_status],
            "Nucleotide Alignment Length": (
                locus_statistics.nucleotide_alignment_length
            ),
            "Nucleotide Gap Characters": (
                locus_statistics.nucleotide_gap_character_count
            ),
            "DNA gap %": (
                round(
                    locus_statistics.nucleotide_gap_proportion_percentage,
                    3,
                )
                if locus_statistics.nucleotide_gap_proportion_percentage is not None
                else None
            ),
            "DNA comparable sites": (locus_statistics.nucleotide_callable_site_count),
            "DNA variable sites": (locus_statistics.nucleotide_polymorphic_site_count),
            "Nucleotide Polymorphic Sites (%)": (
                round(
                    locus_statistics.nucleotide_polymorphic_site_percentage,
                    3,
                )
                if locus_statistics.nucleotide_polymorphic_site_percentage is not None
                else None
            ),
            "Amino-acid Sequences Aligned": (
                locus_statistics.amino_acid_aligned_sequence_count
            ),
            "Amino-acid Sequences Excluded": (
                locus_statistics.amino_acid_excluded_sequence_count
            ),
            "Protein status": _status_labels[
                locus_statistics.amino_acid_alignment_status
            ],
            "Amino-acid Alignment Length": (
                locus_statistics.amino_acid_alignment_length
            ),
            "Amino-acid Gap Characters": (
                locus_statistics.amino_acid_gap_character_count
            ),
            "Protein gap %": (
                round(
                    locus_statistics.amino_acid_gap_proportion_percentage,
                    3,
                )
                if locus_statistics.amino_acid_gap_proportion_percentage is not None
                else None
            ),
            "Protein flag": (
                locus_statistics.amino_acid_gap_proportion_percentage
                > amino_acid_gap_warning_threshold_percentage
                if locus_statistics.amino_acid_gap_proportion_percentage is not None
                else None
            ),
            "Alignment Error": " | ".join(
                error
                for error in (
                    locus_statistics.nucleotide_alignment_error,
                    locus_statistics.amino_acid_alignment_error,
                )
                if error
            )
            or None,
        }
        for locus_statistics in scheme_alignment_analysis.locus_statistics
    ]
    _alignment_information_table_columns = [
        "Locus",
        "DNA variable sites",
        "DNA comparable sites",
        "DNA gap %",
        "Protein gap %",
        "Protein flag",
        "DNA status",
        "Protein status",
    ]
    alignment_information_table = (
        mo.ui.table(
            [
                {key: row[key] for key in _alignment_information_table_columns} | row
                for row in alignment_information_rows
            ],
            label=(
                "Table 3. DNA and protein alignment results by locus. Gaps show "
                "where sequences do not line up; variable DNA sites count base "
                "differences, not gaps. Check the status before comparing values."
            ),
            visible_columns=_alignment_information_table_columns,
            column_widths={
                "Locus": 135,
                "DNA variable sites": 106,
                "DNA comparable sites": 108,
                "DNA gap %": 76,
                "Protein gap %": 80,
                "Protein flag": 81,
                "DNA status": 104,
                "Protein status": 104,
            },
            pagination=True,
            page_size=50,
            selection=None,
            show_column_summaries=False,
            show_data_types=False,
            freeze_columns_left=["Locus"],
            text_justify_columns={
                column_name: "right"
                for column_name in alignment_information_rows[0]
                if column_name not in {"Locus", "Alignment Error"}
            }
            if alignment_information_rows
            else None,
            header_tooltip={
                "DNA gap %": (
                    "All '-' characters divided by all cells in the nucleotide "
                    "alignment; leading and trailing gaps are included."
                ),
                "DNA comparable sites": (
                    "Columns with at least two canonical A/C/G/T observations; "
                    "gaps and ambiguous symbols are treated as missing."
                ),
                "DNA variable sites": (
                    "Callable columns containing at least two distinct canonical "
                    "nucleotide states."
                ),
                "Nucleotide Polymorphic Sites (%)": (
                    "Polymorphic nucleotide sites divided by callable nucleotide "
                    "sites. Indel-only differences are excluded."
                ),
                "Protein gap %": (
                    "All '-' characters divided by all cells in the amino-acid "
                    "alignment; leading and trailing gaps are included."
                ),
                "Protein flag": (
                    "True only when the measured amino-acid gap proportion is "
                    "strictly greater than the selected study-specific threshold."
                ),
            },
            show_search=True,
            show_download=False,
            max_columns=None,
            max_height=600,
        )
        if alignment_information_rows
        else mo.md("No loci to align.")
    )
    mo.vstack(
        [
            mo.md(f"""
        **{scheme_alignment_summary.amino_acid_gap_warning_locus_count:,}**
        loci exceed **{amino_acid_gap_warning_threshold_percentage:g}% protein gaps**.
        Blank values are unavailable, not zero. See `alignment_loci.tsv` in the
        ZIP or show additional columns for counts, lengths and error details.
        """),
            alignment_information_table,
        ],
        gap=1,
    )


@app.cell
def _(
    get_scheme_similarity_analysis,
    maximum_worker_count,
    mo,
    run_complete_evaluation_button,
    run_similarity_analysis_button,
    scheme_path,
    similarity_progress_output_stream,
):
    _similarity_requested = (
        run_similarity_analysis_button.value or run_complete_evaluation_button.value
    )
    scheme_similarity_analysis = None
    similarity_run_error = None
    if _similarity_requested:
        try:
            _last_similarity_progress_count = [0]
            with mo.status.progress_bar(
                total=5,
                title=("Measuring cross-locus nucleotide and amino-acid similarity"),
                subtitle="Preparing the sequence comparison.",
                completion_title="Cross-locus similarity analysis complete",
                completion_subtitle="Similarity measurements are ready.",
                show_rate=False,
                show_eta=False,
                remove_on_exit=True,
            ) as _similarity_progress_bar:

                def _update_similarity_progress(similarity_progress):
                    _progress_increment = max(
                        0,
                        similarity_progress.completed_stage_count
                        - _last_similarity_progress_count[0],
                    )
                    _similarity_progress_bar.update(
                        increment=_progress_increment,
                        subtitle="Comparing sequences from different loci.",
                    )
                    _last_similarity_progress_count[0] = (
                        similarity_progress.completed_stage_count
                    )

                scheme_similarity_analysis = get_scheme_similarity_analysis(
                    scheme_path,
                    maximum_threads=maximum_worker_count,
                    progress_callback=_update_similarity_progress,
                    progress_output_stream=similarity_progress_output_stream,
                )
        except (OSError, RuntimeError) as _error:
            similarity_run_error = str(_error) or type(_error).__name__
    return scheme_similarity_analysis, similarity_run_error


@app.cell(hide_code=True)
def _(create_similarity_scatter_chart, mo, scheme_similarity_analysis):
    reported_similarity_details = None
    if scheme_similarity_analysis is not None:
        similarity_information_rows = [
            {
                "Locus Pair": (
                    f"{similarity_match.query_locus_name} → "
                    f"{similarity_match.subject_locus_name}"
                ),
                "Sequence Level": (
                    "Nucleotide"
                    if similarity_match.sequence_level == "nucleotide"
                    else "Amino acid"
                ),
                "Identity (%)": round(similarity_match.identity_percentage, 3),
                "Alignment Length": similarity_match.alignment_length,
                "Query Coverage (%)": round(
                    similarity_match.query_coverage_percentage,
                    3,
                ),
                "Subject Coverage (%)": round(
                    similarity_match.subject_coverage_percentage,
                    3,
                ),
                "Minimum Coverage (%)": round(
                    similarity_match.minimum_coverage_percentage,
                    3,
                ),
                "Raw Score": similarity_match.raw_score,
                "Directional BSR": round(similarity_match.blast_score_ratio, 6),
                "Query Allele ID": similarity_match.query_allele_identifier,
                "Subject Allele ID": similarity_match.subject_allele_identifier,
                "Subject Strand": similarity_match.nucleotide_subject_strand,
            }
            for similarity_match in scheme_similarity_analysis.matches
        ]
        similarity_scatter_chart_result = create_similarity_scatter_chart(
            scheme_similarity_analysis
        )
        if similarity_scatter_chart_result.chart is not None:
            similarity_chart = mo.vstack(
                [
                    mo.ui.altair_chart(
                        similarity_scatter_chart_result.chart,
                        chart_selection=False,
                        legend_selection=False,
                    ),
                    mo.md(
                        "**Figure 6. Similarity between selected alleles from different loci.** "
                        "Each dot is a DNA or protein match. Farther right means more "
                        "identical within the match; height shows the smaller of the two "
                        "percentages covered. Showing "
                        f"{similarity_scatter_chart_result.displayed_point_count:,} of "
                        f"{similarity_scatter_chart_result.total_point_count:,} matches; "
                        "the table below and ZIP include them all."
                    ),
                ]
            )
        else:
            similarity_chart = mo.callout(
                "The search reported no matches between different loci.",
                kind="info",
            )
        if similarity_information_rows:
            similarity_information_table = mo.ui.table(
                similarity_information_rows,
                label=(
                    "Table 4. Reported matches between loci. Compare identity "
                    "(how similar the matched part is) and coverage (how much of "
                    "each sequence it spans). The arrow goes from the sequence "
                    "used to search to the sequence it matched."
                ),
                pagination=True,
                page_size=50,
                selection=None,
                show_column_summaries=False,
                show_data_types=False,
                freeze_columns_left=["Locus Pair"],
                hidden_columns=[
                    "Raw Score",
                    "Query Allele ID",
                    "Subject Allele ID",
                    "Subject Strand",
                ],
                text_justify_columns={
                    column_name: "right"
                    for column_name in (
                        "Identity (%)",
                        "Alignment Length",
                        "Query Coverage (%)",
                        "Subject Coverage (%)",
                        "Minimum Coverage (%)",
                        "Raw Score",
                        "Directional BSR",
                    )
                },
                column_widths={
                    "Locus Pair": 430,
                    "Sequence Level": 180,
                    "Identity (%)": 165,
                    "Alignment Length": 190,
                    "Query Coverage (%)": 205,
                    "Subject Coverage (%)": 215,
                    "Minimum Coverage (%)": 225,
                    "Raw Score": 150,
                    "Directional BSR": 190,
                    "Query Allele ID": 240,
                    "Subject Allele ID": 240,
                    "Subject Strand": 180,
                },
                header_tooltip={
                    "Locus Pair": (
                        "Directed query → subject locus pair. Direction matters "
                        "because BSR is normalized by the query self score."
                    ),
                    "Identity (%)": (
                        "Identical characters divided by the selected local HSP "
                        "alignment length."
                    ),
                    "Minimum Coverage (%)": (
                        "The smaller of the query and subject aligned-coordinate "
                        "coverage percentages."
                    ),
                    "Directional BSR": (
                        "Selected cross-locus raw score divided by the query "
                        "allele's self-alignment raw score."
                    ),
                    "Query Allele ID": (
                        "Original FASTA identifier of the selected query allele."
                    ),
                    "Subject Allele ID": (
                        "Original FASTA identifier of the selected subject allele."
                    ),
                },
                show_search=True,
                show_download=False,
                max_columns=None,
                max_height=600,
            )
        else:
            similarity_information_table = mo.md(
                "No result rows are available for the searchable table."
            )
        reported_similarity_details = mo.vstack(
            [
                similarity_chart,
                similarity_information_table,
            ],
            gap=1,
        )
    return (reported_similarity_details,)


@app.cell
def _(
    CandidateParalogThresholds,
    candidate_amino_acid_identity_threshold_input,
    candidate_blast_score_ratio_threshold_input,
    candidate_nucleotide_alignment_length_threshold_input,
    candidate_nucleotide_identity_threshold_input,
    classify_candidate_paralogous_locus_pairs,
    scheme_similarity_analysis,
):
    candidate_paralog_thresholds = CandidateParalogThresholds(
        amino_acid_identity_threshold_percentage=float(
            candidate_amino_acid_identity_threshold_input.value
        ),
        nucleotide_identity_threshold_percentage=float(
            candidate_nucleotide_identity_threshold_input.value
        ),
        nucleotide_alignment_length_threshold=int(
            candidate_nucleotide_alignment_length_threshold_input.value
        ),
        blast_score_ratio_threshold=float(
            candidate_blast_score_ratio_threshold_input.value
        ),
    )
    candidate_paralog_analysis = (
        classify_candidate_paralogous_locus_pairs(
            scheme_similarity_analysis,
            thresholds=candidate_paralog_thresholds,
        )
        if scheme_similarity_analysis is not None
        else None
    )
    return candidate_paralog_analysis, candidate_paralog_thresholds


@app.cell(hide_code=True)
def _(
    mo, run_similarity_analysis_button, scheme_similarity_analysis, similarity_run_error
):
    if similarity_run_error:
        _status = "Failed"
    elif scheme_similarity_analysis is None:
        _status = "Not run"
    else:
        _analysis = scheme_similarity_analysis
        _status = (
            f"Complete · eligible selections: {_analysis.nucleotide_selected_locus_count:,} DNA, "
            f"{_analysis.amino_acid_selected_locus_count:,} protein of {_analysis.locus_count:,} loci · "
            f"reported hits: {_analysis.nucleotide_match_count:,} DNA / {_analysis.amino_acid_match_count:,} protein"
        )
    mo.vstack(
        [
            mo.md("### Between-locus similarity"),
            mo.hstack(
                [mo.md(f"**Status:** {_status}"), run_similarity_analysis_button],
                justify="space-between",
                align="center",
                wrap=True,
            ),
            mo.accordion({"Failure details": mo.plain_text(similarity_run_error)})
            if similarity_run_error
            else None,
            mo.md("""
        **Could alleles assigned to different loci be confused?** We compare
        one selected allele per locus at DNA and protein level. Read the
        percentage that matches alongside how much of each sequence was compared:
        a short identical stretch is not a full-length match. Flagged pairs
        are **candidate paralogous loci**: possible, not confirmed, gene duplicates.
        """),
            mo.accordion(
                {
                    "How this is measured": mo.md("""
            Select the valid coding allele closest to the most common nonempty
            allele length (shortest length wins mode ties; FASTA order breaks
            selection ties). If none is valid, use the closest eligible IUPAC
            allele for DNA only. This is an approximation, not a curated allele.

            Identity is the fraction identical in the best raw-score local
            alignment; coverage uses the aligned coordinate span of each
            sequence. The directional BLAST score ratio (BSR) divides the
            match raw score by the query self score, without clamping at 1.
            Reciprocal hits collapse to one flagged pair. No coverage gate is
            applied, and BSR alone cannot flag a pair. The table retains a
            reported match at either level even if it did not meet the cutoff.

            Defaults: protein identity >70% (Guglielmini et al., 2021); DNA
            identity ≥90% over >100 bp (Pires et al., 2024); supplementary
            directional BSR ≥0.6 (Silva et al., 2018). Confirmation of paralogy
            or copy number requires genome-level evidence.
        """)
                }
            ),
        ],
        gap=0.5,
    )


@app.cell(hide_code=True)
def _(
    candidate_paralog_analysis,
    candidate_paralog_thresholds,
    mo,
    reported_similarity_details,
):
    mo.stop(candidate_paralog_analysis is None)
    candidate_paralog_information_rows = []
    for candidate_pair in candidate_paralog_analysis.candidate_pairs:
        _amino_acid_match = candidate_pair.amino_acid_evidence_match
        _nucleotide_match = candidate_pair.nucleotide_evidence_match
        _maximum_bsr_match = candidate_pair.maximum_blast_score_ratio_match
        candidate_paralog_information_rows.append(
            {
                "Locus Pair": (
                    f"{candidate_pair.first_locus_name} ↔ "
                    f"{candidate_pair.second_locus_name}"
                ),
                "Why flagged": candidate_pair.evidence_label,
                "Protein identity %": (
                    round(_amino_acid_match.identity_percentage, 3)
                    if _amino_acid_match is not None
                    else None
                ),
                "Amino-acid Alignment Length": (
                    _amino_acid_match.alignment_length
                    if _amino_acid_match is not None
                    else None
                ),
                "Amino-acid Minimum Coverage (%)": (
                    round(_amino_acid_match.minimum_coverage_percentage, 3)
                    if _amino_acid_match is not None
                    else None
                ),
                "Amino-acid Evidence Direction": (
                    f"{_amino_acid_match.query_locus_name} → "
                    f"{_amino_acid_match.subject_locus_name}"
                    if _amino_acid_match is not None
                    else None
                ),
                "DNA identity %": (
                    round(_nucleotide_match.identity_percentage, 3)
                    if _nucleotide_match is not None
                    else None
                ),
                "DNA aligned bp": (
                    _nucleotide_match.alignment_length
                    if _nucleotide_match is not None
                    else None
                ),
                "Nucleotide Minimum Coverage (%)": (
                    round(_nucleotide_match.minimum_coverage_percentage, 3)
                    if _nucleotide_match is not None
                    else None
                ),
                "Nucleotide Evidence Direction": (
                    f"{_nucleotide_match.query_locus_name} → "
                    f"{_nucleotide_match.subject_locus_name}"
                    if _nucleotide_match is not None
                    else None
                ),
                "Maximum Directional BSR": round(
                    _maximum_bsr_match.blast_score_ratio,
                    6,
                ),
                "Maximum BSR Direction": (
                    f"{_maximum_bsr_match.query_locus_name} → "
                    f"{_maximum_bsr_match.subject_locus_name}"
                ),
                "BSR Reference Reached": (
                    candidate_pair.meets_blast_score_ratio_reference
                ),
            }
        )

    if candidate_paralog_information_rows:
        _candidate_paralog_information_table_columns = [
            "Locus Pair",
            "Why flagged",
            "DNA identity %",
            "DNA aligned bp",
            "Protein identity %",
        ]
        candidate_paralog_information_table = mo.ui.table(
            [
                {key: row[key] for key in _candidate_paralog_information_table_columns}
                | row
                for row in candidate_paralog_information_rows
            ],
            label=(
                "Table 5. Locus pairs flagged by the similarity screen. "
                "Each pair appears once. The evidence shows why it merits "
                "review; similarity does not confirm that the loci are gene copies."
            ),
            visible_columns=_candidate_paralog_information_table_columns,
            column_widths={
                "Locus Pair": 240,
                "Why flagged": 150,
                "DNA identity %": 120,
                "DNA aligned bp": 125,
                "Protein identity %": 145,
            },
            pagination=True,
            page_size=50,
            selection=None,
            show_column_summaries=False,
            show_data_types=False,
            freeze_columns_left=["Locus Pair"],
            text_justify_columns={
                column_name: "right"
                for column_name in (
                    "Protein identity %",
                    "Amino-acid Alignment Length",
                    "Amino-acid Minimum Coverage (%)",
                    "DNA identity %",
                    "DNA aligned bp",
                    "Nucleotide Minimum Coverage (%)",
                    "Maximum Directional BSR",
                )
            },
            header_tooltip={
                "Locus Pair": (
                    "One unordered pair after collapsing reciprocal directed "
                    "BLAST rows."
                ),
                "Why flagged": (
                    "The amino-acid identity and/or nucleotide repeated-"
                    "homology criterion that flags this pair."
                ),
                "Protein identity %": (
                    "Strongest qualifying amino-acid identity when that "
                    "criterion is met; otherwise the strongest reported "
                    "amino-acid match."
                ),
                "Amino-acid Alignment Length": (
                    "Length of the displayed protein HSP in amino acids."
                ),
                "DNA identity %": (
                    "Strongest qualifying nucleotide identity when that "
                    "criterion is met; otherwise the strongest reported "
                    "nucleotide match."
                ),
                "DNA aligned bp": (
                    "Length of the displayed nucleotide HSP in base pairs."
                ),
                "Maximum Directional BSR": (
                    "Highest BSR across both directions and sequence levels; "
                    "supplementary evidence only."
                ),
            },
            show_search=True,
            show_download=False,
            max_columns=None,
            max_height=600,
        )
    else:
        candidate_paralog_information_table = mo.callout(
            "No BLAST-reported locus pair meets either selected candidate "
            "screening criterion.",
            kind="info",
        )

    _thresholds = candidate_paralog_thresholds
    mo.vstack(
        [
            mo.md(f"""
        **{candidate_paralog_analysis.candidate_pair_count:,} flagged pairs**
        across {candidate_paralog_analysis.candidate_locus_count:,} loci.
        Flagged at protein identity **>{_thresholds.amino_acid_identity_threshold_percentage:g}%**,
        or DNA identity **≥{_thresholds.nucleotide_identity_threshold_percentage:g}%**
        across **>{_thresholds.nucleotide_alignment_length_threshold:,} bp**.
        A blank means no reported match at that sequence level, not zero similarity.
        Use **All reported matches and coverage** to check how much of each sequence matched.
        """),
            candidate_paralog_information_table,
            mo.accordion(
                {
                    "All reported matches and coverage": mo.vstack(
                        [
                            mo.md(f"""
                **{candidate_paralog_analysis.blast_score_ratio_evidence_pair_count:,} of
                {candidate_paralog_analysis.evaluated_locus_pair_count:,}** reported
                unordered pairs reach the supplementary directional score ratio
                **≥{_thresholds.blast_score_ratio_threshold:g}**. This alone never
                flags a pair. The ZIP contains full match and flag evidence.
            """),
                            reported_similarity_details,
                        ]
                    )
                }
            ),
        ],
        gap=1,
    )


@app.cell
def _(
    get_scheme_representative_bsr_analysis,
    maximum_worker_count,
    mo,
    representative_bsr_progress_output_stream,
    run_complete_evaluation_button,
    run_representative_bsr_analysis_button,
    scheme_path,
):
    _representative_bsr_requested = (
        run_representative_bsr_analysis_button.value
        or run_complete_evaluation_button.value
    )
    scheme_representative_bsr_analysis = None
    representative_bsr_run_error = None
    if _representative_bsr_requested:
        try:
            _last_representative_bsr_progress_count = [0]
            with mo.status.progress_bar(
                total=5,
                title="Measuring representative-versus-allele protein BSR",
                subtitle="Preparing the protein comparison.",
                completion_title="Representative BSR analysis complete",
                completion_subtitle="Coverage and high-BSR groups are ready.",
                show_rate=False,
                show_eta=False,
                remove_on_exit=True,
            ) as _representative_bsr_progress_bar:

                def _update_representative_bsr_progress(
                    representative_bsr_progress,
                ):
                    _progress_increment = max(
                        0,
                        representative_bsr_progress.completed_stage_count
                        - _last_representative_bsr_progress_count[0],
                    )
                    _representative_bsr_progress_bar.update(
                        increment=_progress_increment,
                        subtitle="Comparing selected proteins with allele translations.",
                    )
                    _last_representative_bsr_progress_count[0] = (
                        representative_bsr_progress.completed_stage_count
                    )

                scheme_representative_bsr_analysis = (
                    get_scheme_representative_bsr_analysis(
                        scheme_path,
                        maximum_threads=maximum_worker_count,
                        progress_callback=_update_representative_bsr_progress,
                        progress_output_stream=(
                            representative_bsr_progress_output_stream
                        ),
                    )
                )
        except (OSError, RuntimeError) as _error:
            representative_bsr_run_error = str(_error) or type(_error).__name__
    return scheme_representative_bsr_analysis, representative_bsr_run_error


@app.cell
def _(
    classify_representative_bsr_analysis,
    representative_bsr_threshold_input,
    scheme_representative_bsr_analysis,
):
    representative_bsr_classification = (
        classify_representative_bsr_analysis(
            scheme_representative_bsr_analysis,
            blast_score_ratio_threshold=float(representative_bsr_threshold_input.value),
        )
        if scheme_representative_bsr_analysis is not None
        else None
    )
    return (representative_bsr_classification,)


@app.cell(hide_code=True)
def _(
    mo,
    representative_bsr_run_error,
    run_representative_bsr_analysis_button,
    scheme_representative_bsr_analysis,
):
    if representative_bsr_run_error:
        _status = "Failed"
    elif scheme_representative_bsr_analysis is None:
        _status = "Not run"
    else:
        _analysis = scheme_representative_bsr_analysis
        _status = (
            f"Complete · {_analysis.representative_locus_count:,} of {_analysis.locus_count:,} loci "
            f"have a representative; {_analysis.self_score_locus_count:,} have a usable self score"
        )
    mo.vstack(
        [
            mo.md("### Representative coverage"),
            mo.hstack(
                [
                    mo.md(f"**Status:** {_status}"),
                    run_representative_bsr_analysis_button,
                ],
                justify="space-between",
                align="center",
                wrap=True,
            ),
            mo.accordion(
                {"Failure details": mo.plain_text(representative_bsr_run_error)}
            )
            if representative_bsr_run_error
            else None,
            mo.md("""
        **How well does one selected allele stand in for its locus?** We
        compare protein matches with the selected protein's self-match. Review
        low within-locus coverage separately from matches to other loci.
        """),
            mo.accordion(
                {
                    "How this is measured": mo.md("""
            The representative is the valid coding allele closest to the
            shortest most common length, with FASTA order breaking ties.
            BLASTp compares each representative with all valid translations.
            The directional BLAST score ratio is match raw score divided
            by representative self raw score. Coverage is the share of
            measurable valid alleles at or above the cutoff (default 0.6,
            Silva et al., 2018). Without a usable self score there is no
            coverage measurement. Invalid or untranslatable records are
            excluded; a missing hit is distinct from a below-cutoff hit.

            Cross-locus matches meeting the cutoff are collapsed to unordered
            pairs and linked through shared members. Not every pair in a group
            directly matches; these groups do not confirm paralogy.
        """)
                }
            ),
        ],
        gap=0.5,
    )


@app.cell(hide_code=True)
def _(
    mo,
    representative_bsr_classification,
    scheme_representative_bsr_analysis,
):
    mo.stop(
        scheme_representative_bsr_analysis is None
        or representative_bsr_classification is None
    )
    _maximum_locus_preview_count = 2_000
    _maximum_pair_preview_count = 1_000
    _maximum_group_member_preview_count = 25

    representative_bsr_locus_rows = [
        {
            "Locus": locus_coverage.locus_name,
            "Total Alleles": locus_coverage.total_allele_count,
            "Valid Translated Alleles": (locus_coverage.valid_translated_allele_count),
            "Measurable alleles": (
                locus_coverage.valid_translated_allele_count
                if locus_coverage.coverage_percentage is not None
                else 0
            ),
            "Status": (
                "Measured"
                if locus_coverage.coverage_percentage is not None
                else "No representative"
                if locus_coverage.representative_allele_identifier is None
                else "No usable self score"
            ),
            "Unevaluable Alleles": locus_coverage.unevaluable_allele_count,
            "No reported hit": locus_coverage.no_reported_hit_count,
            "Covered Alleles": (
                locus_coverage.covered_allele_count
                if locus_coverage.coverage_percentage is not None
                else None
            ),
            "Reported Hits Below Threshold": (locus_coverage.below_threshold_hit_count),
            "Coverage %": (
                round(locus_coverage.coverage_percentage, 3)
                if locus_coverage.coverage_percentage is not None
                else None
            ),
        }
        for locus_coverage in representative_bsr_classification.locus_coverages[
            :_maximum_locus_preview_count
        ]
    ]
    if representative_bsr_locus_rows:
        _representative_bsr_locus_table_columns = [
            "Locus",
            "Covered Alleles",
            "Measurable alleles",
            "Coverage %",
            "Status",
        ]
        representative_bsr_locus_table = mo.ui.table(
            [
                {key: row[key] for key in _representative_bsr_locus_table_columns} | row
                for row in representative_bsr_locus_rows
            ],
            label=(
                "Table 6. How well one selected allele represents its locus. "
                "Of all valid translated alleles, including those without a hit, "
                "what share meets the cutoff? Coverage is unavailable if the "
                "selected protein has no usable score against itself."
            ),
            visible_columns=_representative_bsr_locus_table_columns,
            column_widths={
                "Locus": 185,
                "Covered Alleles": 125,
                "Measurable alleles": 145,
                "Coverage %": 100,
                "Status": 170,
            },
            pagination=True,
            page_size=50,
            selection=None,
            show_column_summaries=False,
            show_data_types=False,
            freeze_columns_left=["Locus"],
            text_justify_columns={
                _column_name: "right"
                for _column_name in representative_bsr_locus_rows[0]
                if _column_name != "Locus"
            },
            header_tooltip={
                "Valid Translated Alleles": (
                    "Alleles that pass coding checks and can be translated. "
                    "Used as the coverage denominator only when the locus "
                    "has a usable representative self score."
                ),
                "Unevaluable Alleles": (
                    "Allele records excluded from protein BSR because they "
                    "are not valid translatable CDS sequences."
                ),
                "Coverage %": (
                    "Valid translated alleles with representative-to-allele "
                    "BSR at least the selected threshold."
                ),
            },
            show_search=True,
            show_download=False,
            max_columns=None,
            max_height=600,
        )
    else:
        representative_bsr_locus_table = mo.callout(
            "No locus FASTA files are available for BSR coverage.",
            kind="info",
        )

    _sorted_high_bsr_pairs = sorted(
        representative_bsr_classification.high_bsr_pairs,
        key=lambda _pair: (
            -_pair.evidence.blast_score_ratio,
            _pair.first_locus_name,
            _pair.second_locus_name,
        ),
    )
    representative_bsr_pair_rows = [
        {
            "Locus Pair": (
                f"{high_bsr_pair.first_locus_name} ↔ {high_bsr_pair.second_locus_name}"
            ),
            "Highest score ratio": round(
                high_bsr_pair.evidence.blast_score_ratio,
                6,
            ),
            "Evidence Direction": (
                f"{high_bsr_pair.evidence.query_locus_name} → "
                f"{high_bsr_pair.evidence.subject_locus_name}"
            ),
            "Supporting Subject Allele": (
                high_bsr_pair.evidence.subject_allele_identifier
            ),
            "Raw Score": high_bsr_pair.evidence.raw_score,
        }
        for high_bsr_pair in _sorted_high_bsr_pairs[:_maximum_pair_preview_count]
    ]
    if representative_bsr_pair_rows:
        _representative_bsr_pair_table_columns = ["Locus Pair", "Highest score ratio"]
        representative_bsr_pair_table = mo.ui.table(
            [
                {key: row[key] for key in _representative_bsr_pair_table_columns} | row
                for row in representative_bsr_pair_rows
            ],
            label=(
                "Table 8. Strongest matches between loci at the selected "
                "protein similarity cutoff. Each row gives the highest "
                "score ratio for one pair and the match that supports it."
            ),
            visible_columns=_representative_bsr_pair_table_columns,
            column_widths={"Locus Pair": 330, "Highest score ratio": 160},
            pagination=True,
            page_size=50,
            selection=None,
            show_column_summaries=False,
            show_data_types=False,
            freeze_columns_left=["Locus Pair"],
            text_justify_columns={
                "Highest score ratio": "right",
                "Raw Score": "right",
            },
            header_tooltip={
                "Locus Pair": (
                    "One unordered pair after collapsing reciprocal "
                    "representative-to-allele directions."
                ),
                "Highest score ratio": (
                    "Strongest representative-normalized protein raw score "
                    "observed for this locus pair."
                ),
                "Supporting Subject Allele": (
                    "Allele from the other locus supporting the displayed "
                    "maximum directional BSR."
                ),
            },
            show_search=True,
            show_download=False,
            max_columns=None,
            max_height=600,
        )
    else:
        representative_bsr_pair_table = mo.callout(
            "No inter-locus representative-to-allele match reaches the "
            "selected BSR threshold.",
            kind="info",
        )

    representative_bsr_group_rows = []
    for high_bsr_group in representative_bsr_classification.high_bsr_groups:
        _visible_group_loci = high_bsr_group.locus_names[
            :_maximum_group_member_preview_count
        ]
        _remaining_group_locus_count = len(high_bsr_group.locus_names) - len(
            _visible_group_loci
        )
        _group_locus_label = ", ".join(_visible_group_loci)
        if _remaining_group_locus_count:
            _group_locus_label += f" … (showing {len(_visible_group_loci):,} of {len(high_bsr_group.locus_names):,})"
        representative_bsr_group_rows.append(
            {
                "Group": high_bsr_group.group_number,
                "Loci": len(high_bsr_group.locus_names),
                "Direct links": high_bsr_group.qualifying_pair_count,
                "Highest score ratio": round(
                    high_bsr_group.maximum_blast_score_ratio,
                    6,
                ),
                "Member Loci (preview)": _group_locus_label,
            }
        )
    if representative_bsr_group_rows:
        _representative_bsr_group_table_columns = [
            "Group",
            "Member Loci (preview)",
            "Loci",
            "Direct links",
        ]
        representative_bsr_group_table = mo.ui.table(
            [
                {key: row[key] for key in _representative_bsr_group_table_columns} | row
                for row in representative_bsr_group_rows
            ],
            label=(
                "Table 7. Groups of loci linked by protein matches above or "
                "at the cutoff. Loci can be linked through another member "
                "without directly matching each other."
            ),
            visible_columns=_representative_bsr_group_table_columns,
            column_widths={
                "Group": 90,
                "Member Loci (preview)": 430,
                "Loci": 90,
                "Direct links": 110,
            },
            freeze_columns_left=["Group"],
            pagination=True,
            page_size=25,
            selection=None,
            show_column_summaries=False,
            show_data_types=False,
            text_justify_columns={
                "Group": "right",
                "Loci": "right",
                "Direct links": "right",
                "Highest score ratio": "right",
            },
            show_search=True,
            show_download=False,
            max_columns=None,
            max_height=500,
        )
    else:
        representative_bsr_group_table = mo.callout(
            "No high-BSR inter-locus groups are present at this threshold.",
            kind="info",
        )

    _covered_allele_percentage = (
        f"{representative_bsr_classification.covered_allele_percentage:.2f}%"
        if representative_bsr_classification.covered_allele_percentage is not None
        else "unavailable"
    )
    mo.vstack(
        [
            mo.md(f"""
        **{representative_bsr_classification.covered_allele_count:,} of
        {representative_bsr_classification.measurable_allele_count:,} measurable alleles**
        meet the score ratio cutoff **≥{representative_bsr_classification.blast_score_ratio_threshold:g}**
        ({_covered_allele_percentage}).
        {representative_bsr_classification.incomplete_coverage_locus_count:,} measurable loci
        have uncovered alleles; {representative_bsr_classification.unavailable_valid_allele_count:,}
        valid alleles lack a usable representative self score.

        Showing {len(representative_bsr_locus_rows):,} of
        {len(representative_bsr_classification.locus_coverages):,} loci.
        Use the column menu to distinguish no reported hit from a hit below the cutoff.
        """),
            representative_bsr_locus_table,
            mo.accordion(
                {
                    "Cross-locus protein links": mo.vstack(
                        [
                            mo.md(f"""
                **{len(representative_bsr_group_rows):,} groups** linked by
                **{len(_sorted_high_bsr_pairs):,} direct pairs**. A group can
                include members that do not directly match each other.
                Showing {len(representative_bsr_pair_rows):,} of
                {len(_sorted_high_bsr_pairs):,} pairs (highest score ratios first)
                and up to {_maximum_group_member_preview_count} members per group.
                Get full membership, all pairs and score evidence in the ZIP.
            """),
                            representative_bsr_group_table,
                            representative_bsr_pair_table,
                        ]
                    )
                }
            ),
        ],
        gap=1,
    )


@app.cell
def _(
    clear_cache,
    clear_cache_button,
    mo,
    scheme_cache_root_directory_path,
    set_scheme_reset,
):
    if clear_cache_button.value:
        clear_cache(scheme_cache_root_directory_path)
        set_scheme_reset(lambda value: value + 1)
        _ = mo.status.toast(
            "Scheme cache cleared",
            "The archive selection was reset.",
        )


@app.cell(hide_code=True)
def _(
    IntrinsicOperationalSettings,
    alignment_run_error,
    alignment_strategy_input,
    amino_acid_gap_warning_threshold_percentage,
    available_cpu_count,
    candidate_paralog_analysis,
    candidate_paralog_thresholds,
    create_intrinsic_evaluation_bundle,
    default_alignment_strategy,
    intrinsic_evaluation_bundle_filename,
    intrinsic_scheme_overview,
    load_scheme_source_record,
    locus_statistics,
    maximum_worker_count,
    mo,
    repository_root_directory_path,
    representative_bsr_classification,
    representative_bsr_run_error,
    representative_bsr_threshold_input,
    scheme,
    scheme_alignment_analysis,
    scheme_alignment_summary,
    scheme_allele_information,
    scheme_representative_bsr_analysis,
    scheme_similarity_analysis,
    similarity_run_error,
):
    _archive_file_path = scheme.value
    _operational_settings = IntrinsicOperationalSettings(
        detected_available_cpu_count=available_cpu_count,
        submitted_worker_budget=maximum_worker_count,
        selected_mafft_strategy=(
            alignment_strategy_input.value or default_alignment_strategy
        ),
        amino_acid_gap_warning_threshold_percentage=(
            amino_acid_gap_warning_threshold_percentage
        ),
        candidate_paralog_thresholds=candidate_paralog_thresholds,
        representative_bsr_threshold=float(representative_bsr_threshold_input.value),
    )
    _stages = (
        ("Static results", True, None),
        (
            "Within-locus alignment",
            scheme_alignment_summary is not None,
            alignment_run_error,
        ),
        (
            "Between-locus similarity",
            scheme_similarity_analysis is not None,
            similarity_run_error,
        ),
        (
            "Flagged locus pairs",
            candidate_paralog_analysis is not None,
            similarity_run_error,
        ),
        (
            "Representative protein matches",
            scheme_representative_bsr_analysis is not None,
            representative_bsr_run_error,
        ),
        (
            "Representative coverage and cross-locus links",
            representative_bsr_classification is not None,
            representative_bsr_run_error,
        ),
    )
    _included = "; ".join(name for name, available, _ in _stages if available)
    _not_run = "; ".join(
        name for name, available, error in _stages if not available and not error
    )
    _failed = "; ".join(
        name for name, available, error in _stages if not available and error
    )
    _measurement_notes = []
    if scheme_alignment_summary is not None:
        _alignment = scheme_alignment_summary
        _measurement_notes.append(
            f"Alignment unavailable at {_alignment.nucleotide_unavailable_locus_count:,} DNA / "
            f"{_alignment.amino_acid_unavailable_locus_count:,} protein loci; failed at "
            f"{_alignment.nucleotide_failed_locus_count:,} DNA / "
            f"{_alignment.amino_acid_failed_locus_count:,} protein loci."
        )
    if scheme_similarity_analysis is not None:
        _similarity = scheme_similarity_analysis
        _measurement_notes.append(
            f"No eligible comparison allele at "
            f"{_similarity.locus_count - _similarity.nucleotide_selected_locus_count:,} DNA / "
            f"{_similarity.locus_count - _similarity.amino_acid_selected_locus_count:,} protein loci."
        )
    if representative_bsr_classification is not None:
        _unavailable_loci = sum(
            coverage.coverage_percentage is None
            for coverage in representative_bsr_classification.locus_coverages
        )
        _measurement_notes.append(
            f"Representative coverage unavailable at {_unavailable_loci:,} loci."
        )

    _inventory_path = (
        repository_root_directory_path / "metadata" / "scheme_sources.toml"
    )

    def _build_intrinsic_evaluation_bundle():
        return create_intrinsic_evaluation_bundle(
            repository_root_directory_path=repository_root_directory_path,
            archive_file_path=_archive_file_path,
            scheme_source_inventory_file_path=_inventory_path,
            operational_settings=_operational_settings,
            locus_statistics=tuple(locus_statistics),
            scheme_allele_information=tuple(scheme_allele_information),
            intrinsic_scheme_overview=intrinsic_scheme_overview,
            scheme_alignment_analysis=scheme_alignment_analysis,
            scheme_alignment_summary=scheme_alignment_summary,
            scheme_similarity_analysis=scheme_similarity_analysis,
            candidate_paralog_analysis=candidate_paralog_analysis,
            scheme_representative_bsr_analysis=(scheme_representative_bsr_analysis),
            representative_bsr_classification=(representative_bsr_classification),
        )

    _source_record, _source_gaps = load_scheme_source_record(
        _inventory_path, _archive_file_path, repository_root_directory_path
    )
    _provenance_lines = [
        f"- **Input archive:** `{_archive_file_path.relative_to(repository_root_directory_path)}`",
    ]
    if _source_record is None:
        _provenance_lines.append("- **Source record:** Missing from the inventory.")
    else:
        for _field, _label in (
            ("source_provider", "Provider"),
            ("source_citation", "Citation"),
            ("source_url", "Source URL"),
        ):
            _value = _source_record.get(_field) if _field not in _source_gaps else None
            _provenance_lines.append(f"- **{_label}:** {_value or 'Not recorded'}")
        if _source_gaps:
            _provenance_lines.append(
                f"- **Incomplete source fields:** {', '.join(_source_gaps)}."
            )
    _provenance_lines.append(
        f"- **Current settings (not run history):** MAFFT `{_operational_settings.selected_mafft_strategy}`; "
        f"worker limit {maximum_worker_count:,} of {available_cpu_count:,} available."
    )
    _provenance_lines.append(
        "- **Methods and cache reuse for available optional results:**"
    )
    if scheme_alignment_analysis is not None:
        _alignment = scheme_alignment_analysis
        _provenance_lines.append(
            f"  - **Alignment:** `{_alignment.alignment_strategy}`; `{_alignment.alignment_method_identifier}`; "
            f"`{_alignment.mafft_version}`; reused {_alignment.reused_locus_count:,} "
            f"of {len(_alignment.locus_statistics):,} loci."
        )
    if scheme_similarity_analysis is not None:
        _similarity = scheme_similarity_analysis
        _provenance_lines.append(
            f"  - **Between-locus similarity:** `{_similarity.method_identifier}`; "
            f"`{_similarity.blastn_version}`; `{_similarity.blastp_version}`; "
            f"E-value `{_similarity.blast_evalue:g}`; "
            f"cache reused: {'yes' if _similarity.reused_from_cache else 'no'}."
        )
    if scheme_representative_bsr_analysis is not None:
        _bsr = scheme_representative_bsr_analysis
        _provenance_lines.append(
            f"  - **Representative coverage:** `{_bsr.method_identifier}`; "
            f"`{_bsr.blastp_version}`; E-value `{_bsr.blast_evalue:g}`; "
            f"cache reused: {'yes' if _bsr.reused_from_cache else 'no'}."
        )

    if all(
        result is None
        for result in (
            scheme_alignment_analysis,
            scheme_similarity_analysis,
            scheme_representative_bsr_analysis,
        )
    ):
        _provenance_lines.append("  - No optional results available.")

    _bundle_download = mo.download(
        data=_build_intrinsic_evaluation_bundle,
        filename=intrinsic_evaluation_bundle_filename(_archive_file_path),
        mimetype="application/zip",
        label="Download current evaluation bundle",
    )
    mo.vstack(
        [
            mo.md(
                f"""
                ## 4. Download

                **Included:** {_included}.

                **Not run:** {_not_run or "None"}.

                **Failed (not included):** {_failed or "None"}.

                Open `INDEX.md` for the full tables, methods, provenance and
                checksums. Downloading does not start an analysis.
                """
            ),
            mo.md(
                "**Measurement availability in included results:** "
                + " ".join(_measurement_notes)
            )
            if _measurement_notes
            else None,
            _bundle_download,
            mo.accordion(
                {
                    "Run provenance": mo.vstack(
                        [
                            mo.md("\n".join(_provenance_lines)),
                            mo.md(
                                "See `manifest.json` and `input_provenance.json` in the "
                                "download for full details. Review any source metadata "
                                "marked incomplete before publishing."
                            ),
                        ]
                    ),
                }
            ),
        ],
        gap=1,
    )


if __name__ == "__main__":
    app.run()

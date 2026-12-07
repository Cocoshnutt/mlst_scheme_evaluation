import marimo

__generated_with = "0.25.2"
app = marimo.App(width="full")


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


@app.cell
def _():
    import importlib as _importlib
    import json
    import sys as _sys
    from functools import partial as _partial
    from pathlib import Path
    from uuid import uuid4

    import marimo as mo

    repository_root_directory_path = Path(__file__).resolve().parents[1]
    repository_root_text = str(repository_root_directory_path)
    if repository_root_text not in _sys.path:
        _sys.path.insert(0, repository_root_text)

    from functional import analysis_bundle as _analysis_bundle
    from functional import cache as _functional_cache
    from functional import calls as _functional_calls
    from functional import chewbbaca as _chewbbaca
    from functional import dataset as _dataset
    from functional import export as _functional_export
    from functional import manifest as _manifest
    from functional import mist as _mist
    from functional import progress as _progress
    from functional import provision as _provision
    from functional import run_comparison as _run_comparison
    from functional import schemes as _functional_schemes
    from functional import validation as _validation
    from scheme import resources as _resources

    functional_cache_module_source = mo.watch.file(
        repository_root_directory_path / "functional" / "cache.py"
    )
    calls_module_source = mo.watch.file(
        repository_root_directory_path / "functional" / "calls.py"
    )
    chewbbaca_module_source = mo.watch.file(
        repository_root_directory_path / "functional" / "chewbbaca.py"
    )
    dataset_module_source = mo.watch.file(
        repository_root_directory_path / "functional" / "dataset.py"
    )
    manifest_module_source = mo.watch.file(
        repository_root_directory_path / "functional" / "manifest.py"
    )
    provision_module_source = mo.watch.file(
        repository_root_directory_path / "functional" / "provision.py"
    )
    functional_export_module_source = mo.watch.file(
        repository_root_directory_path / "functional" / "export.py"
    )
    schemes_module_source = mo.watch.file(
        repository_root_directory_path / "functional" / "schemes.py"
    )
    functional_cache_module_source.read_bytes()
    calls_module_source.read_bytes()
    chewbbaca_module_source.read_bytes()
    mo.watch.file(repository_root_directory_path / "functional" / "mist.py").read_bytes()
    mo.watch.file(repository_root_directory_path / "functional" / "progress.py").read_bytes()
    mo.watch.file(repository_root_directory_path / "functional" / "comparison.py").read_bytes()
    for _module_filename in ("analysis_bundle.py", "saved_runs.py", "validation.py", "run_comparison.py"):
        mo.watch.file(
            repository_root_directory_path / "functional" / _module_filename
        ).read_bytes()
    dataset_module_source.read_bytes()
    manifest_module_source.read_bytes()
    provision_module_source.read_bytes()
    functional_export_module_source.read_bytes()
    schemes_module_source.read_bytes()
    _functional_cache = _importlib.reload(_functional_cache)
    _manifest = _importlib.reload(_manifest)
    _dataset = _importlib.reload(_dataset)
    _provision = _importlib.reload(_provision)
    _functional_schemes = _importlib.reload(_functional_schemes)
    _functional_calls = _importlib.reload(_functional_calls)
    _progress = _importlib.reload(_progress)
    _chewbbaca = _importlib.reload(_chewbbaca)
    _mist = _importlib.reload(_mist)
    _functional_export = _importlib.reload(_functional_export)
    functional_validation = _importlib.reload(_validation)
    functional_run_comparison = _importlib.reload(_run_comparison)
    functional_analysis_bundle = _importlib.reload(_analysis_bundle)

    DEFAULT_EXAMPLE_DATASET_ID = _dataset.DEFAULT_EXAMPLE_DATASET_ID
    FileChecksumCache = _functional_cache.FileChecksumCache
    FunctionalResultCache = _functional_cache.FunctionalResultCache
    ChewBBACAPreparationSettings = _chewbbaca.ChewBBACAPreparationSettings
    calculate_default_worker_count = _resources.calculate_default_worker_count
    calculate_functional_summaries = _functional_calls.calculate_functional_summaries
    calculate_lineage_summary = _functional_calls.calculate_lineage_summary
    clear_functional_cache = _functional_cache.clear_functional_cache
    create_functional_evaluation_bundle = (
        _functional_export.create_functional_evaluation_bundle
    )
    create_source_allele_sequence_hashes = (
        _chewbbaca.create_source_allele_sequence_hashes
    )
    get_available_cpu_count = _resources.get_available_cpu_count
    get_example_dataset_definitions = _dataset.get_example_dataset_definitions
    import_chewbbaca_results = _chewbbaca.import_chewbbaca_results
    inspect_chewbbaca_source_scheme = _chewbbaca.inspect_chewbbaca_source_scheme
    load_registered_typing_schemes = _functional_schemes.load_registered_typing_schemes
    prepare_example_dataset = _provision.prepare_example_dataset
    prepare_chewbbaca_schema = _chewbbaca.prepare_chewbbaca_schema
    # Use process stdout so Marimo's notebook console capture does not hide logs.
    print_terminal_progress = _partial(
        _progress.print_typing_progress, stream=_sys.__stdout__
    )
    resolve_assembly_directory = _dataset.resolve_assembly_directory
    resolve_genome_set_manifest = _dataset.resolve_genome_set_manifest
    resolve_registered_typing_scheme = (
        _functional_schemes.resolve_registered_typing_scheme
    )
    run_chewbbaca_dataset = _chewbbaca.run_chewbbaca_dataset
    run_mist_dataset = _mist.run_mist_dataset
    functional_cache_root_directory_path = (
        repository_root_directory_path / ".cache" / "functional"
    )
    return (
        DEFAULT_EXAMPLE_DATASET_ID,
        ChewBBACAPreparationSettings,
        FileChecksumCache,
        FunctionalResultCache,
        Path,
        calculate_default_worker_count,
        calculate_functional_summaries,
        calculate_lineage_summary,
        clear_functional_cache,
        create_functional_evaluation_bundle,
        create_source_allele_sequence_hashes,
        functional_analysis_bundle,
        functional_cache_root_directory_path,
        functional_run_comparison,
        functional_validation,
        get_available_cpu_count,
        get_example_dataset_definitions,
        import_chewbbaca_results,
        inspect_chewbbaca_source_scheme,
        json,
        load_registered_typing_schemes,
        mo,
        prepare_chewbbaca_schema,
        prepare_example_dataset,
        print_terminal_progress,
        repository_root_directory_path,
        resolve_assembly_directory,
        resolve_genome_set_manifest,
        resolve_registered_typing_scheme,
        run_chewbbaca_dataset,
        run_mist_dataset,
        uuid4,
    )


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # Functional scheme performance

    **Set up → Run → Review → Download**

    Evaluate how your scheme calls alleles in an assembly dataset. Completed
    runs stay available for comparison until you end the session or clear the
    functional cache. Download a single archive when you are done.
    """)


@app.cell
def _(mo):
    get_functional_cache_revision, set_functional_cache_revision = mo.state(0)
    get_active_dataset_submission, set_active_dataset_submission = mo.state(None)
    get_active_typing_submission, set_active_typing_submission = mo.state(None)
    get_recent_typing_results, set_recent_typing_results = mo.state({})
    get_assessments, set_assessments = mo.state({})
    get_run_failures, set_run_failures = mo.state({})
    get_resumed_analyses, set_resumed_analyses = mo.state({})
    return (
        get_assessments,
        get_resumed_analyses,
        get_run_failures,
        get_active_dataset_submission,
        get_active_typing_submission,
        get_functional_cache_revision,
        get_recent_typing_results,
        set_active_dataset_submission,
        set_active_typing_submission,
        set_assessments,
        set_functional_cache_revision,
        set_recent_typing_results,
        set_resumed_analyses,
        set_run_failures,
    )


@app.cell
def _(
    mo,
    set_active_dataset_submission,
    set_active_typing_submission,
):
    dataset_mode_input = mo.ui.radio(
        options={
            "Example dataset": "example",
            "Assembly directory": "directory",
            "Sample manifest": "manifest",
        },
        value="Example dataset",
        label="Dataset input mode",
        inline=True,
        on_change=lambda _value: (
            set_active_dataset_submission(None),
            set_active_typing_submission(None),
        ),
    )
    mo.vstack(
        [
            mo.md(
                """
                ## 1. Set up

                Choose an assembly dataset and confirm it before typing.
                """
            ),
            dataset_mode_input,
        ],
        gap=1,
    )
    return (dataset_mode_input,)


@app.cell
def _(
    DEFAULT_EXAMPLE_DATASET_ID,
    dataset_mode_input,
    get_functional_cache_revision,
    get_example_dataset_definitions,
    mo,
    set_active_dataset_submission,
    set_active_typing_submission,
):
    get_functional_cache_revision()
    _input_mode = dataset_mode_input.value

    if _input_mode == "example":
        _example_options = {
            definition.title: definition.example_id
            for definition in get_example_dataset_definitions()
        }
        _default_example_label = next(
            title
            for title, example_id in _example_options.items()
            if example_id == DEFAULT_EXAMPLE_DATASET_ID
        )
        _form_fields = {
            "example_dataset": mo.ui.dropdown(
                options=_example_options,
                value=_default_example_label,
                label="Example dataset",
                searchable=False,
                full_width=True,
            )
        }
        _description = mo.callout(
            "Confirming automatically downloads any missing example "
            "assemblies into .cache/functional/ with the installed atb-cli, "
            "then verifies their manifest checksums.",
            kind="info",
        )
        _submit_label = "Confirm and prepare example dataset"
    elif _input_mode == "directory":
        _form_fields = {
            "assembly_directory": mo.ui.text(
                placeholder="data/assemblies or /absolute/path/to/assemblies",
                label="Assembly directory path",
                full_width=True,
            ),
            "force_rehash": mo.ui.checkbox(
                value=False,
                label="Recalculate assembly checksums",
            ),
        }
        _description = mo.md(
            "Relative paths are resolved from the repository root. FASTA "
            "files are discovered recursively and the directory name becomes "
            "the dataset identifier."
        )
        _submit_label = "Confirm assembly directory"
    else:
        _form_fields = {
            "sample_manifest": mo.ui.text(
                placeholder="metadata/genome_sets/my-dataset.toml",
                label="Sample manifest path",
                full_width=True,
            ),
            "force_rehash": mo.ui.checkbox(
                value=False,
                label="Recalculate assembly checksums",
            ),
        }
        _description = mo.md(
            "Relative manifest paths are resolved from the repository root; "
            "assembly paths inside the manifest remain relative to its file."
        )
        _submit_label = "Confirm sample manifest"

    def _validate_dataset_configuration(configuration):
        if configuration is None or _input_mode == "example":
            return None
        _path_field = (
            "assembly_directory"
            if _input_mode == "directory"
            else "sample_manifest"
        )
        if not configuration[_path_field].strip():
            return (
                "Enter an assembly directory path."
                if _input_mode == "directory"
                else "Enter a sample manifest path."
            )
        return None

    def _submit_dataset_configuration(configuration):
        set_active_typing_submission(None)
        if configuration is None:
            set_active_dataset_submission(None)
        else:
            set_active_dataset_submission(
                {
                    "input_mode": _input_mode,
                    "configuration": configuration,
                }
            )

    dataset_configuration_form = mo.ui.form(
        mo.ui.dictionary(_form_fields),
        submit_button_label=_submit_label,
        submit_button_tooltip=(
            "Resolve, validate, and publish this dataset to downstream cells."
        ),
        show_clear_button=False,
        validate=_validate_dataset_configuration,
        on_change=_submit_dataset_configuration,
    )
    mo.vstack([_description, dataset_configuration_form], gap=1)
    return (dataset_configuration_form,)


@app.cell
def _(
    FileChecksumCache,
    functional_cache_root_directory_path,
    get_active_dataset_submission,
    mo,
    prepare_example_dataset,
    repository_root_directory_path,
    resolve_assembly_directory,
    resolve_genome_set_manifest,
):
    active_dataset_submission = get_active_dataset_submission()
    mo.stop(
        active_dataset_submission is None,
        mo.callout(
            "Apply the dataset configuration to validate and preview it.",
            kind="info",
        ),
    )
    submitted_dataset_configuration = active_dataset_submission[
        "configuration"
    ]
    checksum_cache = FileChecksumCache(
        functional_cache_root_directory_path / "file-checksums.json"
    )
    selected_dataset_input_mode = active_dataset_submission["input_mode"]
    example_provisioning_result = None

    if selected_dataset_input_mode == "example":
        _selected_example_id = submitted_dataset_configuration[
            "example_dataset"
        ]
        _example_preparation_result = prepare_example_dataset(
            _selected_example_id,
            checksum_cache=checksum_cache,
        )
        dataset_resolution = _example_preparation_result.dataset_resolution
        example_provisioning_result = (
            _example_preparation_result.provisioning_result
        )
    elif selected_dataset_input_mode == "directory":
        dataset_resolution = resolve_assembly_directory(
            submitted_dataset_configuration["assembly_directory"].strip(),
            base_directory_path=repository_root_directory_path,
            checksum_cache=checksum_cache,
            force_rehash=bool(
                submitted_dataset_configuration["force_rehash"]
            ),
        )
    else:
        dataset_resolution = resolve_genome_set_manifest(
            submitted_dataset_configuration["sample_manifest"].strip(),
            base_directory_path=repository_root_directory_path,
            checksum_cache=checksum_cache,
            force_rehash=bool(
                submitted_dataset_configuration["force_rehash"]
            ),
        )

    return (
        dataset_resolution,
        example_provisioning_result,
        selected_dataset_input_mode,
        submitted_dataset_configuration,
    )


@app.cell(hide_code=True)
def _(dataset_resolution, mo):
    resolved_dataset = dataset_resolution.dataset
    dataset_status_label = (
        "Valid — ready for a typing importer"
        if dataset_resolution.is_valid
        else "Invalid — downstream execution is blocked"
    )
    dataset_content_sha256 = (
        resolved_dataset.content_sha256
        if resolved_dataset is not None
        else "Unavailable until all blocking errors are fixed"
    )
    issue_rows = [
        {
            "Severity": issue.severity.title(),
            "Code": issue.code,
            "Location": issue.location,
            "Action": issue.message,
        }
        for issue in dataset_resolution.issues
    ]
    issue_table = (
        mo.ui.table(
            issue_rows,
            label=(
                "Table 1. Dataset validation findings. Severity distinguishes blocking "
                "errors from non-blocking warnings; Code identifies the validation check; "
                "Location identifies the affected input; Action describes the issue and "
                "what to do when a fix is available."
            ),
            selection=None,
            pagination=True,
            page_size=15,
            show_search=True,
            show_download=False,
            max_columns=None,
            max_height=500,
        )
        if issue_rows
        else mo.md("No dataset validation issues were found.")
    )

    sample_preview_rows = [
        {
            "Sample ID": sample.sample_id,
            "Assembly": str(sample.assembly_path),
            "Assembly SHA-256": sample.assembly_sha256,
            "Checksum Cache": sample.checksum_cache_status.replace("_", " ").title(),
            "Scientific Name": sample.metadata.scientific_name or "Not supplied",
            "Assembly Accession": (
                sample.metadata.assembly_accession or "Not supplied"
            ),
            "Total Length (bp)": sample.metadata.total_length_bp,
            "N50 (bp)": sample.metadata.n50_bp,
            "Completeness (%)": sample.metadata.completeness_percentage,
            "Contamination (%)": sample.metadata.contamination_percentage,
        }
        for sample in dataset_resolution.resolved_samples[:25]
    ]
    sample_preview_table = (
        mo.ui.table(
            sample_preview_rows,
            label=(
                "Table 2. Preview of up to 25 accessible assemblies. Sample ID identifies "
                "the sample; Assembly is the resolved file path; Assembly SHA-256 is the "
                "file checksum; Checksum Cache shows whether the checksum was reused or "
                "computed. Scientific Name and Assembly Accession report the organism and "
                "accession from the metadata. Total Length (bp) is the reported assembly "
                "length; N50 (bp) is the length of the sequence that brings the cumulative "
                "length to at least 50% when sequences are ordered longest first. "
                "Completeness (%) and Contamination (%) are source-reported quality "
                "estimates, not typing metrics."
            ),
            selection=None,
            pagination=True,
            page_size=10,
            show_search=True,
            show_download=False,
            max_columns=None,
            max_height=550,
        )
        if sample_preview_rows
        else mo.md("No accessible assemblies are available to preview.")
    )

    mo.vstack(
        [
            mo.md("### Confirmed dataset\n\nResults use the last confirmed configuration."),
            mo.md(
                f"""
                **{dataset_status_label}** · `{dataset_resolution.dataset_id or "Not supplied"}` ·
                {len(dataset_resolution.resolved_samples):,} assemblies ·
                {dataset_resolution.error_count:,} errors · {dataset_resolution.warning_count:,} warnings
                """
            ),
            issue_table if dataset_resolution.issues else None,
            mo.accordion({"Assembly preview and provenance": mo.vstack([
                mo.md(f"""
                - **Input:** `{dataset_resolution.input_mode}` · `{dataset_resolution.source_path}`
                - **Dataset content SHA-256:** `{dataset_content_sha256}`
                - **Checksum cache:** {dataset_resolution.checksum_cache_hit_count:,} hits,
                  {dataset_resolution.checksum_cache_miss_count:,} misses,
                  {dataset_resolution.checksum_forced_recompute_count:,} forced recalculations
                - **Assembly preview:** {min(len(sample_preview_rows), 25):,} of {len(dataset_resolution.resolved_samples):,}
                """),
                sample_preview_table,
            ])}),
        ],
        gap=1,
    )


@app.cell(hide_code=True)
def _(
    dataset_resolution,
    example_provisioning_result,
    mo,
    selected_dataset_input_mode,
    submitted_dataset_configuration,
):
    mo.stop(selected_dataset_input_mode != "example")
    _selected_example_id = submitted_dataset_configuration["example_dataset"]
    if example_provisioning_result is None:
        provisioning_heading = "Example data reused from the functional cache"
        provisioning_detail = (
            "All manifest assemblies were already present and valid, so no "
            "download command was run."
        )
        provision_kind = "success"
        atb_version_display = "Not invoked"
    else:
        provisioning_status = example_provisioning_result.status
        atb_version_display = (
            example_provisioning_result.atb_version or "Unavailable"
        )
        if provisioning_status == "completed":
            provisioning_heading = "Example data downloaded and verified"
            provisioning_detail = (
                "The missing or invalid example assemblies were placed in "
                ".cache/functional/ and passed manifest verification."
            )
            provision_kind = "success"
        elif provisioning_status == "unavailable":
            provisioning_heading = "Automatic provisioning needs atb-cli"
            provisioning_detail = (
                "Install atb-cli using the documented example-data "
                "instructions, then confirm this example again. The notebook "
                "does not install external software automatically."
            )
            provision_kind = "warn"
        elif provisioning_status == "verification_failed":
            provisioning_heading = "Downloaded example failed verification"
            provisioning_detail = (
                "The ATB command completed, but one or more assemblies are "
                "missing, unreadable, or do not match the manifest checksum."
            )
            provision_kind = "danger"
        else:
            provisioning_heading = "Automatic example download failed"
            _failure_detail = example_provisioning_result.stderr.strip()
            provisioning_detail = (
                _failure_detail[:1000]
                if _failure_detail
                else "atb-cli returned a non-zero status."
            )
            provision_kind = "danger"

    mo.callout(
        mo.md(
            f"""
            **{provisioning_heading}**

            {provisioning_detail}

            - **Example:** `{_selected_example_id}`
            - **atb-cli:** `{atb_version_display}`
            - **Dataset valid:** `{dataset_resolution.is_valid}`

            `atb-cli` is used only by example mode. Assembly-directory and
            sample-manifest inputs never invoke it. Installation and licensing
            notes are in `examples/functional_datasets/README.md`.
            """
        ),
        kind=provision_kind,
    )


@app.cell
def _(dataset_resolution, mo):
    mo.stop(
        not dataset_resolution.is_valid,
        mo.callout(
            "Resolve the dataset errors above before typing.",
            kind="danger",
        ),
    )
    functional_dataset = dataset_resolution.dataset
    return (functional_dataset,)


@app.cell(hide_code=True)
def _(
    functional_dataset,
    load_registered_typing_schemes,
    mo,
    repository_root_directory_path,
):
    _registered_schemes = load_registered_typing_schemes(
        repository_root_directory_path / "metadata" / "scheme_sources.toml",
        repository_root_directory_path,
    )
    registered_scheme_by_id = {
        scheme.scheme_id: scheme for scheme in _registered_schemes
    }
    get_preferred_typing_scheme, set_preferred_typing_scheme = mo.state(
        functional_dataset.scheme_id
    )
    return (
        get_preferred_typing_scheme,
        registered_scheme_by_id,
        set_preferred_typing_scheme,
    )


@app.cell
def _(functional_dataset, mo, set_active_typing_submission):
    mo.stop(functional_dataset is None)
    typing_tool_input = mo.ui.dropdown(
        options={"MiST": "mist", "chewBBACA": "chewbbaca"},
        value="MiST",
        label="Typing tool",
        searchable=False,
        on_change=lambda _value: set_active_typing_submission(None),
    )
    mo.vstack(
        [
            mo.md(
                """
                ## 2. Run typing

                MiST supports allele calling for registered MLST and cgMLST
                schemes; it does not assign sequence types (STs). chewBBACA
                supports cgMLST only and can also import native results.
                """
            ),
            typing_tool_input,
        ],
        gap=1,
    )
    return (typing_tool_input,)


@app.cell
def _(
    functional_dataset,
    get_preferred_typing_scheme,
    mo,
    registered_scheme_by_id,
    set_active_typing_submission,
    set_preferred_typing_scheme,
    typing_tool_input,
):
    _eligible = {
        scheme_id: scheme
        for scheme_id, scheme in registered_scheme_by_id.items()
        if typing_tool_input.value == "mist" or scheme.scheme_type == "cgMLST"
    }
    mo.stop(
        not _eligible, mo.callout("No registered schemes for this tool.", kind="warn")
    )
    _preferred_id = get_preferred_typing_scheme()
    _first_cgmlst_id = next(
        (
            scheme_id for scheme_id, scheme in _eligible.items()
            if scheme.scheme_type == "cgMLST"
        ),
        next(iter(_eligible)),
    )
    _default_id = next(
        (
            scheme_id for scheme_id in (_preferred_id, functional_dataset.scheme_id)
            if scheme_id in _eligible
        ),
        _first_cgmlst_id,
    )
    if _default_id != _preferred_id:
        set_preferred_typing_scheme(_default_id)
    _scheme_labels = {
        scheme_id: f"{scheme.organism_label} — {scheme_id}"
        for scheme_id, scheme in _eligible.items()
    }

    def _select_scheme(scheme_id):
        set_preferred_typing_scheme(scheme_id)
        set_active_typing_submission(None)

    typing_scheme_input = mo.ui.dropdown(
        options={label: scheme_id for scheme_id, label in _scheme_labels.items()},
        value=_scheme_labels[_default_id],
        label="Registered scheme",
        searchable=True,
        full_width=True,
        on_change=_select_scheme,
    )
    typing_call_source_input = mo.ui.radio(
        options={
            "Run chewBBACA": "run",
            "Import existing results": "import",
        },
        value="Run chewBBACA",
        label="Call source",
        inline=True,
        on_change=lambda _value: set_active_typing_submission(None),
    )
    mo.output.replace(typing_scheme_input)
    return typing_call_source_input, typing_scheme_input


@app.cell(hide_code=True)
def _(mo, typing_call_source_input, typing_tool_input):
    mo.stop(typing_tool_input.value != "chewbbaca")
    mo.output.replace(mo.accordion({"Advanced: use existing chewBBACA calls": typing_call_source_input}))


@app.cell
def _(
    calculate_default_worker_count,
    get_available_cpu_count,
    mo,
    set_active_typing_submission,
    typing_call_source_input,
    typing_scheme_input,
    typing_tool_input,
    uuid4,
):
    _tool_id = typing_tool_input.value
    _is_mist = _tool_id == "mist"
    _call_source = "run" if _is_mist else typing_call_source_input.value
    if _call_source == "run":
        _typing_fields = {}
        if not _is_mist:
            _typing_fields["training_file_path"] = mo.ui.text(
                label="Optional Prodigal training file",
                placeholder="Leave empty to use chewBBACA defaults",
                full_width=True,
            )
        _typing_fields.update(
            cpu_count=mo.ui.number(
                start=1,
                step=1,
                value=calculate_default_worker_count(
                    get_available_cpu_count()
                ),
                label="CPU worker budget",
            ),
            force_recompute=mo.ui.checkbox(
                value=False,
                label="Force scheme preparation and call recomputation",
            ),
        )
        _typing_description = mo.callout(
            "MiST 1.5.0 and its external tools must be available on PATH. "
            "The registered source scheme is indexed automatically."
            if _is_mist
            else "The registered scheme is prepared automatically and cached. "
            "Assemblies are called independently so successful sample results "
            "can be reused across datasets and notebook sessions.",
            kind="info",
        )
        _typing_submit_label = "Run or reuse MiST" if _is_mist else "Run or reuse chewBBACA"
    else:
        _typing_fields = {
            "result_directory_path": mo.ui.text(
                label="Native chewBBACA result directory",
                placeholder="results/chewbbaca or /absolute/path/to/results",
                full_width=True,
            ),
            "force_reparse": mo.ui.checkbox(
                value=False,
                label="Force native-result reparse",
            ),
        }
        _typing_description = mo.callout(
            "Import expects results_alleles.tsv in the selected directory, "
            "or in its one unambiguous timestamped child. It does not run "
            "PrepExternalSchema or AlleleCall.",
            kind="info",
        )
        _typing_submit_label = "Import or reuse native results"

    def _validate_typing_configuration(configuration):
        if configuration is None:
            return None
        if _call_source == "import" and not configuration[
            "result_directory_path"
        ].strip():
            return "Enter a native chewBBACA result directory path."
        if _call_source == "run":
            _workers = configuration["cpu_count"]
            if (
                not isinstance(_workers, (int, float))
                or _workers < 1
                or _workers % 1 != 0
            ):
                return "Enter a positive whole number for the CPU worker budget."
        return None

    def _submit_typing_configuration(configuration):
        if configuration is None:
            set_active_typing_submission(None)
            return
        set_active_typing_submission(
            {
                "run_id": uuid4().hex,
                "tool_id": _tool_id,
                "scheme_id": typing_scheme_input.value,
                "call_source": _call_source,
                "configuration": configuration,
            }
        )

    _path_fields = [key for key in _typing_fields if key == "result_directory_path"]
    _field_layout = mo.vstack([
        *[mo.md("{" + key + "}") for key in _path_fields],
        mo.accordion({"Advanced typing options": mo.vstack([
            _typing_description,
            *[mo.md("{" + key + "}") for key in _typing_fields if key not in _path_fields],
        ])}),
    ])
    typing_configuration_form = mo.ui.form(
        mo.ui.batch(_field_layout, _typing_fields),
        submit_button_label=_typing_submit_label,
        show_clear_button=False,
        validate=_validate_typing_configuration,
        on_change=_submit_typing_configuration,
    )
    mo.output.replace(typing_configuration_form)
    return (typing_configuration_form,)


@app.cell
def _(
    ChewBBACAPreparationSettings,
    FileChecksumCache,
    FunctionalResultCache,
    Path,
    create_source_allele_sequence_hashes,
    functional_cache_root_directory_path,
    functional_dataset,
    get_active_typing_submission,
    import_chewbbaca_results,
    inspect_chewbbaca_source_scheme,
    json,
    mo,
    prepare_chewbbaca_schema,
    print_terminal_progress,
    registered_scheme_by_id,
    repository_root_directory_path,
    resolve_registered_typing_scheme,
    run_chewbbaca_dataset,
    run_mist_dataset,
    set_run_failures,
):
    active_typing_submission = get_active_typing_submission()
    mo.stop(
        active_typing_submission is None,
        mo.callout(
            "Submit a typing configuration to run or import functional calls.",
            kind="info",
        ),
    )
    def _record_failure():
        set_run_failures(lambda failures: {
            **failures,
            active_typing_submission["run_id"]: {
                "dataset": functional_dataset.dataset_id,
                "scheme": active_typing_submission["scheme_id"],
                "caller": active_typing_submission["tool_id"],
                "status": "failed",
            },
        })

    submitted_typing_configuration = active_typing_submission["configuration"]
    selected_registered_scheme = registered_scheme_by_id[
        active_typing_submission["scheme_id"]
    ]
    mo.stop(
        active_typing_submission["tool_id"] == "chewbbaca"
        and selected_registered_scheme.scheme_type != "cgMLST",
        mo.callout("chewBBACA requires a registered cgMLST scheme.", kind="warn"),
    )
    _typing_checksum_cache = FileChecksumCache(
        functional_cache_root_directory_path / "file-checksums.json"
    )
    try:
        resolved_functional_scheme = resolve_registered_typing_scheme(
            selected_registered_scheme,
            checksum_cache=_typing_checksum_cache,
        )
    except (OSError, RuntimeError, TypeError, ValueError) as _scheme_error:
        _record_failure()
        mo.stop(
            True,
            mo.callout(
                "The registered scheme could not be resolved: "
                f"{str(_scheme_error)[:2000]}",
                kind="danger",
            ),
        )
    _functional_result_cache = FunctionalResultCache(
        functional_cache_root_directory_path
    )
    prepared_chewbbaca_schema = None
    _sample_total = len(functional_dataset.samples)

    def _progress_reporter(bar):
        previous = 0

        def report(completed, total, message):
            nonlocal previous
            print_terminal_progress(completed, total, message)
            bar.update(increment=completed - previous, subtitle=message)
            previous = completed

        return report

    if active_typing_submission["tool_id"] == "mist":
        try:
            with mo.status.progress_bar(
                total=_sample_total, title="MiST assembly progress",
                show_rate=False, show_eta=False,
            ) as _bar:
                functional_typing_result = run_mist_dataset(
                    functional_dataset,
                    resolved_functional_scheme,
                    cache_root_directory_path=functional_cache_root_directory_path,
                    worker_count=int(submitted_typing_configuration["cpu_count"]),
                    force_recompute=bool(submitted_typing_configuration["force_recompute"]),
                    on_progress=_progress_reporter(_bar),
                )
        except (OSError, RuntimeError, TypeError, ValueError) as _typing_error:
            _record_failure()
            mo.stop(
                True,
                mo.callout(
                    f"MiST could not publish a result: {str(_typing_error)[:2000]}",
                    kind="danger",
                ),
            )
        _operation = json.loads(functional_typing_result.operational_parameters_json)
        typing_operation_cache_status = _operation["index_cache_status"]
        typing_operation_message = "MiST index cache status"
        typing_dependency_versions = _operation["dependency_versions"]
    elif active_typing_submission["call_source"] == "run":
        _training_path_text = submitted_typing_configuration[
            "training_file_path"
        ].strip()
        _training_path = None
        if _training_path_text:
            _training_path = Path(_training_path_text).expanduser()
            if not _training_path.is_absolute():
                _training_path = repository_root_directory_path / _training_path
        try:
            with mo.status.progress_bar(
                total=_sample_total, title="chewBBACA assembly progress",
                show_rate=False, show_eta=False,
            ) as _bar:
                _report = _progress_reporter(_bar)
                _report(0, _sample_total, "chewBBACA: preparing or reusing the schema")
                prepared_chewbbaca_schema = prepare_chewbbaca_schema(
                    resolved_functional_scheme,
                    cache_root_directory_path=functional_cache_root_directory_path,
                    settings=ChewBBACAPreparationSettings(
                        training_file_path=_training_path
                    ),
                    cpu_count=int(submitted_typing_configuration["cpu_count"]),
                    force_recompute=bool(
                        submitted_typing_configuration["force_recompute"]
                    ),
                )
                _report(
                    0, _sample_total,
                    f"chewBBACA: schema ready ({prepared_chewbbaca_schema.cache_status})",
                )
                functional_typing_result = run_chewbbaca_dataset(
                    functional_dataset,
                    prepared_chewbbaca_schema,
                    cache_root_directory_path=functional_cache_root_directory_path,
                    result_cache=_functional_result_cache,
                    cpu_count=int(submitted_typing_configuration["cpu_count"]),
                    force_recompute=bool(
                        submitted_typing_configuration["force_recompute"]
                    ),
                    on_progress=_report,
                )
        except (OSError, RuntimeError, TypeError, ValueError) as _typing_error:
            _record_failure()
            mo.stop(
                True,
                mo.callout(
                    "Functional typing failed before a result could be "
                    f"published: {str(_typing_error)[:2000]}",
                    kind="danger",
                ),
            )
        typing_operation_cache_status = prepared_chewbbaca_schema.cache_status
        typing_operation_message = "Schema preparation cache status"
        typing_dependency_versions = {
            "pyrodigal": prepared_chewbbaca_schema.tool_versions.pyrodigal,
            "blastp": prepared_chewbbaca_schema.tool_versions.blastp,
        }
    else:
        _result_path = Path(
            submitted_typing_configuration["result_directory_path"].strip()
        ).expanduser()
        if not _result_path.is_absolute():
            _result_path = repository_root_directory_path / _result_path
        try:
            print_terminal_progress(0, 1, "chewBBACA: validating or reusing native results")
            inspected_source_scheme = inspect_chewbbaca_source_scheme(
                resolved_functional_scheme,
                cache_root_directory_path=functional_cache_root_directory_path,
            )
            with mo.status.spinner(
                title="Importing or reusing native chewBBACA results",
                subtitle="Native evidence is validated before calls are published.",
            ):
                _imported_result = import_chewbbaca_results(
                    _result_path,
                    dataset=functional_dataset,
                    scheme_id=resolved_functional_scheme.scheme_id,
                    scheme_content_sha256=resolved_functional_scheme.content_sha256,
                    source_locus_ids=inspected_source_scheme.source_locus_ids,
                    exact_allele_sequence_hashes=create_source_allele_sequence_hashes(
                        inspected_source_scheme
                    ),
                    result_cache=_functional_result_cache,
                    force_reparse=bool(
                        submitted_typing_configuration["force_reparse"]
                    ),
                )
        except (OSError, RuntimeError, TypeError, ValueError) as _typing_error:
            _record_failure()
            mo.stop(
                True,
                mo.callout(
                    "Native-result import failed before calls could be "
                    f"published: {str(_typing_error)[:2000]}",
                    kind="danger",
                ),
            )
        print_terminal_progress(
            1, 1, f"chewBBACA: native results ready ({_imported_result.cache_status})"
        )
        functional_typing_result = _imported_result.result
        typing_operation_cache_status = _imported_result.cache_status
        typing_operation_message = _imported_result.message
        typing_dependency_versions = {"pyrodigal": "unknown", "blastp": "unknown"}

    return (
        active_typing_submission,
        functional_typing_result,
        prepared_chewbbaca_schema,
        resolved_functional_scheme,
        selected_registered_scheme,
        typing_dependency_versions,
        typing_operation_cache_status,
        typing_operation_message,
    )


@app.cell
def _(
    calculate_functional_summaries,
    calculate_lineage_summary,
    functional_dataset,
    functional_typing_result,
):
    functional_summaries = calculate_functional_summaries(functional_typing_result)
    lineage_summary = calculate_lineage_summary(functional_typing_result, functional_dataset)
    return functional_summaries, lineage_summary


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## 3. Review
    """)


@app.cell(hide_code=True)
def _(
    functional_dataset,
    functional_summaries,
    functional_typing_result,
    lineage_summary,
    mo,
    prepared_chewbbaca_schema,
    resolved_functional_scheme,
    selected_registered_scheme,
    typing_dependency_versions,
    typing_operation_cache_status,
    typing_operation_message,
):
    _manifest_mismatch = (
        functional_dataset.scheme_id is not None
        and functional_dataset.scheme_id != functional_typing_result.scheme_id
    )
    _status_rows = [
        {
            "Sample ID": status.sample_id,
            "State": status.state.replace("_", " ").title(),
            "Cache status": status.cache_status.replace("_", " ").title(),
            "Message": status.message,
        }
        for status in functional_typing_result.sample_statuses
    ]
    _genome_rows = [
        {
            "Sample ID": summary.sample_id,
            "Completeness (%)": summary.completeness_percentage,
            "Successful": summary.successful_call_count,
            "Evaluated denominator": summary.evaluated_locus_count,
            "Absent": summary.absent_count,
            "Unclassified": summary.missing_count,
            "Partial": summary.partial_count,
            "Multicopy": summary.multicopy_count,
            "Tool failure": summary.tool_failure_count,
            "Excluded": summary.excluded_count,
            "Unevaluated": summary.unevaluated_count,
        }
        for summary in functional_summaries.genomes
    ]
    _locus_rows = [
        {
            "Locus ID": summary.locus_id,
            "Prevalence (%)": summary.prevalence_percentage,
            "Multicopy frequency (%)": summary.multicopy_frequency_percentage,
            "Successful": summary.successful_call_count,
            "Evaluated denominator": summary.evaluated_genome_count,
            "Absent": summary.absent_count,
            "Unclassified": summary.missing_count,
            "Partial": summary.partial_count,
            "Multicopy": summary.multicopy_count,
            "Tool failure": summary.tool_failure_count,
            "Excluded": summary.excluded_count,
            "Unevaluated": summary.unevaluated_count,
        }
        for summary in functional_summaries.loci[:500]
    ]
    _call_rows = [
        {
            "Sample ID": call.sample_id,
            "Locus ID": call.locus_id,
            "State": "unclassified" if call.state == "missing" else call.state,
            "Allele ID": call.allele_id,
            "Raw classification": call.raw_classification,
            "Allele sequence SHA-256": call.allele_sequence_sha256,
        }
        for call in functional_typing_result.calls[:500]
    ]
    _lineage_rows = [
        {
            "Lineage": row.lineage,
            "Locus ID": row.locus_id,
            "Samples": row.sample_count,
            "Evaluated denominator": row.evaluated_genome_count,
            "Absent": row.absent_count,
            "Unclassified": row.missing_count,
            "Partial": row.partial_count,
            "Multicopy": row.multicopy_count,
            "Unsuccessful (%)": row.unsuccessful_percentage,
        }
        for row in lineage_summary.loci[:500]
    ]
    if functional_typing_result.tool_id == "mist":
        _preparation_text = "MiST indexed the registered source allele files."
    elif prepared_chewbbaca_schema is None:
        _preparation_text = "Native results imported without schema preparation."
    else:
        _preparation_text = (
            f"{len(prepared_chewbbaca_schema.callable_locus_ids):,} callable loci; "
            f"{len(prepared_chewbbaca_schema.excluded_locus_ids):,} preparation exclusions."
        )
    _dependency_version_text = "; ".join(
        f"{name} `{version}`" for name, version in typing_dependency_versions.items()
    )
    _sample_states = {
        status.state for status in functional_typing_result.sample_statuses
    }
    if _sample_states == {"success"}:
        _stage_status = "Complete"
    elif "success" in _sample_states:
        _stage_status = "Partial"
    elif "tool_failure" in _sample_states:
        _stage_status = "Failed"
    else:
        _stage_status = "Unevaluated"
    _mismatch_notice = (
        mo.callout(
            "The selected scheme differs from the scheme declared by the "
            "dataset manifest. Results remain valid but this mismatch is "
            "retained in exported provenance.",
            kind="warn",
        )
        if _manifest_mismatch
        else mo.md("")
    )
    _warning_rows = tuple(functional_typing_result.warnings[:20])
    _warnings_notice = (
        mo.callout(
            mo.md(
                "**Typing and provenance warnings**\n\n"
                + "\n".join(f"- {warning}" for warning in _warning_rows)
                + (
                    "\n- Additional warnings are retained in the result bundle."
                    if len(functional_typing_result.warnings) > len(_warning_rows)
                    else ""
                )
            ),
            kind="warn",
        )
        if _warning_rows
        else mo.md("")
    )
    mo.vstack(
        [
            mo.md(
                f"""
                ### Latest typing result

                - **Dataset:** `{functional_typing_result.dataset_id}`
                - **Scheme:** `{functional_typing_result.scheme_id}`
                - **Tool:** `{functional_typing_result.tool_id}`
                  `{functional_typing_result.tool_version}`
                - **Stage status:** **{_stage_status}**
                - **Source loci:** {functional_summaries.dataset.source_locus_count:,}
                - **Callable loci:** {functional_summaries.dataset.callable_locus_count:,}
                - **Excluded loci:** {functional_summaries.dataset.excluded_locus_count:,}
                - **Evaluated samples:** {functional_summaries.dataset.evaluated_sample_count:,}
                - **Failed samples:** {functional_summaries.dataset.failed_sample_count:,}
                """
            ),
            _mismatch_notice,
            _warnings_notice,
            mo.accordion({"Execution details and cache": mo.vstack([
            mo.md(f"""
                **Scheme SHA-256:** `{resolved_functional_scheme.content_sha256}`

                **Operation cache:** `{typing_operation_cache_status}` — {typing_operation_message}

                **Schema preparation:** {_preparation_text}

                **Dependency versions:** {_dependency_version_text}

                **Scientific parameters:**
                `{functional_typing_result.scientific_parameters_json}`

                **Operational parameters:**
                `{functional_typing_result.operational_parameters_json}`

                Registered scheme: **{selected_registered_scheme.organism_label}** ({selected_registered_scheme.scheme_type}).
                Scientific parameters and operational CPU settings are retained
                separately in the normalized result and export.
                """
            ),

            mo.ui.table(
                _status_rows,
                label=(
                    "Table 3. Typing execution and cache status by sample. Sample ID "
                    "identifies the assembly sample; State is the typing outcome; Cache "
                    "status shows whether the result was reused, recomputed, or not cached; "
                    "Message gives diagnostics or details about result reuse."
                ),
                selection=None,
                show_download=False,
                pagination=True,
                page_size=15,
            ),
            ])}),
            mo.md("#### Per-genome completeness and call states"),
            mo.ui.table(
                _genome_rows,
                label=(
                    "Table 4. Typing completeness by genome. Sample ID identifies the "
                    "assembly sample. Successful counts exact and novel calls; Evaluated "
                    "denominator counts successful, absent, unclassified, partial, and "
                    "multicopy loci. Completeness (%) is Successful divided by Evaluated "
                    "denominator, expressed as a percentage. Absent, Unclassified, Partial, "
                    "Multicopy, Tool failure, Excluded, and Unevaluated count loci in each "
                    "call state; the last three do not enter the denominator."
                ),
                selection=None,
                show_download=False,
                pagination=True,
                page_size=15,
            ),
            mo.accordion({"Locus, individual call and lineage details": mo.vstack([
            mo.md(
                f"#### Per-locus prevalence and multicopy "
                f"({len(_locus_rows):,} of {len(functional_summaries.loci):,})"
            ),
            mo.ui.table(
                _locus_rows,
                label=(
                    "Table 5. Allele-call prevalence and multicopy frequency by locus. "
                    "Locus ID identifies the scheme locus. Successful counts genomes with "
                    "an exact or novel call; Evaluated denominator counts these genomes "
                    "plus those with absent, unclassified, partial, or multicopy calls. "
                    "Prevalence (%) and Multicopy frequency (%) use that denominator and "
                    "count successful and multicopy calls, respectively. Absent, Unclassified, "
                    "Partial, Multicopy, Tool failure, Excluded, and Unevaluated count "
                    "genomes in each call state; the last three do not enter the denominator."
                ),
                selection=None,
                show_download=False,
                pagination=True,
                page_size=20,
            ),
            mo.md(
                f"### Normalized-call preview "
                f"({len(_call_rows):,} of {len(functional_typing_result.calls):,})"
            ),
            mo.ui.table(
                _call_rows,
                label=(
                    "Table 6. Preview of normalized allele calls. Sample ID and Locus ID "
                    "identify the assembly sample and scheme locus. State is the standardized "
                    "call outcome; Allele ID identifies the assigned allele when available; "
                    "Raw classification records the native or adapter category when "
                    "available; Allele sequence SHA-256 is the digest of the called "
                    "allele sequence when available. Absent means the caller reported "
                    "‘locus not found’; Unclassified means it returned a row without a "
                    "call classification (stored as `missing` in exports)."
                ),
                selection=None,
                show_download=False,
                pagination=True,
                page_size=20,
            ),
            mo.md("### Unsuccessful calls by lineage and locus"),
            mo.md(
                f"**{lineage_summary.lineage_count:,}** declared lineages. "
                f"**{lineage_summary.unlabeled_sample_count:,}** samples without a "
                "lineage label are omitted here but remain in the overall summaries."
            ),
            mo.vstack([
                mo.md(
                    f"Showing {len(_lineage_rows):,} of {len(lineage_summary.loci):,} "
                    "lineage–locus pairs. The full table is in the result bundle."
                ),
                mo.ui.table(
                    _lineage_rows,
                    label=(
                        "Table 7. Unsuccessful calls by lineage and locus. Lineage is the "
                        "manifest label; Locus ID identifies the scheme locus. Samples "
                        "counts all samples in that lineage; Evaluated denominator excludes "
                        "tool failures, excluded calls, and unevaluated calls. Absent, "
                        "Unclassified, Partial, and Multicopy count calls in each state. "
                        "Unsuccessful (%) is their sum divided by Evaluated denominator, "
                        "expressed as a percentage and unavailable when the denominator is zero."
                    ),
                    selection=None,
                    show_download=False,
                    pagination=True,
                    page_size=20,
                ),
            ]) if _lineage_rows else mo.md(
                "Lineage summaries are unavailable: no samples have declared lineage labels."
            ),
            ])}),
        ],
        gap=1,
    )


@app.cell(hide_code=True)
def _(
    active_typing_submission,
    create_functional_evaluation_bundle,
    functional_dataset,
    functional_summaries,
    functional_typing_result,
    prepared_chewbbaca_schema,
    selected_registered_scheme,
    mo,
    set_recent_typing_results,
    typing_dependency_versions,
):
    _sample_licenses = tuple(
        dict.fromkeys(
            sample.metadata.source_license
            for sample in functional_dataset.samples
            if sample.metadata.source_license
        )
    )
    _sample_citations = tuple(
        dict.fromkeys(
            sample.metadata.source_citation
            for sample in functional_dataset.samples
            if sample.metadata.source_citation
        )
    )
    _scheme_metadata = dict(selected_registered_scheme.inventory_record)
    _scheme_license = _scheme_metadata.get("source_license")
    _scheme_citation = _scheme_metadata.get("source_citation")
    _preparation_findings = (
        ()
        if prepared_chewbbaca_schema is None
        else prepared_chewbbaca_schema.warnings
    )
    _is_mist = functional_typing_result.tool_id == "mist"
    _tool_citation = (
        "Bogaerts et al. (2025), doi:10.1186/s12864-025-12324-z"
        if _is_mist else "Silva et al. (2018), doi:10.1099/mgen.0.000166"
    )
    _tool_license = "MiST: GPL-3.0-or-later" if _is_mist else "chewBBACA: GPL-3.0"

    def _build_functional_evaluation_bundle():
        return create_functional_evaluation_bundle(
            functional_typing_result,
            dataset=functional_dataset,
            summaries=functional_summaries,
            registered_scheme=selected_registered_scheme,
            preparation_findings=_preparation_findings,
            citations=tuple(
                value
                for value in (
                    *_sample_citations,
                    _scheme_citation,
                    _tool_citation,
                )
                if value
            ),
            licensing_information=tuple(
                value
                for value in (
                    *_sample_licenses,
                    _scheme_license,
                    _tool_license,
                )
                if value
            ),
            dependency_versions=typing_dependency_versions,
            extra_provenance={
                "dataset_declared_scheme_id": functional_dataset.scheme_id,
                "scheme_manifest_mismatch": (
                    functional_dataset.scheme_id is not None
                    and functional_dataset.scheme_id
                    != functional_typing_result.scheme_id
                ),
            },
        )

    # The per-run exporter verifies summaries. Do that once now, not on download.
    try:
        _run_bundle = _build_functional_evaluation_bundle()
    except (OSError, ValueError) as _error:
        mo.stop(True, mo.callout(f"Could not retain the run for download: {_error}", kind="danger"))
    set_recent_typing_results(lambda runs: {
        **runs,
        active_typing_submission["run_id"]: (functional_typing_result, _run_bundle),
    })


@app.cell(hide_code=True)
def _(functional_analysis_bundle, get_recent_typing_results, get_resumed_analyses, mo, set_resumed_analyses):
    from hashlib import sha256 as _sha256

    def _resume(files):
        if not files:
            return
        _data = files[0].contents
        _digest = _sha256(_data).hexdigest()
        _previous = get_resumed_analyses()
        if _digest in _previous:
            mo.status.toast("Already resumed", "These results are already available in this session.")
            return
        try:
            _archive = functional_analysis_bundle.load_functional_analysis_bundle(_data)
            if _archive.runs.keys() & get_recent_typing_results().keys():
                raise ValueError("An imported run is already in this session. Keep using the session copy.")
            for _older in _previous.values():
                for _group in ("run_bundles", "comparisons", "validations"):
                    _old_artifacts, _new_artifacts = getattr(_older, _group), getattr(_archive, _group)
                    if any(_old_artifacts[key] != _new_artifacts[key] for key in _old_artifacts.keys() & _new_artifacts.keys()):
                        raise ValueError("This archive reuses an artifact ID with different contents.")
        except (ValueError, OSError) as _error:
            mo.status.toast("Could not resume", str(_error), kind="danger")
            return
        set_resumed_analyses(lambda analyses: {**analyses, _digest: _archive})
        mo.status.toast("Analysis resumed", f"Restored {len(_archive.runs):,} typing runs.")

    resume_analysis_form = mo.ui.form(
        mo.ui.file(filetypes=[".zip"], max_size=128 * 1024**2, label="Saved analysis or typing ZIP"),
        submit_button_label="Resume analysis",
        on_change=_resume,
    )
    mo.accordion({"Resume from a saved analysis": mo.vstack([
        mo.md("Open a full analysis ZIP or an older single-run ZIP. You do not need to upload runs completed in this session."),
        resume_analysis_form,
    ])})


@app.cell(hide_code=True)
def _(get_recent_typing_results, get_resumed_analyses, get_run_failures, mo):
    review_runs = {}
    for _archive in get_resumed_analyses().values():
        for _run_id, _result in _archive.runs.items():
            review_runs[_run_id] = (_result, _archive.run_bundles[_run_id])
    review_runs.update(get_recent_typing_results())
    review_run_labels = {
        _run_id: f"{_index}. {_run.dataset_id} · {_run.scheme_id} · {_run.tool_id}"
        for _index, (_run_id, (_run, _)) in enumerate(review_runs.items(), 1)
    }
    _rows = []
    for _run_id, (_run, _) in review_runs.items():
        _total = len(_run.sample_statuses)
        _successful = sum(status.state == "success" for status in _run.sample_statuses)
        _status = "Complete" if _total and _successful == _total else ("Partial" if _successful else "No successful samples")
        _rows.append({"Run": review_run_labels[_run_id], "Status": _status, "Successful samples": f"{_successful}/{_total}"})
    for _failure in get_run_failures().values():
        _rows.append({"Run": f"{_failure['dataset']} · {_failure['scheme']} · {_failure['caller']}", "Status": "Failed before calls were published", "Successful samples": "—"})
    mo.vstack([
        mo.md("### Typing history\n\nCompare retained runs directly in this notebook."),
        mo.ui.table(_rows, selection=None, show_download=False, label=(
            "Table 8. Typing history. Run gives the dataset, scheme and caller. Status describes "
            "execution, not call completeness. Successful samples shows how many sample typing "
            "operations completed out of those submitted."
        )) if _rows else mo.md("No typing runs yet. Run typing above or resume a saved analysis."),
    ])
    return review_run_labels, review_runs


@app.cell(hide_code=True)
def _(mo, review_runs):
    from itertools import combinations as _combinations

    mo.stop(len(review_runs) < 2, mo.md("### Compare runs\n\nComplete or resume two typing runs to compare them."))
    _candidates = {mode: [] for mode in ("callers", "schemes", "repeat", "depth")}
    for (_left_id, (_left, _)), (_right_id, (_right, _)) in _combinations(review_runs.items(), 2):
        _same_scheme = (_left.scheme_id, _left.scheme_content_sha256) == (
            _right.scheme_id, _right.scheme_content_sha256,
        ) and set(_left.source_locus_ids) == set(_right.source_locus_ids)
        _same_dataset = _left.dataset_content_sha256 == _right.dataset_content_sha256
        _pair = (_left_id, _right_id)
        _callers = {_left.tool_id, _right.tool_id}
        if _callers == {"mist", "chewbbaca"} and _same_scheme and _same_dataset:
            _candidates["callers"].append(_pair)
        if len(_callers) == 1 and "unknown" not in _callers:
            if _left.scheme_content_sha256 != _right.scheme_content_sha256:
                _candidates["schemes"].append(_pair)
            if _same_scheme:
                _candidates["depth"].append(_pair)
                if _same_dataset:
                    _candidates["repeat"].append(_pair)
    _mode_labels = {
        "Compare callers (same scheme)": "callers",
        "Compare schemes (same caller)": "schemes",
        "Compare repeat runs": "repeat",
        "Compare sequencing depths": "depth",
    }
    comparison_candidates = _candidates
    comparison_mode_input = mo.ui.dropdown(
        options=_mode_labels,
        value=next((label for label, mode in _mode_labels.items() if _candidates[mode]), None),
        label="Comparison type",
    )
    mo.vstack([mo.md("### Compare runs"), comparison_mode_input])
    return comparison_candidates, comparison_mode_input


@app.cell(hide_code=True)
def _(comparison_candidates, comparison_mode_input, mo, review_run_labels):
    _mode = comparison_mode_input.value
    mo.stop(_mode is None, mo.md("Choose a comparison type."))
    _pairs = comparison_candidates[_mode]
    mo.stop(not _pairs, mo.callout("No compatible runs for this comparison type.", kind="info"))
    _default = _pairs[0] if len(_pairs) == 1 else (None, None)
    _participating = {run_id for pair in _pairs for run_id in pair}
    _options = {label: run_id for run_id, label in review_run_labels.items() if run_id in _participating}
    _fields = {
        side: mo.ui.dropdown(
            options=_options, value=review_run_labels.get(run_id), label=f"{side.title()} run",
        )
        for side, run_id in zip(("left", "right"), _default, strict=True)
    }
    _fields["minimum"] = mo.ui.number(start=1, step=1, value=1, label="Minimum shared loci for distances")
    if _mode == "depth":
        _fields["pairs"] = mo.ui.file(filetypes=[".tsv"], label="Required depth pairing TSV")
        mo.output.append(mo.md("Pair samples with `left_sample_id`, `right_sample_id`, `left_depth`, and `right_depth`."))
    if _mode == "schemes":
        _fields["loci"] = mo.ui.file(filetypes=[".tsv"], label="Optional verified locus map TSV")
        mo.output.append(mo.md("Without a map, compare completeness and distances, not individual loci. A map uses `left_locus_id` and `right_locus_id`."))
    saved_comparison_form = mo.ui.form(
        mo.ui.dictionary(_fields), submit_button_label="Compare selected runs"
    )
    mo.output.append(saved_comparison_form)
    return (saved_comparison_form,)


@app.cell(hide_code=True)
def _(comparison_mode_input, functional_run_comparison, mo, review_runs, saved_comparison_form, set_assessments, uuid4):
    from dataclasses import replace as _replace

    _configuration = saved_comparison_form.value
    mo.stop(_configuration is None)
    mo.stop(
        not _configuration["left"] or not _configuration["right"]
        or _configuration["left"] == _configuration["right"],
        mo.callout("Select two different typing runs.", kind="warn"),
    )
    _minimum = _configuration["minimum"]
    mo.stop(
        _minimum is None or _minimum < 1 or _minimum % 1 != 0,
        mo.callout("Enter a positive whole number of shared loci.", kind="warn"),
    )

    def _optional_tsv(key):
        _files = _configuration.get(key)
        return _files[0].contents.decode("utf-8") if _files else None

    _assessment_id = uuid4().hex
    _mode = comparison_mode_input.value
    _left_id, _right_id = _configuration["left"], _configuration["right"]
    _stage = {"kind": "comparison", "mode": _mode, "left_run_id": _left_id, "right_run_id": _right_id}
    try:
        with mo.status.spinner(title="Comparing selected runs"):
            _left = review_runs[_left_id][0]
            _right = review_runs[_right_id][0]
            _report = functional_run_comparison.compare_saved_runs(
                _left,
                _right,
                mode=_mode,
                minimum_shared_loci=int(_minimum),
                pairing_tsv=_optional_tsv("pairs"),
                locus_mapping_tsv=_optional_tsv("loci"),
            )
            _report = _replace(_report, provenance={
                **_report.provenance,
                "left_run_id": _left_id,
                "right_run_id": _right_id,
            })
    except (KeyError, ValueError, OSError) as _error:
        set_assessments(lambda items: {**items, _assessment_id: ({**_stage, "status": "failed"}, None)})
        mo.stop(True, mo.callout(f"Cannot compare selected runs: {_error}", kind="warn"))

    set_assessments(lambda items: {
        **items, _assessment_id: (
            {**_stage, "status": "complete"},
            lambda: functional_run_comparison.create_saved_comparison_bundle(_report),
        ),
    })

    _run_rows = [
        {
            "Side": _side,
            "Dataset": _run.dataset_id,
            "Caller": _run.tool_id,
            "Version": _run.tool_version,
            "Scheme": _run.scheme_id,
            "Samples": len(_run.sample_statuses),
            "Scientific settings": _run.scientific_parameters_json,
        }
        for _side, _run in (("First", _left), ("Second", _right))
    ]
    def _agreement(key):
        value = _report.summary[key]
        return "unavailable" if value is None else f"{value:.1f}%"

    _notices = [mo.md(
        f"**{_report.summary['paired_sample_count']:,} paired samples** · "
        f"**Call-state agreement:** {_agreement('state_agreement_percentage')} · "
        f"**Sequence agreement:** {_agreement('hash_agreement_percentage')}\n\n"
        "Agreement is not accuracy. Neither run is treated as ground truth."
    )]
    if _report.mode == "callers" and (_left.native_input_sha256 or _right.native_input_sha256):
        _notices.append(mo.callout(
            "Native imports are linked by sample ID and do not independently verify which assembly bytes were used.",
            kind="info",
        ))
    if not _report.sample_rows:
        _notices.append(mo.callout("No samples were paired. See the overlap report for details.", kind="warn"))
    if _report.mode == "repeat":
        _notices.append(mo.callout(
            "Matching results do not prove independent execution. For a controlled repeat, "
            "match caller version and settings and force call recomputation.", kind="info",
        ))
    _sample_preview = [
        {
            "First sample": _row["left_sample_id"],
            "Second sample": _row["right_sample_id"],
            "First completeness (%)": _row["left_completeness_percentage"],
            "Second completeness (%)": _row["right_completeness_percentage"],
            "State agreement (%)": _row["state_agreement_percentage"],
            "Sequence agreement (%)": _row["hash_agreement_percentage"],
        }
        for _row in _report.sample_rows[:25]
    ]
    mo.vstack([
        mo.ui.table(
            _run_rows,
            selection=None,
            show_download=False,
            label=(
                "Table 9. Compared typing runs. Side indicates selection order; Dataset and "
                "Scheme identify the inputs; Caller and Version identify the software; "
                "Samples counts submitted samples; Scientific settings lists the calling parameters."
            ),
        ),
        *_notices,
        mo.accordion({"Comparison counts and denominators": mo.json(_report.summary)}),
        *([mo.ui.table(
            _sample_preview,
            selection=None,
            show_download=False,
            label=(
                "Table 10. Comparison preview for up to 25 paired samples. First and Second "
                "sample identify the assemblies in selection order; completeness is the share of "
                "evaluated loci with successful calls in each run; state agreement is the share "
                "of jointly evaluated mapped calls with the same state; sequence agreement is the "
                "share of calls with comparable sequence hashes that match. Blank means unavailable."
            ),
        )] if _sample_preview else []),
    ])


@app.cell(hide_code=True)
def _(mo, review_run_labels):
    _fields = {
        "run": mo.ui.dropdown(
            options={label: run_id for run_id, label in review_run_labels.items()},
            value=next(iter(review_run_labels.values())) if len(review_run_labels) == 1 else None,
            label="Typing run for distances (optional for trees only)",
        ),
        "minimum": mo.ui.number(start=1, step=1, value=1, label="Minimum shared loci"),
        "groups": mo.ui.file(filetypes=[".tsv"], label="Known group labels TSV (optional)"),
        "threshold": mo.ui.text(label="Maximum distance (%) for grouping; no default"),
        "scheme_tree": mo.ui.file(filetypes=[".newick", ".nwk", ".tree"], label="Scheme-derived Newick tree"),
        "reference_tree": mo.ui.file(filetypes=[".newick", ".nwk", ".tree"], label="Reference Newick tree"),
    }
    saved_validation_form = mo.ui.form(
        mo.ui.dictionary(_fields), submit_button_label="Run validation"
    )
    mo.accordion({"Optional: distances, known groups and reference trees": mo.vstack([
        mo.md("""
        Select a run for allelic distances, or supply two Newick files for tree
        congruence. To assess known groups, supply a `sample_id`, `group_id` TSV
        and a distance threshold. Empty or `unknown` groups are ungrouped, not
        a shared group. The threshold is not a general outbreak rule.
        """),
        saved_validation_form,
    ])})
    return (saved_validation_form,)


@app.cell(hide_code=True)
def _(functional_validation, json, mo, review_runs, saved_validation_form, set_assessments, uuid4):
    import csv as _csv
    import hashlib as _hashlib
    import io as _io
    from dataclasses import asdict as _asdict

    _configuration = saved_validation_form.value
    mo.stop(_configuration is None)
    _files = {
        _key: _configuration[_key][0]
        for _key in ("groups", "scheme_tree", "reference_tree")
        if _configuration[_key]
    }
    _result = {
        "validation_version": 1,
        "input_sha256": {
            _key: _hashlib.sha256(_file.contents).hexdigest()
            for _key, _file in _files.items()
        },
    }
    _panels = []
    _distances = ()
    _run_id = _configuration["run"]
    _assessment_id = uuid4().hex
    _stage = {
        "kind": "validation", "run_id": _run_id,
        "requested": [
            name for name, requested in (
                ("distances", _run_id), ("known_groups", "groups" in _files),
                ("trees", "scheme_tree" in _files or "reference_tree" in _files),
            ) if requested
        ],
    }
    try:
        if ("scheme_tree" in _files) != ("reference_tree" in _files):
            raise ValueError("Tree congruence requires both Newick files.")
        if "groups" in _files and not _run_id:
            raise ValueError("Known-group evaluation requires a typing run.")
        if not _run_id and "scheme_tree" not in _files:
            raise ValueError("Select a typing run or supply both Newick files.")
        if _run_id:
            _minimum = _configuration["minimum"]
            if _minimum is None or _minimum < 1 or _minimum % 1 != 0:
                raise ValueError("Enter a positive whole number of shared loci.")
            with mo.status.spinner(title="Calculating pairwise allelic distances"):
                _run = review_runs[_run_id][0]
                _distances = functional_validation.calculate_allelic_distances(
                    _run, minimum_shared_loci=int(_minimum)
                )
            _result["run"] = {
                "run_id": _run_id,
                "dataset_id": _run.dataset_id,
                "dataset_content_sha256": _run.dataset_content_sha256,
                "scheme_id": _run.scheme_id,
                "scheme_content_sha256": _run.scheme_content_sha256,
                "caller": _run.tool_id,
                "caller_version": _run.tool_version,
                "minimum_shared_loci": int(_minimum),
            }
            _bins = [0] * 10
            _unavailable = 0
            for _row in _distances:
                if _row.distance_percentage is None:
                    _unavailable += 1
                else:
                    _bins[min(int(_row.distance_percentage // 10), 9)] += 1
            _histogram = [
                {"Distance range (%)": f"{i * 10}–<{(i + 1) * 10}" if i < 9 else "90–100",
                 "Sample pairs": count}
                for i, count in enumerate(_bins)
            ]
            _result["distance_distribution"] = _histogram
            _result["unavailable_distance_count"] = _unavailable
            _panels.extend([
                mo.md(
                    f"**Allelic distances:** {len(_distances) - _unavailable:,} of "
                    f"{len(_distances):,} pairs have at least {_minimum:,.0f} "
                    "comparable loci. The full analysis archive includes every pair."
                ),
                mo.ui.table(
                    _histogram,
                    selection=None,
                    show_download=False,
                    label=(
                        "Table 11. Allelic-distance distribution. Distance range (%) lists "
                        "bins for the percentage of comparable loci that differ; Sample "
                        "pairs counts pairs in each bin. Unavailable pairs are not binned."
                    ),
                ),
            ])
        if "groups" in _files:
            try:
                _threshold = float(_configuration["threshold"])
            except (TypeError, ValueError) as _error:
                raise ValueError("Enter a numeric distance threshold for known-group evaluation.") from _error
            _reader = _csv.reader(
                _io.StringIO(_files["groups"].contents.decode("utf-8-sig")), dialect="excel-tab"
            )
            if next(_reader, None) != ["sample_id", "group_id"]:
                raise ValueError("Group TSV must have columns sample_id and group_id.")
            _groups = {}
            for _record in _reader:
                if len(_record) != 2 or not _record[0].strip() or _record[0].strip() in _groups:
                    raise ValueError("Expected one group row per sample ID.")
                _group = _record[1].strip()
                _groups[_record[0].strip()] = "" if _group.casefold() == "unknown" else _group
            _sample_ids = {_status.sample_id for _status in _run.sample_statuses}
            if _unknown_ids := _groups.keys() - _sample_ids:
                raise ValueError(f"Group TSV has {len(_unknown_ids)} sample IDs not present in the typing run.")
            _concordance = functional_validation.evaluate_epidemiological_concordance(
                _distances, _groups, maximum_distance_percentage=_threshold
            )
            _result["known_group_maximum_distance_percentage"] = _threshold
            _result["known_group_concordance"] = _asdict(_concordance)
            _panels.extend([mo.md("### Known-group concordance"), mo.json(_result["known_group_concordance"])])
            if not _concordance.within_group_pair_count or not _concordance.between_group_pair_count:
                _panels.append(mo.callout(
                    "A two-sided assessment requires both eligible within-group pairs and "
                    "eligible between-group negatives. A zero denominator is not evidence of agreement.",
                    kind="warn",
                ))
        if "scheme_tree" in _files:
            _tree_comparison = _asdict(functional_validation.compare_reference_trees(
                _files["scheme_tree"].contents.decode("utf-8-sig"),
                _files["reference_tree"].contents.decode("utf-8-sig"),
            ))
            _result["tree_congruence"] = _tree_comparison
            _panels.extend([mo.md("### Reference tree congruence"), mo.json({
                _key: len(_value) if _key.endswith("_tip_ids") else _value
                for _key, _value in _tree_comparison.items()
            })])
            if len(_tree_comparison["shared_tip_ids"]) < 4:
                _panels.append(mo.callout(
                    "Fewer than four tips overlap. A zero Robinson–Foulds distance here "
                    "does not establish topological agreement.", kind="warn",
                ))
    except (KeyError, ValueError, OSError, _csv.Error) as _error:
        set_assessments(lambda items: {**items, _assessment_id: ({**_stage, "status": "failed"}, None)})
        mo.stop(True, mo.callout(f"Cannot validate selected inputs: {_error}", kind="warn"))

    def _build_validation_report():
        return json.dumps(
            {**_result, "distances": [_asdict(_row) for _row in _distances]},
            indent=2,
            allow_nan=False,
        ).encode("utf-8")

    set_assessments(lambda items: {
        **items, _assessment_id: ({**_stage, "status": "complete"}, _build_validation_report),
    })
    mo.vstack(_panels)


@app.cell(hide_code=True)
def _(functional_analysis_bundle, get_assessments, get_resumed_analyses, get_run_failures, mo, review_runs):
    _archives = get_resumed_analyses()
    _comparisons = {name: data for archive in _archives.values() for name, data in archive.comparisons.items()}
    _validations = {name: data for archive in _archives.values() for name, data in archive.validations.items()}
    _stages = {name: {} for name in ("runs", "assessments")}
    for _archive in _archives.values():
        for _name, _records_for_kind in _stages.items():
            _imported_records = _archive.stages.get(_name)
            if isinstance(_imported_records, dict):
                _records_for_kind.update(_imported_records)
    _stages["runs"].update(get_run_failures())
    for _run_id, (_run, _) in review_runs.items():
        _states = {status.state for status in _run.sample_statuses}
        _status = (
            "complete" if _states == {"success"} else "partial" if "success" in _states
            else "failed" if "tool_failure" in _states else "unevaluated"
        )
        _stages["runs"][_run_id] = {
            "dataset": _run.dataset_id, "scheme": _run.scheme_id,
            "caller": _run.tool_id, "status": _status,
            "artifact": f"runs/{_run_id}.zip",
        }
    _assessment_builders = get_assessments()
    for _assessment_id, (_record, _build) in _assessment_builders.items():
        _staged_record = dict(_record)
        if _build and _record["kind"] == "comparison":
            _staged_record["artifact"] = f"comparisons/{_assessment_id}.zip"
        elif _build:
            _staged_record["artifact"] = f"validations/{_assessment_id}.json"
        _stages["assessments"][_assessment_id] = _staged_record
    _attempted = [record.get("kind") for record in _stages["assessments"].values() if isinstance(record, dict)]
    _stages["not_run"] = [
        *([] if _stages["runs"] else ["typing"]),
        *([] if _comparisons or "comparison" in _attempted else ["comparison"]),
        *([] if _validations or "validation" in _attempted else ["validation"]),
    ]
    _stages["resumed_bundle_sha256"] = sorted(_archives)

    def _build_analysis():
        return functional_analysis_bundle.create_functional_analysis_bundle(
            run_bundles={run_id: artifact for run_id, (_, artifact) in review_runs.items()},
            comparisons={
                **_comparisons,
                **{f"{key}.zip": build() for key, (record, build) in _assessment_builders.items()
                   if build and record["kind"] == "comparison"},
            },
            validations={
                **_validations,
                **{f"{key}.json": build() for key, (record, build) in _assessment_builders.items()
                   if build and record["kind"] == "validation"},
            },
            stages=_stages,
        )

    _completed = sum(build is not None for _, build in _assessment_builders.values())
    _count = len(_comparisons) + len(_validations) + _completed
    _can_export = bool(_stages["runs"] or _stages["assessments"] or _count)
    mo.vstack([
        mo.md("## 4. Download"),
        mo.md(
            f"Includes **{len(review_runs):,} typing runs** and **{_count:,} completed comparisons "
            "or validations**. The ZIP also records unsuccessful attempts and stages not run. "
            "It contains calls, summaries, and provenance—not assemblies or caches."
        ) if _can_export else mo.md("Run typing or a validation to make an analysis archive available."),
        mo.download(
            data=_build_analysis,
            filename="functional-analysis.zip",
            mimetype="application/zip",
            label="Download full functional analysis",
        ) if _can_export else None,
    ])


@app.cell
def _(mo):
    clear_functional_cache_button = mo.ui.run_button(
        kind="danger",
        label="Clear functional cache and example data",
    )
    mo.accordion({"Maintenance: clear functional data": mo.vstack(
        [
            mo.callout(
                mo.md(
                    """
                    Clearing removes `.cache/functional/`, including checksum
                    indexes, prepared typing schemes, decompressed staging
                    files, typing results, imported-result projections, and
                    example assemblies provisioned there. It also clears the
                    active dataset and all retained runs, comparisons, and validation results.
                    Download the full analysis first if you need to keep them. Custom assemblies
                    elsewhere are not removed. The intrinsic scheme cache at
                    `.cache/schemes/` is independent and is not touched.
                    """
                ),
                kind="warn",
            ),
            clear_functional_cache_button,
        ],
        gap=1,
    )})
    return (clear_functional_cache_button,)


@app.cell
def _(
    clear_functional_cache,
    clear_functional_cache_button,
    functional_cache_root_directory_path,
    mo,
    set_active_dataset_submission,
    set_active_typing_submission,
    set_assessments,
    set_functional_cache_revision,
    set_recent_typing_results,
    set_resumed_analyses,
    set_run_failures,
):
    if clear_functional_cache_button.value:
        clear_functional_cache(functional_cache_root_directory_path)
        set_active_dataset_submission(None)
        set_active_typing_submission(None)
        set_recent_typing_results({})
        set_resumed_analyses({})
        set_assessments({})
        set_run_failures({})
        set_functional_cache_revision(lambda value: value + 1)
        _ = mo.status.toast(
            "Functional cache cleared",
            "Intrinsic scheme caches and custom assembly paths were preserved.",
        )


if __name__ == "__main__":
    app.run()

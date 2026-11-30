import argparse
import importlib.util
import json
from pathlib import Path


SCRIPT = Path(__file__).parents[1] / "bin" / "render_wandb_pipeline_dashboard.py"
SPEC = importlib.util.spec_from_file_location("wandb_pipeline_dashboard", SCRIPT)
dashboard = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(dashboard)


def test_special_qc_processes_are_routed_to_expected_categories():
    assert dashboard.family_for("workflow:skipGTFDownload") == "input"
    assert dashboard.family_for("workflow:sequencing_saturation") == "mapping"
    assert dashboard.family_for("workflow:remove_clonal_cells") == "postconcat_qc"
    assert dashboard.image_family(Path("measurement_set_qc/rna_qc_filter_flow_B1.png")) == "preprocessing"
    assert dashboard.family_for("pipeline:ntc_calibration_pipeline:ntc_calibration_report") == "inference"
    assert dashboard.family_for("pipeline:resolve_inference_mode") == "inference"
    assert dashboard.family_for("pipeline:guide_assignment_pipeline:mudata_concat") == "guide_assignment"
    assert dashboard.image_family(Path("pipeline_outputs/calibration/ntc_cells_per_guide.png")) == "inference"
    assert dashboard.image_family(Path("pipeline_dashboard/benchmark_output/calibration/ntc_calibration_qq_guide.png")) == "inference"


def test_non_targeting_calibration_is_shown_in_inference(tmp_path):
    calibration = tmp_path / "pipeline_outputs" / "calibration"
    calibration.mkdir(parents=True)
    summary = {
        "status": "ok",
        "calibration": [{"level": "guide", "pair_set": "local", "method": "sceptre",
                         "n_tested": 100, "frac_p_lt_0.05": 0.05, "ks_statistic": 0.07}],
        "auprc": [{"level": "guide", "method": "sceptre", "negatives": "matched_1to1",
                   "n_direct_target": 48, "n_ntc_used": 48, "positive_rate": 0.5,
                   "auprc": 0.846, "auroc": 0.752}],
        "notes": ["Calibration used the complement contrast."],
    }
    (calibration / "ntc_calibration_summary.json").write_text(json.dumps(summary), encoding="utf-8")
    (calibration / "ntc_calibration_qq_guide.png").write_bytes(b"\x89PNG\r\n\x1a\n")
    content = dashboard.calibration_artifact_content(tmp_path)
    assert "Non-targeting calibration" in content
    assert "0.050" in content
    assert "0.846" in content
    assert "matched_1to1" in content
    assert "complement contrast" in content
    images = dashboard.collect_images(tmp_path)
    assert len(images["inference"]) == 1
    assert "data:image/png;base64," in dashboard.image_gallery(images["inference"])

    (calibration / "ntc_calibration_summary.json").unlink()
    (calibration / "ntc_calibration_skipped.txt").write_text("No non-targeting guides", encoding="utf-8")
    assert "No non-targeting guides" in dashboard.calibration_artifact_content(tmp_path)


def test_render_builds_clickable_family_dashboard(tmp_path):
    trace = tmp_path / "trace.tsv"
    trace.write_text(
        "process\tname\tstatus\trealtime\tpeak_rss\n"
        "NFCORE_CRISPR:CRISPR_PIPELINE:seqspeccheck\tseqspeccheck (sample)\tCOMPLETED\t4s\t20 MB\n"
        "NFCORE_CRISPR:CRISPR_PIPELINE:inference_pipeline:inference_sceptre\tsceptre (1)\tFAILED\t2m\t1 GB\n",
        encoding="utf-8",
    )
    guide_report = tmp_path / "guides.json"
    guide_report.write_text(
        '{"row_count": 42, "targeting_rows": 40, "control_rows": 2}',
        encoding="utf-8",
    )
    seqspec_table = tmp_path / "seqspec.csv"
    seqspec_table.write_text(
        "Sample,Config,TotalHits,HitRatio,PosPurity,FlankPurity,FinalScore,IsWinner\n"
        "sample,config_a,100,0.9,0.8,0.7,12.5,true\n",
        encoding="utf-8",
    )
    seqspec_image = tmp_path / "seqspec.png"
    seqspec_image.write_bytes(b"\x89PNG\r\n\x1a\n")

    result = dashboard.render(
        argparse.Namespace(
            trace=trace,
            run_id="run-123",
            run_name="TAP-seq chr8",
            status="interrupted",
            guide_report=guide_report,
            seqspec_table=seqspec_table,
            seqspec_image=seqspec_image,
        )
    )

    assert "Live dependency view" in result
    assert 'for="family-tab-seqspec"' in result
    assert 'id="family-tab-seqspec"' in result
    assert 'id="family-inference"' in result
    assert 'id="family-postconcat_qc"' in result
    assert "FAILED" in result
    assert "42" in result
    assert "data:image/png;base64," in result
    assert "No credentials, FASTQs or unbounded task logs embedded" in result
    assert 'type="radio" name="pipeline-family"' in result
    assert "familyFromHash" not in result
    assert '#family-tab-seqspec:checked~.family-panels #family-seqspec{display:block}' in result


def test_processes_are_mapped_to_expected_families():
    assert dashboard.family_for("pipeline:seqspeccheck") == "seqspec"
    assert dashboard.family_for("pipeline:mapping_rna_pipeline:mappingrna") == "mapping"
    assert dashboard.family_for("pipeline:guide_assignment_sceptre") == "guide_assignment"
    assert dashboard.family_for("pipeline:inference_pipeline:inference_perturbo") == "inference"
    assert dashboard.family_for("pipeline:additional_qc") == "evaluation"
    assert dashboard.family_for("pipeline:dashboard") == "final"


def test_live_tasks_are_added_from_nextflow_log_without_false_failure_panel(tmp_path):
    trace_rows = [{"task_id": "1", "process": "pipeline:mappingGuide", "status": "COMPLETED"}]
    log = tmp_path / "nextflow.log"
    log.write_text(
        "DEBUG Unable to get file attributes -- Cause: missing\n"
        "TaskHandler[id: 2; name: NFCORE_CRISPR:CRISPR_PIPELINE:mapping_rna_pipeline:mappingscRNA (1); "
        "status: RUNNING; exit: -; error: -; workDir: /work/aa/bb]\n",
        encoding="utf-8",
    )
    merged = dashboard.merge_live_tasks(trace_rows, log)
    assert len(merged) == 2
    assert merged[-1]["status"] == "RUNNING"
    assert dashboard.family_for(merged[-1]["process"]) == "mapping"
    assert dashboard.failure_content(merged, log, 30) == ""


def test_newly_submitted_task_is_visible_before_taskhandler_update(tmp_path):
    log = tmp_path / "nextflow.log"
    log.write_text(
        "Submitted process > NFCORE_CRISPR:CRISPR_PIPELINE:mapping_rna_pipeline:mappingscRNA (4)\n",
        encoding="utf-8",
    )
    merged = dashboard.merge_live_tasks([], log)
    assert len(merged) == 1
    assert merged[0]["status"] == "SUBMITTED"
    assert dashboard.family_for(merged[0]["process"]) == "mapping"


def test_qc_catalog_and_sanitized_failure_evidence_are_embedded(tmp_path):
    workdir = tmp_path / "work"
    workdir.mkdir()
    (workdir / ".exitcode").write_text("1\n", encoding="utf-8")
    (workdir / ".command.err").write_text(
        "starting tool\nAPI_TOKEN=do-not-publish-this-value\nactual failure\n",
        encoding="utf-8",
    )
    trace = tmp_path / "trace.tsv"
    trace.write_text(
        "process\tname\tstatus\texit\tworkdir\n"
        f"pipeline:inference_sceptre\tsceptre (1)\tFAILED\t1\t{workdir}\n",
        encoding="utf-8",
    )
    nextflow_log = tmp_path / "nextflow.log"
    nextflow_log.write_text("ERROR ~ Error executing process > sceptre\n", encoding="utf-8")
    guide_report = tmp_path / "guides.json"
    guide_report.write_text("{}", encoding="utf-8")
    seqspec_table = tmp_path / "seqspec.csv"
    seqspec_table.write_text("Sample,IsWinner\n", encoding="utf-8")
    metrics = tmp_path / "metrics.json"
    metrics.write_text(
        '{"dashboard_summary":{"filtering_summary":{"final_mudata":{"cells":123,"gene_features":45}}},'
        '"observed_metrics":{"additional_qc":{"guide":{"rows":[{"batch":"all",'
        '"n_cells_with_guide":100,"frac_cells_with_guide":0.8}]}}}}',
        encoding="utf-8",
    )

    result = dashboard.render(
        argparse.Namespace(
            trace=trace, run_id="failed-run", run_name="failed run", status="failed",
            guide_report=guide_report, seqspec_table=seqspec_table, seqspec_image=None,
            qc_metrics_json=metrics, artifact_dir=None, max_image_bytes=1_000_000,
            nextflow_log=nextflow_log, tail_lines=10,
        )
    )

    assert "Failure evidence" in result
    assert "Error executing process" in result
    assert "actual failure" in result
    assert "do-not-publish-this-value" not in result
    assert "API_TOKEN=&lt;redacted&gt;" in result
    assert "Final cells" in result and "123" in result
    assert "Before assigned-guide filter" in result
    # A final/unknown-cohort rate is not an assignment-stage observation.
    assert "0.800" not in dashboard.qc_metrics_content(json.loads(metrics.read_text()), "guide_assignment")


def test_final_dashboard_inference_tables_are_bounded_and_searchable(tmp_path):
    final_dashboard = tmp_path / "dashboard.html"
    rows = "".join(
        f"<tr><td>GENE{i}</td><td>guide{i}</td><td>{i / 100}</td><td>{i / 1000}</td></tr>"
        for i in range(40)
    )
    final_dashboard.write_text(
        '<h3 id="local">Guide Inference</h3><p>Local Analysis</p><table>'
        '<thead><tr><th>gene_name</th><th>guide_id</th><th>sceptre_log2_fc</th>'
        f'<th>sceptre_p_value</th></tr></thead><tbody>{rows}</tbody></table>',
        encoding="utf-8",
    )

    result = dashboard.final_inference_content(final_dashboard, limit=25)

    assert "Local Analysis: top guide–gene pairs" in result
    assert "Search the 25 displayed rows" in result
    assert "GENE24" in result
    assert "GENE25" not in result
    assert 'id="inference-0"' in result


def test_evaluation_skip_reason_and_artifacts_are_visible(tmp_path):
    evaluation = tmp_path / "evaluation_output"
    evaluation.mkdir()
    (evaluation / "controls_evaluation_skipped.txt").write_text(
        "Benchmark disabled because no validation set was supplied.\n", encoding="utf-8"
    )
    (evaluation / "local_analysis_sceptre.bedpe").write_text("chr8\t1\t2\n", encoding="utf-8")

    result = dashboard.evaluation_artifact_content(tmp_path)

    assert "Benchmark disabled" in result
    assert "local_analysis_sceptre.bedpe" in result
    assert "BEDPE" in result


def test_mapping_cards_group_modalities_by_measurement_set():
    data = {
        "observed_metrics": {
            "mapping_json": [
                {
                    "measurement_set": "SET_A",
                    "modality": "RNA",
                    "metrics": {
                        "n_processed": 1000,
                        "p_pseudoaligned": 88.5,
                        "p_unique": 80.0,
                    },
                },
                {
                    "measurement_set": "SET_A",
                    "modality": "guide",
                    "metrics": {
                        "n_processed": 500,
                        "p_pseudoaligned": 75.0,
                        "percentageReadsOnOnlist": 92.0,
                    },
                },
            ]
        }
    }

    result = dashboard.mapping_measurement_set_cards(data)

    assert "Mapping by measurement set" in result
    assert result.count('<details class="measurement-card">') == 1
    assert "SET_A" in result
    assert "GEX" in result and "Guide" in result
    assert "1,500" in result
    assert "88.5%" in result


def test_preprocessing_cards_keep_each_sets_plots_inside_its_card():
    first_knee = Path("knee_plot_scRNA_SET_A.png")
    first_flow = Path("rna_qc_filter_flow_SET_A.png")
    other_plot = Path("knee_plot_scRNA_SET_B.png")
    data = {
        "observed_metrics": {
            "measurement_set_rna_qc": {
                "rows": [
                    {
                        "measurement_set": "SET_A",
                        "input_barcodes": 1000,
                        "post_knee_cells": 300,
                        "fixed_min_counts": 500,
                        "post_min_counts_cells": 250,
                        "mad_total_counts_n": 5,
                        "post_mad_cells": 225,
                        "scrublet_enabled": True,
                        "removed_by_scrublet": 25,
                        "retained_cells": 200,
                        "knee_umi_threshold": 42,
                        "knee_rank": 300,
                    }
                ]
            }
        }
    }

    result, used = dashboard.preprocessing_measurement_set_cards(
        data,
        [(first_knee, "aW1hZ2U="), (first_flow, "Zmxvdw=="), (other_plot, "b3RoZXI=")],
    )

    assert "Preprocessing by measurement set" in result
    assert "After barcode calling" in result
    assert "After Scrublet" in result
    assert "20.00%" in result
    assert "knee plot scRNA SET A" in result
    assert "rna qc filter flow SET A" in result
    assert "SET_B" not in result
    assert used == {first_knee, first_flow}


def test_absolute_output_name_does_not_force_every_image_into_postconcat():
    root = Path("/results/results_embedding_qc_20260921")
    assert dashboard.image_family(root / "measurement_set_qc/figures/knee_plot_scRNA_SET_A.png") == "preprocessing"
    assert dashboard.image_family(root / "guide_assignment_qc/guide_assignment_filter_steps_SET_A.png") == "guide_assignment"
    assert dashboard.image_family(root / "pipeline_dashboard/additional_qc/intended_target_volcano.png") == "evaluation"
    assert dashboard.image_family(root / "postconcat_embedding_qc/after_clone/embedding_qc/pca_qc_panel.png") == "postconcat_qc"


def test_pysceptre_inference_plots_route_to_inference_family():
    outdir = Path("/results/run1")
    plots_dir = outdir / "inference" / "pysceptre_inference" / "plots"
    assert dashboard.image_family(plots_dir / "pysceptre_calibration_qq.png") == "inference"
    assert dashboard.image_family(plots_dir / "pysceptre_cells_per_target_hist.png") == "inference"
    assert dashboard.image_family(plots_dir / "pysceptre_on_target_outcomes.png") == "inference"
    # "volcano" alone currently matches the generic evaluation family first
    # (see test_volcano_without_pysceptre_prefix_still_routes_to_evaluation
    # below); the pysceptre-specific stem must be routed ahead of that rule.
    assert dashboard.image_family(plots_dir / "pysceptre_on_target_volcano.png") == "inference"
    assert dashboard.image_family(plots_dir / "pysceptre_knockdown_raincloud.png") == "inference"


def test_pysceptre_guides_per_cell_routes_to_guide_assignment_family():
    outdir = Path("/results/run1")
    plots_dir = outdir / "guide_assignment" / "pysceptre_assignment" / "plots"
    assert dashboard.image_family(plots_dir / "pysceptre_guides_per_cell.png") == "guide_assignment"


def test_sequencing_saturation_mean_reads_vs_umis_routes_with_saturation_curve():
    # v1.1.0 moved "sequencing_saturation" plots from "evaluation" to their own
    # "mapping" rule (ahead of the generic evaluation rule); the
    # mean-reads-vs-umis variant must keep following the same family as the
    # plain saturation curve, whichever family that is.
    outdir = Path("/results/run1")
    assert (
        dashboard.image_family(outdir / "sequencing_saturation_mean_reads_vs_umis.png")
        == dashboard.image_family(outdir / "sequencing_saturation_curve.png")
        == "mapping"
    )


def test_post_concat_qc_violins_routes_to_postconcat_qc_family():
    outdir = Path("/results/run1")
    assert dashboard.image_family(outdir / "measurement_set_qc" / "figures" / "post_concat_qc_violins.png") == "postconcat_qc"


def test_volcano_without_pysceptre_prefix_still_routes_to_evaluation():
    assert dashboard.image_family(Path("pipeline_dashboard/additional_qc/intended_target_volcano.png")) == "evaluation"


def test_pysceptre_calibration_qq_is_a_dashboard_priority(tmp_path):
    """A byte budget too small for both images keeps the priority file.

    "a_non_priority_plot.png" sorts alphabetically before
    "pysceptre_calibration_qq.png"; without the pysceptre stem in the
    priorities set, collect_images would keep the alphabetically-first
    (non-priority) image and omit the calibration plot instead.
    """
    priority_png = tmp_path / "pysceptre_calibration_qq.png"
    other_png = tmp_path / "a_non_priority_plot.png"
    payload = b"\x89PNG" + b"0" * 200
    priority_png.write_bytes(payload)
    other_png.write_bytes(payload)

    selected = dashboard.collect_images(tmp_path, max_bytes=len(payload) + 1, omitted=[])

    selected_paths = {path.name for images in selected.values() for path, _ in images}
    assert "pysceptre_calibration_qq.png" in selected_paths
    assert "a_non_priority_plot.png" not in selected_paths


def test_figure_cards_group_stage_plots_by_measurement_set():
    first = Path("guide_assignment_filter_steps_SET_A.png")
    second = Path("guide_assignment_filter_steps_SET_B.png")

    result, used = dashboard.figure_measurement_set_cards(
        [(first, "Zmlyc3Q="), (second, "c2Vjb25k")],
        ["SET_A", "SET_B"],
        "Guide assignment by measurement set",
        "Open a card.",
        "guide calling",
    )

    assert "Guide assignment by measurement set" in result
    assert result.count('<details class="measurement-card figure-card">') == 2
    assert "SET_A" in result and "SET_B" in result
    assert used == {first, second}


def test_completed_dashboard_opens_on_measurement_set_hierarchy(tmp_path):
    trace = tmp_path / "trace.tsv"
    trace.write_text("process\tname\tstatus\nworkflow:PreprocessAnnData\tpreprocess\tCOMPLETED\n", encoding="utf-8")
    guide = tmp_path / "guides.json"
    guide.write_text("{}", encoding="utf-8")
    seqspec = tmp_path / "seqspec.csv"
    seqspec.write_text("Sample,IsWinner\n", encoding="utf-8")
    metrics = tmp_path / "metrics.json"
    metrics.write_text(
        '{"observed_metrics":{"measurement_set_rna_qc":{"rows":['
        '{"measurement_set":"SET_A","input_barcodes":100,"retained_cells":80}]}}}',
        encoding="utf-8",
    )

    result = dashboard.render(
        argparse.Namespace(
            trace=trace,
            run_id="completed-run",
            run_name="completed run",
            status="completed",
            guide_report=guide,
            seqspec_table=seqspec,
            seqspec_image=None,
            qc_metrics_json=metrics,
            artifact_dir=None,
            final_dashboard_html=None,
            nextflow_log=None,
            max_image_bytes=1_000_000,
            tail_lines=10,
        )
    )

    assert 'for="family-tab-input"' in result
    assert 'for="family-tab-inference"' in result
    assert 'id="family-tab-preprocessing" checked' in result
    assert 'id="family-preprocessing" class="family-panel"' in result
    assert 'onclick="selectFamily' not in result
    assert "selectFamily" not in result


def test_sections_use_their_own_stage_cohort_not_final_cells():
    data = {
        'parameters': {'selected_qc_and_inference_params': {'QC_pct_mito': 15}},
        'observed_metrics': {
            'measurement_set_rna_qc': {'rows': [{
                'measurement_set': 'IGVFDS2050UJNL', 'input_barcodes': 2946416,
                'post_knee_cells': 295620, 'post_min_counts_cells': 149075,
                'post_mad_cells': 149075, 'retained_cells': 149074,
                'scrublet_status': 'applied',
            }]},
            'additional_qc': {
                'gene': {'rows': [{'batch': 'IGVFDS2050UJNL', 'n_cells': 24771,
                                   'umi_median': 2578, 'mito_mean': 5.305}]},
                'guide': {'rows': [{'batch': 'all', 'n_cells': 97984,
                    'n_cells_before_assigned_guide_filter': 577875,
                    'n_cells_with_guide': 136619, 'n_cells_without_assigned_guide': 441256,
                    'assigned_guide_counts_source': 'mudata_concat'}]},
                'guide_mapping_qc': {'rows': [{'measurement_set': 'IGVFDS2050UJNL',
                    'rna_cells': 149074, 'guide_cells': 248491, 'overlap_cells': 148893}]},
                'guide_assignment_filter': {'rows': [{'measurement_set': 'IGVFDS2050UJNL',
                    'cells_before': 33194, 'cells_after': 33194, 'cells_removed': 0,
                    'threshold': 'minimum=1; maximum=15'}]},
            },
        },
    }
    preprocessing = dashboard.qc_metrics_content(data, 'preprocessing')
    assert '149,074' in preprocessing
    assert '24,771' not in preprocessing and '2,578' not in preprocessing
    assert 'Median mito' not in preprocessing and 'Mean mito' not in preprocessing
    assert 'Maximum mito' not in dashboard.category_flow(data, 'preprocessing')
    assembly = dashboard.qc_metrics_content(data, 'mudata')
    assert '148,893' in assembly and '24,771' not in assembly
    assignment = dashboard.qc_metrics_content(data, 'guide_assignment')
    assert '33,194' in assignment and '136,619' in assignment
    assert '24,771' not in assignment and '97,984' not in assignment
    downstream = dashboard.qc_metrics_content(data, 'postconcat_qc')
    assert '24,771' in downstream and '2,578' in downstream and '5.305' in downstream
    order = [family for family, _, _ in dashboard.FAMILIES]
    assert order.index('guide_assignment') < order.index('postconcat_qc')
    assert 'Maximum mito' in dashboard.category_flow(data, 'postconcat_qc')


def test_missing_stage_data_never_falls_back_to_final_counts():
    data = {'observed_metrics': {'additional_qc': {
        'gene': {'rows': [{'batch': 'all', 'n_cells': 97984}]},
        'guide': {'rows': [{'batch': 'all', 'n_cells_with_guide': 97984,
                            'assigned_guide_counts_source': 'final_mudata'}]},
    }}}
    for family in ['preprocessing', 'mudata', 'guide_assignment']:
        assert '97,984' not in dashboard.qc_metrics_content(data, family)


def test_final_rna_and_guide_plots_follow_downstream_cell_qc():
    assert dashboard.image_family(Path('pipeline_dashboard/additional_qc/gene/gene_umi.png')) == 'postconcat_qc'
    assert dashboard.image_family(Path('pipeline_dashboard/additional_qc/guide/guides_per_cell.png')) == 'postconcat_qc'
    assert dashboard.image_family(Path('measurement_set_qc/rna_qc_filter_flow_B1.png')) == 'preprocessing'
    assert dashboard.image_family(Path('guide_assignment_qc/guide_assignment_filter_steps_B1.png')) == 'guide_assignment'
    assert dashboard.image_family(Path('figures/scRNA_barcodes_UMI_thresholds.png')) == 'postconcat_qc'
    assert dashboard.image_family(Path('figures/cells_per_hto_barplot.png')) == 'postconcat_qc'
    assert dashboard.image_family(Path('figures/guide_per_cell_unknown.png')) == 'guide_assignment'
    assert dashboard.image_family(Path('additional_qc/global_analysis/global_analysis_per_guide_distribution.png')) == 'evaluation'
    assert dashboard.image_family(Path('benchmark_output/tf_benchmark.png')) == 'evaluation'
    assert dashboard.image_family(Path('additional_qc/sequencing_saturation/sequencing_saturation_curve.png')) == 'mapping'


def test_scrublet_skipped_fit_is_not_labelled_as_applied():
    data = {'observed_metrics': {'measurement_set_rna_qc': {'rows': [{
        'measurement_set': 'SET_A', 'input_barcodes': 1000, 'retained_cells': 200,
        'scrublet_enabled': True, 'scrublet_status': 'skipped_error',
    }]}}}
    result, _ = dashboard.preprocessing_measurement_set_cards(data, [])
    assert 'Scrublet skipped (fit error)' in result
    assert 'After Scrublet' not in result
    assert 'RNA-QC retained' in result


def test_disabled_scrublet_settings_and_stages_are_hidden(tmp_path):
    data = {
        "parameters": {"selected_qc_and_inference_params": {
            "ENABLE_SCRUBLET": False, "SCRUBLET_n_prin_comps": 30,
        }},
        "observed_metrics": {"measurement_set_rna_qc": {"rows": [{
            "measurement_set": "SET_A", "input_barcodes": 711361, "barcode_filter": "knee",
            "post_knee_cells": 194728, "retained_cells": 46769, "scrublet_status": "disabled",
        }]}},
    }
    assert "Scrublet PCA components" not in dashboard.category_flow(data, "preprocessing")
    result, _ = dashboard.preprocessing_measurement_set_cards(data, [])
    assert "After knee" in result and "Scrublet" not in result
    assert "711,361" in result and "194,728" in result
    (tmp_path / "measurement_set_qc_filter_flow.tsv").write_text(
        "filter_label\tthreshold\tremoved_percent\tretained_percent_of_input\n"
        "QC_barcode_filter = knee\trank ≤ 187,860; RNA UMIs ≥ 11\t72.6259\t27.374\n"
        "Scrublet doublet removal\tdisabled\t0.0\t6.5745\n", encoding="utf-8",
    )
    flow = dashboard.measurement_set_filter_flow_content(tmp_path)
    assert "Knee rank 187,860; RNA UMIs ≥ 11" in flow
    assert "72.63%" in flow and "27.37%" in flow
    assert "Scrublet doublet removal" not in flow


def test_final_cohort_flow_uses_recorded_sources_and_guide_rate():
    data = {
        "observed_metrics": {
            "measurement_set_rna_qc": {"rows": [
                {"input_barcodes": 100, "post_knee_cells": 80, "retained_cells": 60},
                {"input_barcodes": 100, "post_knee_cells": 70, "retained_cells": 50},
            ]},
            "additional_qc": {
                "guide_mapping_qc": {"rows": [{"overlap_cells": 98, "guide_cells": 400}]},
                "guide_assignment_filter": {"rows": [{"measurement_set": "all", "cells_after": 79}]},
                "guide": {"rows": [{"batch": "all", "assigned_guide_counts_source": "mudata_concat",
                                    "n_cells_with_guide": 80, "frac_cells_with_guide": 0.8}]},
            },
        },
        "dashboard_summary": {"filtering_summary": {"final_mudata": {"cells": 65}}},
    }
    flow = dashboard.run_cohort_flow(data)
    assert "After RNA QC</strong><span>110" in flow
    assert "Exact RNA–guide matches</strong><span>98" in flow
    assert "After guide-count filter</strong><span>79" in flow
    assert "Final MuData cells</strong><span>65" in flow
    assert "400 mapped guide barcodes" in flow
    assert "80.00%" in dashboard.qc_metrics_content(data, "guide_assignment")
    data["observed_metrics"]["additional_qc"]["guide"]["rows"][0]["assigned_guide_counts_source"] = "final_mudata"
    assert "Cells with an assigned guide</strong><span>—" in dashboard.run_cohort_flow(data)
    assert "80.00%" not in dashboard.qc_metrics_content(data, "guide_assignment")


def test_global_qc_uses_valid_test_count_from_matching_per_guide_summary(tmp_path):
    data = {"observed_metrics": {"additional_qc": {"global_analysis": {"rows": [
        {"n_guides_tested": 2, "total_significant_tests": 7},
    ]}}}}
    path = tmp_path / "global_analysis_per_guide_summary.tsv"
    path.write_text("guide_id\tn_tests\na\t100.0\nb\t90.0\n", encoding="utf-8")
    content = dashboard.qc_metrics_content(data, "evaluation", tmp_path)
    assert "Valid trans tests" in content and ">190<" in content
    published = tmp_path / "pipeline_dashboard"
    published.mkdir()
    duplicate = published / path.name
    duplicate.write_bytes(path.read_bytes())
    assert ">190<" in dashboard.qc_metrics_content(data, "evaluation", tmp_path)
    duplicate.write_text("guide_id\tn_tests\na\t100.0\nb\t85.0\n", encoding="utf-8")
    assert "Valid trans tests" not in dashboard.qc_metrics_content(data, "evaluation", tmp_path)
    duplicate.unlink()
    path.write_text("guide_id\tn_tests\na\t100.0\n", encoding="utf-8")
    assert "Valid trans tests" not in dashboard.qc_metrics_content(data, "evaluation", tmp_path)


def test_completed_reference_task_evidence_links_only_later_matching_names():
    failure = {"name": "pipeline:downloadReference", "status": "FAILED", "exit": "17"}
    success = {"name": "pipeline:downloadReference", "status": "COMPLETED", "realtime": "3m 26s"}
    assert "Later trace entry with the same task name" in dashboard.failure_content([failure, success], None, 10)
    assert "Later trace entry with the same task name" not in dashboard.failure_content([success, failure], None, 10)
    assert "Unavailable" in dashboard.process_table([{"name": "PreprocessAnnData", "peak_rss": ""}])

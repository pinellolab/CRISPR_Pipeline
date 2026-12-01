// Per-element and per-guide discovery inference with pysceptre 0.6.0, on the
// same mudata_inference_input.h5mu / inference_mode.json the SCEPTRE(R) and
// PerTurbo branches read. See bin/inference_pysceptre.py.
process inference_pysceptre {
    cache 'lenient'
    conda "${moduleDir}/../guide_assignment_pysceptre/environment.yml"
    publishDir "${params.outdir}/inference", mode: params.publish_dir_mode, pattern: "{pysceptre_inference,pysceptre_per_element_output.tsv.gz,pysceptre_per_guide_output.tsv.gz}", overwrite: true

    input:
    path mudata_input
    path mode_json

    output:
    path "inference_mudata.h5mu", emit: inference_mudata
    path "pysceptre_per_element_output.tsv.gz", emit: per_element_output
    path "pysceptre_per_guide_output.tsv.gz", emit: per_guide_output
    path "pysceptre_inference", emit: pysceptre_inference

    script:
    """
    # run_discovery_analysis/run_calibration_check fork --n-jobs task.cpus
    # single-threaded workers; an unlimited BLAS pool per worker would
    # oversubscribe the node.
    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
    inference_pysceptre.py ${mudata_input} \
        --mode-json ${mode_json} \
        --outdir pysceptre_inference \
        --n-jobs ${task.cpus} \
        --min-cells-per-target ${params.INFERENCE_PYSCEPTRE_min_cells_per_target} \
        --n-nonzero-trt ${params.INFERENCE_PYSCEPTRE_n_nonzero_trt_thresh} \
        --n-nonzero-cntrl ${params.INFERENCE_PYSCEPTRE_n_nonzero_cntrl_thresh} \
        --cellwise-range ${params.INFERENCE_PYSCEPTRE_cellwise_qc_range} \
        --alpha ${params.INFERENCE_PYSCEPTRE_alpha} \
        --seed ${params.INFERENCE_PYSCEPTRE_seed} \
        --side ${params.INFERENCE_SCEPTRE_side} \
        --resampling-approximation ${params.INFERENCE_SCEPTRE_resampling_approximation} \
        --per-guide ${params.INFERENCE_PYSCEPTRE_per_guide} \
        --calibration-group-size ${params.INFERENCE_PYSCEPTRE_calibration_group_size} \
        --calibration-groups-per-gene ${params.INFERENCE_PYSCEPTRE_calibration_groups_per_gene}

    pysceptre_plots.py \
        --results-dir pysceptre_inference \
        --outdir pysceptre_inference/plots \
        --alpha ${params.INFERENCE_PYSCEPTRE_alpha} \
        --min-cells ${params.INFERENCE_PYSCEPTRE_min_cells_per_target}
    """

    stub:
    """
    mkdir -p pysceptre_inference/plots
    touch inference_mudata.h5mu
    touch pysceptre_per_element_output.tsv.gz
    touch pysceptre_per_guide_output.tsv.gz
    touch pysceptre_inference/cells_per_target.tsv
    touch pysceptre_inference/discovery_results.tsv
    touch pysceptre_inference/calibration_matched.tsv
    touch pysceptre_inference/calibration_summary.tsv
    touch pysceptre_inference/inference_summary.tsv
    for stem in pysceptre_calibration_qq pysceptre_cells_per_target_hist \
        pysceptre_on_target_outcomes pysceptre_on_target_volcano \
        pysceptre_knockdown_raincloud; do
        touch pysceptre_inference/plots/\${stem}.png \
              pysceptre_inference/plots/\${stem}.pdf \
              pysceptre_inference/plots/\${stem}_data.tsv
    done
    """
}

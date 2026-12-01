// pysceptre runs once on the whole-run MuData (no prepare_assignment split):
// its mixture model conditions on covariates such as batch, so splitting by
// measurement set first would throw that signal away.
process guide_assignment_pysceptre {
    cache 'lenient'
    conda "${moduleDir}/environment.yml"
    publishDir "${params.outdir}/guide_assignment", mode: params.publish_dir_mode, pattern: "pysceptre_assignment", overwrite: true

    input:
    path mudata_input
    val probability_threshold
    val n_nonzero_cells_cutoff
    val backup_threshold
    val categorical_covariates

    output:
    path "${mudata_input.simpleName}_output.h5mu", emit: guide_assignment_mudata_output
    path "pysceptre_assignment", emit: pysceptre_assignment_qc

    script:
    """
    # assign_grnas_mixture_parallel forks task.cpus workers, each running
    # single-threaded; an unlimited BLAS thread pool per worker would
    # oversubscribe the node.
    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
    assign_grnas_pysceptre.py ${mudata_input} ${mudata_input.simpleName}_output.h5mu \
        --outdir pysceptre_assignment \
        --categorical-covariates '${categorical_covariates}' \
        --probability-threshold ${probability_threshold} \
        --n-nonzero-cells-cutoff ${n_nonzero_cells_cutoff} \
        --backup-threshold ${backup_threshold} \
        --n-jobs ${task.cpus}

    pysceptre_plots.py \
        --assignment-dir pysceptre_assignment \
        --outdir pysceptre_assignment/plots
    """

    stub:
    """
    mkdir -p pysceptre_assignment/plots
    touch ${mudata_input.simpleName}_output.h5mu
    touch pysceptre_assignment/mixture_fits.tsv.gz
    touch pysceptre_assignment/n_guides_assigned.tsv.gz
    touch pysceptre_assignment/guide_assignment_summary.tsv
    touch pysceptre_assignment/plots/pysceptre_guides_per_cell.png \
          pysceptre_assignment/plots/pysceptre_guides_per_cell.pdf \
          pysceptre_assignment/plots/pysceptre_guides_per_cell_data.tsv
    """
}

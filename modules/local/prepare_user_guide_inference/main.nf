
process prepare_user_guide_inference {
    publishDir "${params.outdir}/inference", mode: params.publish_dir_mode, pattern: "excluded_predefined_pairs.tsv", overwrite: true

    input:
        path mudata
        path user_inference

    output:
        path "mudata_inference_input.h5mu", emit: mudata_inference_input
        path "excluded_predefined_pairs.tsv", emit: excluded_pairs

    script:
        """
        prepare_inference.py ${user_inference} ${mudata} \
          --excluded-pairs-tsv excluded_predefined_pairs.tsv \
          --cov-mito ${params.INFERENCE_COV_MITOCHONDRIAL} --cov-batch ${params.INFERENCE_COV_BATCH} \
          --cov-ribo ${params.INFERENCE_COV_RIBOSOMAL} --cov-detected-genes ${params.INFERENCE_COV_DETECTED_GENES} \
          --cov-guide-count ${params.INFERENCE_COV_GUIDE_COUNT} --cov-guide-umis ${params.INFERENCE_COV_GUIDE_UMIS} \
          --cov-custom '${params.INFERENCE_COV_CUSTOM}'
        """
}

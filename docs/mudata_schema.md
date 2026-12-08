# MuData field reference

A MuData file stores one row per retained cell. The `gene` and `guide` modalities hold raw counts in `.X`. Binary calls are stored separately in `guide.layers['guide_assignment']`. Runs with hashing also contain a `hashing` modality.

## Find the file

| Run | Published files relative to the output directory |
|---|---|
| Checkpoint (default) | `preinference_checkpoint/<run-name>/preinference_mudata.h5mu` and `preinference_manifest.json` in the same directory. This stage precedes inference. |
| Default inference | `pipeline_outputs/inference_mudata.h5mu` contains the annotated local and global tables in `MuData.uns`. If the output directory is already named `pipeline_outputs`, look directly inside it. |
| Experimental Python inference | The [Python result tables and plots](inference.md#pysceptre-inference_methodpysceptre) appear under `inference/`. The process passes its H5MU to downstream tasks and leaves it in the Nextflow work directory. |

Download the [field dictionary](mudata_schema_catalog.tsv) as a tab-separated file. The `sheet` column identifies each section. This page is generated from the same file with `python3 bin/render_mudata_schema_docs.py`.

## Scope and stability

**Always** refers to the standard samplesheet workflow after the producing stage. Imported files and synthetic inputs that bypass preprocessing can omit those fields. Additional `guide.var` columns can come from input metadata. The default merger removes older `cis_*` and `trans_*` aliases and the unannotated `per_*_results` keys. Python inference writes unannotated and annotated local tables with unprefixed metrics and produces no global tables.

During configured inference, the pipeline replaces the top-level `MuData.obs` with the selected design. Look in each modality’s `.obs` for earlier QC annotations. Check `MuData.uns['inference_continuous_covariates']` and `MuData.uns['inference_batch_covariate']` for retained terms. A constant batch can be dropped even when requested.

The catalog began with an audit of `dev` commit `33d068dad7f8163c313bd6fa62aa45c6b35bffa2` and completed SCEPTRE, CLEANSER, enhancer-screen, Gasperini, and Replogle outputs. Optional fields vary by assay. For a particular run, inspect its H5MU and recorded pipeline commit.

Samplesheet `cov_*` fields are measurement-set-level annotations. Checkpoint `external_*` fields are per-cell numeric annotations. The selected inference design is recorded in `MuData.uns`; review it before comparing runs.

## Structure

| Path | Field | Type | Availability | Description | Producer/source |
|---|---|---|---|---|---|
| MuData | obs_names | string index | Always | Canonical final cell-barcode index shared by all modalities after barcode intersection and filtering. | create_mdata.py |
| MuData | var_names | string index | Always | Union feature index maintained by MuData; use modality-specific var_names for biological identifiers. | MuData |
| MuData.mod | gene | AnnData | Always | RNA count and annotation modality with cells by genes. | create_mdata.py |
| MuData.mod | guide | AnnData | Always | Guide UMI, assignment, and guide-design modality with cells by guides. | create_mdata.py |
| MuData.mod | hashing | AnnData | When ENABLE_DATA_HASHING=true | Hashtag-oligo count and demultiplexing modality aligned to the retained cells. | create_mdata.py |
| MuData.obsm | gene | boolean membership matrix | Always | MuData-generated mapping from global observations to gene-modality observations. | MuData |
| MuData.obsm | guide | boolean membership matrix | Always | MuData-generated mapping from global observations to guide-modality observations. | MuData |
| MuData.obsm | hashing | boolean membership matrix | Hashing only | MuData-generated mapping from global observations to hashing-modality observations. | MuData |
| MuData.varm | gene | boolean membership matrix | Always | MuData-generated mapping from global variables to gene features. | MuData |
| MuData.varm | guide | boolean membership matrix | Always | MuData-generated mapping from global variables to guide features. | MuData |
| MuData.varm | hashing | boolean membership matrix | Hashing only | MuData-generated mapping from global variables to hashtag features. | MuData |

## Matrices

| Path | Field | Type | Availability | Description | Producer/source |
|---|---|---|---|---|---|
| gene.X | RNA counts | sparse integer matrix | Always | Filtered cell-by-gene UMI count matrix; values remain counts rather than normalized expression. | RNA mapping and preprocessing |
| guide.X | Guide counts | sparse integer matrix | Always | Raw cell-by-guide UMI count matrix before binary guide assignment. | Guide mapping |
| guide.layers | guide_assignment | sparse binary matrix | After guide assignment | Final cell-by-guide assignment used by inference and QC; nonzero means that guide is assigned to the cell. | R SCEPTRE, CLEANSER or assign_grnas_pysceptre.py |
| guide.layers | guide_assignment_posteriors | sparse/dense float matrix | CLEANSER when emitted | Per-cell, per-guide assignment posterior/probability retained separately from the binary assignment. | CLEANSER integration |
| hashing.X | Hash counts | sparse integer matrix | Hashing only | Cell-by-hashtag UMI count matrix carried through hashing demultiplexing. | Hash mapping/demultiplexing |

## Cell fields

| Path | Field | Type | Availability | Description | Producer/source |
|---|---|---|---|---|---|
| MuData.obs | batch | categorical | When common to all modalities | Shared batch label promoted from modality observation tables. | create_mdata.py |
| MuData.obs | concat_batch | categorical | After multi-measurement concatenation | Stable concatenation batch/source label common to modalities. | concatenation |
| gene.obs | batch | categorical | Always | Input or mapping batch label for each cell. | RNA mapping |
| gene.obs | concat_batch | categorical | After concatenation | Measurement-set/source label added during concatenation. | concatenation |
| gene.obs | batch_number | integer | Always | One-based numeric encoding of batch used as an inference/QC covariate. | preprocess_adata.py |
| gene.obs | num_expressed_genes | integer | Always | Number of genes with at least one UMI in the cell; renamed from Scanpy's n_genes_by_counts during MuData creation, over every gene in the count matrix before any GTF restriction. Conditioned on by both inference methods. | Scanpy QC/create_mdata.py |
| gene.obs | total_gene_umis | integer | Always | Total RNA UMI count for the cell; renamed from total_counts. | Scanpy QC/create_mdata.py |
| gene.obs | log1p_n_genes_by_counts | float | Always | Natural log of one plus the number of detected genes. | Scanpy QC |
| gene.obs | log1p_total_counts | float | Always | Natural log of one plus total RNA counts. | Scanpy QC |
| gene.obs | pct_counts_in_top_50_genes | float percent | At least 50 input features at RNA QC | Percent of cell RNA counts contributed by its 50 most abundant genes. | Scanpy QC |
| gene.obs | pct_counts_in_top_100_genes | float percent | At least 100 input features at RNA QC | Percent of cell RNA counts contributed by its 100 most abundant genes. | Scanpy QC |
| gene.obs | pct_counts_in_top_200_genes | float percent | At least 200 input features at RNA QC | Percent of cell RNA counts contributed by its 200 most abundant genes. | Scanpy QC |
| gene.obs | pct_counts_in_top_500_genes | float percent | At least 500 input features at RNA QC | Percent of cell RNA counts contributed by its 500 most abundant genes. | Scanpy QC |
| gene.obs | total_counts_mt | integer | Always | Total RNA UMIs assigned to mitochondrial genes. | Scanpy QC |
| gene.obs | log1p_total_counts_mt | float | Always | Natural log of one plus mitochondrial RNA UMIs. | Scanpy QC |
| gene.obs | percent_mito | float percent | Always | Percent of RNA counts from mitochondrial genes; renamed from pct_counts_mt. | preprocess_adata.py/create_mdata.py |
| gene.obs | total_counts_ribo | integer | Always | Total RNA UMIs assigned to ribosomal genes. | Scanpy QC |
| gene.obs | log1p_total_counts_ribo | float | Always | Natural log of one plus ribosomal RNA UMIs. | Scanpy QC |
| gene.obs | pct_counts_ribo | float percent | Always | Percent of RNA counts from ribosomal genes. | Scanpy QC |
| gene.obs | doublet_scores | float | When ENABLE_SCRUBLET=true | Per-measurement-set Scrublet score retained on cells that pass doublet removal. | preprocess_adata.py |
| gene.obs | predicted_doublets | boolean | When ENABLE_SCRUBLET=true | Per-measurement-set Scrublet call used before concatenation; retained cells are false because predicted doublets were removed. | preprocess_adata.py |
| gene.obs | doublet_info | string | When ENABLE_SCRUBLET=true | String representation of the per-measurement-set Scrublet call retained for reporting. | preprocess_adata.py |
| guide.obs | batch | categorical | Always | Input or mapping batch label for each guide-count row. | Guide mapping |
| guide.obs | concat_batch | categorical | After concatenation | Measurement-set/source label added during concatenation. | concatenation |
| guide.obs | batch_number | integer | Hashing workflows | One-based guide batch encoding added when hashing data are present. | create_mdata.py |
| guide.obs | num_expressed_guides | integer | Always | Number of guides with at least one raw guide UMI in the cell; this is not the number of assigned guides. | create_mdata.py |
| guide.obs | total_guide_umis | integer | Always | Sum of raw guide UMIs in the cell; this is not derived from guide_assignment. | create_mdata.py |
| MuData.obs and modality obs | assigned_guides_before_qc | integer | After guide assignment | Nonzero assignment calls before the minimum and maximum guide-count checks. | filter_guide_assignment_qc.py |
| guide.obs | n_guides_assigned | integer | GUIDE_ASSIGNMENT_method = 'pysceptre' | Number of guides pysceptre's mixture model assigned to the cell (nonzero entries of guide.layers['guide_assignment']). | assign_grnas_pysceptre.py |
| MuData.obs and modality obs | clone_status | categorical | After clone detection (ENABLE_CLONE_REMOVAL) | Clone call for the cell: non_clonal, clonal_retained, clonal_removed, ambiguous_retained or ambiguous_removed. Written for every kept cell, including under CLONE_REMOVAL_action = 'mark_only'. | remove_clonal_cells.py |
| MuData.obs and modality obs | is_clonal | boolean | After clone detection (ENABLE_CLONE_REMOVAL) | True when the cell's clone_size is at least CLONE_REMOVAL_min_clone_size. | remove_clonal_cells.py |
| hashing.obs | batch | categorical | Hashing only | Input batch label for each hashtag-count row. | Hash mapping |
| hashing.obs | concat_batch | categorical | Hashing after concatenation | Measurement-set/source label added during concatenation. | hashing_concat.py |
| hashing.obs | cluster_id | integer/string | Hashing after demultiplexing | Demultiplexing cluster assigned from the HTO report. | demultiplex_filter.py |
| hashing.obs | hto_type | string/categorical | Hashing after demultiplexing | HTO identity or demultiplexing class associated with cluster_id. | demultiplex_filter.py |
| hashing.obs | hto_type_split | string/categorical | Hashing after demultiplexing | Normalized HTO class; multi-HTO labels are collapsed to multiplets and negatives remain negative. | demultiplex_filter.py |
| hashing.obs | gmm_demux_confidence | float | Hashing after demultiplexing | GMM-Demux confidence for the selected deterministic fit. This is retained for QC but is not itself used as a cell filter. | demultiplex_filter.py |
| hashing.obs | hto_positive_cells_post_clone | integer | Hashing after assignment QC, before clone removal | Positive singlets for this HTO in its measurement set when the hashing filter runs. The field name reflects an earlier processing order. | filter_hto_post_clone.py |
| hashing.obs | hto_called_post_clone | boolean | Hashing after assignment QC, before clone removal | True when the cell is a positive singlet for an HTO meeting HTO_min_positive_cells in its measurement set. | filter_hto_post_clone.py |
| gene.obs | cov_* | numeric or categorical | When supplied in samplesheet | Measurement-set-level custom annotations copied to RNA cells and available as PCA/UMAP colors; optional for inference. | parse_covariate.py |
| gene.obs | external_* | finite numeric | Checkpoint continuation with covariates | Per-cell custom covariate keyed by the exact retained cell ID; passed to both inference methods after validation. | prepare_external_mudata.py |
| MuData.obs | external_* | finite numeric | Checkpoint continuation with covariates | Top-level copy of validated per-cell external covariate for shared inference. | prepare_external_mudata.py |
| gene.obs | log_total_gene_umis | float | When materialized for inference | Natural log of total_gene_umis. | inference_covariates.py |
| gene.obs | log_total_guide_umis | float | When materialized for inference | Natural log of total_guide_umis with a lower bound of one before logging. | inference_covariates.py |
| gene.obs | log_num_expressed_genes | float | When materialized for inference | Natural log of num_expressed_genes. | inference_covariates.py |
| gene.obs | total_guide_umis | integer | When materialized for inference | Copy of the raw count total from guide.obs for the selected design. | inference_covariates.py |
| gene.obs | assigned_guide_count | integer | When materialized for inference | Number of positive assignment calls used as a covariate. | inference_covariates.py |
| gene.obs | percent_ribo | float | When materialized for inference | Selected ribosomal percentage derived from pct_counts_ribo or an accepted alias. | inference_covariates.py |
| MuData.obs | total_guide_umis | numeric | When retained in the inference design | Guide count total. | inference_covariates.py |
| MuData.obs | total_gene_umis | numeric | When retained in the inference design | RNA count total. | inference_covariates.py |
| MuData.obs | num_expressed_genes | numeric | When retained in the inference design | Detected gene count. | inference_covariates.py |
| MuData.obs | assigned_guide_count | numeric | When retained in the inference design | Number of positive assignment calls. | inference_covariates.py |
| MuData.obs | percent_mito | numeric | When retained in the inference design | Mitochondrial percentage. | inference_covariates.py |
| MuData.obs | percent_ribo | numeric | When retained in the inference design | Ribosomal percentage. | inference_covariates.py |
| MuData.obs | cov_* | numeric | When retained in the inference design | Selected numeric or indicator columns from samplesheet covariates. | inference_covariates.py |

## Unstructured metadata

| Path | Field | Type | Availability | Description | Producer/source |
|---|---|---|---|---|---|
| hashing.uns | gmm_demux_qc_json_by_input | JSON string | Hashing after concatenation | Per-measurement-set audit of attempted seeds, rejected HTO fits, rejection reasons, and selected seed. | demultiplex_filter.py; hashing_concat.py |

## Gene fields

| Path | Field | Type | Availability | Description | Producer/source |
|---|---|---|---|---|---|
| gene.var_names | gene_id | string index | Always | Version-stripped Ensembl gene identifier used as the canonical gene feature key. | RNA reference/preprocess_adata.py |
| gene.var | symbol | string | Always | Human-readable gene symbol derived from the RNA reference. | preprocess_adata.py |
| gene.var | mt | boolean | Always | True when the gene symbol begins with MT-. | preprocess_adata.py |
| gene.var | ribo | boolean | Always | True for ribosomal gene-symbol prefixes used by pipeline QC. | preprocess_adata.py |
| gene.var | n_cells_by_counts | integer | Always | Number of retained cells with a nonzero count for the gene. | Scanpy QC |
| gene.var | n_cells | integer | When present in input or earlier outputs | Legacy support count. Current RNA QC records n_cells_by_counts. | preprocessing/aggregation |
| gene.var | mean_counts | float | Always | Mean raw RNA UMI count across retained cells. | Scanpy QC |
| gene.var | log1p_mean_counts | float | Always | Natural log of one plus mean_counts. | Scanpy QC |
| gene.var | pct_dropout_by_counts | float percent | Always | Percent of retained cells with zero counts for the gene. | Scanpy QC |
| gene.var | total_counts | integer | Always | Total raw RNA UMIs for the gene across retained cells. | Scanpy QC |
| gene.var | log1p_total_counts | float | Always | Natural log of one plus the gene total count. | Scanpy QC |
| gene.var | gene_chr | string/categorical | After GTF annotation | Chromosome/contig of the gene from the configured GTF. | create_mdata.py |
| gene.var | gene_start | integer/float nullable | After GTF annotation | Gene start coordinate from the configured GTF. | create_mdata.py |
| gene.var | gene_end | integer/float nullable | After GTF annotation | Gene end coordinate from the configured GTF. | create_mdata.py |
| gene.var | detected_cells | integer | After pooled embedding QC | Cells with a nonzero count at this QC stage. | postconcat_embedding_qc.py |
| gene.var | detected_fraction | float | After pooled embedding QC | Fraction of cells with a nonzero count at this QC stage. | postconcat_embedding_qc.py |
| gene.var | canonical_intended_target | boolean | After pooled embedding QC | Whether the feature matched a canonical target during the rescue check. False when rescue is disabled. | postconcat_embedding_qc.py |
| gene.var | assigned_target_positive_cells | integer | After pooled embedding QC | Assigned cells counted during the rescue check. Zero when rescue is disabled. | postconcat_embedding_qc.py |
| gene.var | keep_reason | string | After pooled embedding QC | Reason for retention, global_prevalence or target_aware_rescue. | postconcat_embedding_qc.py |

## Guide fields

| Path | Field | Type | Availability | Description | Producer/source |
|---|---|---|---|---|---|
| guide.var_names | guide_id | string index | Always | Canonical unique guide identifier; also retained as guide.var['guide_id']. | create_mdata.py |
| guide.var | guide_id | string | Always | Canonical guide identifier used to join metadata, assignments, and per-guide results. | Guide metadata/create_mdata.py |
| guide.var | spacer | DNA string | Always | Captured guide spacer sequence used to construct and validate the guide reference. | Guide metadata |
| guide.var | targeting | boolean | Always | True for targeting guides and false for non-targeting/control guides. | Guide metadata/create_mdata.py |
| guide.var | type | categorical | Always | Guide class such as targeting, non-targeting, safe-targeting, or negative control; filled from targeting when missing. | Guide metadata/create_mdata.py |
| guide.var | guide_chr | string/categorical | Targeting guides when known | Chromosome of the guide/protospacer genomic mapping. | Guide metadata |
| guide.var | guide_start | integer/float nullable | Targeting guides when known | Guide/protospacer genomic start coordinate. | Guide metadata |
| guide.var | guide_end | integer/float nullable | Targeting guides when known | Guide/protospacer genomic end coordinate. | Guide metadata |
| guide.var | strand | string/categorical | When supplied | Guide/protospacer strand. | Guide metadata |
| guide.var | pam | string/categorical | When supplied | Protospacer-adjacent motif associated with the guide. | Guide metadata |
| guide.var | genomic_element | string/categorical | When supplied | Source label for the targeted genomic element. | Guide metadata |
| guide.var | intended_target_name | string/categorical | Always after validation | Canonical element or target-gene group used to aggregate guides and construct inference pairs. | Guide metadata/intended_target_key_utils.py |
| guide.var | intended_target_chr | string/categorical | Targeting elements when known | Chromosome of the intended target element. | Guide metadata |
| guide.var | intended_target_start | nullable integer | Targeting elements when known | Start coordinate of the intended target element. | Guide metadata |
| guide.var | intended_target_end | nullable integer | Targeting elements when known | End coordinate of the intended target element. | Guide metadata |
| guide.var | intended_target_key | string/categorical | Always after canonicalization | Collision-safe element grouping key; controls are bucketed as non-targeting\|N and targeting guides use canonical target identity. | intended_target_key_utils.py |
| guide.var | putative_target_genes | string/categorical | When supplied | Source-provided candidate gene or genes for the targeted element. | Guide metadata passthrough |
| guide.var | reporter | boolean/numeric nullable | When supplied | Source annotation indicating reporter-associated guides/elements. | Guide metadata passthrough |
| guide.var | imperfect | boolean/numeric nullable | When supplied | Source annotation flagging imperfect guide matches/designs. | Guide metadata passthrough |
| guide.var | gene_name | string | When supplied | Source gene symbol annotation associated with the guide or target. | Guide metadata passthrough |
| guide.var | label | string | When supplied | Source display or group label. | Guide metadata passthrough |
| guide.var | description | string/categorical | When supplied | Free-text source description of the guide or element. | Guide metadata passthrough |
| guide.var | guide_class | string/categorical | When supplied | Source-specific guide classification. | Guide metadata passthrough |
| guide.var | source_group_id | string/categorical | When supplied | Original group/element identifier retained for provenance. | Guide metadata passthrough |
| guide.var | element_chr | string/categorical | When supplied | Canonical or repaired element chromosome retained separately from intended_target_chr. | Guide metadata passthrough |
| guide.var | element_start | nullable integer/string | When supplied | Canonical or repaired element start coordinate. | Guide metadata passthrough |
| guide.var | element_end | nullable integer/string | When supplied | Canonical or repaired element end coordinate. | Guide metadata passthrough |
| guide.var | general_group | string/categorical | When supplied | Source-defined broader guide/element grouping. | Guide metadata passthrough |
| guide.var | mapping_status | string/categorical | When supplied | Outcome of guide-to-genome mapping, such as unique, multi-hit, or unmapped. | Metadata preparation |
| guide.var | mapping_hit_count | integer | When supplied | Number of genomic mappings found for the spacer. | Metadata preparation |
| guide.var | mapping_scope | string/categorical | When supplied | Reference/search scope used for guide mapping. | Metadata preparation |
| guide.var | pam_model | string/categorical | When supplied | PAM rule/model used during sequence validation or mapping. | Metadata preparation |
| guide.var | spacer_encoding | string/categorical | When supplied | Description of how the stored spacer sequence was transformed or encoded. | Metadata preparation |
| guide.var | genomic_protospacer | DNA string | When supplied | Reference-matched genomic protospacer sequence. | Metadata preparation |
| guide.var | biological_spacer | DNA string | When supplied | Original biological spacer before capture-specific transformation. | Metadata preparation |
| guide.var | intended_target_gene_id | string/categorical | When supplied | Canonical gene identifier linked to the intended target. | Metadata preparation |
| guide.var | gene_annotation_chr | string/categorical | When supplied | Chromosome of the target-gene annotation used during metadata repair. | Metadata preparation |
| guide.var | gene_annotation_start | nullable numeric | When supplied | Start of the target-gene annotation used during metadata repair. | Metadata preparation |
| guide.var | gene_annotation_end | nullable numeric | When supplied | End of the target-gene annotation used during metadata repair. | Metadata preparation |
| guide.var | gene_annotation_status | string/categorical | When supplied | Status of matching the intended target to the gene annotation. | Metadata preparation |
| guide.var | coordinate_system | string/categorical | When supplied | Coordinate convention, for example zero-based half-open or one-based inclusive. | Metadata preparation |
| guide.var | reference_build | string/categorical | When supplied | Genome build used by the canonical coordinates. | Metadata preparation |
| guide.var | reference_release | string/categorical | When supplied | Genome/GTF reference release used during annotation. | Metadata preparation |
| guide.var | source | string/categorical | When supplied | Source dataset or metadata table identifier. | Guide metadata passthrough |
| guide.var | source_reference_build | string/categorical | When supplied | Genome build of the original source coordinates. | Metadata preparation |
| guide.var | source_mapping_status | string/categorical | When supplied | Original mapping status before canonical repair. | Metadata preparation |
| guide.var | source_guide_chr | string/categorical | When supplied | Original guide chromosome retained before coordinate conversion. | Metadata preparation |
| guide.var | source_guide_start | nullable numeric | When supplied | Original guide start coordinate retained before conversion. | Metadata preparation |
| guide.var | source_guide_end | nullable numeric | When supplied | Original guide end coordinate retained before conversion. | Metadata preparation |
| guide.var | source_guide_strand | string/categorical | When supplied | Original guide strand retained before conversion. | Metadata preparation |
| guide.var | guide_liftover_status | string/categorical | When supplied | Status of guide-coordinate liftover between genome builds. | Metadata preparation |
| guide.var | element_liftover_status | string/categorical | When supplied | Status of element-coordinate liftover. | Metadata preparation |
| guide.var | intended_target_liftover_status | string/categorical | When supplied | Status of intended-target-coordinate liftover. | Metadata preparation |
| guide.var | gene_annotation_liftover_status | string/categorical | When supplied | Status of gene-annotation coordinate liftover. | Metadata preparation |
| guide.var | sequence_validation_hg38 | string/categorical | When supplied | Result of validating the spacer/protospacer against hg38. | Metadata preparation |
| guide.var | coordinate_transfer_method | string/categorical | When supplied | Method used to transfer coordinates between builds. | Metadata preparation |
| guide.var | target_coordinate_repair_method | string/categorical | When supplied | Method used to repair or infer intended-target coordinates. | Metadata preparation |
| guide.var | source_guide_id | string | When supplied | Original guide identifier retained after alias consolidation. | Metadata preparation |
| guide.var | library_id | string | When supplied | Source guide-library identifier. | Guide metadata passthrough |
| guide.var | source_element_hg19 | string | When supplied | Original hg19 element label. | Metadata preparation |
| guide.var | element_hg19_chr | string | When supplied | Original hg19 element chromosome. | Metadata preparation |
| guide.var | element_hg19_start | integer | When supplied | Original hg19 element start. | Metadata preparation |
| guide.var | element_hg19_end | integer | When supplied | Original hg19 element end. | Metadata preparation |
| guide.var | element_hg38_chr | string | When supplied | Lifted/canonical hg38 element chromosome. | Metadata preparation |
| guide.var | element_hg38_start | integer | When supplied | Lifted/canonical hg38 element start. | Metadata preparation |
| guide.var | element_hg38_end | integer | When supplied | Lifted/canonical hg38 element end. | Metadata preparation |
| guide.var | alias_guide_ids | string | When supplied | Delimited guide aliases collapsed into the canonical guide. | Metadata preparation |
| guide.var | alias_source_guide_ids | string | When supplied | Delimited original-source guide identifiers represented by the canonical guide. | Metadata preparation |
| guide.var | capture_length | integer | When supplied | Length of the capture sequence used for guide mapping. | Metadata preparation |
| guide.var | capture_rule | string | When supplied | Rule used to derive the captured sequence from the biological spacer. | Metadata preparation |
| guide.var | vector_primer_motif | DNA string | When supplied | Vector/primer motif used to identify or transform the captured guide sequence. | Metadata preparation |

## Hashing fields

| Path | Field | Type | Availability | Description | Producer/source |
|---|---|---|---|---|---|
| hashing.var_names | hash_id | string index | Hashing only | Canonical hashtag/HTO feature identifier from the mapping reference. | Hash metadata/mapping |
| hashing.var | sequence | DNA string | Hashing when retained by mapping | Hashtag oligo sequence supplied in hash metadata. | Hash metadata |
| hashing.var | Additional columns | input dependent | Optional; input dependent | Hashing metadata columns carried by the mapped AnnData; the pipeline does not impose a richer normalized hashing-var schema. | Hash mapping passthrough |

## Unstructured

| Path | Field | Type | Availability | Description | Producer/source |
|---|---|---|---|---|---|
| guide.uns | capture_method | one-element string array | Always | Guide capture design, for example crop-seq or direct-capture. | create_mdata.py |
| guide.uns | moi | one-element string array | Always | Recorded or inferred multiplicity-of-infection class: high or low. | create_mdata.py |
| MuData.uns | pairs_to_test | DataFrame | From inference preparation onward when retained | Requested pairs with guide_id and gene_id. This table can remain in the final file. | prepare_inference.py |
| MuData.uns | guide_assignment_cell_filter | dictionary | After guide-assignment QC | Minimum and maximum guide-count settings and aggregate cell counts before and after QC. | filter_guide_assignment_qc.py |
| MuData.uns | pysceptre_assignment | dictionary | GUIDE_ASSIGNMENT_method = 'pysceptre' | pysceptre guide-assignment settings: pysceptre_version, probability_threshold, n_nonzero_cells_cutoff, backup_threshold, categorical_covariates, design (column names) and n_jobs. | assign_grnas_pysceptre.py |
| MuData.uns | inference_method | string | INFERENCE_method = 'pysceptre' | Inference method that wrote the result tables in this MuData; 'pysceptre' for the pysceptre branch. | inference_pysceptre.py |
| MuData.uns | hto_post_clone_filter | dictionary | Hashing after assignment QC, before clone removal | HTO threshold, singlet policy and counts. The legacy key is retained for compatibility. Earlier builds incorrectly recorded this step as following clone removal. | filter_hto_post_clone.py |
| MuData.uns | external_covariates | list of strings | Checkpoint continuation | Names of validated external_* covariates included in the continued MuData. | prepare_external_mudata.py |
| MuData.uns | preinference_parent_sha256 | SHA-256 string | Checkpoint continuation | Hash of the immutable parent checkpoint MuData used for this continuation. | prepare_external_mudata.py |
| MuData.uns | inference_continuous_covariates | list of strings | Configured inference, including Python | Names of retained continuous design columns, including log-transformed counts. | inference_covariates.py |
| MuData.uns | inference_batch_covariate | string | Configured inference, including Python | Batch column name, or an empty string if disabled, unavailable or constant. | inference_covariates.py |
| MuData.uns | inference_covariate_config | list of strings | Configured inference, including Python | Requested settings as key=value strings. The retained design can omit constant terms. | inference_covariates.py |
| MuData.uns | local_analysis_per_guide_results | DataFrame | Default and Python inference | Annotated local per-guide results. Python uses unprefixed metric names. | merge_local_global_results.py or inference_pysceptre.py |
| MuData.uns | local_analysis_per_element_results | DataFrame | Default and Python inference | Annotated local per-element results. Python uses unprefixed metric names. | merge_local_global_results.py or inference_pysceptre.py |
| MuData.uns | global_analysis_per_guide_results | DataFrame | Current final default inference | Global/trans all-by-all PerTurbo guide-gene results and annotations. | merge_local_global_results.py |
| MuData.uns | global_analysis_per_element_results | DataFrame | Current final default inference | Global/trans all-by-all PerTurbo element-gene results aggregated across guides. | merge_local_global_results.py |
| MuData.uns | cis_per_guide_results | DataFrame | Legacy output alias | Older name for local per-guide results; read for backward compatibility. | legacy pipeline |
| MuData.uns | cis_per_element_results | DataFrame | Legacy output alias | Older name for local per-element results; read for backward compatibility. | legacy pipeline |
| MuData.uns | trans_per_guide_results | DataFrame | Legacy output alias | Older name for global per-guide results; read for backward compatibility. | legacy pipeline |
| MuData.uns | trans_per_element_results | DataFrame | Legacy output alias | Older name for global per-element results; read for backward compatibility. | legacy pipeline |
| MuData.uns | assigned_guide_filter_applied | boolean | After assignment concatenation | Whether the assigned-guide requirement was enabled. | mudata_concat.py |
| MuData.uns | assigned_guide_filter_source | string | After assignment concatenation | Matrix used to count assignments. | mudata_concat.py |
| MuData.uns | n_cells_before_assigned_guide_filter | integer | After assignment concatenation | Cells entering this filter. | mudata_concat.py |
| MuData.uns | n_cells_after_assigned_guide_filter | integer | After assignment concatenation | Cells leaving this filter. | mudata_concat.py |
| MuData.uns | n_cells_with_assigned_guide | integer | After assignment concatenation | Input cells with at least one assignment. | mudata_concat.py |
| MuData.uns | n_cells_without_assigned_guide | integer | After assignment concatenation | Input cells with no assignments. | mudata_concat.py |
| MuData.uns | frac_cells_with_assigned_guide | float | After assignment concatenation | Fraction of input cells with at least one assignment. | mudata_concat.py |
| MuData.uns | clone_removal | dictionary | After clone detection | Action, settings and aggregate cell counts from this stage. | remove_clonal_cells.py |
| MuData.uns | per_guide_results | DataFrame | Single-method outputs including Python | Unannotated per-guide results. The default merger removes this key. | inference_pysceptre.py and single-method writers |
| MuData.uns | per_element_results | DataFrame | Single-method outputs including Python | Unannotated per-element results. The default merger removes this key. | inference_pysceptre.py and single-method writers |

## Result columns

| Path | Field | Type | Availability | Description | Producer/source |
|---|---|---|---|---|---|
| per-guide results | gene_id | string | All per-guide tables | Canonical tested-gene identifier. | analysis_output_formatting.py |
| per-guide results | guide_id | string | All per-guide tables | Canonical tested-guide identifier. | analysis_output_formatting.py |
| per-element results | intended_target_name | string | All per-element tables | Canonical element/group identifier used to aggregate guides. | analysis_output_formatting.py |
| per-element results | intended_target_chr | string nullable | All per-element tables | Chromosome of the intended target element. | analysis_output_formatting.py |
| per-element results | intended_target_start | integer nullable | All per-element tables | Start coordinate of the intended target element. | analysis_output_formatting.py |
| per-element results | intended_target_end | integer nullable | All per-element tables | End coordinate of the intended target element. | analysis_output_formatting.py |
| result metrics | sceptre_log2_fc | float | Local results when SCEPTRE ran | SCEPTRE estimated log2 fold change for the perturbation test. | SCEPTRE formatter |
| result metrics | sceptre_p_value | float | Local results when SCEPTRE ran | Raw SCEPTRE p-value. | SCEPTRE formatter |
| result metrics | sceptre_q_value | float | Local results when SCEPTRE ran | Benjamini-Hochberg-adjusted SCEPTRE p-value within the exported test family. | merge_local_global_results.py |
| result metrics | sceptre_fc_se | float | Local results when available | Standard error of the SCEPTRE fold-change estimate. | SCEPTRE formatter |
| result metrics | sceptre_negLog10p | float | Local results when SCEPTRE ran | Negative base-10 logarithm of the SCEPTRE p-value with numerical clipping. | merge_local_global_results.py |
| result metrics | perturbo_log2_fc | float | When PerTurbo ran | PerTurbo estimated log2 fold change. | PerTurbo adapter |
| result metrics | perturbo_p_value | float | When PerTurbo ran | Native/empirical PerTurbo p-value exposed by the pipeline adapter. | PerTurbo adapter |
| result metrics | perturbo_q_value | float | When PerTurbo ran | PerTurbo q-value; current native output is used when provided. | PerTurbo adapter/merger |
| result metrics | perturbo_fc_se | float | When PerTurbo ran | Standard error of the PerTurbo fold-change estimate. | PerTurbo adapter |
| result metrics | perturbo_negLog10p | float | When PerTurbo ran | Negative base-10 logarithm of perturbo_p_value with numerical clipping. | merge_local_global_results.py |
| legacy result metrics | sceptre_log10_p_value | float | Legacy tables only | Older signed/legacy log10 p-value field; superseded by sceptre_negLog10p. | legacy pipeline |
| legacy result metrics | perturbo_log10_p_value | float | Legacy tables only | Older signed/legacy log10 p-value field; superseded by perturbo_negLog10p. | legacy pipeline |
| per-guide annotations | guide_sequence | DNA string | Current annotated tables | Guide spacer/capture sequence copied from guide.var['spacer']. | analysis_output_formatting.py |
| per-guide annotations | guide_type | string | Current annotated tables | Guide type copied from guide.var['type']. | analysis_output_formatting.py |
| per-guide annotations | targeting | boolean | Current annotated tables | Whether the guide is targeting rather than a control. | analysis_output_formatting.py |
| per-guide annotations | guide_chr | string nullable | Current annotated tables | Guide genomic chromosome. | analysis_output_formatting.py |
| per-guide annotations | guide_start | integer nullable | Current annotated tables | Guide genomic start coordinate. | analysis_output_formatting.py |
| per-guide annotations | guide_end | integer nullable | Current annotated tables | Guide genomic end coordinate. | analysis_output_formatting.py |
| per-guide annotations | guide_strand | string nullable | Current annotated tables | Guide strand copied from guide.var['strand']. | analysis_output_formatting.py |
| per-guide annotations | pam | string nullable | Current annotated tables | Guide PAM annotation. | analysis_output_formatting.py |
| per-guide annotations | intended_target_name | string | Current annotated tables | Canonical target element/gene group for the guide. | analysis_output_formatting.py |
| per-guide annotations | intended_target_chr | string nullable | Current annotated tables | Intended-target chromosome. | analysis_output_formatting.py |
| per-guide annotations | intended_target_start | integer nullable | Current annotated tables | Intended-target start coordinate. | analysis_output_formatting.py |
| per-guide annotations | intended_target_end | integer nullable | Current annotated tables | Intended-target end coordinate. | analysis_output_formatting.py |
| shared annotations | gene_name | string nullable | Current annotated tables | Human-readable tested-gene symbol. | analysis_output_formatting.py |
| shared annotations | nPerturbedCells | integer nullable | Current annotated tables | Number of cells assigned to the tested guide or element under guide_assignment. | analysis_output_formatting.py |
| per-element annotations | genomic_element_id | string | Current annotated element tables | Catalog-facing canonical element identifier. | build_catalog_per_element_output.py |
| per-element annotations | genomic_element_type | string | Current annotated element tables | Catalog-facing element class. | build_catalog_per_element_output.py |
| per-element annotations | genomic_element_chr | string nullable | Current annotated element tables | Catalog-facing element chromosome. | build_catalog_per_element_output.py |
| per-element annotations | genomic_element_start | integer nullable | Current annotated element tables | Catalog-facing element start coordinate. | build_catalog_per_element_output.py |
| per-element annotations | genomic_element_end | integer nullable | Current annotated element tables | Catalog-facing element end coordinate. | build_catalog_per_element_output.py |
| per-element annotations | genomic_element_name | string | Current annotated element tables | Human-readable/catalog element name. | build_catalog_per_element_output.py |
| per-element annotations | guide_ids | delimited string | Current annotated element tables | Guide identifiers aggregated into the element. | analysis_output_formatting.py |
| per-element annotations | num_guides | integer | Current annotated element tables | Number of guides represented by the element. | analysis_output_formatting.py |
| per-element results | gene_id | string | All per-element tables | Tested gene identifier. | analysis_output_formatting.py |
| Python result metrics | fold_change | float | Python local results | Estimated fold change. | inference_pysceptre.py |
| Python result metrics | se_fold_change | float | Python local results | Standard error of the fold change. | inference_pysceptre.py |
| Python result metrics | log2_fc | float | Python local results | Base-two logarithm of the fold change. | inference_pysceptre.py |
| Python result metrics | p_value | float | Python local results | Raw p-value. | inference_pysceptre.py |
| Python result metrics | q_value | float | Python local results | Adjusted p-value. | inference_pysceptre.py |
| Python result metrics | n_nonzero_trt | nullable numeric | Python local results | Nonzero observations in the assigned group. | inference_pysceptre.py |
| Python result metrics | n_nonzero_cntrl | nullable numeric | Python local results | Nonzero observations in the comparison group. | inference_pysceptre.py |
| Python result metrics | n_cells_target | integer | Python local results | Assigned cells for this element or guide. | inference_pysceptre.py |
| Python result metrics | pass_qc | boolean | Python local results | Whether the pair passed QC. | inference_pysceptre.py |
| Python result metrics | test_status | string | Python local results | Outcome or reason the pair was skipped. | inference_pysceptre.py |
| Python result metrics | negLog10p | float | Annotated Python tables | Negative base-ten logarithm of the clipped p-value in annotated tables. | analysis_output_formatting.py |

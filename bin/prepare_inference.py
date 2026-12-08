#!/usr/bin/env python

import argparse
import sys

import pandas as pd
import mudata as mu
from inference_covariates import ensure_inference_covariates, materialize_shared_covariates

from analysis_output_formatting import make_h5mu_safe_dataframe
from intended_target_key_utils import (
    annotate_intended_target_groups,
    enrich_pairs_with_target_metadata,
)


def _normalize_pairs_schema(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()

    if "gene_name" not in out.columns and "gene_id" in out.columns:
        out["gene_name"] = out["gene_id"]

    required_cols = {"guide_id", "gene_name"}
    missing = [col for col in required_cols if col not in out.columns]
    if missing:
        raise ValueError(
            "guide_inference file is missing required columns: " + ", ".join(missing)
        )

    if "pair_type" not in out.columns:
        out["pair_type"] = "discovery"

    out["guide_id"] = out["guide_id"].astype(str)
    out["gene_name"] = out["gene_name"].astype(str)
    return out


def covariate_config_from_flags(
    mito, batch, ribo, detected_genes, guide_count, guide_umis, custom
) -> dict:
    """Convert the pipeline's ``--cov-*`` CLI string values into a covariate config.

    Each boolean-flag argument is the literal ``--cov-*`` string value
    (``"true"``, ``"false"`` or ``None`` for an omitted flag); ``custom`` is
    the free-form spec passed straight through. The comparisons mirror the
    Nextflow defaults in ``nextflow.config``'s ``INFERENCE_COV_*`` (mito,
    ribo and guide_count default off; batch, detected_genes and guide_umis
    default on), so an omitted flag (``None``) behaves like the pipeline's
    default. ``bin/sweep_inference_covariates.py`` reuses this function so a
    ``covariate_sweep_designs.tsv`` row maps to exactly the config a Nextflow
    run with the same ``INFERENCE_COV_*`` values would produce.
    """
    return {
        "mito": mito != "false",
        "batch": batch != "false",
        "ribo": ribo == "true",
        "detected_genes": detected_genes != "false",
        "guide_count": guide_count == "true",
        "guide_umis": guide_umis != "false",
        "custom": custom,
    }


def build_pairs_to_test(
    guide_inference_df: pd.DataFrame, mudata, *, excluded_pairs_tsv=None
) -> pd.DataFrame:
    """The h5mu-safe ``pairs_to_test`` frame ``main()`` writes to ``uns``.

    Shared with ``bin/sweep_inference_covariates.py`` so a covariate sweep
    tests exactly the pairs a pipeline run would, rather than a
    reimplementation that could silently drift from this one. Mutates
    ``mudata.mod["guide"].var`` in place (adds the intended-target-group
    columns ``enrich_pairs_with_target_metadata`` needs), the same side
    effect ``main()`` always had. For predefined pairs, optionally record
    unmatched input rows separately without altering the returned frame.
    """
    gvar = annotate_intended_target_groups(mudata.mod["guide"].var)
    mudata.mod["guide"].var = gvar

    print(f"Tested pairs dataset contains {len(guide_inference_df)} rows.")
    print(f"Mudata 'gene' modality contains {mudata.mod['gene'].shape[1]} genes.")
    print(f"Mudata 'guide' modality contains {mudata.mod['guide'].shape[1]} guides.")

    gene_var = mudata.mod["gene"].var.index if mudata.mod["gene"].var.index is not None else []
    guide_var = mudata.mod["guide"].var["guide_id"] if mudata.mod["guide"] is not None else []

    include_genes = set(guide_inference_df["gene_name"]).intersection(set(gene_var))
    include_guides = set(guide_inference_df["guide_id"]).intersection(set(guide_var))

    print(f"Number of genes in common: {len(include_genes)}")
    print(f"Number of guides in common: {len(include_guides)}")

    gene_found = guide_inference_df["gene_name"].isin(include_genes)
    guide_found = guide_inference_df["guide_id"].isin(include_guides)
    keep = gene_found & guide_found
    subset = guide_inference_df[keep].copy()

    if excluded_pairs_tsv is not None:
        # Record positions before enrichment. Repeated CSV records are distinct.
        excluded = guide_inference_df.loc[~keep, ["guide_id", "gene_name"]].copy()
        excluded.insert(0, "input_record", (~keep).to_numpy().nonzero()[0] + 1)
        excluded["reason"] = "gene_and_guide_not_found"
        excluded.loc[guide_found[~keep], "reason"] = "gene_not_found"
        excluded.loc[gene_found[~keep], "reason"] = "guide_not_found"
        excluded.to_csv(excluded_pairs_tsv, sep="\t", index=False, mode="x")
        if not excluded.empty:
            print(
                f"Warning: excluded {len(excluded)} of {len(guide_inference_df)} predefined pair "
                f"records with unmatched gene or guide IDs in MuData. See {excluded_pairs_tsv}.",
                file=sys.stderr,
            )

    if subset.empty:
        raise ValueError(
            "The subset of guide_inference is empty after filtering. Please check your input data."
        )

    subset = enrich_pairs_with_target_metadata(subset, mudata.mod["guide"].var)
    print(f"Subset contains {len(subset)} rows after filtering and metadata enrichment.")

    key_mapping = {
        "gene_name": "gene_id",
        "guide_id": "guide_id",
        "intended_target_name": "intended_target_name",
        "intended_target_chr": "intended_target_chr",
        "intended_target_start": "intended_target_start",
        "intended_target_end": "intended_target_end",
        "intended_target_key": "intended_target_key",
        "pair_type": "pair_type",
    }
    print("Renaming columns in pairs_to_test...")
    subset = subset.rename(columns=key_mapping)

    # Stored as a DataFrame (not a plain dict of columns) so that low-cardinality
    # string columns (gene/guide ids, target names, chromosomes) can round-trip
    # through .uns as pandas categoricals -- both anndata and R's MuData package
    # preserve this encoding, and it's far more compact on disk than plain strings.
    return make_h5mu_safe_dataframe(subset)


def main(
    guide_inference, mudata_path, subset_for_cis=False, covariate_config=None, *, excluded_pairs_tsv=None
):
    print(f"Reading guide inference file from {guide_inference}...")
    guide_inference_df = pd.read_csv(guide_inference)
    guide_inference_df = _normalize_pairs_schema(guide_inference_df)

    print(f"Reading mudata file from {mudata_path}...")
    mudata = mu.read_h5mu(mudata_path)
    # The inference covariates are normally already here from mudata_concat.py.
    # For a user-supplied MuData that skipped that step, derive them now, while
    # the matrices are still whole: the cis subset below drops guides and genes,
    # and a depth re-derived from a narrowed matrix would be wrong.
    ensure_inference_covariates(mudata)

    if "gene" not in mudata.mod or "guide" not in mudata.mod:
        raise KeyError("Mudata file is missing 'gene' or 'guide' modality.")

    mudata.uns["pairs_to_test"] = build_pairs_to_test(
        guide_inference_df, mudata, excluded_pairs_tsv=excluded_pairs_tsv
    )
    # Resolve on the full guide/gene feature universe before cis feature subsetting.
    # Otherwise guide-count and guide-UMI covariates depend on tested-pair selection.
    materialize_shared_covariates(mudata, config=covariate_config)

    if subset_for_cis:
        print("Subsetting mudata for cis analysis...")
        pairs_to_test_df = pd.DataFrame(mudata.uns["pairs_to_test"])

        tested_guides = pairs_to_test_df["guide_id"].astype(str).unique()
        tested_genes = pairs_to_test_df["gene_id"].astype(str).unique()

        print(f"Subsetting to {len(tested_genes)} genes and {len(tested_guides)} guides")

        gene_subset_mask = mudata.mod["gene"].var_names.isin(tested_genes)
        if not gene_subset_mask.any():
            raise ValueError("No tested genes found in gene modality")

        guide_names = mudata.mod["guide"].var["intended_target_name"].astype(str)
        control_mask = guide_names.str.startswith("non-targeting|", na=False) | guide_names.eq("non-targeting")

        guide_subset_mask = mudata.mod["guide"].var["guide_id"].astype(str).isin(tested_guides) | control_mask
        if not guide_subset_mask.any():
            raise ValueError("No tested guides found in guide modality")

        rna_subset = mudata.mod["gene"][:, gene_subset_mask]
        grna_subset = mudata.mod["guide"][:, guide_subset_mask]

        # Genes and guides are subset here; cells are not, and must not be.
        #
        # The gene/guide asymmetry between the two methods is intended and
        # harmless. SCEPTRE runs on this cis subset, while PerTurbo fits every
        # gene so that one run yields the transcriptome-wide table as well: the
        # per-gene stage-one fits are independent at --num-factors 0, the size
        # factors come from the total_gene_umis obs column computed upstream
        # rather than from whichever genes are retained, and the local table is
        # Benjamini-Hochberg corrected over the requested pairs alone.
        #
        # The cell set is a different matter. It decides the CRT's null pool and
        # the stage-one baseline, so it has exactly one definition, upstream in
        # bin/mudata_concat.py (QC_require_assigned_guide), and both methods
        # inherit it. This step used to narrow it again to
        # `grna_subset.X.sum(axis=1) > 0`, which is what made SCEPTRE and
        # PerTurbo analyse different cells.
        mdata_dict = {
            "gene": rna_subset,
            "guide": grna_subset,
        }

        for mod in mudata.mod.keys():
            if mod not in mdata_dict:
                mdata_dict[mod] = mudata.mod[mod]

        mudata_new = mu.MuData(mdata_dict)
        mudata_new.uns = mudata.uns.copy()
        mudata_new.obs = mudata.obs.copy()
        mudata = mudata_new

    output_file = "mudata_inference_input.h5mu"
    print(f"Saving processed mudata to {output_file}...")
    # Both inference methods must condition on the same covariates, so write the
    # agreed set where both look: PerTurbo reads named modality columns, SCEPTRE
    # reads the top-level frame as colData.
    # The cis rebuild above explicitly carries top-level obs and uns forward.
    mudata.write(output_file)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Process mudata and add guide_inference to uns."
    )
    parser.add_argument(
        "guide_inference", type=str, help="Path to the input inference file"
    )
    parser.add_argument("mudata_path", type=str, help="Path to the input MuData file")
    parser.add_argument(
        "--excluded-pairs-tsv",
        help="Write unmatched input records and reasons to a new TSV file.",
    )
    parser.add_argument(
        "--subset_for_cis",
        action="store_true",
        help="Subset mudata to only genes found in pairs_to_test for cis analysis",
    )
    for option in ("mito", "batch", "ribo", "detected-genes", "guide-count", "guide-umis"):
        parser.add_argument(f"--cov-{option}", choices=("true", "false"), default=None)
    parser.add_argument("--cov-custom", default="auto")

    args = parser.parse_args()
    config = covariate_config_from_flags(
        args.cov_mito,
        args.cov_batch,
        args.cov_ribo,
        args.cov_detected_genes,
        args.cov_guide_count,
        args.cov_guide_umis,
        args.cov_custom,
    )
    main(
        args.guide_inference, args.mudata_path, args.subset_for_cis, config,
        excluded_pairs_tsv=args.excluded_pairs_tsv,
    )

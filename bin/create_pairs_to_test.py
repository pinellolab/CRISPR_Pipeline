#!/usr/bin/env python
import argparse
import re
import pandas as pd
import numpy as np
from gtfparse import read_gtf
import mudata as mu
from intended_target_key_utils import annotate_intended_target_groups


ENSEMBL_VERSION = re.compile(r"^(ENS[A-Z]*G\d+)\.\d+$", re.IGNORECASE)


def normalize_chromosome(value):
    """Return a chromosome key that is insensitive to a leading 'chr' prefix."""
    if pd.isna(value):
        return None
    chromosome = str(value).strip()
    if chromosome.lower().startswith("chr"):
        chromosome = chromosome[3:]
    return chromosome.upper()


def normalize_gene_identifier(value):
    """Remove an Ensembl version suffix while preserving symbols and missing values."""
    if pd.isna(value):
        return None
    identifier = str(value).strip()
    match = ENSEMBL_VERSION.match(identifier)
    return match.group(1) if match else identifier


def prepare_gene_reference(gtf):
    """Return one gene record with a strand-aware transcription start site."""
    required = {
        'feature',
        'gene_id',
        'seqname',
        'start',
        'end',
        'strand',
    }
    missing = sorted(required.difference(gtf.columns))
    if missing:
        raise ValueError(f"GTF is missing required columns: {', '.join(missing)}")

    genes = gtf.loc[gtf['feature'].eq('gene')].copy()
    if genes.empty:
        raise ValueError("GTF contains no gene features")

    invalid_strand_mask = ~genes['strand'].isin(['+', '-'])
    if invalid_strand_mask.any():
        invalid_strands = sorted(
            genes.loc[invalid_strand_mask, 'strand']
            .astype('string')
            .fillna('<missing>')
            .unique()
        )
        raise ValueError(
            "Gene features require '+' or '-' strand values; found: "
            + ', '.join(invalid_strands)
        )

    genes['start'] = pd.to_numeric(genes['start'], errors='raise')
    genes['end'] = pd.to_numeric(genes['end'], errors='raise')
    genes['gene_id'] = genes['gene_id'].map(normalize_gene_identifier)
    if genes['gene_id'].isna().any() or genes['gene_id'].eq('').any():
        raise ValueError("GTF gene features require non-empty gene_id attributes")
    if 'gene_name' not in genes:
        genes['gene_name'] = pd.NA
    genes['transcription_start'] = np.where(
        genes['strand'].eq('-'),
        genes['end'],
        genes['start'],
    )
    genes['chromosome_key'] = genes['seqname'].map(normalize_chromosome)
    genes = genes.drop_duplicates('gene_id').copy()
    genes.set_index('gene_id', inplace=True)
    return genes


def build_gene_target_lookup(gene_reference):
    """Map stable gene IDs and unambiguous gene names to normalized gene IDs."""
    lookup = {gene_id: gene_id for gene_id in gene_reference.index.astype(str)}
    names = gene_reference['gene_name'].dropna().astype(str).str.strip()
    names = names[names.ne('')]
    unique_names = names[~names.duplicated(keep=False)]
    lookup.update(
        {
            gene_name: str(index)
            for index, gene_name in unique_names.items()
        }
    )
    return lookup


def guide_within_intended_interval(
    guide_chr,
    guide_start,
    guide_end,
    target_chr,
    target_start,
    target_end,
):
    """Return whether the complete guide interval lies in its intended interval."""
    coordinates = (guide_start, guide_end, target_start, target_end)
    if any(pd.isna(value) for value in coordinates):
        return False
    if normalize_chromosome(guide_chr) != normalize_chromosome(target_chr):
        return False
    try:
        guide_start, guide_end, target_start, target_end = map(float, coordinates)
    except (TypeError, ValueError):
        return False
    return target_start <= guide_start <= guide_end <= target_end


def add_declared_gene_target(
    candidates,
    gene_reference,
    gene_target_lookup,
    target_name,
    guide_chr,
    guide_start,
    guide_end,
    target_chr,
    target_start,
    target_end,
):
    """Include a declared gene target when its guide lies in the target interval."""
    if not guide_within_intended_interval(
        guide_chr,
        guide_start,
        guide_end,
        target_chr,
        target_start,
        target_end,
    ):
        return candidates

    target_identifier = normalize_gene_identifier(target_name)
    target_gene_id = gene_target_lookup.get(target_identifier)
    if target_gene_id is None or target_gene_id in candidates.index:
        return candidates
    return pd.concat([candidates, gene_reference.loc[[target_gene_id]]])


def select_genes_within_distance(gene_reference, guide_chr, guide_start, limit):
    """Select genes whose strand-aware TSS is within ``limit`` of a guide."""
    guide_chromosome_key = normalize_chromosome(guide_chr)
    candidates = gene_reference[
        gene_reference['chromosome_key'] == guide_chromosome_key
    ].copy()
    candidates['distance_from_guide'] = np.abs(
        candidates['transcription_start'] - guide_start
    )
    return candidates.loc[candidates['distance_from_guide'] <= limit].copy()


def main(limit, mudata_path, input_gtf):
    mudata = mu.read(mudata_path)
    guide_data = annotate_intended_target_groups(mudata.mod['guide'].var)
    
    # Load GTF
    df_gtf_refseq = read_gtf(input_gtf).to_pandas()
    gene_reference = prepare_gene_reference(df_gtf_refseq)
    gene_target_lookup = build_gene_target_lookup(gene_reference)
    
    final_candidates_list = []
    for (
        guide_id,
        target_name,
        target_chr,
        target_start,
        target_end,
        target_key,
        guide_chr,
        guide_start,
        guide_end,
    ) in guide_data[
        [
            'guide_id',
            'intended_target_name',
            'intended_target_chr',
            'intended_target_start',
            'intended_target_end',
            'intended_target_key',
            'guide_chr',
            'guide_start',
            'guide_end',
        ]
    ].values:
        if limit is None:
            # Use all genes from mudata for unlimited mode
            gene_df = pd.DataFrame({'guide_id': guide_id,
                                    'gene_id': list(mudata['gene'].var_names),
                                    'intended_target_name': target_name,
                                    'intended_target_chr': target_chr,
                                    'intended_target_start': target_start,
                                    'intended_target_end': target_end,
                                    'intended_target_key': target_key,
                                    'pair_type': 'discovery'})
            final_candidates_list.append(gene_df)
        else:
            # Use distance-based filtering
            final_candidates = select_genes_within_distance(
                gene_reference,
                guide_chr,
                guide_start,
                limit,
            )
            final_candidates = add_declared_gene_target(
                final_candidates,
                gene_reference,
                gene_target_lookup,
                target_name,
                guide_chr,
                guide_start,
                guide_end,
                target_chr,
                target_start,
                target_end,
            )
            final_candidates['guide_id'] = guide_id
            final_candidates['intended_target_name'] = target_name
            final_candidates['intended_target_chr'] = target_chr
            final_candidates['intended_target_start'] = target_start
            final_candidates['intended_target_end'] = target_end
            final_candidates['intended_target_key'] = target_key
            final_candidates['pair_type'] = 'discovery'
            final_candidates.reset_index(inplace=True)
            final_candidates_list.append(
                final_candidates[
                    [
                        'guide_id',
                        'gene_id',
                        'intended_target_name',
                        'intended_target_chr',
                        'intended_target_start',
                        'intended_target_end',
                        'intended_target_key',
                        'pair_type',
                    ]
                ].copy()
            )
    
    final_candidates_df = pd.concat(final_candidates_list, ignore_index=True)
    if final_candidates_df.empty:
        guide_namespaces = sorted(
            {
                str(value)
                for value in guide_data['guide_chr'].dropna().unique()
            }
        )
        gtf_namespaces = sorted(
            {
                str(value)
                for value in df_gtf_refseq['seqname'].dropna().unique()
            }
        )
        raise ValueError(
            "No guide-gene pairs were found. Check guide coordinates, the distance "
            "limit, and genome-build compatibility. Chromosome prefixes are "
            "normalized automatically. "
            f"Guide chromosomes: {guide_namespaces}; GTF chromosomes: {gtf_namespaces}"
        )
    final_candidates_df['gene_id'] = final_candidates_df['gene_id'].str.split('.').str[0]
    final_candidates_df = final_candidates_df.rename(columns={'gene_id': 'gene_name'})
    final_candidates_df = final_candidates_df[
        [
            'guide_id',
            'gene_name',
            'intended_target_name',
            'intended_target_chr',
            'intended_target_start',
            'intended_target_end',
            'intended_target_key',
            'pair_type',
        ]
    ]
    final_candidates_df.to_csv('pairs_to_test.csv', index=False)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Process GTF and guide data.")
    parser.add_argument('--limit', type=int, default=1000000, help='Limit for distance from guide. Use -1 for no limit.')
    parser.add_argument('mudata', type=str, help='Path to the input MuData file')
    parser.add_argument('input_gtf', type=str, help='Path to the input GTF file')
    
    args = parser.parse_args()
    limit = None if args.limit == -1 else args.limit
    main(limit, args.mudata, args.input_gtf)

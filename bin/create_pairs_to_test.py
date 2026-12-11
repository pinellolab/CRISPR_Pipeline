#!/usr/bin/env python
import argparse
import pandas as pd
import numpy as np
from gtfparse import read_gtf
import mudata as mu
from intended_target_key_utils import annotate_intended_target_groups


def normalize_chromosome(value):
    """Return a chromosome key that is insensitive to a leading 'chr' prefix."""
    if pd.isna(value):
        return None
    chromosome = str(value).strip()
    if chromosome.lower().startswith("chr"):
        chromosome = chromosome[3:]
    return chromosome.upper()


def prepare_gene_reference(gtf):
    """Return one gene record with a strand-aware transcription start site."""
    required = {
        'feature',
        'gene_id',
        'gene_name',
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
    genes['transcription_start'] = np.where(
        genes['strand'].eq('-'),
        genes['end'],
        genes['start'],
    )
    genes['chromosome_key'] = genes['seqname'].map(normalize_chromosome)
    genes = genes.drop_duplicates('gene_name').copy()
    genes.set_index('gene_name', inplace=True)
    return genes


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

"""Read one analysis from an OpenGWAS Store Release (ogquery) into a GWAS TSV for extract_regions_from_ogquery.R.

Only the analysis's observed associations are read: a reference completed release also holds imputed values, and GP map
imputes for itself. Writes CHR BP EA OA BETA SE P EAF, plus N where the release has a per association sample size.
EA is the effect allele (format 0.3.x) or ALT (0.4.x). P is floored at 1e-300 where it underflows.
Exits with code 2 if the release or analysis can't be read.
"""
import json
import os
import sys

import click
import numpy as np
import pandas as pd

supported_format_versions = ('0.3.', '0.4.')
p_value_floor = 1e-300


def stop(message):
    print(f'Error: {message}', file=sys.stderr)
    sys.exit(2)


@click.command(name='Read an ogquery analysis')
@click.option('--release', help='Store Release directory (holds manifest.json and analyses.tsv)', required=True)
@click.option('--analysis', help='analysis_id to read', required=True)
@click.option('--out', help='Output .tsv file (gzipped if it ends in .gz)', required=True)
def main(release, analysis, out):
    manifest_file = os.path.join(release, 'manifest.json')
    if not os.path.isfile(manifest_file):
        stop(f'{release} is not a Store Release: no manifest.json')
    with open(manifest_file) as fh:
        manifest = json.load(fh)
    format_version = str(manifest.get('format_version', ''))
    if not format_version.startswith(supported_format_versions):
        stop(f'{release} has format_version {format_version}, which is not supported (0.3.x or 0.4.x)')

    from ogquery.analyses import UnknownAnalysisError
    from ogquery.facade import query_release
    from ogquery.release import open_release

    store_release = open_release(release)
    with query_release(store_release) as query:
        try:
            result = query.analysis(analysis, observed_only=True)
        except UnknownAnalysisError:
            stop(f'analysis {analysis} is not in {release}')
        variant_axis = store_release.variant_axis(aliases=False)
        variant_space = result.variant_space if result.variant_space is not None else variant_axis.index_space
        variants = variant_axis.identity_by_indices(result.variant_index, expect_space=variant_space)

        if 'alt' in variants:
            effect_allele, other_allele = variants['alt'], variants['ref']
        else:
            effect_allele, other_allele = variants['effect_allele'], variants['other_allele']

        p_values = np.asarray(result.statistics.pval, dtype='float64').copy()
        underflowed = ~np.isnan(p_values) & ~(p_values >= p_value_floor)
        p_values[underflowed] = p_value_floor

        gwas = pd.DataFrame({
            'CHR': np.asarray(variants['chromosome']).astype(str),
            'BP': np.asarray(variants['position']).astype('int64'),
            'EA': np.asarray(effect_allele).astype(str),
            'OA': np.asarray(other_allele).astype(str),
            'BETA': result.statistics.beta,
            'SE': result.se,
            'P': p_values,
            'EAF': result.eaf,
        })
        if result.n is not None:
            gwas['N'] = result.n

    gwas = gwas.sort_values(['CHR', 'BP'], kind='stable')
    temp_file = out + '.tmp'
    compression = 'gzip' if out.endswith('.gz') else None
    gwas.to_csv(temp_file, sep='\t', index=False, compression=compression, float_format='%.6g', na_rep='NA')
    os.replace(temp_file, out)
    print(f'{analysis}: {len(gwas)} observed associations written to {out}')


if __name__ == '__main__':
    main()

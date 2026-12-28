import os
import shlex
import numpy as np
import pandas as pd
import subprocess
import sys

# No f-strings in this file: snakemake 7 rebuilds Python 3.12's f-string tokens with spaces between them, so
# f'{DIR}file' becomes ' DIR file '. Use str.format or + instead.
os.chdir('pipeline_steps')
TEST_RUN = os.getenv('TEST_RUN')
DATA_DIR = os.getenv('DATA_DIR')
RESULTS_DIR = os.getenv('RESULTS_DIR')

PIPELINE_VERSION = os.getenv('PIPELINE_VERSION') or 'current'
BLOCK_LIST = os.getenv('BLOCK_LIST') or ''
ALLOW_LIST = os.getenv('ALLOW_LIST') or ''

PIPELINE_METADATA = DATA_DIR + 'pipeline_metadata/'
STUDY_DIR = DATA_DIR + 'study/'
LD_BLOCK_DATA_DIR = DATA_DIR + 'ld_blocks/'
version_results_dir = os.path.join(RESULTS_DIR.rstrip(os.sep), PIPELINE_VERSION)
STATIC_WEB_DIR = os.path.join(version_results_dir, 'static_web') + os.sep
### INPUT DATA FILES
studies_to_process_file = PIPELINE_METADATA + 'studies_to_process.tsv'
studies_to_process = pd.read_csv(
    studies_to_process_file ,
    sep='\t',
    dtype={'cell_type': str, 'ensg': str}
)

if len(studies_to_process) == 0:
    print('No studies to process, exiting.')
    sys.exit()

if TEST_RUN:
    ld_blocks = pd.read_csv('../tests/data/ld_blocks.tsv', sep='\t')
else:
    ld_blocks = pd.read_csv('data/ld_blocks.tsv', sep='\t')

relevant_ancestries = np.isin(ld_blocks['ancestry'], studies_to_process['ancestry'].unique())
ld_blocks = ld_blocks[relevant_ancestries]
ld_blocks = ['{ld.ancestry}/{ld.chr}/{ld.start}-{ld.stop}'.format(ld=ld) for i, ld in ld_blocks.iterrows()]

extracted_studies = [s["extracted_location"] for i,s in studies_to_process.iterrows()]
extracted_study_pattern = '{study_location}extracted_snps.tsv'

### MEMORY RESERVATIONS (mem_mb), so the mem_mb cap in config.yaml throttles memory heavy jobs.
def file_size_mb(path, default_mb):
    try:
        return os.path.getsize(path) / 1e6
    except OSError:
        return default_mb

standardisation_pattern = LD_BLOCK_DATA_DIR + '{ld_block}/standardisation_complete'
imputation_pattern = LD_BLOCK_DATA_DIR + '{ld_block}/imputation_complete'
finemapping_pattern = LD_BLOCK_DATA_DIR + '{ld_block}/finemapping_complete'
coloc_pattern = LD_BLOCK_DATA_DIR + '{ld_block}/coloc_complete'
clustering_pattern = LD_BLOCK_DATA_DIR + '{ld_block}/clustering_complete'
compare_rare_pattern = LD_BLOCK_DATA_DIR + '{ld_block}/compare_rare_complete'

### OUTPUT DATA FILES
studies_processed_file = RESULTS_DIR + 'latest/studies_processed.tsv.gz'
traits_processed_file = RESULTS_DIR + 'latest/traits_processed.tsv.gz'
ld_blocks_to_process = PIPELINE_METADATA + 'updated_ld_blocks_to_colocalise.tsv'

def _under_version(*parts):
    return os.path.join(version_results_dir, *parts)

coloc_pairwise_results = _under_version('coloc_pairwise_results.tsv.gz')
coloc_clustered_results = _under_version('coloc_clustered_results.tsv.gz')
rare_results = _under_version('rare_results.tsv.gz')
study_extractions = _under_version('study_extractions.tsv.gz')
new_studies_processed = _under_version('studies_processed.tsv.gz')
new_traits_processed = _under_version('traits_processed.tsv.gz')
static_web_files_ready_file = os.path.join(STATIC_WEB_DIR.rstrip(os.sep), 'static_web_files_ready')
variant_annotation_complete_file = PIPELINE_METADATA + 'variant_annotation_complete'

studies_db_file = _under_version('studies.db')
associations_full_db_file = _under_version('associations_full.db')
associations_specific_db_file = _under_version('associations.db')
coloc_pairs_full_db_file = _under_version('coloc_pairs_full.db')
coloc_pairs_significant_db_file = _under_version('coloc_pairs.db')
ld_db_file = _under_version('ld.db')
gwas_upload_db_file = _under_version('gwas_upload.db')
create_dbs_done_file = _under_version('create_dbs_done')

latest_results_dir = os.path.join(RESULTS_DIR.rstrip(os.sep), 'latest')
latest_results_updated_file = _under_version('latest_results_updated')

backup_done_file = _under_version('backup_done')
sync_done_file = _under_version('sync_done')

block_list_arg = ' --block_list ' + shlex.quote(BLOCK_LIST) if BLOCK_LIST else ''
# allow list only cuts the compiled release; per-block steps keep every partner study in view
allow_list_arg = ' --allow_list ' + shlex.quote(ALLOW_LIST) if ALLOW_LIST else ''
# only the main (current) release updates latest/, which compile_results reads as its base
latest_results_targets = [latest_results_updated_file] if PIPELINE_VERSION == 'current' else []

rule all:
    input: expand(extracted_study_pattern, study_location=extracted_studies),
        ld_blocks_to_process,
        expand(imputation_pattern, ld_block=ld_blocks),
        expand(finemapping_pattern, ld_block=ld_blocks),
        expand(coloc_pattern, ld_block=ld_blocks),
        expand(clustering_pattern, ld_block=ld_blocks),
        expand(compare_rare_pattern, ld_block=ld_blocks),
        coloc_pairwise_results,
        coloc_clustered_results,
        rare_results,
        study_extractions,
        new_studies_processed,
        new_traits_processed,
        studies_db_file,
        associations_full_db_file,
        associations_specific_db_file,
        coloc_pairs_full_db_file,
        coloc_pairs_significant_db_file,
        ld_db_file,
        gwas_upload_db_file,
        create_dbs_done_file,
        static_web_files_ready_file,
        latest_results_targets

def extraction_mem_mb(wildcards, attempt):
    study_name = list(filter(bool, wildcards.study_location.split('/')))[-1]
    study = studies_to_process[studies_to_process.study_name == study_name].iloc[0]
    if study.data_format == 'summary_stats':
        mem_mb = 6000 + 16 * file_size_mb(study.study_location, 2000)
    elif study.data_format == 'ogquery':
        mem_mb = 24000
    else:
        mem_mb = 8000
    return int(mem_mb * attempt)

rule extract_regions_from_studies:
    params: lambda wildcards: list(filter(bool, wildcards.study_location.split("/")))[-1]
    output: extracted_study_pattern
    # averages 3-3.5 CPUs (mclapply(mc.cores = 10) bursts in common_extraction_functions.R and svg_helpers.R)
    threads: 4
    resources: mem_mb=extraction_mem_mb
    retries: 1
    run:
        study = studies_to_process[studies_to_process.study_name == str(params)]
        if (len(study) != 1): raise ValueError('More than 1 study found for {}'.format(str(params)))
        study = study.iloc[0]

        if study.data_format == 'opengwas':
            command = 'Rscript extract_regions_from_opengwas.R \
                --extracted_study_location {study.extracted_location} \
                --extracted_output_file {output}'.format(study=study, output=output)
        elif study.data_format == 'besd':
            command = 'Rscript extract_regions_from_besd.R \
                --extracted_study_location {study.extracted_location} \
                --extracted_output_file {output}'.format(study=study, output=output)
        elif study.data_format == 'tsv' and study.variant_type != 'common':
            command = 'Rscript extract_regions_from_rare_tsv.R \
                --extracted_study_location {study.extracted_location} \
                --extracted_output_file {output}'.format(study=study, output=output)
        elif study.data_format == 'summary_stats':
            command = 'Rscript extract_regions_from_summary_stats.R \
                --extracted_study_location {study.extracted_location} \
                --extracted_output_file {output}'.format(study=study, output=output)
        elif study.data_format == 'ogquery':
            command = 'Rscript extract_regions_from_ogquery.R \
                --extracted_study_location {study.extracted_location} \
                --extracted_output_file {output}'.format(study=study, output=output)
        else:
            raise ValueError('Cant ingest unknown data format: {}'.format(study.data_format))

        subprocess.run(command, shell=True)

rule organise_extracted_studies_into_ld_blocks:
    input: expand(extracted_study_pattern, study_location=extracted_studies)
    output: temporary(ld_blocks_to_process)
    threads: 1
    resources: mem_mb=16000
    shell:
        """
        Rscript organise_extracted_regions_into_ld_blocks.R --output_file {output}
        """

rule standardise_rule:
    name: 'standardise_per_ld_block'
    input: ld_blocks_to_process
    output: temporary(standardisation_pattern)
    retries: 1
    threads: 1
    resources: mem_mb=lambda wildcards, attempt: 4000 * attempt
    params:
        ld_dir=lambda wildcards, output: os.path.dirname(output[0])
    run:
        ld_blocks = pd.read_csv(ld_blocks_to_process, sep='\t')
        skip_block = len(ld_blocks[ld_blocks.data_dir == params.ld_dir]) == 0

        if skip_block:
            command = "mkdir -p $(dirname {output}) && touch {output}".format(output=output)
        else:
            ld_block = params.ld_dir.replace(LD_BLOCK_DATA_DIR, '')
            command = "Rscript standardise_studies_in_ld_block.R \
                --ld_block {ld_block} \
                --completed_output_file {output} \
                {block_list_arg}".format(ld_block=ld_block, output=output, block_list_arg=block_list_arg)
        subprocess.run(command, shell=True)


LD_REFERENCE_PANEL_DIR = DATA_DIR + 'ld_reference_panel_hg38/'

def ld_matrix_mb(wildcards):
    return file_size_mb(LD_REFERENCE_PANEL_DIR + wildcards.ld_block + '.unphased.vcor1.gz', 500)

def impute_mem_mb(wildcards, attempt):
    return int((1000 + 6 * ld_matrix_mb(wildcards)) * attempt)

rule:
    name: 'impute_per_ld_block'
    input: standardisation_pattern
    output: temporary(imputation_pattern)
    retries: 1
    # single threaded R: MKL threads made no difference to imputation or susie (measured)
    threads: 1
    resources: mem_mb=impute_mem_mb
    priority: 10
    params:
        ld_dir=lambda wildcards, output: os.path.dirname(output[0])
    run:
        ld_blocks = pd.read_csv(ld_blocks_to_process, sep='\t')
        skip_block = len(ld_blocks[ld_blocks.data_dir == params.ld_dir]) == 0

        if skip_block:
            command = "mkdir -p $(dirname {output}) && touch {output}".format(output=output)
        else:
            ld_block = params.ld_dir.replace(LD_BLOCK_DATA_DIR, '')
            command = "Rscript impute_studies_in_ld_block.R \
                --ld_block {ld_block} \
                --completed_output_file {output} \
                {block_list_arg}".format(ld_block=ld_block, output=output, block_list_arg=block_list_arg)
        subprocess.run(command, shell=True)

def finemap_mem_mb(wildcards, attempt):
    return int((2000 + 19 * ld_matrix_mb(wildcards)) * attempt)

rule finemap_rule:
    name: 'finemap_per_ld_block'
    input: imputation_pattern 
    output: temporary(finemapping_pattern)
    retries: 1
    threads: 1
    resources: mem_mb=finemap_mem_mb
    priority: 20
    params:
        ld_dir=lambda wildcards, output: os.path.dirname(output[0])
    run:
        ld_blocks = pd.read_csv(ld_blocks_to_process, sep='\t')
        skip_block = len(ld_blocks[ld_blocks.data_dir == params.ld_dir]) == 0

        if skip_block:
            command = "mkdir -p $(dirname {output}) && touch {output}".format(output=output)
        else:
            ld_block = params.ld_dir.replace(LD_BLOCK_DATA_DIR, '')
            command = "Rscript finemap_studies_in_ld_block.R \
                --ld_block {ld_block} \
                --completed_output_file {output} \
                {block_list_arg}".format(ld_block=ld_block, output=output, block_list_arg=block_list_arg)
        subprocess.run(command, shell=True)

def finemapped_studies_mb(wildcards):
    return file_size_mb(LD_BLOCK_DATA_DIR + wildcards.ld_block + '/finemapped_studies.tsv', 4) + 0.5

def coloc_results_mb(wildcards):
    return file_size_mb(LD_BLOCK_DATA_DIR + wildcards.ld_block + '/coloc_pairwise_results.tsv.gz', 100)

def coloc_mem_mb(wildcards, attempt):
    return int((2000 + 300 * finemapped_studies_mb(wildcards) ** 2 + 20 * coloc_results_mb(wildcards)) * attempt)

rule coloc_rule:
    name: 'coloc_per_ld_block'
    retries: 2
    threads: 1
    resources: mem_mb=coloc_mem_mb
    priority: 30
    input:
        finemap = finemapping_pattern
    output: temporary(coloc_pattern)
    params:
        ld_dir=lambda wildcards, output: os.path.dirname(output[0])
    run:
        ld_blocks = pd.read_csv(ld_blocks_to_process, sep='\t')
        skip_block = len(ld_blocks[ld_blocks.data_dir == params.ld_dir]) == 0

        if skip_block:
            command = "mkdir -p $(dirname {output}) && touch {output}".format(output=output)
        else:
            ld_block = params.ld_dir.replace(LD_BLOCK_DATA_DIR, '')
            command = "Rscript coloc_studies_in_ld_block.R \
                --ld_block {ld_block} \
                --completed_output_file {output} \
                {block_list_arg}".format(ld_block=ld_block, output=output, block_list_arg=block_list_arg)
        subprocess.run(command, shell=True)

def cluster_mem_mb(wildcards, attempt):
    return int((2000 + 120 * finemapped_studies_mb(wildcards) ** 2 + 12 * coloc_results_mb(wildcards)) * attempt)

rule clustering_rule:
    name: 'cluster_per_ld_block'
    retries: 1
    threads: 1
    resources: mem_mb=cluster_mem_mb
    priority: 40
    input:
        coloc = coloc_pattern
    output: temporary(clustering_pattern)
    params:
        ld_dir=lambda wildcards, output: os.path.dirname(output[0])
    run:
        ld_blocks = pd.read_csv(ld_blocks_to_process, sep='\t')
        skip_block = len(ld_blocks[ld_blocks.data_dir == params.ld_dir]) == 0

        if skip_block:
            command = "mkdir -p $(dirname {output}) && touch {output}".format(output=output)
        else:
            ld_block = params.ld_dir.replace(LD_BLOCK_DATA_DIR, '')
            command = "Rscript cluster_studies_in_ld_block.R \
                --ld_block {ld_block} \
                --completed_output_file {output} \
                {block_list_arg}".format(ld_block=ld_block, output=output, block_list_arg=block_list_arg)
        subprocess.run(command, shell=True)

rule compare_rare_rule:
    name: 'compare_rare_per_ld_block'
    retries: 2
    threads: 1
    resources: mem_mb=lambda wildcards, attempt: 8000 * attempt
    priority: 10
    input:
        standardisation = standardisation_pattern 
    output: temporary(compare_rare_pattern)
    params:
        ld_dir=lambda wildcards, output: os.path.dirname(output[0])
    run:
        ld_blocks = pd.read_csv(ld_blocks_to_process, sep='\t')
        skip_block = len(ld_blocks[ld_blocks.data_dir == params.ld_dir]) == 0

        if skip_block:
            command = "mkdir -p $(dirname {output}) && touch {output}".format(output=output)
        else:
            ld_block = params.ld_dir.replace(LD_BLOCK_DATA_DIR, '')
            command = "Rscript compare_rare_studies_in_ld_block.R \
                --ld_block {ld_block} \
                --completed_output_file {output}".format(ld_block=ld_block, output=output)
        subprocess.run(command, shell=True)

rule compile_results:
    input: expand(clustering_pattern, ld_block=ld_blocks), expand(compare_rare_pattern, ld_block=ld_blocks)
    threads: 1
    params:
        block_list_arg=block_list_arg,
        allow_list_arg=allow_list_arg,
    output:
        coloc_pairwise_results = coloc_pairwise_results,
        coloc_clustered_results = coloc_clustered_results,
        rare_results = rare_results,
        study_extractions = study_extractions,
        new_studies_processed = new_studies_processed,
        new_traits_processed = new_traits_processed
    shell:
        """
        mkdir -p $(dirname {output.coloc_pairwise_results})
        Rscript compile_results.R \
            --studies_to_process {studies_to_process_file} \
            --studies_processed {studies_processed_file} \
            --traits_processed {traits_processed_file} \
            --new_studies_processed_file {output.new_studies_processed} \
            --new_traits_processed_file {output.new_traits_processed} \
            --study_extractions_file {output.study_extractions} \
            --coloc_pairwise_results_file {output.coloc_pairwise_results} \
            --coloc_clustered_results_file {output.coloc_clustered_results} \
            --rare_results_file {output.rare_results} \
            {params.block_list_arg} \
            {params.allow_list_arg}

        #  rsync -Lavzh $RESULTS_DIR $BACKUP_DIR/results/ --exclude=".*"
         """

# rule backup_data_dir:
#     input: coloc_pairwise_results, coloc_clustered_results, rare_results, study_extractions
#     threads: 1
#     output: temporary(backup_done_file)
#     shell:
#         """
#         rsync -Lavzh --exclude='*cached*' $DATA_DIR/ld_blocks $BACKUP_DIR/data/
#         rsync -Lavzh $DATA_DIR/ld_reference_panel_hg38 $BACKUP_DIR/data/
#         rsync -Lavzh --ignore-missing-args $DATA_DIR/study $BACKUP_DIR/data/
#         touch {output}
#         """

# Annotates the compiled SNPs that are not yet in vep_annotations_hg38.tsv.gz, so create_db keeps them.
# Not in rule all, so its sentinel can't be left over from an earlier run
rule annotate_new_variants:
    input: study_extractions, rare_results, coloc_clustered_results
    threads: 4
    output: temporary(variant_annotation_complete_file)
    shell:
        """
        Rscript annotate_new_variants.R \
            --results_dir {version_results_dir} \
            --completed_output_file {output}
        """

rule create_results_db:
   input: coloc_pairwise_results, coloc_clustered_results, rare_results, study_extractions, new_studies_processed, new_traits_processed, variant_annotation_complete_file
   threads: 1
   output:
       studies_db_file = studies_db_file,
       associations_full_db_file = associations_full_db_file,
       associations_specific_db_file = associations_specific_db_file,
       coloc_pairs_full_db_file = coloc_pairs_full_db_file,
       coloc_pairs_significant_db_file = coloc_pairs_significant_db_file,
       ld_db_file = ld_db_file,
       gwas_upload_db_file = gwas_upload_db_file,
       create_dbs_done_file = temporary(create_dbs_done_file)
   shell:
       """
       Rscript create_db_from_results.R \
           --results_dir {version_results_dir} \
           --studies_db_file {studies_db_file} \
           --associations_full_db_file {associations_full_db_file} \
           --associations_specific_db_file {associations_specific_db_file} \
           --coloc_pairs_full_db_file {coloc_pairs_full_db_file} \
           --coloc_pairs_significant_db_file {coloc_pairs_significant_db_file} \
           --ld_db_file {ld_db_file} \
           --gwas_upload_db_file {gwas_upload_db_file} \
           --map_version {PIPELINE_VERSION} \
           --completed_output_file {output.create_dbs_done_file}
       """

rule create_static_web_files:
    input: studies_db_file, coloc_pairs_significant_db_file, associations_full_db_file, associations_specific_db_file, create_dbs_done_file
    threads: 1
    params:
        static_web_dir=STATIC_WEB_DIR,
        results_dir=version_results_dir,
    output: temporary(static_web_files_ready_file)
    shell:
        """
        Rscript create_static_web_files.R \
            --studies_db_file {studies_db_file} \
            --results_dir {params.results_dir} \
            --static_web_dir {params.static_web_dir} \
            --static_web_files_ready_file {output}
        """

# compile_results reads studies_processed and traits_processed from latest/, so only copy once everything else succeeded
rule update_latest_results:
    input:
        results = [coloc_pairwise_results, coloc_clustered_results, rare_results, study_extractions, new_studies_processed, new_traits_processed],
        static_web_files_ready = static_web_files_ready_file
    threads: 1
    params:
        latest_results_dir=latest_results_dir,
    output: temporary(latest_results_updated_file)
    shell:
        """
        mkdir -p {params.latest_results_dir}
        cp {input.results} {params.latest_results_dir}/
        touch {output}
        """

onsuccess:
    print('Yay!  Please look here:')
    print(coloc_pairwise_results)
    print(coloc_clustered_results)
    print(rare_results)
    print(study_extractions)

onerror:
    print(':(')

# Variant annotation

## Common variants
Variant annotation was performed for all variants used to generate the hg38 build LD reference panel using the Ensembl Variant Effect Predictor [VEP](https://www.ensembl.org/info/docs/tools/vep/index.html)

Variants were pulled from the UK Biobank imputed genotype TOPmed helper `.site.vcf.gz` files with filtering for inputation quality score and allele frequency as in `pull_hg38_sites.sh`. 

`update_varid.R` was used to reformat variant information to VEP ensembl input:\
`CHR POS_START POS_END REF/ALT STRAND NAME`\
All imputed variants are reported on the top strand (output file: `variant_info_hg38_forVEP.txt`). Variant name is in the format `chr_bp_A1_A2` with alleles ordered alphabetically.

`annotate_vep.sh` first extracts 9,847,840 variants used in the generation of the hg38 build LD reference panel (`variant_info_hg38_forVEP_runset.txt`) then calls `update_indelpositions.R` to update the chromosomal positions and ref/alt coding for short insertions and deletions as specified [here](https://www.ensembl.org/info/docs/tools/vep/vep_formats.html#default).

VEP was run with the parameters:

```
vep -i variant_info_hg38_forVEP_runset_posupdate.txt \
--cache \
--assembly GRCh38 \
--af_1kg \
--sift b \
--polyphen b \
--regulatory \
--show_ref_allele \
--symbol \
--protein \
--canonical \
--mane \
--biotype \
--check_ref \
--skipped_variants_file vep_skipped.txt \
--pick \
--no_stats \
--force_overwrite \
-v \
-o vep_variantannotations_hg38.txt
```

The `--pick` argument returns one consequence per variant as per the criteria described [here](https://www.ensembl.org/info/docs/tools/vep/script/vep_other.html#pick). Variants are preferentially annotated relative to the MANE select transcript, variant consequence can be ranked according to [this table](https://www.ensembl.org/info/genome/variation/prediction/predicted_data.html#consequences). The diagram below shows the location of each class of variant relative the transcript structure.

![](https://www.ensembl.org/info/genome/variation/prediction/consequences.svg)

## Rare variants
Rare variant annotation was performed for 1,679,940 WES variants with MAF < 1% and MAC > 5 in [Genebass](https://app.genebass.org/), extracted using the `pull_rarevarids_fromgenebass.py`

`format_rare_varids.sh` was used to reformat variant information to VEP ensembl input:\
`CHR POS_START POS_END REF/ALT STRAND NAME`\
All imputed variants are reported on the top strand. Variant name is in the format `chr_bp_A1_A2` with alleles ordered alphabetically. `update_indelpositions.R` was used to update the chromosomal positions and ref/alt coding for short insertions and deletions as previously.

VEP was run with the parameters:

```
vep -i genebass_rarevariant_info_hg38_forVEP_posupdate.txt \
--cache \
--assembly GRCh38 \
--af_1kg \
--sift b \
--polyphen b \
--regulatory \
--show_ref_allele \
--symbol \
--protein \
--canonical \
--mane \
--biotype \
--check_ref \
--skipped_variants_file vep_rare_skipped.txt \
--pick \
--no_stats \
--force_overwrite \
-v \
-o vep_rare_variantannotations_hg38.txt
```

## New variants (automated)
Since December 2026 the pipeline annotates new variants itself. After `compile_results.R`, the Snakemake rule `annotate_new_variants` runs `pipeline_steps/annotate_new_variants.R`, which collects the SNPs in `study_extractions.tsv.gz`, `rare_results.tsv.gz` and `coloc_clustered_results.tsv.gz` that are not yet in `vep_annotations_hg38.tsv.gz`, annotates them with VEP 112 and appends them to that file. The previous file is kept as `vep_annotations_hg38_previous.tsv.gz`, and each run's per-SNP status (annotated / annotated (both orientations passed) / skipped by VEP / not attempted) is logged to `pipeline_metadata/annotate_new_variants_log_<time>.tsv`. SNPs whose alleles aren't plain ACGT (D/I codes, hashed long alleles) are not attempted, and like the SNPs VEP skips, they are dropped by `create_db_from_results.R`.

The pipeline ID orders alleles alphabetically, so the reference allele isn't known: each SNP is written to the VEP input in both orientations (A1/A2 and A2/A1, with `to_vep_input()` coding indels as above), and `--check_ref` keeps the one that matches the reference. Insertions have no reference bases to check, so both orientations of an indel can pass. Then the row kept is the first of: the one with a population AF from the cache, the one with an rsID, the deletion. In a 1000-SNP spike this picked the same row as the existing annotations for all 116 common indels and 132 of 144 rare ones; the 12 wrong picks had the same gene and impact, and mostly read `inframe_deletion` where the existing row read `inframe_insertion`. These SNPs are logged as "annotated (both orientations passed)".

VEP is run offline with the flags above (in `pipeline_steps/vep_annotation_functions.R`), plus `--offline --cache --dir_cache {variant_annotation_dir} --cache_version 112 --fasta {fasta} --fork 4`. The program is in the pipeline image `mrcieu/genotype-phenotype-map:1.1.0` (`docker/Dockerfile`); the cache and FASTA are on disk:
* cache: Ensembl release 112 indexed cache `homo_sapiens_vep_112_GRCh38.tar.gz`, extracted to `{variant_annotation_dir}homo_sapiens/112_GRCh38/` (next to the 113 cache)
* FASTA: `{variant_annotation_dir}Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz`, the release 112 primary assembly recompressed with `bgzip`; VEP writes its `.fai` and `.gzi` indexes next to it on first use

GWAS uploads never run VEP: the worker only uses the annotation file synced to the upload server.

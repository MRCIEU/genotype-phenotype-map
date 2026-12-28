# Turning QTL summary statistics into BESDs

How to take a molecular QTL source (eQTL, sQTL, pQTL, methylation...) from whatever it was published as to files that
the pipeline can ingest. It is written for coding agents, but works for people too.

The result is one folder in `/local-scratch/data/hg38/` with, for each BESD, four files with the same name:
`NAME.besd` (betas and SEs), `NAME.epi` (probes: genes, introns or proteins), `NAME.esi` (SNPs) and `NAME.json`
(metadata). Each probe becomes one study.

| File | What it does |
| --- | --- |
| `format_qtl_to_esd.R` | Tables (tsv, csv, parquet, VCF...) to smr's text format. **Has a part to edit for each source** |
| `make_besd.sh` | That text format to BESDs |
| `lift_besd.py` | A BESD on GRCh37 to GRCh38, with its `.json` |
| `add_ensg_to_probes.py` | Adds ENSGs to intron probe ids that only have a gene name (for `lift_besd.py` output) |
| `check_besd.py` | Checks finished BESDs for the faults that past sources had |
| `besd.py`, `retired_ensgs.tsv` | Used by the scripts above |
| `sources.md` | What was done for each past source, and what was wrong with it |

## Rules

- **Do not rename or move BESDs that have been ingested.** The file name and probe ids make up the study name, so a
  changed name is a new study. For the same reason, get both right before the first ingestion.
- **Do not add a folder or a copy of a script per source.** Edit the marked part of `format_qtl_to_esd.R`, and record the
  source in `sources.md`. If a source needs something that others could need too, make it an option.
- Only ingest full summary statistics: every tested SNP, not just the significant ones.
- Do not trust the documentation of a source on its build, effect allele or scale. Check them in the data.
- Do not run `identify_studies_to_process.R` on the real data folder while a pipeline run is going: it overwrites
  `studies_to_process.tsv`.
- Ask the user when a source does not fit, for example if its effects have no direction, or if it has several versions of
  the same data. Do not choose for them silently.

## 1. Look at the source

Download to `/local-scratch/data/raw/SOURCE/` (a published BESD: `/local-scratch/data/hg37/SOURCE/`), and check the size
or checksum against the publisher's. Then find out, from the first rows and the README or paper:

- **Build** of the variants, and separately of the probe positions. UKB-PPP and BrainMeta had probes on GRCh37.
- **Effect allele**, and which allele the frequency is for.
- **Scale** of the betas: the pipeline needs them per allele, not per SD of genotype.
- **Direction**: tests such as THISTLE only give a P value, so their betas are not signed effects. Leave these out.
- **P**: it must be the two-sided nominal P of that beta. Not one-sided, adjusted, permuted or gene-level.
- **Which results** there are: cis only, trans only, or genome-wide. And if they were filtered on P.
- **Sample size** (per tissue or cell type if they differ), ancestry (the pipeline only has a EUR LD panel), tissue.
- **Layout**: a file per chromosome, tissue or probe, and how large it is once read.

For the GWAS Catalog, `https://www.ebi.ac.uk/gwas/rest/api/v2/studies?pubmed_id=...&size=500&page=0` lists the accessions with
their trait and sample size. Ask for one page at a time. Get the files over `ftp://`, with 6 connections at most: over
`https://` EBI drops many of them. Each folder has an `md5sum.txt`.

## 2. Pick the route

| The source is | Route |
| --- | --- |
| A table, VCF or parquet, on either build | [Tables](#3a-tables) |
| A BESD on GRCh37 | [BESD](#3b-besds-on-grch37) |
| A BESD on GRCh38 | Write the `.json`, then go to [Check](#4-check). If its SNP ids are not `chr:bp_A1_A2`, run `lift_besd.py --snps_already_grch38`. This also lifts the probe positions, so if those are on GRCh38 already, the script first needs an option for that |

Run everything from the repository root, inside the pipeline image:

```bash
image() {
  apptainer exec -B /local-scratch -B $(pwd) --env-file .env docker://mrcieu/genotype-phenotype-map:1.1.0 "$@"
}
besd=scripts/data_extraction/besd_formatting
```

## 3a. Tables

### The manifest

Write a tab-separated file with a row per input, for example `/local-scratch/data/tmp_processes/SOURCE/manifest.tsv`:

| Column | |
| --- | --- |
| `output` | Name of the BESD. Part of the study name, so keep it short and stable, as `cis-chr22` or `Liver-chr22` |
| `input` | File, or glob of files with the same columns. `.gz` and `.parquet` are read as they are |
| `command` | Instead of `input`: a shell command that prints the table with a header |
| `tissue`, `sample_size`, `cis_trans` | For the `.json`. `cis_trans` is `cis`, `trans` or `cis_trans` (genome-wide) |
| `cell_type` | Optional. Has to be in `cell_types` in `pipeline_steps/constants.R`. Reuse a label if it is the same population |
| `ancestry`, `category` | Optional, `EUR` and `continuous` if left out |
| `PROBE`, `ENSG`, `GENE`, `PROBE_CHR`, `PROBE_BP`, `STRAND` | Only for sources with a file per probe: rows with the same `output` go into the same BESD |

Each output is read into memory at once, so split what is large: by chromosome (a `command` with `awk` can do that), or for
genome-wide sources with a file per probe, into outputs of about 150 probes. A BESD has one sample size, so if it differs
between probes, put those with the same one together. Commands that worked before:

```bash
# VCF
(printf 'CHROM\tPOS\tREF\tALT\tGene\tBeta\n'; /home/bcftools/bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/Gene\t%INFO/Beta\n' FILE.vcf.gz)
# One chromosome of a large file
zcat FILE.tsv.gz | awk -F'\t' 'NR == 1 || $1 == "chr22"'
# A tar per probe, with a gz file per chromosome that each have a header
tar -xOf PROBE.tar --wildcards '*.gz' | zcat | awk 'NR == 1 || $1 != "CHROM"'
```

### The part to edit

At the top of `format_qtl_to_esd.R`:

- `columns` says which column of the source holds which field. The names on the left are the fields. Needed: `CHR`, `BP`,
  `EA` (effect allele), `OA`, `BETA`, `SE`, `PROBE`. Used if there: `EAF`, `P`, `ENSG`, `GENE`, `PROBE_CHR`, `PROBE_BP`,
  `STRAND`. Any other name is for your own use in `adapt_source`.
- `adapt_source` does what a column name cannot. It gets the table after renaming, and returns it. Often needed:

| The source has | `adapt_source` |
| --- | --- |
| `-log10(P)` | `dat[, P := 10^-LOG10P]` |
| A t statistic, but no SE | `dat[, SE := abs(BETA / T_STATISTIC)]` |
| A P value, but no SE | `dat[, SE := abs(BETA / qnorm(P / 2))]` |
| Betas per SD of genotype | ``dat[, `:=`(BETA = BETA / sqrt(2 * EAF * (1 - EAF)), SE = SE / sqrt(2 * EAF * (1 - EAF)))]`` |
| Variants as `chr1_123_A_G` | `dat[, c("CHR", "BP", "OA", "EA") := data.table::tstrsplit(VARIANT, "_", fixed = TRUE)]` |
| The distance to the probe | `dat[, PROBE_BP := BP - TSS_DISTANCE]` |
| Gene names in another file | `dat[genes, on = c(PROBE = "phenotype_id"), GENE := i.gene_name]` |

### What the script does with it

- Keeps SNPs and indels on chr1-22 with A/C/G/T alleles, a finite beta and a positive SE.
- With `--reference_build GRCh37`: lifts variants, and `PROBE_BP` if the source has it. Do not lift anything yourself.
- Orders the alleles alphabetically and flips `BETA` and `EAF` to match, with the pipeline's own `standardise_alleles`. SNP
  ids become `chr:bp_A1_A2`, as in the LD panel. The trans extraction needs these ids.
- Places each probe: the source's `PROBE_BP`, or else its gene's transcription start in `gene_info.tsv`, or else (cis only)
  the middle of its variants. Trans and genome-wide probes that cannot be placed are dropped, with a message.
- For cis, drops variants that are not on the probe's chromosome.
- Adds the ENSG to the probe id if it is not in there: that is how the pipeline links a study to its gene. So give `ENSG` for
  anything that is not named after its gene.
- Stops if `P` does not fit `BETA` and `SE`. This matters because **smr replaces the SE by `abs(beta) / z`, with z from P**. If
  the source's P is not the nominal two-sided P, leave `P` out of `columns`, and it is computed.
- Keeps the source's SEs for probes with a P < 1e-150. smr does not replace the SE below that, so with P from a t-test the SEs of
  such a probe would jump there: by 5 to 7% in the CSF proteins, and 4% in INTERVAL, which was ingested like that.

A missing `EAF` is fine: the pipeline takes it from the LD panel.

### Run it

Try the smallest output first, with a manifest of one row, and go through [Check](#4-check) before running the rest.

```bash
work=/local-scratch/data/tmp_processes/SOURCE
image Rscript $besd/format_qtl_to_esd.R --manifest $work/manifest.tsv --work_dir $work --reference_build GRCh38 --jobs 4
image bash $besd/make_besd.sh $work /local-scratch/data/hg38/SOURCE
```

Both skip outputs that are complete, so a run that was cut off can be restarted. To redo one, delete its `.flist` and
`.json` in `$work/flists`, and its files in the output folder. An output of 12 million rows takes about 2 minutes. Each job needs
about 0.6 GB of memory per million rows, so mind that with `--jobs`. Delete `$work/esd` once the BESDs are checked, it is large.

**For genome-wide or trans results**, add `--make-besd-dense` to `make_besd.sh`, which keeps everything. By default smr only keeps
SNPs within 2 Mb of the probe, SNPs within 1 Mb of one with P < 5e-8, and others with P < 1e-5. The pipeline extracts every LD
block with a P below the `p_value_threshold` of the study list, which is 1.5e-4 for most sources. So the default silently loses
most of those blocks: three CSF proteins had about 290 each, of which 0 to 2 had a P < 5e-8.

**A file per probe with genome-wide results** is a big job: per probe of 7 million variants, about 45 s to format, 35 s for smr
and 0.6 GB of text in `$work/esd`. Outputs run in parallel, but the probes of one output do not. So give each output its own work
folder, and delete its `esd` folder as soon as its BESD has been compared with the source. smr needs about 4 GB of memory.

## 3b. BESDs on GRCh37

```bash
image /opt/venv/bin/python $besd/lift_besd.py --input_prefix /local-scratch/data/hg37/SOURCE/chr22 \
  --output_prefix /local-scratch/data/hg38/SOURCE/chr22 --tissue "Brain (Meta)" --sample_size 2443 --cis_trans cis
```

- Do not use `smr --make-besd` or `--update-esi` for this. The first drops values from trans files, and neither handles
  inverted segments.
- `--probe_pattern` keeps the probes whose id matches a regex, `--drop_snp_pattern` drops SNPs, and `--effects_per_sd`
  rescales betas that are per SD of genotype.
- Lift files one by one with `xargs -P`, and keep one BESD per chromosome if the source has that. Merging them makes the
  extraction of each study slower.
- If the probe ids are introns without an ENSG, add those:

```bash
gencode=/local-scratch/data/hg37/gencode
image /opt/venv/bin/python $besd/add_ensg_to_probes.py --epi_files "/local-scratch/data/hg38/SOURCE/chr*.epi" \
  --gencode_gtfs $gencode/gencode.v37lift37.annotation.gtf.gz $gencode/gencode.v19.annotation.gtf.gz
```

## 4. Check

```bash
image /opt/venv/bin/python $besd/check_besd.py "/local-scratch/data/hg38/SOURCE/*.json"
```

Every `WARN` needs an explanation, which goes in `sources.md`:

| Warning | Usual cause |
| --- | --- |
| Few SNVs have the reference base of hg38 | The variants are on GRCh37 (then hg19 has about 100%) |
| Few probes are within 10 kb of their gene | The probe positions are on GRCh37, or the gene links are wrong |
| Few probes link to a gene | No ENSG in the probe id, or outdated ENSGs: see below |
| Slope of about 0 | Betas per SD of genotype: use `--effects_per_sd`, or the `adapt_source` line above |
| Betas with the same direction | Unsigned effects. Do not ingest these |
| Few SNPs with P > 0.05, or few SNPs in the window | Filtered on P, or merged from sources with different SNPs. Not full summary statistics |
| SNP ids are not `chr:bp_A1_A2` | Not made with these scripts, or positions written as `1.6e+07` |
| No allele frequencies | Fine if the source has none, but check the scale in its documentation |

The implied sample size should be near the real one if the trait was scaled to SD 1 (most QTL studies do). It is higher if
covariates explain part of the trait. If it is many times higher, look at the scale again.

Then compare a few probes with the source by hand, at least one with a strong signal and one lifted SNP. Remember that the
beta flips when the alleles are reordered:

```bash
image smr --beqtl-summary /local-scratch/data/hg38/SOURCE/chr22 --query 5e-8 --probe PROBE_ID --out /tmp/probe
```

**Genes from names.** If the source only has gene symbols, match them with `gene_info.tsv` by name, then through the ENSG that
GENCODE has for the symbol, and only then by alias. `gene_info.tsv` has no genes on chrX, so by alias an X-linked gene can end up
as another gene: `FHL1` is also an alias of `CFH`. Probes on chrX, chrY and chrM cannot be ingested.

**Genes that do not link.** `check_besd.py` counts them. Look up their ENSGs with a POST to
`https://rest.ensembl.org/archive/id`, which gives `is_current` and `possible_replacement`:
- Merged into another gene: add the pair to `retired_ensgs.tsv`.
- Current, but not in `gene_info.tsv`: it can be added there, if the user agrees. Never add a gene whose name is already in
  the file. A name that two rows share links to neither, so that would cut off studies that are linked now.
- Neither: leave it. The study is still ingested, without a gene.

## 5. Register

1. `pipeline_steps/data/study_sources.csv`: name, url and doi of the source, if it is new.
2. `pipeline_steps/constants.R`: new `cell_types`, if any.
3. `pipeline_steps/data/study_list.csv`: a row per folder, or per pattern of file names if they differ in one of the columns.

```csv
cis-chr*,gene_expression,SOURCE,besd,none,/local-scratch/data/hg38/SOURCE,EUR,GRCh38,1.5e-4,common,json,dense,FALSE,FALSE,
```

- `data_type` is one of `data_types` in `constants.R`, such as `gene_expression`, `splice_variant`, `protein` or `methylation`.
- `coverage` is `dense` if each region has (nearly) all of its SNPs, so that it can be imputed and finemapped. It is `sparse` if
  it only has the significant ones, as GoDMC. Trans results made with smr's windows are `dense`.
- `processing_complete` is `FALSE` until the source has been ingested.

Check it with a dry run in a scratch data folder. The new studies should be one per probe, with an `ensg`, and with the gene
and tissue in `trait_name`:

```bash
data=/local-scratch/projects/genotype-phenotype-map/data
dry=$(mktemp -d); mkdir $dry/pipeline_metadata $dry/study
for folder in $data/*; do
  [[ -e $dry/$(basename $folder) ]] || ln -s $folder $dry/
done
image env DATA_DIR=$dry/ Rscript pipeline_steps/identify_studies_to_process.R
grep SOURCE $dry/pipeline_metadata/studies_to_process.tsv | head
rm -r $dry  # only removes the links, not what they point to
```

## 6. Record it

Add the source to `sources.md`: where the data came from, the `columns` and `adapt_source` that were used, the numbers of
probes, and anything that was wrong with the data. Tell the user what was dropped and what is left to decide. Starting the
pipeline is up to them.

# Past sources

What was done for each source, so that it can be repeated or updated. See `README.md` for the scripts. The metadata of each
BESD (tissue, cell type, sample size) is in its `.json`.

Sources marked *retested* were made with older scripts of their own. The scripts in this folder were run on one of their
chromosomes, and gave the same betas and SEs, apart from up to 100 values per chromosome where the source lists a variant
twice. New runs would differ in this: SNPs on segments that are inverted between the builds are lifted correctly (0.3% of the
SNPs on Broadaway's chr22), rows with SE 0 are dropped, and gene names are the current ones.

## BrainMeta v2 (cis-sQTL, trans-sQTL, trans-eQTL)

- Qi et al., *Nat Genet* 2022, `10.1038/s41588-022-01154-4`. Cortex, 2,443 European individuals. Registered in December 2026.
- `https://yanglab.westlake.edu.cn/data/SMR/BrainMeta_{cis_sqtl,trans_sqtl,trans_eqtl}_summary.tar.gz`: BESDs on GRCh37,
  unpacked in `/local-scratch/data/hg37/BrainMeta-*/`. Output in `/local-scratch/data/hg38/BrainMeta-*/`.
- Made with `lift_besd.py --tissue "Brain (Meta)" --sample_size 2443` and, per set:

| Set | Options | Output | Probes |
| --- | --- | --- | --- |
| cis-sQTL | `--cis_trans cis --probe_pattern '^(?!ENSG)'` | `chrN` | 52,161 |
| cis-sQTL, THISTLE | `--cis_trans cis --probe_pattern '^ENSG'` | `thistle-chrN` | 9,301 |
| trans-sQTL | `--cis_trans trans --effects_per_sd --probe_pattern '^(?!ENSG)'` | `chrN` | 596 |
| trans-sQTL, THISTLE | `--cis_trans trans --probe_pattern '^ENSG' --drop_snp_pattern 'rs\d+_\d+'` | `thistle-chrN` | 53 |
| trans-eQTL | `--cis_trans trans --effects_per_sd` | `chrN` | 230 |

- Then `add_ensg_to_probes.py` on `chr*.epi` of both sQTL sets, with `--ensg_epi_files` set to the source's `.epi` files (the
  THISTLE probe ids are ENSGs) and the GENCODE v37lift37 and v19 files. With the ENSGs, 97% of the cis and 96% of the trans
  probes link to a gene. By name it was 82% and 77%.
- **THISTLE probes are not registered.** They test for any difference between the isoforms of a gene, so their betas have no
  direction. About 3,500 of the 12,400 cis-sQTL genes only have such a probe.
- **The trans betas were per SD of genotype**, except for THISTLE. The paper does not say so. As per allele effects their SEs
  would need 5,000 to 34,000 individuals.
- The trans files have every SNP within 1 Mb of loci with P < 5e-8, and scattered SNPs with P < 1e-5. Hence `dense`.
- In the trans-sQTL files of chr5, chr10 and chr19, the SEs are listed for other SNPs than the betas. The SEs fit the allele
  frequencies of the beta's SNPs. smr and `lift_besd.py` only use those.
- The trans-sQTL file of chr17 has a second set of SNPs for one THISTLE probe, with ids as `rs12046808_544372`.
- The intron positions in the probe ids are GRCh37.
- `retired_ensgs.tsv` leaves out the merges into `POLR2J4`, `FAM95B1` and `LINC00970`: `gene_info.tsv` has those genes under an
  older ENSG. 25 genes were added to `gene_info.tsv` for this source, from Ensembl 116.
- `brainMeta_trans_eqtl.*` and `dense_format/` in the trans-eQTL folder are an older lift that was never ingested.

## Broadaway liver eQTL

*Retested on chr22.*

- Broadaway et al., *AJHG* 2024, `10.1016/j.ajhg.2024.07.017`. Up to 1,183 European individuals, cis only. 19,064 genes.
- Zenodo record 20433104, `Liver_eQTL_Meta_Marginal_20240530.tar.gz` (1,965,696,758 bytes, MD5
  `f1fb76a91fe351fa965fd6859c2d291f`), also on `ftp://mohlkeanon:anon@rc-ns-ftp.its.unc.edu/`. Only the marginal results were
  used, not the conditional ones.
- GRCh37 tables per chromosome in `/local-scratch/data/raw/broadaway_liver/`. Output `Broadaway-eQTL/Liver-chrN`.
- `columns` are the ones that `format_qtl_to_esd.R` came with:

```r
columns <- c(
  CHR = "CHR", BP = "POS", EA = "EA", OA = "NEA", EAF = "EAF", BETA = "Beta", SE = "SE", P = "PVAL", PROBE = "ENSG",
  GENE = "GeneSymbol"
)
```

## DICE (blood and lung eQTL)

*Retested on chr22 of `B_CELL_NAIVE` and `DICE_LUNG_Mono_CD14`.*

- `https://dice-database.org/downloads`, unfiltered cis eQTLs per cell type, in `/local-scratch/data/raw/dice/`. Output `dice/`.
- Neither has allele frequencies. Both list untested SNPs with beta 0, which are dropped (20 to 30% of the rows).
- The ingested probes are at the start of their gene with strand `+`, whatever the strand. A new run would put those of genes on
  the minus strand at the other end.
- **Blood** (15 cell types, GRCh37 VCFs). There is no SE, but a t statistic. Betas are rounded to 2 decimals, and those that become 0.00 are dropped. The command is
  the VCF example in `README.md`, with all of these fields:

```r
columns <- c(
  CHR = "CHROM", BP = "POS", EA = "ALT", OA = "REF", BETA = "Beta", P = "Pvalue", PROBE = "Gene", GENE = "GeneSymbol",
  T_STATISTIC = "Statistic"
)
# in adapt_source
dat[, SE := abs(BETA / T_STATISTIC)]
```

- **Lung** (29 cell types, GRCh38 tables). Outputs are named `DICE_LUNG_{cell type}`. Sample sizes are the degrees of freedom of
  the t statistic plus 7 fitted parameters:

```r
columns <- c(
  CHR = "Chr", BP = "pos", EA = "alt", OA = "ref", BETA = "beta", SE = "se", P = "pvalue", PROBE = "gene",
  GENE = "gene_name"
)
```

- Blood labels that are not obvious: `MONOCYTES` is `Mono C` (classical), `M2` is `Mono NC` (non-classical), `B_CELL_NAIVE` is
  `B IN`, `CD4_NAIVE` and `CD8_NAIVE` are `CD4 NC` and `CD8 NC`. Lung labels are the names of the source files, shortened.

## INTERVAL (blood eQTL and sQTL)

*Retested on chr22 of both cis sets.*

- `https://zenodo.org/records/10354433`, 4,732 European individuals. GRCh38 tables per chromosome in
  `/local-scratch/data/interval/`. Output `interval-eQTL/` and `interval-sQTL/`.
- cis eQTL:

```r
columns <- c(
  CHR = "chr", BP = "pos_b38", EA = "effect_allele", OA = "other_allele", EAF = "af", BETA = "slope", SE = "slope_se",
  P = "pval_nominal", PROBE = "phenotype_id", TSS_DISTANCE = "tss_distance"
)
# in adapt_source
dat[, PROBE_BP := BP - TSS_DISTANCE]
```

- cis sQTL: the same, with `DISTANCE = "splicemid_distance"`, and genes from `INTERVAL_sQTL_phenotype_summary.tsv`. That has
  several genes for some introns, of which the first was used. The strand is the last character of the probe id:

```r
introns <- data.table::fread("INTERVAL_sQTL_phenotype_summary.tsv", select = c("phenotype_id", "gene_id", "gene_name"))
introns[, `:=`(ENSG = sub(",.*", "", gene_id), GENE = sub(",.*", "", gene_name))]
dat[introns, on = c(PROBE = "phenotype_id"), `:=`(ENSG = i.ENSG, GENE = i.GENE)]
dat[, `:=`(PROBE_BP = BP - DISTANCE, STRAND = sub(".*([+-])$", "\\1", PROBE))]
```

- **The ingested sQTL probe ids have no ENSG**, but the scripts here would add one. That would make them new studies, so rename the
  probes to the old ids if this source is ever rebuilt.
- The trans sets (`sparse`, only P < 1e-5) were made from `untargeted_trans/` with a script that is not in this repository.
- Known fault: for genes with a P < 1e-150 (156 of the 547 on chr22), the SEs of the variants with a higher P are up to 4% higher
  than in the source, and those of the others are not.
- Known fault: SNPs at round positions were written as `1.6e+07`, which smr read as position 1. This is one SNP in each of
  `cis-chr1` and the eQTL `trans`, and five in the sQTL `trans`.

## UKB-PPP (plasma proteins)

*Retested on chr19 and chr22 of one protein.*

- Sun et al., *Nature* 2023, `10.1038/s41586-023-06592-6`. 34,557 European individuals, genome-wide, 2,940 proteins.
- From Synapse, a tar per protein in `/local-scratch/data/ukb-ppp/raw/ukb.ppp.pGWAS/`. The proteins' genes are in
  `raw/metadata/protein.annotation/`. Output `ukb-ppp/european`, a dense BESD. The other ancestries (`ukb.ppp.*`) are in the same
  folder, but are not registered.
- `GENPOS` is GRCh38. **The position in `ID` is GRCh37**, so do not take it from there. A row per protein in the manifest, with
  `PROBE` (`A1BG:P04217:OID30771:v1`) and the tar command in `README.md`:

```r
columns <- c(
  CHR = "CHROM", BP = "GENPOS", EA = "ALLELE1", OA = "ALLELE0", EAF = "A1FREQ", BETA = "BETA", SE = "SE",
  LOG10P = "LOG10P"
)
# in adapt_source
dat[, P := 10^-LOG10P]
```

- The ingested probe ids have no ENSG: leave `ENSG` out and set `GENE`, `PROBE_CHR` and `PROBE_BP` to keep it so.
- The probe positions were GRCh37 at first. They were lifted in November 2026 (`*_backup.epi` are the originals).

## Western et al. CSF proteins

- Western et al., *Nat Genet* 2024, `10.1038/s41588-024-01972-8`. Cerebrospinal fluid, SomaScan 7k, up to 3,506 European
  individuals, genome-wide, 7.3 to 7.5 million variants. Registered in December 2026.
- GWAS Catalog `GCST90421033` to `GCST90428040`: 7,008 PLINK2 files on GRCh38, one per aptamer, in
  `/local-scratch/data/raw/csf_western2024/`. Output `Western-CSF-pQTL/01` to `48`, dense BESDs.
- A row per aptamer in the manifest, with `PROBE` (`10000_28`), `ENSG` and `GENE`:

```r
columns <- c(
  CHR = "chromosome", BP = "base_pair_location", EA = "effect_allele", OA = "other_allele",
  EAF = "effect_allele_frequency", BETA = "beta", SE = "standard_error", LOG10P = "neg_log_10_p_value"
)
# in adapt_source
dat[, P := 10^-LOG10P]
```

- **The sample size differs between proteins** (2,326 to 3,506, from the Catalog), so each BESD has proteins with the same one:
  01-23 have 3,506, 24-27 3,334, 28 3,283, 29 3,111, 30-35 2,721, 36-46 2,549, 47 2,498 and 48 2,326.
- The Catalog only gives the protein's name, and the aptamer if a name is there more than once (`(analyte X11591.43)`). The names
  are those of SomaLogic's 7k menu (`example_data_v4.1_plasma.adat` in `github.com/SomaLogic/SomaLogic-Data`), which has the
  aptamer, UniProt and gene symbol. The accessions are in the order of that menu, without exception.
  `proteins.tsv` in the raw data folder has the result, with the proteins that were left out, and `manifest.tsv` is what the
  BESDs were made from. Of the 867 proteins with a signal of |z| > 12, 68% have their strongest one within 1 Mb of their own gene,
  and 17% at `APOE`.
- Of the 7,008, 6,732 were made. Left out: 270 with a gene on chrX or chrY, three that are not human proteins, and three
  whose gene has no position.
- Aptamers for a protein complex have the ENSG of its first gene.
- `GCST90425870` (activated protein C) is one of the aptamers 3758-63 and 3758-68: the Catalog does not say which, so its
  probe id is `3758`.
- The SEs of the proteins with a P < 1e-150 were set to those of the source afterwards, as smr had only replaced a part of them.
  `format_qtl_to_esd.R` takes care of this since.
- Proteins whose gene is only on alternate contigs (such as `KIR2DS2` and `LILRA3`) are placed at a neighbouring gene and have
  no ENSG.

## GTEx proteins

- Fang et al., *Cell* 2026, `10.1016/j.cell.2026.12.001` (medRxiv `10.1101/2025.01.10.25320181`). TMT mass spectrometry of five
  GTEx tissues, cis only (1 Mb around the gene), GRCh38, variants from the v8 genomes. Registered in December 2026, as source `gtex_pqtl`.
- `https://gtexportal.org/home/downloads/egtex/proteomics`, folder `fang-paper`: `{tissue}.allpairs_nobsGE72.txt.gz` has every tested
  pair, and is PLINK `--linear` output. `pQTL_Input.*` are the proteins and covariates. Output `GTEx-pQTL/{tissue}-n{N}`.

| Tissue | Label | Highest N | Proteins | With a P < 5e-8 | With a P < 1.5e-4 |
| --- | --- | --- | --- | --- | --- |
| Colon | Colon Sigmoid | 129 | 6,164 | 208 | 1,517 |
| Heart | Heart Left Ventricle | 127 | 5,893 | 203 | 1,397 |
| Liver | Liver | 130 | 7,341 | 235 | 1,667 |
| Lung | Lung | 132 | 7,486 | 120 | 1,515 |
| Thyroid | Thyroid | 141 | 6,823 | 181 | 1,574 |

- **The sample size differs between proteins** (72 to 141), as not every protein was measured in every donor. So each tissue was first
  split into a file per N (304 in all), with N the number of donors with a value in `protein_normalized`. About two thirds of the
  proteins have the highest N of their tissue.
- `A1` is the effect allele and the minor one, so it is the reference allele for a quarter of the variants. There is no SE or allele
  frequency. The manifest has two columns of its own: `protein_file` (`protein_normalized`, which has the ENSGs) and
  `model_parameters`:

```r
columns <- c(
  VARIANT = "SNP", CHR = "CHR", BP = "BP", EA = "A1", N = "NMISS", BETA = "BETA", T_STATISTIC = "STAT",
  GENE = "gene_name"
)
# in adapt_source
dat[, c("REF", "ALT") := data.table::tstrsplit(VARIANT, "_", fixed = TRUE, keep = 3:4)]
dat[, OA := data.table::fifelse(EA == ALT, REF, ALT)]
dat[, SE := abs(BETA / T_STATISTIC)]
dat[, P := 2 * pt(-abs(T_STATISTIC), N - as.integer(dataset$model_parameters))]
proteins <- data.table::fread(dataset$protein_file, select = c("gene_name", "gene_id"))
dat[proteins, on = c(GENE = "gene_name"), PROBE := i.gene_id]
```

- P was computed again because the source's has 4 digits, and smr makes the SE from it: for a P near 1 that SE would be far off.
  `model_parameters` is the number of published covariates plus 4 (the intercept, the variant, and age and ischaemic time, which are
  not published): 11 for colon and thyroid, 12 for the others. This gives the source's P to within its rounding.
- **The donors are not all European**, as in the other GTEx sets: 11 to 16% per tissue are away from the main cluster on
  genotype PC1. The published results are of all donors, with 3 genotype PCs as covariates.
- Checked with the EUR LD panel, as the source has no frequencies (the only warning of `check_besd.py`): `A1` is its minor
  allele for 99.9% of the variants with a MAF < 0.4, and the slope of log(SE) on log(2f(1-f)) is -0.46. Of the best SNPs with a
  P < 5e-8 that are also an eQTL of the gene in GTEx v10, 94% (487 of 519) have the same direction.
- The SEs of strong signals are larger than the source's beta / t, as smr takes z from the P of a t-test with about 120 degrees of
  freedom: 6% at |t| = 5.5, 18% at 10, and 37% for the strongest one in liver (`ERAP2`). Betas and P are those of the source.
- 99 of the 33,707 studies (38 genes) do not link to a gene. Most are readthrough genes that are not in `gene_info.tsv`, and
  `PAXX` is there under its current ENSG, but the source has it as `C9orf142`.
- 396 rows were dropped because an insertion and a deletion at the same position get the same SNP id. The one with the lowest P was kept.

## Others

Brain-eMeta, BrainMeta cis-eQTL, deCODE, eQTLGen, GoDMC, GTEx eQTL and sQTL, and OneK1K were made before this folder had a script for them.

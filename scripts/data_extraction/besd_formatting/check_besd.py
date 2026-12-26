"""Check BESDs for the faults that past sources had, before they are ingested. See README.md for what each means.

A line starting with WARN needs an explanation before ingestion. Probes are sampled, so large files are quick too.
"""
import argparse
import glob
import json
import os
import random
import re
import sys

import numpy as np

from besd import AUTOSOMES, Besd, read_esi_line

PIPELINE_DATA_DIR = "/local-scratch/projects/genotype-phenotype-map/data"
CONSTANTS_FILE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../../pipeline_steps/constants.R")
NUM_SAMPLED_SNPS = 5000


class Report:
    warnings = 0

    def line(self, is_ok, text):
        self.warnings += not is_ok
        print("{:5}{}".format("ok" if is_ok else "WARN", text))


def read_gene_info(gene_info_file):
    """Returns the chromosome, start and stop of each ENSG, and all gene names and aliases."""
    genes, names = {}, set()
    with open(gene_info_file) as gene_info:
        columns = gene_info.readline().rstrip("\n").split("\t")
        for line in gene_info:
            row = dict(zip(columns, line.rstrip("\n").split("\t")))
            genes[row["ensembl_id"]] = (row["chr"], int(row["start"]), int(row["stop"]))
            names.update([row["gene"]] + row["gene_alias"].split(", "))
    return genes, names


def share_matching_reference(snps, fasta):
    """Share of SNVs that have the reference base of the fasta as one of their alleles."""
    with open(fasta + ".fai") as fai:
        index = {row[0]: [int(value) for value in row[1:5]] for row in (line.split("\t") for line in fai)}
    matches = 0
    with open(fasta, "rb") as bases:
        for chrom, _, bp, a1, a2, _ in snps:
            _, offset, line_bases, line_width = index["chr" + chrom]
            bases.seek(offset + (bp - 1) // line_bases * line_width + (bp - 1) % line_bases)
            matches += bases.read(1).decode().upper() in (a1, a2)
    return matches / len(snps)


def check_files(prefix, report):
    missing = [suffix for suffix in ("besd", "epi", "esi", "json") if not os.path.exists(prefix + "." + suffix)]
    if missing:
        report.line(False, "no .{}".format(", .".join(missing)))
        return None
    with open(prefix + ".json") as json_file:
        metadata = json.load(json_file)
    needed = [key for key in ("tissue", "sample_size", "ancestry", "cis_trans", "category") if not metadata.get(key)]
    report.line(not needed, "json: {}".format("no " + ", ".join(needed) if needed else json.dumps(metadata)))
    if metadata.get("cis_trans") not in ("cis", "trans", "cis_trans"):
        report.line(False, "json: cis_trans must be cis, trans or cis_trans")
    if metadata.get("cell_type"):
        with open(CONSTANTS_FILE) as constants:
            if '"{}"'.format(metadata["cell_type"]) not in constants.read():
                report.line(False, "json: cell_type is not in cell_types of pipeline_steps/constants.R")
    return metadata


def check_probes(besd, genes, names, report):
    ids = [row[1] for row in besd.epi]
    autosomal = sum(row[0] in AUTOSOMES for row in besd.epi)
    report.line(len(set(ids)) == len(ids), "{} probes, {} different ids".format(len(ids), len(set(ids))))
    report.line(autosomal == len(ids), "{} probes are on chr1-22 (the rest is skipped)".format(autosomal))

    ensgs = [(re.findall(r"ENSG\d+", probe_id) or [None])[-1] for probe_id in ids]
    by_ensg = sum(ensg in genes for ensg in ensgs)
    by_either = sum(ensg in genes or row[4] in names for ensg, row in zip(ensgs, besd.epi))
    report.line(by_either >= 0.9 * len(ids), "{:.1%} of probes link to a gene in gene_info by ENSG, {:.1%} by ENSG or "
                "name".format(by_ensg / len(ids), by_either / len(ids)))

    # Introns and peaks can be anywhere in or near their gene, so this is about its body rather than its start
    near = [
        row[0] == genes[ensg][0] and genes[ensg][1] - 10000 <= int(row[3]) <= genes[ensg][2] + 10000
        for ensg, row in zip(ensgs, besd.epi) if ensg in genes
    ]
    if near:
        near = np.mean(near)
        report.line(near >= 0.9, "{:.1%} of probes are within 10 kb of their gene on GRCh38".format(near))


def check_snps(snps, fasta_dir, report):
    ids = [snp[1] for snp in snps]
    report.line(len(set(ids)) == len(ids), "{} SNPs, {} different ids".format(len(ids), len(set(ids))))
    wrong = [snp for snp in snps if snp[1] != "{}:{}_{}_{}".format(snp[0], snp[2], *sorted(snp[3:5]))]
    report.line(not wrong, "{} SNP ids are not chr:bp_A1_A2 with sorted alleles{}".format(
        len(wrong), ", e.g. {} at {}:{}".format(wrong[0][1], wrong[0][0], wrong[0][2]) if wrong else ""))

    snvs = [snp for snp in random.sample(snps, min(4 * NUM_SAMPLED_SNPS, len(snps)))
            if snp[0] in AUTOSOMES and len(snp[3]) == len(snp[4]) == 1][:NUM_SAMPLED_SNPS]
    if snvs:
        shares = [share_matching_reference(snvs, os.path.join(fasta_dir, build)) for build in ("hg38.fa", "hg19.fa")]
        report.line(shares[0] > 0.98, "{:.1%} of SNVs have the reference base of hg38 ({:.1%} of hg19)".format(*shares))


def check_effects(besd, snps, metadata, num_probes, report):
    chrs = np.array([int(snp[0]) if snp[0] in AUTOSOMES else 0 for snp in snps])
    bps = np.array([snp[2] for snp in snps])
    freqs = np.array([float(snp[5]) if snp[5] not in ("NA", "") else np.nan for snp in snps])
    sampled = random.sample(range(len(besd.epi)), min(num_probes, len(besd.epi)))
    num_snps, bad_values, bad_rows = [], 0, 0
    one_sided, nonsignificant, present, slopes, implied_n = [], [], [], [], []
    for i in sampled:
        rows, betas, ses = besd.probe(i)
        num_snps.append(len(rows))
        bad_rows += not besd.has_consistent_rows(i)
        is_valid = np.isfinite(betas) & np.isfinite(ses) & (ses > 0)
        bad_values += int(np.sum(~is_valid))
        rows, betas, ses = rows[is_valid], betas[is_valid].astype(float), ses[is_valid].astype(float)
        if len(rows) < 100:
            continue
        z = betas / ses
        freq = freqs[rows]
        # Unsigned betas can also have been given a sign afterwards, that only says which allele is the minor one
        has_freq = np.isfinite(freq)
        minor_betas = betas[has_freq] * np.sign(0.5 - freq[has_freq])
        one_sided.append(max(abs(np.mean(effect > 0) - 0.5) for effect in (betas, minor_betas) if len(effect)) + 0.5)
        nonsignificant.append(np.mean(np.abs(z) < 1.96))
        bp = bps[rows]
        tested = np.sum((chrs == chrs[rows[0]]) & (bps >= bp.min()) & (bps <= bp.max()))
        present.append(len(rows) / tested)
        heterozygosity = 2 * freq * (1 - freq)
        usable = (heterozygosity > 0.1) & (np.abs(z) < 4)
        if np.sum(usable) >= 100:
            slopes.append(np.polyfit(np.log(heterozygosity[usable]), np.log(ses[usable]), 1)[0])
            implied_n.append(np.median(1 / (heterozygosity[usable] * ses[usable] ** 2)))

    print("     of {} sampled probes ({} with 100 SNPs or more):".format(len(sampled), len(one_sided)))
    report.line(min(num_snps) > 0, "SNPs per probe: min {}, median {:.0f}, max {}".format(
        min(num_snps), np.median(num_snps), max(num_snps)))
    report.line(bad_values == 0, "{} values without a finite beta and a positive SE".format(bad_values))
    report.line(bad_rows == 0, "{} probes with SEs listed for other SNPs than their betas".format(bad_rows))
    if not one_sided:
        return
    one_sided = np.median(one_sided)
    report.line(one_sided < 0.95, "share of betas with the same direction: median {:.2f} (1 means that they are "
                "unsigned)".format(one_sided))
    if metadata["cis_trans"] == "cis":
        nonsignificant, present = np.median(nonsignificant), np.median(present)
        report.line(nonsignificant > 0.5, "share of SNPs with P > 0.05: median {:.2f} (low means filtered by "
                    "P)".format(nonsignificant))
        report.line(present > 0.5, "share of the SNPs in the probe's window that it has: median {:.2f}".format(present))
    if not slopes:
        report.line(False, "no allele frequencies: cannot tell if betas are per allele")
        return
    slope = np.median(slopes)
    report.line(-0.8 < slope < -0.3, "slope of log(SE) on log(2f(1-f)): median {:.2f} (per allele betas give -0.5, "
                "per SD ones 0)".format(slope))
    print("     implied sample size: {:.0f} if the trait has SD 1, {} in the json".format(
        np.median(implied_n), metadata.get("sample_size")))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("besds", nargs="+", help="Globs of .json files, or BESD prefixes")
    parser.add_argument("--num_probes", type=int, default=200, help="Probes to sample per BESD")
    parser.add_argument("--fasta_dir", default=PIPELINE_DATA_DIR + "/liftover")
    parser.add_argument("--gene_info_file", default=PIPELINE_DATA_DIR + "/variant_annotation/gene_info.tsv")
    args = parser.parse_args()

    random.seed(1)
    genes, names = read_gene_info(args.gene_info_file)
    paths = [path for pattern in args.besds for path in sorted(glob.glob(pattern)) or [pattern]]
    prefixes = [re.sub(r"\.json$", "", path) for path in paths]
    report = Report()
    for prefix in prefixes:
        print("\n" + prefix)
        metadata = check_files(prefix, report)
        if metadata is None:
            continue
        besd = Besd(prefix)
        with open(prefix + ".esi") as esi_file:
            snps = [read_esi_line(line) for line in esi_file]
        report.line(besd.num_snps == len(snps), "{} SNPs in the .besd, {} in the .esi".format(besd.num_snps, len(snps)))
        check_probes(besd, genes, names, report)
        check_snps(snps, args.fasta_dir, report)
        check_effects(besd, snps, metadata, args.num_probes, report)
    print("\n{} BESDs checked, {} warnings".format(len(prefixes), report.warnings))
    sys.exit(report.warnings > 0)


if __name__ == "__main__":
    main()

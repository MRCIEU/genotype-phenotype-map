"""Lift an SMR BESD file from GRCh37 to GRCh38, and write its .json. See README.md.

Only the SNP rows are renumbered, so no value is lost: `smr --make-besd` would instead re-apply its own cis/trans
windows, which drops values from trans files. Betas and SEs are copied as they are, unless --effects_per_sd says that
they are per SD of genotype: the pipeline needs them per allele, so they are divided by sqrt(2f(1-f)).

SNPs that do not lift to the same chromosome, share a GRCh38 position and alleles with another SNP, or are indels on an
inverted segment, are dropped. SNVs on an inverted segment get complemented alleles. SNP ids become chr:bp_A1_A2 with
sorted alleles, as in the LD reference panel: the trans extraction clumps on them. A1/A2 keep the source order, so that
the betas keep their sign.
"""
import argparse
import json
import os
import re
import shutil

import numpy as np

from besd import AUTOSOMES, SPARSE_FORMAT, Besd, lift_positions, read_esi_line

PIPELINE_DATA_DIR = "/local-scratch/projects/genotype-phenotype-map/data"
COMPLEMENT = str.maketrans("ACGT", "TGCA")


def read_gene_starts(gene_info_file):
    gene_starts = {}
    with open(gene_info_file) as gene_info:
        columns = gene_info.readline().rstrip("\n").split("\t")
        for line in gene_info:
            row = dict(zip(columns, line.rstrip("\n").split("\t")))
            key = (row["gene"], row["chr"].replace("chr", ""))
            gene_starts[key] = min(int(row["start"]), gene_starts.get(key, int(row["start"])))
    return gene_starts


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input_prefix", required=True)
    parser.add_argument("--output_prefix", required=True)
    parser.add_argument("--probe_pattern", default="", help="Only keep probes whose id matches this regex")
    parser.add_argument("--drop_snp_pattern", help="Drop SNPs whose whole source id matches this regex")
    parser.add_argument("--effects_per_sd", action="store_true", help="The source betas are per SD of genotype")
    parser.add_argument("--snps_already_grch38", action="store_true", help="Only the probe positions are GRCh37")
    parser.add_argument("--tissue", required=True)
    parser.add_argument("--cell_type", help="One of cell_types in pipeline_steps/constants.R")
    parser.add_argument("--sample_size", type=int, required=True)
    parser.add_argument("--ancestry", default="EUR")
    parser.add_argument("--cis_trans", choices=["cis", "trans", "cis_trans"], required=True)
    parser.add_argument("--category", default="continuous")
    parser.add_argument("--liftover_dir", default=PIPELINE_DATA_DIR + "/liftover")
    parser.add_argument("--gene_info_file", default=PIPELINE_DATA_DIR + "/variant_annotation/gene_info.tsv")
    return parser.parse_args()


def main():
    args = parse_args()
    if os.path.exists(args.output_prefix + ".json"):
        print("Skipping {}: it already exists".format(args.output_prefix))
        return

    # 1. Read the wanted probes, and the SNPs that have a value for them
    besd = Besd(args.input_prefix)
    wanted_probes = [
        i for i, probe in enumerate(besd.epi)
        if re.search(args.probe_pattern, probe[1]) and probe[0].replace("chr", "") in AUTOSOMES
    ]
    if len(wanted_probes) == 0:
        print("Skipping {}: {} has no such probes".format(args.output_prefix, args.input_prefix))
        return
    has_value = np.zeros(besd.num_snps, dtype=bool)
    for i in wanted_probes:
        has_value[besd.probe(i)[0]] = True
    snps = []
    with open(args.input_prefix + ".esi") as esi_file:
        for row, line in enumerate(esi_file):
            if has_value[row]:
                chrom, source_id, bp, a1, a2, freq = read_esi_line(line)
                dropped = args.drop_snp_pattern and re.fullmatch(args.drop_snp_pattern, source_id)
                if chrom in AUTOSOMES and not dropped:
                    snps.append((chrom, bp, a1, a2, freq, row))

    # 2. Lift the SNPs, and number the kept ones by GRCh38 position
    if args.snps_already_grch38:
        lifted_bps, inverted = np.array([snp[1] for snp in snps]), np.zeros(len(snps), dtype=bool)
    else:
        lifted_bps, inverted = lift_positions([snp[0] for snp in snps], [snp[1] for snp in snps], args.liftover_dir)
    counts = {"snps_in": len(snps), "snps_unlifted": int(np.sum(lifted_bps == 0)), "snps_inverted": 0,
              "inverted_indels_dropped": 0, "duplicate_snps_dropped": 0}
    rows_by_id = {}
    lifted_alleles = {}
    for i, (chrom, _, a1, a2, _, _) in enumerate(snps):
        if lifted_bps[i] == 0:
            continue
        if inverted[i]:
            counts["snps_inverted"] += 1
            if len(a1) > 1 or len(a2) > 1:
                counts["inverted_indels_dropped"] += 1
                continue
            a1, a2 = a1.translate(COMPLEMENT), a2.translate(COMPLEMENT)
        lifted_alleles[i] = (a1, a2)
        snp_id = "{}:{}_{}_{}".format(chrom, lifted_bps[i], *sorted([a1, a2]))
        rows_by_id.setdefault(snp_id, []).append(i)
    kept = []
    for snp_id, rows_with_id in rows_by_id.items():
        if len(rows_with_id) > 1:
            counts["duplicate_snps_dropped"] += len(rows_with_id)
        else:
            i = rows_with_id[0]
            kept.append((int(snps[i][0]), int(lifted_bps[i]), snp_id, i))
    kept.sort()
    lifted_rows = np.full(besd.num_snps, -1, dtype=np.int64)
    lifted_rows[[snps[snp[3]][5] for snp in kept]] = np.arange(len(kept))
    counts["snps_out"] = len(kept)
    if args.effects_per_sd:
        kept_freqs = np.array([float(snps[snp[3]][4]) for snp in kept])

    # 3. Lift the probes. Those that do not lift take their gene's GRCh38 start
    epi_rows = [[besd.epi[i][0].replace("chr", "")] + besd.epi[i][1:] for i in wanted_probes]
    probe_bps, _ = lift_positions([row[0] for row in epi_rows], [int(row[3]) for row in epi_rows], args.liftover_dir)
    gene_starts = read_gene_starts(args.gene_info_file)
    counts.update({"probes_in": len(wanted_probes), "probes_from_gene_info": 0, "probes_unplaced": 0, "probes_empty": 0,
                   "values_in": 0, "values_out": 0})

    # 4. Copy each probe's betas and SEs to their new SNP rows
    epi_out, offsets_out = [], [0]
    rows_path, values_path = args.output_prefix + ".rows.tmp", args.output_prefix + ".values.tmp"
    with open(rows_path, "wb") as rows_file, open(values_path, "wb") as values_file:
        for i, epi_row, probe_bp in zip(wanted_probes, epi_rows, probe_bps):
            rows, betas, ses = besd.probe(i)
            counts["values_in"] += len(rows)

            if probe_bp == 0:
                probe_bp = gene_starts.get((epi_row[4], epi_row[0]), 0)
                if probe_bp == 0:
                    counts["probes_unplaced"] += 1
                    print("Dropped probe that cannot be placed: {}".format(" ".join(epi_row)))
                    continue
                counts["probes_from_gene_info"] += 1

            new_rows = lifted_rows[rows]
            order = np.argsort(new_rows, kind="stable")
            order = order[np.count_nonzero(new_rows < 0):]
            if len(order) == 0:
                counts["probes_empty"] += 1
                print("Dropped probe without lifted SNPs: {}".format(" ".join(epi_row)))
                continue
            new_rows, betas, ses = new_rows[order].astype("<u4"), betas[order], ses[order]
            if args.effects_per_sd:
                freqs = kept_freqs[new_rows]
                genotype_sds = np.sqrt(2 * freqs * (1 - freqs))
                betas, ses = (betas / genotype_sds).astype("<f4"), (ses / genotype_sds).astype("<f4")
            for array, out_file in ((new_rows, rows_file), (new_rows, rows_file), (betas, values_file),
                                    (ses, values_file)):
                array.tofile(out_file)
            offsets_out += [offsets_out[-1] + len(order), offsets_out[-1] + 2 * len(order)]
            counts["values_out"] += len(order)
            strand = epi_row[5] if epi_row[5] in ("+", "-") else "N"
            epi_out.append([epi_row[0], epi_row[1], "0", str(probe_bp), epi_row[4], strand])

    # 5. Write the lifted files. The .json marks a complete output, so it goes last
    header = np.full(16, -9, dtype="<i4")
    header[:4] = SPARSE_FORMAT, besd.header[1], len(kept), len(epi_out)
    with open(args.output_prefix + ".besd", "wb") as besd_file:
        header.tofile(besd_file)
        np.array([offsets_out[-1]] + offsets_out, dtype="<u8").tofile(besd_file)
        for path in (rows_path, values_path):
            with open(path, "rb") as part:
                shutil.copyfileobj(part, besd_file, 16 * 1024 * 1024)
            os.remove(path)
    with open(args.output_prefix + ".epi", "w") as epi_file:
        epi_file.writelines("\t".join(row) + "\n" for row in epi_out)
    with open(args.output_prefix + ".esi", "w") as esi_file:
        for chrom, bp, snp_id, i in kept:
            esi_file.write("{}\t{}\t0\t{}\t{}\t{}\t{}\n".format(chrom, snp_id, bp, *lifted_alleles[i], snps[i][4]))
    metadata = {"tissue": args.tissue, "cell_type": args.cell_type, "sample_size": args.sample_size,
                "ancestry": args.ancestry, "cis_trans": args.cis_trans, "category": args.category}
    with open(args.output_prefix + ".json", "w") as json_file:
        json.dump({key: value for key, value in metadata.items() if value is not None}, json_file, indent=2)
    print("{}: {}".format(args.output_prefix, json.dumps(counts)))


if __name__ == "__main__":
    main()

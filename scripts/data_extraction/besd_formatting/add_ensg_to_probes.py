"""Append its gene's ENSG to the LeafCutter probe ids of .epi files that only name the gene. See README.md.

Linking by name misses many genes, as old sources use names that have since changed. identify_studies_to_process.R reads
the ENSG from the probe id. Probe ids start with the intron, as chr1:14829:14970. The ENSG of a gene name comes from the
first of these that has the name for a gene within 5 kb of the intron: --ensg_epi_files, then each of --gencode_gtfs. An
ENSG that Ensembl has since merged into another gene (retired_ensgs.tsv) is replaced by that gene's. The probe id stays
as it is if there is no such gene, or more than one, or if it already has an ENSG.

Only the .epi files are rewritten: the .besd refers to the probes by their row.
"""
import argparse
import glob
import gzip
import os
import re
from collections import Counter, defaultdict

MAX_DISTANCE_FROM_GENE = 5000


def read_gencode_genes(gtf_file):
    """Returns the ENSGs of each gene name, and the position of each ENSG."""
    ensgs_by_name, positions = defaultdict(set), {}
    with gzip.open(gtf_file, "rt") as gtf:
        for line in gtf:
            columns = line.split("\t")
            # The probes are all on chr1-22, and GENCODE v19 has other ids (ENSGR...) for genes chrY shares with chrX
            if len(columns) < 9 or columns[2] != "gene" or columns[0] in ("chrX", "chrY", "chrM"):
                continue
            ensg = re.search(r'gene_id "(ENSG\d+)', columns[8]).group(1)
            ensgs_by_name[re.search(r'gene_name "([^"]+)"', columns[8]).group(1)].add(ensg)
            positions[ensg] = (columns[0], int(columns[3]), int(columns[4]))
    return ensgs_by_name, positions


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epi_files", required=True, help="Glob of the .epi files to change")
    parser.add_argument("--gencode_gtfs", required=True, nargs="+",
                        help="GENCODE .gtf.gz files on the build of the intron ids, preferred one first")
    parser.add_argument("--ensg_epi_files", default="",
                        help="Glob of .epi files of the same source with ENSGs as probe ids, if it has any")
    parser.add_argument("--retired_ensgs", default=os.path.join(os.path.dirname(__file__), "retired_ensgs.tsv"))
    args = parser.parse_args()

    with open(args.retired_ensgs) as retired_file:
        next(retired_file)
        current_ensgs = dict(line.rstrip("\n").split("\t") for line in retired_file)

    source_ensgs = defaultdict(set)
    for source_epi in glob.glob(args.ensg_epi_files):
        with open(source_epi) as epi_file:
            for line in epi_file:
                _, probe, _, _, gene, _ = line.rstrip("\n").split("\t")
                if probe.startswith("ENSG"):
                    source_ensgs[gene].add(probe.split(".")[0])
    name_sources = [source_ensgs]
    positions = defaultdict(list)
    for gtf_file in args.gencode_gtfs:
        ensgs_by_name, gtf_positions = read_gencode_genes(gtf_file)
        name_sources.append(ensgs_by_name)
        for ensg, position in gtf_positions.items():
            positions[ensg].append(position)

    counts = Counter()
    for epi_path in sorted(glob.glob(args.epi_files)):
        with open(epi_path) as epi_file:
            epi = [line.rstrip("\n").split("\t") for line in epi_file]
        for row in epi:
            counts["probes"] += 1
            if "ENSG" in row[1]:
                counts["already_have_ensg"] += 1
                continue
            chrom, intron_start, intron_stop = row[1].split(":")[:3]
            chrom = "chr" + chrom.replace("chr", "")
            nearby = set()
            for ensgs_by_name in name_sources:
                nearby = {
                    ensg for ensg in ensgs_by_name.get(row[4], ())
                    if any(gene_chrom == chrom and start - MAX_DISTANCE_FROM_GENE <= int(intron_stop)
                           and int(intron_start) <= stop + MAX_DISTANCE_FROM_GENE
                           for gene_chrom, start, stop in positions[ensg])
                }
                if len(nearby) > 0:
                    break
            nearby = {current_ensgs.get(ensg, ensg) for ensg in nearby}
            if len(nearby) == 1:
                row[1] = "{}:{}".format(row[1], nearby.pop())
                counts["ensg_added"] += 1
            else:
                counts["several_ensgs" if len(nearby) > 1 else "no_ensg_near_intron"] += 1
        with open(epi_path + ".tmp", "w") as epi_file:
            epi_file.writelines("\t".join(row) + "\n" for row in epi)
        os.replace(epi_path + ".tmp", epi_path)
    print("{}: {}".format(args.epi_files, dict(counts)))


if __name__ == "__main__":
    main()

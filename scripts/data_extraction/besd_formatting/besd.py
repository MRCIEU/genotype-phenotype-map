"""Reads SMR BESD files, and lifts GRCh37 positions to GRCh38. Shared by lift_besd.py and check_besd.py."""
import os
import subprocess
import tempfile

import numpy as np

SPARSE_FORMAT = 3
DENSE_FORMAT = 5
HEADER_BYTES = 64
AUTOSOMES = {str(chrom) for chrom in range(1, 23)}


class Besd:
    def __init__(self, prefix):
        path = prefix + ".besd"
        with open(prefix + ".epi") as epi_file:
            self.epi = [line.rstrip("\n").split("\t") for line in epi_file]
        self.header = np.fromfile(path, dtype="<i4", count=16)
        self.format, self.num_snps, num_probes = (int(self.header[i]) for i in (0, 2, 3))
        if self.format not in (SPARSE_FORMAT, DENSE_FORMAT):
            raise ValueError("{} has BESD format {}: rewrite it with smr --make-besd first".format(path, self.format))
        if num_probes != len(self.epi):
            raise ValueError("{} has {} probes, but its .epi has {}".format(path, num_probes, len(self.epi)))
        if self.format == DENSE_FORMAT:
            self.values = np.memmap(path, dtype="<f4", mode="r", offset=HEADER_BYTES,
                                    shape=(num_probes, 2, self.num_snps))
            return
        num_values = int(np.fromfile(path, dtype="<u8", count=1, offset=HEADER_BYTES)[0])
        self.offsets = np.fromfile(path, dtype="<u8", count=2 * num_probes + 1, offset=HEADER_BYTES + 8)
        self.offsets = self.offsets.astype(np.int64)
        rows_start = HEADER_BYTES + 8 + 8 * len(self.offsets)
        if os.path.getsize(path) != rows_start + 8 * num_values or self.offsets[-1] != num_values:
            raise ValueError("{} does not have the size its header describes".format(path))
        self.rows = np.memmap(path, dtype="<u4", mode="r", offset=rows_start, shape=num_values)
        self.values = np.memmap(path, dtype="<f4", mode="r", offset=rows_start + 4 * num_values, shape=num_values)

    def probe(self, i):
        """Returns the .esi rows, betas and SEs of the probe on .epi row i."""
        if self.format == DENSE_FORMAT:
            betas, ses = np.array(self.values[i])
            rows = np.flatnonzero(ses > 0)
            return rows, betas[rows], ses[rows]
        # A sparse BESD holds the SNP rows twice, for the betas and for the SEs. smr only reads the first
        start, middle, stop = self.offsets[2 * i:2 * i + 3]
        return tuple(np.array(part) for part in (
            self.rows[start:middle], self.values[start:middle], self.values[middle:stop]
        ))

    def has_consistent_rows(self, i):
        if self.format == DENSE_FORMAT:
            return True
        start, middle, stop = self.offsets[2 * i:2 * i + 3]
        return np.array_equal(self.rows[start:middle], self.rows[middle:stop])


def read_esi_line(line):
    """Returns chromosome (without chr), SNP id, position, A1, A2 and A1 frequency (as text, NA if there is none)."""
    chrom, snp_id, _, bp, a1, a2, freq = (line.rstrip("\n").split("\t") + ["NA"])[:7]
    return chrom.replace("chr", ""), snp_id, int(bp), a1.upper(), a2.upper(), freq


def lift_positions(chrs, bps, liftover_dir):
    """Returns the GRCh38 position (0 if it does not lift to the same chromosome) and strand of each position."""
    lifted_bps = np.zeros(len(chrs), dtype=np.int64)
    inverted = np.zeros(len(chrs), dtype=bool)
    with tempfile.TemporaryDirectory() as tmp_dir:
        grch37_bed = os.path.join(tmp_dir, "grch37.bed")
        grch38_bed = os.path.join(tmp_dir, "grch38.bed")
        with open(grch37_bed, "w") as bed:
            for i, (chrom, bp) in enumerate(zip(chrs, bps)):
                bed.write("chr{}\t{}\t{}\t{}\t0\t+\n".format(chrom, bp - 1, bp, i))
        subprocess.run(
            [
                os.path.join(liftover_dir, "liftOver"),
                grch37_bed,
                os.path.join(liftover_dir, "hg19ToHg38.over.chain.gz"),
                grch38_bed,
                os.path.join(tmp_dir, "unmapped.bed"),
            ],
            check=True,
            stderr=subprocess.DEVNULL,
        )
        with open(grch38_bed) as bed:
            for line in bed:
                chrom, _, end, i, _, strand = line.rstrip("\n").split("\t")
                if chrom == "chr{}".format(chrs[int(i)]):
                    lifted_bps[int(i)] = int(end)
                    inverted[int(i)] = strand == "-"
    return lifted_bps, inverted

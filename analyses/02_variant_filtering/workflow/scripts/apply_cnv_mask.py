"""Soft-mask CNV regions per clone.

Genotypes are left untouched. Records overlapping any clone's masked region get FORMAT/FT
(the VCF per-sample filter): "CNV" for the masked clones and "PASS" for every other sample,
plus INFO/CNV_MASKED with the number of masked clones. Records outside all masks carry no FT.
Records with no alt read in any clone (only possible in normals, or in removed samples) are
dropped, since they cannot be somatic in the retained clones.
"""

import subprocess
import sys
from collections import defaultdict

import numpy as np
from cyvcf2 import VCF, Writer

sys.stderr = open(snakemake.log[0], "w")

vcf = VCF(snakemake.input.bcf)
vcf.add_format_to_header({"ID": "FT", "Number": "1", "Type": "String",
                          "Description": "Sample filter: CNV = in a CNV-masked region of this clone"})
vcf.add_info_to_header({"ID": "CNV_MASKED", "Number": "1", "Type": "Integer",
                        "Description": "Number of clones with this site in a CNV-masked region"})
samples = vcf.samples
normals = {line.strip() for line in open(snakemake.input.normals) if line.strip()}
clone_cols = np.array([i for i, s in enumerate(samples) if s not in normals])
sample_idx = {s: i for i, s in enumerate(samples)}

# chrom -> list of (sample column, starts, ends), intervals 0-based half-open
masks = defaultdict(lambda: defaultdict(list))
with open(snakemake.input.bed) as f:
    for line in f:
        chrom, start, end, sample = line.rstrip("\n").split("\t")[:4]
        if sample not in sample_idx:
            raise ValueError(f"Mask BED sample {sample} not in VCF")
        masks[chrom][sample_idx[sample]].append((int(start), int(end)))
mask_index = {
    chrom: [(col, np.array([s for s, _ in sorted(iv)]), np.array([e for _, e in sorted(iv)]))
            for col, iv in by_sample.items()]
    for chrom, by_sample in masks.items()
}

def masked_columns(chrom, pos):
    cols = []
    for col, starts, ends in mask_index.get(chrom, ()):
        i = np.searchsorted(starts, pos - 1, side="right") - 1
        if i >= 0 and pos - 1 < ends[i]:
            cols.append(col)
    return cols

out = Writer(snakemake.output.vcf, vcf, mode="wz")
n_in = n_out = n_masked = 0
for v in vcf:
    n_in += 1
    ad = v.format("AD")
    if ad is None or not np.any(ad[clone_cols, 1] > 0):
        continue
    masked = masked_columns(v.CHROM, v.POS)
    if masked:
        n_masked += 1
        ft = np.array([b"PASS"] * len(samples), dtype="S4")
        ft[masked] = b"CNV"
        v.set_format("FT", ft)
        v.INFO["CNV_MASKED"] = len(masked)
    out.write_record(v)
    n_out += 1
out.close()

subprocess.run(["bcftools", "index", "--tbi", snakemake.output.vcf], check=True)
print(f"{n_in} records in, {n_out} written, {n_masked} with CNV-masked clones", file=sys.stderr)

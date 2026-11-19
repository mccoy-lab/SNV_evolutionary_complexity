#!/usr/bin/env python3
"""
Add a synthetic germline sample to the phylogeny VCF to root the tree (rule synthetic_germline)

Every site left after filtering is putatively somatic, so the donor's germline is homozygous reference at all records.
The synthetic sample is a confident 0/0 at every record:
  GT   0/0
  GQ   --gq
  PL   0 for 0/0 and --gq for every other genotype (one value per genotype of the record's alleles), so the PL
       gap to the next best genotype equals GQ
  DP   the median DP of the clones with a depth at the site (missing if none)
  AD   DP reads for REF, 0 for each ALT (missing if DP is)
Any other FORMAT field is left missing.

Reads an uncompressed VCF on stdin and writes it on stdout with the sample appended as the last column.
"""

import argparse
import statistics
import sys


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("--sample", default="synthetic_germline", help="name of the synthetic sample")
    a.add_argument("--gq", type=int, required=True, help="GQ of the synthetic sample, and the PL of its non-0/0 genotypes")
    args = a.parse_args()
    if args.gq < 0:
        sys.exit("--gq must be >= 0")

    out = sys.stdout
    n = 0
    for line in sys.stdin:
        if line.startswith("##"):
            out.write(line)
            continue
        if line.startswith("#CHROM"):
            cols = line.rstrip("\n").split("\t")
            if args.sample in cols[9:]:
                sys.exit(f"a sample is already named {args.sample}")
            out.write("\t".join(cols + [args.sample]) + "\n")
            continue

        f = line.rstrip("\n").split("\t")
        keys = f[8].split(":")
        n_alleles = 1 + len(f[4].split(","))
        dps = []
        if "DP" in keys:
            i = keys.index("DP")
            for s in f[9:]:
                v = s.split(":")
                if i < len(v) and v[i] not in (".", ""):
                    dps.append(int(v[i]))
        dp = round(statistics.median(dps)) if dps else None

        vals = []
        for k in keys:
            if k == "GT":
                vals.append("0/0")
            elif k == "GQ":
                vals.append(str(args.gq))
            elif k == "PL":
                vals.append(",".join(["0"] + [str(args.gq)] * (n_alleles * (n_alleles + 1) // 2 - 1)))
            elif k == "DP":
                vals.append("." if dp is None else str(dp))
            elif k == "AD":
                vals.append("." if dp is None else ",".join([str(dp)] + ["0"] * (n_alleles - 1)))
            else:
                vals.append(".")
        out.write(line.rstrip("\n") + "\t" + ":".join(vals) + "\n")
        n += 1
    print(f"synthetic_germline: added {args.sample} (0/0, GQ {args.gq}) to {n} records", file=sys.stderr)


if __name__ == "__main__":
    main()

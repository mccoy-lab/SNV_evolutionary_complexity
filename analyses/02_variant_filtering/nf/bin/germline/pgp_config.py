#!/usr/bin/env python3
"""Write the per-donor config of pGermlinePoly (ind, sex, age, annotations, clones)."""
import argparse
import json

import yaml

ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument("--donor", required=True)
ap.add_argument("--sex", required=True, choices=["M", "F"])
ap.add_argument("--age", type=float, default=0.0, help="years (0 if unknown)")
ap.add_argument("--annotations", required=True, help="INFO annotations of the EM prior, as JSON")
ap.add_argument("--clones", required=True, help="file with the VCF samples, one per line")
ap.add_argument("--out", required=True)
a = ap.parse_args()

clones = open(a.clones).read().split()
if len(clones) < 2:
    raise ValueError(f"pGermlinePoly needs at least two clones; {a.donor} has {len(clones)}")
with open(a.out, "w") as f:
    yaml.safe_dump({"ind": a.donor, "sex": a.sex, "age": a.age,
                    "annotations": json.loads(a.annotations), "clones": clones}, f, sort_keys=False)

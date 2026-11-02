"""Check configured normals / excluded libraries against the VCF and write the clone list."""

import subprocess
import sys

sys.stderr = open(snakemake.log[0], "w")

samples = subprocess.run(
    ["bcftools", "query", "-l", snakemake.input.vcf], check=True, capture_output=True, text=True
).stdout.split()
normals = dict(snakemake.params.normals)
exclude = dict(snakemake.params.exclude)

missing = [s for s in list(normals) + list(exclude) if s not in samples]
if missing:
    raise ValueError(
        f"Configured libraries not found in {snakemake.input.vcf}: {', '.join(missing)}\n"
        f"VCF samples: {', '.join(samples)}"
    )
overlap = set(normals) & set(exclude)
if overlap:
    raise ValueError(f"Libraries listed as both normal and excluded: {', '.join(sorted(overlap))}")

clones = [s for s in samples if s not in normals and s not in exclude]
if not clones:
    raise ValueError("No clones left after removing normals and excluded libraries")

with open(snakemake.output.clones, "w") as f:
    f.writelines(f"{s}\n" for s in clones)
with open(snakemake.output.normals, "w") as f:
    f.writelines(f"{s}\n" for s in samples if s in normals)
with open(snakemake.output.roles, "w") as f:
    f.write("sample\trole\tdetail\n")
    for s in samples:
        if s in normals:
            f.write(f"{s}\tnormal\t{normals[s]}\n")
        elif s in exclude:
            f.write(f"{s}\texcluded\t{exclude[s]}\n")
        else:
            f.write(f"{s}\tclone\t\n")

print(f"{len(clones)} clones, {len(normals)} normals, {len(exclude)} excluded", file=sys.stderr)

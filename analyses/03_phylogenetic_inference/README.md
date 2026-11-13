## Phylogenetic inference

This directory contains a snakemake pipeline to perform phylogenetic inference with [`CellPhy`](https://github.com/amkozlov/cellphy) using the SLURM-based parallelized configuration available [here](https://github.com/jzinno/cloudCellphy). 

### Getting CellPhy

`CellPhy` is included as a git submodule at [`cellphy/`](cellphy), pinned to commit [`3d2238e`](https://github.com/amkozlov/cellphy/commit/3d2238e582048245daf0f6dfedaf63238fa7b53d)

To clone the repository together with the submodule:

```bash
git clone --recurse-submodules https://github.com/mccoy-lab/SNV_evolutionary_complexity.git
```

If you have already cloned the repository, run this from the repository root:

```bash
git submodule update --init analyses/03_phylogenetic_inference/cellphy
```

This checks out the pinned commit. To confirm which commit is pinned and checked out:

```bash
git submodule status analyses/03_phylogenetic_inference/cellphy
```

### Running CellPhy

CellPhy is run on the per-donor phylogenetic input VCF produced by the `phylo_input` rule in [component 02](../02_variant_filtering):

```
analyses/02_variant_filtering/results/{donor}/phylo/{donor}.grch38.snv_pass.vcf.gz
```

This VCF has one record per `PASS` SNV site, contains only clones retained by the clonality filter, and carries per-clone `PL` genotype likelihoods. CellPhy's unphased genotype-likelihood model (`GT10+FO`) uses these likelihoods directly.

#### CLI command

```

/path/to/cellphy.sh FULL \
    -a \
    -p {donor} \
    -t {threads} \
    {donor}.grch38.snv_pass.vcf.gz

```

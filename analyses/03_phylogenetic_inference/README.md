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

CellPhy is run on the per-donor phylogenetic input VCF with a synthetic germline sample, produced by the `synthetic_germline` rule in [component 02](../02_variant_filtering):

```
analyses/02_variant_filtering/results/{donor}/phylo/{donor}.grch38.snv_pass.synthetic_germline.vcf.gz
```

This VCF is built in two steps:

- **`phylo_input`** writes `{donor}.grch38.snv_pass.vcf.gz`. It has one record per SNV site that passes both the SNV filters (`snv_filter`) and the read-level filter (`read_filter`), contains only clones retained by the clonality filter, and carries per-clone `PL` genotype likelihoods.
- **`synthetic_germline`** adds a `synthetic_germline` sample. Every remaining site is putatively somatic, so this sample is `0/0` at every record, with `PL` 0 for `0/0` and the configured GQ (99) for every other genotype.

CellPhy's unphased genotype-likelihood model (`GT10+FO`) uses these likelihoods directly.

#### CLI command

The `synthetic_germline` sample is passed as the outgroup. Note that `cellphy.sh` only passes `-o` to its plotting scripts (the support and mutation-map PDFs); RAxML-NG itself is not given an outgroup, so the tree files it writes (e.g., `.raxml.bestTree`) are unrooted.

```
/path/to/cellphy.sh FULL \
    -a \
    -o synthetic_germline \
    -p {donor} \
    -t {threads} \
    {donor}.grch38.snv_pass.synthetic_germline.vcf.gz
```

#### After CellPhy

`synthetic_germline` is only used for rooting. Root the best tree on it (e.g., `ape::root(tree, outgroup = "synthetic_germline", resolve.root = TRUE)` in R), then drop the `synthetic_germline` tip (e.g., `ape::drop.tip`), and use the VCF without it (`{donor}.grch38.snv_pass.vcf.gz`) for downstream analyses such as stochastic character mapping ([component 04](../04_stochastic_character_mapping)).

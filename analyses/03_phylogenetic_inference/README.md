## Phylogenetic inference

![Phylogenetic inference pipeline](03_phylogenetic_inference_pipeline.png)

Pipeline diagram made with [slitherFlow](https://github.com/mikemartinez99/slitherFlow).

This directory contains a Snakemake pipeline ([`smk/`](smk)) that infers two trees for each donor from the somatic SNVs that pass [component 02](../02_variant_filtering):

1. **ML tree (`ml`):** a [`CellPhy`](https://github.com/amkozlov/cellphy) maximum-likelihood search under the GT10 model, with bootstraps.
2. **MP tree (`mp`):** a maximum-parsimony topology from [`MPBoot`](https://github.com/diepthihoang/mpboot). CellPhy then fits the GT10 model and the branch lengths on that fixed topology.

Both trees are scored by CellPhy on the same genotype likelihoods under the same model, and compared with [Kishino–Hasegawa (KH)](https://link.springer.com/article/10.1007/BF02100115) and [Shimodaira–Hasegawa (SH)](https://doi.org/10.1093/oxfordjournals.molbev.a026201) tests.

### Contents

- [Phylogenetic inference](#phylogenetic-inference)
  - [Contents](#contents)
  - [Getting CellPhy, MPBoot and RAxML-NG](#getting-cellphy-mpboot-and-raxml-ng)
  - [Input](#input)
  - [Pipeline stages](#pipeline-stages)
  - [Outputs](#outputs)
  - [Running](#running)
  - [Conda environments](#conda-environments)

### Getting CellPhy, MPBoot and RAxML-NG

All three tools are git submodules:

| Submodule | Pinned commit | Used as |
|---|---|---|
| [`cellphy/`](cellphy) | [`3d2238e`](https://github.com/amkozlov/cellphy/commit/3d2238e582048245daf0f6dfedaf63238fa7b53d) | prebuilt RAxML-NG binary (`bin/raxml-ng-cellphy-linux`, `config['cellphy']['raxml']`) |
| [`mpboot/`](mpboot) | [`2864869`](https://github.com/diepthihoang/mpboot/commit/28648696ff3fe8dc61e47dafd3195538476384b2) | source, built by the pipeline (`rule: build_mpboot`) |
| [`raxml-ng/`](raxml-ng) | [`c6e3e1f`](https://github.com/amkozlov/raxml-ng/commit/c6e3e1f42597d9b167de1d887050df2994c9207b) (release 2.0.4) | source with its own submodules, built with VCF support by the pipeline (`rule: build_raxml_ng`); tree tests only |

To clone the repository together with the submodules:

```bash
git clone --recurse-submodules https://github.com/mccoy-lab/SNV_evolutionary_complexity.git   # also fetches RAxML-NG's own submodules
```

If you have already cloned the repository, run this from the repository root:

```bash
git submodule update --init --recursive analyses/03_phylogenetic_inference/cellphy analyses/03_phylogenetic_inference/mpboot analyses/03_phylogenetic_inference/raxml-ng
```

To confirm which commits are pinned and checked out:

```bash
git submodule status analyses/03_phylogenetic_inference
```

MPBoot is not on bioconda, so `rule: build_mpboot` compiles it with CMake into `smk/resources/bin/mpboot`.

Current RAxML-NG is needed only because the CellPhy fork (RAxML-NG 0.9.0) cannot write per-site log-likelihoods, which are needed to evaluate topology fits between CellPhy and MPBoot.

### Input

One `vcf.gz` per donor, with per-clone `GT:AD:DP:PL` and an outgroup sample (`config['outgroup']`) that is `0/0` at every site. Input paths are set in the config YAML as:

- **`config['input']['sample_sheet']`**: a CSV with columns `donor`, `vcf` and, optionally, `sex` (`M`, `F`, or `auto`/blank). See [`smk/samples.example.csv`](smk/samples.example.csv). Relative paths are read from `smk/`.
- **`config['input']['input_dir']`**: a directory laid out as `{input_dir}/{donor}/{donor}.vcf.gz`. Every donor with a `vcf.gz` file is run.

When sex is inferred (`auto`), it follows Sequoia: female when the mean depth at the chrX/chrY sites is above 0.8 × the mean depth at the autosomal sites, otherwise male. Sex only changes calls on chrX/chrY (below).

Component 02 writes a suitable VCF for each donor (`rule: synthetic_germline`), e.g.:

```
analyses/02_variant_filtering/smk/results/{donor}/phylo/{donor}.grch38.snv_pass.synthetic_germline.vcf.gz
```

- **`phylo_input`** writes `{donor}.grch38.snv_pass.vcf.gz`. It has one record per SNV site that passes both the SNV filters (`snv_filter`) and the read-level filter (`read_filter`), contains only clones retained by the clonality filter, and carries per-clone `AD`, `DP` and `PL`.
- **`synthetic_germline`** adds a `synthetic_germline` sample. Every remaining site is putatively somatic, so this sample is `0/0` at every record, with `PL` 0 for `0/0` and the configured GQ (99) for every other genotype.

The outgroup is only used for rooting. Neither CellPhy nor MPBoot is given an outgroup, so both search unrooted trees. The pipeline roots each final tree on it and then drops it.

### Pipeline stages

**Arm 1: CellPhy ML search**

RAxML-NG `--all` ML search (`rule: cellphy_ml`) on the VCF: tree search, bootstraps and support, under `GT10+FO` on the genotype likelihoods.

**Arm 2: MPBoot topology, CellPhy branch lengths**

1. **Binary alignment** (`rule: vcf_to_alignment`). Genotypes are called as in [Sequoia](https://github.com/TimCoorens/Sequoia), from read counts rather than `GT`. Each ALT allele becomes one character. Per clone, VAF = ALT reads (`AD`) / depth (`DP`):

   | Clone at the site | Character |
   |---|---|
   | VAF < `vaf_absent` (0.1), including clones with 0 reads | `A` (absent) |
   | VAF ≥ `vaf_present` (0.3) | `T` (present) |
   | in between | `?` (ambiguous) |
   | no read counts: no call, or genotype masked inside a CNA by component 02 | `?` (ambiguous) |

   - In males (sample sheet `sex`, or inferred), chrX and chrY outside the pseudoautosomal regions are hemizygous, and both thresholds are doubled. 
   - Sequoia also writes `A`/`T`/`?` as DNA, with an all-`A` "Ancestral" sequence. Here that role is played by `synthetic_germline`, which has 0 ALT reads everywhere.

   Per-sample counts of each character go to `{donor}.binary.sample_counts.tsv`.
2. **Maximum parsimony** (`rule: mpboot`). MPBoot tree search with ultrafast parsimony bootstrap (`-bb 1000`, `config['mpboot']['bb']`) and a fixed seed.
3. **GT10 on the MP topology** (`rule: cellphy_mp`). RAxML-NG `--evaluate` with the MPBoot tree fixed. It optimizes the `GT10+FO` model parameters and branch lengths on the genotype likelihoods while keeping the topology fixed to to the MPBoot fit.

**Both arms**

5. **Root and prune** (`rule: root_and_prune`). Adds bootstrap support to each final tree as node labels: RAxML-NG's Felsenstein support (`supportFBP`) for `ml`, MPBoot's support for `mp`. Then roots it on the outgroup (`ape::root`, `resolve.root = TRUE`) and drops the outgroup tip (`ape::drop.tip`).
6. **Per-site log-likelihoods** (`rule: site_lnl`). Current RAxML-NG `--sitelh` on each final topology for comparing inference performance. 
7. **Tree comparison** (`rule: compare_trees`, `rule: tree_summary`). `ml` = maximum-likelihood, `mp` = maximum-parimony. 

   - `test_ml_lnl`, `test_mp_lnl`, `test_delta_lnl`, `test_lr` ($ = 2\Delta$), `test_better`: log-likelihoods from the refit, and which tree is higher
   - `kh_z`, `kh_p_normal`: standard two-sided [KH test](https://link.springer.com/article/10.1007/BF02100115)
   - `kh_p_rell`: two-sided KH test from the RELL replicates
   - `sh_p`: [SH test](https://doi.org/10.1093/oxfordjournals.molbev.a026201) over the two trees, the p-value of the lower-likelihood tree. Small p-value can be interpretted as the lower-likelihood tree fits significantly worse.

   Other columns:
   - `ml_lnl`, `mp_lnl`, `delta_lnl`: CellPhy log-likelihoods of the two trees (`delta_lnl` = ML − MP)
   - `ml_tree_length`, `mp_tree_length`: sums of branch lengths
   - `ml_parsimony`, `mp_parsimony`: Fitch scores of both topologies on the binary alignment, and `mpboot_score` as reported by MPBoot (the script warns if `mp_parsimony` differs from it)
   - `rf`, `rf_norm`: Robinson–Foulds distance between the unrooted topologies
8. **Summary report** (`rule: summary_report`). One PDF for all donors, `summary/phylo_summary.pdf`:

   - **Cover page:** one row per donor, with clones, VCF sites, RF distance, discordant clones, ΔlnL, KH and SH p-values, the tree with the higher log-likelihood (marked "n.s." when SH p ≥ 0.05), and median support in each tree. Rows with SH p < 0.05 are in bold.
   - **One page per donor:** a [`phytools::cophylo`](https://rdrr.io/cran/phytools/man/cophylo.html) plot of the pruned ML tree (FBP support) against the pruned MP tree (MPBoot support), beside the statistics from `compare_trees` and the share of present, absent and ambiguous calls in the binary alignment.
     - `cophylo` rotates nodes to minimize crossing links.
     - An orange branch marks a clade that is not in the other rooted tree.
     - An orange link marks a clone whose sister group differs between the two trees; the cover page counts these as "discordant".
     - Above 80 clones, tip labels are hidden and only support values are drawn.
     - Each tree has its own scale bar in substitutions per site.
     - `phytools` draws underscores in tip labels as spaces.

### Outputs

Under `results/` (`config['output_dir']`):

| Path | Contents |
|---|---|
| `{donor}/ml/{donor}.ml.raxml.*` | CellPhy ML search: `bestTree`, `bestModel`, `supportFBP`, `supportTBE`, `bootstraps`, `log` |
| `{donor}/mp/{donor}.binary.phy` | binary alignment given to MPBoot |
| `{donor}/mp/{donor}.mpboot.*` | MPBoot: `treefile` (best MP tree with bootstrap support, no branch lengths), `topology.nwk` (the same without support), `contree` (bootstrap consensus), `splits.nex`, `log` |
| `{donor}/mp/{donor}.mp.raxml.*` | CellPhy GT10 fit on the MPBoot topology: `bestTree`, `bestModel`, `log` |
| `{donor}/trees/{donor}.{ml,mp}.rooted.nwk` | rooted on the outgroup, outgroup kept, bootstrap support as node labels |
| `{donor}/trees/{donor}.{ml,mp}.pruned.nwk` | rooted, outgroup dropped: input to [component 04](../04_stochastic_character_mapping) |
| `{donor}/tree_test/{donor}.{ml,mp}.raxml.*` | current RAxML-NG refit for the tests: `siteLH`, `bestModel`, `log` |
| `{donor}/trees/{donor}.tree_comparison.tsv`, `summary/tree_comparison.tsv` | tree comparison, per donor and for all donors |
| `summary/phylo_summary.pdf` | summary report: cover page, then a cophylo plot and statistics per donor |

Use the pruned trees with the VCF without the synthetic germline (`{donor}.grch38.snv_pass.vcf.gz`) for downstream analyses such as stochastic character mapping.

### Running

All commands run from `smk/`, because the config, the submodule paths (`../cellphy`, `../mpboot`, `../raxml-ng`) and `resources/` are all relative to it:

```bash
cd analyses/03_phylogenetic_inference/smk
mamba env create -f smk9.yaml   # snakemake + executor plugins
conda activate smk9
```

Dry run on the cluster, with a profile for your scheduler:

```bash
snakemake --configfile config.yaml --profile /path/to/profile_dir/ -pn
```

Run on the cluster:

```bash
snakemake --configfile config.yaml --profile /path/to/profile_dir/ -p
```

Run locally:

```bash
snakemake --configfile config.yaml --use-conda --cores 16 -p
```

`cellphy_ml` runs with `config['cellphy']['threads']` threads and up to 48 h (doubled on retry). It is by far the longest job for donors with hundreds of clones. `mpboot` is single-threaded, and also gets up to 48 h because of the bootstrap.

### Conda environments

| Env | Used by |
|---|---|
| `bcftools.yaml` | `vcf_to_alignment` |
| `mpboot_build.yaml` | `build_mpboot` |
| `raxml_ng.yaml` | `build_raxml_ng`, `site_lnl` |
| `r_trees.yaml` | `root_and_prune`, `compare_trees` |
| `r_report.yaml` | `summary_report` |

`cellphy_ml`, `cellphy_mp` and `mpboot` run the submodule binaries and need no env.

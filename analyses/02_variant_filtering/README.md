## Somatic variant filtering pipeline

This directory contains a Snakemake pipeline that filters the joint-genotyped VCFs produced by [01_data_preprocessing](../01_data_preprocessing/) down to somatic SNVs. It is based on the methods in [Coorens et al. 2024](https://www.nature.com/articles/s41596-024-00962-8) (Sequoia) and `SomaticFilterAmalgam.R` (mccoy-lab/shortTL_hematopoiesis). It adds steps that:

- remove low-coverage clones and the donor's normal libraries
- mask genotypes inside arm-level copy-number alterations called by [ASCAT](https://github.com/VanLoo-lab/ascat)
- score common germline polymorphisms with [`pGermlinePoly`](https://github.com/aabiddanda/pGermlinePoly)

Every donor in `config.yaml` runs independently. The pipeline also records what each step removes, in a filter ledger and an alluvial plot.

### Pipeline stages

1. **Setup.** Download the 1000 Genomes panel of normals (PON), the 1000G strict accessibility mask, the GATK hg38 VQSR bundle, the ASCAT hg38 references and the UCSC cytobands.
2. **VQSR** (`vqsr_recalibrate`, `vqsr_apply`). GATK VariantRecalibrator and ApplyVQSR on the joint (multiallelic) VCF.
3. **Site filter** (`site_filter`). Drops non-PASS VQSR records and records that start in the site mask.
4. **Library coverage** (`library_coverage`, `coverage_collect`, `coverage_filter_vcf`).
   - `mosdepth` measures each clone's median depth over the accessible autosomal bases. Clones below `config['coverage']['min_median_depth']` are dropped.
   - Dropped clones, every normal, and any `exclude_libraries` are pruned from the VCF.
   - ALT alleles unobserved after sample trimming are removed, and AC/AN are recomputed.
5. **ASCAT** (`ascat_allele_counts`, `ascat`, `ascat_collect`). Allele-specific copy number for each clone that passes the coverage filter (uses tumour-only mode by default).
6. **Arm-level CNA mask** (`arm_cna`, `cna_mask_vcf`).
   - A clone's chromosome arm is called altered when altered ASCAT segments cover at least `config['cna_mask']['min_arm_frac']` of the arm's segmented span.
   - A whole chromosome is called altered when all of its assessable arms are.
   - The clone's genotypes inside these regions are set to missing.
7. **pGermlinePoly** (`pgermlinepoly_input`, `pgermlinepoly_chrom`, `pgermlinepoly`).
   - Only SNVs are kept, and each one is scored for germline polymorphism vs somatic origin.
   - Runs one job per chromosome, then concatenates the results in VCF order.
8. **Site-wise SNV filter** (`snv_filter_stats`, `snv_filter`). Scatter/gather across chromosomes:
   - **Scatter:** one job per chromosome computes per-site statistics and saves them as temporary `.npz` files.
   - **Gather:** one job per donor applies Benjamini–Hochberg over all of the donor's sites, sets the flags, and writes the outputs.
   - Every site is kept. Failed filters go in the `FILTER` VCF field (i.e., soft masked).
   - The filters are listed below.
9. **Filter ledger** (`filter_ledger`, `filter_ledger_plot`).
   - Each step writes a table of the alleles, samples, and genotypes it removes. These are collected into one ledger per donor.
   - *Note:* Each SNV allele is attributed to the first step it fails.
   - The last step is the clonality filter: the clones it removes, and the PASS SNV alleles left with no alt genotype among the clonal clones (`no_clonal_carrier`), which are not in the phylogenetic input.
10. **Clonality** (`clonality_counts`, `clonality`). Sequoia's binomial mixture model (`--mixmodel`)
    - Per clone, the VAFs at PASS autosomal SNVs where it has at least `min_alt` (4) alt reads are fit with a binomial mixture, truncated below `min_alt`. $k \in 1,2,3$ tried, $k$ selected with BIC.
    - A clone is isogenic when its major component (the one with the largest weight) has a VAF above `min_vaf` (0.40). Clones with `min_sites` (5) or fewer sites are not fit and, as in shortTL, are not kept.
    - Non-isogenic clones are removed from the phylogenetic input only.
11. **Phylogenetic input** (`phylo_input`). One record per PASS SNV site, the shared input for CellPhy ([03](../03_phylogenetic_inference/)) and stochastic character mapping ([04](../04_stochastic_character_mapping/)):
    - Splitting a multiallelic record keeps only the likelihoods of each split record's own three genotypes, so a clone that is C/G at an A>C,G site looks heterozygous in both split records.
    - Each PASS site is rebuilt from its original record in the CNA-masked VCF, which `pgermlinepoly_input` names in `INFO/OLD_MULTI` (split) or `INFO/OLD_ATOM` (atomized).
    - Alleles are REF plus the PASS ALTs, as single bases. ALTs that failed a filter, deletions and `*` are dropped, and PL is subset to the genotypes among the kept alleles and rescaled.
    - Biallelic sites come out with the same PL and GT as `snv_filter`'s PASS records; CNA-masked clones stay `./.`.
12. **Synthetic germline** (`synthetic_germline`). The phylogenetic input plus a `synthetic_germline` sample, to root the tree:
    - Every site left is putatively somatic, so the donor's germline is homozygous reference at all of them. The sample is `0/0` at every record, with GQ `config['synthetic_germline']['gq']` (99).
    - PL is 0 for `0/0` and the GQ for every other genotype, one value per genotype of the record's alleles. DP is the median clone DP at the site, AD puts it all on REF, and AC/AN are recomputed.
    - Used to root the CellPhy tree. After this, it should be dropped from the VCF and the tree entirely.

#### SNV filters

All thresholds are in the `snv_filter` section of `config.yaml`. In the table below, $N_V$ is a clone's count of reads supporting the variant state, and $N_R$ is its total depth at the site.

| FILTER | Flags a site when | Default |
|---|---|---|
| `depth` | the mean $N_R$ over clones that are not CNA-masked, counting clones with no reads as 0 (as Sequoia does), is $le$ `min_depth` or $\ge$ `max_depth` | `min_depth` = 10, `max_depth` = 500 |
| `germline` | the pooled VAF is not significantly below 0.5 (exact binomial, BH; log10 $q \ge$  `germline_log10q`) | `germline_log10q` = −5 |
| `pgp_germline` | the `pGermlinePoly` posterior probability of a germline polymorphism is $>$ `pgp_germline` | `pgp_germline` = 0.95 |
| `bb_artifact` | the beta-binomial $\rho$ is $\le$ `max_rho`, at sites with $N_V > 0$ in $\ge 2$ clones | `max_rho` = 0.1 |
| `uninformative` | no clone is a carrier, or every is a carrier | - |
| `low_vaf` | the pooled VAF of clones with $N_V \ge$ `low_vaf_min_alt` is significantly below 0.5 (exact binomial, raw $p \le$ `low_vaf_p`, no multiple-testing correction, as in Sequoia); sites with no such clone are not tested | `low_vaf_p` = 0.001, `low_vaf_min_alt` = 3 |
| `alt_in_noncarriers` | non-carriers have more alt reads than an error rate of `noncarrier_error` explains (Poisson, BH $q <$ `noncarrier_q`) | `noncarrier_error` = 0.01, `noncarrier_q` = 0.05 |
| `missing` | the share of missing data (CNA-mask included) is $\ge$ `max_missing` | `max_missing` = 0.2 |
| `min_informative` | fewer than `min_informative` clones are non-missing | `min_informative` = 3 |
| `low_gq` | the median GQ, over clones with reads or over carriers, is $<$ `min_gq` | `min_gq` = 30 |
| `pon` | the site and allele are in the 1000G panel of normals | — |

A clone is a carrier when $N_V \ge$ `carrier_min_alt` and VAF $\ge$ `vaf_present`. It is a non-carrier when VAF $<$ `vaf_absent`. Defaults are: 
- `carrier_min_alt` = 2
- `vaf_present` = 0.3
- `vaf_absent` = 0.1

In males, chrX and chrY outside the pseudoautosomal regions are treated as hemizygous, as in Sequoia: the expected VAF is 0.95, the depth bounds are halved and the VAF thresholds are doubled.

### Inputs

| Config key | Description |
|---|---|
| `vcfs.joint` / `vcfs.split` | Path templates for each donor's joint (multiallelic) and split VCFs from nf-scWGS-pp |
| `bams` | Path template for one indexed BAM per VCF sample, used by `mosdepth` and `ASCAT` |
| `output_dir` | Results directory (default `results`) |
| `datasets.<name>.vcf_dir` / `bam_dir` | Fills `{vcf_dir}` and `{bam_dir}` in the path templates |
| `datasets.<name>.donors.<donor>` | `sex` (M/F), optional `age`, `normals` (library: tissue), `exclude_libraries`, optional `ascat` overrides |


### Outputs

Each donor's results are in `results/<donor>/`:

| File | Contents |
|---|---|
| `snv_filter/<donor>.grch38.snv_filter.vcf.gz` | **Final call set:** biallelic SNVs, soft-masked in `FILTER` |
| `snv_filter/<donor>.snv_filter_sites.tsv.gz` | The per-site statistics behind each filter |
| `snv_filter/<donor>.snv_filter_summary.tsv` | Sites flagged by each filter |
| `snv_filter/<donor>.snv_filter_plots.pdf` | One panel per filter: histogram of the statistic it thresholds, stacked by site fates |
| `phylo/<donor>.grch38.snv_pass.vcf.gz` | **Input to CellPhy and SCM:** one record per PASS SNV site, multiallelic where several ALTs pass, clonal clones only |
| `phylo/<donor>.grch38.snv_pass.synthetic_germline.vcf.gz` | The phylogenetic input plus a `synthetic_germline` sample (`0/0` at every site), to root the CellPhy tree |
| `clonality/<donor>.clonality.tsv` | Per clone: sites used, mixture components (weight, VAF), the major component, and whether the clone is clonal |
| `clonality/<donor>.clonal_samples.txt` | The clones kept for the phylogenetic input |
| `clonality/<donor>.clonality.pdf` | Each clone's VAF histogram with its fitted components |
| `ledger/<donor>.filter_ledger.tsv` | Alleles, samples and genotypes removed or retained at each step |
| `ledger/<donor>.sample_fates.tsv` | One row per sample: its fate at sample removal, its clonality outcome (`clonal`, `non_clonal`, `too_few_sites`), and its genotypes at the CNA mask and at PASS sites |
| `ledger/<donor>.filter_alluvial.pdf` | Alluvial plot of SNV alleles through the filtering steps |
| `site_filter/`, `coverage_filter/`, `cna_mask/`, `pgermlinepoly/` | The VCF after each intermediate step |
| `coverage/<donor>.library_coverage.tsv` | Per-clone median depth and pass/fail |
| `ascat/<clone>/`, `cnv/` | ASCAT fits, segments, and per-arm CNA calls and mask |

Logs are in `logs/<step>/`.

### Running

```bash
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

### Conda environments

Each rule uses its own env from `workflow/envs/`, built automatically with `--use-conda`:

| Env | Used by |
|---|---|
| `bcftools.yaml` | VCF filtering, masking and ledger steps |
| `gatk.yaml` | VQSR |
| `coverage.yaml` | `mosdepth` library coverage |
| `ascat.yaml` | `alleleCounter` + `ASCAT` |
| `pgermlinepoly.yaml` | `pGermlinePoly` (pip install from a pinned git commit) and the SNV filter |
| `plot.yaml` | the alluvial plot and the clonality mixture model (`ggplot2`, `ggalluvial`, `cowplot`, `colorspace`) |

### Scripts

| Script | Purpose |
|---|---|
| `coverage_filter.py` | Applies the per-clone coverage threshold |
| `ascat.R` | Runs an `ASCAT` fit for one clone and annotates its segments |
| `arm_cna.py` | Calls arm-level and whole-chromosome CNAs and writes the mask BED |
| `zero_missing_ad.awk` / `restore_missing_ad.awk` | Zero missing AD for `pGermlinePoly`, then set it back to missing |
| `snv_filter.py` | The site-wise SNV filter: `stats` (per chromosome) and `apply` (per donor) |
| `ledger_alleles.sh` | Counts the alleles each step removes or retains, for the ledger |
| `filter_ledger.py` | Collects the per-step tables into the ledger and sample fates |
| `plot_filter_alluvial.R` | Draws the filter ledger as an alluvial plot |
| `plot_snv_filter.R` | Plots the effect of each SNV filter from the per-site statistics |
| `clonality.R` | Sequoia's binomial mixture model per clone, to remove non-clonal clones |
| `phylo_input.py` | Rebuilds each PASS SNV site from its original multiallelic record, for CellPhy and SCM |
| `synthetic_germline.py` | Adds a synthetic `0/0` germline sample to the phylogenetic input, to root the tree |

### Rule graph

Hexagons are `checkpoints`; rules drawn with double side bars run once either per clone or per chromosome, after the checkpoint above them has listed the clones or chromosomes. Dotted edges feed the filter ledger.

```mermaid
flowchart TB
    subgraph downloads [Resources]
        direction LR
        download_1kgp_strict_mask
        download_gatk_bundle
        download_ascat_refs
        download_cytoband
        download_1kgp_pon
    end

    download_1kgp_strict_mask --> site_mask_bed
    download_gatk_bundle --> vqsr_recalibrate
    vqsr_recalibrate --> vqsr_apply
    vqsr_apply --> site_filter
    site_mask_bed --> site_filter

    site_mask_bed --> coverage_accessible
    site_filter --> ascat_samples{{ascat_samples}}
    bam_index --> library_coverage
    coverage_accessible --> library_coverage[[library_coverage]]
    ascat_samples --> library_coverage
    library_coverage --> coverage_collect{{coverage_collect}}
    site_filter --> coverage_filter_vcf
    coverage_collect --> coverage_filter_vcf

    download_ascat_refs --> ascat_loci
    site_mask_bed --> ascat_loci
    ascat_loci --> ascat_allele_counts[[ascat_allele_counts]]
    bam_index --> ascat_allele_counts
    ascat_allele_counts --> ascat_pooled_normal
    ascat_allele_counts --> ascat[[ascat]]
    ascat_pooled_normal --> ascat
    download_ascat_refs --> ascat
    coverage_collect --> ascat
    ascat --> ascat_collect
    download_cytoband --> chrom_arms
    chrom_arms --> arm_cna
    ascat_collect --> arm_cna
    arm_cna --> cna_mask_vcf
    coverage_filter_vcf --> cna_mask_vcf

    cna_mask_vcf --> pgermlinepoly_input{{pgermlinepoly_input}}
    pgermlinepoly_input --> pgermlinepoly_config
    pgermlinepoly_input --> pgermlinepoly_chrom[[pgermlinepoly_chrom]]
    pgermlinepoly_config --> pgermlinepoly_chrom
    pgermlinepoly_chrom --> pgermlinepoly

    pgermlinepoly --> snv_filter_stats[[snv_filter_stats]]
    pgermlinepoly_input --> snv_filter_stats
    download_1kgp_pon --> snv_filter_stats
    arm_cna --> snv_filter_stats
    snv_filter_stats --> snv_filter
    pgermlinepoly --> snv_filter
    download_1kgp_pon --> snv_filter

    site_filter -.-> filter_ledger
    coverage_filter_vcf -.-> filter_ledger
    cna_mask_vcf -.-> filter_ledger
    pgermlinepoly_input -.-> filter_ledger
    pgermlinepoly -.-> filter_ledger
    snv_filter -.-> filter_ledger
    phylo_input -.-> filter_ledger
    filter_ledger --> filter_ledger_plot

    snv_filter --> clonality_counts
    snv_filter --> snv_filter_plot
    clonality_counts --> clonality
    clonality --> phylo_input
    snv_filter --> phylo_input
    cna_mask_vcf --> phylo_input
    phylo_input --> synthetic_germline
```
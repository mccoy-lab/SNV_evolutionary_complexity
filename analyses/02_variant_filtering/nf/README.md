## Somatic variant filtering pipeline

This directory contains a Nextflow pipeline that filters the joint-genotyped VCFs produced by [01_data_preprocessing](../01_data_preprocessing/) down to somatic SNVs. It is based on the methods in [Coorens et al. 2024](https://www.nature.com/articles/s41596-024-00962-8) (Sequoia) and `SomaticFilterAmalgam.R` (mccoy-lab/shortTL_hematopoiesis). It adds steps that:

- remove low-coverage clones and the donor's normal libraries
- mask genotypes inside arm-level copy-number alterations called by [ASCAT](https://github.com/VanLoo-lab/ascat)
- score common germline polymorphisms with [`pGermlinePoly`](https://github.com/aabiddanda/pGermlinePoly)

Every donor in the manifest runs independently. The pipeline also records what each step removes, in `filter_stats/`: counts per step (filter counts, with an alluvial plot) and the step that removed each allele (allele fates).

### Contents

- [Somatic variant filtering pipeline](#somatic-variant-filtering-pipeline)
  - [Contents](#contents)
  - [Pipeline stages](#pipeline-stages)
    - [SNV filters](#snv-filters)
    - [Per-clone sensitivity](#per-clone-sensitivity)
    - [Read-level flags](#read-level-flags)
    - [Site-wise override](#site-wise-override)
    - [Allele fates](#allele-fates)
    - [Sample QC](#sample-qc)
  - [Inputs](#inputs)
    - [Donor manifest](#donor-manifest)
  - [Outputs](#outputs)
  - [Running](#running)
  - [Conda environments](#conda-environments)
  - [Scripts](#scripts)
  - [Process graph](#process-graph)

### Pipeline stages

1. **Setup** (`prep_resources`). Download the 1000 Genomes panel of normals (PON), the site mask (the GIAB GRCh38 low-mappability + segmental duplication regions, or the 1000G strict accessibility mask; `site_mask_base`), the GATK hg38 VQSR bundle (only with `vqsr_enabled`), the ASCAT hg38 references and the UCSC cytobands.
2. **VQSR** (`VQSR_RECALIBRATE`, `VQSR_APPLY`). GATK VariantRecalibrator and ApplyVQSR on the joint (multiallelic) VCF. Skipped when `vqsr_enabled` is `false`, the default; set it to `true` to run VQSR.
3. **Site filter** (`SITE_FILTER`). Drops non-PASS VQSR records and records that start in the site mask. With VQSR off, it reads the joint VCF and drops its own non-PASS records, keeping unfiltered (`.`) ones (ledger step `input_filter`).
   - **Site mask** (`SITE_MASK_BED`). With `site_mask_base` `giab` (default), the GIAB v3.6 GRCh38 low-mappability + segmental duplication regions, plus every contig other than chr1–22, X and Y (~10% of the primary chromosomes). With `strict`, everything outside the 1000G strict mask's accessible regions (~26%). Any `site_mask_extra_beds` are added to either.
   - The same mask sets the bases the coverage filter measures depth over and the loci ASCAT uses, so changing `site_mask_base` reruns nearly everything. The mask is published as `resources/site_mask.giab.bed` in `giab` mode (`site_mask.bed` in `strict` mode).
4. **Library coverage** (`LIBRARY_COVERAGE`, `COVERAGE_COLLECT`, `COVERAGE_FILTER_VCF`).
   - `mosdepth` measures each clone's median depth over the accessible autosomal bases. Clones below `coverage_min_median_depth` are dropped.
   - Dropped clones, every normal, and any `exclude_libraries` are pruned from the VCF.
   - ALT alleles unobserved after sample trimming are removed, and AC/AN are recomputed.
5. **ASCAT** (`ASCAT_ALLELE_COUNTS`, `ASCAT`, `ASCAT_COLLECT`). Allele-specific copy number for each clone that passes the coverage filter (uses tumour-only mode by default).
6. **Arm-level CNA mask** (`ARM_CNA`, `CNA_MASK_VCF`).
   - A clone's chromosome arm is called altered when altered ASCAT segments cover at least `cna_mask_min_arm_frac` of the arm's segmented span.
   - A whole chromosome is called altered when all of its assessable arms are.
   - The clone's genotypes inside these regions are set to missing.
7. **pGermlinePoly** (`PGERMLINEPOLY_INPUT`, `LIST_CHROMS`, `PGERMLINEPOLY_CHROM`, `PGERMLINEPOLY_GATHER`).
   - Only SNVs are kept, and each one is scored for germline polymorphism vs somatic origin.
   - Runs one job per chromosome, then concatenates the results in VCF order.
8. **Site-wise SNV filter** (`SNV_FILTER_STATS`, `SNV_FILTER`). Scatter/gather across chromosomes:
   - **Scatter:** one job per chromosome computes per-site statistics and saves them as temporary `.npz` files.
   - **Gather:** one job per donor applies Benjamini–Hochberg over all of the donor's sites, sets the flags, and writes the outputs.
   - Every site is kept. Failed filters go in the `FILTER` VCF field (i.e., soft masked).
   - The filters are listed below.
9. **Read-level filter** (`READ_METRICS`, `READ_FILTER`, `READ_FILTER_PLOT`). 
   - **Scatter:** one job per chromosome reads the BAMs of each PASS allele's carrier clones (carriers as in `SNV_FILTER`) and pools their mutant reads. Unmapped, secondary, supplementary, duplicate and QC-fail reads are skipped, and so are reads with MAPQ $<$ `min_read_mapq` (30) or base quality $<$ `min_base_qual` (25) at the site. Each fragment counts once (the first mate that passes).
   - **Gather:** one job per donor sets the flags and writes a VCF of the `SNV_FILTER` PASS alleles only, soft-masked in `FILTER`, which `CLONALITY` and `PHYLO_INPUT` read.
   - At a multiallelic site each ALT is tested on its own reads, so a failing ALT is dropped and the other ALT can still pass.
10. **Filter counts** (`FILTER_COUNTS`, `FILTER_COUNTS_PLOT`).
   - Each step writes a table of the alleles, samples, and genotypes it removes. These are collected into one table per donor, `filter_stats/<donor>.filter_counts.tsv`.
   - *Note:* Each SNV allele is attributed to the first step it fails.
   - The last step is the clonality filter: the clones it removes, and the PASS SNV alleles left with no alt genotype among the clonal clones (`no_clonal_carrier`), which are not in the phylogenetic input.
   - **Allele fates** (`ALLELE_FATES_*`, `ALLELE_FATES`). The same attribution allele by allele: which step removed each allele of the input VCF. See [Allele fates](#allele-fates).
11. **Clonality** (`CLONALITY_COUNTS`, `CLONALITY`). Sequoia's binomial mixture model (`--mixmodel`)
    - Per clone, the VAFs at PASS autosomal SNVs where it has at least `min_alt` (4) alt reads are fit with a binomial mixture, truncated below `min_alt`. $k \in 1,2,3$ tried, $k$ selected with BIC.
    - A clone is isogenic when its major component (the one with the largest weight) has a VAF above `min_vaf` (0.40). Clones with `min_sites` (5) or fewer sites are not fit and, as in shortTL, are not kept.
    - Non-isogenic clones are removed from the phylogenetic input only.
12. **Phylogenetic input** (`PHYLO_INPUT`). One record per PASS SNV site, the shared input for CellPhy ([03](../03_phylogenetic_inference/)) and stochastic character mapping ([04](../04_stochastic_character_mapping/)):
    - Splitting a multiallelic record keeps only the likelihoods of each split record's own three genotypes, so a clone that is C/G at an A>C,G site looks heterozygous in both split records.
    - Each PASS site is rebuilt from its original record in the CNA-masked VCF, which `PGERMLINEPOLY_INPUT` names in `INFO/OLD_MULTI` (split) or `INFO/OLD_ATOM` (atomized).
    - Alleles are REF plus the PASS ALTs, as single bases. ALTs that failed a filter, deletions and `*` are dropped, and PL is subset to the genotypes among the kept alleles and rescaled.
    - Biallelic sites come out with the same PL and GT as `SNV_FILTER`'s PASS records; CNA-masked clones stay `./.`.
    - SNVs listed in `RESCUE_SITES` that did not pass are added from the joint input VCF (see [Site-wise override](#site-wise-override)).
13. **Synthetic germline** (`SYNTHETIC_GERMLINE`). The phylogenetic input plus a `SYNTHETIC_GERMLINE` sample, to root the tree:
    - Every site left is putatively somatic, so the donor's germline is homozygous reference at all of them. The sample is `0/0` at every record, with GQ `synthetic_germline_gq` (99).
    - PL is 0 for `0/0` and the GQ for every other genotype, one value per genotype of the record's alleles. DP is the median clone DP at the site, AD puts it all on REF, and AC/AN are recomputed.
    - Used to root the CellPhy tree. After this, it should be dropped from the VCF and the tree entirely.

#### SNV filters

All thresholds are the `snv_filter_*` parameters (`nextflow.config`). In the table below, $N_V$ is a clone's count of reads supporting the variant state, and $N_R$ is its total depth at the site.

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

#### Per-clone sensitivity

`SNV_FILTER` also estimates each clone's sensitivity, as in [Mitchell et al. 2022](https://www.nature.com/articles/s41586-022-04786-y) (Supplementary Methods).

- **Truth sites** are autosomal SNVs whose pooled VAF over non-missing clones is within `snv_filter_sensitivity_vaf` (0.4–0.6), and that pass the site-level filters in `snv_filter_sensitivity_filters` (`depth`, `missing`, `min_informative`, `low_gq`).
- `sensitivity` = called / assessed, where assessed excludes the clone's CNA-masked sites. 

The counts are made per chromosome in `SNV_FILTER_STATS` and summed in `SNV_FILTER`.

#### Read-level flags

All thresholds are the `read_filter_*` parameters (`nextflow.config`); a threshold set to `null` turns its flag off. Every metric is over the mutant reads pooled across the allele's carrier clones.

| FILTER | Flags an allele when | Default |
|---|---|---|
| `few_mut_reads` | fewer than `min_mut_reads` mutant reads (too few for the medians); a number, or `auto` (below) | `auto` |
| `asmd` | the median alignment-score deficit of mutant reads is $>$ `max_as_deficit` (ASMD $\ge$ 140) | 11 |
| `clpm` | the median soft-clipped bases of mutant reads is $>$ `max_clip_median` (CLPM = 0) | 0 |
| `mut_mapq` | the median MAPQ of mutant reads is $<$ `min_mut_mapq` (CaVEMan MQ uses the mean); reads below `min_read_mapq` are already not counted | off |
| `read_end` | the median distance of the mutant base from the nearer read end is $<$ `min_pos_median` (CaVEMan RP) | off |
| `low_bq` | the share of mutant bases with base quality $\ge$ 25 is $<$ `min_bq25_frac` (CaVEMan DTH); always passes while `min_base_qual` $\ge$ 25 | off |
| `strand` | at alleles with $\ge$ `strand_min_reads` mutant reads, the minor strand has $<$ `strand_min_frac` of them | 5 reads, 0.1 |

With `read_filter_min_mut_reads` set to `auto`, each donor gets its own threshold from its depth and its noise:

- **Real private SNVs** are modelled from the donor's shared autosomal alleles that no other read-level flag removes. Depth is measured directly from reads (per carrier), and mutant reads are binomial at the donor's median VAF. Applying `snv_filter_carrier_min_alt` and `snv_filter_vaf_present` gives the expected distribution of mutant reads for a real private SNV.
- **Observed private SNVs** are counted by their mutant reads. Their high-read tail, where noise is rare, sets the number of real private SNVs. At each lower read count, precision is the expected real count divided by the observed count.
- **The threshold** is the lowest read count at which precision stays at or above `read_filter_min_mut_reads_precision` (0.5), kept within `read_filter_min_mut_reads_floor` (3) and `read_filter_min_mut_reads_ceiling`. With fewer than 100 shared alleles to calibrate on, the floor is used.

The threshold as applied, and its calibration, are in `read_filter/<donor>.read_filter_settings.json`.

The flags that are off are still measured, and `read_filter_plots.pdf` shows their distributions, to help choose thresholds. The `AS` deficit assumes BWA alignments with `AS` tags; alleles whose mutant reads have no `AS` tag are not tested by `asmd`.

#### Site-wise override

To keep SNVs known to be somatic, set `--rescue_sites` to a TSV with a header row and the columns `donor`, `chrom`, `pos`, `ref`, `alt`. Each row is one SNV allele: 1-based position, single-base REF and ALT, and contig names as in the VCF (`chr1`). Extra columns, such as a note, are ignored, as are rows for donors not in the manifest.

The override acts at the end, in `PHYLO_INPUT`; the filtering steps, their outputs, the clonality fit and the filter counts are unchanged.

`rescue/<donor>.rescue_report.tsv` lists each allele's `source` (`filters`, `input_vcf`, `not_in_input_vcf`, or `skipped` where PASS SNVs from two original records meet) and whether it is in the phylogenetic input (`kept`, `no_clonal_carrier`). Each donor's alleles are passed to the pipeline as a parameter.

#### Allele fates

`filter_stats/<donor>.allele_fates.tsv.gz` has one row per allele of the joint input VCF, at the first step that removed it, or with status `retained` if it is in the phylogenetic input. It is sorted and tabix-indexed, so you can look up a position:

```bash
tabix -h results/<donor>/filter_stats/<donor>.allele_fates.tsv.gz chr1:12345-12345
```

| Column | Contents |
|---|---|
| `chrom`, `pos`, `end`, `ref`, `alt` | The allele as in the input VCF, split into one row per ALT but not trimmed or atomized; `end` = `pos` + length(`ref`) − 1, so a lookup finds every record covering the base |
| `snv` | From `SNV_FILTER` on: the SNV the allele was atomized to (`chrom:pos:ref>alt`); otherwise `.` |
| `step_order`, `step` | The step, numbered as in the filter counts |
| `status` | `removed`, `retained` (in the phylogenetic input), or `rescued` (added by the [site-wise override](#site-wise-override); the allele is also listed at the step that removed it) |
| `reason` | The filter: `vqsr`, `vqsr_or_site_mask` (`input_filter`, `input_filter_or_site_mask` with VQSR off), `allele_trim`, `cna_mask`, `non_snv`, a `SNV_FILTER` or read-level flag, `no_clonal_carrier`, `RESCUE_SITES` |

Each step's table is also kept (`filter_stats/allele_fates/<donor>.<step>.tsv.gz`).

#### Sample QC

`SAMPLE_QC` summarises each clone and draws a neighbour-joining tree (Hamming distance) to spot outlier clones. It reads the phylogenetic input (`phylo/<donor>.grch38.snv_pass.vcf.gz`: PASS SNVs, clonal clones only). Nothing is removed; it only reports. Each scored metric gets a z-score within the donor's set of clones. 

#### Filter summary

`FILTER_SUMMARY` puts every donor's filtering outcomes in one place, after all donors have finished. Donors are grouped by the manifest's `dataset`, and each dataset also gets a total row (donor `all`). The outputs are in `results/filter_summary/`:

| File | Contents |
|---|---|
| `filter_steps.tsv` | Per donor and step: SNV alleles entering, removed (in all and by reason) and retained, as counts and as a share of the alleles entering the step |
| `flag_summary.tsv` | Per donor, for each `SNV_FILTER` and `READ_FILTER` flag: alleles flagged, and flagged by that flag only, as counts and as a share of the alleles the filter tested (flags overlap) |
| `read_filter_thresholds.tsv` | Per donor: `read_filter_min_mut_reads` as applied, and its calibration when set to `auto` |
| `clone_fates.tsv` | Per sample: removed before filtering (`normal`, `excluded`, `coverage`), or kept and then `clonal`, `non_clonal` or `too_few_sites` |
| `clone_qc.tsv` | Per clone: the `SAMPLE_QC` table of every donor (without z-scores) |
| `filter_summary.pdf` | One page each: removal at each step (% of its input), the flags (% tested), sample fates, the read-filter thresholds and their expected sensitivity, and per-clone burden and QC by donor |

### Inputs

All parameters have defaults in `nextflow.config`; runtime values go in a JSON passed with `-params-file` (`params/params.json`). A threshold section of the Snakemake `config.yaml` is now a prefix of flat parameters: `snv_filter_min_depth`, `read_filter_max_as_deficit`, `ascat_penalty`, and so on. `nextflow run main.nf --help` lists them.

| Parameter | Description |
|---|---|
| `manifest` | CSV with one row per donor (see [Donor manifest](#donor-manifest)) |
| `vcf_joint` | Path template of each donor's joint (multiallelic) VCF from 01_data_preprocessing (default `{vcf_dir}/{donor}/{donor}.grch38.vcf.gz`) |
| `bam_folder` | Path template of the folder that holds a donor's BAMs, used by `mosdepth`, `ASCAT` and the read-level filter (default `{bam_dir}/{donor}`). The folder is searched recursively; the BAM of a sample is the one `.bam` file whose name holds the sample name as a whole word (`A_C1.bam`, `A_C1.sorted.bam`, `run1_A_C1-dedup.bam`, but not `A_C10.bam`). `<sample>.bam` wins; no match or several matches stop the run |
| `output_folder` | Results directory |
| `RESCUE_SITES` | Optional TSV of SNV alleles to add to the phylogenetic input, regardless of filtering outcomes (see [Site-wise override](#site-wise-override)) |
| `resources_dir` | Where resources live (default `resources/` of the pipeline). Missing files are downloaded there once; files already in place are not downloaded again |
| `vqsr_enabled` | Run VQSR (default `false`: the site filter uses the joint VCF's own FILTER) |
| `vqsr_resources` | CSV of the VQSR training/truth resources (default `params/vqsr_resources.csv`) |
| `site_mask_base` | Site mask: `giab` (default) or `strict` (see [Pipeline stages](#pipeline-stages)) |
| `site_mask_extra_beds` | Extra BEDs of regions to exclude, added to the site mask (default none) |

#### Donor manifest

Each row of the manifest is one donor. Lists within a cell are separated by `;`. Blank lines and lines starting with `#` are skipped, and extra columns (such as a note) are ignored. The manifest is checked when the pipeline starts.

| Column | Description |
|---|---|
| `dataset` | Label for the donor's dataset |
| `donor` | Donor name; must be unique |
| `vcf_dir` / `bam_dir` | Fill `{vcf_dir}` and `{bam_dir}` in the path templates |
| `sex` | `M` or `F` |
| `age` | Optional, in years; passed to pGermlinePoly |
| `normals` | Non-clonal libraries as `library:tissue`|
| `exclude_libraries` | Libraries removed entirely by prior evidence |
| `ascat_mode` | Optional per-donor override of `ascat_mode` (`matched` or `unmatched`) |
| `ascat_normal` | Normal library or libraries for matched ASCAT; several can be pooled into one normal |

```csv
dataset,donor,vcf_dir,bam_dir,sex,age,normals,exclude_libraries,ascat_mode,ascat_normal
studyA,sampleA,/path/to/vcf,/path/to/bams,M,54,A_buccal:buccal;A_buccal2:buccal,,matched,A_buccal;A_buccal2
```

With the default templates, the row above expects this layout. `vcf_dir` and `bam_dir` are the parent directories that hold one subdirectory per donor:

```text
/path/to/vcf/                         # vcf_dir
└── sampleA/
    ├── sampleA.grch38.vcf.gz
    └── sampleA.grch38.vcf.gz.tbi
/path/to/bams/                        # bam_dir
└── sampleA/
    ├── A_C1.bam
    ├── A_C1.bam.bai
    ├── ...
    └── normals/                      # subfolders are searched too
        ├── A_buccal2.sorted.bam      # any name holding the sample name and ending in .bam
        └── A_buccal2.sorted.bam.bai
```

Donors in the same dataset usually share `vcf_dir` and `bam_dir`, as in `params/manifest.csv`.

### Outputs

Each donor's results are in `results/<donor>/`:

| File | Contents |
|---|---|
| `snv_filter/<donor>.grch38.snv_filter.vcf.gz` | **Final call set:** biallelic SNVs, soft-masked in `FILTER` |
| `snv_filter/<donor>.snv_filter_sites.tsv.gz` | The per-site statistics behind each filter |
| `snv_filter/<donor>.snv_filter_summary.tsv` | Sites flagged by each filter |
| `snv_filter/<donor>.sensitivity.tsv` | Per clone: truth sites, outcome counts, mean depth and sensitivity (see [Per-clone sensitivity](#per-clone-sensitivity)) |
| `snv_filter/<donor>.snv_filter_plots.pdf` | One panel per filter |
| `read_filter/<donor>.grch38.read_filter.vcf.gz` | The `SNV_FILTER` PASS alleles, soft-masked by the read-level flags in `FILTER`; its PASS alleles are the input to clonality and the phylogenetic input |
| `read_filter/<donor>.read_metrics.tsv.gz` | The per-allele mutant-read metrics behind each read-level flag |
| `read_filter/<donor>.read_filter_summary.tsv` | Alleles flagged by each read-level flag |
| `read_filter/<donor>.read_filter_settings.json` | The read-level settings as applied, with the donor's `min_mut_reads` and its calibration |
| `read_filter/<donor>.read_filter_plots.pdf` | One panel per read-level flag: histogram of its metric, stacked by allele fate; plus mutant vs REF alignment-score deficit |
| `phylo/<donor>.grch38.snv_pass.vcf.gz` | **Input to CellPhy and SCM:** one record per PASS SNV site, multiallelic where several ALTs pass, clonal clones only |
| `phylo/<donor>.grch38.snv_pass.synthetic_germline.vcf.gz` | The phylogenetic input plus a `SYNTHETIC_GERMLINE` sample (`0/0` at every site), to root the CellPhy tree |
| `rescue/<donor>.rescue_report.tsv` | Per override allele: whether it passed the filters or was added from the joint input VCF, and whether it is in the phylogenetic input (empty without `RESCUE_SITES`) |
| `clonality/<donor>.clonality.tsv` | Per clone: sites used, mixture components (weight, VAF), the major component, and whether the clone is clonal |
| `clonality/<donor>.clonal_samples.txt` | The clones kept for the phylogenetic input |
| `clonality/<donor>.clonality.pdf` | Each clone's VAF histogram with its fitted components |
| `filter_stats/<donor>.filter_counts.tsv` | Alleles, samples and genotypes removed or retained at each step (per-step tables in `filter_stats/filter_counts/`) |
| `filter_stats/<donor>.sample_fates.tsv` | One row per sample: its fate at sample removal, its clonality outcome (`clonal`, `non_clonal`, `too_few_sites`), and its genotypes at the CNA mask and at PASS sites |
| `filter_stats/<donor>.filter_counts.pdf` | Alluvial plot of SNV alleles through the filtering steps |
| `filter_stats/<donor>.allele_fates.tsv.gz` | Every input allele and the step that removed it, sorted and tabix-indexed |
| `filter_stats/sample_qc/<donor>.sample_qc.tsv` | Per clone, in the phylogenetic input: SNV burden, missingness, depth, VAF, nearest clone, coverage, sensitivity, ASCAT, and clonality |
| `filter_stats/sample_qc/<donor>.nj.nwk` | Neighbour-joining tree of the clones, rooted on `germline` |
| `filter_stats/sample_qc/<donor>.sample_qc.pdf` | The tree + sample QC metrics |
| `vqsr/<donor>.{snp,indel}.tranches` | VQSR truth sensitivity, Ti/Tv and variant counts per tranche (not written with VQSR off) |
| `pgermlinepoly/<donor>.pgermlinepoly_em.tsv` | pGermlinePoly EM estimates per chromosome |
| `coverage/<donor>.library_coverage.tsv` | Per-clone median depth and pass/fail |
| `ascat/<clone>/`, `cnv/` | ASCAT plots (raw/corrected logR and BAF, segmentation, profile, sunrise), segments, metrics, the fit (`.RData`: `ascat.output`, `qc`), and per-arm CNA calls and mask |

Across donors, `results/filter_summary/` has the [filter summary](#filter-summary).

Logs are in `logs/<step>/`.

### Running

Resources (1000G panel of normals, the site mask of `site_mask_base`, GATK bundle (with `vqsr_enabled`), ASCAT references, cytobands) are downloaded into `resources_dir` the first time. On a cluster whose compute nodes have no internet access, download them first on the login node (the entry only runs the downloads), then run the pipeline:

```bash
nextflow run main.nf -entry resources -params-file params/params.json -profile conda
```

Run locally:

```bash
nextflow run main.nf -params-file params/params.json -profile conda,local
```

Run on Slurm:

```bash
nextflow run main.nf -params-file params/params.json -profile conda,slurm -c config/user_slurm.config
```

Check the wiring without running any tool (no data needed): `tests/run_stub.sh`.

#### Layout

```text
nf/
├── main.nf                  # default workflow, and entry `resources`
├── nextflow.config          # default parameters
├── nextflow_schema.json     # parameter schema (validated at start)
├── config/                  # base (profiles, resources per process), user_slurm, pipeline.info
├── params/                  # params.json, manifest.csv, vqsr_resources.csv
├── envs/                    # conda environments, one per label
├── bin/<subworkflow>/       # scripts
└── subworkflows/            # prep_resources, site_filter, coverage, cna_mask, germline, snv_filter, phylo, filter_stats
```

### Conda environments

Each process has a label that selects its environment. With `-profile conda` they are built from `envs/`; set a path per label in `config/user_slurm.config` to use environments built beforehand. Container images (`docker`, `singularity` profiles) are still to be set in `config/base.config`.

| Label (env) | Used by |
|---|---|
| `bcftools` | VCF filtering, filter counts and allele fates |
| `gatk` | VQSR |
| `coverage` | `mosdepth` library coverage, CNA mask |
| `ascat` | `alleleCounter` + `ASCAT` |
| `pgermlinepoly` | `pGermlinePoly` (pip install from a pinned git commit), the SNV filter and the phylogenetic input |
| `read_filter` | The read-level filter (`pysam`, `cyvcf2`) |
| `sample_qc` | The per-clone QC summary and NJ tree, and the filter summary across donors (`cyvcf2`, `matplotlib`, `biopython`) |
| `plot` | The alluvial plot and the clonality mixture model (`ggplot2`, `ggalluvial`, `cowplot`, `colorspace`) |

### Scripts

Scripts are in `bin/<subworkflow>/`. All take command-line arguments.

| Script | Purpose |
|---|---|
| `common/ledger_alleles.sh` | Counts the alleles each step removes or retains, for the filter counts |
| `coverage/coverage_filter.py` | Applies the per-clone coverage threshold |
| `cna_mask/ascat.R` | Runs an `ASCAT` fit for one clone and annotates its segments |
| `cna_mask/arm_cna.py` | Calls arm-level and whole-chromosome CNAs and writes the mask BED |
| `germline/pgp_config.py` | Writes the per-donor config of pGermlinePoly |
| `germline/zero_missing_ad.awk`, `restore_missing_ad.awk` | Zero missing AD for `pGermlinePoly` (adding AD to records whose FORMAT lost it, flagged `PGP_AD_ADDED`), then set it back to missing |
| `snv_filter/snv_filter.py` | The site-wise SNV filter: `stats` (per chromosome) and `apply` (per donor) |
| `snv_filter/plot_snv_filter.R` | Plots the effect of each SNV filter from the per-site statistics |
| `snv_filter/read_filter.py` | The read-level filter: `metrics` (per chromosome, from the BAMs) and `apply` (per donor) |
| `snv_filter/plot_read_filter.R` | Plots the effect of each read-level flag from the per-allele read metrics |
| `phylo/clonality.R` | Sequoia's binomial mixture model per clone, to remove non-clonal clones |
| `phylo/phylo_input.py` | Rebuilds each PASS SNV site from its original multiallelic record, for CellPhy and SCM |
| `phylo/synthetic_germline.py` | Adds a synthetic `0/0` germline sample to the phylogenetic input, to root the tree |
| `phylo/sample_qc.py` | Per-clone QC summary with robust z-scores and a quick neighbour-joining tree |
| `filter_stats/filter_ledger.py` | Collects the per-step tables into the filter counts and sample fates |
| `filter_stats/allele_fates_rows.awk` | Formats the allele fate rows of each step |
| `filter_stats/plot_filter_alluvial.R` | Draws the filter counts as an alluvial plot |
| `filter_stats/filter_summary.py` | Tables and plots of filtering outcomes across donors, grouped by dataset |

### Process graph

Hexagons list the clones or chromosomes of a donor; processes with double side bars run once per clone or per chromosome, after the hexagon above them has listed them (in Nextflow, `LIST_CLONES`, the coverage pass list and `LIST_CHROMS` feed `flatMap`). Dotted edges feed the filter counts and allele fates. Node names are the Snakemake rule names; the processes are named in [Pipeline stages](#pipeline-stages).

```mermaid
flowchart TB
    subgraph downloads [Resources]
        direction LR
        download_1kgp_strict_mask
        download_giab_mask
        download_gatk_bundle
        download_ascat_refs
        download_cytoband
        download_1kgp_pon
    end

    download_1kgp_strict_mask --> site_mask_bed
    download_giab_mask --> site_mask_bed
    download_gatk_bundle --> vqsr_recalibrate
    vqsr_recalibrate --> vqsr_apply
    vqsr_apply --> site_filter
    site_mask_bed --> site_filter

    site_mask_bed --> coverage_accessible
    site_filter --> ascat_samples{{ascat_samples}}
    bam_sort_check[[bam_sort_check]] --> library_coverage
    coverage_accessible --> library_coverage[[library_coverage]]
    ascat_samples --> library_coverage
    library_coverage --> coverage_collect{{coverage_collect}}
    site_filter --> coverage_filter_vcf
    coverage_collect --> coverage_filter_vcf

    download_ascat_refs --> ascat_loci
    site_mask_bed --> ascat_loci
    ascat_loci --> ascat_allele_counts[[ascat_allele_counts]]
    bam_sort_check --> ascat_allele_counts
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

    cna_mask_vcf --> pgermlinepoly_input
    pgermlinepoly_input --> pgermlinepoly_chroms{{pgermlinepoly_chroms}}
    pgermlinepoly_input --> pgermlinepoly_config
    pgermlinepoly_input --> pgermlinepoly_chrom[[pgermlinepoly_chrom]]
    pgermlinepoly_chroms --> pgermlinepoly_chrom
    pgermlinepoly_config --> pgermlinepoly_chrom
    pgermlinepoly_chrom --> pgermlinepoly

    pgermlinepoly --> snv_filter_stats[[snv_filter_stats]]
    pgermlinepoly_chroms --> snv_filter_stats
    download_1kgp_pon --> snv_filter_stats
    arm_cna --> snv_filter_stats
    snv_filter_stats --> snv_filter
    pgermlinepoly --> snv_filter
    download_1kgp_pon --> snv_filter

    site_filter -.-> filter_counts
    coverage_filter_vcf -.-> filter_counts
    cna_mask_vcf -.-> filter_counts
    pgermlinepoly_input -.-> filter_counts
    pgermlinepoly -.-> filter_counts
    snv_filter -.-> filter_counts
    read_filter -.-> filter_counts
    phylo_input -.-> filter_counts
    filter_counts --> filter_counts_plot
    filter_counts --> filter_summary
    snv_filter --> filter_summary
    read_filter --> filter_summary
    sample_qc --> filter_summary
    fate_steps[[allele_fates_*]] --> allele_fates
    site_filter -.-> fate_steps
    coverage_filter_vcf -.-> fate_steps
    cna_mask_vcf -.-> fate_steps
    snv_filter -.-> fate_steps
    read_filter -.-> fate_steps
    phylo_input -.-> fate_steps

    snv_filter --> read_metrics[[read_metrics]]
    coverage_collect --> read_metrics
    bam_sort_check --> read_metrics
    read_metrics --> read_filter
    snv_filter --> read_filter
    read_filter --> read_filter_plot
    read_filter --> clonality_counts
    snv_filter --> snv_filter_plot
    clonality_counts --> clonality
    clonality --> phylo_input
    read_filter --> phylo_input
    cna_mask_vcf --> phylo_input
    phylo_input --> synthetic_germline
    phylo_input --> sample_qc
    rescue_sites --> phylo_input
```
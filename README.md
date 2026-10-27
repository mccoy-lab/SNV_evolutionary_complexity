# SNV_evolutionary_complexity

Detection of complex ancestries among somatic mutations in clone-based WGS data.

## Project overview

Each run processes a full cohort of clones derived from a single donor. This maximizes the actionable output without over-burdening computational resources.

1. **Data preprocessing:** *Variant calling from clone-based WGS data* — implemented on this branch as **nf-scWGS-pp**, a Nextflow DSL2 pipeline (see below)
2. **Somatic variant filtering:** *Isolation of somatic variants from multi-sample VCF*
3. **Phylogenetic inference:** *Reconstructing phylogenetic history using SNVs*
4. **Stochastic character mapping:** *Infer evolutionary history of each somatic SNV*

## Data acquisition

1. [x] [DeBoy et al. 2023. *Familial clonal hematopoiesis in a long telomere syndrome*](https://www.nejm.org/doi/10.1056/NEJMoa2300503) - **Blood**, 3 donors, 150 clones
2. [x] Schratz et al. *in prep* - **Blood**, 5 donors, ~300 clones
3. [x] [Mitchell et al. 2022. *Clonal hynamics of haematopoiesis across the human lifespan*](https://www.nature.com/articles/s41586-022-04786-y) - **Blood**, 10 donors, 3579 clones
   - There are some inconsistencies between the metadata distributed with the sequence libraries and those reflected in the paper. If any of the following are true, they're omitted from the study:
     - Some samples are associated with >1 individual.
     - Some sample `crams` readgroup information disagrees with the metadata (e.g., discrepancies in the individual they're assigned to).
     - Some sample `crams` have different sample IDs that what is reported in the metadata.
   - The individual labels in the EGA metadata do not match the manuscript's labels and there are 1 fewer individuals in the EGA archive than in the paper
     - The following samples are present in the EGA metadata, but not present (by label) in the manuscript:
       - *KSP* (*EGAS00001002762*): sample size suggests this is both KX001 and KX002.
       - *CBD* (*EGAS00001003091*): sample size suggests this is SX001.
       - *TG001_2* (*EGAS00001003688*): sample size suggests this is AX001.
   - Project does not include matched normals for any individual
4. [x] [Williams et al. 2022. *Life histories of myeloproliferative neoplasms inferred from phylogenies*](https://www.nature.com/articles/s41586-021-04312-6) - **Blood**, 12 donors, 1088 clones
5. [x] [Mitchell et al. 2025. *The long-term effects of chemotherapy on normal blood cells*](https://www.nature.com/articles/s41588-025-02234-x) - **Blood**, 23 donors, ~1000 clones

## nf-scWGS-pp: data preprocessing pipeline

A Nextflow DSL2 pipeline (step 1 above) that turns a directory of per-clone BAM files from a single donor into a joint-genotyped, GRCh38, split-multiallelic VCF. It has three entry points:

| Entry | Command | What it does |
|---|---|---|
| **discovery** (default) | `nextflow run main.nf` | Calls variants de novo in every clone (HaplotypeCaller), takes the union of the variant sites, force-calls them in every clone and jointly genotypes them. Needs only BAMs. |
| **forcecall** | `nextflow run main.nf -entry forcecall` | Genotypes the PASS calls of a previous caller (e.g. Sanger CaVEMan, one VCF per clone) in every clone BAM. No discovery pass. Engine: `pileup` (own pileup counter and likelihoods, SNVs) or `gatk` (HaplotypeCaller `--alleles`, indels too). |
| **realign** | `nextflow run main.nf -entry realign` | Re-aligns input BAMs to GRCh38 (BAM2FASTQ, BWA, MarkDuplicates). |

Both genotyping workflows end in the same `process_vcf` subworkflow and write the same file names, so downstream steps do not depend on which one was used.

**Which one?** Use *discovery* when there are no previous calls. Use *forcecall* when per-clone calls already exist: it skips the genome-wide HaplotypeCaller pass, and the site list is exactly the call set you trust (including multiallelic positions, where the likelihood is computed jointly over all alleles).

### Workflow 1: discovery (default entry)

1. **`prep_resources`**: index the calling reference (samtools faidx + GATK CreateSequenceDictionary), scatter the genome into `--scatter_count` intervals (GATK SplitIntervals), and check that each BAM is coordinate-sorted (re-sorted if not).
2. **`variant_calling`**: per-clone, per-interval discovery followed by a force-calling re-genotyping pass.
   - Index each input BAM and validate it against the reference (contig names and lengths must match; incompatible BAMs are dropped, not fatal to the run).
   - Validated clones are auto-batched (sorted by clone name, chunked by `--batch_size`) for the discovery pass: `HaplotypeCaller` (GVCF) per clone x interval, `CombineGVCFs`, `GenotypeGVCFs` per batch x interval.
   - The union of variant sites across all batches (per interval) is computed with `bcftools merge -m none` (sites-only).
   - **Force-calling pass:** every validated clone is re-run with `HaplotypeCaller --alleles --intervals <union sites> --interval-padding 100 -ERC GVCF`, then all clones' GVCFs are combined and jointly re-genotyped (`CombineGVCFs`, `GenotypeGVCFs`). Force-calling in GVCF mode (rather than emitting a VCF directly under `--alleles`) avoids empty `AD`/`PL` fields for samples where local reassembly under genotype-given-alleles is marginal.
3. **`process_vcf`**: liftover GRCh37 to GRCh38 per interval if `--aligned_to grch37` (`bcftools +liftover`), merge all scatter VCFs into one cohort VCF (GATK `MergeVcfs`), split multiallelic records into biallelic rows (`bcftools norm -m -any`).

Clone names: the BAM file name without `.bam`.

### Workflow 2: genotyping existing calls (`-entry forcecall`)

Design notes: [docs/forcecall_plan.md](docs/forcecall_plan.md).

1. **`prep_resources`** and **`validate_bams`**: as above (reference index, scatter intervals, sort check, BAM/reference contig check).
2. **`build_sites`**: from the existing calls (one VCF per clone), keep the records with `FILTER == existing_calls_filter` (default `PASS`), split multiallelics, left-align and trim against the reference (`bcftools norm -f`; records whose REF does not match the reference are dropped, so a wrong genome build gives an empty list and a clear error), keep `variant_types` (default SNVs). If the calls are in GRCh37 and the BAMs in GRCh38 (`--existing_calls_build grch37 --aligned_to grch38`), the union is lifted to GRCh38 as sites before genotyping (`LIFT_SITES`, `bcftools +liftover`): the genotypes are never lifted. Where the two references differ at a site, the GRCh38 base becomes the REF and the GRCh37 reference base an ALT, so the record is multiallelic and every allele, the new reference included, is counted or genotyped. Such sites are listed in `sites/ref_flips.tsv` with their source alleles (the called allele is the second source allele); sites that do not lift are in `sites/lift_reject.vcf.gz`. The union over all VCFs is written as one record per position (`CHROM, POS, REF`; all ALT alleles; `INFO/NCALLERS` = number of VCFs carrying each allele) and split by scatter interval. Intervals without sites are not run.
3. **Genotyping**, by `--genotyper`:

   | | `pileup` (default) | `gatk` |
   |---|---|---|
   | Steps | `PILEUP_COUNTS` per clone x interval, then `COMPUTE_GL` per interval | `HAPLOTYPECALLER_GGA` (`--alleles`, GVCF) per clone x interval, `COMBINE_GVCFS_GGA`, `GENOTYPE_GVCFS_FORCED` |
   | Variants | SNVs | SNVs and indels (`--variant_types snps,indels`) |
   | Read model | `min(BQ, MQ)` per read (GATK-style likelihood, below) | GATK local reassembly and PairHMM |
   | Output fields | `GT:AD:DP:GQ:PL`; INFO `NCALLERS;AC;AN;AF;DP` | GATK-native FORMAT and INFO |
   | Cost | One pileup per clone and interval; no JVM | HaplotypeCaller in windows around the sites |
   | Given alleles | Always output | Output when GATK keeps the allele (`gga_force_output`, see below); the rest is reported |

   `gatk` is the force-call pass of the discovery workflow, fed with the existing calls instead of a discovery pass. `GENOTYPE_GVCFS_FORCED` passes the sites to `GenotypeGVCFs --force-output-intervals`: by default GATK drops a site whose QUAL is below the call confidence (30), which would silently remove weak given alleles.

   The unsplit VCF keeps GATK's records whole, as the discovery workflow does (a multiallelic record cannot be rebuilt from its split lines without losing `AD` and `PL`). `GENOTYPE_GVCFS_FORCED` keeps the records at a given (CHROM, POS, REF) that have at least one real alt allele and adds `INFO/GIVEN` (Number=A): 1 for an allele of the existing calls, 0 for an allele that only GATK reports there. Dropped: every record at another position (HaplotypeCaller also reports what it assembles itself), and sites where no alt survived genotyping (`ALT=.`, or only `*`; GenotypeGVCFs trims given alleles that no clone supports, and `+liftover` hangs on a lone `*`). Per interval, `<output>/<individual>/gatk_forced/` has `*.dropped.vcf.gz` (the dropped records) and `*.missing.tsv` (given alleles GATK did not emit); the task log prints the counts. After the split, `<individual>.grch38.split.vcf.gz` has every allele of the kept records and `<individual>.grch38.split.given.vcf.gz` only those with `GIVEN=1`. Use the discovery workflow when the aim is what GATK finds, and `forcecall` for the genotypes of the given alleles.
4. **`process_vcf`**: as above.

Clone names: the BAM file name up to the first `.` (`PD37580a_lo0002.sample.dupmarked.bam` gives `PD37580a_lo0002`). This differs from the discovery entry, which uses the whole name without `.bam`. The existing calls are not matched to BAMs by name: the union of sites is genotyped in every BAM.

**Likelihood model (`pileup`).** `PILEUP_COUNTS` assigns each read to REF, to each ALT, or to "other" (a base outside the allele list), keeping a histogram of the read quality `Q = min(BQ, MQ)` per allele (duplicates, secondary, supplementary, QC-fail and unmapped reads, deletions and `N` are excluded; a mapping quality of 255 counts as unavailable). `COMPUTE_GL` then computes GATK's per-sample formula over all alleles of the site and all genotypes in VCF order,

`P(reads | G) = prod_reads [ sum_{a in G} P(read | a) / ploidy ]`,

with `e = 10^(-Q/10)` (Q below `squash_bq_below` is set to 6, as in the GATK PairHMM). A read supporting allele `a` scores `1-e` under `a` and `max(e/3, (1-e) * 10^mismap_floor_log10)` under every other allele (the `e/3` base prior and GATK's cap on a read's likelihood drop between alleles). A base outside the list scores `e/3` under every allele and cancels. `gl_model = ad` uses one error rate (`gl_epsilon`) for all reads. PL is Phred-scaled with the best genotype at 0 and not capped; GT is the best PL (`./.` if no read supports an allele of the site); GQ is the second-lowest PL, capped at 99.

**Multiallelic sites.** A clone carrying two ALTs is called `1/2`, with all genotype likelihoods computed jointly. The multiallelic VCF (`<individual>.grch38.vcf.gz`) is split by the shared `SPLIT_MULTIALLELIC` (`bcftools norm -m -any`), exactly as GATK output is: the PLs of each biallelic record are subsets of the multiallelic PLs, not renormalised.

**Differences from the discovery output** (`pileup` engine): INFO is `NCALLERS;AC;AN;AF;DP` only; FORMAT has no `MIN_DP`, `SB`, `RGQ`, `PGT`; PLs come from the pileup model, not the PairHMM; the alleles considered are those of the existing calls (no `<NON_REF>`; every clone has real counts for every allele); GT is the best PL (no population prior); SNVs only, fixed ploidy, no copy-number model. With `gatk` the output is GATK-native.

### Workflow 3: realign (`-entry realign`)

Re-aligns the input BAMs to `--grch38` (`bwa mem -T 30 -Y -p -C -H`, then fixmate, sort, calmd, markdup, emulating the Sanger canpipe chain). Output: `${output_folder}/realigned/<clone>.bam`. Clone name: file name up to the first `.`.

### Parameters

Defaults are in `nextflow.config`; runtime values go in a `-params-file` JSON (`params/params.json` for discovery, `params/params_forcecall.json` for forcecall). `nextflow run main.nf --help` prints the usage banner.

**Common**

| Parameter | Description |
|---|---|
| `--input_folder` | Directory of per-clone `.bam` files |
| `--individual` | Donor identifier (output sub-folder and file prefix) |
| `--output_folder` | Output directory (required) |
| `--grch37` / `--grch38` | Reference FASTA(s); `.fai`/`.dict` are built by `prep_resources` if missing |
| `--aligned_to` | `grch37` or `grch38`: which reference the BAMs are aligned to (and, unless `--existing_calls_build` says otherwise, the existing calls) |
| `--chain` | hg19 to hg38 chain, required if `--aligned_to grch37` (liftover to GRCh38 at the end) |
| `--scatter_count` | Number of genomic scatter intervals (default 100; about 20 is enough for forcecall) |

**Discovery**

| Parameter | Description |
|---|---|
| `--batch_size` | Clones per batch in the discovery joint-genotyping pass (default 40) |

**Forcecall**

| Parameter | Default | Description |
|---|---|---|
| `--existing_calls` | | File, glob or directory of VCFs, **one per clone** (e.g. `'/path/*.caveman_c.flag.vcf.gz'`; the pattern must select one VCF per clone, or `NCALLERS` is inflated). A directory is read as `<dir>/*.vcf.gz` |
| `--existing_calls_filter` | `PASS` | FILTER value(s) to keep |
| `--existing_calls_build` | `--aligned_to` | `grch37` with `--aligned_to grch38` lifts the sites before genotyping (needs `--grch37`, its `.fai`, `--grch38`, `--chain`) |
| `--variant_types` | `snps` | `bcftools -v` types to genotype; `snps,indels` needs `--genotyper gatk` |
| `--min_callers` | 1 | Keep alleles passing in at least N VCFs |
| `--genotyper` | `pileup` | `pileup` or `gatk` |
| `--gga_force_output` | true | `gatk`: output every given site whatever its QUAL |
| `--min_mq`, `--min_bq` | 0, 0 | `pileup`: read filters (applied before the model) |
| `--ignore_overlaps` | true | `pileup`: count a site once where mates overlap |
| `--ploidy` | 2 | `pileup`: sample ploidy |
| `--gl_model` | `pileup` | `pileup`: `pileup` (per-read qualities) or `ad` (single error rate) |
| `--gl_epsilon` | 0.001 | `pileup`, `gl_model = ad`: error rate |
| `--mismap_floor_log10` | -4.5 | `pileup`: cap on a read's likelihood drop between alleles (GATK value) |
| `--squash_bq_below` | 18 | `pileup`: qualities below this are set to 6 (GATK PairHMM) |

### Outputs

Everything is under `${output_folder}/${individual}/`.

| File | Entry | Content |
|---|---|---|
| `<individual>.grch38.split.vcf.gz` (+ `.tbi`) | discovery, forcecall | **Main result.** Multisample VCF, biallelic records, one column per clone |
| `<individual>.grch38.vcf.gz` (+ `.tbi`) | discovery, forcecall | The concatenated VCF before the split (multiallelic records in forcecall) |
| `liftover/` | discovery, forcecall | Per-interval liftover outputs, including the reject VCFs; only if `--aligned_to grch37` |
| `sites/sites.vcf.gz`, `sites/sites.tsv` | forcecall | The union site list, in the build of the BAMs: `CHROM POS REF ALT NCALLERS` |
| `sites/ref_flips.tsv`, `sites/lift_reject.vcf.gz` | forcecall, lifted sites | Sites whose reference base differs between the builds; sites that did not lift |
| `gatk_forced/` | forcecall, `gatk` | Per interval: dropped records and given alleles GATK did not emit |
| `<individual>.grch38.split.given.vcf.gz` | forcecall, `gatk` | The split VCF restricted to the given alleles (`INFO/GIVEN=1`) |

The final file is named `.grch38.split.vcf.gz` even when `--aligned_to grch37` and no liftover ran.

### Execution profiles and configuration

- `docker` / `singularity`: containerized (`broadinstitute/gatk:4.4.0.0` for the `gatk` label). The `liftover`, `bwa` and `forcecall` containers are still `TODO` placeholders in `config/base.config`; fill them in or use `conda`.
- `conda`: set the environment paths per cluster (see `config/user_slurm.config`).
- `local`: local executor.
- `lsf` / `slurm`: cluster executors with array-batched submission for the per-clone and per-interval processes (`config/base.config` for LSF, `config/user_slurm.config` for Slurm). Aliased processes (`COMBINE_GVCFS_GGA`, `GENOTYPE_GVCFS_GGA`) need their own `withName` entries; the new `EXTRACT_PASS_SITES`, `SPLIT_SITES`, `PILEUP_COUNTS`, `COMPUTE_GL` and `GENOTYPE_GVCFS_FORCED` are listed in both.

Profiles combine, e.g. `-profile singularity,slurm`.

| File | Purpose |
|---|---|
| `nextflow.config` | Parameter defaults |
| `config/base.config` | Profiles, process resources, LSF settings, trace |
| `config/user_slurm.config`, `config/user.config` | Cluster-specific overrides (conda paths, scratch, Slurm) |
| `config/pipeline.info.config` | Manifest |
| `params/*.json` | Runtime parameters |

### Environments

| Recipe | Process label | Used by |
|---|---|---|
| `envs/variant_calling.yaml` (`nf_variant_calling`) | `gatk` | `prep_resources`, BAM validation, discovery, `gatk` engine, `process_vcf` (GATK 4.6.2, samtools, bcftools) |
| `envs/forcecall.yaml` (`nf_forcecall`) | `forcecall` | `build_sites`, `pileup` engine (python, pysam, bcftools, samtools; also pytest for the tests) |
| `envs/liftover.yaml` (`nf_liftover`) | `liftover` | `LIFTOVER_VCFS` |
| `envs/bwa.yaml` | `bwa` | `realign` |
| `envs/compare.yaml` (`snv_compare`) | | analysis scripts only (`scripts/`), not used by the pipeline |

```bash
mamba env create -f envs/variant_calling.yaml
mamba env create -f envs/forcecall.yaml
mamba env create -f envs/liftover.yaml
mamba env create -f envs/bwa.yaml        # realign entry
```

`forcecall` with the `pileup` engine still needs the `gatk` environment (reference index and scatter intervals use GATK). Install on Linux; the GATK recipe does not install on osx-arm64.

### Quick start

```bash
# Discovery
nextflow run main.nf -params-file params/params.json -profile singularity,slurm -c config/user_slurm.config

# Genotype existing calls (edit params/params_forcecall.json first)
nextflow run main.nf -entry forcecall -params-file params/params_forcecall.json -profile conda,lsf

# Same, with GATK and indels
nextflow run main.nf -entry forcecall -params-file params/params_forcecall.json -profile conda,lsf \
    --genotyper gatk --variant_types snps,indels

# Realign
nextflow run main.nf -entry realign -params-file params/params.json -profile singularity,slurm -c config/user_slurm.config
```

### Tests

```bash
pytest tests                 # unit tests: pileup counter, likelihoods (cross-checked against the structure of GATK's GenotypeLikelihoodCalculator)
tests/run_e2e.sh [workdir]   # end to end on a synthetic dataset (3 clones, incl. a triallelic position), checks the output against the simulated truth
```

`run_e2e.sh` needs `nextflow`, a python with pysam, `bcftools` and `samtools` on `PATH` (the `nf_forcecall` environment). It replaces GATK with the test-only shim `tests/e2e/gatk`. On macOS the existing modules also need GNU `grep` and bash 4+: pass `GNU_BIN=<dir with GNU grep>` and `BASH4=<bash>`. The `gatk` engine is only wiring-tested (`-stub-run`); it has not been run with GATK in this repository's tests.

### Scripts

- `scripts/invalidate_liftover.sh`: clears `LIFTOVER_VCFS` work-dir outputs so a `-resume` run re-executes the liftover step.
- `scripts/extract_gatk_clone.sh`, `scripts/extract_caveman.sh`, `scripts/compare_caveman_gatk.py`: compare the calls of one clone in a discovery-pipeline VCF with its CaVEMan calls (site overlap, AD/DP/VAF agreement, why sites are missing). Matching is done on the pre-liftover coordinates in `INFO/SRC_*`. Environment: `envs/compare.yaml`.

### Status

Tested: the unit tests, the `pileup` engine end to end on synthetic data (local, GATK shim), the `gatk` engine wiring in stub mode, and the bcftools normalisation of the site list. Not yet run on real data: the container images, the LSF/Slurm profiles with these entries, the GRCh37 liftover path of the new entry, the `gatk` engine with GATK (including `--force-output-intervals`), and the default read filters of the pileup counter, which should be compared with the counts of the existing caller on a small donor before large runs. Indels with `pileup` are not supported by design (use `--genotyper gatk`).

## Downstream focuses

- Enrichment of genomic features (e.g., CpG islands, histone binding motifs, distance from centromere) associated with ISM-violations
- Concordance with `treemut`
- Concordance with persistent DNA lesions
- Biological/Technical covariates with ISM-violation frequency
- Intersection of ISM-violations with "missing drivers" on expanded clades
- Implications on mutation rate heterogeneity across the genome

## License

MIT — see [LICENSE](LICENSE).

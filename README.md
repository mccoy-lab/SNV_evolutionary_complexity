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
| **forcecall** | `nextflow run main.nf -entry forcecall` | Genotypes the PASS calls of a previous caller (e.g. Sanger CaVEMan, one VCF per clone) in every clone BAM with HaplotypeCaller `--alleles` and joint genotyping. No discovery pass. |
| **realign** | `nextflow run main.nf -entry realign` | Re-aligns input BAMs to GRCh38 (BAM2FASTQ, BWA, MarkDuplicates). |

Both genotyping workflows end in the same `process_vcf` subworkflow and write the same file names, so downstream steps do not depend on which one was used.

**Which one?** Use *discovery* when there are no previous calls, or to find everything GATK sees. Use *forcecall* when per-clone calls already exist and the aim is the genotypes of that call set: it skips the genome-wide HaplotypeCaller pass, and the sites are the call set you trust (the other alleles GATK reports at those sites are kept and flagged).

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

1. **`prep_resources`** and **`validate_bams`**: as above (reference index, scatter intervals, sort check, BAM/reference contig check).
2. **`build_sites`**: from the existing calls (one VCF per clone), keep the records with `FILTER == existing_calls_filter` (default `PASS`), split multiallelics, left-align and trim against the reference (`bcftools norm -f`; records whose REF does not match the reference are dropped, so a wrong genome build gives an empty list and a clear error), keep `variant_types` (default SNVs). The union over all VCFs is written as one record per position (`CHROM, POS, REF`; all ALT alleles; `INFO/NCALLERS` = number of VCFs carrying each allele) and split by scatter interval. Intervals without sites are not run.
   - **Calls in GRCh37, BAMs in GRCh38** (`--existing_calls_build grch37 --aligned_to grch38`): the union is lifted to GRCh38 as sites before genotyping (`LIFT_SITES`, `bcftools +liftover`); the genotypes are never lifted. Where the two references differ at a site, the GRCh38 base becomes the REF and the GRCh37 reference base an ALT, so the record is multiallelic and every allele, the new reference included, is genotyped. Such sites are listed in `sites/ref_flips.tsv` with their source alleles (the called allele is the second source allele); sites that do not lift are in `sites/lift_reject.vcf.gz`.
3. **`gatk_force_call`**: the force-call pass of the discovery workflow, fed with the existing calls. `HAPLOTYPECALLER_GGA` (`--alleles`, GVCF, 100 bp padding) per clone and interval, `COMBINE_GVCFS_GGA`, then `GENOTYPE_GVCFS_FORCED`, which passes the sites to `GenotypeGVCFs --force-output-intervals` (by default GATK drops a site whose QUAL is below the call confidence, 30, which would silently remove weak given alleles; `--gga_force_output false` switches this off).
   - GenotypeGVCFs also reports what HaplotypeCaller assembled by itself, and trims given alleles that no clone supports (the site then has `ALT=.`). The records are kept whole, as in the discovery workflow (a multiallelic record cannot be rebuilt from its split lines without losing `AD` and `PL`). A record is kept if it is at a given (CHROM, POS, REF) and has at least one real alt allele, and gets `INFO/GIVEN` (Number=A): 1 for an allele of the existing calls, 0 for an allele that only GATK reports there. Dropped: records at any other position, and sites with no alt allele (`ALT=.`, or only `*`, on which `+liftover` hangs).
   - Per interval, `<output>/<individual>/gatk_forced/` has `*.dropped.vcf.gz` (the dropped records) and `*.missing.tsv` (given alleles GATK did not emit); the task log prints the counts.
4. **`process_vcf`**: as above. Then **`FILTER_GIVEN`** writes `<individual>.grch38.split.given.vcf.gz`, the split VCF restricted to the given alleles (`GIVEN=1`).

Clone names: the BAM file name up to the first `.` (`PD37580a_lo0002.sample.dupmarked.bam` gives `PD37580a_lo0002`). This differs from the discovery entry, which uses the whole name without `.bam`. The existing calls are not matched to BAMs by name: the union of sites is genotyped in every BAM.

**Multiallelic sites.** The unsplit VCF (`<individual>.grch38.vcf.gz`) has GATK's multiallelic records; use it to tell `0/1` and `0/2` (different somatic alleles) from `1/2`. The split VCF is made by the shared `SPLIT_MULTIALLELIC` (`bcftools norm -m -any`), exactly as for discovery: the PLs of each biallelic record are subsets of the multiallelic PLs, not renormalised, and a clone carrying another alt is `0/0` on the line of this allele.

**Differences from the discovery output**: the sites are those of the existing calls (CaVEMan reports one ALT per record, so a second SNV allele at a site appears only if another clone's call or GATK provides it); the output has the extra `INFO/GIVEN`; weak given alleles are forced out (`--force-output-intervals`), so a few low-QUAL sites exist that discovery filters; given alleles that GATK trims are only listed in `gatk_forced/*.missing.tsv`.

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
| `--chain` | hg19 to hg38 chain, required if `--aligned_to grch37` (liftover to GRCh38 at the end) or for lifted sites |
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
| `--variant_types` | `snps` | `bcftools -v` types to genotype, e.g. `snps,indels` |
| `--min_callers` | 1 | Keep alleles passing in at least N VCFs |
| `--gga_force_output` | true | Output every given site whatever its QUAL |

### Outputs

Everything is under `${output_folder}/${individual}/`.

| File | Entry | Content |
|---|---|---|
| `<individual>.grch38.split.vcf.gz` (+ `.tbi`) | discovery, forcecall | **Main result.** Multisample VCF, biallelic records, one column per clone |
| `<individual>.grch38.vcf.gz` (+ `.tbi`) | discovery, forcecall | The concatenated VCF before the split (multiallelic records in forcecall) |
| `liftover/` | discovery, forcecall | Per-interval liftover outputs, including the reject VCFs; only if `--aligned_to grch37` |
| `sites/sites.vcf.gz`, `sites/sites.tsv` | forcecall | The union site list, in the build of the BAMs: `CHROM POS REF ALT NCALLERS` |
| `sites/ref_flips.tsv`, `sites/lift_reject.vcf.gz` | forcecall, lifted sites | Sites whose reference base differs between the builds; sites that did not lift |
| `gatk_forced/` | forcecall | Per interval: dropped records and given alleles GATK did not emit |
| `<individual>.grch38.split.given.vcf.gz` | forcecall | The split VCF restricted to the given alleles (`INFO/GIVEN=1`) |

The final file is named `.grch38.split.vcf.gz` even when `--aligned_to grch37` and no liftover ran.

### Execution profiles and configuration

- `docker` / `singularity`: containerized (`broadinstitute/gatk:4.4.0.0` for the `gatk` label). The `liftover`, `bwa` and `forcecall` containers are still `TODO` placeholders in `config/base.config`; fill them in or use `conda`.
- `conda`: set the environment paths per cluster (see `config/user_slurm.config`).
- `local`: local executor.
- `lsf` / `slurm`: cluster executors with array-batched submission for the per-clone and per-interval processes (`config/base.config` for LSF, `config/user_slurm.config` for Slurm). Aliased processes (`COMBINE_GVCFS_GGA`, `GENOTYPE_GVCFS_GGA`) need their own `withName` entries; the forcecall processes `EXTRACT_PASS_SITES`, `SPLIT_SITES` and `GENOTYPE_GVCFS_FORCED` are listed in both.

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
| `envs/variant_calling.yaml` (`nf_variant_calling`) | `gatk` | `prep_resources`, BAM validation, discovery, `build_sites`, `gatk_force_call`, `process_vcf` (GATK 4.6.2, samtools, bcftools) |
| `envs/liftover.yaml` (`nf_liftover`) | `liftover` | `LIFTOVER_VCFS` |
| `envs/bwa.yaml` | `bwa` | `realign` |
| `envs/compare.yaml` (`snv_compare`) | | analysis scripts only (`scripts/`), not used by the pipeline |

```bash
mamba env create -f envs/variant_calling.yaml
mamba env create -f envs/liftover.yaml
mamba env create -f envs/bwa.yaml        # realign entry
```


### Quick start

```bash
# Discovery
nextflow run main.nf -params-file params/params.json -profile singularity,slurm -c config/user_slurm.config

# Genotype existing calls (edit params/params_forcecall.json first)
nextflow run main.nf -entry forcecall -params-file params/params_forcecall.json -profile conda,lsf

# Same, with indels
nextflow run main.nf -entry forcecall -params-file params/params_forcecall.json -profile conda,lsf \
    --variant_types snps,indels

# Realign
nextflow run main.nf -entry realign -params-file params/params.json -profile singularity,slurm -c config/user_slurm.config
```

### Tests

```bash
tests/run_stub.sh [workdir]   # wiring of the forcecall entry on a synthetic dataset (nextflow -stub-run), same build and lifted sites
```

Needs `nextflow`, a python with pysam, `bcftools` and `samtools` on `PATH`. On macOS the existing modules also need GNU `grep` and bash 4+: pass `GNU_BIN=<dir with GNU grep>` and `BASH4=<bash>`. GATK is not run by the test.

### Scripts

- `scripts/invalidate_liftover.sh`: clears `LIFTOVER_VCFS` work-dir outputs so a `-resume` run re-executes the liftover step.
- `scripts/extract_gatk_clone.sh`, `scripts/extract_caveman.sh`, `scripts/compare_caveman_gatk.py`: compare the calls of one clone in a discovery-pipeline VCF with its CaVEMan calls (site overlap, AD/DP/VAF agreement, why sites are missing). Matching is done on the pre-liftover coordinates in `INFO/SRC_*`. Environment: `envs/compare.yaml`.

### Status

`forcecall` has been run on one donor (10 clones, GRCh38 BAMs, GRCh37 CaVEMan calls with lifted sites) and compared with the discovery output on the same BAMs: genotypes agree in 99.9% of the shared sites, `PL` vectors are identical in 97%. Not yet run: the container images (the `TODO` entries in `config/base.config`) and the Slurm profile with this entry.

## Downstream focuses

- Enrichment of genomic features (e.g., CpG islands, histone binding motifs, distance from centromere) associated with ISM-violations
- Concordance with `treemut`
- Concordance with persistent DNA lesions
- Biological/Technical covariates with ISM-violation frequency
- Intersection of ISM-violations with "missing drivers" on expanded clades
- Implications on mutation rate heterogeneity across the genome

## License

MIT — see [LICENSE](LICENSE).

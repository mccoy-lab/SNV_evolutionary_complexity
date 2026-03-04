# Snakemake → Nextflow Porting Progress

Tracking the reimplementation of the `ebi-test` (Snakemake) pipeline into `nf-sanger` (Nextflow DSL2).

**Source branch:** `ebi-test` → `workflow/rules/variant_calling.smk`
**Target branch:** `nf-sanger`

---

## Pipeline Overview

Single-donor, multi-clone WGS pipeline:
1. Prepare reference genome (index + scatter intervals)
2. Per-sample, per-scatter gVCF generation (HaplotypeCaller)
3. Joint genotyping across all clones (GenomicsDBImport → GenotypeGVCFs)
4. Liftover GRCh37 → GRCh38 per scatter (bcftools liftover)
5. Merge scatters + split multiallelic sites → final VCF

---

## Nextflow Structure

```
main.nf
nextflow.config
config/
  base.config
  pipeline.info.config
  user.config
  test.config               ← memory overrides for local stub testing
params/
  params_test.json
envs/
  variant_calling.yaml      ← samtools, gatk4, bcftools
  liftover.yaml             ← bcftools-liftover-plugin
subworkflows/
  prep_resources/
    main.nf
    modules/
      create_reference_index.nf   ← rule: create_reference_index
      create_intervals.nf         ← rule: create_intervals
  variant_calling/
    main.nf
    modules/
      index_bam.nf                ← rule: index_bams
      haplotypecaller.nf          ← rule: haplotypecaller
      genomicsdb_import.nf        ← rule: genomicsDBimport
      genotype_gvcfs.nf           ← rule: genotype_gvcfs
  liftover/
    main.nf
    modules/
      liftover_vcfs.nf            ← rule: liftover_vcfs
      concatenate_vcfs.nf         ← rule: concatonate_vcfs
      split_multiallelic.nf       ← rule: split_multiallelic
```

---

## Rule-by-Rule Checklist

### Infrastructure
- ✅ `nextflow.config` (params defaults)
- ✅ `config/pipeline.info.config` (manifest)
- ✅ `config/base.config` (profiles + process resources + trace)
- ✅ `config/user.config` (HPC/slurm overrides)
- ✅ `config/test.config` (local memory overrides for stub testing)
- ✅ `params/params_test.json`
- ✅ `main.nf` (entry point + top-level workflow)
- ✅ `envs/variant_calling.yaml`
- ✅ `envs/liftover.yaml`

### Subworkflow: `prep_resources`
| Snakemake rule | Nextflow module | Status |
|---|---|---|
| `create_reference_index` | `CREATE_REFERENCE_INDEX` in `prep_resources/modules/create_reference_index.nf` | ✅ done |
| `create_intervals` (checkpoint) | `CREATE_INTERVALS` in `prep_resources/modules/create_intervals.nf` | ✅ done |
| *(subworkflow wiring)* | `prep_resources/main.nf` | ✅ done |

### Subworkflow: `variant_calling`
| Snakemake rule | Nextflow module | Status |
|---|---|---|
| `index_bams` | `INDEX_BAM` in `variant_calling/modules/index_bam.nf` | ✅ done |
| `haplotypecaller` | `HAPLOTYPECALLER` in `variant_calling/modules/haplotypecaller.nf` | ✅ done |
| `genomicsDBimport` | `GENOMICSDB_IMPORT` in `variant_calling/modules/genomicsdb_import.nf` | ✅ done |
| `genotype_gvcfs` | `GENOTYPE_GVCFS` in `variant_calling/modules/genotype_gvcfs.nf` | ✅ done |
| *(subworkflow wiring)* | `variant_calling/main.nf` | ✅ done |

### Subworkflow: `liftover`
| Snakemake rule | Nextflow module | Status |
|---|---|---|
| `liftover_vcfs` | `LIFTOVER_VCFS` in `liftover/modules/liftover_vcfs.nf` | ✅ done |
| `concatonate_vcfs` | `CONCATENATE_VCFS` in `liftover/modules/concatenate_vcfs.nf` | ✅ done |
| `split_multiallelic` | `SPLIT_MULTIALLELIC` in `liftover/modules/split_multiallelic.nf` | ✅ done |
| *(subworkflow wiring)* | `liftover/main.nf` | ✅ done |

---

## Key Design Notes

- **Input:** folder of per-clone `.bam` files; clone name derived from filename (`.bam` stripped)
- **Scatter/gather:** Snakemake `create_intervals` checkpoint → Nextflow `flatMap` on intervals directory; emits `val(interval_name), path(interval_file)` tuples
- **Reference broadcast:** `ref_ch` emitted as a value channel (`.first()`) from `prep_resources`; broadcasts to all scatter processes without being consumed
- **Cartesian product:** `INDEX_BAM.out.indexed_bams.combine(interval_ch)` generates all clone × interval combinations for `HAPLOTYPECALLER`
- **Scatter gather:** `groupTuple(by:0).join(interval_ch)` re-attaches interval file to grouped gVCFs for `GENOMICSDB_IMPORT`
- **Liftover gather:** `.flatten().collect()` on `LIFTOVER_VCFS` output assembles all per-scatter lifted VCFs for `CONCATENATE_VCFS`
- **LSF profile:** `array` and `queue` overrides scoped inside `lsf` profile only (not global `process {}`) to avoid breaking local executor
- **Java Xmx headroom:** `(task.memory.toGiga() * 0.85).intValue()` used for all GATK tools (vs Snakemake which used full `mem_mb`)
- **Conda envs:** `variant_calling.yaml` (GATK, samtools, bcftools) and `liftover.yaml` (bcftools +liftover plugin); install on Linux HPC — not compatible with osx-arm64
- **Stub testing:** use `nextflow run main.nf -c config/test.config -profile conda,local -params-file params/params_test.json -stub`; `-c` config overrides have highest priority and bypass the memory limit issue

---

## Pending / Next Steps

- [ ] Fill in conda env paths in `base.config` once environments installed on cluster (`withLabel: 'gatk'` and `withLabel: 'liftover'`)
- [ ] Replace `'TODO: bcftools+liftover container'` placeholder in docker/singularity profiles
- ✅ `span[hosts=1]` added globally to LSF `clusterOptions` — required on Sanger cluster for all multi-CPU jobs (esub rejects multi-CPU submissions without it)
- ✅ `array` directives scoped to `lsf` profile only for massively scattered processes (HAPLOTYPECALLER=200, GENOMICSDB_IMPORT=100, GENOTYPE_GVCFS=100, LIFTOVER_VCFS=100); `clusterOptions = '-o /dev/null'` added per-process — Sanger's `esub` rejects array submissions without `-o` and Nextflow drops it in array mode; **Note:** if cluster `user.config` sets `process { clusterOptions = '...' }` globally, add `-o /dev/null` there too
- ✅ `perJobMemLimit = true` added to LSF executor — Sanger requires memlimit (`-M`) = reservation (`rusage[mem=X]`); Nextflow defaults to per-slot `-M` for multi-CPU jobs (e.g., `-M 1024` for 4 CPUs × 4 GB) while keeping rusage as total (4096 MB), causing mismatch; `perJobMemLimit = true` forces total memory for both
- [ ] Run on Sanger cluster with `-profile conda,lsf`

---

## Status Legend
- ⬜ pending
- 🔄 in progress
- ✅ done

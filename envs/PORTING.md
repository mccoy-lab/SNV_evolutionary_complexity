# Snakemake → Nextflow Porting Progress

Historical log of the reimplementation of the `ebi-test` (Snakemake) pipeline into Nextflow DSL2. The port is complete; see [../README.md](../README.md) for current usage. The pipeline has since evolved past the original Snakemake scope (auto-batched joint genotyping, force-calling + re-genotyping pass to fix empty AD/PL fields, Slurm support, `realign` entry) — the structure/checklist below reflects the code as it stands now, not the original 1:1 port.

**Source branch:** `ebi-test` → `workflow/rules/variant_calling.smk`
**Target branch:** `nf-sanger`

---

## Pipeline Overview

Single-donor, multi-clone WGS pipeline:
1. Prepare reference genome (index + scatter intervals)
2. Per-clone, per-scatter gVCF generation (HaplotypeCaller), batched joint genotyping for site discovery (CombineGVCFs → GenotypeGVCFs), union of sites across batches
3. Force-calling re-genotyping pass at the union sites (per-clone GVCF-mode HaplotypeCaller → CombineGVCFs → GenotypeGVCFs) — replaced the original single-pass VCF-mode force-call, which could leave `AD`/`PL` empty for some samples
4. Liftover GRCh37 → GRCh38 per scatter (bcftools liftover), if needed
5. Merge scatters + split multiallelic sites → final VCF
6. *(alternate entry)* `realign` — re-align input BAMs to GRCh38 (bwa mem + markduplicates)

---

## Nextflow Structure

```
main.nf
nextflow.config
config/
  base.config
  pipeline.info.config
  user_slurm.config         ← example Slurm/Apptainer cluster overrides
params/
  params.json
envs/
  variant_calling.yaml      ← samtools, gatk4, bcftools
  liftover.yaml             ← bcftools-liftover-plugin
  bwa.yaml                  ← bwa, samtools (realign entry)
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
      check_resources.nf          ← BAM/reference contig validation (new)
      haplotypecaller.nf          ← rule: haplotypecaller (discovery pass)
      combine_gvcfs.nf            ← used for both discovery and force-call passes
      genotype_gvcfs.nf           ← used for both discovery and force-call passes
      union_sites.nf              ← union of discovery-pass sites across batches (new)
      haplotypecaller_gga.nf      ← rule: force-calling, now GVCF mode (was VCF mode)
  process_vcf/
    main.nf
    modules/
      liftover_vcfs.nf            ← rule: liftover_vcfs
      concatenate_vcfs.nf         ← rule: concatonate_vcfs
      split_multiallelic.nf       ← rule: split_multiallelic
  realign/
    main.nf
    modules/
      bwa_index.nf, bam2fastq.nf, bwa.nf, markduplicates.nf   ← new, no Snakemake equivalent
```

---

## Rule-by-Rule Checklist

### Infrastructure
- ✅ `nextflow.config` (params defaults)
- ✅ `config/pipeline.info.config` (manifest)
- ✅ `config/base.config` (profiles + process resources + trace)
- ✅ `config/user_slurm.config` (Slurm/Apptainer overrides, example)
- ✅ `params/params.json`
- ✅ `main.nf` (entry point + top-level workflow + `realign` entry)
- ✅ `envs/variant_calling.yaml`
- ✅ `envs/liftover.yaml`
- ✅ `envs/bwa.yaml`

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
| *(new — not in Snakemake)* | `CHECK_RESOURCES` in `variant_calling/modules/check_resources.nf` | ✅ done |
| `haplotypecaller` | `HAPLOTYPECALLER` in `variant_calling/modules/haplotypecaller.nf` | ✅ done |
| `genomicsDBimport` | replaced by `COMBINE_GVCFS` + `GENOTYPE_GVCFS` (batched discovery pass) | ✅ done |
| *(new — not in Snakemake)* | `UNION_SITES` in `variant_calling/modules/union_sites.nf` | ✅ done |
| `genotype_gvcfs` (force-call) | `HAPLOTYPECALLER_GGA` → `COMBINE_GVCFS_GGA`/`GENOTYPE_GVCFS_GGA` aliases (GVCF mode + re-genotype) | ✅ done |
| *(subworkflow wiring)* | `variant_calling/main.nf` | ✅ done |

### Subworkflow: `process_vcf` (was `liftover`)
| Snakemake rule | Nextflow module | Status |
|---|---|---|
| `liftover_vcfs` | `LIFTOVER_VCFS` in `process_vcf/modules/liftover_vcfs.nf` | ✅ done |
| `concatonate_vcfs` | `CONCATENATE_VCFS` in `process_vcf/modules/concatenate_vcfs.nf` | ✅ done |
| `split_multiallelic` | `SPLIT_MULTIALLELIC` in `process_vcf/modules/split_multiallelic.nf` | ✅ done |
| *(subworkflow wiring)* | `process_vcf/main.nf` | ✅ done |

### Subworkflow: `realign` (new — not in Snakemake)
| Nextflow module | Purpose |
|---|---|
| `BWA_INDEX` | index `--grch38` for realignment |
| `BAM2FASTQ` | `samtools fastq -T RG` (preserves read groups) |
| `BWA` | `bwa mem -T 30 -Y -p -C -H` reproducing the Sanger canpipe chain |
| `MARKDUPLICATES` | fixmate → sort → calmd → markdup |

---

## Key Design Notes

- **Input:** folder of per-clone `.bam` files; clone name derived from filename (`.bam` stripped)
- **Scatter/gather:** Snakemake `create_intervals` checkpoint → Nextflow `flatMap` on intervals directory; emits `val(interval_name), path(interval_file)` tuples
- **Reference broadcast:** `ref_ch` emitted as a value channel (`.first()`) from `prep_resources`; broadcasts to all scatter processes without being consumed
- **Cartesian product:** `INDEX_BAM.out.indexed_bams.combine(interval_ch)` generates all clone × interval combinations for `HAPLOTYPECALLER`
- **Scatter gather:** batched `groupTuple(by:[0,1]).combine(interval_ch, by:0)` re-attaches interval file to grouped gVCFs for `COMBINE_GVCFS`; the same pattern regroups per-clone GGA gVCFs (single `'gga_all'` batch) for `COMBINE_GVCFS_GGA`
- **Liftover gather:** `.collect()` on `LIFTOVER_VCFS`/pass-through output assembles all per-scatter VCFs for `CONCATENATE_VCFS`
- **LSF/Slurm profiles:** `array` and `queue`/`executor` overrides scoped inside the `lsf`/`slurm` profiles only (not global `process {}`) to avoid breaking the local executor. Aliased processes (`COMBINE_GVCFS_GGA`, `GENOTYPE_GVCFS_GGA` — see `include ... as` in `variant_calling/main.nf`) need their own `withName` entries under the alias; Nextflow config selectors match the alias, not the original process name, so they silently fall back to defaults (and a null `task.memory` crashes the `-Xmx` java-options line) if omitted.
- **Java Xmx headroom:** `(task.memory.toGiga() * 0.85).intValue()` used for all GATK tools (vs Snakemake which used full `mem_mb`)
- **Conda envs:** `variant_calling.yaml` (GATK, samtools, bcftools), `liftover.yaml` (bcftools +liftover plugin), `bwa.yaml` (bwa, samtools); install on Linux HPC — not compatible with osx-arm64
- **Stub testing:** use `nextflow run main.nf -profile conda,local -params-file params/params.json -stub`

---

## Pending / Next Steps

- [ ] Fill in conda env paths in `base.config` once environments installed on cluster (`withLabel: 'gatk'` and `withLabel: 'liftover'`)
- [ ] Replace `'TODO: bcftools+liftover container'` / `'TODO: bwa+samtools container'` placeholders in docker/singularity profiles
- ✅ `array = 50` set uniformly on all massively-scattered processes in both the `lsf` (`base.config`) and `slurm` (`user_slurm.config`) profiles, including the `COMBINE_GVCFS_GGA`/`GENOTYPE_GVCFS_GGA` aliases; `clusterOptions = '-o /dev/null'` added per-process for LSF (Sanger's `esub` rejects array submissions without `-o`, and Nextflow drops it in array mode)
- ✅ `perJobMemLimit = true` added to the LSF executor — Sanger requires memlimit (`-M`) = reservation (`rusage[mem=X]`); Nextflow defaults to per-slot `-M` for multi-CPU jobs while keeping rusage as total, causing a mismatch; `perJobMemLimit = true` forces total memory for both
- [ ] Run on Sanger cluster with `-profile conda,lsf`

---

## Status Legend
- ⬜ pending
- 🔄 in progress
- ✅ done

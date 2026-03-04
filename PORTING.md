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

## Planned Nextflow Structure

```
main.nf
nextflow.config
config/
  base.config
  pipeline.info.config
  user.config
params/
  params_test.json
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
- [ ] `nextflow.config` (params defaults)
- [ ] `config/pipeline.info.config` (manifest)
- [ ] `config/base.config` (profiles + process resources + trace)
- [ ] `config/user.config` (HPC/slurm overrides)
- [ ] `params/params_test.json`
- [ ] `main.nf` (entry points + top-level workflow)

### Subworkflow: `prep_resources`
| Snakemake rule | Nextflow module | Status |
|---|---|---|
| `create_reference_index` | `CREATE_REFERENCE_INDEX` in `prep_resources/modules/create_reference_index.nf` | ⬜ pending |
| `create_intervals` (checkpoint) | `CREATE_INTERVALS` in `prep_resources/modules/create_intervals.nf` | ⬜ pending |
| *(subworkflow wiring)* | `prep_resources/main.nf` | ⬜ pending |

The output channel emitted here should be a tuple of (S=100 elements): val('<interval_name>'), path('<interval_file>')
This is the interval_ch channel.
The interval name should be present also as the label of the process. 

### Subworkflow: `variant_calling`

variant_calling subworkflow will take two inputs:
1. An input channel, a named tuple of (N elements, one per each clone/bam-file): val('<clone_name>'), path('<bam_file>'). 
   This channel is the input_bam_ch channel.
   The clone name should be present also as the label of the process.
2. the interval_ch channel emitted by prep_resources.

| Snakemake rule | Nextflow module | Status |
|---|---|---|
| `index_bams` | `INDEX_BAM` in `variant_calling/modules/index_bam.nf` | ⬜ pending |

INDEX_BAM will process the input_bam_ch and return its output: a tuple of val('<clone_name>'), path('<bam_file>'), path('<bam_file_index>').
This named output is named indexed_bams.

Figure out the best strategy to combine INDEX_BAM.out.indexed_bams and interval_ch to create the channel bam_chunks:

tuple of val('<clone_name>'), val('<interval_name>'), path('<bam_file>'), path('<bam_file_index>'), path('<interval_file>')

This bam_chunks channel will be the input to HAPLOTYPECALLER. clone_name and interval_name will be used to create the label of each HAPLOTYPECALLER
process: something like "${clone_name}: ${interval_name}" (see my nf pipelines for actual synthax).

| `haplotypecaller` | `HAPLOTYPECALLER` in `variant_calling/modules/haplotypecaller.nf` | ⬜ pending |

HAPLOTYPECALLER will emit a single-channel, vcf_files:
val('<clone_name>'), val('<interval_name>'), path('<vcf_file>'), path('<vcf.gz.tbi_file>')
NB: since the next process will need to group files into the same folder, the written vcf_files and vcf.gz.tbi_file should contain clone and interval names in their filename
to ensure symlink of all files in the WD of the GENOMICSDB_IMPORT process

This vcf_files channel will be grouped according to <interval_name> key. This grouped tuple val('<interval_name>'), path('<vcf_files>'), path('<vcf.gz.tbi_files>')
will have N=n intervals elements. This grouped tuple will be called grouped_vcfs.

grouped_vcfs will be consumed by GENOMICSDB_IMPORT:

| `genomicsDBimport` | `GENOMICSDB_IMPORT` in `variant_calling/modules/genomicsdb_import.nf` | ⬜ pending |

<interval_name> will be used to label GENOMICSDB_IMPORT processes. 
GENOMICSDB_IMPORT will output the genomic_DB channel: val('<interval_name>'), path('<genomic_DB>')

| `genotype_gvcfs` | `GENOTYPE_GVCFS` in `variant_calling/modules/genotype_gvcfs.nf` | ⬜ pending |

GENOTYPE_GVCFS (NB: <interval_name> will be used to label GENOTYPE_GVCFS processes) will output the named tuple multisample_vcf:

val('<interval_name>'), path('<multi_sample_vcf_file>'), path('<multi_sample_vcf_file>')

NB: make sure to include interval names in multi_sample_vcf_file and multi_sample_vcf_file filename,
to ensure symlink of all files in the WD of the next process

| *(subworkflow wiring)* | `variant_calling/main.nf` | ⬜ pending |

The variant calling subworkflow should emit a single channel: multisample_vcf.

### Subworkflow: `liftover`

| Snakemake rule | Nextflow module | Status |
|---|---|---|
| `liftover_vcfs` | `LIFTOVER_VCFS` in `liftover/modules/liftover_vcfs.nf` | ⬜ pending |

The liftover subworkflow should take multisample_vcf channel as input. The output would be lifted_vcf channel

reject = outbase + "/liftover/failed/{scatter}.reject.vcf.gz",
lifted = protected(outbase + "/liftover/passed/{scatter}.grch38.vcf.gz"),
lifted_idx = protected(outbase + "/liftover/passed/{scatter}.grch38.vcf.gz.tbi")

val('<interval_name>'), path('<reject.vcf.gz>'), path('<lifted.grch38.vcf.gz>'), path('<lifted.grch38.vcf.gz.tbi>')

NB: make sure to include interval name in all output filenames,
to ensure symlink of all files in the WD of the next process

CONCATENATE_VCFS will take all lifted_vcf and concatenate them. To do so, all lifted_vcf elements need to be collected and passed to CONCATENATE_VCFS.
This new channel will be in the form:

path('lifted_vcfs'), path('lifted_vcfs_indexes').

If you have named all the preceeding outputs right, all of these files (1 lifted vcf and one index, with interval_name in their file name)
should be symlinked in CONCATENATE_VCFS folder.

| `concatonate_vcfs` | `CONCATENATE_VCFS` in `liftover/modules/concatenate_vcfs.nf` | ⬜ pending |

CONCATENATE_VCFS should emit a channel with a single, concatenated VCF: path('<merged.vcf.gz>')

This channel should be further processed by SPLIT_MULTIALLELIC:

| `split_multiallelic` | `SPLIT_MULTIALLELIC` in `liftover/modules/split_multiallelic.nf` | ⬜ pending |
| *(subworkflow wiring)* | `liftover/main.nf` | ⬜ pending |

into path('<final.vcf.gz>'). This sould be published to the output/individual/ folder.

Start by building this.


---

## Key Design Notes

- **Scatter/gather pattern:** Snakemake's `create_intervals` checkpoint → in Nextflow, intervals dir is passed as a channel, scatter files expanded with `.flatMap()`
- **Sample discovery:** Snakemake uses `glob_wildcards()` on input dir → Nextflow uses a CSV samplesheet passed via `params.input_csv`
- **Temp files:** Snakemake `temp()` → Nextflow intermediate outputs are automatically cleaned; only `publishDir` on final outputs
- **Protected outputs:** Snakemake `protected()` → Nextflow handles via `publishDir mode: 'copy'`
- **Resources:** Snakemake `threads`/`resources.mem_mb`/`resources.walltime` → Nextflow `cpus`/`memory`/`time` in `base.config`
- **Conda envs:** `variant_calling.yaml` (GATK, samtools, bcftools) and `liftover.yaml` (bcftools +liftover plugin) → two Docker/Singularity container labels

---

## Status Legend
- ⬜ pending
- 🔄 in progress
- ✅ done

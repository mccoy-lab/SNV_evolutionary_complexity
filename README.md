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

This branch implements step 1 above: a Nextflow DSL2 pipeline that turns a directory of per-clone BAM files from a single donor into a joint-genotyped, GRCh38, split-multiallelic VCF.

### Pipeline stages

1. **`prep_resources`** — index the calling reference (samtools faidx + GATK CreateSequenceDictionary) and scatter the genome into `--scatter_count` intervals (GATK SplitIntervals).
2. **`variant_calling`** — per-clone, per-interval variant discovery followed by a force-calling re-genotyping pass:
   - Index each input BAM and validate it against the reference (contig names/lengths must match; incompatible BAMs are dropped, not fatal to the run).
   - Validated clones are auto-batched (sorted by clone name, chunked by `--batch_size`) for the discovery pass: `HaplotypeCaller` (GVCF) per clone × interval → `CombineGVCFs` → `GenotypeGVCFs` per batch × interval.
   - The union of variant sites across all batches (per interval) is computed with `bcftools merge -m none` (sites-only).
   - **Force-calling pass:** every validated clone is re-run with `HaplotypeCaller --alleles --intervals <union sites> --interval-padding 100 -ERC GVCF`, then all clones' GVCFs are combined and jointly re-genotyped (`CombineGVCFs` → `GenotypeGVCFs`) to produce the final multisample VCF per interval. Force-calling in GVCF mode (rather than emitting a VCF directly under `--alleles`) avoids empty `AD`/`PL` fields for samples where local reassembly under genotype-given-alleles is marginal.
3. **`process_vcf`** — liftover GRCh37→GRCh38 per interval if `--aligned_to grch37` (`bcftools +liftover`), merge all scatter VCFs into one cohort VCF (GATK `MergeVcfs`), split multiallelic records into biallelic rows (`bcftools norm -m -any`).

### Inputs / outputs

| Parameter | Description |
|---|---|
| `--input_folder` | Directory of per-clone `.bam` files (clone name = filename sans `.bam`) |
| `--individual` | Donor individual identifier |
| `--output_folder` | Output directory (required) |
| `--grch37` / `--grch38` | Reference FASTA(s) — must have `.fai`/`.dict` or let `prep_resources` build them |
| `--chain` | hg19→hg38 liftover chain (required if `--aligned_to grch37`) |
| `--aligned_to` | `grch37` or `grch38` — which reference the input BAMs are aligned to |
| `--scatter_count` | Number of genomic scatter intervals (default 100) |
| `--batch_size` | Clones per batch in the discovery joint-genotyping pass (default 40) |

Run `nextflow run main.nf --help` for the full usage banner.

### Execution profiles

- `docker` / `singularity` — containerized (`broadinstitute/gatk:4.4.0.0`; liftover/bwa containers still TODO in `config/base.config`)
- `conda` — points at env paths configured per-cluster (see `config/user_slurm.config` for an example)
- `local` — local executor
- `lsf` / `slurm` — cluster executors with array-batched submission for all per-clone/per-interval processes (`config/base.config` for LSF, `config/user_slurm.config` for Slurm)

Profiles combine, e.g. `-profile singularity,slurm`.

### Quick start

```bash
# Full pipeline
nextflow run main.nf \
    -params-file params/params.json \
    -profile docker

# On an HPC cluster (Slurm + Singularity), with a user-supplied cluster config
nextflow run main.nf \
    -params-file params/params.json \
    -profile singularity,slurm \
    -c config/user_slurm.config

# Realign entry
nextflow run main.nf -entry realign \
    -params-file params/params.json \
    -profile singularity,slurm \
    -c config/user_slurm.config
```

### Conda environments

```bash
mamba env create -f envs/variant_calling.yaml   # gatk4, samtools, bcftools
mamba env create -f envs/liftover.yaml          # bcftools-liftover-plugin
mamba env create -f envs/bwa.yaml               # bwa, samtools (realign entry)
```

Install on Linux (not compatible with osx-arm64).

### Scripts

- `scripts/invalidate_liftover.sh` — clears `LIFTOVER_VCFS` work-dir outputs so a `-resume` run re-executes the liftover step.

## Downstream focuses

- Enrichment of genomic features (e.g., CpG islands, histone binding motifs, distance from centromere) associated with ISM-violations
- Concordance with `treemut`
- Concordance with persistent DNA lesions
- Biological/Technical covariates with ISM-violation frequency
- Intersection of ISM-violations with "missing drivers" on expanded clades
- Implications on mutation rate heterogeneity across the genome

## License

MIT — see [LICENSE](LICENSE).

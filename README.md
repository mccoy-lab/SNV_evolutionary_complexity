# SNV_evolutionary_complexity

Detection of complex ancestries among somatic mutations in clone-based WGS data.

This repository implements the data-preprocessing stage of the pipeline: **nf-scWGS-pp**, a Nextflow DSL2 pipeline that turns a directory of per-clone BAM files from a single donor into a joint-genotyped, GRCh38, split-multiallelic VCF.

## Pipeline overview

1. **`prep_resources`** — index the calling reference (samtools faidx + GATK CreateSequenceDictionary) and scatter the genome into `--scatter_count` intervals (GATK SplitIntervals).
2. **`variant_calling`** — per-clone, per-interval variant discovery followed by a force-calling re-genotyping pass:
   - Index each input BAM and validate it against the reference (contig names/lengths must match; incompatible BAMs are dropped, not fatal to the run).
   - Validated clones are auto-batched (sorted by clone name, chunked by `--batch_size`) for the discovery pass: `HaplotypeCaller` (GVCF) per clone × interval → `CombineGVCFs` → `GenotypeGVCFs` per batch × interval.
   - The union of variant sites across all batches (per interval) is computed with `bcftools merge -m none` (sites-only).
   - **Force-calling pass:** every validated clone is re-run with `HaplotypeCaller --alleles --intervals <union sites> --interval-padding 100 -ERC GVCF`, then all clones' GVCFs are combined and jointly re-genotyped (`CombineGVCFs` → `GenotypeGVCFs`) to produce the final multisample VCF per interval. Force-calling in GVCF mode (rather than emitting a VCF directly under `--alleles`) avoids empty `AD`/`PL` fields for samples where local reassembly under genotype-given-alleles is marginal.
3. **`process_vcf`** — liftover GRCh37→GRCh38 per interval if `--aligned_to grch37` (`bcftools +liftover`), merge all scatter VCFs into one cohort VCF (GATK `MergeVcfs`), split multiallelic records into biallelic rows (`bcftools norm -m -any`).

## Inputs / outputs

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

## Execution profiles

- `docker` / `singularity` — containerized (`broadinstitute/gatk:4.4.0.0`; liftover/bwa containers still TODO in `config/base.config`)
- `conda` — points at env paths configured per-cluster (see `config/user_slurm.config` for an example)
- `local` — local executor
- `lsf` / `slurm` — cluster executors with array-batched submission for all per-clone/per-interval processes (`config/base.config` for LSF, `config/user_slurm.config` for Slurm)

Profiles combine, e.g. `-profile singularity,slurm`.

## Quick start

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

## Conda environments

```bash
mamba env create -f envs/variant_calling.yaml   # gatk4, samtools, bcftools
mamba env create -f envs/liftover.yaml          # bcftools-liftover-plugin
mamba env create -f envs/bwa.yaml               # bwa, samtools (realign entry)
```

Install on Linux (not compatible with osx-arm64).

## Scripts

- `scripts/invalidate_liftover.sh` — clears `LIFTOVER_VCFS` work-dir outputs so a `-resume` run re-executes the liftover step.

## License

MIT — see [LICENSE](LICENSE).

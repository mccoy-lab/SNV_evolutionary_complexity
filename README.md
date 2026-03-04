# Detection of complex ancestries among somatic mutations in clone-based WGS data.

This repository contains the analysis pipelines for examining complex evolutionary histories of somatic variants within a population somatic lineages (WGS data).

## Pipeline overview

Each run will process a full cohort of clones derived from a single donor. This maximizes the actionable output without over-burdening computational resources.

1. **Data preprocessing:** *Variant calling from clone-based WGS data* — implemented as `nf-sanger` (Nextflow DSL2, `nf-sanger` branch)
2. **Somatic variant filtering:** *Isolation of somatic variants from multi-sample VCF*
3. **Phylogenetic inference:** *Reconstructing phylogenetic history using SNVs*
4. **Stochastic character mapping:** *Infer evolutionary history of each somatic SNV*

### nf-sanger: variant calling pipeline

`nf-sanger` is a Nextflow DSL2 pipeline for somatic variant calling from clone-based WGS data. It takes a directory of per-clone BAM files (one per clone) and a donor identifier, and produces a joint-genotyped, GRCh38-lifted, split-multiallelic VCF.

**Subworkflows:**
- `prep_resources` — index reference (samtools faidx + GATK CreateSequenceDictionary), scatter genome into intervals (GATK SplitIntervals)
- `variant_calling` — index BAMs, run HaplotypeCaller per clone × interval, joint genotyping via GenomicsDBImport → GenotypeGVCFs
- `liftover` — liftover per-scatter VCFs (GRCh37→GRCh38, bcftools +liftover), merge scatters, split multiallelic sites

**Quick start (local stub test):**
```bash
nextflow run main.nf \
    -c config/test.config \
    -profile conda,local \
    -params-file params/params_test.json \
    -stub
```

**Run on HPC (LSF + conda):**
```bash
nextflow run main.nf \
    -params-file params/params_<individual>.json \
    -profile conda,lsf \
    -c config/user.config
```

**Conda environments** (install on Linux HPC before first run):
```bash
mamba env create -f envs/variant_calling.yaml   # GATK, samtools, bcftools
mamba env create -f envs/liftover.yaml           # bcftools-liftover-plugin
```
Then set the conda paths in `config/base.config` under the `conda` profile.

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
4. [ ] [Williams et al. 2022. *Life histories of myeloproliferative neoplasms inferred from phylogenies*](https://www.nature.com/articles/s41586-021-04312-6) - **Blood**, 12 donors, 1088 clones
5. [ ] [Mitchell et al. 2025. *The long-term effects of chemotherapy on normal blood cells*](https://www.nature.com/articles/s41588-025-02234-x) - **Blood**, 23 donors, ~1000 clones

## Resource files
This pipeline uses several public resources. A list of each required data set (and a link to its source) is below:
- GRCh37 human genome assembly (`GRCh38.d1.vd1.fa` accessible via the [GATK resource bundle](https://gatk.broadinstitute.org/hc/en-us/articles/360035890811-Resource-bundle))
- GRCh38 human genome assembly (`hs37d5.fa` accessible via the [GATK resource bundle](https://gatk.broadinstitute.org/hc/en-us/articles/360035890811-Resource-bundle))
- hg19 $\rightarrow$ hg39 chain file (`h19ToHg38.over.chain.gz` accessible via [UCSC genome browser](https://hgdownload.soe.ucsc.edu/downloads.html))

## Progress
Last updated: 03/04/2026

**Pipeline components**
1. [x] **Data preprocessing:** `nf-sanger` Nextflow DSL2 pipeline implemented (`nf-sanger` branch). Accepts a folder of per-clone BAM files (no EGA/CRAM conversion required). See `envs/PORTING.md` for full porting notes.
2. [ ] **Somatic variant filtering:** Because matched normals do not exist for some data sets (e.g., *Mitchell et al. 2023*), the validation and implementation of `pGermlinePoly` has been accelerated (Bayesian inference of germline polymorphism). Beyond that, the rest of the filtering steps will be copied from the methods used in *Schratz et al. (in prep)* (combination of [`Sequoia` heuristics](https://www.nature.com/articles/s41596-024-00962-8) and our own bespoke algorithms).
3. [x] **Phylogenetic inference:** This `Snakefile` will be taken from the *Schratz et al. (in prep)* manuscript
4. [ ] **Stochastic character mapping:** Once the prior components are completed, this repository will be merged with [https://github.com/mtassia/somatic_mutation_scm](https://github.com/mtassia/somatic_mutation_scm) and the method will be extended to accommodate multiallelic sites.

## Pipeline rulegraph

![Pipeline Rule Graph](docs/rulegraph.jpg)

## Downstream focuses
- Enrichment of genomic features (e.g., CpG islands, histone binding motifs, distance from centromere) associated with ISM-violations
- Concordance with `treemut`
- Concordance with persistent DNA lesions
- Biological/Technical covariates with ISM-violation frequency
- Intersection of ISM-violations with "missing drivers" on expanded clades
- Implications on mutation rate heterogeneity across the genome

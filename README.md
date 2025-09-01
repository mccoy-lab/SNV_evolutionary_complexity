# Detection of complex ancestries among somatic mutations in clone-based WGS data

## Pipeline overview

Each run will process a full cohort of clones derived from a single donor. This maximizes the actionable output without over-burdening computational resources.

1. **Data preprocessing:** *Variant calling from clone-based WGS data (`cram` -> `vcf`)*
2. **Somatic variant filtering:** *Isolation of somatic variants from multi-sample VCF*
3. **Phylogenetic inference:** *Reconstructing phylogenetic history using SNVs*
4. **Stochastic character mapping:** *Infer evolutionary history of each somatic SNV*

## Data acquisition
1. [DeBoy et al. 2023. *Familial clonal hematopoiesis in a long telomere syndrome*](https://www.nejm.org/doi/10.1056/NEJMoa2300503) - **Blood**, 3 donors, 150 clones
2. Schratz et al. *in prep* - **Blood**, 5 donors, ~ 300 clones
3. [Mitchell et al. 2022. *Clonal hynamics of haematopoiesis across the human lifespan*](https://www.nature.com/articles/s41586-022-04786-y) - **Blood**, 10 donors, 3579 clones
4. ...

## Progress

**Pipeline components**
1. **Data preprocessing:** `smk` is written, but did not appropriately batch on the `genomicDBimport` rule. After introducing `temp()` functions to remove intermediate output, the pipeline is prematurely deleting these outputs, thus introducting fatal errors for downstream opperations. Additionally, a simplified version of this `smk` needs to be written that can be used with input `bam` files that aren't stored in the *EGA* format (where each clone is split into $N$ `cram` files, where $N$ is the number of sequencing lanes or runs).
2. **Somatic variant filtering:** Because matched normals do not exist for *Mitchell et al. (2023)*, the validation and implementation of `pGermlinePoly` has been accelerated (Bayesian inference of germline polymorphism). Beyond that, the rest of the filtering steps will be copied from the methods used in *Schratz et al. (in prep)* (combination of `Sequoia` methods and our own bespoke algorithms).
3. **Phylogenetic inference:** This `smk` will be taken from the *Schratz et al. (in prep)* manuscript
4. **Stochastic character mapping:** Once the prior components are completed, this repository will be merged with [https://github.com/mtassia/somatic_mutation_scm](https://github.com/mtassia/somatic_mutation_scm)

### Pipeline rulegraph

![Pipeline Rule Graph](docs/rulegraph.jpg)
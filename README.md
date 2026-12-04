# SNV_evolutionary_complexity

Detection of complex ancestries among somatic mutations in clone-based WGS data.

## Project overview

Each run processes a full cohort of clones derived from a single donor. This maximizes the actionable output without over-burdening computational resources.

1. **Data preprocessing:** *Variant calling from clone-based WGS data*
2. **Somatic variant filtering:** *Isolation of somatic variants from multi-sample VCF*
3. **Phylogenetic inference:** *Reconstructing phylogenetic history using SNVs*
4. **Stochastic character mapping:** *Infer evolutionary history of each somatic SNV*

## Data acquisition

1. [x] [DeBoy et al. 2023. *Familial clonal hematopoiesis in a long telomere syndrome*](https://www.nejm.org/doi/10.1056/NEJMoa2300503) - **Blood**, 3 donors, 150 clones
2. [x] [Schratz et al. 2026. *Parallel evolution of TERT promoter mutations in human hematopoietic stem cells*](https://doi.org/10.1016/j.stem.2026.11.011) - **Blood**, 5 donors, ~300 clones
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

## Downstream focuses

- Enrichment of genomic features (e.g., CpG islands, histone binding motifs, distance from centromere) associated with ISM-violations
- Concordance with `treemut`
- Concordance with persistent DNA lesions
- Biological/Technical covariates with ISM-violation frequency
- Intersection of ISM-violations with "missing drivers" on expanded clades
- Implications on mutation rate heterogeneity across the genome

## License

MIT — see [LICENSE](LICENSE).

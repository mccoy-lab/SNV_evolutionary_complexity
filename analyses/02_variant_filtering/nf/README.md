## Somatic variant filtering pipeline

This directory contains a Nextflow pipeline that filters the joint-genotyped VCFs produced by [01_data_preprocessing](../01_data_preprocessing/) down to somatic SNVs. It is based on the methods in [Coorens et al. 2024](https://www.nature.com/articles/s41596-024-00962-8) (Sequoia) and `SomaticFilterAmalgam.R` (mccoy-lab/shortTL_hematopoiesis).

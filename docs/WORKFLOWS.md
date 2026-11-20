# Workflows: full discovery and GATK forcecall

Both workflows take per-clone BAMs of one donor and write the same multisample VCF (`<individual>.grch38.split.vcf.gz`, one biallelic record per allele, one column per clone, `GT:AD:DP:GQ:PL`). They differ in where the sites come from.

| | **Full discovery** (default entry) | **Forcecall** (`-entry forcecall`) |
|---|---|---|
| Sites | Found by HaplotypeCaller in every clone (genome-wide), unioned | PASS calls of an existing caller (e.g. CaVEMan, one VCF per clone), unioned |
| Needs | BAMs | BAMs + one VCF per clone (a FILTER column) |
| Genotyping | HaplotypeCaller `--alleles` at the union, joint GenotypeGVCFs | the same, at the existing-call sites |
| Use when | no previous calls, or to see everything GATK finds | per-clone calls exist and you want their genotypes |

```
FULL     BAMs -> prep_resources -> variant_calling -----------------------------------> process_vcf -> VCFs
                                   discovery: HC gVCF -> combine -> genotype -> union sites
                                   force-call: HC --alleles gVCF -> combine -> genotype
FORCECALL BAMs ---------------------------> validate_bams -> gatk_force_call ---------> process_vcf -> VCFs -> FILTER_GIVEN
          existing VCFs -> build_sites (extract PASS, merge, [lift], split by interval) ----^
```

## 1. Full discovery

Clone name = BAM file name without `.bam`. Scatter: `scatter_count` genomic intervals (chr1-22, X, Y, M; contigs are not mixed).

| subworkflow | process | what it does | unit |
|---|---|---|---|
| `prep_resources` | `CREATE_REFERENCE_INDEX` | `samtools faidx`, GATK `CreateSequenceDictionary` for the reference of `aligned_to` | once |
| | `CREATE_INTERVALS` | GATK `SplitIntervals --scatter-count N --dont-mix-contigs` | once |
| | `CHECK_BAM_SORT` | reads the `@HD SO` tag; sorts and indexes if not coordinate-sorted, otherwise links | clone |
| `variant_calling` | `INDEX_BAM` | `samtools index` | clone |
| | `CHECK_RESOURCES` | every reference contig must be in the BAM header with the same length; incompatible clones are dropped | clone |
| | `HAPLOTYPECALLER` | `--emit-ref-confidence GVCF` per interval | clone x interval |
| | `COMBINE_GVCFS` | CombineGVCFs of one batch (`batch_size` clones, sorted by name) | batch x interval |
| | `GENOTYPE_GVCFS` | drops records with no usable PL (`N_ALT>1` and no genotype with PL and DP/GQ), then GenotypeGVCFs: discovery genotypes | batch x interval |
| | `UNION_SITES` | `bcftools merge -m none` over the batches (header-only VCFs skipped), sites only | interval |
| | `HAPLOTYPECALLER_GGA` | `--alleles <union> --intervals <union> --interval-padding 100 -ERC GVCF`: force-call every union allele in every clone | clone x interval |
| | `COMBINE_GVCFS_GGA` | CombineGVCFs of all clones (`gga_all`) | interval |
| | `GENOTYPE_GVCFS_GGA` | same pre-filter, final joint genotyping: fills `AD`, `DP`, `GQ`, `PL` for every clone | interval |
| `process_vcf` | `LIFTOVER_VCFS` | only if `aligned_to = grch37`: `bcftools +liftover --write-src` to GRCh38, rejects kept | interval |
| | `CONCATENATE_VCFS` | GATK `MergeVcfs` of the interval VCFs | once |
| | `SPLIT_MULTIALLELIC` | `bcftools norm -m -any` | once |

Inputs: `input_folder` (BAMs), `individual`, `output_folder`, `grch37`/`grch38` (FASTA), `chain` (if lifting), `aligned_to`, `scatter_count`, `batch_size`. Outputs in `<output_folder>/<individual>/`: `<individual>.grch38.vcf.gz` (multiallelic records), `<individual>.grch38.split.vcf.gz` (+ `.tbi`), `liftover/` (per-interval lifted and reject VCFs).

## 2. Forcecall (GATK engine)

Clone name = BAM file name up to the first `.`. The existing calls are not matched to BAMs by name: the union of sites is genotyped in every BAM.

| subworkflow | process | what it does | unit |
|---|---|---|---|
| `prep_resources`, `validate_bams` | as above (`INDEX_BAM`, `CHECK_RESOURCES`) | reference index, intervals, sort check, contig check | |
| `build_sites` | `EXTRACT_PASS_SITES` | `bcftools view -f <filter>`, `norm -f ref -c x -m -any` (left-align, split, drop records whose REF is wrong for the build), keep `variant_types`, unique `CHROM POS REF ALT` | existing VCF |
| | `MERGE_SITES` | union with `NCALLERS` (number of VCFs carrying each allele); `min_callers`; ordered by the reference | once |
| | `LIFT_SITES` | only if `existing_calls_build = grch37` and `aligned_to = grch38`: lifts the sites (not the genotypes); where the references differ the GRCh38 base becomes REF and the old reference an ALT; writes `ref_flips.tsv` and the reject VCF | once |
| | `SITES_VCF` | one multiallelic record per position (`NCALLERS` per ALT) | once |
| | `SPLIT_SITES` | sites of each scatter interval; empty intervals are not run | interval |
| `gatk_force_call` | `HAPLOTYPECALLER_GGA` | as in discovery, at the sites | clone x interval |
| | `COMBINE_GVCFS_GGA` | as in discovery | interval |
| | `GENOTYPE_GVCFS_FORCED` | pre-filter, then GenotypeGVCFs with `--force-output-intervals` (weak given sites are not dropped by the QUAL threshold). Keeps records at a given position and REF that have a real alt; adds `INFO/GIVEN` (1 given allele, 0 only GATK); records elsewhere, and sites with no alt (`ALT=.`, or only `*`), go to side files | interval |
| `process_vcf` | as above | no liftover when `aligned_to = grch38` | |
| | `FILTER_GIVEN` | `bcftools view -i INFO/GIVEN=1` on the split VCF | once |

Inputs: those of discovery plus `existing_calls` (file, glob or directory, one VCF per clone), `existing_calls_filter` (default `PASS`), `existing_calls_build`, `variant_types` (`snps`, or `snps,indels`), `min_callers`, `gga_force_output`. Outputs in `<output_folder>/<individual>/`: `<individual>.grch38.vcf.gz`, `.split.vcf.gz`, `.split.given.vcf.gz` (given alleles only), `sites/` (`sites.vcf.gz`, `sites.tsv`, `ref_flips.tsv`, `lift_reject.vcf.gz`), `gatk_forced/` (per interval `*.dropped.vcf.gz`, `*.missing.tsv`), `liftover/` (if lifting genotypes).

## 3. Points to know when reading the outputs

- **Same format, different sites.** At the sites both cover, genotypes agree in 99.9% of sample-sites and the `PL` values correlate at r = 0.9995 overall in both donors (lower at depth below 10 reads). See `scratch/code/README.md` and `scratch/report/` for the numbers.
- **Multiallelic sites.** The unsplit VCF keeps GATK's multiallelic records (`0/1` versus `0/2` versus `1/2`). In the split VCF a clone carrying another alt is `0/0` on this allele's line and the `PL` is a non-renormalised subset. CaVEMan writes one ALT per record, so a second SNV allele appears only from another clone's call or from GATK (`GIVEN=0`).
- **Missing data.** A no-call is `./.` in both; `AD`, `DP`, `PL` may be `.` or `0,0,0` depending on the clone's gVCF record. Test missingness on `GT`.
- **Builds.** GRCh37 BAMs are genotyped in GRCh37 and lifted per interval (`aligned_to = grch37`); at sites where the reference base differs the lifted record has `.` in `AD`/`PL` for the new reference. GRCh38 BAMs with GRCh37 calls avoid this (`existing_calls_build = grch37`).
- **Weak given alleles.** About 8.6% of given alleles in PD50306 are not emitted by GenotypeGVCFs (trimmed when no clone supports them); they are listed in `gatk_forced/*.missing.tsv`.
- **Duplicates.** Two source positions lifting to one GRCh38 position give identical duplicate keys (rare, in both workflows).

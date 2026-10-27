# Plan: `forcecall` entrypoint (branch `leaner`)

## Context
The current pipeline (default entry in `main.nf`) calls variants de novo with HaplotypeCaller and ends in a joint-genotyped, split-multiallelic VCF. A comparison on one clone (`PD37580a_lo0002`) showed CaVEMan PASS SNVs are 99.4% recovered by GATK with close AD/DP, and that an AD/quality-based genotype model reproduces GATK's best genotype at PASS sites. The new entry replaces discovery + GATK genotyping with: pre-existing per-clone calls -> union PASS site list -> pileup force-call in every clone BAM -> genotype likelihoods -> same final VCF as today.

Goal: `nextflow run main.nf -entry forcecall -params-file ... -profile ...` takes `input_folder` (BAMs) and `existing_calls` (VCF(s) with a FILTER column to select PASS on) and produces `${output_folder}/${individual}/${individual}.grch38.split.vcf.gz` (+ `.tbi`), the same name and layout as the current final output. The default workflow and the `realign` entry are untouched.

## Inputs (params)
- `input_folder`: directory of clone BAMs. Clone name = filename prefix before the first `.` (as in the `realign` entry), so `PD37580a_lo0002.sample.dupmarked.bam` -> `PD37580a_lo0002`; these become the VCF sample columns.
- `existing_calls`: a file, glob or directory of VCF(s). One VCF per clone (e.g. CaVEMan `*.flag.vcf.gz`); a single multisample VCF also works with the same code.
- `existing_calls_filter` (default `PASS`), `snv_only` (default true), `min_callers` (default 1: keep sites PASS in >= N source VCFs).
- Force-call: `min_mq`, `min_bq`, `squash_bq_below` (default 18 -> 6, as GATK's HMM), and the pileup read filters (excluded flags 0x4, 0x100, 0x200, 0x400, 0x800 by default). Defaults are tuned in validation.
- Genotype model: `ploidy` (default 2), `gl_model` = `pileup` (default, per-read) or `ad` (AD-only), `gl_epsilon` (for `ad`, default 1e-3), `mismap_floor_log10` (default -4.5).
- Existing params reused unchanged: `individual`, `output_folder`, `grch37`, `grch38`, `chain`, `aligned_to`, `scatter_count`. Recommended `scatter_count` ~20 for this entry (light jobs).

## Workflow wiring (new entry `workflow forcecall` in `main.nf`)
1. `input_bam_ch` from `input_folder`.
2. `prep_resources(input_bam_ch)` reused unchanged: reference index, scatter intervals, BAM sort check. Emits `sorted_bam_ch`, `interval_ch`, `ref_ch`.
3. **`build_sites`** (new):
   - `EXTRACT_PASS_SITES` (per VCF): `bcftools view -f PASS -v snps` (filter value from param), sites-only, `bcftools norm -m -any`, bgzip + index. Fails fast if contig names do not match the reference `.fai`.
   - `MERGE_SITES` (once): concatenate all, count the number of source VCFs per (CHROM, POS, REF, ALT), apply `min_callers`, sort, index. Emits `sites.vcf.gz` (INFO/NCALLERS) and `sites.tsv`.
   - `SPLIT_SITES` (per interval): `bcftools view -R` on the interval; emits only intervals with >= 1 site.
4. **`force_call`** (new): `PILEUP_COUNTS` per (clone x interval-with-sites). `bin/force_call/pileup_counts.py` (pysam) writes, for each site, the reads supporting REF, ALT and "other" with a histogram of `Q = min(BQ, MQ)` per allele, plus DP. Skips deletions and ref-skips, applies the read filters. Output: `counts.tsv.gz`.
5. **`genotype_likelihoods`** (new): `COMPUTE_GL` per interval: gathers all clones' counts for that interval (`groupTuple`) and `bin/genotype_likelihoods/compute_gl.py` writes a per-interval multisample VCF `tuple(interval_name, vcf, tbi)`, the same shape as `variant_calling.out.multisample_vcf`.
6. `process_vcf(...)` reused unchanged: liftover if `aligned_to == 'grch37'`, concatenate, `SPLIT_MULTIALLELIC` (a no-op on our already-biallelic records, but it fixes the output name and layout).

## Genotype-likelihood model (`compute_gl.py`)
Biallelic record, ploidy p, genotype k = alt copies, f = k/p. For each read with integer quality Q (after `squash_bq_below`), e = 10^(-Q/10). P(read|allele supported) = 1-e; P(read|other allele) = max(e/3, (1-e)·10^mismap_floor_log10) (GATK's best-4.5 floor in `normalizeLikelihoods`). A read supporting neither allele contributes e/3 under both. Per read: `f·P(read|alt) + (1-f)·P(read|ref)`; log10 L(k) = sum over reads (counts x histogram, so exact; same as GATK's per-sample formula in `GenotypeLikelihoodCalculator`). PL = round(-10·(log L - max)), uncapped like GATK. GT = argmin PL (ties -> lower alt count); `./.` when DP = 0. GQ = second-lowest PL capped at 99.
`gl_model=ad` uses a single `gl_epsilon` on the AD counts.

## Output format vs current
Same: file name and layout (`${individual}.grch38.split.vcf.gz` + `.tbi` under `${output_folder}/${individual}/`), biallelic split records, one column per clone, FORMAT `GT:AD:DP:GQ:PL` (AD = ref,alt), PL length 3 for ploidy 2, `SRC_CHROM/SRC_POS/SRC_REF_ALT` added by liftover when `aligned_to=grch37`.
Different: INFO is minimal (`NCALLERS`, AC, AN, AF, DP) instead of GATK's annotations (QD, FS, MQ...); no `MIN_DP`, `SB`, `RGQ`, `PGT`; PLs come from our model, not the PairHMM; AD counts are pileup counts with our filters; GT is from the PL alone (no allele-frequency prior). Nothing in the repo currently reads those GATK-only fields.

## Files
New:
- `subworkflows/build_sites/main.nf` + `modules/{extract_pass_sites,merge_sites,split_sites}.nf`
- `subworkflows/force_call/main.nf` + `modules/pileup_counts.nf`
- `subworkflows/genotype_likelihoods/main.nf` + `modules/compute_gl.nf`
- `bin/force_call/pileup_counts.py`, `bin/genotype_likelihoods/compute_gl.py` (called as `${projectDir}/bin/<sub>/<script>`)
- `envs/forcecall.yaml` (python, pysam, numpy, bcftools, samtools), `tests/` (pytest), `params/params_test.json`

Modified:
- `main.nf` (add `forcecall` workflow, includes, help text), `nextflow.config` (new params with defaults), `config/base.config` (label `forcecall`, conda path placeholder, per-process resources, LSF `array` entries for `PILEUP_COUNTS`/`COMPUTE_GL`), `README.md` (usage).

Reused unchanged: `prep_resources/*`, `process_vcf/*`.

Style: DSL2 subworkflows + modules, UPPER_SNAKE processes with `stub:` blocks, `params.json` separate from `nextflow.config`, `publishDir mode: 'copy'` only on terminal outputs (as nf-MiTo / nf-lenti).

## Scope and non-goals
SNVs only (Pindel indels are a later step; CIGAR-based counting is a separate problem). Diploid fixed ploidy; copy number (ASCAT) not modelled. Runs on the Sanger farm (BAMs cannot leave it); locally only unit tests and `-stub`.

## Verification
1. Local: `pytest tests/`: `compute_gl.py` against hand-computed hom/het/hom-alt cases and the GATK formulas; `pileup_counts.py` on a tiny synthetic BAM built with pysam (known counts, filters, deletions).
2. Local: `nextflow run main.nf -entry forcecall -params-file params/params_test.json -profile conda,local -stub` completes and produces the final file names.
3. Farm, 3 clones of PD37580, small `scatter_count`: run end to end; check every site is present in every clone column, `sum(AD) <= DP`, and `bcftools stats` passes.
4. Farm, clone `PD37580a_lo0002`: pileup AD vs CaVEMan counts (from `FAZ..RTZ`) at PASS sites: exact match >= 95%, within +-1 >= 99%; then vs the existing GATK VCF (`scripts/compare_caveman_gatk.py` re-used on the new output). Tune `min_bq`/`min_mq` until these hold.
5. Compare best genotype and PL0 against the GATK VCF at shared sites, stratified by depth and alt reads; compare `gl_model=pileup` vs `ad`.
6. Time and memory on 100 clones vs the existing HaplotypeCaller path.

## Decisions (confirmed)
- `existing_calls` = per-clone VCFs (glob/directory), selected on FILTER=PASS.
- Final name stays `${individual}.grch38.split.vcf.gz` (inherited from `SPLIT_MULTIALLELIC`).
- GATK-specific INFO/FORMAT fields listed above are dropped.

## Update: multiallelic handling (implemented)
The first version genotyped each `(CHROM, POS, REF, ALT)` as an independent biallelic record, treating reads on any other allele as errors. That is not how GATK works at multiallelic positions, so it was replaced:

- `MERGE_SITES` writes **one record per `(CHROM, POS, REF)`**: ALT list in `sites.tsv` order, `INFO/NCALLERS` (Number=A). `sites.tsv` stays one allele per line.
- `pileup_counts.py` assigns each read to REF, to each ALT, or to "other" (a base outside the list), with a quality histogram per allele. Output columns: `CHROM POS REF ALT DP AD QH N_OTH QH_OTH` (`AD` = `n_ref,n_alt1,...`; `QH` = per-allele histograms separated by `;`).
- `compute_gl.py` computes one joint likelihood over all alleles, for every genotype in VCF order, with GATK's formula `prod_reads [sum_a n_a P(read|a) / ploidy]` and the same per-read model (`1-e` for the supported allele, `max(e/3, (1-e)*10^floor)` for the others, `e/3` for a base outside the list). It writes multiallelic records (`AD` Number=R, `PL` Number=G, `NCALLERS`/`AC`/`AF` Number=A).
- The shared `SPLIT_MULTIALLELIC` (`bcftools norm -m -any`) then makes the final biallelic records, as for GATK output: PLs are subset from the multiallelic PLs and not renormalised; a clone carrying the other ALT shows `1/0` or `0/0` in that record.
- A clone with reads but none on a listed allele is `./.` (GQ 0), not `0/0`. `snv_only` was removed (only SNVs are supported; indel sites make `pileup_counts.py` fail).

Differences that remain vs GATK: no `<NON_REF>` proxy (every clone has real counts for every allele), alleles come from the existing calls and not from local assembly, per-read qualities are `min(BQ, MQ)` rather than PairHMM alignment likelihoods, and the multiallelic likelihood is exact (GATK uses an approximate log-sum for the biallelic case).

Tests: `tests/test_compute_gl.py` cross-checks the likelihoods against an independent port of the structure of GATK's `GenotypeLikelihoodCalculator` (per-read matrix, rescaled non-log space) for diploid with 3 and 4 alleles and triploid with 3; `tests/run_e2e.sh` includes a triallelic position (c1 `C/G`, c2 `C/T`, c3 `G/T`) and checks the multiallelic and split VCFs against the simulated truth.

## Update: genotyping engine switch (implemented)
`--genotyper pileup|gatk` selects how the sites are genotyped; `build_sites`, `validate_bams` and `process_vcf` are shared.

- `pileup` (default): `force_call` + `genotype_likelihoods` as above. SNVs only (`variant_types` must be `snps`).
- `gatk`: new subworkflow `gatk_force_call`: `HAPLOTYPECALLER_GGA` (`--alleles` and `--intervals` = the interval's sites, `--interval-padding 100`, `-ERC GVCF`) per clone and interval, `COMBINE_GVCFS_GGA`, then `GENOTYPE_GVCFS_FORCED`. This is the second pass of the default workflow, minus the discovery pass (genome-wide HaplotypeCaller, first `CombineGVCFs`/`GenotypeGVCFs`, `UNION_SITES`). Handles indels and multiallelics with GATK's own model.
- `EXTRACT_PASS_SITES` now normalises against the reference (`bcftools norm -f ref -c x -m -any`) and selects `variant_types`.
- `GENOTYPE_GVCFS_FORCED` is `GENOTYPE_GVCFS` (same PL-less record pre-filter) plus `--force-output-intervals sites.bed`. Reason: `GenotypingEngine` returns no record for a site whose QUAL is below `standardConfidenceForCalling` (default 30.0) unless it is covered by a force-output interval (then `EMIT_ALL_ACTIVE_SITES` is used). Without it, weak given alleles would be silently dropped. `GENOTYPE_GVCFS` itself is unchanged, so the default workflow is unaffected.

Tested: unit tests and the local end-to-end run for `pileup`; `-stub-run` of the `gatk` route (wiring and channel shapes); the normalisation, indel selection and BED generation with bcftools on a small VCF. Not tested: the `gatk` route with real GATK (not installed locally), including `--force-output-intervals` behaviour and runtime vs the pileup route.

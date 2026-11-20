// PHYLO_INPUT module

nextflow.enable.dsl = 2

//

process PHYLO_INPUT {

    // One record per PASS SNV site, for CellPhy and stochastic character mapping: REF + the PASS ALTs as single bases,
    // with PL subset from the SNV's original multiallelic record in the CNA-masked VCF, so clones heterozygous for two
    // ALTs (1/2) keep their likelihoods. ALTs that failed a filter, deletions, and '*' are dropped.
    tag "${meta.donor}"
    label 'pgermlinepoly'
    publishDir "${params.output_folder}/${meta.donor}", mode: 'copy',
        saveAs: { f -> f.endsWith('rescue_report.tsv') ? "rescue/${f}" : f.endsWith('.vcf.gz') || f.endsWith('.tbi') ? "phylo/${f}" : null }

    input:
    tuple val(meta), path(pass_vcf), path(pass_tbi), path(orig), path(orig_tbi), path(joint), path(joint_tbi),
        path(rescue), path(clonal), path(clonality), path(sf_ledger), path(rf_ledger)

    output:
    tuple val(meta), path("${meta.donor}.grch38.snv_pass.vcf.gz"), path("${meta.donor}.grch38.snv_pass.vcf.gz.tbi"), emit: vcf
    tuple val(meta), path("${meta.donor}.clonality_step.tsv"), emit: ledger
    tuple val(meta), path("${meta.donor}.rescue_report.tsv"),  emit: report

    script:
    def donor = meta.donor
    """
    python ${projectDir}/bin/phylo/phylo_input.py --pass-vcf ${pass_vcf} --orig-vcf ${orig} \\
        --joint-vcf ${joint} --rescue ${rescue} --rescue-out ${donor}.rescue_report.tsv.tmp \\
        | bcftools sort -Ou \\
        | bcftools view -S ${clonal} -Ou \\
        | bcftools +fill-tags -Ou -- -t AC,AN \\
        | bcftools view -i 'INFO/AC>0' -Oz -o ${donor}.grch38.snv_pass.vcf.gz
    bcftools index --tbi ${donor}.grch38.snv_pass.vcf.gz
    echo "\$(wc -l < ${clonal}) clonal clones kept" >&2
    echo "\$(bcftools index -n ${donor}.grch38.snv_pass.vcf.gz) PASS SNV sites with an alt genotype among them" >&2

    # override report: each listed allele's source, and whether it is in the output (an alt genotype among the
    # clonal clones)
    bcftools norm -m -any -Ou ${donor}.grch38.snv_pass.vcf.gz \\
        | bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\n' > ${donor}.rescue_report.tsv.out
    awk -F '\\t' -v OFS='\\t' '
        FILENAME == ARGV[1] { out[\$1 FS \$2 FS \$3 FS \$4] = 1; next }
        FNR == 1 { print \$0, "phylo"; next }
        { k = \$1 FS \$2 FS \$3 FS \$4; print \$0, (\$5 ~ /^(filters|input_vcf)\$/ ? (k in out ? "kept" : "no_clonal_carrier") : ".") }
    ' ${donor}.rescue_report.tsv.out ${donor}.rescue_report.tsv.tmp > ${donor}.rescue_report.tsv
    rm -f ${donor}.rescue_report.tsv.tmp ${donor}.rescue_report.tsv.out

    # ledger, the step after the read filter's last (snv_filter's pass_sites if every read flag is off):
    #   sample: each clone kept (clonal) or removed (non_clonal, too_few_sites) by the clonality filter
    #   allele: read_filter PASS SNV alleles (AC > 0) with no alt genotype among the clonal clones; alleles added
    #   by the override (INFO/RESCUED=1) are not counted
    step=\$(awk -F '\\t' '\$2 + 0 > m { m = \$2 + 0 } END { print m + 1 }' ${sf_ledger} ${rf_ledger})
    awk -F '\\t' -v OFS='\\t' -v d=${donor} -v s=\$step '
        NR == 1 { for (i = 1; i <= NF; i++) c[\$i] = i; next }
        !seen[\$c["sample"]]++ {
            print d, s, "clonality", "sample", (\$c["clonal"] == "TRUE" ? "retained" : "removed"), \$c["status"], ".", \$c["sample"], 1
        }' ${clonality} > ${donor}.clonality_step.tsv
    n_pass=\$(bcftools view -f PASS -i 'INFO/AC>0' -H ${pass_vcf} | wc -l)
    n_kept=\$(bcftools norm -m -any -Ou ${donor}.grch38.snv_pass.vcf.gz | bcftools view -H -e 'INFO/RESCUED=1' | wc -l)
    printf '%s\\t%s\\tclonality\\tallele\\tremoved\\tno_clonal_carrier\\tsnp\\t.\\t%s\\n' \\
        ${donor} \$step \$((n_pass - n_kept)) >> ${donor}.clonality_step.tsv
    printf '%s\\t%s\\tclonality\\tallele\\tretained\\t.\\tsnp\\t.\\t%s\\n' \\
        ${donor} \$step \$((n_kept)) >> ${donor}.clonality_step.tsv
    """

    stub:
    """
    touch ${meta.donor}.grch38.snv_pass.vcf.gz ${meta.donor}.grch38.snv_pass.vcf.gz.tbi ${meta.donor}.rescue_report.tsv
    printf '${meta.donor}\\t10\\tclonality\\tallele\\tretained\\t.\\tsnp\\t.\\t1\\n' > ${meta.donor}.clonality_step.tsv
    """

}


//

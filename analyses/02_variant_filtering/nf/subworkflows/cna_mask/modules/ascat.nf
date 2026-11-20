// ASCAT module

nextflow.enable.dsl = 2

include { ascatJson; bamPath } from "../../common/utils.nf"

//

process ASCAT {

    // ASCAT fit for one clone (matched or tumour-only), plus its annotated segments; see bin/cna_mask/ascat.R
    tag "${meta.donor}: ${sample}"
    label 'ascat'
    publishDir "${params.output_folder}/${meta.donor}/ascat", mode: 'copy', pattern: "${sample}"

    input:
    tuple val(meta), val(sample), path(tumour_counts), path(normal_counts)
    path(alleles)
    path(loci)
    path(gc)
    path(rt)

    output:
    tuple val(meta), val(sample), path("${sample}/${sample}.cnv_segments.tsv"), path("${sample}/${sample}.ascat_metrics.tsv"), emit: ascat
    path("${sample}"), emit: dir

    script:
    def gender     = [F: 'XX', M: 'XY'][meta.sex]
    def normal_bam = meta.ascat_normals.collect { bamPath(meta, it) }.join(',')
    def normal_arg = meta.ascat_mode == 'matched' ? "--normal-bam ${normal_bam}" : ""
    """
    mkdir ${sample}
    Rscript ${projectDir}/bin/cna_mask/ascat.R \\
        --sample ${sample} \\
        --gender ${gender} \\
        --settings '${ascatJson(meta)}' \\
        --tumour-bam ${bamPath(meta, sample)} \\
        ${normal_arg} \\
        --counts-dir . \\
        --alleles-prefix G1000_alleles_hg38_chr \\
        --loci-prefix G1000_loci_hg38_chr \\
        --gc ${gc} \\
        --rt ${rt} \\
        --outdir ${sample} \\
        --segments ${sample}/${sample}.cnv_segments.tsv \\
        --metrics ${sample}/${sample}.ascat_metrics.tsv \\
        --rdata ${sample}/${sample}.ascat.RData
    """

    stub:
    """
    mkdir ${sample}
    printf 'sample\\tchrom\\tstart\\tend\\n' > ${sample}/${sample}.cnv_segments.tsv
    printf 'sample\\tfit_ok\\tn_altered\\n${sample}\\tTRUE\\t0\\n' > ${sample}/${sample}.ascat_metrics.tsv
    touch ${sample}/${sample}.ascat.RData
    """

}


//

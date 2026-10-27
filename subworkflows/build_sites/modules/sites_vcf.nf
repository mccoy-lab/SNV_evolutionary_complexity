// SITES_VCF module (sites table -> one multiallelic record per position)

nextflow.enable.dsl = 2

//

process SITES_VCF {

    label 'forcecall'
    publishDir "${params.output_folder}/${params.individual}/sites", mode: 'copy'

    input:
    path(sites_tsv, stageAs: 'input_sites.tsv')   // CHROM POS REF ALT NCALLERS, ordered by the reference
    tuple path(ref), path(fai)                    // reference of the BAMs

    output:
    tuple path("sites.vcf.gz"), path("sites.vcf.gz.tbi"), emit: sites_vcf
    path("sites.tsv"),                                    emit: sites_tsv

    script:
    """
    cp input_sites.tsv sites.tsv

    # One multiallelic record per (CHROM, POS, REF): ALT list in sites.tsv order, NCALLERS per ALT
    {
        echo '##fileformat=VCFv4.2'
        awk '{print "##contig=<ID=" \$1 ",length=" \$2 ">"}' ${fai}
        echo '##INFO=<ID=NCALLERS,Number=A,Type=Integer,Description="Number of existing call sets in which the allele passes the filter">'
        printf '#CHROM\\tPOS\\tID\\tREF\\tALT\\tQUAL\\tFILTER\\tINFO\\n'
        awk -F'\\t' '
            function flush() {
                if (n) printf "%s\\t%s\\t.\\t%s\\t%s\\t.\\t.\\tNCALLERS=%s\\n", c, p, r, alts, ncs
            }
            {
                if (\$1 == c && \$2 == p && \$3 == r) { alts = alts "," \$4; ncs = ncs "," \$5; n++ }
                else { flush(); c = \$1; p = \$2; r = \$3; alts = \$4; ncs = \$5; n = 1 }
            }
            END { flush() }' sites.tsv
    } | bcftools view -Oz -o sites.vcf.gz
    bcftools index -t sites.vcf.gz
    """

    stub:
    """
    touch sites.vcf.gz sites.vcf.gz.tbi sites.tsv
    """

}


//

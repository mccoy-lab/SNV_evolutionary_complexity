// MERGE_SITES module (union of per-call-set sites, counting how many call sets carry each site)

nextflow.enable.dsl = 2

//

process MERGE_SITES {

    label 'forcecall'
    publishDir "${params.output_folder}/${params.individual}/sites", mode: 'copy'

    input:
    path(site_tsvs)
    tuple path(ref), path(fai), path(dict)

    output:
    tuple path("sites.vcf.gz"), path("sites.vcf.gz.tbi"), emit: sites_vcf
    path("sites.tsv"),                                    emit: sites_tsv

    script:
    """
    # Contig order of the reference, used to order the union
    cut -f1 ${fai} > contigs.txt

    cat ${site_tsvs} | sort | uniq -c \\
        | awk -v min=${params.min_callers} '\$1 >= min {print \$2 "\\t" \$3 "\\t" \$4 "\\t" \$5 "\\t" \$1}' > counted.tsv

    # Keep sites on reference contigs (the others are never genotyped); order by reference
    awk 'NR == FNR {order[\$1] = FNR; next} (\$1 in order) {print order[\$1] "\\t" \$0}' contigs.txt counted.tsv \\
        | sort -k1,1n -k3,3n -k4,4 -k5,5 | cut -f2- > sites.tsv

    n_all=\$(wc -l < counted.tsv)
    n_kept=\$(wc -l < sites.tsv)
    echo "sites with >= ${params.min_callers} call set(s): \$n_all; on reference contigs: \$n_kept" >&2
    if [ "\$n_kept" -eq 0 ]; then
        echo "ERROR: no site left. Do the contig names of params.existing_calls match the reference (chr prefix)?" >&2
        exit 1
    fi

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

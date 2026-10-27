// MERGE_SITES module (union of per-call-set sites, counting how many call sets carry each site)

nextflow.enable.dsl = 2

//

process MERGE_SITES {

    label 'forcecall'

    input:
    path(site_tsvs)
    tuple path(ref), path(fai)   // reference of the existing calls

    output:
    path("sites.tsv"), emit: sites_tsv   // CHROM POS REF ALT NCALLERS, in the order of the reference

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
    """

    stub:
    """
    touch sites.tsv
    """

}


//

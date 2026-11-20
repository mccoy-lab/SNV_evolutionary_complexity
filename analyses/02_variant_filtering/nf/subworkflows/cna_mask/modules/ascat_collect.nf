// ASCAT_COLLECT module

nextflow.enable.dsl = 2

//

process ASCAT_COLLECT {

    tag "${meta.donor}"
    label 'bcftools'

    input:
    tuple val(meta), path(clones), path(segments), path(metrics)

    output:
    tuple val(meta), path("${meta.donor}.cnv_regions.tsv"), emit: regions
    tuple val(meta), path("${meta.donor}.ascat_sample_summary.tsv"), emit: summary

    script:
    def donor = meta.donor
    """
    # concatenate per-clone tables, keeping only the first header (empty if no clone passed the coverage filter)
    if [ -s ${clones} ]; then
        awk 'FNR == 1 && NR != 1 { next } 1' ${segments} > ${donor}.cnv_regions.tsv
        awk 'FNR == 1 && NR != 1 { next } 1' ${metrics} > ${donor}.ascat_sample_summary.tsv
    else
        : > ${donor}.cnv_regions.tsv
        : > ${donor}.ascat_sample_summary.tsv
    fi

    # per-clone notes, by column name
    awk -F '\\t' '
        NR == 1 { for (i = 1; i <= NF; i++) c[\$i] = i; next }
        { n++; altered += (\$c["n_altered"] > 0) }
        \$c["fit_ok"] != "TRUE" { nofit = nofit " " \$1 }
        END {
            printf "${donor}: %d clones, %d with altered ASCAT segments\\n", n, altered
            if (nofit) print "  no ASCAT fit (no copy number, so nothing is masked):" nofit
        }
    ' ${donor}.ascat_sample_summary.tsv >&2
    """

    stub:
    """
    printf 'sample\\tchrom\\tstart\\tend\\n' > ${meta.donor}.cnv_regions.tsv
    printf 'sample\\tfit_ok\\tn_altered\\n' > ${meta.donor}.ascat_sample_summary.tsv
    """

}


//

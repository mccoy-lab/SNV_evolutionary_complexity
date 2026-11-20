// CHROM_ARMS module

nextflow.enable.dsl = 2

//

process CHROM_ARMS {

    // One BED interval per arm of chr1-22, X and Y
    label 'bcftools'

    input:
    path(cytoband)

    output:
    path("chrom_arms.bed"), emit: bed

    script:
    """
    gzip -cdf ${cytoband} | awk -F '\\t' -v OFS='\\t' '
        \$1 !~ /^chr([1-9]|1[0-9]|2[0-2]|X|Y)\$/ { next }
        !(\$1 in end) { order[++n] = \$1; cs[\$1] = -1 }
        \$3 > end[\$1] { end[\$1] = \$3 }
        # centromere: from the first acen band start to the last acen band end
        \$5 == "acen" { if (cs[\$1] < 0 || \$2 < cs[\$1]) cs[\$1] = \$2; if (\$3 > ce[\$1]) ce[\$1] = \$3 }
        END {
            for (i = 1; i <= n; i++) {
                c = order[i]
                if (cs[c] < 0) { print "no centromere for " c > "/dev/stderr"; exit 1 }
                print c, 0, cs[c], "p"
                print c, ce[c], end[c], "q"
            }
        }' > chrom_arms.bed
    """

    stub:
    """
    printf 'chr1\\t0\\t100\\tp\\nchr1\\t200\\t300\\tq\\n' > chrom_arms.bed
    """

}


//

// SITE_MASK_BED module

nextflow.enable.dsl = 2

//

process SITE_MASK_BED {

    // Everything outside the strict mask's accessible regions, over every contig in the VCF header (contigs
    // the mask does not cover are masked whole), plus any extra BEDs; sites in these regions are never used.
    // Contig lengths come from the first donor's joint VCF; all donors share the reference.
    label 'coverage'
    publishDir "${params.output_folder}/resources", mode: 'copy'

    input:
    path(accessible)
    path(vcf)
    path(extra_beds)

    output:
    path("site_mask.bed"), emit: bed

    script:
    """
    # contig lengths (name, length) from the VCF header, in header order
    bcftools view -h ${vcf} \\
        | sed -n 's/^##contig=<ID=\\([^,>]*\\),.*length=\\([0-9]*\\).*/\\1\\t\\2/p' > genome.tsv
    # complement of the accessible intervals
    gzip -cdf ${accessible} | awk '!/^#/' | cut -f1-3 | sort -k1,1 -k2,2n \\
        | awk -F '\\t' -v OFS='\\t' '
            # first file (genome): contig lengths and header order
            NR == FNR { len[\$1] = \$2; order[++n] = \$1; next }
            # accessible intervals on contigs absent from the VCF header are ignored
            !(\$1 in len) { next }
            # new contig: close the previous one from its last accessible end to its length
            \$1 != c { if (c != "" && e < len[c]) print c, e, len[c]; c = \$1; e = 0; seen[c] = 1 }
            # gap before this accessible interval is masked
            \$2 > e { print c, e, \$2 }
            \$3 > e { e = \$3 }
            # last contig tail, then contigs with no accessible interval at all
            END {
                if (c != "" && e < len[c]) print c, e, len[c]
                for (i = 1; i <= n; i++) if (!(order[i] in seen)) print order[i], 0, len[order[i]]
            }' genome.tsv - > mask.tmp
    # add any extra BEDs (first three columns)
    extra=(${extra_beds})
    { cat mask.tmp; for f in \${extra[@]+"\${extra[@]}"}; do gzip -cdf "\$f" | awk '!/^#/' | cut -f1-3; done; } \\
        | sort -k1,1 -k2,2n > site_mask.bed
    """

    stub:
    """
    touch site_mask.bed
    """

}


//

// SITE_MASK_BED module

nextflow.enable.dsl = 2

//

process SITE_MASK_BED {

    // Everything outside the accessible intervals, over every contig in the VCF header (contigs with no accessible
    // interval are masked whole), plus the regions to exclude; sites in these regions are never used.
    // Accessible intervals: the 1000G strict mask (site_mask_base strict) or whole chr1-22, X, Y (giab).
    // Regions to exclude: the GIAB low-mappability + segdup BED (giab) and any extra BEDs.
    // Contig lengths come from the first donor's joint VCF; all donors share the reference.
    label 'coverage'
    publishDir "${params.output_folder}/resources", mode: 'copy'

    input:
    path(base)         // strict: accessible bases (1000G strict mask); giab: regions to exclude (GIAB)
    path(vcf)
    path(extra_beds)

    output:
    path(params.site_mask_base == 'strict' ? 'site_mask.bed' : "site_mask.${params.site_mask_base}.bed"), emit: bed   // the name says which mask it is

    script:
    def strict = params.site_mask_base == 'strict'
    def out    = strict ? 'site_mask.bed' : "site_mask.${params.site_mask_base}.bed"
    """
    # contig lengths (name, length) from the VCF header, in header order
    bcftools view -h ${vcf} \\
        | sed -n 's/^##contig=<ID=\\([^,>]*\\),.*length=\\([0-9]*\\).*/\\1\\t\\2/p' > genome.tsv
    # accessible intervals: the strict mask, or the primary chromosomes as whole contigs; then their complement
    if [ "${strict}" = true ]; then
        gzip -cdf ${base} | awk '!/^#/' | cut -f1-3
    else
        awk -v OFS='\\t' '\$1 ~ /^chr([1-9]|1[0-9]|2[0-2]|X|Y)\$/ { print \$1, 0, \$2 }' genome.tsv
    fi | sort -k1,1 -k2,2n \\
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
    # add the regions to exclude: the GIAB BED (giab only) and any extra BEDs (first three columns)
    extra=(${strict ? '' : base} ${extra_beds})
    { cat mask.tmp; for f in \${extra[@]+"\${extra[@]}"}; do gzip -cdf "\$f" | awk '!/^#/' | cut -f1-3; done; } \\
        | sort -k1,1 -k2,2n > ${out}
    rm genome.tsv mask.tmp
    """

    stub:
    def out = params.site_mask_base == 'strict' ? 'site_mask.bed' : "site_mask.${params.site_mask_base}.bed"
    """
    touch ${out}
    """

}


//

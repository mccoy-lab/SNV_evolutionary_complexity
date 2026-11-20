// ASCAT_POOLED_NORMAL module

nextflow.enable.dsl = 2

//

process ASCAT_POOLED_NORMAL {

    // Merge the counts of several normals. All normals are counted at the same loci.
    tag "${meta.donor}"
    label 'bcftools'

    input:
    tuple val(meta), val(normals), path(counts)

    output:
    tuple val(meta), val(meta.ascat_normal), path("${meta.donor}_pooled_normal_alleleFrequencies_chr*.txt"), emit: counts

    script:
    def prefixes = normals.collect { "${it}_alleleFrequencies_chr" }.join(' ')
    """
    for chrom in {1..22} X; do
        # this chromosome's count file from every pooled normal
        files=()
        for p in ${prefixes}; do files+=("\$p\$chrom.txt"); done
        awk -F '\\t' -v OFS='\\t' '
            # keep the header of the first file only
            FNR == 1 { if (NR == 1) print; next }
            # sum Count_A, Count_C, Count_G, Count_T and Good_depth per locus, in first-seen locus order
            # (the order of the loci file, which prepareHTS relies on)
            { k = \$1 OFS \$2; if (!(k in seen)) { seen[k]; order[++n] = k }; for (i = 3; i <= 7; i++) sum[k, i] += \$i }
            END { for (j = 1; j <= n; j++) { k = order[j]; printf "%s", k; for (i = 3; i <= 7; i++) printf "\\t%d", sum[k, i]; printf "\\n" } }
        ' "\${files[@]}" > ${meta.donor}_pooled_normal_alleleFrequencies_chr\$chrom.txt
    done
    """

    stub:
    """
    for c in {1..22} X; do touch ${meta.donor}_pooled_normal_alleleFrequencies_chr\$c.txt; done
    """

}


//

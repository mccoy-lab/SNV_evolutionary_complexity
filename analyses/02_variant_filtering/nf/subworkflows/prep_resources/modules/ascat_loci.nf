// ASCAT_LOCI module

nextflow.enable.dsl = 2

//

process ASCAT_LOCI {

    // chr-prefixed loci (BAM contig names) outside the site mask; alleleCounter only counts these. Positions are
    // rewritten as integers (known error: hg38 loci file has chr20:8000000 as 8e+06)
    label 'ascat'
    publishDir "${params.output_folder}/resources", mode: 'copy', pattern: "summary.tsv", saveAs: { "ascat_loci_masked.summary.tsv" }

    input:
    path(loci)
    path(mask)

    output:
    path("masked/G1000_loci_hg38_chr*.txt"), emit: loci
    path("summary.tsv"),                     emit: summary

    script:
    """
    mkdir masked
    printf 'chrom\\tloci\\tunmasked\\n' > summary.tsv
    for chrom in {1..22} X; do
        # loci (chrom, 1-based pos) to chr-prefixed BED with integer positions, drop those in the mask,
        # and back to chrom, pos for alleleCounter
        awk '{ printf "chr%s\\t%d\\t%d\\n", \$1, \$2 - 1, \$2 }' G1000_loci_hg38_chr\$chrom.txt \\
            | bedtools intersect -v -a - -b ${mask} | cut -f1,3 > masked/G1000_loci_hg38_chr\$chrom.txt

        # loci before and after masking, per chromosome
        printf '%s\\t%s\\t%s\\n' chr\$chrom \$(wc -l < G1000_loci_hg38_chr\$chrom.txt) \$(wc -l < masked/G1000_loci_hg38_chr\$chrom.txt) >> summary.tsv
    done
    """

    stub:
    """
    mkdir masked
    for c in {1..22} X; do printf 'chr1\\t100\\n' > masked/G1000_loci_hg38_chr\$c.txt; done
    printf 'chrom\\tloci\\tunmasked\\n' > summary.tsv
    """

}


//

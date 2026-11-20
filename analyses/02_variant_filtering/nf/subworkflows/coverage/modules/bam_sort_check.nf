// BAM_SORT_CHECK module

nextflow.enable.dsl = 2

//

process BAM_SORT_CHECK {

    // Coordinate-sorted, indexed BAM of one library. A BAM whose @HD SO tag is coordinate is linked as is, with its
    // existing index or a new one; any other BAM, or one whose index fails because its reads are out of order, is
    // sorted into a new copy. The source BAM directory is never written to.
    tag "${meta.donor}: ${sample}"
    label 'ascat'

    input:
    tuple val(meta), val(sample), path(bam), val(bai)   // bai: existing index of the source BAM, or ''

    output:
    tuple val(meta), val(sample), path("sorted/${sample}.bam"), path("sorted/${sample}.bam.bai"), emit: bam

    script:
    """
    mkdir sorted
    so=\$(samtools view -H ${bam} | awk -F '\\t' '\$1 == "@HD" { for (i = 2; i <= NF; i++) if (\$i ~ /^SO:/) print substr(\$i, 4) }')

    sorted=false
    if [ "\$so" = coordinate ]; then
        ln -sf "\$(readlink -f ${bam})" sorted/${sample}.bam
        if [ -n "${bai}" ] && [ -s "${bai}" ]; then
            echo "OK: ${sample} is coordinate-sorted and indexed" >&2
            ln -sf "\$(readlink -f ${bai})" sorted/${sample}.bam.bai
            sorted=true
        elif samtools index -@ ${task.cpus} -b sorted/${sample}.bam sorted/${sample}.bam.bai; then
            echo "OK: ${sample} is coordinate-sorted; indexed" >&2
            sorted=true
        else
            echo "SORTING: ${sample} has SO:coordinate but its reads are out of order" >&2
            rm -f sorted/${sample}.bam sorted/${sample}.bam.bai
        fi
    else
        echo "SORTING: ${sample} has SO tag '\$so', not coordinate" >&2
    fi

    if [ "\$sorted" = false ]; then
        samtools sort -@ ${task.cpus} -m 1500M -T sorted/${sample}.tmp -o sorted/${sample}.bam ${bam}
        samtools index -@ ${task.cpus} -b sorted/${sample}.bam sorted/${sample}.bam.bai
    fi
    """

    stub:
    """
    mkdir sorted
    touch sorted/${sample}.bam sorted/${sample}.bam.bai
    """

}


//

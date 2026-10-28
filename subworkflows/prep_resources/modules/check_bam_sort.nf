// CHECK_BAM_SORT module (verify coordinate sort order via the SO header tag; re-sort if needed)

nextflow.enable.dsl = 2

//

process CHECK_BAM_SORT {

    tag "${clone_name}"
    label 'gatk'

    input:
    tuple val(clone_name), path(bam)

    output:
    tuple val(clone_name), path("${clone_name}.sorted.bam"), emit: bam

    script:
    """
    SO=\$(samtools view -H ${bam} | grep '^@HD' | grep -oP 'SO:\\K\\S+')

    if [ "\$SO" = "coordinate" ]; then
        echo "OK: ${clone_name} — already coordinate-sorted"
        ln -s \$(readlink -f ${bam}) ${clone_name}.sorted.bam
    else
        echo "SORTING: ${clone_name} — SO tag was '\$SO', coordinate-sorting"
        samtools sort -@ ${task.cpus} -o ${clone_name}.sorted.bam ${bam}
        samtools index -@ ${task.cpus} ${clone_name}.sorted.bam
    fi
    """

    stub:
    """
    touch ${clone_name}.sorted.bam
    """

}


//

// GENOMICSDB_IMPORT module

nextflow.enable.dsl = 2

//

process GENOMICSDB_IMPORT {

    tag "${interval_name}"
    label 'gatk'

    input:
    tuple val(interval_name), path(vcf_files), path(tbi_files), path(interval_file)

    output:
    tuple val(interval_name), path("${interval_name}_GenDB"), emit: genomic_db

    script:
    """
    # Build sample namemap from staged gVCF files
    touch namemap.txt
    for vcf in *.g.vcf.gz; do
        name=\$(bcftools query --list-samples \$vcf | xargs)
        printf "\$name\t\$vcf\n" >> namemap.txt
    done

    # Create tmp directory
    mkdir -p tmp_dir

    gatk GenomicsDBImport \\
        --java-options "-Xmx${(task.memory.toGiga() * 0.85).intValue()}g" \\
        --sample-name-map namemap.txt \\
        --genomicsdb-workspace-path ${interval_name}_GenDB \\
        --intervals ${interval_file} \\
        --batch-size ${params.genomicsdb_batch_size} \\
        --tmp-dir tmp_dir \\
        --reader-threads ${task.cpus} \\
        --genomicsdb-shared-posixfs-optimizations true \\
        --bypass-feature-reader \\
        --consolidate true \\
        --max-num-intervals-to-import-in-parallel 2
    """

    stub:
    """
    mkdir -p ${interval_name}_GenDB
    """

}


//

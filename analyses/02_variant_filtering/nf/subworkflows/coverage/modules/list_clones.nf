// LIST_CLONES module

nextflow.enable.dsl = 2

include { bamPath } from "../../common/utils.nf"

//

process LIST_CLONES {

    // Clones of a donor: VCF samples minus normals and excluded libraries. Checks that every configured library
    // is a VCF sample and that every clone and ASCAT normal has a BAM.
    tag "${meta.donor}"
    label 'ascat'
    publishDir "${params.output_folder}/${meta.donor}/ascat", mode: 'copy'

    input:
    tuple val(meta), path(vcf), path(tbi)

    output:
    tuple val(meta), path("${meta.donor}.ascat_clones.txt"), emit: clones

    script:
    def donor        = meta.donor
    def normals      = meta.normals.join(' ')
    def exclude      = meta.exclude.join(' ')
    def ascat_normal = meta.ascat_normals.join(' ')
    def bam_template = bamPath(meta, '__SAMPLE__')
    """
    bcftools query -l ${vcf} > ${donor}.all.txt

    # every configured normal, excluded library and ASCAT normal must be a VCF sample
    for s in ${normals} ${exclude} ${ascat_normal}; do
        grep -qxF "\$s" ${donor}.all.txt || { echo "\$s is configured for ${donor} but is not in the VCF" >&2; exit 1; }
    done

    # clones: VCF samples (in VCF order) minus normals and excluded libraries
    awk 'NR == FNR { drop[\$1]; next } !(\$1 in drop)' <(printf '%s\\n' ${normals} ${exclude}) ${donor}.all.txt > ${donor}.ascat_clones.txt
    rm ${donor}.all.txt
    [ -s ${donor}.ascat_clones.txt ] || { echo "no clones left for ${donor}" >&2; exit 1; }

    # each clone and ASCAT normal needs a non-empty BAM
    template='${bam_template}'
    for s in \$(cat ${donor}.ascat_clones.txt) ${ascat_normal}; do
        bam=\${template//__SAMPLE__/\$s}
        [ -s "\$bam" ] || { echo "missing BAM: \$bam" >&2; exit 1; }
    done

    echo "\$(wc -l < ${donor}.ascat_clones.txt) clones" >&2
    """

    stub:
    """
    printf 'cloneA\\ncloneB\\n' > ${meta.donor}.ascat_clones.txt
    """

}


//

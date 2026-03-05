// CHECK_RESOURCES module

nextflow.enable.dsl = 2

//
           
process CHECK_RESOURCES {
      
    tag "${clone_name}"   
    label 'gatk'

    input:
    tuple val(clone_name), path(bam)
    path(ref_dict)

    output:
    tuple val(clone_name), val(true), emit: validated_clone

    script:
    """
    # Build associative array: chrom -> expected length, autosomes only (1-22, with or without chr prefix)
    declare -A ref_len
    while IFS=\$'\\t' read -r -a fields; do
        sn="" ln=""
        for f in "\${fields[@]}"; do
            case "\$f" in SN:*) sn="\${f#SN:}" ;; LN:*) ln="\${f#LN:}" ;; esac
        done
        bare="\${sn#chr}"
        if [[ "\$bare" =~ ^([1-9]|1[0-9]|2[0-2]|X|Y)\$ ]]; then
            [ -n "\$sn" ] && [ -n "\$ln" ] && ref_len[\$sn]=\$ln
        fi
    done < <(grep '^@SQ' ${ref_dict})

    # Check every reference contig is present in BAM with matching length
    bam_header=\$(samtools view -H ${bam})
    for chrom in "\${!ref_len[@]}"; do
        bam_len=\$(echo "\$bam_header" | grep -P "^@SQ\\tSN:\${chrom}\\t" | grep -oP 'LN:\\K[0-9]+')
        if [ -z "\$bam_len" ]; then
            echo "INCOMPATIBLE: ${clone_name} — contig \${chrom} missing from BAM"
            exit 1
        elif [ "\$bam_len" != "\${ref_len[\$chrom]}" ]; then
            echo "INCOMPATIBLE: ${clone_name} — contig \${chrom}: ref=\${ref_len[\$chrom]} bam=\${bam_len}"
            exit 1
        fi
    done
    echo "OK: ${clone_name} — all reference contigs present in BAM with matching lengths"
    """

    stub:
    """
    echo "CHECK_RESOURCES stub: ${clone_name} — skipping compatibility check"
    """

}


//

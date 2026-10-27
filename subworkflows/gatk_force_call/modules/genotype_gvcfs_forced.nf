// GENOTYPE_GVCFS_FORCED module (joint genotyping at the given sites; records kept whole, given alleles annotated)

nextflow.enable.dsl = 2

//

process GENOTYPE_GVCFS_FORCED {

    tag "${batch_id}: ${interval_name}"
    label 'gatk'
    publishDir "${params.output_folder}/${params.individual}/gatk_forced", mode: 'copy',
        pattern: "*.{dropped.vcf.gz,missing.tsv}"

    input:
    tuple val(batch_id), val(interval_name), path(combined_gvcf), path(combined_gvcf_tbi),
        path(sites_vcf), path(sites_tbi)
    tuple path(ref), path(ref_fai), path(ref_dict)

    output:
    tuple val(batch_id),
        val(interval_name),
        path("${batch_id}.${interval_name}.vcf.gz"),
        path("${batch_id}.${interval_name}.vcf.gz.tbi"), emit: multisample_vcf
    tuple path("${batch_id}.${interval_name}.dropped.vcf.gz"),
        path("${batch_id}.${interval_name}.missing.tsv"), emit: qc

    script:
    // By default GenotypeGVCFs drops a site whose QUAL is below the call-confidence threshold (30).
    // Passing the given sites as --force-output-intervals switches those sites to
    // EMIT_ALL_ACTIVE_SITES, so every given allele is output whatever its confidence.
    def force_args = params.gga_force_output ? "--force-output-intervals sites.bed" : ""
    """
    # Same pre-filter as GENOTYPE_GVCFS: drop variant records with no usable PLs
    no_pl='N_ALT>1 && N_PASS(FMT/PL[:0]!="." & (FMT/DP!=0 | FMT/GQ!=0))==0'
    bcftools view -e "\$no_pl" -Oz -o pl_filtered.g.vcf.gz ${combined_gvcf}
    bcftools index -t pl_filtered.g.vcf.gz
    echo "Dropped \$(bcftools view -H -i "\$no_pl" ${combined_gvcf} | wc -l) record(s) without usable PLs." >&2

    # Given sites as BED (0-based, half-open): POS-1 .. POS+len(REF)-1
    bcftools query -f '%CHROM\\t%POS0\\t%END\\n' ${sites_vcf} > sites.bed

    gatk GenotypeGVCFs \\
        --java-options "-Xmx${(task.memory.toGiga() * 0.85).intValue()}g" \\
        -R ${ref} \\
        -V pl_filtered.g.vcf.gz \\
        ${force_args} \\
        -O raw.vcf.gz

    # GenotypeGVCFs also reports what HaplotypeCaller assembled by itself and, with forced output, given
    # sites where no alt survived (ALT '.', or only '*'). Records stay whole (a multiallelic record can
    # not be rebuilt from its split lines without losing AD/PL):
    #   kept     records at a given (CHROM, POS, REF) with at least one real alt allele, annotated
    #            with INFO/GIVEN (Number=A): 1 if the allele is one of the existing calls, 0 if only GATK reports it
    #   dropped  every other record
    #   missing  given alleles that no kept record carries
    bcftools norm -m -any ${sites_vcf} | bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\n' > given_alleles.tsv
    cut -f1-3 given_alleles.tsv | sort -u > given_loci.tsv

    bcftools view -h raw.vcf.gz > raw.header
    awk '/^#CHROM/ {print "##INFO=<ID=GIVEN,Number=A,Type=Integer,Description=\\"1 if the allele is one of the existing calls, 0 if only GATK reports it\\">"} {print}' raw.header > kept.vcf
    cp raw.header dropped.vcf

    bcftools view -H raw.vcf.gz | awk -F'\\t' -v OFS='\\t' '
        NR == FNR            { locus[\$1 FS \$2 FS \$3] = 1; next }
        FILENAME == ARGV[2]  { given[\$1 FS \$2 FS \$3 FS \$4] = 1; next }
        {
            n = split(\$5, alt, ","); real = 0; flags = ""
            for (i = 1; i <= n; i++) {
                if (alt[i] != "*" && alt[i] != ".") real = 1
                g = ((\$1 FS \$2 FS \$4 FS alt[i]) in given) ? 1 : 0
                flags = flags (i > 1 ? "," : "") g
            }
            if (((\$1 FS \$2 FS \$4) in locus) && real) {
                \$8 = (\$8 == "." ? "" : \$8 ";") "GIVEN=" flags
                print > "kept.body"
                kept++
                for (i = 1; i <= n; i++) {
                    k = \$1 FS \$2 FS \$4 FS alt[i]
                    if (k in given) found[k] = 1; else extra++
                }
            }
            else { print > "dropped.body"; dropped++ }
        }
        END {
            for (k in given) if (!(k in found)) print k > "missing.tsv"
            ng = 0; nf = 0
            for (k in given) ng++
            for (k in found) nf++
            printf "Given alleles: %d; genotyped: %d; not emitted by GATK: %d; extra alleles at given positions: %d; records dropped: %d\\n", ng, nf, ng - nf, extra, dropped > "/dev/stderr"
        }' given_loci.tsv given_alleles.tsv -

    touch kept.body dropped.body missing.tsv
    cat kept.body >> kept.vcf
    cat dropped.body >> dropped.vcf
    bcftools view -Oz -o ${batch_id}.${interval_name}.vcf.gz kept.vcf
    bcftools index -t ${batch_id}.${interval_name}.vcf.gz
    bcftools view -Oz -o ${batch_id}.${interval_name}.dropped.vcf.gz dropped.vcf
    sort missing.tsv > ${batch_id}.${interval_name}.missing.tsv
    """

    stub:
    """
    touch ${batch_id}.${interval_name}.vcf.gz
    touch ${batch_id}.${interval_name}.vcf.gz.tbi
    touch ${batch_id}.${interval_name}.dropped.vcf.gz
    touch ${batch_id}.${interval_name}.missing.tsv
    """

}


//

// LIFT_SITES module (sites of the existing calls: GRCh37 -> GRCh38, before genotyping)

nextflow.enable.dsl = 2

//

process LIFT_SITES {

    label 'liftover'
    publishDir "${params.output_folder}/${params.individual}/sites", mode: 'copy',
        pattern: "{ref_flips.tsv,lift_reject.vcf.gz}"

    input:
    path(sites_tsv, stageAs: 'calls_build_sites.tsv')   // CHROM POS REF ALT NCALLERS in the build of the calls
    tuple path(calls_ref), path(calls_fai)
    tuple path(ref), path(fai)                          // reference of the BAMs

    output:
    path("sites.tsv"),         emit: sites_tsv          // lifted, same columns, ordered by the reference of the BAMs
    path("ref_flips.tsv"),     emit: ref_flips
    path("lift_reject.vcf.gz"), emit: reject

    script:
    """
    # The sites as a VCF, one biallelic record each, in the build of the calls
    {
        echo '##fileformat=VCFv4.2'
        awk '{print "##contig=<ID=" \$1 ",length=" \$2 ">"}' ${calls_fai}
        echo '##INFO=<ID=NCALLERS,Number=1,Type=Integer,Description="Number of existing call sets in which the allele passes the filter">'
        printf '#CHROM\\tPOS\\tID\\tREF\\tALT\\tQUAL\\tFILTER\\tINFO\\n'
        awk -F'\\t' '{print \$1 "\\t" \$2 "\\t.\\t" \$3 "\\t" \$4 "\\t.\\t.\\tNCALLERS=" \$5}' calls_build_sites.tsv
    } | bcftools view -Oz -o calls_build.vcf.gz

    # Lift the sites. Where the two references differ at a site, +liftover makes the GRCh38 base the REF
    # and the GRCh37 reference base an ALT: the record becomes multiallelic and all of its alleles are
    # genotyped, so the reference base is counted like the others.
    bcftools +liftover --no-version -Ou calls_build.vcf.gz -- \\
        -s ${calls_ref} \\
        -f ${params.grch38} \\
        -c ${params.chain} \\
        --reject lift_reject.vcf.gz \\
        --reject-type z \\
        --write-src \\
        | bcftools sort -Ou \\
        | bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\t%INFO/NCALLERS\\t%INFO/SRC_CHROM\\t%INFO/SRC_POS\\t%INFO/SRC_REF_ALT\\n' > lifted.tsv

    # One row per allele; sites whose reference differs between the builds are listed in ref_flips.tsv
    # (lifted CHROM POS REF ALT, source CHROM POS REF,ALT, NCALLERS of the call)
    : > alleles.tsv
    : > ref_flips.tsv
    awk -F'\\t' -v OFS='\\t' '
        {
            n = split(\$4, a, ",")
            for (i = 1; i <= n; i++) print \$1, \$2, \$3, a[i], \$5 >> "alleles.tsv"
            split(\$8, s, ",")
            if (n > 1 || \$3 == s[2]) print \$1, \$2, \$3, \$4, \$6, \$7, \$8, \$5 >> "ref_flips.tsv"
        }' lifted.tsv

    # Keep GRCh38 contigs, order by the reference, one row per allele with the largest NCALLERS
    cut -f1 ${fai} > contigs.txt
    awk -F'\\t' -v OFS='\\t' 'NR == FNR {order[\$1] = FNR; next} (\$1 in order) {print order[\$1], \$0}' contigs.txt alleles.tsv \\
        | sort -k1,1n -k3,3n -k4,4 -k5,5 -k6,6nr \\
        | awk -F'\\t' '!seen[\$2 FS \$3 FS \$4 FS \$5]++' | cut -f2- > sites.tsv

    n_in=\$(wc -l < calls_build_sites.tsv)
    n_rej=\$(bcftools view -H lift_reject.vcf.gz | wc -l)
    echo "sites in: \$n_in; rejected by the liftover: \$n_rej; alleles out: \$(wc -l < sites.tsv); sites with a different reference base in GRCh38: \$(wc -l < ref_flips.tsv)" >&2
    if [ ! -s sites.tsv ]; then
        echo "ERROR: no site left after the liftover. Are params.grch37, params.grch38 and params.chain consistent with params.existing_calls?" >&2
        exit 1
    fi
    """

    stub:
    """
    cp calls_build_sites.tsv sites.tsv
    touch ref_flips.tsv
    echo '##fileformat=VCFv4.2' | gzip > lift_reject.vcf.gz
    """

}


//

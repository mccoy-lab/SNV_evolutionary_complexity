// Download modules. storeDir: a file already in params.resources_dir is not downloaded again, so a
// pre-downloaded resources folder (same layout) works for clusters without internet on the compute nodes.

nextflow.enable.dsl = 2

//

process DOWNLOAD_1KGP_PON {

    label 'download'
    storeDir "${params.resources_dir}"

    output:
    tuple path("1000g_pon.hg38.vcf.gz"), path("1000g_pon.hg38.vcf.gz.tbi"), emit: pon

    script:
    """
    curl -fL --retry 3 -C - -o 1000g_pon.hg38.vcf.gz     ${params.tgp_pon_url}/1000g_pon.hg38.vcf.gz
    curl -fL --retry 3 -C - -o 1000g_pon.hg38.vcf.gz.tbi ${params.tgp_pon_url}/1000g_pon.hg38.vcf.gz.tbi
    """

    stub:
    """
    touch 1000g_pon.hg38.vcf.gz 1000g_pon.hg38.vcf.gz.tbi
    """

}


//

process DOWNLOAD_1KGP_STRICT_MASK {

    // 1000 Genomes GRCh38 strict accessibility mask: a BED of the accessible (passing) bases
    label 'download'
    storeDir "${params.resources_dir}/1kgp_strict_mask"

    output:
    path("20160622.allChr.mask.bed.gz"), emit: bed

    script:
    """
    # the mask is published uncompressed; stream and gzip it
    curl -fL --retry 3 ${params.strict_mask_url} | gzip > 20160622.allChr.mask.bed.gz
    """

    stub:
    """
    touch 20160622.allChr.mask.bed.gz
    """

}


//

process DOWNLOAD_GIAB_MASK {

    // GIAB GRCh38 genome stratification: union of low-mappability and segmental duplication regions (to exclude)
    label 'download'
    storeDir "${params.resources_dir}/giab"

    output:
    path("GRCh38_alllowmapandsegdupregions.bed.gz"), emit: bed

    script:
    """
    curl -fL --retry 3 -o GRCh38_alllowmapandsegdupregions.bed.gz '${params.giab_mask_url}'
    """

    stub:
    """
    touch GRCh38_alllowmapandsegdupregions.bed.gz
    """

}


//

process DOWNLOAD_GATK_BUNDLE {

    // One bundle file per task (VQSR training/truth resources and their indexes)
    tag "${bundle_file}"
    label 'download'
    storeDir "${params.resources_dir}/gatk_bundle"

    input:
    val(bundle_file)

    output:
    path("${bundle_file}"), emit: file

    script:
    """
    curl -fL --retry 3 -C - -o ${bundle_file} ${params.gatk_bundle_url}/${bundle_file}
    """

    stub:
    """
    touch ${bundle_file}
    """

}


//

process DOWNLOAD_ASCAT_REFS {

    // ASCAT v3 hg38 WGS references: 1000G loci (no chr prefix) and alleles per chromosome, plus the GC and
    // replication timing correction files
    label 'download'
    storeDir "${params.resources_dir}/ascat"

    output:
    path("G1000_loci_WGS_hg38/G1000_loci_hg38_chr*.txt"),       emit: loci
    path("G1000_alleles_WGS_hg38/G1000_alleles_hg38_chr*.txt"), emit: alleles
    path("GC_G1000_WGS_hg38/GC_G1000_hg38.txt"),                emit: gc
    path("RT_G1000_WGS_hg38/RT_G1000_hg38.txt"),                emit: rt

    script:
    """
    # each Zenodo zip unpacks flat into a directory of the same name; the zips are deleted afterwards
    for z in G1000_loci_WGS_hg38 G1000_alleles_WGS_hg38 GC_G1000_WGS_hg38 RT_G1000_WGS_hg38; do
        curl -fL --retry 3 -o \$z.zip "${params.ascat_refs_url}/\$z.zip?download=1"
        unzip -o -d \$z \$z.zip
        rm \$z.zip
    done
    """

    stub:
    """
    mkdir -p G1000_loci_WGS_hg38 G1000_alleles_WGS_hg38 GC_G1000_WGS_hg38 RT_G1000_WGS_hg38
    for c in {1..22} X; do
        printf '1\\t100\\n' > G1000_loci_WGS_hg38/G1000_loci_hg38_chr\$c.txt
        touch G1000_alleles_WGS_hg38/G1000_alleles_hg38_chr\$c.txt
    done
    touch GC_G1000_WGS_hg38/GC_G1000_hg38.txt RT_G1000_WGS_hg38/RT_G1000_hg38.txt
    """

}


//

process DOWNLOAD_CYTOBAND {

    // UCSC hg38 cytobands
    label 'download'
    storeDir "${params.resources_dir}"

    output:
    path("cytoBand.hg38.txt.gz"), emit: txt

    script:
    """
    curl -fL --retry 3 -o cytoBand.hg38.txt.gz ${params.cytoband_url}
    """

    stub:
    """
    touch cytoBand.hg38.txt.gz
    """

}


//

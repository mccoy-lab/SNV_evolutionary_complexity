// COVERAGE_FILTER_VCF module

nextflow.enable.dsl = 2

//

process COVERAGE_FILTER_VCF {

    // Filter the VQSR + masked joint (multiallelic) VCF to remove clones that failed the coverage filter, every
    // normal, and exclude_libraries. ALT alleles no longer seen in any remaining genotype are trimmed, and records
    // with no ALT allele left are dropped; AC/AN are recomputed for the remaining samples.
    tag "${meta.donor}"
    label 'coverage'

    input:
    tuple val(meta), path(vcf), path(tbi), path(drop)

    output:
    tuple val(meta), path("${meta.donor}.grch38.coverage_filter.vcf.gz"), path("${meta.donor}.grch38.coverage_filter.vcf.gz.tbi"), emit: vcf
    tuple val(meta), path("${meta.donor}.coverage_filter.tsv"), emit: ledger

    script:
    def donor    = meta.donor
    def normals  = meta.normals.join(' ')
    def excluded = meta.exclude.join(' ')
    def exclude  = (meta.normals + meta.exclude).join(' ')
    """
    # samples to remove: failing clones, normals and exclude_libraries (LIST_CLONES checked they are in the VCF)
    { cat ${drop}; printf '%s\\n' ${exclude}; } | awk 'NF' | sort -u > drop.txt

    # sample exclusion only if there is any (an empty -S ^ list is an error)
    drop=()
    [ -s drop.txt ] && drop=(-S ^drop.txt)
    bcftools view \${drop[@]+"\${drop[@]}"} --trim-alt-alleles -c 1 --threads ${task.cpus} -Oz -o ${donor}.grch38.coverage_filter.vcf.gz ${vcf}
    bcftools index --tbi --threads ${task.cpus} ${donor}.grch38.coverage_filter.vcf.gz
    echo "removed \$(wc -l < drop.txt) samples: \$(tr '\\n' ' ' < drop.txt)" >&2

    # ledger, step 3: each sample removed (normal, excluded library, failed coverage) or kept (clone)
    bcftools query -l ${vcf} | awk -v OFS='\\t' -v d=${donor} \\
        -v normals="${normals}" -v excluded="${excluded}" '
        FILENAME == ARGV[1] { cov[\$1] = 1; next }
        FNR == 1 { split(normals, a, " "); for (i in a) nrm[a[i]] = 1; split(excluded, a, " "); for (i in a) exc[a[i]] = 1 }
        {
            if (\$1 in nrm) r = "normal"; else if (\$1 in exc) r = "excluded"; else if (\$1 in cov) r = "coverage"; else r = "clone"
            print d, 3, "sample_removal", "sample", (r == "clone" ? "retained" : "removed"), r, ".", \$1, 1
        }' ${drop} - > ${donor}.coverage_filter.tsv
    # ledger, step 4: ALT alleles trimmed (no remaining genotype carries them)
    keys() { bcftools norm -m -any -Ou "\$1" 2> /dev/null | bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\t%TYPE\\n' | LC_ALL=C sort -u; }
    keys ${vcf} > before.txt
    keys ${donor}.grch38.coverage_filter.vcf.gz > after.txt
    tally() { awk -v OFS='\\t' -v d=${donor} -v st="\$1" -v r="\$2" '{ n[tolower(\$5)]++ } END { for (t in n) print d, 4, "allele_trim", "allele", st, r, t, ".", n[t] }'; }
    LC_ALL=C comm -23 before.txt after.txt | tally removed allele_trim >> ${donor}.coverage_filter.tsv
    tally retained . < after.txt >> ${donor}.coverage_filter.tsv
    rm -f before.txt after.txt drop.txt
    """

    stub:
    """
    touch ${meta.donor}.grch38.coverage_filter.vcf.gz ${meta.donor}.grch38.coverage_filter.vcf.gz.tbi
    printf '${meta.donor}\\t3\\tsample_removal\\tsample\\tretained\\tclone\\t.\\tcloneA\\t1\\n' > ${meta.donor}.coverage_filter.tsv
    """

}


//

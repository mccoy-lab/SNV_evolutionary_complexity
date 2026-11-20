// PGERMLINEPOLY_GATHER module

nextflow.enable.dsl = 2

//

process PGERMLINEPOLY_GATHER {

    // Gather: concatenate the per-chromosome VCFs in VCF order, and tabulate each chromosome's EM estimates. AD zeroed
    // for pGermlinePoly is set back to missing (bin/germline/restore_missing_ad.awk).
    tag "${meta.donor}"
    label 'pgermlinepoly'
    publishDir "${params.output_folder}/${meta.donor}/pgermlinepoly", mode: 'copy', pattern: "*.pgermlinepoly_em.tsv"

    input:
    tuple val(meta), path(vcfs), path(tbis)   // in VCF order

    output:
    tuple val(meta), path("${meta.donor}.grch38.pgermlinepoly.vcf.gz"), path("${meta.donor}.grch38.pgermlinepoly.vcf.gz.tbi"), emit: vcf
    tuple val(meta), path("${meta.donor}.pgermlinepoly_em.tsv"), emit: em
    tuple val(meta), path("${meta.donor}.pgermlinepoly.tsv"),    emit: ledger

    script:
    def donor  = meta.donor
    def ledger = "${projectDir}/bin/common/ledger_alleles.sh"
    """
    # EM estimates per chromosome (one row per chunk, in VCF order): chrom, n_records, lambda_*, kappa_hat
    for v in ${vcfs}; do
        bcftools index -s \$v | awk -v OFS='\\t' '{print \$1, \$3}'
        bcftools view -h \$v | grep -E '^##(lambda_[^=]+|kappa_hat)=' || true
    done | awk -v OFS='\\t' '
        !/^##/ { n++; chrom[n] = \$1; nrec[n] = \$2; next }
        { split(substr(\$0, 3), kv, "="); if (!(kv[1] in seen)) { seen[kv[1]] = 1; keys[++nk] = kv[1] }; val[n, kv[1]] = kv[2] }
        END {
            h = "chrom" OFS "n_records"; for (k = 1; k <= nk; k++) h = h OFS keys[k]; print h
            for (i = 1; i <= n; i++) { r = chrom[i] OFS nrec[i]; for (k = 1; k <= nk; k++) r = r OFS val[i, keys[k]]; print r }
        }' > ${donor}.pgermlinepoly_em.tsv
    # concat keeps only the first chunk's EM header lines, so they are replaced by a pointer to the table
    bcftools concat --threads ${task.cpus} ${vcfs} \\
        | awk '/^##(lambda_[^=]+|kappa_hat)=/ { if (!done) print "##pGermlinePoly_EM=fitted per chromosome; see ${donor}.pgermlinepoly_em.tsv"; done = 1; next } { print }' \\
        | awk -f ${projectDir}/bin/germline/restore_missing_ad.awk \\
        | bcftools view -Oz -o ${donor}.grch38.pgermlinepoly.vcf.gz
    bcftools index --tbi --threads ${task.cpus} ${donor}.grch38.pgermlinepoly.vcf.gz
    echo "\$(bcftools index -n ${donor}.grch38.pgermlinepoly.vcf.gz) records from \$(echo ${vcfs} | wc -w) chromosomes" >&2

    # ledger, step 7: pGermlinePoly scores but removes nothing; alleles with AC > 0 carried through
    bash ${ledger} ${donor}.grch38.pgermlinepoly.vcf.gz ${donor} 7 pgermlinepoly retained . -i 'INFO/AC>0' > ${donor}.pgermlinepoly.tsv
    """

    stub:
    """
    touch ${meta.donor}.grch38.pgermlinepoly.vcf.gz ${meta.donor}.grch38.pgermlinepoly.vcf.gz.tbi ${meta.donor}.pgermlinepoly_em.tsv
    printf '${meta.donor}\\t7\\tpgermlinepoly\\tallele\\tretained\\t.\\tsnp\\t.\\t1\\n' > ${meta.donor}.pgermlinepoly.tsv
    """

}


//

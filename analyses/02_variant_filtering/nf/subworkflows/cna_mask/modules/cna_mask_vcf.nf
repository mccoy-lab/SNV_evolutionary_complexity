// CNA_MASK_VCF module

nextflow.enable.dsl = 2

//

process CNA_MASK_VCF {

    // Copy of the coverage-filtered joint (multiallelic) VCF in which each clone's genotype is set to missing inside
    // its arm-level or whole-chromosome CNAs; AC/AN are recomputed.
    tag "${meta.donor}"
    label 'coverage'

    input:
    tuple val(meta), path(vcf), path(tbi), path(mask)

    output:
    tuple val(meta), path("${meta.donor}.grch38.cna_mask.vcf.gz"), path("${meta.donor}.grch38.cna_mask.vcf.gz.tbi"), emit: vcf
    tuple val(meta), path("${meta.donor}.cna_mask.tsv"), emit: ledger

    script:
    def donor  = meta.donor
    def ledger = "${projectDir}/bin/common/ledger_alleles.sh"
    """
    bcftools view ${vcf} | awk -F '\\t' -v OFS='\\t' -v ledger=${donor}.cna_mask.tsv -v d=${donor} '
        # mask BED (chrom, 0-based start, end, sample, level): regions grouped by chromosome. FILENAME, not
        # NR == FNR, so an empty mask still works
        FILENAME == ARGV[1] { r = ++nr; rs[r] = \$2; re[r] = \$3; rn[r] = \$4; rl[r] = \$5; byc[\$1] = byc[\$1] " " r; next }
        /^##/ { print; next }
        # header line: record what was masked, and find each region sample column
        /^#CHROM/ {
            print "##cna_mask=<Description=\\"Genotypes set to missing in arm-level/whole-chromosome CNAs; regions in ${mask}\\">"
            for (i = 10; i <= NF; i++) { col[\$i] = i; name[i] = \$i }
            for (r = 1; r <= nr; r++) {
                if (!(rn[r] in col)) { print "mask sample " rn[r] " is not in the VCF" > "/dev/stderr"; exit 1 }
                rc[r] = col[rn[r]]
            }
            print; next
        }
        # records: every region of this chromosome containing POS masks its sample column
        {
            delete hit
            if (\$1 in byc) {
                m = split(byc[\$1], rr, " ")
                for (j = 1; j <= m; j++) {
                    r = rr[j]
                    if (\$2 > rs[r] && \$2 <= re[r]) {
                        gt = \$(rc[r]); sub(/:.*/, "", gt); gsub(/[0-9]+/, ".", gt)
                        \$(rc[r]) = gt; masked++
                        if (!(rc[r] in hit)) hit[rc[r]] = rl[r]
                    }
                }
            }
            # ledger: per sample, genotypes masked here, already missing (caller no-call) or called; only at
            # records with an SNV allele, as the ledger tabulates SNVs only: an ALT as long as REF that differs
            # from it at one base (a long-form SNV next to a deletion, e.g. CGTG>AGTG, counts)
            snv = 0; na = split(\$5, alt, ","); ref = toupper(\$4)
            for (k = 1; k <= na && !snv; k++) {
                a = toupper(alt[k])
                if (length(a) != length(ref) || a !~ /^[ACGTN]+\$/) continue
                nd = 0; for (c = 1; c <= length(ref); c++) if (substr(a, c, 1) != substr(ref, c, 1)) nd++
                snv = (nd == 1)
            }
            for (i = 10; i <= NF && snv; i++) {
                if (i in hit) { cna[i, hit[i]]++; lv[hit[i]] = 1; continue }
                g = \$i; sub(/:.*/, "", g)
                if (g ~ /^\\.([\\/|]\\.)*\$/) nocall[i]++; else called[i]++
            }
            print
        }
        END {
            printf "%d genotypes set to missing in %d regions\\n", masked, nr > "/dev/stderr"
            for (i in name) {
                for (l in lv) if ((i, l) in cna) print d, 5, "cna_mask", "genotype", "masked", "cna_" l, ".", name[i], cna[i, l] > ledger
                print d, 5, "cna_mask", "genotype", "missing", "no_call", ".", name[i], nocall[i] + 0 > ledger
                print d, 5, "cna_mask", "genotype", "retained", "called", ".", name[i], called[i] + 0 > ledger
            }
        }
    ' ${mask} - \\
        | bcftools +fill-tags -Oz -o ${donor}.grch38.cna_mask.vcf.gz -- -t AN,AC
    bcftools index --tbi --threads ${task.cpus} ${donor}.grch38.cna_mask.vcf.gz

    # ledger, step 5: ALT alleles every carrier of which was masked (AC = 0 after masking); they stay in the VCF
    # but are attributed here, and later steps count only alleles with AC > 0
    bash ${ledger} ${donor}.grch38.cna_mask.vcf.gz ${donor} 5 cna_mask removed cna_mask -i 'INFO/AC=0' >> ${donor}.cna_mask.tsv
    bash ${ledger} ${donor}.grch38.cna_mask.vcf.gz ${donor} 5 cna_mask retained . -i 'INFO/AC>0' >> ${donor}.cna_mask.tsv
    """

    stub:
    """
    touch ${meta.donor}.grch38.cna_mask.vcf.gz ${meta.donor}.grch38.cna_mask.vcf.gz.tbi
    printf '${meta.donor}\\t5\\tcna_mask\\tallele\\tretained\\t.\\tsnp\\t.\\t1\\n' > ${meta.donor}.cna_mask.tsv
    """

}


//

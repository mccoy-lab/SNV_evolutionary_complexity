# Sets missing AD to 0 reads for every allele (VCF text in, VCF text out). A record whose FORMAT has no AD gets one,
# and the INFO flag PGP_AD_ADDED so restore_missing_ad.awk can take it out again: pGermlinePoly reads AD from every
# biallelic SNP record and fails on a record without it.
BEGIN { FS = OFS = "\t" }
/^#CHROM/ { print "##INFO=<ID=PGP_AD_ADDED,Number=0,Type=Flag,Description=\"AD added to FORMAT for pGermlinePoly\">" }
/^#/ { print; next }
{
    # one 0 per allele (REF + each ALT)
    zeros = "0"; na = split($5, alts, ","); for (k = 1; k <= na; k++) zeros = zeros ",0"
    # position of AD in FORMAT; a record without AD gets it as the last key
    nf = split($9, keys, ":"); ad = 0
    for (k = 1; k <= nf; k++) if (keys[k] == "AD") ad = k
    if (!ad) {
        ad = nf + 1; $9 = $9 ":AD"
        $8 = ($8 == "." ? "" : $8 ";") "PGP_AD_ADDED"
        added++
    }
    for (i = 10; i <= NF; i++) {
        n = split($i, f, ":")
        # AD present with at least one value: keep the sample as it is
        if (n >= ad && f[ad] !~ /^[.,]*$/) continue
        for (k = n + 1; k <= ad; k++) f[k] = "."
        f[ad] = zeros
        s = f[1]; for (k = 2; k <= (n > ad ? n : ad); k++) s = s ":" f[k]
        $i = s; fixed++
    }
    print
}
END {
    printf "%d sample genotypes with missing AD set to 0 reads\n", fixed > "/dev/stderr"
    printf "%d records without AD in FORMAT given one\n", added > "/dev/stderr"
}

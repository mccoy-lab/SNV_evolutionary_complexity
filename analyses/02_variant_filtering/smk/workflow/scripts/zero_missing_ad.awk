# Sets missing AD to 0 reads for every allele (VCF text in, VCF text out).
BEGIN { FS = OFS = "\t" }
/^#/ { print; next }
{
    # position of AD in FORMAT; records without AD pass through
    nf = split($9, keys, ":"); ad = 0
    for (k = 1; k <= nf; k++) if (keys[k] == "AD") ad = k
    if (!ad) { print; next }
    # one 0 per allele (REF + each ALT)
    zeros = "0"; na = split($5, alts, ","); for (k = 1; k <= na; k++) zeros = zeros ",0"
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
END { printf "%d sample genotypes with missing AD set to 0 reads\n", fixed > "/dev/stderr" }

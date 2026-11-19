# Reverses zero_missing_ad.awk after pGermlinePoly (VCF text in, VCF text out)
BEGIN { FS = OFS = "\t" }
/^#/ { print; next }
{
    nf = split($9, keys, ":"); ad = dp = 0
    for (k = 1; k <= nf; k++) { if (keys[k] == "AD") ad = k; if (keys[k] == "DP") dp = k }
    if (!ad) { print; next }
    for (i = 10; i <= NF; i++) {
        n = split($i, f, ":")
        if (f[1] !~ /^\.([\/|]\.)*$/ || n < ad || f[ad] !~ /^0(,0)*$/) continue
        if (dp && n >= dp && f[dp] != ".") continue
        f[ad] = "."
        while (n > 1 && f[n] == ".") n--
        s = f[1]; for (k = 2; k <= n; k++) s = s ":" f[k]
        $i = s; restored++
    }
    print
}
END { printf "%d sample genotypes with AD restored to missing\n", restored > "/dev/stderr" }

# Reverses zero_missing_ad.awk after pGermlinePoly (VCF text in, VCF text out)
BEGIN { FS = OFS = "\t" }
/^##INFO=<ID=PGP_AD_ADDED,/ { next }
/^#/ { print; next }
{
    nf = split($9, keys, ":"); ad = dp = 0
    for (k = 1; k <= nf; k++) { if (keys[k] == "AD") ad = k; if (keys[k] == "DP") dp = k }
    if (!ad) { print; next }

    # AD added by zero_missing_ad.awk: drop the flag, and AD from FORMAT and from every sample
    ni = split($8, info, ";"); added = 0; s = ""
    for (k = 1; k <= ni; k++) { if (info[k] == "PGP_AD_ADDED") { added = 1; continue }; s = s (s == "" ? "" : ";") info[k] }
    if (added) {
        $8 = (s == "" ? "." : s)
        $9 = drop($9, ad)
        for (i = 10; i <= NF; i++) { $i = drop($i, ad); while ($i ~ /:\.$/) sub(/:\.$/, "", $i) }
        removed++
        print; next
    }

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
# a colon-separated string without its j-th field
function drop(str, j,    n, f, k, out) {
    n = split(str, f, ":"); out = ""
    for (k = 1; k <= n; k++) if (k != j) out = out (out == "" ? "" : ":") f[k]
    return (out == "" ? "." : out)
}
END {
    printf "%d sample genotypes with AD restored to missing\n", restored > "/dev/stderr"
    printf "%d records with the added AD removed\n", removed > "/dev/stderr"
}

# Allele fate rows from bcftools query lines (rules allele_fates_*).
#
# Input (tab-separated): CHROM POS REF ALT FILTER OLD_MULTI OLD_ATOM, '.' for an absent value.
# Each allele is reported as the ALT of its record in the joint input VCF, split but not atomized: from INFO/OLD_MULTI
# (bcftools norm -m -any --old-rec-tag in pgermlinepoly_input), else INFO/OLD_ATOM (norm --atomize), else the record.
#
# Variables:
#   step, order, status, reason  fixed values for every row
#   ledger=<file>                instead of step, order and reason: the allele's first FILTER flag, and that flag's step
#                                order in the step's filter counts table (its 'allele removed' row)
#   snv=1                        also report the SNV the allele was atomized to (CHROM:POS:REF>ALT)
#
# Output (tab-separated): chrom, pos, end, ref, alt, snv, step_order, step, status, reason
BEGIN {
    FS = OFS = "\t"
    if (ledger != "") {
        while ((getline line < ledger) > 0) {
            split(line, f, "\t")
            if (f[4] == "allele" && f[5] == "removed") ord[f[3]] = f[2]
        }
        close(ledger)
    }
}
{
    old = ($6 != ".") ? $6 : ($7 != ".") ? $7 : ""
    if (old != "") {
        split(old, t, "|"); split(t[4], alts, ",")
        c = t[1]; p = t[2]; r = t[3]; a = alts[t[5]]
    } else {
        c = $1; p = $2; r = $3; a = $4
    }
    st = step; od = order; rs = reason
    if (ledger != "") {
        split($5, flags, ";"); st = rs = flags[1]; od = ord[st]
        if (od == "") { print "allele_fates_rows.awk: no step for flag " st > "/dev/stderr"; exit 1 }
    }
    print c, p, p + length(r) - 1, r, a, (snv ? $1 ":" $2 ":" $3 ">" $4 : "."), od, st, status, rs
}

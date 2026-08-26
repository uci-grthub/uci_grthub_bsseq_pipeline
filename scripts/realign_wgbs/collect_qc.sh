#!/bin/bash
# Gather per-sample chr20 QC into one table, ranked by conversion rate.
#
# CHH is the conversion metric: methylation is essentially confined to CpG in
# mammals, so an observed CHH "methylation" rate is the non-conversion rate.
# CpG_corr applies the first-order correction (CpG_obs - CHH) / (1 - CHH) --
# use it for triage and ranking, not as a final value.
set -euo pipefail

PROJECT=/dfs9/ucightf-lab/projects/MaH/260819_MaH_emseq
OUT=$PROJECT/output/realign_wgbs
MANIFEST=$OUT/manifest.tsv
TABLE=$OUT/qc/conv_stage1.tsv

module load samtools/1.15.1 2>/dev/null || true

pct () {  # bedGraph -> "pct cov"; MethylDackel cols 5=nMeth 6=nUnmeth
    local f="$1"
    [ -s "$f" ] || { echo "NA 0"; return; }
    awk 'NR>1 {m+=$5; u+=$6} END {t=m+u; if (t>0) printf "%.3f %d", 100*m/t, t; else printf "NA 0"}' "$f"
}

printf 'batch\tsample\tCpG_pct\tCpG_corr\tCHG_pct\tCHH_pct\tCHH_cov\tmapped_pairs\tpct_dup\n' > "$TABLE"

while IFS=$'\t' read -r batch s _r1 _r2; do
    pre=$OUT/qc/${s}_chr20
    [ -s "${pre}_CpG.bedGraph" ] || { echo "skip (no QC yet): $s" >&2; continue; }

    read -r cpg cpgcov  <<< "$(pct "${pre}_CpG.bedGraph")"
    read -r chg _       <<< "$(pct "${pre}_CHG.bedGraph")"
    read -r chh chhcov  <<< "$(pct "${pre}_CHH.bedGraph")"

    corr=$(awk -v c="$cpg" -v h="$chh" 'BEGIN {if (c=="NA"||h=="NA") print "NA"; else printf "%.3f", (c-h)/(1-h/100)}')

    # idxstats reads the .bai only -- a full `samtools view -c` scan over a 12 GB
    # BAM takes minutes per sample and the index already has the answer.
    bam=$OUT/bam/${s}.filter.sorted.bam
    pairs=$( [ -s "${bam}.bai" ] && samtools idxstats "$bam" | awk '{m+=$3} END {print int(m/2)}' || echo NA )

    met=$OUT/bam/${s}.markdup_metrics
    dup=$( [ -s "$met" ] && awk '/^LIBRARY/{getline; printf "%.2f", $9*100; exit}' "$met" || echo NA )

    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
        "$batch" "$s" "$cpg" "$corr" "$chg" "$chh" "$chhcov" "$pairs" "$dup" >> "$TABLE"
done < <(awk -F'\t' 'NR>1' "$MANIFEST")

echo "=== $TABLE (sorted by CHH ascending) ==="
{ head -1 "$TABLE"; tail -n +2 "$TABLE" | sort -t$'\t' -k6,6g; } | column -t

echo
echo "=== samples above the 5% CHH cutoff ==="
awk -F'\t' 'NR>1 && $6!="NA" && $6>5 {print $1"\t"$2"\t"$6}' "$TABLE" | sort -t$'\t' -k3,3gr | column -t
echo
awk -F'\t' 'NR>1 && $6!="NA" {n++; if($6>5)f++; if($6>10)t++}
    END {printf "n=%d  above 5%%: %d  above 10%%: %d\n", n, f, t}' "$TABLE"

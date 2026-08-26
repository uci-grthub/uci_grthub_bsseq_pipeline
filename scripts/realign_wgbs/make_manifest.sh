#!/bin/bash
# Build the sample manifest for the 2021 + 2022 whole-genome realignment.
#
# Both batches are already Trimmomatic-trimmed (and the 2022 batch lane-merged
# via merged_trimmed/merged.sub), so we start from the _trimmed_1P/_2P pairs and
# do not re-trim.
set -euo pipefail

PROJECT=/dfs9/ucightf-lab/projects/MaH/260819_MaH_emseq
OUT=$PROJECT/output/realign_wgbs
MANIFEST=$OUT/manifest.tsv

DIR_2021=/dfs9/ucightf-lab/projects/MaH/071421_MaH/trimmed_fastq
DIR_2022=/dfs9/ucightf-lab/projects/MaH/051122_MaH_methylseq/merged_trimmed

mkdir -p "$OUT"
printf 'batch\tsample\tR1\tR2\n' > "$MANIFEST"

add_batch () {
    local batch="$1" dir="$2" n=0
    for r1 in "$dir"/*_trimmed_1P.fq.gz; do
        local s r2
        s=$(basename "$r1" _trimmed_1P.fq.gz)
        r2="$dir/${s}_trimmed_2P.fq.gz"
        if [ ! -s "$r2" ]; then
            echo "ERROR: missing or empty mate for $s: $r2" >&2
            exit 1
        fi
        printf '%s\t%s\t%s\t%s\n' "$batch" "$s" "$r1" "$r2" >> "$MANIFEST"
        n=$((n+1))
    done
    echo "$batch: $n samples"
}

add_batch 2021 "$DIR_2021"
add_batch 2022 "$DIR_2022"

echo "wrote $MANIFEST ($(($(wc -l < "$MANIFEST") - 1)) samples + header)"

# Guard against the 0-byte-BAM class of failure: every input must be non-empty.
awk -F'\t' 'NR>1 {print $3"\n"$4}' "$MANIFEST" | while read -r f; do
    [ -s "$f" ] || { echo "ERROR: empty or missing input: $f" >&2; exit 1; }
done
echo "all inputs present and non-zero"

#!/bin/bash
#SBATCH --job-name=realign_wgbs
#SBATCH -A SBSANDME_LAB
#SBATCH -p standard
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem-per-cpu=6G
#SBATCH --time=24:00:00
#SBATCH --array=1-36%8
#SBATCH --error=output/realign_wgbs/logs/slurm-%x.%A_%a.err
#SBATCH --output=output/realign_wgbs/logs/slurm-%x.%A_%a.out
#
# Stage 1: align one sample with bwameth, filter/sort/index, mark duplicates,
# and call chr20 methylation for the conversion-rate QC table.
#
# Submit from the project root (a shared filesystem path). Submitting from a
# node-local /tmp scratchpad fails in ~1 second with exit 1.
set -euo pipefail

PROJECT=/dfs9/ucightf-lab/projects/MaH/260819_MaH_emseq
OUT=$PROJECT/output/realign_wgbs
MANIFEST=$OUT/manifest.tsv

# Same reference and aligner as the 2024 Twist batch — cross-batch
# comparability of the conversion rates is the entire point of this run.
REF=/dfs9/ucightf-lab/projects/Twist_methyaltome_Human_BED/250103_Twist_BWAmeth_Index/hg38.fa
SIF=/dfs8/singularity_containers/rcic/bwameth-0.2.7.sif
module load singularity/3.9.4
module load samtools/1.15.1
module load java/17
module load picard-tools/3.3.0
# MethylDackel from the repo's pixi environment. Run `pixi install -e tools` once,
# and submit from the repo root.
PIXI_BIN="$SLURM_SUBMIT_DIR/.pixi/envs/tools/bin"
[ -x "$PIXI_BIN/MethylDackel" ] || { echo "ERROR: no MethylDackel in $PIXI_BIN" >&2; exit 1; }
export PATH="$PATH:$PIXI_BIN"

PICARD=$PICARDTOOLS/picard.jar

read -r batch s R1 R2 < <(awk -F'\t' -v n="$SLURM_ARRAY_TASK_ID" 'NR==n+1' "$MANIFEST")
[ -n "${s:-}" ] || { echo "ERROR: no manifest row for task $SLURM_ARRAY_TASK_ID" >&2; exit 1; }

echo "=== task $SLURM_ARRAY_TASK_ID  batch=$batch  sample=$s"
echo "R1=$R1"
echo "R2=$R2"

TMP=${TMPDIR:-/tmp/$USER}/$SLURM_JOB_ID.$SLURM_ARRAY_TASK_ID
mkdir -p "$TMP"
trap 'rm -rf "$TMP"' EXIT

FILT=$OUT/bam/${s}.filter.sorted.bam
DEDUP=$OUT/bam/${s}.markdup.bam

# --- align -------------------------------------------------------------------
# Piped end to end: bwameth's SAM never touches disk. The 2024 core run left one
# 353 GB uncompressed .sam per sample (2.0 TB across both pools) by not doing this.
# -f 2 -F 2816 matches the 2024 filtering exactly (proper pairs; drop secondary,
# QC-fail, supplementary).
if [ ! -s "$FILT" ]; then
    RG=$(printf '@RG\\tID:%s\\tPL:illumina\\tLB:%s\\tSM:%s' "$s" "$s" "$s")
    singularity exec "$SIF" bwameth.py \
        --reference "$REF" \
        -t 16 \
        --read-group "$RG" \
        "$R1" "$R2" \
      | samtools view -b -f 2 -F 2816 - \
      | samtools sort -@ 8 -m 3G -T "$TMP/sort" -o "$FILT" -
    samtools index -@ 8 "$FILT"
else
    echo "skip align: $FILT exists"
fi

samtools quickcheck -v "$FILT" || { echo "ERROR: $FILT failed quickcheck" >&2; exit 1; }

# --- mark duplicates ---------------------------------------------------------
# Used by Stage 2 only. Stage 1 QC deliberately runs on the pre-dedup BAM.
if [ ! -s "$DEDUP" ]; then
    java -Xmx32g -jar "$PICARD" MarkDuplicates \
        --INPUT "$FILT" \
        --OUTPUT "$DEDUP" \
        --METRICS_FILE "$OUT/bam/${s}.markdup_metrics" \
        --TMP_DIR "$TMP" \
        --VALIDATION_STRINGENCY LENIENT
    samtools index -@ 8 "$DEDUP"
else
    echo "skip markdup: $DEDUP exists"
fi

# --- chr20 conversion QC -----------------------------------------------------
# On the PRE-DEDUP bam, no --OT/--OB trimming: reproduces the exact conditions
# under which the 2024 Twist numbers were measured. M-bias here is flat across
# all 151 read positions, so trimming would not reduce the non-CpG signal anyway.
MethylDackel extract --CHH --CHG -@ 8 -r chr20 \
    -o "$OUT/qc/${s}_chr20" "$REF" "$FILT"

echo "=== done $s"

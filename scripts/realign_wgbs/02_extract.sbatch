#!/bin/bash
#SBATCH --job-name=extract_wgbs
#SBATCH -A SBSANDME_LAB
#SBATCH -p standard
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=6G
#SBATCH --time=12:00:00
#SBATCH --error=output/realign_wgbs/logs/slurm-%x.%A_%a.err
#SBATCH --output=output/realign_wgbs/logs/slurm-%x.%A_%a.out
#
# Stage 2: genome-wide methylation extraction for the samples that passed the
# Stage 1 conversion cutoff. Produces .bedGraph and .methylKit for methylKit/DMR.
#
# Reads its sample list from output/realign_wgbs/qc/survivors.txt (one sample
# per line), which collect_qc.sh output should be used to build. Submit with
# --array=1-<number of survivors>.
set -euo pipefail

PROJECT=/dfs9/ucightf-lab/projects/MaH/260819_MaH_emseq
OUT=$PROJECT/output/realign_wgbs
SURVIVORS=$OUT/qc/survivors.txt

REF=/dfs9/ucightf-lab/projects/Twist_methyaltome_Human_BED/250103_Twist_BWAmeth_Index/hg38.fa

module load samtools/1.15.1
# MethylDackel from the repo's pixi environment. Run `pixi install -e tools` once,
# and submit from the repo root.
PIXI_BIN="$SLURM_SUBMIT_DIR/.pixi/envs/tools/bin"
[ -x "$PIXI_BIN/MethylDackel" ] || { echo "ERROR: no MethylDackel in $PIXI_BIN" >&2; exit 1; }
export PATH="$PATH:$PIXI_BIN"

s=$(awk -v n="$SLURM_ARRAY_TASK_ID" 'NR==n' "$SURVIVORS")
[ -n "${s:-}" ] || { echo "ERROR: no survivor row for task $SLURM_ARRAY_TASK_ID" >&2; exit 1; }

BAM=$OUT/bam/${s}.markdup.bam
[ -s "$BAM" ] || { echo "ERROR: missing $BAM" >&2; exit 1; }

echo "=== task $SLURM_ARRAY_TASK_ID  sample=$s"

# M-bias is recorded for the record only. Do NOT derive --OT/--OB from it:
# the non-CpG signal is flat across all 151 read positions, so trimming does
# not reduce it. (Snakefile:403 parses bounds with `cut -d ' ' -f 5`, applying
# only --OB and silently dropping --OT -- do not copy that.)
MethylDackel mbias --CHG --CHH -@ 8 "$REF" "$BAM" "$OUT/mbias/${s}" \
    2> "$OUT/mbias/${s}.mbias"

# methylKit format for DMR calling
MethylDackel extract --CHG --CHH --methylKit -@ 8 \
    -o "$OUT/methyldackel/${s}" "$REF" "$BAM"

# bedGraph for everything else
MethylDackel extract --CHG --CHH -@ 8 \
    -o "$OUT/methyldackel/${s}" "$REF" "$BAM"

echo "=== done $s"

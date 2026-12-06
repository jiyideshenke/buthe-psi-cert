#!/bin/bash
#SBATCH --partition=cdhcnormal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --time=04:00:00
#SBATCH --output=/work/home/jiyideshenke/buthe/logs/shard-%j.out
set -euo pipefail
W=/work/home/jiyideshenke/buthe
mkdir -p "$W/zeros" "$W/logs"
LO=${LO:-0}
HI=${HI:-100000}
DPS=${DPS:-25}
OUT="$W/zeros/part-${LO}-${HI}.npz"
echo "shard $LO..$HI dps=$DPS $(hostname) $(date)"
python3 "$W/zeros_shard.py" --lo "$LO" --hi "$HI" --dps "$DPS" --out "$OUT"
echo "done $OUT"
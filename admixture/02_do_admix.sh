#!/bin/bash
#SBATCH --job-name=admix
#SBATCH --partition=cpu     
#SBATCH --time=10:00
#SBATCH --array=1-120
#SBATCH --mem=8G            
#SBATCH --cpus-per-task=4   
#SBATCH --output=logs/admix_%a.out

# Run a single ADMIXTURE (K, rep) combination as one array job.
#
# Required environment variables:
#   PLINK_PREFIX   absolute path to .bed/.bim/.fam files (without extension)
#   OUTDIR         where to write results
#   K_MAX          maximum K
#   N_REPS         number of replicates per K
#
# The SLURM array index encodes (K, rep) as:
#   K   = ((SLURM_ARRAY_TASK_ID - 1) / N_REPS) + 1
#   rep = ((SLURM_ARRAY_TASK_ID - 1) % N_REPS) + 1
#
# Total array size = K_MAX * N_REPS.

OUTDIR=$(pwd)/admixture_runs
PLINK_PREFIX=$(pwd)/admix_inputs/merc_admix

# K range and replicate count
K_MAX=8
N_REPS=15

# Decode K and rep from the array index
TASK_ID=$SLURM_ARRAY_TASK_ID
K=$(( (TASK_ID - 1) / N_REPS + 1 ))
REP=$(( (TASK_ID - 1) % N_REPS + 1 ))
SEED=$((K * 1000 + REP))

echo "task=$TASK_ID  K=$K  rep=$REP  seed=$SEED"
echo "PLINK_PREFIX=$PLINK_PREFIX"
echo "OUTDIR=$OUTDIR"

BED_BASENAME=$(basename "$PLINK_PREFIX")
RUN_DIR="$OUTDIR/K${K}/rep${REP}"
mkdir -p "$RUN_DIR"

# Symlink PLINK files into run directory (admixture writes output to cwd)
ln -sf "${PLINK_PREFIX}.bed" "$RUN_DIR/"
ln -sf "${PLINK_PREFIX}.bim" "$RUN_DIR/"
ln -sf "${PLINK_PREFIX}.fam" "$RUN_DIR/"

LOG="$RUN_DIR/log.txt"

cd "$RUN_DIR"
admixture --cv \
    -s "$SEED" \
    -j"$SLURM_CPUS_PER_TASK" \
    "${BED_BASENAME}.bed" \
    "$K" \
    > "log.txt" 2>&1

# Append CV error to a shared summary file 
CV_ERR=$(grep "^CV error" "$LOG" | awk '{print $NF}')
if [[ -z "$CV_ERR" ]]; then CV_ERR="NA"; fi

CV_FILE="$OUTDIR/cv_errors.tsv"
{
    flock -x 200
    # write header once if file doesn't exist or is empty
    if [[ ! -s "$CV_FILE" ]]; then
        echo -e "K\trep\tseed\tcv_error" > "$CV_FILE"
    fi
    echo -e "${K}\t${REP}\t${SEED}\t${CV_ERR}" >> "$CV_FILE"
} 200>"$OUTDIR/.cv_errors.lock"

echo "done. K=$K rep=$REP cv_error=$CV_ERR"

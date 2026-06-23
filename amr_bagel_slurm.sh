#!/bin/bash
#SBATCH --job-name=amr_bagel                   # Job name
#SBATCH --output=logs/amr_bagel_%A_%a.out      # Stdout (%A=array master, %a=task)
#SBATCH --error=logs/amr_bagel_%A_%a.err       # Stderr
#SBATCH --time=06:00:00                        # Max wall time per sample
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G                              # 16 GB per sample is plenty
#SBATCH --partition=normal                     # NMSU Discovery — adjust if needed
# #SBATCH --account=YOUR_ACCOUNT               # Uncomment & set if required
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=gtaiwo@nmsu.edu
#SBATCH --array=0-12                           # 13 samples (indices 0–12)

# ─────────────────────────────────────────────────────────────
# AMR-BAGEL Pipeline — NMSU Discovery SLURM Array Job
# ─────────────────────────────────────────────────────────────
#
# Processes 13 rumen metagenomics samples (7 CON + 6 SCFP)
# as a SLURM array job — one sample per task.
#
# Usage:
#   sbatch amr_bagel_slurm.sh                    # all 13 samples
#   sbatch --array=0    amr_bagel_slurm.sh       # just RUM_KSU_17
#   sbatch --array=0-6  amr_bagel_slurm.sh       # CON samples only
#   sbatch --array=7-12 amr_bagel_slurm.sh       # SCFP samples only
#
# After all array tasks finish, run the merge step:
#   sbatch amr_bagel_slurm.sh --merge
# ─────────────────────────────────────────────────────────────

set -eo pipefail

# ── SAMPLE LIST (matches metadata_13.csv order) ──────────────
SAMPLES=(
    RUM_KSU_17   # 0  CON
    RUM_KSU_20   # 1  CON
    RUM_KSU_21   # 2  CON
    RUM_KSU_42   # 3  CON
    RUM_KSU_43   # 4  CON
    RUM_KSU_46   # 5  CON
    RUM_KSU_47   # 6  CON
    RUM_KSU_18   # 7  SCFP
    RUM_KSU_19   # 8  SCFP
    RUM_KSU_23   # 9  SCFP
    RUM_KSU_44   # 10 SCFP
    RUM_KSU_45   # 11 SCFP
    RUM_KSU_48   # 12 SCFP
)

# ── USER CONFIGURATION ───────────────────────────────────────
# Adjust these paths to match your HPC directory layout.
# Copy your data to $HOME or /scratch BEFORE submitting.
# Do NOT run from NTFS (/mnt/d/) on WSL.

WORKDIR="$HOME/Wisconsin_data1"               # <-- set to your HPC project dir
ASSEMBLY_DIR="${WORKDIR}/functional_results/assemblies"
PROTEIN_DIR="${WORKDIR}/functional_results/predicted_genes"
METADATA="${WORKDIR}/metadata_13.csv"
OUTPUT_DIR="${WORKDIR}/amr_bagel_results"
PIPELINE_SCRIPT="${WORKDIR}/amr_bagel_pipeline.py"
THREADS=${SLURM_CPUS_PER_TASK:-8}
CONDA_ENV="amr_bagel"

# ── SETUP ─────────────────────────────────────────────────────

mkdir -p logs

echo "============================================================"
echo "  AMR-BAGEL Pipeline — NMSU Discovery"
echo "  Job ID        : ${SLURM_ARRAY_JOB_ID:-$SLURM_JOB_ID}"
echo "  Array Task    : ${SLURM_ARRAY_TASK_ID:-N/A}"
echo "  Node          : $(hostname)"
echo "  CPUs          : ${SLURM_CPUS_PER_TASK:-8}"
echo "  Start time    : $(date)"
echo "============================================================"

# ── LOAD CONDA ENVIRONMENT ───────────────────────────────────
# NMSU Discovery uses conda/2026a module
module load conda/2026a

# Initialize conda for this shell
eval "$(conda shell.bash hook)"

conda activate amr_bagel || {
    echo "ERROR: Cannot activate conda environment '$CONDA_ENV'"
    echo ""
    echo "Create it once with:"
    echo "  conda create -n amr_bagel -y -c bioconda -c conda-forge \\"
    echo "    python=3.10 biopython requests pandas matplotlib seaborn \\"
    echo "    abricate ncbi-amrfinderplus"
    echo ""
    echo "Then update tool databases:"
    echo "  conda activate amr_bagel"
    echo "  abricate --setupdb"
    echo "  amrfinder --update"
    exit 1
}

# ── DEPENDENCY CHECK ──────────────────────────────────────────

echo ""
echo "[Check] Python: $(python --version)"
echo "[Check] ABRicate: $(abricate --version 2>&1 | head -1 || echo 'NOT FOUND')"
echo "[Check] AMRFinderPlus: $(amrfinder --version 2>&1 | head -1 || echo 'NOT FOUND')"

python -c "
import importlib.util, sys
required = ['Bio', 'requests', 'pandas', 'matplotlib', 'seaborn']
missing  = [p for p in required if not importlib.util.find_spec(p)]
if missing:
    print('MISSING packages:', missing)
    sys.exit(1)
print('[Check] All Python packages OK')
"

# ── CHECK FOR MERGE-ONLY MODE ────────────────────────────────
# After all array tasks finish, run: sbatch amr_bagel_slurm.sh --merge

if [[ "${1:-}" == "--merge" ]]; then
    echo ""
    echo "[Merge] Running merge + visualization for all 13 samples ..."
    python "$PIPELINE_SCRIPT" \
        --assembly-dir "$ASSEMBLY_DIR" \
        --protein-dir  "$PROTEIN_DIR" \
        --metadata     "$METADATA" \
        --output       "$OUTPUT_DIR" \
        --threads      "$THREADS" \
        --offline \
        --merge-only

    echo ""
    echo "============================================================"
    echo "  Merge complete!  Results: ${OUTPUT_DIR}/"
    echo "  End time: $(date)"
    echo "============================================================"
    exit 0
fi

# ── RUN SINGLE SAMPLE (ARRAY TASK) ───────────────────────────

SAMPLE="${SAMPLES[${SLURM_ARRAY_TASK_ID:-0}]}"
echo ""
echo "[Pipeline] Sample: ${SAMPLE}"
echo ""

# Validate assembly exists
if [[ ! -f "${ASSEMBLY_DIR}/${SAMPLE}/assembly.fasta" ]]; then
    echo "ERROR: Assembly not found: ${ASSEMBLY_DIR}/${SAMPLE}/assembly.fasta"
    exit 1
fi

# Run pipeline for this one sample (offline — skip BAGEL4 web to avoid
# rate-limiting across 13 parallel submissions; enable with --no-offline)
python "$PIPELINE_SCRIPT" \
    --assembly-dir "$ASSEMBLY_DIR" \
    --protein-dir  "$PROTEIN_DIR" \
    --metadata     "$METADATA" \
    --sample       "$SAMPLE" \
    --output       "$OUTPUT_DIR" \
    --threads      "$THREADS" \
    --offline

# ── POST-RUN ─────────────────────────────────────────────────

echo ""
echo "============================================================"
echo "  Sample ${SAMPLE} complete!"
echo "  End time : $(date)"
echo "  Exit code: $?"
echo "============================================================"

#!/usr/bin/env bash
# Submit from the MerscopeFlow project root:
#   sbatch scripts/run_vmdavis.slurm
# Command-line sbatch options override these safe defaults.
#SBATCH --job-name=MerscopeFlow
#SBATCH --partition=bsbc
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=128G
#SBATCH --time=2-00:00:00
#SBATCH --output=MerscopeFlow-%j.out
#SBATCH --error=MerscopeFlow-%j.err

set -euo pipefail

app_dir=${VM_DAVIS_APP_DIR:-${SLURM_SUBMIT_DIR:-}}
if [[ -z "$app_dir" || ! -f "$app_dir/run_app.R" || ! -f "$app_dir/global.R" ]]; then
    echo "ERROR: submit this job from the MerscopeFlow project root, or export VM_DAVIS_APP_DIR." >&2
    exit 2
fi
app_dir=$(cd "$app_dir" && pwd -P)
cd "$app_dir"

job_id=${SLURM_JOB_ID:-0}
if [[ ! "$job_id" =~ ^[0-9]+$ ]]; then
    echo "ERROR: SLURM_JOB_ID is unavailable; launch this file with sbatch." >&2
    exit 2
fi

# A per-job high port avoids most collisions. Set VM_DAVIS_PORT before sbatch
# when a specific port is required.
export VM_DAVIS_PORT=${VM_DAVIS_PORT:-$((30000 + job_id % 20000))}
export VM_DAVIS_HOST=${VM_DAVIS_HOST:-127.0.0.1}
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}
export OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}
export MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}

node=$(hostname -f 2>/dev/null || hostname)
echo "MerscopeFlow Slurm job: $job_id"
echo "Node: $node"
echo "App directory: $app_dir"
echo "Allocated CPUs: ${SLURM_CPUS_PER_TASK:-unknown}"
echo "Allocated memory: ${SLURM_MEM_PER_NODE:-unknown} MiB"
echo "Listening only on $VM_DAVIS_HOST:$VM_DAVIS_PORT"
echo "SSH tunnel from your computer:"
echo "  ssh -N -L 8787:127.0.0.1:$VM_DAVIS_PORT ${USER}@${node}"
echo "Then open http://127.0.0.1:8787"

exec Rscript run_app.R

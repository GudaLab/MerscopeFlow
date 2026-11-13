#!/usr/bin/env bash
# Submit from the MerscopeFlow project root:
#   sbatch scripts/prepare_condition_example.slurm
#SBATCH --job-name=MerscopeFlow-full-example
#SBATCH --partition=bsbc
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=MerscopeFlow-full-example-%j.out
#SBATCH --error=MerscopeFlow-full-example-%j.err

set -euo pipefail

app_dir=${VM_DAVIS_APP_DIR:-${SLURM_SUBMIT_DIR:-}}
if [[ -z "$app_dir" || ! -f "$app_dir/global.R" ]]; then
    echo "ERROR: submit from the MerscopeFlow project root or export VM_DAVIS_APP_DIR." >&2
    exit 2
fi
cd "$app_dir"

export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}
export OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}
export MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}

echo "Building complete 312,014-cell control/treatment example"
Rscript scripts/prepare_condition_example.R
echo "Validating the rebuilt example"
Rscript scripts/verify_condition_example.R
echo "Complete condition example is ready."

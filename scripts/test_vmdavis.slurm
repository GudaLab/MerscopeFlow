#!/usr/bin/env bash
# Submit from the MerscopeFlow project root:
#   sbatch scripts/test_vmdavis.slurm
#SBATCH --job-name=MerscopeFlow-tests
#SBATCH --partition=bsbc
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --output=MerscopeFlow-tests-%j.out
#SBATCH --error=MerscopeFlow-tests-%j.err

set -euo pipefail

app_dir=${VM_DAVIS_APP_DIR:-${SLURM_SUBMIT_DIR:-}}
if [[ -z "$app_dir" || ! -f "$app_dir/global.R" ]]; then
    echo "ERROR: submit from the MerscopeFlow project root or export VM_DAVIS_APP_DIR." >&2
    exit 2
fi
cd "$app_dir"

tests=(
  tests/regression_home_manual.R
  tests/regression_dashboard_style.R
  tests/regression_presentation_20261021.R
  tests/regression_controls_20261022.R
  tests/regression_cancel_layout.R
  tests/regression_identity_sources.R
  tests/regression_example_bundle.R
  tests/regression_upload_background.R
  tests/regression_annotation_visuals.R
  tests/regression_lr_visuals.R
  tests/regression_cellchat.R
  tests/regression_updates_20261019.R
  tests/regression_preprocess_import.R
  tests/regression_edge_cases.R
  tests/regression_advanced.R
  tests/regression_review.R
  tests/regression_sample_gene.R
  tests/regression_trajectory_monocle.R
  tests/regression_trajectory_workflow.R
  tests/regression_enrichment.R
  tests/regression_export_safety.R
  tests/smoke_analysis.R
  tests/smoke_shiny.R
  tests/smoke_local_http.R
)

for test_file in "${tests[@]}"; do
    echo "==> Rscript $test_file"
    Rscript "$test_file"
done

echo "==> node tests/regression_browser_handlers.js"
node tests/regression_browser_handlers.js
echo "All MerscopeFlow regression tests passed."

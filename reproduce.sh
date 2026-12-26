#!/usr/bin/env bash
# Rebuild the paper's results and figures from the deposited data, in order, stopping at the first error.
#
#   conda activate milton        # environment.yml
#   bash reproduce.sh            # everything below; results in data/, Tables 1-2, S1-S3 and Figs. 1-3, S1-S18 in paper_figures/
#   bash reproduce.sh --list     # print the steps without running them
#
# Needs the Zenodo deposit copied over this folder and the cited downloads (README.md). It starts from the deposited
# files; how those were made is outside its scope.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
PY="${PYTHON:-python}"
LIST=0; [[ "${1:-}" == "--list" ]] && LIST=1
N=0

run() {   # run <script and arguments>
  local name log
  N=$((N + 1)); name="$1"; [[ "$1" == "-m" ]] && name="$2"
  printf '[%02d] %s\n' "$N" "$*"
  (( LIST )) && return
  log="logs/$(printf '%02d' "$N")_$(basename "$name" .py).log"
  "$PY" "$@" > "$log" 2>&1 || { echo "FAILED. Last lines of $log:" >&2; tail -n 20 "$log" >&2; exit 1; }
}

if (( ! LIST )); then
  # One file from each part of the data, so that an incomplete download is reported before anything runs
  missing=()
  for f in data/inputs/observations/IBTrACS.NA.v04r01.nc data/inputs/observations/HadCRUT.5.0.2.0.analysis.summary_series.global.annual.csv \
           data/inputs/slp_based/slp_based_absolute.json data/inputs/synthesis/scaling_assumptions.json \
           data/inputs/iris/iris_events_factual.csv data/inputs/wrf/wrf_member_tracks.xlsx; do
    [[ -e "$f" ]] || missing+=("$f")
  done
  if (( ${#missing[@]} )); then
    printf 'Missing data (README.md, steps 2 and 3):\n' >&2; printf '  %s\n' "${missing[@]}" >&2; exit 1
  fi
  mkdir -p logs
  export MPLBACKEND=Agg
  "$PY" -c 'import sys; assert sys.version_info[:2] == (3, 9), "use the environment in environment.yml (Python 3.9)"; import cartopy, netCDF4, scipy, xarray'
fi

# 1. Per-method estimates
run scripts/csi_tcs/compute_dai_distributions.py --config data/inputs/csi_tcs/csi_tcs_config_synoptic.json --outdir data/intermediate/csi_tcs/synoptic --include-quantiles
run scripts/csi_tcs/export_milton_intercomparison_csv.py
run scripts/iris_summary.py --vmax-units m/s --pi-units m/s
run scripts/track_based_variants.py
run scripts/analog_records.py
run scripts/normalize_wrf_spectral_nudging.py
run scripts/wrf_track_offset_diagnostics.py
run scripts/hazus_nsi_losses.py

# 2. The method table and the synthesis
run scripts/build_authoritative_intercomparison.py
run scripts/meta_analysis_gmt_scaled.py
run scripts/literature_benchmarks.py

# 3. The supplement's WRF landfall checks (Table S1, each member at its own crossing, and the landfall geometry)
run scripts/wrf_interpolated_landfall_variant.py
run scripts/wrf_landfall_geometry.py

# 4. Damage
run scripts/iris_dm_extrapolation_check.py
run scripts/hazus_nsi_damage_presentation.py
run scripts/iris_dm_presentation.py
run scripts/compact_damage_summary.py

# 5. The paper's tables, the numbers quoted in its text, and its figures (the notebook only draws)
run scripts/paper_tables.py
run scripts/in_text_numbers.py
run -m nbconvert --to notebook --execute --ExecutePreprocessor.timeout=1800 --output-dir paper_figures --output figures_executed.ipynb notebooks/figures.ipynb

(( LIST )) || echo "Done: $N steps. The paper's tables and figures are in paper_figures/, the method table in data/outputs/synthesis/."

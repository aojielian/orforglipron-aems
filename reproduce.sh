#!/usr/bin/env bash
set -euo pipefail
umask 077
unset PYTHONOPTIMIZE
: "${PYTHON:=python3}"
if [ "$#" -lt 1 ] || [ "$#" -gt 2 ]; then echo 'Usage: bash reproduce.sh NEW_DIRECTORY [REBUILT_PROJECT]'; exit 2; fi
case "$PYTHON" in
  */*) PYTHON="$(cd "$(dirname "$PYTHON")" && pwd)/$(basename "$PYTHON")" ;;
esac
out="$1"
test ! -e "$out" || { echo 'Choose a new output directory.'; exit 2; }
mkdir "$out"
out=$(cd "$out" && pwd)
if [ "$#" = 2 ]; then project=$(cd "$2" && pwd); fi
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 MPLBACKEND=Agg
export MPLCONFIGDIR="$out/.mpl" XDG_CACHE_HOME="$out/.cache"
"$PYTHON" -B check_files.py
"$PYTHON" -B plots/rebuild.py "$out/plots"
"$PYTHON" -B code/replay_strata.py "$out/estimates"
"$PYTHON" -B code/verify_achieve3.py > "$out/figure4_replay.tsv"
"$PYTHON" -B code/clinical_sensitivity.py > "$out/source_sensitivity.tsv"
"$PYTHON" -B aggregate/recompute.py "$out/aggregate"
"$PYTHON" -B code/verify_kit.py aggregate "$out/aggregate"
"$PYTHON" -B code/multiplicity.py --aggregate aggregate_inputs --out "$out/multiplicity"
if [ "$#" = 2 ]; then
  "$PYTHON" -B code/from_rebuild.py --project-root "$project" --out "$out/joint"
  "$PYTHON" -B code/r6.py --project-root "$project" --out "$out/core" --joint "$out/joint" --aggregate "$out/aggregate" --plan plan
  "$PYTHON" -B code/additional_replay.py --project-root "$project" --out "$out/additional"
  "$PYTHON" -B code/reporter.py --project-root "$project" --out "$out/reporter" --qa "$out/reporter_checks.tsv" --skip-history
  "$PYTHON" -B code/therapy.py --project-root "$project" --out "$out/therapy" --no-history-check
  "$PYTHON" -B code/plot_r6.py --results "$out" --out "$out/figures"
  "$PYTHON" -B code/verify_svg.py "$out" > "$out/plot_check.txt"
fi
echo 'Completed. Keep the private output directory local.'

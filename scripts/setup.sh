#!/usr/bin/env bash
set -euo pipefail

echo "[1/4] Checking R installation..."
if ! command -v Rscript >/dev/null 2>&1; then
  echo "Error: Rscript not found. Please install R and try again."
  exit 1
fi

echo "[2/4] Installing renv if missing..."
Rscript -e "if (!requireNamespace('renv', quietly = TRUE)) install.packages('renv', repos = 'https://cloud.r-project.org')"

if [[ -f "renv.lock" ]]; then
  echo "[3/4] Restoring project packages from renv.lock..."
  Rscript -e "renv::restore(prompt = FALSE)"
else
  echo "[3/4] renv.lock not found; skipping restore."
  echo "      Instructor step needed: initialize renv and commit renv.lock."
fi

if [[ -f "scripts/check_setup.R" ]]; then
  echo "[4/4] Running setup checks..."
  Rscript scripts/check_setup.R
else
  echo "[4/4] No scripts/check_setup.R found; skipping checks."
fi

echo "Setup complete."

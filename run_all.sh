#!/usr/bin/env bash
# usage: bash run_all.sh <folder with the extracted EDX zip files>
set -euo pipefail
RAW="${1:?give the folder with the extracted EDX zip files}"
cd "$(dirname "$0")"
python scripts/prepare.py "$RAW"
for s in friction_transfer standard_model detection propagation; do
  echo "== $s"; python "scripts/$s.py"
done
echo "== vendor_bhp"; python scripts/vendor_bhp.py "$RAW"

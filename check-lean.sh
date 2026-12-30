#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
for file in Atomic.lean Area.lean Drift.lean Gap.lean Total.lean SpectrumAC.lean ArcSupport.lean Triple.lean UniqueLaw.lean Lewis.lean LocalLaw.lean Mixing.lean MedianFilter.lean Plucker.lean GraphRegion.lean
do
  echo "Checking $file"
  lake env lean "$file"
done

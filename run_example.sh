#!/usr/bin/env bash
# Runs the example and checks that it reproduces the committed output.
set -euo pipefail
# RSCRIPT=/path/to/Rscript bash run_example.sh   if Rscript is not on your PATH
cd "$(dirname "$0")"
"${RSCRIPT:-Rscript}" gain_age.R --tree example/tree.nwk \
                   --marginal example/marginal_probabilities.tab \
                   --tips example/tip_states.csv \
                   --out example/out
for f in tip_ages.tsv gains.tsv summary.tsv; do
    if diff -q "example/expected/$f" "example/out/$f" > /dev/null; then echo "OK    $f"
    else echo "DIFF  $f"; diff "example/expected/$f" "example/out/$f" | head; fi
done

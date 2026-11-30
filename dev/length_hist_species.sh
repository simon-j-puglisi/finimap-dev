#!/bin/bash -l
# Finimizer lengths of all k-mer positions of a collection (Figure 3(b) of the paper, exactly):
# runs stage 1 with --length-histogram on the benchmark's genomes, checks that the .cfm equals
# the benchmark's, and compares the table with the 50,000 sampled 31-mers of pa-bench's
# colorsim run. Reads the benchmark's directories only.
#
# Settings (environment variables):
#   FM_REPO     path of this repository checkout (required under sbatch)
#   FM_BENCH    pa-bench runs directory (default ~/proj/pa-bench-runs)
#   FM_SPECIES  collection name, as in FM_BENCH (required), e.g. coli
#   FM_T        threads (default 32)   FM_SBWT_GB  SBWT memory budget in GB (default 64)
# Writes, in the current directory: <species>/lengths.tsv, <species>/stage1.* and the comparison.
set -euo pipefail
export LC_ALL=C
REPO=${FM_REPO:?set FM_REPO}
BENCH=${FM_BENCH:-$HOME/proj/pa-bench-runs}
SP=${FM_SPECIES:?set FM_SPECIES}
echo "FM_LENGTHS start species=$SP host=$(hostname) date=$(date '+%F %T') commit=$(git -C "$REPO" rev-parse --short HEAD) submodule=$(git -C "$REPO/finimizer_matrix" rev-parse --short HEAD)"
(cd "$REPO/finimizer_matrix" && cargo build -r --offline 2>&1 | tail -n 1)
mkdir -p "$SP"
FM_REFS=$BENCH/$SP/refs.list FM_OUT=$PWD/$SP FM_REF_CFM=$BENCH/$SP/index/finimap/build/idx.cfm \
  FM_HIST=$PWD/$SP/lengths.tsv bash "$REPO/dev/stage1.sh"
python3 "$REPO/dev/length_hist_compare.py" "$SP" "$PWD/$SP/lengths.tsv" "$BENCH/colorsim_$SP/colorsim.json"
echo "FM_LENGTHS_DONE $SP"

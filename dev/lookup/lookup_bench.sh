#!/bin/bash -l
# Finimizer lookup study (dev/lookup/lookup_bench.cpp) on pa-bench collections: builds Finimap
# and the harness from this checkout (into the output directory), builds the format 4 index
# from the benchmark's stage 1 output, and runs the harness on some of its query sets.
# Reads the benchmark's directories only; deletes the index at the end.
#
# Settings (environment variables):
#   FM_REPO      path of this repository checkout (required under sbatch)
#   FM_BENCH     pa-bench runs directory (default ~/proj/pa-bench-runs)
#   FM_SPECIES   collections (default "coli")
#   FM_QSETS     query sets (default "w0_sub1000 w1_ont1000_e05 w1_ill150")
#   FM_MAXQ      at most this many keys per query set (default 10000000)
#   FM_MODE      "filter" for the study of the negative side (default: the band study)
set -euo pipefail
export LC_ALL=C
REPO=${FM_REPO:?set FM_REPO}
BENCH=${FM_BENCH:-$HOME/proj/pa-bench-runs}
SPECIES=${FM_SPECIES:-coli}
QSETS=${FM_QSETS:-w0_sub1000 w1_ont1000_e05 w1_ill150}
MAXQ=${FM_MAXQ:-10000000}
MODE=${FM_MODE:-}
OUT=$PWD
JOBS=${SLURM_CPUS_PER_TASK:-4}
. "$REPO/dev/build_finimap.sh"
COMMIT=$(git -C "$REPO" rev-parse --short HEAD)
echo "FM_LOOKUP start host=$(hostname) date=$(date '+%F %T') commit=$COMMIT species='$SPECIES' qsets='$QSETS' maxq=$MAXQ mode='$MODE'"
grep -m1 'model name' /proc/cpuinfo || true
fm_load_modules

# Finimap and the harness, against one sdsl-lite build
rm -rf "$OUT/build" && mkdir -p "$OUT/build/sdsl" "$OUT/build/src"
(cd "$OUT/build/sdsl" && cmake "$REPO/sdsl-lite" -DCMAKE_BUILD_TYPE=Release -DCMAKE_POLICY_VERSION_MINIMUM=3.5 \
    -DCMAKE_CXX_FLAGS="-std=c++2a -O2 -march=native -Wno-template-body" && make -j "$JOBS") > "$OUT/build.log" 2>&1 \
    || { echo "FM_ERROR sdsl-lite build failed"; tail -n 20 "$OUT/build.log"; exit 1; }
cp -r "$REPO/Makefile" "$REPO/src" "$REPO/include" "$REPO/dev" "$OUT/build/src/"
make -C "$OUT/build/src" finimap CXX="g++ -Wno-template-body" SDSL_INCLUDE="$REPO/sdsl-lite/include/" SDSL_LIB="$OUT/build/sdsl/lib/" FINIMAP_VERSION="$COMMIT" >> "$OUT/build.log" 2>&1 \
    || { echo "FM_ERROR finimap build failed"; grep -E 'error' -A 3 "$OUT/build.log" | head -n 30; exit 1; }
(cd "$OUT/build/src" && g++ -Wno-template-body -std=c++2a -O2 -march=native -DNDEBUG -fopenmp -I include -I "$REPO/sdsl-lite/include" \
    dev/lookup/lookup_bench.cpp src/utilities.cpp src/seqio.cpp -L "$OUT/build/sdsl/lib" -lsdsl -lz -D MAX_KMER_LENGTH=250 \
    -Wno-deprecated-declarations -o lookup_bench) >> "$OUT/build.log" 2>&1 \
    || { echo "FM_ERROR harness build failed"; grep -E 'error' -A 3 "$OUT/build.log" | head -n 30; exit 1; }
FIN=$OUT/build/src/finimap
BENCHBIN=$OUT/build/src/lookup_bench
$FIN --version

for SP in $SPECIES; do
    echo "##### $SP"
    mkdir -p "$OUT/$SP"
    python3 "$REPO/dev/timeit.py" "$OUT/$SP/stage2.time.txt" \
        "$FIN" build-fmin -i "$BENCH/$SP/index/finimap/build/idx.cfm" -o "$OUT/$SP/idx" -k 31 -p 10 -x 16 --index-format 4 \
        > "$OUT/$SP/stage2.log" 2>&1 || { echo "FM_ERROR stage 2 failed"; tail -n 5 "$OUT/$SP/stage2.log"; exit 1; }
    ls -l "$OUT/$SP/idx.fmin"
    for QS in $QSETS; do
        QF=$BENCH/$SP/queries/$QS.fna
        if [ ! -e "$QF" ]; then echo "FM_SKIP no query file $QF"; continue; fi
        echo "=== $SP $QS"
        "$BENCHBIN" "$OUT/$SP/idx" "$QF" "$MAXQ" $MODE 2> "$OUT/$SP/$QS.err" | tee "$OUT/$SP/$QS.out" \
            || { echo "FM_ERROR harness failed"; tail -n 5 "$OUT/$SP/$QS.err"; }
        grep -h "finimizers:" "$OUT/$SP/$QS.err" || true
    done
    rm -f "$OUT/$SP/idx.fmin"
done
rm -rf "$OUT/build/sdsl" "$OUT/build/src/src" "$OUT/build/src/include"
echo "FM_LOOKUP_DONE"

#!/usr/bin/env bash
# Build, test and time the SmogCast serial baseline (Linux / macOS / Git-Bash / WSL).
# Usage: bash run_baseline.sh [repetitions]     (default 5)
set -e
REPS=${1:-5}
cd "$(dirname "$0")"

echo "== Compiler =="; g++ --version | head -1
g++ -O2 -std=c++17 serial.cpp -o serial
g++ -O2 stream_triad.cpp -o stream_triad

echo; echo "== Verification tests =="; ./serial --test

echo; echo "== Memory bandwidth =="; ./stream_triad | tee bandwidth.txt

rm -f timing.csv
echo; echo "== Timing: tier S, 1 member x $REPS =="
for r in $(seq 1 "$REPS"); do ./serial --config smogcast.cfg --tier S --members 1 --no-output | grep TOTAL; done
echo; echo "== Timing: tier S, 16 members x $REPS =="
for r in $(seq 1 "$REPS"); do ./serial --config smogcast.cfg --tier S --members 16 --no-output | grep TOTAL; done
echo; echo "== Timing: tier M, 1 member x $REPS =="
for r in $(seq 1 "$REPS"); do ./serial --config smogcast.cfg --tier M --members 1 --no-output | grep TOTAL; done

echo; echo "== Reference outputs (with files) =="
./serial --config smogcast.cfg --tier S --members 16 --out output_S | tee sample_output_S.txt
./serial --config smogcast.cfg --tier M --members 1  --out output_M | tee sample_output_M.txt

echo; echo "Done. Per-run timings are in timing.csv"

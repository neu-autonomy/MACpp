#!/usr/bin/env bash
# Headless replication of Table II (Intel row) of "Practical and Performant
# Enhancements for Maximization of Algebraic Connectivity" (ICRA 2026).
#   1. g2o -> "i j kappa" edge list (docker/demo/g2o_to_edges.m)
#   2. MATLAB code under GNU Octave: Naive / Exact / Backtracking / PFW-Exact
#      Frank-Wolfe, 45 iterations, keep 20 % of loop closures (as
#      test_fw_mac_linesearch_g2o.m), plus Naive with plain eigs
#   3. C++ library (cpp/) cross-check of the Naive run
#   4. PASS if Naive lambda2 is within 2 % of the paper's 3.260 and Naive has
#      both the highest lambda2 and the lowest cumulative time of the four.
# Environment: MAC_REPO (repo root), MAC_DATA (dir with input_INTEL_g2o.g2o),
# MAC_OUT (output dir; default: a new temporary directory).
set -euo pipefail

REPO="${MAC_REPO:-/opt/macpp}"
DATA="${MAC_DATA:-/opt/data}"
OUT="${MAC_OUT:-$(mktemp -d)}"
mkdir -p "$OUT"
G2O="$DATA/input_INTEL_g2o.g2o"
EDGES="$OUT/input_INTEL"
PAPER_NAIVE=3.260

echo "[demo] output dir: $OUT"
octave-cli --no-gui --quiet --eval \
  "addpath('$REPO/docker/demo'); g2o_to_edges('$G2O', '$EDGES')"

MAC_REPO="$REPO" MAC_EDGES="$EDGES" MAC_OUT="$OUT" \
  octave-cli --no-gui --quiet --eval \
  "run('$REPO/docker/demo/run_linesearch_demo.m')"

echo "[demo] C++ library cross-check (cpp/, naive step size):"
intel_mac_cpp "$EDGES" 0.2 45 > "$OUT/cpp.txt" 2>&1 || echo "[demo] C++ cross-check reported a failure"
grep '^\[cpp\]' "$OUT/cpp.txt" || cat "$OUT/cpp.txt"

python3 - "$OUT/table2_results.csv" "$PAPER_NAIVE" <<'PY'
import csv
import sys

rows = list(csv.DictReader(open(sys.argv[1])))
paper = {"Naive": (0.138, 3.260), "Exact": (1.064, 2.929),
         "Backtracking": (0.140, 2.753), "PFW-Exact": (1.006, 3.021)}
print("[demo] variant        lambda2  paper   ratio  | cum_time_s  paper_s")
for r in rows:
    lam, t = float(r["lambda2"]), float(r["cum_time_s"])
    p = paper.get(r["variant"])
    if p:
        print(f"[demo] {r['variant']:<13} {lam:7.3f} {p[1]:7.3f} {lam / p[1]:6.3f}  | {t:9.3f} {p[0]:8.3f}")
    else:
        print(f"[demo] {r['variant']:<13} {lam:7.3f}     -       -    | {t:9.3f}        -")
fw = {r["variant"]: r for r in rows if r["variant"] in paper}
if set(fw) != set(paper):
    print("[demo] RESULT: FAIL (not all four variants ran)")
    sys.exit(1)
naive = float(fw["Naive"]["lambda2"])
target = float(sys.argv[2])
c1 = abs(naive - target) / target <= 0.02
c2 = all(naive >= float(r["lambda2"]) for r in fw.values())
c3 = all(float(fw["Naive"]["cum_time_s"]) <= float(r["cum_time_s"]) for r in fw.values())
verdict = "PASS" if (c1 and c2 and c3) else "FAIL"
print(f"[demo] RESULT: {verdict} (Naive lambda2 {naive:.4f} vs paper {target:.3f}: "
      f"{'ok' if c1 else 'off'}; Naive highest lambda2: {c2}; Naive fastest: {c3})")
sys.exit(0 if verdict == "PASS" else 1)
PY

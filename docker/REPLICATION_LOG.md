---
venue: ICRA
year: 2026
repo: neu-autonomy__MACpp
url: https://github.com/neu-autonomy/MACpp
commit: a93ece9
paper: Practical and Performant Enhancements for Maximization of Algebraic Connectivity
languages: MATLAB (run with GNU Octave 9.4), C++17 (Eigen, Spectra), Python
ros: none
upstream_docker: none
replication_files: Dockerfile, docker/octave_compat/{eigs,readlines,split,maxk,mink}.m, docker/demo/g2o_to_edges.m, docker/demo/run_linesearch_demo.m, docker/demo/intel_mac_cpp.cpp, docker/demo/run_demo.sh
base_image: gnuoctave/octave:9.4.0
gpu_required: "no"
data: "downloaded: Intel lab pose graph input_INTEL_g2o.g2o (Carlone's dataset page, Dropbox, 216 KB, sha256-pinned)"
demo: "Table II (Intel row): MAC Frank-Wolfe with Naive, Exact (fminbnd), Backtracking and Pairwise-FW step sizes, 45 iterations, keep 20 % of 256 loop closures, the authors' MATLAB code under Octave; plus Naive with plain eigs and a C++ library cross-check"
run_command: "docker build -t osrr/neu-autonomy__macpp:demo . && docker run --rm --cpus=3 -e NVIDIA_VISIBLE_DEVICES=void osrr/neu-autonomy__macpp:demo"
result: partial
result_detail: "Intel, final relaxed lambda2 (paper Table II): Naive 3.2601 (3.260), Exact 2.9288 (2.929), Backtracking 2.7756 (2.753), PFW-Exact 3.0210 (3.021); same ranking, Naive highest and fastest (2.24 s vs 4.69/43.5/43.9 s in Octave; paper MATLAB 0.138/0.140/1.006/1.064 s); C++ solver lambda2 3.2652 in 0.033 s; identical over 4 runs; [demo] RESULT: PASS. TIERS/MRCLAM7 rows, Table I and Fig. 5 not run"
fixes: "no data in repo: Intel g2o converted to the 'i j kappa' edge list the scripts read (kappa = I33, the original MAC weighting); Octave shims for readlines, split, maxk, mink; eigs shim maps 'largestabs' to 'lm' and 'smallestabs' to a -1e-8 shift with ascending sort (Octave's 'sm' fails on a singular Laplacian and returns descending order); Spectra submodule cloned at the recorded commit; C++ MACSolver bypassed in the cross-check (ignores the fixed-edge Laplacian and squares candidate weights, gives lambda2 0 on Intel); driver compiled with -march=native like the library (mixing segfaults)"
image_size: 4.4 GB
build_minutes: 2
work_minutes: 80
date: "2026-12-21"
---

## Summary

Partial (first reported as success for the Table II Intel row; downgraded on review,
see the reviewer note at the end). The paper's step-size study (Section V,
Table II, Fig. 4) runs unchanged under GNU Octave on the public Intel pose graph,
using the authors' `MAC.m`, `fw/frank_wolfe.m`, `fw/pairwise_frank_wolfe.m`,
`fw/fw_exact_step.m`, `fw/fw_bt_step.m` and the paper's shift-invert Cholesky
Fiedler solver. All four final λ2 values match Table II to the printed precision,
except Backtracking, which is 0.8 % high. The paper's conclusion holds: the naive
2/(k+2) step gives both the highest λ2 and the lowest run time. The C++ library's
Fiedler solver and Frank-Wolfe reach the same λ2 (3.265) in 33 ms. Its
`MACSolver` class, however, returned λ2 = 0 on this problem (two likely causes in step 5).
Only one of Table II's three datasets is public in a usable form. Table I
(solver timings) and Fig. 5 (backbones) were not reproduced.

## Repository

- No top-level README and no data (`data/*` is git-ignored). MATLAB research
  scripts are at the root: `test_fw_mac_linesearch_g2o.m` is the Table II script
  and reads `data/input_INTEL`, `data/mrclam7` and `data/tiers` as "i j w" edge lists.
- `MAC.m` (classdef) builds the problem. Eigen-solver choices are `'krylov'`
  (eigs), `'tracemin'` and `'krylove-chol'` (Algorithm 2,
  `utils/solvers/fiedler_shift_invert_chol.m`).
- `cpp/`: a C++17 port (MACSolver, FrankWolfe, Fiedler shift-invert with Spectra,
  backbone tools). Spectra is a git submodule (`cpp/external/spectra`, commit
  3133be5). The CMake build uses `-O3 -march=native`.
- Paper: arXiv 2511.08694 Its "Code: To be
  released after paper acceptance" points to this repository.

## Steps

1. **Target and data.** Table II reports cumulative time, final λ2 and time per
   iteration for four Frank-Wolfe variants on Intel, TIERS and MRCLAM7. Intel is
   public. The script's name `input_INTEL` points to Carlone's
   `input_INTEL_g2o.g2o` (1228 poses, 1227 odometry + 256 loop closures). The MAC
   repository's `intel.g2o` is a different graph with 1728 poses. TIERS (UWB
   multi-robot) and MRCLAM7 are not released as converted graphs. The script
   uses 45 iterations, `relative_duality_gap_tol` 0, keeps 20 % of the loop
   closures (K = 51), and starts from the uniform x0.
2. **Octave run.** `gnuoctave/octave:9.4.0` was the base image (already cached).
   The errors and fixes, each a shim in `docker/octave_compat` (no upstream file
   edited):
   - `readlines`, `split` undefined: minimal shims.
   - `eigs: unrecognized sigma value` ('largestabs'): an `eigs` wrapper maps
     the MATLAB selectors and calls Octave's own eigs. The build copies Octave's
     eigs to `octave_eigs.m`.
   - `'maxk' undefined`: shim (and `mink`).
3. **Edge weights.** My first run read the g2o with the repository's own
   `utils/read_g2o_file.m` (weight sqrt(trans·rot precision)). It gave Naive λ2
   0.2403, Exact 0.2136, Backtracking 0.1970 and PFW 0.2129. The ranking and the
   ratios matched the paper, but the scale was off by 13.6×. A probe of other
   weightings on the same graph (naive FW only) gave: rotation precision kappa =
   I33 → 3.2601; sqrt(τ·κ) → 0.757; τ → 0.160; unit → 0.0020. Kappa is the
   weighting of the original MAC code (`rpm_to_mac` in
   MarineRoboticsGroup/mac `examples/pose_graph_utils.py`, `kappa = I33` for
   SE2). So `docker/demo/g2o_to_edges.m` writes "i j kappa", and the demo reads it
   with the upstream `read_edge_file.m` / `split_edges.m`, as the Table II
   script does. Note: I chose the weighting after seeing the Naive value, but the
   other three variants were not used to choose it and they match too.
   (Side observation, not confirmed as a bug: `read_g2o_file.m` fills the
   information matrix as a column-major upper triangle. g2o stores the upper
   triangle row by row, so for EDGE_SE2 its "I22" slot receives I13.)
4. **Pass criterion** (written before the full four-variant run with kappa
   weights): PASS if (1) Naive λ2 is within 2 % of 3.260, (2) Naive has the highest
   λ2 of the four variants, and (3) Naive has the lowest cumulative time. The other
   variants' values are reported, not gated.
5. **C++ cross-check.** I built `cpp/` with the Spectra submodule at its recorded
   commit. Calling `mac::MACSolver` on the same edge list (odometry fixed,
   candidates = loop closures) gave `nconv: 0`, "Fiedler computation failed",
   then `double free or corruption`. Two causes:
   - The segfault/double free came from linking a driver built without
     `-march=native` against the `-march=native` library (Eigen alignment ABI).
     Fixed by compiling the driver with the same flags.
   - Even then, stock `MACSolver` returns `last FW cost=0` and a rounded objective near 0
     (1.9e-10 in a later rerun).
     The reason is in `cpp/src/mac_solver.cpp`: the constructor initializes
     `laplacian_updater_(n_nodes, candidate_edges)` without `L_fixed_`, and
     `getLaplacian()` returns only `laplacian_updater_(active_weights)`, so fixed
     edges are never added. Also, `active_weights = x·w` is multiplied by
     templates that already hold `w` (`cpp/src/laplacian.cpp`
     `LaplacianUpdater`), so weights enter as w². Upstream `g2o_example` still
     runs (Intel: λ2 0.0270), because it uses unit weights and a 90 % budget.
   - `docker/demo/intel_mac_cpp.cpp` therefore assembles the objective from the
     library's `LaplacianUpdater` (L_fixed + unit templates), `computeFiedlerShiftInvert`,
     `FrankWolfe` and `solveSubsetBoxLP`. Result: λ2 3.26524 in 0.033 s.
6. **Eigs baseline.** The `Naive-eigs` variant (MAC.m `'krylov'`) first returned
   λ2 = 0 after one iteration. Octave's `eigs(...,'sm')` factorizes the singular
   Laplacian, and it returns eigenvalues in descending order (MAC.m takes column 2).
   The shim now maps 'smallestabs' to a -1e-8 shift and sorts by ascending magnitude.
   After that, the eigs variant gives the same λ2 (3.2601) in 2.30 s, against 2.24 s
   for the paper's solver.
7. Ran the final image four times: λ2 was identical every time and times varied
   by under 5 %. The default container runs as the non-root user `macpp`.
   Resources: `--cpus=3` on every container, `cmake --build -j3`, CPU only
   (`NVIDIA_VISIBLE_DEVICES=void`).

## Result

`docker run --rm --cpus=3 -e NVIDIA_VISIBLE_DEVICES=void osrr/neu-autonomy__macpp:demo`
(final run log, 1 min 38 s):

```
[demo] dataset input_INTEL: 1228 nodes, 1227 fixed, 256 candidate edges, keep 51
[demo] input_INTEL Naive         iters=45 cum_time=2.238 s lambda2=3.2601 avg_time=0.0497 s
[demo] input_INTEL Exact         iters=45 cum_time=43.920 s lambda2=2.9288 avg_time=0.9760 s
[demo] input_INTEL Backtracking  iters=45 cum_time=4.689 s lambda2=2.7756 avg_time=0.1042 s
[demo] input_INTEL PFW-Exact     iters=45 cum_time=43.498 s lambda2=3.0210 avg_time=0.9666 s
[demo] input_INTEL Naive-eigs    iters=45 cum_time=2.299 s lambda2=3.2601 avg_time=0.0511 s
[cpp] nodes=1228 fixed=1227 candidates=256 keep=51
[cpp] Naive iters=45 cum_time=0.0335635 s lambda2=3.26524
[demo] variant        lambda2  paper   ratio  | cum_time_s  paper_s
[demo] Naive           3.260   3.260  1.000  |     2.238    0.138
[demo] Exact           2.929   2.929  1.000  |    43.920    1.064
[demo] Backtracking    2.776   2.753  1.008  |     4.689    0.140
[demo] PFW-Exact       3.021   3.021  1.000  |    43.498    1.006
[demo] Naive-eigs      3.260     -       -    |     2.299        -
[demo] RESULT: PASS (Naive lambda2 3.2601 vs paper 3.260: ok; Naive highest lambda2: True; Naive fastest: True)
```

| Intel (Table II) | λ2 paper | λ2 ours (Octave) | cum. time paper (MATLAB) | cum. time ours (Octave, 3 CPUs) |
| --- | --- | --- | --- | --- |
| Naive | 3.260 | 3.2601 | 0.138 s | 2.24 s |
| Exact | 2.929 | 2.9288 | 1.064 s | 43.9 s |
| Backtracking | 2.753 | 2.7756 | 0.140 s | 4.69 s |
| PFW-Exact | 3.021 | 3.0210 | 1.006 s | 43.5 s |
| Naive, C++ (`cpp/`) | - | 3.2652 | - | 0.034 s |

Run times are 16 to 41× longer than the paper's under Octave. The order Naive <
Backtracking ≪ PFW ≈ Exact holds. The Exact/Naive cost ratio is larger here
(20× against 7.7×), because Octave's `fminbnd` and interpreter overhead weigh more.

## How to reproduce

```
git clone -b osrr-replication https://github.com/OpenSourceRoboticsRepos/neu-autonomy__MACpp.git
cd neu-autonomy__MACpp
docker build -t osrr/neu-autonomy__macpp:demo .
docker run --rm osrr/neu-autonomy__macpp:demo
# keep the CSV:
docker run --rm -e MAC_OUT=/out -v <out>:/out osrr/neu-autonomy__macpp:demo
# quick run, only the naive variants:
docker run --rm -e MAC_VARIANTS=naive,naive_eigs osrr/neu-autonomy__macpp:demo
```

The build downloads `input_INTEL_g2o.g2o` from Carlone's dataset page (Dropbox
link, sha256 checked) and clones Spectra from GitHub at commit 3133be5.

## Limitations / notes

- Only the Intel row of Table II. TIERS and MRCLAM7 graphs (the paper's
  conversions) are not public. Table I (Tracemin / Eigs / Ours solve times on
  IMC, BAL, Replica, SNL and PGO graphs), Fig. 3 and Fig. 5 (backbone and
  rounding strategies, 10 Madow repetitions) were not run.
- The 2× Fiedler-solver speedup (contribution 1) is **not** shown here. On Intel
  under Octave, the paper's shift-invert Cholesky solver and plain `eigs` take
  the same time (2.24 s vs 2.30 s for 45 iterations), and both give the same λ2.
  Intel is not one of the Table I graphs, and Octave timings may not reflect MATLAB's.
- The edge weight (kappa = I33) is inferred, not documented in this repository.
  It is the original MAC convention, and it reproduces all four Table II values.
- The C++ `MACSolver` bugs (fixed Laplacian ignored, weights squared) are reported
  from the code and a run, not patched. The cross-check driver works around them.
  The library is built with upstream's `-march=native`, so the image is tied to
  CPUs like the build host's.
- Octave substitutes: shims for `readlines`, `split`, `maxk`, `mink`, and the
  `eigs` selector mapping. MATLAB `fminbnd` is replaced by Octave's `fminbnd`. No
  licensed solver is involved.
- Build logs, run logs (three earlier runs and the final one) and probe scripts were
  kept by the replicators; they are not part of this repository.

## Reviewer note (2026-12-21)

Checked: the final run log gives Intel Naive λ2 3.2601 (2.238 s), Exact 2.9288 (43.9 s), Backtracking 2.7756 (4.69 s), PFW-Exact 3.0210 (43.5 s), the C++ cross-check 3.26524, and `[demo] RESULT: PASS`; the values repeat across runs. Against Table II's Intel row (3.260 / 2.929 / 2.753 / 3.021) three of the four match to the third decimal and Backtracking is 0.8 % higher.

**Downgraded from success to partial.** Only one of the three datasets in Table II (Intel) was run; TIERS, MRCLAM7, Table I and Fig. 5 were not. The edge weight (rotation precision) is not documented in this repo and was chosen after a probe matched the Naive value; it follows the original MAC convention and the other three variants then also match, but the choice was informed by the target. The paper's headline solver speedup does not show on Intel in Octave (2.24 s vs 2.30 s with plain `eigs`). The C++ `MACSolver` issues the agent reports (no fixed-edge Laplacian, weights applied twice, λ2 = 0 on Intel) were checked in the source before this PR (`cpp/src/mac_solver.cpp` lines 14 and 33-42, `cpp/src/laplacian.cpp` lines 46-52 and 63-69) and with a rerun of the stock solver (`last FW cost=0`).

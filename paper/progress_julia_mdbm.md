# Progress — Julia package

Plan: [plan.md](plan.md) §4. Updated: 2026-12-08.
Environment: Julia 1.12.6; package at v0.2.2 + unreleased vectorized evaluation on `master`.

## Phase status

| Phase | Branch | State | Tests | Benchmark |
|---|---|---|---|---|
| P0 Baseline tests and benchmark harness | `test-baseline` | done, not committed | 18 pass | baseline_v0.2.2.csv |
| P1 Type stability and options | `typestable-core` | not started | – | – |
| P2 Storage back-ends, f/c separated | `storage-backends` | not started | – | – |
| P3 Interpolation orders, constraints | `interp-orders` | not started | – | – |
| P4 Neighbour modes | `neighbour-modes` | not started | – | – |
| P5 Adaptivity v2 | `adaptive-v2` | not started | – | – |
| P6 Time prediction | `time-prediction` | not started | – | – |
| P7 In-cube simplices | `incube-simplices` | not started | – | – |
| P8 Bézier rendering | `bezier-plot` | not started | – | – |
| P9 Release | `release-1.0` | not started | – | – |

## Found in the code survey (2026-12-08) — nothing measured yet

Correctness
- `fit_hyperplane!`: the guard `length(As) <= N` on active constraints is always true, so more constraints than free dimensions can be activated (over-constrained cube). Marked `ISSUE` in the source.
- `connect` / `triangulation` assume equal-size cubes; they give wrong or missing connections after adaptive refinement.

Complexity
- `checkneighbour!`: each candidate is tested by a linear overlap scan over all checked cubes → O(N²) and serial.
- `cube_unify!` and `connectoverlap`: `overlapping_vector` over the whole pool for every cube → O(N²).
- `SortedCache`: the sorted key vector is re-merged on every batch.

Type stability / allocations
- `MDBM_Problem.contour_level_fc::Vector`, `MemF.fvec::Any`, `Axis.name` untyped.
- `isless(::NCube, ::NCube)` and `==` build temporary arrays; they are called inside every sort.
- `interpsubcubesolution!` calls `T11pinvmaker(Val(length(free_dims)))` with a runtime value, and refits shared faces for both neighbours.
- `Nf`, `Nc` are obtained by calling `f` and `constraint` at the first grid point (twice each).

Switches hidden in the source
- Neighbour mode (`if false` in `generateneighbours`), error definition and selection rule (`if true` twice in `refine!`).

Storage
- f and c are stored as one tuple, so f is evaluated even where every constraint is negative.

Missing relative to MATLAB
- Order-2 interpolation, constraint-dominant point selection, Bézier-simplex plotting, time-limit prediction.

Tests
- 47 lines; no accuracy, constraint, neighbour, adaptive or connection test.

## Measurements

See the dated entries below.

## Other branches present

`errore_based_refinement`, `subcube_interp`, `orderedset_memo`, `contour_levels`, `vectorized-eval` (local and remote), `Ncube_creation`, `Remaster_NumFOCUS` (remote). Not yet compared with `master`; to be checked in P0 for unmerged work.

## 2026-12-08 — P0 baseline (branch `test-baseline`, not committed)

Added: `paper/benchmarks/baseline.jl`, `paper/benchmarks/results/baseline_v0.2.2.csv`, testset "baseline regression" in `test/runtests.jl` (18 tests, all pass together with the existing ones).

Measured with Julia 1.12.6, 1 thread, initial grid −2:1:2 per axis, k refinements (cube size h = 2^−k), default acceptance (`normp = 20`, `ncubetolerance = 0.5`):

| Case | k | cubes | evaluations | max radius error | solve | connect |
|---|---|---|---|---|---|---|
| circle, order 1 | 4 / 6 / 8 | 172 / 700 / 2 704 | 661 / 2 581 / 10 405 | 5.1e-4 / 3.1e-5 / 1.9e-6 | 0.006 / 0.020 / 0.10 s | – / 0.02 / 0.34 s |
| circle, order 0 | 4 / 6 / 8 | 132 / 516 / 2 052 | 553 / 2 113 / 8 281 | 3.5e-2 / 1.0e-2 / 2.7e-3 | – / 0.015 / 0.08 s | |
| sphere 3D, order 1 | 3 / 4 / 5 | 1 352 / 5 720 / 23 048 | 3 787 / 16 581 / 70 823 | 4.2e-3 / 1.0e-3 / 2.5e-4 | 0.08 / 0.41 / 5.7 s | 0.30 / 2.7 / 31 s |
| curve in 3D (codim 2) | 5 | 540 | 5 813 | 2.5e-4 | 0.06 s | 0.12 s |

Findings
- Order 1: error falls by ≈ 16 per two halvings on the circle (second order in h) and by ≈ 4 per halving on the sphere; order 0: ≈ 3.3–3.8 per two halvings (first order). Sensitivity to one more refinement: factor ≈ 4 (order 1), ≈ 2 (order 0).
- Solve and connection time grow almost quadratically with the number of cubes (sphere k = 4 → 5: cubes ×4, solve ×14, connect ×12). Connection is 5× slower than the solve itself.
- Allocation ≈ 30 kB per final cube (777 MB for 23 048 cubes).
- Order 1 keeps ≈ 30 % more cubes than order 0, yet `connect` returns the same number of edges for both (520 at k = 6) — the extra cubes are not connected. To be examined in P7.
- Not conclusive: the adaptive circle run (`refinementratio = 0.5`, `abstol = 1e-4`, up to 12 steps) ended with exactly the uniform k = 6 result and took 1.8 s; that time includes first-call compilation of the adaptive path and was not re-measured. The tentacle case gave identical results for all three neighbour schedules, so it does not yet exercise the neighbour check; a harder variant is needed.

## 2026-12-08 — corrections from the manuscript cross-check against the code

- Constraint guard `length(As) <= N` in `fit_hyperplane!`: `As` has the fixed length m+k, so the guard does not depend on the cube. For m+k ≤ n every mixed constraint is pinned; for m+k > n **no** constraint is ever pinned. (The earlier note "always true" was wrong.)
- Order 1 has no sign test: a cube is kept only by ‖ξ*‖_p < 1 + tol, so order-1 cubes are not a subset of order-0 cubes.
- `connect` makes edges only across faces with a sign change. This explains the equal edge counts for order 0 and order 1: cubes accepted without a sign change get no edge.
- Parent–child error: `getscaled_local_point` scales by the full cube size, not the half size, so the stored value is twice the physical distance; the projection is orthogonal in ξ, not in x (differs for unequal cell sizes).
- A rank-deficient fit rejects the cube; it can only come back through the neighbour check.

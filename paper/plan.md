# Adaptive MDBM — master plan (article + Julia package)

Status: **draft for approval**, 2026-12-08. Nothing below is implemented yet.
Companion logs: [progress_article.md](progress_article.md), [progress_julia_mdbm.md](progress_julia_mdbm.md).

Contents: 1 Survey results · 2 Gap analysis (what is unpublished) · 3 Article plan · 4 Julia plan · 5 Workstreams · 6 Open decisions

---

## 1. Survey results

### 1.1 The 2012 paper (Bachrathy & Stépán, Per. Pol. Mech. Eng. 56(2), 81–86)

Six pages. It contains: 1D bisection with multiple roots on an initial mesh; n-cube vs n-simplex; three bracketing selections described in words only (safe, secant-based, hyperplane fit — **no formulas**); neighbour continuation at the end of the iteration; flowchart; shimmy example (D_S=4, D_C=2); efficiency number E = 1/(D_P − D_F) from box-counting dimensions; Julia-set fractal dimension; fitted rule D_P ≈ D_S − ⅔D_C. Connection/triangulation is explicitly "out of the focus".

It does **not** contain: any interpolation formula, error/convergence analysis, constraints, directional neighbour check, connection/triangulation algorithm, adaptivity, memoization details, time prediction, software description.

### 1.2 Julia package (`MDBM.jl`, v0.2.2 + unreleased vectorized evaluation)

| Area | Present state | Problems found |
|---|---|---|
| Interpolation | Order 0 (keep every sign-change cube, midpoint) and order 1 (hyperplane fit, min-norm point, p-norm filter `normp=20`, `ncubetolerance=0.5`) | Order 2 absent. Fit allocates per cube. |
| Adaptive refinement | `refine!(…; refinementratio, abstol, local_max_diff_level, global_max_diff_level)`; mixed-size cubes via integer `corner`/`size` | Error = distance of the *parent's* interpolated point from the *child's* fitted manifold. Neighbour-based error and percentile selection exist but are switched off by `if true/false`. `cube_unify!` (level balancing) scans all cubes for every cube: O(N²). |
| Neighbour check | Directional (faces with sign change); all-face variant exists | Variant hard-coded by `if false`. Duplicate test is a linear overlap scan over all checked cubes: O(N²), serial. |
| Connection | `connect` (face-neighbour edges), `triangulation` (4-cycles → 2 triangles) | Valid only for equal-size cubes. `connectoverlap` is O(N²). |
| In-cube sub-face interpolation | `interpsubcubesolution!` + `PositionTree` + `extract_paths` (cube → face → … chains) | Recomputed for every cube (shared faces not cached); builds `T11pinv` in the loop (type-unstable); only paths, no simplices; no tests. |
| Constraints | Vector-valued constraint allowed; a constraint that changes sign in a cube is added as an extra equation | The guard `length(As) <= N` is always true, so over-constrained cubes are possible (marked `ISSUE` in the code). |
| Storage | `SortedCache` = `Dict` + sorted key vector; f and c stored together as one tuple | c and f are always both evaluated, even where all constraints are negative. Sorted key vector is merged on every batch. |
| Evaluation | Threaded loop, or one batched call per stage (`vectorized=`) | Thread-safety documented. |
| Type stability | — | `contour_level_fc::Vector`, `fvec::Any`, `Axis.name` untyped, `isless(::NCube)` allocates, `Nf`/`Nc` found by calling `f` once. |
| Other | `axesextend!`, `recreate` (contour levels), periodic axes | — |
| Tests | 47 lines: constructors, one `solve!`, vectorized equality | No accuracy, constraint, neighbour, adaptive or connection tests. |
| Not present | Time prediction, fractal-dimension estimate, curved (Bézier) plotting, order-2 interpolation, constraint-dominant point selection | — |

### 1.3 MATLAB versions

Note: directories 2–4 are in `Documents\GitHub\`, not in `Documents\`.

- `MBDM\` — published p-code; byte-identical to the p-code built from `Multi-Dimensional-Bisection-Method` master (2021-03), so all of it is readable through the `.m` sources.
- `…-MultiCubeSize` — 2018 unfinished branch: `ncubesize`, refinement by **relative linear-fit residual** `Σ(T₁c − H)²/‖n‖²`. Mixed-size neighbours and connection were never finished.
- `…-master_temp_delete` — newest edits (~2022): `linfit_error` refinement (log of the fit residual), error as surface colour.

Features in MATLAB that Julia lacks:

1. **Time prediction.** `timelength_check.m`: `t_next = t_cumulative · 2^(n−m)`; the step is skipped above `timelimit` (30 s). It uses the *topological* dimension. **No fractal dimension is used anywhere in the code**; the comment says it underestimates fractal objects. The fractal-dimension-based prediction therefore has to be newly designed (§4, phase P6).
2. **Quadratic Bézier-simplex plotting** (`interpplot.m`), default in `plot_mdbm`: tangent `v_k(a) = (I − A_kᵀ(A_kA_kᵀ)⁻¹A_k)(p_a − p_k)`, control points `b_ak = ½[(p_k+½v_k(a)) + (p_a+½v_a(k))]`, surface `x(s) = Σ_a Σ_k s_a s_k b_ak` on barycentric samples. Works for any simplex dimension.
3. **Order-2 interpolation**: 4ⁿ stencil {−3,−1,1,3}ⁿ (cube + one-cube halo), full quadratic fit by pinv, 3 Newton steps with gradient averaging, pulled toward the min-norm point.
4. **Constraint-dominant point selection**: joint solution of H and C if it is inside the cube, otherwise the H-only point if it lies on the feasible side.
5. **`mdbm_variax_wrapper`** (swept domain / envelope by Jacobian-determinant equations), unpublished.
6. Higher-order connection by jittered `delaunayn` filtered on unit-L1 edges (`DTconnect_delunay_high_order.m`).
7. Examples worth porting: catastrophe surface with fold curve, degenerate functions mixing points/lines/surfaces, two-sphere constraints with box walls, `pure_continuation`, `fun_with_floor`, order-0/1/2 error-vs-iteration study.

### 1.4 Teams group "MDBM – best practice"

Channel posts read on 2026-12-08. The Files tab (2022 seminar slides, workshop recording, sample files, `Elokeszületek.docx`) could **not** be opened: Teams asked for a new sign-in. A local copy of the slides is still needed.

From the posts:
- Constraint-only problems became practical only with adaptivity: without it far too many n-cubes are split; with it the work concentrates at the boundary and the interior still gets a (coarse) mesh, which is useful for presentation. → supports §5 and §7 of the article.
- Argument-principle coupling: MDBM boundary + winding number on a coarse grid gives the number of unstable roots per region. Reported timings: classic MDBM 1.8 s, brute-force winding number 35.2 s, coupled 2.7 s, coloured regions 4.9 s (problem and machine not stated — to be re-measured before use). Files are in `examples/` (`argument_principle_with_MDBM.jl`, `Nyquiest_test_…`). → candidate appendix example; the helper itself stays software.
- Delay–Mathieu chart with multiplication-free semi-discretization as an expensive-f example (5.2 s / 14 s reported).
- A singularity-handling example exists in the MATLAB FileExchange package (made after a workshop question). → appendix A5 (poles / sign change without root).

### 1.5 Journals (Scimago SJR 2025; D1 = top 10 % of a category — confirm in MTMT)

| Journal | D1 evidence | Fit |
|---|---|---|
| **Advances in Engineering Software** (Elsevier) | #62 of 647 in Engineering (misc) = 9.6 % — D1 but borderline; not D1 in Software | Best scope: engineering algorithm + software, full length, `elsarticle` |
| Computer Physics Communications | #12 of 176 Hardware & Architecture (not fully verified) | "Computer Programs in Physics" type archives the code; needs physics framing |
| SIAM J. Sci. Comput. | #11 of 207 Computational Mathematics — safe D1 | Demands rigorous convergence/complexity analysis; higher risk |
| Nonlinear Dynamics | Q1; D1 unverified | Best audience (delay systems, chatter); method papers less typical |
| CMAME | #2 of 106 — safe D1 | Scope mismatch (FEM/IGA) |
| SoftwareX | Q2, **not D1**; 3000-word limit | Only as a short companion paper |
| ACM TOMS, Eng. with Computers, CNSNS, AMC, JCAM, Numer. Algorithms | probably not D1 | — |

**Recommendation: Advances in Engineering Software**, `elsarticle` template, with CPC as fallback. Impact factors, APCs and page limits were not verifiable (publisher pages blocked) and must be checked on the journal site before submission.

### 1.6 Related work to position against

- **Interval branch-and-prune**: IntervalRootFinding.jl (D. P. Sanders, L. Benet), SIVIA (Jaulin & Walter 1993), IBEX. Guaranteed enclosures, but the function must be evaluable in interval arithmetic and differentiable for Newton/Krawczyk contractors; targets isolated roots or set pavings.
- **Isosurface extraction**: marching cubes (Lorensen & Cline 1987), octree variants, dual contouring (Ju et al. 2002, needs Hermite data), any-dimension isosurfaces (Bhaniramka et al. 2004). Codimension 1 on sampled scalar fields.
- **Continuation**: AUTO, MatCont, DDE-BIFTOOL, BifurcationKit.jl, COCO, Henderson's Multifario, PL/simplicial continuation (Allgower & Georg; Allgower & Schmidt 1985). Need a starting point and smoothness; miss isolas.
- **Subdivision**: Dellnitz, Schütze & Sertl 2002 "Finding zeros by multilevel subdivision techniques" (closest conceptual relative), GAIO, cell mapping.
- **Homotopy continuation** (polynomial systems only).
- **Recent competitors**: Chueca-Díez & Gañán-Calvo, Numer. Algorithms 2025 (grid + Newton, all real solutions); "Global root bracketing with adaptive mesh refinement", AMC 2015 (cites MDBM — authors to verify).
- 2012 paper citations: 116 (OpenAlex), 83 (Crossref); mostly machining chatter, vehicle dynamics, delay systems.

All DOIs in the research notes came from memory and must be verified when the `.bib` is built.

Two wording cautions:
- The interval methods are not restricted to *analytic* functions; the accurate statement is "require code evaluable in interval arithmetic, and differentiability for the contractors". Iterative solvers, eigenvalue computations, noisy or measured data are outside their reach — that is the contrast to draw.
- The paper should cite and contrast IntervalRootFinding.jl factually and say nothing about where its idea came from.

---

## 2. Gap analysis: what is unpublished, and where it goes

"Main" = article body, "App." = appendix example, "Software" = package/docs only.

| # | Feature | 2012 paper | Code today | Placement |
|---|---|---|---|---|
| 1 | Scope statement (expensive f, lines/surfaces, n ≲ 5–6, black box, sign-change detector) | partly | — | **Main §1** |
| 2 | Order-0 "safe" selection | words | Julia, MATLAB | **Main §3.1** (short) |
| 3 | Hyperplane fit on [−1,1]ⁿ: closed-form pseudoinverse, min-norm point, normals | words only | Julia, MATLAB | **Main §3.2** (full derivation) |
| 4 | Acceptance region (point outside the cube, norm and limit) | "close enough" | Julia, MATLAB | **Main §3.3** + figure |
| 5 | Order-2 fit with halo stencil | no | MATLAB only | **Main §3.4** (short; conditioning argument; recommend iterated order 1) |
| 6 | Measured convergence orders 0/1/2 | no | MATLAB example | **Main §3.5** (one figure) |
| 7 | Neighbour strategies (all / facing / sign-change faces), when to run, serial bottleneck | one variant, words | Julia (1 active), MATLAB | **Main §4** |
| 8 | Equivalence to order-0 box continuation | hinted | MATLAB `pure_continuation` | **Main §4** (paragraph) + App. |
| 9 | Constraints: skip / search / pin to boundary; several constraints; over-constraint rule | no | Julia (bug), MATLAB (1 constraint) | **Main §5** |
| 10 | Constraint-only problems (stable *region*, not boundary) | no | Julia example | **Main §5** + App. |
| 11 | Classic connection: edges, 4-cycle triangles, higher simplices; artefact loops | "out of focus" | Julia, MATLAB | **Main §6.1** (short) |
| 12 | Bézier-simplex curved rendering | no | MATLAB only | **Main §6.2** (formulas + 1 figure) |
| 13 | **Adaptive refinement**: mixed-size cubes, error indicators, selection rule, level balancing | no | Julia (first version) | **Main §7 — core contribution** |
| 14 | **In-cube face-hierarchy simplices** (cube → face → … → edge point chains) | no | Julia (paths only) | **Main §8 — second core contribution** |
| 15 | Hair/spur artefacts, branching, sharp corners | no | — | **Main §8.4** |
| 16 | Storage: sorted linear vs hash vs 2ⁿ-tree; face cache; f/c separated | "linear index" sentence | Julia (hash+sorted) | **Main §9** (benchmark table) |
| 17 | Batched/vectorized evaluation, threads | no | Julia, MATLAB | **Main §9** (paragraph) |
| 18 | Time prediction from running box-counting dimension | efficiency number only | MATLAB (topological only) | **Main §9** (formula + 1 plot) |
| 19 | Range extension, stepwise continuation of iterations | no | both | Software + one sentence |
| 20 | Contour levels (`recreate`), periodic axes | no | Julia | Software + one sentence |
| 21 | Swept-domain/envelope wrapper | no | MATLAB only | Software later; **not** in this article |
| 22 | Noise, measured data, eigenvalue-based f, Mandelbrot | no | Julia examples | App. (one dense panel figure) |
| 23 | Delay stability chart (3 parameters with ω, codim 2) | shimmy only | Julia examples | **Main §1 motivation figure** + App. |

Advice on scope: items 13–14 carry the novelty; items 3–4, 7, 9 are the long-overdue description of what users have cited for a decade and should be complete but compact; item 5 should stay a half page; item 21 is a separate idea that would dilute the paper.

---

## 3. Article plan

**Working title:** *Adaptive multi-dimensional bisection method for implicitly defined manifolds of black-box functions*
**Target:** Advances in Engineering Software, `elsarticle` (review, single column for drafting). Target length: 18–20 pages + 3–4 page appendix.
**Funding line:** Hungarian Scientific Research Fund (NKFIH-AG-152125).

### 3.1 Section outline

**1 Introduction** (≈1.5 p)
- Motivating figure: stability chart of a delayed system — unknowns (p₁, p₂, ω), equations Re D = 0, Im D = 0: 3 parameters, codimension 2, a curve in 3D projected to the chart.
- State of the art by family (§1.6); one comparison table: needs derivatives? needs start point? finds isolas? codimension > 1? black box? guarantee?
- Scope, stated explicitly:
  - intended for functions that are expensive per point; for cheap functions brute force may compete, although MDBM usually still wins;
  - solution sets of dimension 1–2 (possibly 3) in n ≲ 5–6 parameters; memory limits beyond that;
  - not for isolated points in high dimension (use Newton, swarm methods) and not for high-dimensional continuation problems (curve in ℝ¹⁰⁰⁰);
  - for curves and surfaces a lost piece can always be recovered through its neighbours; for isolated points it cannot;
  - black box: iterations, eigenvalues, noisy and measured data; no derivatives;
  - a **sign-change** detector, not a root finder: jumps and poles (1/x) are detected too and can be filtered.
- Contributions list (adaptive refinement; in-cube simplicial reconstruction; full formulation of interpolation, neighbours, constraints; open-source Julia package).

**2 Problem statement and baseline algorithm** (≈1 p)
f: ℝⁿ → ℝᵐ, c: ℝⁿ → ℝᵏ, solution set {f = 0, c ≥ 0}; grid, n-cubes in integer index coordinates, local coordinate ξ ∈ [−1,1]ⁿ; the loop evaluate → select → refine → neighbour check; notation table.

**3 Bracketing and interpolation inside an n-cube** (≈3 p)
- 3.1 Order 0: necessary sign condition for every f_i; keeps tentacle-like parts, evaluates more points, insensitive to a coarse initial grid.
- 3.2 Order 1: design matrix T = [ξ⁽¹⁾ … ξ⁽ⁿ⁾, 1] over the 2ⁿ corners has orthogonal columns, TᵀT = 2ⁿI, so T⁺ = Tᵀ/2ⁿ in closed form: f̄ = mean of corner values, g_j = 2⁻ⁿ Σ_k ξ_kj f_k. With G = [g₁ … g_m]: closest point to the centre ξ* = −G(GᵀG)⁻¹f̄; physical gradient g_j/(Δx_j/2). Rank-deficiency handling.
- 3.3 Acceptance region: ‖ξ*‖_p ≤ 1 + tol; why a valid point may lie outside its cube (shallow crossing near a corner); cost: duplicated cubes along the same curve; limit choices (cube diagonal √n vs a generous limit plus later filtering). Figure with the three cases.
- 3.4 Order 2: halo stencil 4ⁿ, quadratic fit; ill-conditioning and cost in higher n; argument that a second-order point cloud gains little when the points are afterwards joined by straight segments; alternative: re-iterate the order-1 step.
- 3.5 1D illustration figure (bracket + neighbours: order 0, linear, quadratic/cubic estimates) and measured error-vs-cube-size slopes on a transcendental test problem.

**4 Neighbour continuation** (≈1.5 p)
- Three neighbourhoods: all 3ⁿ−1, the 2n facing cubes, only faces with a sign change; trade-off between lost continuations and extra evaluations.
- When to run: never / once at the end / after every refinement; the long-tentacle case where the end-only check degenerates into a serial front; why per-step checks parallelise better.
- Duplicate detection cost and its remedy (hash set / tree, §9).
- Remark: starting from one cube with sign-change-face neighbours = zeroth-order box continuation (relation to marching cubes and PL continuation).

**5 Constraints** (≈1.5 p)
- Three cube classes: all corners infeasible (skip, f not evaluated), all feasible (plain search), mixed (the constraint becomes an extra equation, pinning the end of the manifold to c = 0 — no zig-zag edge).
- Several constraints: scalar `min` (corners behave badly) vs vector of constraints (each active one is pinned); at most n − m active constraints; rule for over-constrained cubes (keep the n − m with the smallest |c̄|/‖g‖ — to be tested).
- Constraint-only problems: the feasible *region* (e.g. Re λ ≤ 0 with several islands) with a pinned boundary.

**6 Connecting cubes: classic graph approach** (≈1 p)
- Edges between face-neighbour bracketing cubes; triangles from 4-cycles; k-simplices recursively; cost.
- Artefact: accepted out-of-cube points create tiny loops along a straight line.
- 6.2 Curved rendering: quadratic Bézier simplices from points + normals.

**7 Adaptive refinement** (≈4 p) — core
- 7.1 Mixed-size cubes in integer coordinates; children inherit the parent's interpolated point.
- 7.2 Error indicators, each with a figure and its failure mode:
  - (a) parent–child: distance of the parent's point from the child's fitted manifold; fails for symmetric set-ups (grid symmetric about the origin makes the linear fit look exact);
  - (b) corner residual of the linear fit, Σ(Tc − f)²/‖g‖²; free of extra evaluations, but on the corners ξ_i² = 1, so it sees only mixed terms ξ_iξ_j and is blind to pure axis-aligned curvature;
  - (c) neighbour consistency: distance of a cube's point from the neighbours' fitted manifolds, or angle between normals; needs neighbours and a size-proportional neighbourhood;
  - (d) curvature from the halo stencil: under-determined in general.
  - Conclusion to be drawn from experiments: which combination (expected: max of (a) and (b), optionally (c)) is robust.
- 7.3 Selection rule: refine a fraction, not everything above tolerance — by count (worst 50 %), by midpoint of min–max error, or by midpoint of mean–max; show how the error histogram is squeezed and why an interrupted run still gives a balanced result.
- 7.4 Level balancing: local 2:1 rule and global maximum level difference; cost argument that refining a few large cubes adds few evaluations.
- 7.5 Neighbour check with mixed sizes.
- 7.6 Results: evaluations and time vs achieved error, uniform vs adaptive, on 3–4 test problems.

**8 Simplicial reconstruction inside the cubes** (≈3 p) — core
- 8.1 Why the neighbour graph fails for mixed sizes (a large cube with several small neighbours).
- 8.2 Face hierarchy: the same hyperplane fit on every sub-face of dimension n−1, …, m of a bracketing cube; an m-dimensional face yields a point. Normals of lower levels are confined to the face and are not used.
- 8.3 Simplices from chains cube ⊃ face ⊃ … ⊃ m-face: a d-dimensional solution (d = n − m) gives simplices with d+1 vertices; curve: cube point–face point segments; surface: cube–face–edge triangles; branching produces the extra pieces automatically.
- 8.4 Shared faces of equal-size cubes are computed once (face cache); mixed sizes: hanging faces and how they are closed under the 2:1 rule.
- 8.5 Artefacts: out-of-cube points give hair-like spurs instead of loops; filtering vs true branches; sharp corners.
- Key figure: line in a square, surface in a cube, (optionally) a tesseract schematic, showing cube-level, face-level and edge-level points and their simplices.

**9 Implementation** (≈2 p)
- Memoization of f and of c separately; storage alternatives (sorted vector, hash map, linear 2ⁿ-tree with Morton keys) with a timing table for lookup, batch insert and neighbour query.
- Batched and threaded evaluation; thread-safety requirement.
- Running box-counting dimension D̂_k = log₂(N_k/N_{k−1}) of cubes and of evaluated points; prediction t_{k+1} ≈ t_k·2^{D̂_k} and N_{k+1} ≈ N_k·2^{D̂_k}; predicted vs measured plot, including a fractal case where 2^{n−m} underestimates.
- Type-stable design, user API in ten lines.

**10 Conclusions** (≈0.5 p)

**Appendix A — examples** (3–4 dense pages)
A1 several constraints: scalar `min` vs vector, zig-zag vs pinned edge · A2 delay stability chart, two delays, stable region as a constraint-only problem with islands · A3 degenerate function with points, lines and surfaces · A4 branching / sharp corner · A5 non-smooth and fractal (Mandelbrot), noisy function, eigenvalue-based function · A6 pure box continuation · A7 code listing and package/repository metadata.

### 3.2 Figure list (all generated by Julia scripts in `paper/figures/src/`, vector PDF, axis labels with units where physical)

| Fig | Content | Section |
|---|---|---|
| 1 | Motivation: delay stability chart as a 3D curve and its projection | 1 |
| 2 | Algorithm flow on a 2D example: evaluated points, bracketing cubes, 3 iterations | 2 |
| 3 | Hyperplane fit in a square and a cube: corner values, fitted plane, ξ*, normal | 3.2 |
| 4 | Acceptance region: three crossings, one with ξ* outside the cube | 3.3 |
| 5 | 1D sketch of order 0/1/2 estimates + error-vs-size slopes | 3.5 |
| 6 | Neighbour strategies on a tentacle-shaped set; evaluations per strategy | 4 |
| 7 | Constraint classes; zig-zag vs pinned edge; over-constrained corner | 5 |
| 8 | Classic edges/triangles and the loop artefact; Bézier rendering | 6 |
| 9 | Error indicators (a)–(c) geometrically, with the symmetric failure case | 7.2 |
| 10 | Error histograms under the three selection rules | 7.3 |
| 11 | Adaptive vs uniform mesh and cost–error curves | 7.6 |
| 12 | Face hierarchy and simplices: square, cube, tesseract schematic | 8.3 |
| 13 | Mixed-size reconstruction, branching, spur artefact | 8.4–8.5 |
| 14 | Storage benchmark and time prediction | 9 |
| A1–A6 | Appendix panels | App. |

### 3.3 Directory layout (to be created after approval)

```
paper/
  plan.md  progress_article.md  progress_julia_mdbm.md
  manuscript/   main.tex  sections/*.tex  references.bib  elsarticle files
  figures/      src/figNN_*.jl   out/*.pdf   Project.toml (pinned to the package branch)
  benchmarks/   *.jl  results/*.csv
  notes/        related_work.md  journal.md  matlab_inventory.md
```

Every number and figure in the manuscript is produced by a script in `figures/src` or `benchmarks`; no hand-edited figures.

---

## 4. Julia plan

Rules for all phases: one branch per phase off `master`; unit tests written with the feature; `@inferred`/JET checks on the hot paths; a benchmark script whose CSV goes to `paper/benchmarks/results`; the existing user interface (`MDBM_Problem`, `Axis`, `solve!`, `getinterpolatedsolution`, `connect`, …) keeps working, new behaviour comes through keywords with the present behaviour as default.

Test-problem set used throughout: circle / sphere / n-sphere∩planes (known exact error), transcendental curve, tentacle (‖x‖_{1/3} = 1), two-sphere constraints, degenerate mixed set, branching (x·y = 0 type, lemniscate), sharp corner (|x| − y), Mandelbrot, delay characteristic equation (expensive f).

| Phase | Branch | Content | Done when |
|---|---|---|---|
| **P0** Baseline | `test-baseline` | Regression tests for the present behaviour on the test set (point counts, max error vs exact, connection counts); benchmark harness; record baseline timings and allocations | CI green; baseline CSV stored |
| **P1** Type stability and API | `typestable-core` | Typed `contour_level_fc`, `fvec`, `Axis.name`; allocation-free `isless`/`hash` of `NCube`; `Nf`, `Nc` from `Base.return_types` when concrete, else one evaluation, else user keywords; options struct instead of long keyword lists; neighbour mode and error indicator selectable by keyword instead of `if true/false` | `@inferred solve!` passes; no regression in P0 |
| **P2** Storage | `storage-backends` | Abstract cache interface with three back-ends: sorted vector, `Dict`, linear 2ⁿ-tree (Morton key + level); **separate caches for f and c**, f skipped where all constraints are negative; hashed cube set for O(1) duplicate and neighbour queries | Same results from all three; timing table for lookup / batch insert / neighbour query at 10⁴–10⁷ points |
| **P3** Interpolation | `interp-orders` | Allocation-free order 1; acceptance limit options; order 2 with halo stencil (port from MATLAB) and iterated order 1; constraint-dominant point selection; over-constraint rule; fix the always-true guard | Measured slopes for orders 0/1/2; constraint tests (pinned edge within tolerance) |
| **P4** Neighbours | `neighbour-modes` | Modes `:all`, `:facing`, `:signchange`; schedule never / end / every step; hashed visited set; batch-parallel front; mixed-size neighbours | Tentacle test recovers the full set in every mode; evaluation counts and times recorded |
| **P5** Adaptivity | `adaptive-v2` | Indicators (a) parent–child, (b) corner residual, (c) neighbour consistency, and combinations; selection rules (count fraction, min–max midpoint, mean–max midpoint); 2:1 local and global level limits without O(N²) scans; error histogram output | Symmetric failure case caught by the chosen default; cost–error curves vs uniform refinement |
| **P6** Diagnostics | `time-prediction` | Per-step log (cubes, new points, seconds); running D̂ for cubes and points; predicted time and point count of the next step; optional time/evaluation limit that stops before a step | Prediction error reported for smooth and fractal cases |
| **P7** Reconstruction | `incube-simplices` | Face-hierarchy interpolation with a face cache keyed by (corner, size, fixed-dimension mask); chains → simplices of any dimension as index lists into one vertex array; mixed-size closure under 2:1; spur filter; classic `connect`/`triangulation` kept and made O(N) with the hash set | Watertightness test on sphere (Euler characteristic 2) for uniform and adaptive meshes; branching and corner cases plotted; time vs classic connection |
| **P8** Rendering | `bezier-plot` | Port of the Bézier-simplex subdivision; plotting recipes (Makie extension) for points, simplices, cubes coloured by level/error | Figure 8 reproduced |
| **P9** Release | `release-1.0` | README and Documenter guide rewritten around the new workflow, examples cleaned (`temp_*` removed or moved), changelog, version and name per decision D3/D4 | Docs build; tagged release |

Order: P0 → P1 → P2 → (P3 ∥ P4) → P5 → P7 → P6, P8 → P9. P3 and P4 touch different functions but the same file, so they run one after the other unless the source is first split into files in P1.

Things to test that may change the plan (reported in `progress_julia_mdbm.md` as they are measured):
- whether the 2ⁿ-tree beats the hash map on neighbour queries enough to justify it;
- whether the face cache pays off in 3D/4D or the bookkeeping costs more than the refit;
- which error indicator is robust; whether (c) is worth its neighbour queries;
- whether per-step neighbour checks are faster than end-only on tentacle problems when threaded.

Numerical reporting convention: every result states the initial grid, number of refinements (cube size h = Δx/2^k), the acceptance tolerance, and the sensitivity of the reported quantity to one more refinement.

---

## 5. Workstreams after approval

Code-writing work on the package is sequential (one branch at a time on the same files). In parallel with it:

| Stream | Does | Starts |
|---|---|---|
| W1 Package | Phases P0–P9 in order | first |
| W2 Manuscript skeleton | `elsarticle` project, all section headers of §3.1, notation table, verified `references.bib` (DOIs checked), intro and §2–§3 text with the closed-form derivation | with P0 |
| W3 Figures (method) | Figs 2–5, 7, 12 — depend only on present functionality | after P0 |
| W4 Figures (results) | Figs 6, 9–11, 13, 14, appendix panels | after the matching phase |
| W5 MATLAB update | deferred, as requested | later |

Sections 7–9 of the manuscript are written only after the corresponding measurements exist; no results text is drafted ahead of the data.

---

## 6. Open decisions

| # | Decision | Recommendation |
|---|---|---|
| D1 | Target journal | Advances in Engineering Software; confirm its D1 status in MTMT first |
| D2 | Authors and affiliations (single author, or with G. Stépán / others) | needs input |
| D3 | Version number: the request says v1.0.1, the package is at 0.2.2 | release the vectorized evaluation now as 0.3.0; tag 1.0.0 when P9 is done |
| D4 | Package name | Rename to `MultiDimensionalBisection.jl` at 1.0 (name is free; the registry discourages acronyms and names under 5 characters). Rename the GitHub repository rather than starting a new one, so history, stars and old links survive (GitHub redirects); the registry entry is new (new UUID). Keep `MDBM` 0.3.x registered and frozen with a pointer in its README. Cost: existing users must change `using MDBM`. |
| D5 | Teams material | needs the right account, a link, or the file |
| D6 | Appendix length vs AES practice | keep 3–4 pages; move overflow to the documentation and cite it |
| D7 | Order-2 interpolation: port to Julia or describe only | port (P3), since the convergence figure needs it |

---

## 7. Decisions of 2026-12-08 (these supersede the text above where they differ)

**Settled**
- Journal: Advances in Engineering Software. Single author: Daniel Bachrathy (BME, Department of Applied Mechanics).
- New package with a new name and a free hand on the user interface; the repository is renamed at 1.0. `MDBM` 0.2.x stays as it is on `master`.
- Interval-method contrast in §1: needs interval-evaluable, differentiable code **and cannot handle noisy or uncertain function values**.
- The `if true/false` switches become proper options.

**Name.** `MultiDimensionalBisectionMethod` (31 characters) is not too long for the registry — names of that length exist — and it spells out MDBM exactly. `MultiDimensionalBisection` is shorter and loses nothing a user searches for. Either way the short hand survives as `import … as MDBM` and in the type names (`MDBMProblem`, …). Working name in the code until registration: `MultiDimensionalBisection`; the final choice is only needed at P9.

**Development layout.** Long-lived branch `v1` off `master`; the source is split into files (grid, cache, cubes, interpolation, neighbours, refinement, reconstruction, diagnostics); each phase is a branch off `v1`. P0 fixes reference results of the present code so that the rewrite can be checked against them.

**Changes to the Julia plan**

| Topic | Decision / design to test |
|---|---|
| `Axis` name | Clashes with Makie's `Axis`. New name `GridAxis`; most users never type it: `MDBMProblem(f, (:x => -5:5, :y => 0:0.5:3))`. |
| Refined axis values | Not stored. A tick is identified by integers and its value is computed from the initial ticks by linear interpolation. Cubes and cache keys use integer coordinates on a fixed virtual grid (initial cell index × 2^Lmax), so a refinement no longer renumbers every cube and hashing uses integers instead of float tuples. To measure: CPU cost of computing coordinates on demand vs the memory saved (2D, 10×10 grid, 15 refinements ≈ 3·10⁵ ticks per axis stored today). |
| f and c caches | Stored separately. f is **not** skipped merely because c < 0 at a point: such a corner is still needed when its cube is mixed. Each stage builds the list of points that are certainly needed (c at all corners; f at the corners of every cube that is not entirely infeasible) and evaluates it as one batch. A later request for a point that is still missing is queued and the queue is evaluated as a batch — threaded or through the user's vectorized function — never one by one. |
| Connection | Uniform cubes: both the neighbour-graph lines and the in-cube lines are offered. Adaptive cubes: in-cube reconstruction is the reference; the neighbour graph over all touching cubes of different levels is implemented as an experiment. |
| Verbosity | Levels 0–3 (silent / summary per solve / per step / per neighbour sweep), through one logging path. |
| Plotting | Recipes equivalent to MATLAB `plot_mdbm.m` and `plotthecomputedpoints.m`: `RecipesBase` for Plots.jl and a Makie package extension (GLMakie interactive). Replaces P8's "Makie only". |
| Live plotting | New last phase **P10**: observer callback after every step (or every neighbour sweep at a higher plot-verbosity), optionally a separate task that redraws at a fixed frame rate during long runs. Done after everything else. |

**Experiments added to P7 (outcome decides the text of §8)**
- E1 Continuity across a coarse–fine face: the coarse cube's face point and the fine cubes' face points differ. Measure the gap vs cube size; compare (i) leaving the gap, (ii) coarse side adopting the fine face points, (iii) enforcing the 2:1 rule and splitting the coarse face.
- E2 Two neighbouring cubes that both accept a point near their common corner: merge the points (tolerance in ξ), connect them by a short segment, or keep both. Measure the effect on line length, loop/spur count and triangle quality.
- E3 Neighbour-graph connection across levels ("all touching neighbours"): count wrong and missing segments against the in-cube reconstruction on the circle, branching and corner test problems.

---

## 8. Revision of the program flow (requested 2026-12-08)

Naming: the main verbs stay — `MDBM_Problem`, `solve!`, `interpolate!`, `refine!`, `checkneighbour!`, `connect`, `triangulation`, `getinterpolatedsolution`, `getevaluatedpoints`, `axesextend!`. Internal and special-purpose functions are renamed where the name hides the meaning (`interpsubcubesolution!` → `interpolate_faces!`, `extract_paths` → `simplices(problem, dim)`). Structs are redefined only where listed below.

### 8.1 Present flow and where it is not optimal

```
interpolate!(all initial cubes)
repeat:  select cubes by error → doubling! (renumbers every cube, doubles every axis)
         → split → sort + merge → [cube_unify!] → collect corners → sort/unique
         → batch evaluate f and c → hyperplane fit of every cube → distance filter
checkneighbour!: generate → overlap scan against all checked cubes → interpolate → append → sort
```

Baseline measurements (1 thread, `paper/benchmarks/results/baseline_v0.2.2.csv`; f costs a few ns, so the times are pure overhead):

| Case | cubes | evaluations | solve | connect | overhead per evaluation |
|---|---|---|---|---|---|
| circle 2D, 8 refinements | 2 704 | 10 405 | 0.10 s, 75 MB | 0.34 s | ≈ 10 µs |
| sphere 3D, 4 refinements | 5 720 | 16 581 | 0.41 s, 180 MB | 2.7 s | ≈ 25 µs |
| sphere 3D, 5 refinements | 23 048 | 70 823 | 5.7 s, 777 MB | 31 s | ≈ 80 µs |

Sensitivity: 4× more cubes cost 14× more solve time and 12× more connection time, i.e. both grow almost quadratically; the per-evaluation overhead is therefore not a constant of the method but of the present bookkeeping.

| # | Weak point | Consequence | Revision |
|---|---|---|---|
| 1 | A cube is a struct holding three `MVector`s, an `MMatrix` and a `PositionTree` (heap objects) | ≈ 30 kB allocated per cube over a run; GC time | Cube = immutable bits type (integer corner tuple + level). Results (point, gradient, error, parent point) in parallel arrays. |
| 2 | `doubling!` renumbers all cubes and grows all axes at every step | O(N) work unrelated to the refined cubes; refined axis values stored | Fixed virtual integer grid (plan §7); children are computed arithmetically; nothing is renumbered. |
| 3 | The cube list is kept sorted; membership and neighbour tests are scans or binary searches | O(N²) neighbour check, level balancing and connection | Hash set of cubes keyed by (corner, level); neighbours by key arithmetic; sorting only once for deterministic output. |
| 4 | Refinement and neighbour check are two separate code paths that both end in "evaluate corners and fit" | duplicated logic; the neighbour path is serial | One stage function fed by two candidate generators (children of selected cubes; unvisited neighbours across sign-change faces). A whole neighbour front is one batch. |
| 5 | f and c evaluated together at every point | f computed at corners of entirely infeasible cubes | Two-pass stage: batch c → drop infeasible cubes → batch f (plan §7). |
| 6 | Hyperplane fit is done for every candidate, with allocations | wasted work for cubes far from the solution | Cheap sign pre-classification first; fit only cubes that can be accepted under the chosen rule (rule is an option: sign change required / fit distance only, as today). |
| 7 | All 2ⁿ children of a bracketing cube are evaluated (3ⁿ − 2ⁿ new points) although only about 2^(n−m) of them bracket | avoidable evaluations when m ≥ 1, largest gain for curves in 3D–4D | **Predictive refinement (experiment):** use the parent's linear fit to predict the bracketing children, evaluate only their corners, and let the sign-change-face neighbour stage pick up mispredictions. To be measured: evaluations saved vs parts lost before the neighbour stage. |
| 8 | Order 1 with `ncubetolerance = 0.5` keeps about 30 % more cubes than the sign test (2 704 vs 2 052 on the circle) and so 25 % more evaluations (10 405 vs 8 281) | robustness is paid in evaluations | Keep the generous limit as default for expensive, tentacle-prone problems; expose it and report the cube surplus in the step log. |
| 9 | Reconstruction mixes evaluation, fitting and tree building per cube | faces refitted for both neighbours | Reconstruction is a post-processing pass over the caches with a face cache; it never triggers new evaluations. |

Revised flow:

```
stage(candidates):  required c-points → batch c → drop infeasible
                    required f-points → batch f → sign classify → fit → accept → error indicator
solve!:  stage(initial cubes)
         repeat: select (error rule) → children [predicted subset] → stage → [neighbour front → stage]* 
         final neighbour fronts → stage until empty
post:    reconstruct (faces → simplices) | connect/triangulation | Bézier | plots
log:     per step: cubes, new points, seconds, D̂, predicted next step
```

### 8.2 Overhead tiers for cheap functions

Brute force on the final grid costs N_grid·t_f; MDBM costs N_eval·t_f + T_overhead. MDBM wins when t_f > t* = T_overhead / (N_grid − N_eval). With today's code t* ≈ 0.1 µs for the 2D circle (N_grid ≈ 1.05·10⁶) and ≈ 2.7 µs for the 3D sphere at 5 refinements (N_grid ≈ 2.1·10⁶); the revision above should lower both. These figures are for one thread and trivial f, and they scale with the O(N²) terms, so they are case-specific.

One parameter spans the range between brute force and pure bisection: the **dense start level** k₀. Levels 0…k₀ are evaluated on the full grid in a dense array (threaded, no cube objects, no hashing); bisection continues from the bracketing cells of level k₀. k₀ = final level is brute force with zero cube overhead; k₀ = 0 is today's method. A finer dense start also lowers the chance of missing a component.

| Strategy | Memoization | Dense start | Neighbour stage | Adaptivity | Intended t_f |
|---|---|---|---|---|---|
| `:minimal_evaluations` | hash cache | none | every step, sign-change faces | on | ≳ 1 ms |
| `:balanced` | hash cache | 1–2 levels | at the end | optional | µs – ms |
| `:low_overhead` | none (corners re-evaluated per cube) or dense block | several levels | at the end | off | < 1 µs |
| `:bruteforce` | dense array | all levels | none | off | ns |
| `:auto` (default) | chosen from the median t_f measured on the initial grid batch, the measured per-cube overhead, and the running D̂ (cost model minimised over k₀) | | | | |

The thresholds in the last column are placeholders until the per-cube overhead of the rewritten core is measured (P2); `:auto` must print what it chose and why at verbosity ≥ 1.

### 8.3 Consequences for the phases

- P1 becomes the core rewrite on branch `v1` (data model rows 1–4, 6), not only a type-stability pass.
- P2 keeps the storage comparison and adds the dense-block cache.
- New P5b: predictive refinement (row 7).
- New P6b: strategies and `:auto` (needs the P6 step log and cost model).
- Acceptance for the rewrite: same solution sets as the baseline tests within tolerance, per-evaluation overhead reported for the three baseline cases, and linear growth of solve and connection time with the number of cubes.

---

## 9. Decisions of 2026-12-08, second round

- Package name: **`MultiDimensionalBisectionMethod`**, used as `import MultiDimensionalBisectionMethod as MDBM`. `Axis` → `GridAxis`.
- Work started on branch `v1` (core rewrite per §8). Local commits only; nothing is pushed.
- `mdbm_variax_wrapper` (swept domain / envelope): to be ported to Julia after the core phases, as new phase **P11**; it belongs to a **separate publication** and is not mentioned in this article beyond, at most, an outlook sentence.
- Examples: most MATLAB examples are ported to Julia into `examples/` (phase **P12**, after P7); every example in the article is produced by Julia. Only the few most interesting ones go into the paper.
- Singularities: the article gets a short paragraph in §1/§3.1 and one appendix panel (A5) — a sign change without a root (pole, jump) is detected like a root; ways to filter it (order-1 acceptance with a gradient-magnitude limit, |f| at the interpolated point, or a constraint on the denominator). The MATLAB FileExchange singularity example is the reference to port.
- Presentation `Bachrathy_MDBM_eng.pptx` read (text only; the slides are mostly figures). Usable for the article: motivation by semi-discretization and multi-frequency stability charts (Fig. 1); time and memory vs iteration for N_p = 2…5 and D_F = 1, 2 (pattern for Fig. 14); convergence of midpoint / secant / iterated parabolic interpolation (Fig. 5); Bézier vs straight rendering (Fig. 8); directional vs full neighbour search (Fig. 6); case studies — two-cutter turning with process damping, wheel shimmy, stability loss in FEM adhesion (Hensel, McMeeking, Kossa 2019), hardware-in-the-loop cutting test, robot workspace — as candidates for the appendix and for the application sentence in §1.
- Phase list after P10 (live plotting): P11 swept-domain wrapper, P12 example port.

# Progress — article

Plan: [plan.md](plan.md) §3. Updated: 2026-12-08.

## Status

| Item | State | Note |
|---|---|---|
| 2012 paper read and compared with the code | done | plan §1.1, §2 |
| Journal shortlist | done, D1 status to confirm in MTMT | plan §1.5 |
| Related-work list | done, DOIs unverified | plan §1.6 |
| Teams "MDBM – best practice" material | posts read; Files tab blocked (Teams asked for a new sign-in) | plan §1.4 |
| `manuscript/` skeleton and bibliography | in progress (background agent) | |
| Outline and section headers | drafted in plan §3.1 | awaiting approval |
| Figure list | drafted in plan §3.2 | awaiting approval |
| `manuscript/` LaTeX project | not started | after approval |
| `references.bib` | not started | |
| Sections 1–6 text | not started | |
| Sections 7–9 text | not started | needs measurements from P5–P7 |
| Figures | 0 / 14 + appendix | |

## Findings log

**2026-12-08**
- The 2012 paper gives no formula for any interpolation, no constraints, no connection algorithm, no adaptivity. Everything in plan §2 rows 3–18 is unpublished.
- The closed-form pseudoinverse on [−1,1]ⁿ (TᵀT = 2ⁿI) is implemented in `T11pinvmaker` but never written down anywhere; it is the natural centrepiece of §3.2.
- The corner residual of the linear fit cannot see pure axis-aligned curvature (ξ_i² = 1 on every corner); the parent–child indicator fails in symmetric set-ups. The two are complementary — to be confirmed numerically before it is claimed.
- MATLAB time prediction uses 2^(n−m) only. The fractal-dimension-based prediction described for the article does not exist in any code yet.
- Interval methods: the accurate contrast is "needs interval-evaluable, differentiable code", not "analytic functions only".
- Citations of the 2012 paper: 116 (OpenAlex), 83 (Crossref). Google Scholar count not retrieved.
- A 2025 Numerical Algorithms paper (Chueca-Díez & Gañán-Calvo) and a 2015 AMC paper on adaptive root bracketing are the closest recent competitors and must be discussed.

## Unverified items to check before they enter the manuscript

- D1 status of the chosen journal (MTMT).
- All DOIs and the authors of the 2015 AMC paper.
- Impact factors, APC, page limits of the chosen journal.

**2026-12-08 — manuscript skeleton**
- `manuscript/` builds with `latexmk -pdf main.tex` (45 pages in double-spaced review layout, 20 figure placeholders). Drafted: abstract, §1–§2, §3.1–3.4, §4, §5, §6. Skeleton with fixed formulas only: §3.5, §7–§10, appendix. 25 `TODO(measure)` markers.
- `references.bib`: 26 entries checked against Crossref; caveats in `notes/unverified_references.md` (co-authors of Dellnitz 2002 to confirm on the PDF; two software entries without DOI).
- The 2015 AMC paper is M. A. Razbani, Appl. Math. Comput. 268 (2015) 628–635; it is univariate and cites the 2012 MDBM paper.
- Notation: refinement step index is r (k is the number of constraints); Bézier vertices indexed a, b.
- Added by the drafting agent, to be checked by the author: closed-form bound for the acceptance tolerance in §3.3 (m = 1: a cut cube has ‖ξ*‖₂ ≤ √n and ‖ξ*‖∞ ≤ (1+√n)/2); the order-2 stencil {−3,−1,1,3}ⁿ has orthogonal columns, so the "ill-conditioned" argument planned for §3.4 was not written and is marked `TODO(check)`.
- Address written as "Műegyetem rkp. 3" (the 2012 paper used rkp. 5) — to confirm. E-mail left as TODO.

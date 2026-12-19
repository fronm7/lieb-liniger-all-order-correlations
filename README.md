# Local correlations in the repulsive Lieb–Liniger gas

[中文](README.zh.md) · [Main paper](papers/identity/identity.pdf) · [Companion paper](papers/high-order/high-order.pdf)

**Research draft · v0.1.0 · 19 December 2026**  
**Credit owner: 6.3Astra**

This repository contains two linked research notes on local k-body correlations in the one-dimensional repulsive Lieb–Liniger gas. The first develops an all-order algebraic identity between two established formulas. The second investigates physical consequences and large-order limits.

The manuscripts are research drafts and have not been peer reviewed. Please read the scope and limitations before citing new claims.

## Research question

For density n, repulsive coupling c > 0, and γ = c/n, define gₖ = ⟨(Ψ†)ᵏΨᵏ⟩/nᵏ. These local correlations quantify k-particle coincidence and enter short-interval counting and local-loss observables.

A 2026 review of the Lieb–Liniger model identifies the algebraic relation between Pozsgay's XXZ-scaling formula and the nonrelativistic sinh-Gordon recursion of Bastianello and Piroli as an open problem. The first note addresses that question. A literature and citation search through 19 December 2026 found no later general solution. This search is evidence about scope, not proof of priority.

## Layer I — proof of an algebraic identity

For a filling 0 ≤ f ≤ 1, let dμ(p) = f(p)dp/(2π), Φ(p,q) = 2c/[c²+(p−q)²], and Γ(p,q) = 2(p−q)/[c²+(p−q)²]. Set Kθ = cos(θ)Φ + sin(θ)Γ and u = 2[1−cos(θ)]/c. The first manuscript derives a common generating function

$$
\mathcal G(u)=\frac{\det(I-K_\theta)}{\det(I-\Phi)}
=\sum_{k\ge 0}\frac{n^k g_k}{(k!)^2}u^k,\qquad g_0=1.
$$

The proof proceeds through a finite column-replacement determinant, Cauchy–Vandermonde algebra, residue induction, and a Fredholm limit. Differentiating the twisted determinant leaves a rank-one term that generates the Bastianello–Piroli recursion. The theorem allows nonsymmetric fillings. Moment and limiting conditions are stated in the paper.

- [Main note PDF](papers/identity/identity.pdf)
- [LaTeX source](papers/identity/)

## Layer II — physical consequences and extensions

Sections 1–3 complete the identity proof. From Section 4 onward, the spectral decomposition yields a bound for a single filling

$$
g_k\le k!\left(\frac{g_2}{2}\right)^{k-1},\qquad k\ge 2.
$$

The companion takes the thermodynamic limit before increasing $k$. At fixed density and coupling, $-\log g_k$ grows as $k^2$ in the ground state and as $k^{5/3}$ at fixed positive temperature. The two papers also examine the following topics.

- a positive spectral product and inequalities among the contacts
- fixed-density low-temperature response, including the T² curvature term
- weak-coupling behavior at each fixed order
- ground-state and thermal large-order asymptotics
- crossover regimes where temperature scales with order k
- algebraic rapidity tails and local correlations after an interaction quench

The companion manuscript also states a uniform joint-limit result for the strong-coupling condensate quench. Its proof and the more delicate high-order fluctuation arguments deserve independent expert scrutiny.

- [High-order note PDF](papers/high-order/high-order.pdf)
- [LaTeX source](papers/high-order/)

## Evidence and limits

Exact rational-arithmetic checks compare finite-dimensional determinant, integral, and recursion formulas. Separate marked-insertion checks test the loss formulas. A high-precision implementation of the published recursion provides an independent numerical reference for selected states. Included CSV files record mesh, precision, and finite-size comparisons.

These computations detect implementation and normalization errors. They do not establish the continuum or asymptotic theorems. The mathematical claims are presented as draft results, with no independent peer review. Priority is not guaranteed by a finite literature search.

## Reproduce

Use Python 3.13 with the pinned packages in requirements.txt.

    python -m pip install -r requirements.txt
    python -B scripts/check_exact.py
    python -B scripts/check_insertions.py
    python -B scripts/reference_mp.py

Longer numerical checks are in scripts/validate_fixed.py, scripts/ground_large.py, scripts/validate_large.py, and scripts/check_quench.py. They may take substantially longer and regenerate files under data/.

Build the papers with a LaTeX installation that includes lmodern, amsmath, amsthm, mathtools, microtype, hyperref, and cleveref.

## Literature

The open-problem motivation and input formulas are documented in [LITERATURE.md](LITERATURE.md). A machine-readable citation record is in [CITATION.cff](CITATION.cff).

## Credit and licenses

The project credit owner is **6.3Astra**. Research drafting and computational development were AI-assisted. The claims remain the responsibility of the project owner and require independent scientific review.

Code is licensed under MIT. Manuscripts and derived result tables are licensed under CC BY 4.0. See [LICENSE](LICENSE) and [LICENSE-PAPERS.md](LICENSE-PAPERS.md).

In each manuscript directory, run twice with `pdflatex main.tex`.

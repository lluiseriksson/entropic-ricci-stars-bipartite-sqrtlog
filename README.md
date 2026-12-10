# The Square-Root-Logarithmic Universality Class of Entropic Ricci Curvature: Weighted Stars, Complete Bipartite Graphs, and the Exact Aspect-Ratio Negativity Collapse

[![CI](https://github.com/lluiseriksson/entropic-ricci-stars-bipartite-sqrtlog/actions/workflows/ci.yml/badge.svg)](https://github.com/lluiseriksson/entropic-ricci-stars-bipartite-sqrtlog/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

Companion verification repository (Lean 4.36.0 `Init`-only formal kernel, AST-audited zero-float 160-digit `mpmath.iv` certifier, `pytest` matrix test suite, vector figures, and LaTeX manuscript) for **YM-260**.

## Summary of Main Results

1. **Theorem 1.1 (Bipartite Bochner Identity, Doubly-Stochastic Flow Dual, and Universal Concavity Bound):** Exact diagonal-plus-rank-one Bochner identity for $(K_{m,n}, \pi_L, \pi_R)$, exact Fenchel–Rockafellar doubly-stochastic flow dual, exact star Schur criterion ($m=1$), and a 5-line universal concavity proof giving $\kappa_\theta(K_{m,n}, \pi_L, \pi_R) \ge \frac{1}{2}\min(\pi_{L,\min}, \pi_{R,\min}) > 0$ (and $\ge 0$ on continuous bipartite probability spaces) for any symmetric differentiable concave 1-homogeneous mean $\theta$.
2. **Theorem 1.2 (Weighted Stars and the $(\sqrt{n\log n})^{-1}$ Universality Class):** Universal non-asymptotic bounds $\frac{1}{2} + \frac{1}{3}\delta_{\mathrm{diag}}(p_{\min}) \le \kappa_{\mathrm{EM}}(K_{1,n}, p) \le \frac{1}{2} + \delta_{\mathrm{diag}}(p_{\min}) + p_{\min}$, sharp adaptive-line asymptotic pinching, and the exact two-term expansion
   $$\kappa_{\mathrm{EM}}(K_{1,n}, p) = \frac{1}{2} + \sqrt{\frac{2p_{\min}}{\log(1/p_{\min})}}\left(1 - \frac{\log(\frac{1}{2}\log(1/p_{\min})) + 2}{2\log(1/p_{\min})} + O\!\left(\frac{\log^2\log(1/p_{\min})}{\log^2(1/p_{\min})}\right)\right).$$
3. **Theorem 1.3 (Complete Bipartite Random Walks):** Markov lumping upper bound, exact $m = 5$ variational crossover on $K_{m,m}$ between double-spike ($\frac{1}{2}+\frac{1+o(1)}{2\log m}$) and star-lumping ($\frac{1}{2}+\frac{\sqrt{2}+o(1)}{\sqrt{m\log m}}$) test families (with exact Schur-lemma elimination of orthogonal subspaces $S_{\perp,L}, S_{\perp,R}$), and exact Bakry–Émery collapse $\kappa_{\mathrm{BE}}(K_{m,n}, Q_{\mathrm{RW}}) = \min(1, 2/\max(m,n))$.
4. **Theorem 1.4 (Aspect-Ratio Negativity Collapse of Unit-Weight $K_{m,n}$):** Exact finite-$(m,n)$ upper bound, unique transcendental critical aspect ratio $\gamma_c = 3.888281594292\ldots < 4$ (certified in one line by $\gamma_2 = \frac{1/2 + \log 2}{1 - \log 2} = 3.888337\ldots < 4$), and six explicit rational pure-$\log 2$ negativity polynomials proving strictly negative curvature for $K_{1,6..9}$, $K_{2,10}$, and $K_{49,196}$.
5. **Theorem 1.5 (Exact Curvature & Exact Phase Transition of Generalized Degree-Ratio Stars $S_{\gamma,p}$):** Exact global lower bound $\kappa_{\mathrm{EM}}(S_{\gamma,p}) > \Phi_{\mathrm{unit}}(\gamma) \ge 0$ for all $\gamma \in (0, \gamma_c]$ and all finite $p$, proving $\lim_{p_{\min}\to 0^+}\kappa_{\mathrm{EM}}(S_{\gamma,p}) = \Phi_{\mathrm{unit}}(\gamma)$, establishing $\gamma_c = 3.888281594292\ldots$ as the exact positivity-to-negativity phase-transition threshold, and classifying the sign of unit-weight stars as strictly positive for $n \in \{1,2,3,4\}$ and strictly negative for all $n \ge 6$.

## Repository Structure

- `lean/Core.lean` & `lean/AuditAxioms.lean`: Standalone `Init`-only Lean 4.36.0 kernel (30 audited theorems, `-DwarningAsError=true`, `0 sorry`, `0 Classical.choice`, zero Mathlib).
- `src/certify_star_bipartite_curvature.py`: AST-audited zero-float 160-digit `mpmath.iv` certifier covering all 4 pillars (including Pillar 4's 256-subinterval certification of $F(x) \ge 0.01583294 > 0$ on $[1, 5]$ and all 6 pure-$\log 2$ negativity polynomials).
- `artifacts/certificate_star_bipartite_160dps.json`: Canonical reproducible 160-digit JSON certificate (`CERT_SHA256 = e1d8b3daef6b218973e04669e3bd6ba975c32cd1649d4ec211bf25c4d9b00e65`).
- `tests/test_star_bipartite_curvature.py`: 11-test `pytest -W error` verification suite checking AST zero-float purity, Lean purity, JSON integrity, exact Erbar–Maas matrix identities, Schur-lemma orthogonal eigenvalues, Theorem 1.5 random degree-ratio stars, and all pure-$\log 2$ negativity witnesses on full Hessian matrices.
- `scripts/generate_figures.py` & `figures/*.pdf`: Reproducible vector PDF figures.
- `paper/main.tex` & `paper/main.pdf`: Complete LaTeX source and compiled manuscript.

## Quick Verification

```bash
# 1. Lean 4.36.0 Init-only formal kernel (0 sorry, 0 Classical.choice)
cd lean && lean -DwarningAsError=true -o Core.olean Core.lean && LEAN_PATH=. lean -DwarningAsError=true AuditAxioms.lean && cd ..

# 2. Zero-float 160-digit interval certifier (4 pillars)
python src/certify_star_bipartite_curvature.py

# 3. Full pytest suite (11 tests, zero warnings)
pytest -W error -v
```

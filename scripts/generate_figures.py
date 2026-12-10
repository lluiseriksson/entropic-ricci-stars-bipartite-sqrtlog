#!/usr/bin/env python3
"""
Generate publication-grade vector PDF figures for YM-260 (Entropic Ricci Curvature
of Weighted Stars, Complete Bipartite Graphs, and Aspect-Ratio Negativity Collapse).
Reads certified values from artifacts/certificate_star_bipartite_160dps.json.
"""

import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CERT_JSON = os.path.join(REPO_ROOT, "artifacts", "certificate_star_bipartite_160dps.json")
FIG_DIR = os.path.join(REPO_ROOT, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9.5,
    "legend.fontsize": 8.0,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "grid.linestyle": "--",
})

def theta(a, b):
    a = np.asarray(a, dtype=float); b = np.asarray(b, dtype=float)
    ratio = a / b; mask = np.abs(ratio - 1.0) < 1e-6; safe_r = np.where(mask, 2.0, ratio); eps = ratio - 1.0
    return np.where(mask, 0.5*(a+b)*(1-(eps**2)/12+(eps**3)/12), (a-b)/np.log(safe_r))

def theta1(a, b):
    a = np.asarray(a, dtype=float); b = np.asarray(b, dtype=float)
    ratio = a / b; mask = np.abs(ratio - 1.0) < 1e-4; safe_r = np.where(mask, 2.0, ratio); eps = ratio - 1.0; logr = np.log(safe_r)
    return np.where(mask, 0.5-eps/6+eps**2/12-eps**3/20+eps**4/30, (logr-1+1/safe_r)/(logr**2))

def theta2(a, b):
    return theta1(b, a)

with open(CERT_JSON, "r", encoding="utf-8") as fh:
    cert = json.load(fh)

# ==============================================================================
# FIGURE 1: Diameter-2 Universality Trichotomy + Exact m = 5 K_{m,m} Crossover
# ==============================================================================
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.1), dpi=300)

# Panel (a): Excess above 1/2 across universality classes (log-log)
star_rows = [r for r in cert["pillar2_weighted_star_sqrtlog_universality"]["star_table"] if r["n"] >= 5]
ns = np.array([r["n"] for r in star_rows], dtype=float)
dd = np.array([float(r["delta_diag"]) for r in star_rows])
ks_ex = np.array([float(r["kappa_star"]) - 0.5 for r in star_rows])
lb_third = dd / 3.0
ub_one_line = dd + 1.0 / ns

# Complete graph K_n excess above 1/2: kappa_Ber(1/n) - 1/2 ~ 1/(2 log n)
# Compute exact 1D kappa_Ber(1/n) - 1/2 = inf_{r>0} [(p*r + q)*(t1+t2)/(2*th) ? No: (p*r+q)/(2*th(1,r)) * ... exact Bernoulli formula:
# kappa_Ber(p) = inf_{r>0} [ 1/2 + (p*r + (1-p)) * (r-1)/(2*r*log r) ]? Actually on K_n, kappa_EM(K_n)/lambda_1 = kappa_Ber(1/n)
# Let's plot exact 1/(2 log n) leading law + exact K_n curve kappa_Ber(1/n) - 1/2!
n_cont = np.geomspace(5, 1e8, 250)
kn_lead = 1.0 / (2.0 * np.log(n_cont))
star_lead = np.sqrt(2.0) / np.sqrt(n_cont * np.log(n_cont))
be_rate = 2.0 / n_cont  # kappa_BE(K_{1,n}) = 2/n -> 0 (not even >= 1/2!)

ax1.loglog(n_cont, kn_lead, color="#1f77b4", lw=1.8, ls="-.", label=r"$K_n$ class: $\frac{1}{2\log n}$")
ax1.fill_between(ns, lb_third, ub_one_line, color="#d62728", alpha=0.14, label=r"Thm 1.2 universal band $[\frac{1}{3}\delta_{\mathrm{diag}},\,\delta_{\mathrm{diag}}+n^{-1}]$")
ax1.loglog(n_cont, star_lead, color="#2ca02c", lw=1.4, ls="--", label=r"Asymptotic law $\sqrt{2}/\sqrt{n\log n}$")
ax1.loglog(ns, ks_ex, "o-", color="#d62728", lw=1.8, ms=4.2, label=r"Star $K_{1,n}$ exact $\kappa_{\mathrm{star}}(1/n)-\frac{1}{2}$")
ax1.loglog(n_cont, be_rate, color="#7f7f7f", lw=1.6, ls=":", label=r"Bakry-Emery $\kappa_{\mathrm{BE}}(K_{1,n})=2/n \to 0$")

ax1.set_xlabel(r"Leaf / part size $n$")
ax1.set_ylabel(r"Curvature excess $\kappa - \frac{1}{2}$ (or $\kappa_{\mathrm{BE}}$)")
ax1.set_title(r"(a) Diameter-$\leq 2$ Curvature Trichotomy ($\lambda_1 = 1$)")
ax1.set_xlim(4.5, 1.3e8)
ax1.set_ylim(1.5e-8, 1.2)
ax1.legend(loc="lower left", frameon=True, framealpha=0.92)

# Panel (b): Exact m = 5 double-spike vs star crossover on K_{m,m}
kmm_rows = cert["pillar3_bipartite_m5_crossover"]["K_mm_table"]
ms = np.array([r["m"] for r in kmm_rows], dtype=float)
k_star = np.array([float(r["kappa_star"]) for r in kmm_rows])
k_dbl = np.array([float(r["kappa_dbl"]) for r in kmm_rows])

ax2.semilogx(ms, k_dbl, "s-", color="#1f77b4", lw=1.9, ms=5.0, label=r"Double-spike $\kappa_{\mathrm{dbl}}(m)$ ($\frac{1}{2}+\Theta(\frac{1}{\log m})$)")
ax2.semilogx(ms, k_star, "o-", color="#d62728", lw=1.9, ms=5.0, label=r"Star lumping $\kappa_{\mathrm{star}}(1/m)$ ($\frac{1}{2}+\frac{\sqrt{2}+o(1)}{\sqrt{m\log m}}$)")
ax2.axhline(0.5, color="#444444", lw=1.0, ls="--", label=r"Asymptotic floor $\kappa = 1/2$")
ax2.axvline(5.0, color="#2ca02c", lw=1.2, ls=":", alpha=0.85)
ax2.annotate(
    "Crossover at $m=5$\n(star beats dbl for all $m\\geq 5$)",
    xy=(5.0, 0.8089), xytext=(8.5, 0.875),
    fontsize=8.2, color="#1b5e20",
    arrowprops=dict(arrowstyle="->", color="#1b5e20", lw=1.1),
    bbox=dict(boxstyle="round,pad=0.25", fc="#f1f8e9", ec="#2ca02c", lw=0.8),
)
ax2.annotate(
    "$m=3,4$:\ndbl wins",
    xy=(3.4, 0.855), xytext=(2.15, 0.72),
    fontsize=7.8, color="#0d47a1",
    arrowprops=dict(arrowstyle="->", color="#0d47a1", lw=1.0),
)
ax2.set_xlabel(r"Part size $m$ in $K_{m,m}$ (log scale)")
ax2.set_ylabel(r"Curvature upper bound $\kappa$")
ax2.set_title(r"(b) Exact $m = 5$ Phase Transition on $K_{m,m}$")
ax2.set_xlim(1.8, 120)
ax2.set_ylim(0.47, 1.03)
ax2.legend(loc="lower left", frameon=True, framealpha=0.92)

fig.tight_layout(w_pad=2.2)
fig1_path = os.path.join(FIG_DIR, "fig1_universality_trichotomy_and_crossover.pdf")
fig.savefig(fig1_path, bbox_inches="tight")
plt.close(fig)

# ==============================================================================
# FIGURE 2: Unit-Weight Aspect-Ratio Collapse + Supporting-Line Proof Anatomy
# ==============================================================================
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.1), dpi=300)

# Panel (a): Phi_unit(gamma) and finite-m curves
gammas = np.linspace(1.0, 6.0, 200)
rs_scan = np.exp(np.linspace(-2.0, 8.0, 2500))
th_s = theta(1.0, rs_scan); t1_s = theta1(1.0, rs_scan); t2_s = theta2(1.0, rs_scan)
phi_vals = np.array([
    float(np.min(0.5 + ((1.0 - g) * t1_s + t2_s) / (2.0 * th_s)))
    for g in gammas
])
r1_line = 1.0 - gammas / 4.0
ln2 = np.log(2.0)
gam2 = (0.5 + ln2) / (1.0 - ln2)
r2_line = ((1.0 - ln2) / (2.0 * ln2)) * (gam2 - gammas)
gam_c = float(cert["pillar1_unit_weight_aspect_ratio_collapse"]["gamma_c"]["lo"])

# Finite-m r=2 witness lines: r2_line + 1/(m*ln2)
ax1.axhline(0.0, color="#222222", lw=1.0)
ax1.plot(gammas, r1_line, color="#7f7f7f", lw=1.3, ls=":", label=r"Naive $r=1$ bound $1 - \gamma/4$ (zero at $\gamma=4$)")
ax1.plot(gammas, r2_line, color="#ff7f0e", lw=1.5, ls="--", label=r"Closed-form $r=2$ bound ($\gamma_2=3.88834<4$)")
ax1.plot(gammas, phi_vals, color="#1f77b4", lw=2.2, label=r"Sharp limit $\Phi_{\mathrm{unit}}(\gamma)$ ($\gamma_c=3.88828$)")

# Finite-m curves using exact 1-line formula min_r [Phi_r(gamma) + (1 + r*t1/(2*th))/m]
for m_val, col, ls in [(5, "#9467bd", "-."), (50, "#d62728", "-")]:
    fin_vals = np.array([
        float(np.min(0.5 + ((1.0 - g) * t1_s + t2_s) / (2.0 * th_s) + (1.0 + rs_scan * t1_s / (2.0 * th_s)) / m_val))
        for g in gammas
    ])
    ax1.plot(gammas, fin_vals, color=col, lw=1.4, ls=ls, label=rf"Finite $m={m_val}$ bound ($\kappa^{{\mathrm{{unit}}}}/m$)")

# Mark certified finite negative points (K_{1,6}, K_{2,10}, K_{49,196})
pts_x = [4.0, 5.0, 6.0]
pts_y = [
    float(cert["pillar1_unit_weight_aspect_ratio_collapse"]["finite_negativity_witnesses"][2]["upper_bound_kappa_over_m"]["hi"]),
    float(cert["pillar1_unit_weight_aspect_ratio_collapse"]["finite_negativity_witnesses"][1]["upper_bound_kappa_over_m"]["hi"]),
    float(cert["pillar1_unit_weight_aspect_ratio_collapse"]["finite_negativity_witnesses"][0]["upper_bound_kappa_over_m"]["hi"]),
]
ax1.scatter(pts_x, pts_y, color="#b71c1c", s=34, zorder=6, label=r"Certified $<0$: $K_{49,196}, K_{2,10}, K_{1,6}$")
ax1.scatter([gam_c], [0.0], color="#1f77b4", s=45, zorder=7)
ax1.annotate(
    r"$\gamma_c = 3.8883 < 4$",
    xy=(gam_c, 0.0), xytext=(4.25, 0.30),
    fontsize=8.3, color="#0d47a1",
    arrowprops=dict(arrowstyle="->", color="#0d47a1", lw=1.1),
    bbox=dict(boxstyle="round,pad=0.22", fc="#e3f2fd", ec="#1f77b4", lw=0.8),
)
ax1.set_xlabel(r"Aspect ratio $\gamma = n / m$ in unit-weight $K_{m,n}$")
ax1.set_ylabel(r"Normalized curvature $\kappa_{\mathrm{EM}}^{\mathrm{unit}}(K_{m,n}) / m$")
ax1.set_title(r"(a) Unit-Weight Aspect-Ratio Negativity Collapse")
ax1.set_xlim(1.0, 6.1)
ax1.set_ylim(-0.56, 0.72)
ax1.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=7.4)

# Panel (b): Supporting-line proof anatomy — pinching factor alpha(1/n) -> 1!
n_supp = np.array([5, 10, 20, 50, 100, 300, 1000, 3000, 10000, 30000, 100000, 1000000], dtype=float)
alphas = []
for nv in n_supp:
    p_min = 1.0 / nv
    rs_d = np.exp(np.linspace(0.05, np.log(nv) + 4, 4000))
    dd_v = float(np.min((p_min * rs_d * theta1(1.0, rs_d) + theta2(1.0, rs_d)) / (2.0 * theta(1.0, rs_d))))
    rbars = np.exp(np.linspace(-18, 8, 120))
    w_a = 1e9
    for rb in rbars:
        t2 = max(1.0, 1.0 / np.sqrt(2.0 * rb))
        rmax = rb / p_min
        rs = np.unique(np.concatenate([
            np.exp(np.linspace(-14, np.log(rmax), 180)),
            np.exp(np.linspace(max(-14, np.log(rmax) - 3.5), np.log(rmax), 60)),
            [rmax],
        ]))
        rs = rs[rs <= rmax * (1.0 + 1e-12)]
        th = theta(1.0, rs); t1 = theta1(1.0, rs); t2v = theta2(1.0, rs)
        L = t2 * (1.0 + 3.0 * (rs / rb))
        marg = (0.5 * (rb * t1 + t2v) - ((th - t2) ** 2) / L) / (dd_v * th)
        mmin = float(np.min(marg))
        if mmin < w_a:
            w_a = mmin
    alphas.append(w_a)
alphas = np.array(alphas)

ax2.semilogx(n_supp, alphas, "o-", color="#2ca02c", lw=2.0, ms=4.8,
             label=r"Adaptive line $t^2(\bar r)=\max(1,(2\bar r)^{-1/2})$")
ax2.axhline(1.0, color="#1f77b4", lw=1.3, ls="--", label=r"Exact sharp limit $\alpha = 1$ ($\sqrt{2}$ constant)")
ax2.axhline(1.0 / 3.0, color="#d62728", lw=1.5, ls="-.", label=r"Universal 6-line floor $\alpha = 1/3$ ($t^2 \equiv 1$)")
ax2.fill_between(n_supp, 1.0 / 3.0, alphas, color="#2ca02c", alpha=0.12)
ax2.annotate(
    r"$1 - \alpha(n^{-1}) = O(n^{-1/4}\log^{9/4} n) \to 0$",
    xy=(1e5, alphas[-2]), xytext=(400, 0.56),
    fontsize=8.2, color="#1b5e20",
    arrowprops=dict(arrowstyle="->", color="#1b5e20", lw=1.1),
    bbox=dict(boxstyle="round,pad=0.25", fc="#f1f8e9", ec="#2ca02c", lw=0.8),
)
ax2.set_xlabel(r"Inverse minimum leaf weight $p_{\min}^{-1}$ (log scale)")
ax2.set_ylabel(r"Certified lower-bound ratio $\alpha = (\kappa_{\mathrm{LB}}-\frac{1}{2})/\delta_{\mathrm{diag}}$")
ax2.set_title(r"(b) Zero-Free-Parameter Supporting-Line Pinch")
ax2.set_xlim(4.0, 1.5e6)
ax2.set_ylim(0.25, 1.06)
ax2.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=7.8)

fig.tight_layout(w_pad=2.2)
fig2_path = os.path.join(FIG_DIR, "fig2_aspect_ratio_collapse_and_supporting_line.pdf")
fig.savefig(fig2_path, bbox_inches="tight")
plt.close(fig)

print("FIGURES_GENERATED:", fig1_path, fig2_path)

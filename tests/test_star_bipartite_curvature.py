import ast
import hashlib
import json
import os
import re
import numpy as np
import pytest

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CERT_SCRIPT = os.path.join(REPO_ROOT, "src", "certify_star_bipartite_curvature.py")
CERT_JSON = os.path.join(REPO_ROOT, "artifacts", "certificate_star_bipartite_160dps.json")
LEAN_CORE = os.path.join(REPO_ROOT, "lean", "Core.lean")
LEAN_AUDIT = os.path.join(REPO_ROOT, "lean", "AuditAxioms.lean")


def theta(a, b):
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    ratio = a / b
    mask = np.abs(ratio - 1.0) < 1e-6
    safe_r = np.where(mask, 2.0, ratio)
    eps = ratio - 1.0
    return np.where(mask, 0.5 * (a + b) * (1.0 - (eps**2) / 12.0 + (eps**3) / 12.0), (a - b) / np.log(safe_r))


def theta1(a, b):
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    ratio = a / b
    mask = np.abs(ratio - 1.0) < 1e-4
    safe_r = np.where(mask, 2.0, ratio)
    eps = ratio - 1.0
    logr = np.log(safe_r)
    return np.where(
        mask,
        0.5 - eps / 6.0 + (eps**2) / 12.0 - (eps**3) / 20.0 + (eps**4) / 30.0,
        (logr - 1.0 + 1.0 / safe_r) / (logr**2),
    )


def theta2(a, b):
    return theta1(b, a)


def build_exact_erbar_maas_forms(Q, pi, rho):
    """Build exact Erbar-Maas quadratic forms A(rho, psi) and B(rho, psi) from first principles."""
    N = len(pi)
    Lmat = Q - np.diag(Q.sum(axis=1))
    Lrho = Lmat @ rho
    A = np.zeros((N, N))
    B = np.zeros((N, N))
    for x in range(N):
        for y in range(N):
            if Q[x, y] == 0.0:
                continue
            w = pi[x] * Q[x, y]
            th = float(theta(rho[x], rho[y]))
            t1 = float(theta1(rho[x], rho[y]))
            t2 = float(theta2(rho[x], rho[y]))
            e = np.zeros(N)
            e[y] = 1.0
            e[x] = -1.0
            A += 0.5 * w * th * np.outer(e, e)
            B += 0.25 * w * (t1 * Lrho[x] + t2 * Lrho[y]) * np.outer(e, e)
            dL = Lmat[x] - Lmat[y]
            B += 0.25 * w * th * (np.outer(e, dL) + np.outer(dL, e))
    return A, B


def test_ast_zero_float_audit():
    """Strict AST audit: ZERO float literals, ZERO float(), ZERO math/numpy/scipy in certifier."""
    with open(CERT_SCRIPT, "r", encoding="utf-8") as fh:
        tree = ast.parse(fh.read(), filename=CERT_SCRIPT)

    forbidden_imports = {"math", "numpy", "scipy", "cmath", "statistics"}
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            pytest.fail(f"Forbidden float literal {node.value!r} at line {node.lineno}")
        if isinstance(node, ast.Import):
            for alias in node.names:
                root = alias.name.split(".")[0]
                assert root not in forbidden_imports, f"Forbidden import {alias.name}"
        if isinstance(node, ast.ImportFrom) and node.module:
            root = node.module.split(".")[0]
            assert root not in forbidden_imports, f"Forbidden import-from {node.module}"
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
            assert node.func.id != "float", f"Forbidden float() call at line {node.lineno}"


def test_lean_core_purity():
    """Verify Core.lean is Init-only with zero sorry, admit, axiom, Classical, or Mathlib."""
    with open(LEAN_CORE, "r", encoding="utf-8") as fh:
        raw = fh.read()
    # Strip block comments /- ... -/ and line comments -- ...
    no_block = re.sub(r"/-.*?-/", "", raw, flags=re.DOTALL)
    clean = re.sub(r"--[^\n]*", "", no_block)
    for forbidden in [r"\bsorry\b", r"\badmit\b", r"\baxiom\b", r"\bClassical\b", r"\bMathlib\b", r"\bimport\b"]:
        assert not re.search(forbidden, clean), f"Forbidden token {forbidden} found in Core.lean"
    with open(LEAN_AUDIT, "r", encoding="utf-8") as fh:
        audit_txt = fh.read()
    assert audit_txt.count("#print axioms") >= 20


def test_certificate_json_integrity():
    """Verify canonical JSON certificate exists, PASS_ZERO_FLOAT, and SHA-256 matches."""
    assert os.path.exists(CERT_JSON), "Run src/certify_star_bipartite_curvature.py first"
    with open(CERT_JSON, "r", encoding="utf-8") as fh:
        data = json.load(fh)
    assert data["status"] == "PASS_ZERO_FLOAT"
    assert data["precision_dps"] == 160
    recorded_sha = data.pop("certificate_sha256")
    recomputed = hashlib.sha256(json.dumps(data, sort_keys=True, indent=2).encode("utf-8")).hexdigest()
    assert recorded_sha == recomputed


def test_theorem_1_1_exact_bipartite_bochner_identity():
    """Verify exact diagonal + rank-1 Bochner identity on random weighted K_{m,n} to < 1e-13."""
    rng = np.random.default_rng(2026)
    for (m, n) in [(1, 4), (2, 3), (3, 5)]:
        piL = rng.dirichlet(np.ones(m))
        piR = rng.dirichlet(np.ones(n))
        rhoL = np.exp(rng.normal(0.0, 1.2, size=m))
        rhoR = np.exp(rng.normal(0.0, 1.2, size=n))
        N = m + n
        Q = np.zeros((N, N))
        for u in range(m):
            for v in range(n):
                Q[u, m + v] = piR[v]
                Q[m + v, u] = piL[u]
        pi = np.concatenate([0.5 * piL, 0.5 * piR])
        rho = np.concatenate([rhoL, rhoR])
        A, B = build_exact_erbar_maas_forms(Q, pi, rho)

        rbarL = float(np.dot(piL, rhoL))
        rbarR = float(np.dot(piR, rhoR))
        for _ in range(10):
            psi = rng.normal(0.0, 1.0, size=N)
            psiL, psiR = psi[:m], psi[m:]
            bar_psiL = float(np.dot(piL, psiL))
            bar_psiR = float(np.dot(piR, psiR))
            kap = 0.37
            lhs = 2.0 * float(psi @ (B - kap * A) @ psi)
            # Theorem 1.1 closed-form RHS (multiplied by 1/2 stationary scaling: C = 1/2 -> 2*(B-kap*A) = E[...]/2?
            # Check normalization: pi(u) Q(u,v) = (1/2) piL(u) piR(v), and each undirected edge counted twice in A and B,
            # so A = (1/2) * E[theta (psi_v - psi_u)^2] and 2*(B - kap*A) = E[W_kap (psi_v-psi_u)^2] + (bar_psiR-bar_psiL) E[theta (psi_v-psi_u)]!
            # Wait: let's check factor 2!
            # A_EM = (1/2) sum_{x,y} pi_x Q_{xy} theta (psi_y - psi_x)^2
            #      = (1/2) * [2 * (1/2) sum_{u,v} piL_u piR_v theta (psi_v - psi_u)^2]
            #      = (1/2) E[theta (psi_v - psi_u)^2].
            # B_EM = (1/2) E[(0.5*th + 0.5*(t1*rbarR + t2*rbarL)) (psi_v - psi_u)^2] + (1/2)(bar_psiR - bar_psiL) E[theta (psi_v - psi_u)].
            # Therefore 2*(B_EM - kap*A_EM) = E[W_kap (psi_v - psi_u)^2] + (bar_psiR - bar_psiL) E[theta (psi_v - psi_u)] EXACTLY!
            P = piL[:, None] * piR[None, :]
            th = theta(rhoL[:, None], rhoR[None, :])
            t1 = theta1(rhoL[:, None], rhoR[None, :])
            t2 = theta2(rhoL[:, None], rhoR[None, :])
            W = (0.5 - kap) * th + 0.5 * (t1 * rbarR + t2 * rbarL)
            diff = psiR[None, :] - psiL[:, None]
            rhs = float(np.sum(P * W * (diff**2))) + (bar_psiR - bar_psiL) * float(np.sum(P * th * diff))
            assert abs(lhs - rhs) < 1e-12 * (1.0 + abs(lhs))


def test_theorem_1_1_universal_concavity_positivity():
    """Verify exact kappa_EM(K_{m,n}, piL, piR) > 0 on random extreme weighted complete bipartite graphs."""
    rng = np.random.default_rng(77)
    for (m, n) in [(2, 2), (2, 4), (3, 3)]:
        for _ in range(15):
            piL = rng.dirichlet(np.ones(m) * 0.4)
            piR = rng.dirichlet(np.ones(n) * 0.4)
            rhoL = np.exp(rng.normal(0.0, 2.0, size=m))
            rhoR = np.exp(rng.normal(0.0, 2.0, size=n))
            N = m + n
            Q = np.zeros((N, N))
            for u in range(m):
                for v in range(n):
                    Q[u, m + v] = piR[v]
                    Q[m + v, u] = piL[u]
            pi = np.concatenate([0.5 * piL, 0.5 * piR])
            rho = np.concatenate([rhoL, rhoR])
            A, B = build_exact_erbar_maas_forms(Q, pi, rho)
            Lchol = np.linalg.cholesky(A[1:, 1:])
            Linv = np.linalg.inv(Lchol)
            lam_min = float(np.linalg.eigvalsh(Linv @ B[1:, 1:] @ Linv.T)[0])
            assert lam_min > 0.5  # Strictly positive (and empirically > 1/2!)


def test_theorem_1_2_weighted_star_universal_bounds():
    """Verify Theorem 1.2 universal bounds 1/2 + (1/3) delta_diag <= kappa_EM(K_{1,n}, p) on explicit weighted stars."""
    rng = np.random.default_rng(101)
    for n in [3, 5, 8]:
        p = rng.dirichlet(np.ones(n))
        p_min = float(np.min(p))
        rs_grid = np.exp(np.linspace(-2, 10, 4000))
        dd = float(np.min((p_min * rs_grid * theta1(1.0, rs_grid) + theta2(1.0, rs_grid)) / (2.0 * theta(1.0, rs_grid))))
        N = 1 + n
        Q = np.zeros((N, N))
        for v in range(n):
            Q[0, 1 + v] = p[v]
            Q[1 + v, 0] = 1.0
        pi = np.concatenate([[0.5], 0.5 * p])
        for _ in range(25):
            rho = np.concatenate([[1.0], np.exp(rng.normal(0.0, 2.5, size=n))])
            A, B = build_exact_erbar_maas_forms(Q, pi, rho)
            Lchol = np.linalg.cholesky(A[1:, 1:])
            Linv = np.linalg.inv(Lchol)
            lam_min = float(np.linalg.eigvalsh(Linv @ B[1:, 1:] @ Linv.T)[0])
            assert lam_min >= 0.5 + dd / 3.0 - 1e-10


def test_theorem_1_3_bakry_emery_collapse():
    """Verify exact Bakry-Emery curvature kappa_BE(K_{m,n}, Q_RW) = min(1, 2/max(m,n))."""
    for (m, n) in [(1, 2), (1, 3), (1, 5), (2, 2), (2, 4), (3, 5), (4, 4)]:
        # Compute exact local Gamma_2 >= kappa Gamma at a vertex u0 in L
        def local_be(a, b):
            Nvar = b + (a - 1)
            G = np.zeros((Nvar, Nvar))
            G[:b, :b] = np.eye(b) / (2.0 * b)
            G2 = np.zeros((Nvar, Nvar))
            for v in range(b):
                G2[v, v] += 1.0 / (4.0 * a * b)
                for u in range(a - 1):
                    e = np.zeros(Nvar)
                    e[b + u] = 1.0
                    e[v] = -1.0
                    G2 += np.outer(e, e) / (4.0 * a * b)
            G2 -= 0.5 * G
            G2[:b, :b] += np.eye(b) / (2.0 * b) + np.ones((b, b)) / (2.0 * b * b)
            if a > 1:
                G2[:b, b:] -= 1.0 / (4.0 * a * b)
                G2[b:, :b] -= 1.0 / (4.0 * a * b)
                S = G2[:b, :b] - G2[:b, b:] @ np.linalg.inv(G2[b:, b:]) @ G2[b:, :b]
            else:
                S = G2[:b, :b]
            return float(np.linalg.eigvalsh(2.0 * b * S)[0])

        kap = min(local_be(m, n), local_be(n, m))
        expected = min(1.0, 2.0 / max(m, n))
        assert abs(kap - expected) < 1e-12


def test_theorem_1_4_unit_weight_negativity_on_exact_matrices():
    """Directly verify certified negative curvature witnesses on full Erbar-Maas matrices for K_{1,6} and K_{2,10}."""
    with open(CERT_JSON, "r", encoding="utf-8") as fh:
        data = json.load(fh)
    for w in data["pillar1_unit_weight_aspect_ratio_collapse"]["finite_negativity_witnesses"]:
        m, n = w["m"], w["n"]
        if m + n > 20:
            continue
        r_num, r_den = map(int, w["r"].split("/"))
        s_num, s_den = map(int, w["s"].split("/"))
        r = r_num / r_den
        s = s_num / s_den
        N = m + n
        Q = np.zeros((N, N))
        Q[:m, m:] = 1.0
        Q[m:, :m] = 1.0
        pi = np.ones(N) / N
        rho = np.concatenate([np.ones(m), np.array([r] + [s] * (n - 1))])
        A, B = build_exact_erbar_maas_forms(Q, pi, rho)
        Lchol = np.linalg.cholesky(A[1:, 1:])
        Linv = np.linalg.inv(Lchol)
        lam_min = float(np.linalg.eigvalsh(Linv @ B[1:, 1:] @ Linv.T)[0])
        assert lam_min / m < 0.0
        cert_hi = float(w["upper_bound_kappa_over_m"]["hi"])
        assert lam_min / m <= cert_hi + 1e-10


def test_theorem_1_3_schur_lemma_noninvariant_subspaces():
    """Verify exact Schur-lemma orthogonal eigenvalue lambda_perp on S_{perp,L} and S_{perp,R} of K_{m,m}."""
    for m in [3, 5, 7]:
        p = 1.0 / m
        q = 1.0 - p
        r = 11.3
        rbar = p * r + q
        N = 2 * m
        Q = np.zeros((N, N))
        Q[:m, m:] = p
        Q[m:, :m] = p
        pi = np.ones(N) / N
        rho = np.array([r] + [1.0] * (m - 1) + [r] + [1.0] * (m - 1))
        A, B = build_exact_erbar_maas_forms(Q, pi, rho)
        # Non-invariant vector in S_{perp, L}: psi_R = 0, psi_L[0] = 0, sum_{u>0} psi_L[u] = 0
        psi = np.zeros(N)
        psi[1] = 1.0
        psi[2] = -1.0
        rayleigh = float((psi @ B @ psi) / (psi @ A @ psi))
        th = float(theta(1.0, r))
        S = float(theta1(1.0, r) + theta2(1.0, r))
        expected = 0.5 + 0.5 * rbar * (p * S + q) / (p * th + q)
        assert abs(rayleigh - expected) < 1e-13
        # Also verify lambda_perp > lambda_even = 1/2 + rbar*S/(2*th) for r > 1
        lambda_even = 0.5 + 0.5 * rbar * S / th
        assert rayleigh > lambda_even


def test_theorem_1_5_degree_ratio_stars_exact_lower_bound():
    """Verify Theorem 1.5: kappa_EM(S_{gamma, p}) > Phi_unit(gamma) for gamma in (0, gamma_c]."""
    rng = np.random.default_rng(2026)
    rs_scan = np.exp(np.linspace(-2.0, 8.0, 4000))
    for gam in [1.5, 2.0, 3.0, 3.5, 3.888281594]:
        phi_g = float(np.min(0.5 + ((1.0 - gam) * theta1(1.0, rs_scan) + theta2(1.0, rs_scan)) / (2.0 * theta(1.0, rs_scan))))
        for n in [3, 6]:
            p = rng.dirichlet(np.ones(n) * 0.6)
            N = 1 + n
            Q = np.zeros((N, N))
            for v in range(n):
                Q[0, 1 + v] = gam * p[v]
                Q[1 + v, 0] = 1.0
            pi = np.concatenate([[1.0 / (1.0 + gam)], (gam / (1.0 + gam)) * p])
            for _ in range(15):
                rho = np.concatenate([[1.0], np.exp(rng.normal(0.0, 2.0, size=n))])
                A, B = build_exact_erbar_maas_forms(Q, pi, rho)
                Lchol = np.linalg.cholesky(A[1:, 1:])
                Linv = np.linalg.inv(Lchol)
                lam_min = float(np.linalg.eigvalsh(Linv @ B[1:, 1:] @ Linv.T)[0])
                assert lam_min >= phi_g - 1e-10


def test_theorem_1_4_log2_polynomial_witnesses_on_exact_matrices():
    """Verify the closed-form pure-log(2) negativity witnesses on full Erbar-Maas matrices for K_{1,6..9} and K_{2,10}."""
    with open(CERT_JSON, "r", encoding="utf-8") as fh:
        data = json.load(fh)
    p4 = data["pillar4_degree_ratio_stars_and_log2_witnesses"]
    assert float(p4["F_x_min_lower_bound_on_1_5"]) > 0.0
    for row in p4["log2_negativity_polynomials"]:
        m, n = row["m"], row["n"]
        if m + n > 20:
            continue
        r = float(row["r"])
        s_num, s_den = map(int, row["s"].split("/"))
        y_num, y_den = map(int, row["y"].split("/"))
        s = s_num / s_den
        y = y_num / y_den
        N = m + n
        Q = np.zeros((N, N))
        Q[:m, m:] = 1.0
        Q[m:, :m] = 1.0
        pi = np.ones(N) / N
        rho = np.concatenate([np.ones(m), np.array([r] + [s] * (n - 1))])
        psi = np.concatenate([np.zeros(m), np.array([1.0] + [y] * (n - 1))])
        A, B = build_exact_erbar_maas_forms(Q, pi, rho)
        ray = float((psi @ B @ psi) / (m * (psi @ A @ psi)))
        assert ray < 0.0

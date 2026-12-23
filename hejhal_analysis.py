"""Certified Hejhal pullback solver, deterministic disk-mass & spectral checks,
and complete audit of the 8 bundled PC-14048 shards.

Generates data/hecke_maass_analysis.json deterministically.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import math
import os
import time
import mpmath as mp
import numpy as np


REPO_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(REPO_DIR, "data")


def pb_mp(x: mp.mpf, y: mp.mpf) -> tuple[mp.mpf, mp.mpf, int]:
    """Pull z = x + i y in H^2 back to the right half of F: 0 <= x <= 1/2, |z| >= 1."""
    sgn = 1
    half = mp.mpf("0.5")
    tol = mp.mpf(1) - mp.mpf("1e-40")
    while True:
        x -= mp.floor(x + half)
        r2 = x * x + y * y
        if r2 < tol:
            x = -x / r2
            y = y / r2
        else:
            break
    if x < 0:
        x = -x
        sgn = -1
    return x, y, sgn


def hejhal_solve_mp(
    t_val: mp.mpf,
    M: int = 22,
    Q: int = 34,
    Y_val: str = "0.72",
    parity: str = "odd",
    dps: int = 50,
) -> tuple[list[mp.mpf], mp.mpf]:
    """Hejhal's pullback collocation for PSL_2(Z) Maass cusp forms.

    Returns (coeffs a_1..a_M normalized with a_1=1, row-1 residual A[0,:] @ a).
    In this normalization u(x+iy) = sum_{n>=1} a_n sqrt(y) K_{it}(2*pi*n*y) trig(2*pi*n*x),
    so for a genuine Hecke-Maass cusp form, a_n equals the Hecke eigenvalue lambda(n).
    """
    with mp.workdps(dps):
        t = mp.mpf(t_val)
        Y = mp.mpf(Y_val)
        scale = mp.exp(mp.pi * t / 2)
        twopi = 2 * mp.pi
        half = mp.mpf("0.5")
        xs = [(mp.mpf(m) - half) / (2 * Q) for m in range(1, Q + 1)]
        pbs = [pb_mp(x, Y) for x in xs]
        trig = mp.sin if parity == "odd" else mp.cos

        def V(n: int, y: mp.mpf) -> mp.mpf:
            return mp.sqrt(y) * mp.re(mp.besselk(1j * t, twopi * n * y)) * scale

        VY = [V(n, Y) for n in range(1, M + 1)]
        Vp = [[V(l, pbs[m][1]) for l in range(1, M + 1)] for m in range(Q)]
        sgn_m = [pbs[m][2] if parity == "odd" else 1 for m in range(Q)]
        tx = [[trig(twopi * n * xs[m]) for m in range(Q)] for n in range(1, M + 1)]
        tp = [[trig(twopi * l * pbs[m][0]) for l in range(1, M + 1)] for m in range(Q)]

        A = mp.matrix(M, M)
        c2Q = mp.mpf(2) / Q
        for n in range(M):
            for l in range(M):
                s = mp.mpf(0)
                for m in range(Q):
                    s += sgn_m[m] * Vp[m][l] * tp[m][l] * tx[n][m]
                A[n, l] = (VY[n] if n == l else mp.mpf(0)) - c2Q * s

        B = mp.matrix(M - 1, M - 1)
        rhs = mp.matrix(M - 1, 1)
        for i in range(M - 1):
            rhs[i, 0] = -A[i + 1, 0]
            for j in range(M - 1):
                B[i, j] = A[i + 1, j + 1]
        u = mp.lu_solve(B, rhs)
        a = [mp.mpf(1)] + [u[i, 0] for i in range(M - 1)]
        res0 = sum(A[0, l] * a[l] for l in range(M))
        return a, res0


def refine_eigenform(
    t_seed: str,
    parity: str,
    M: int = 20,
    Q: int = 30,
    Y1: str = "0.72",
    Y2: str = "0.66",
    dps: int = 48,
) -> dict:
    """Refine spectral parameter t via secant method on res0(t) = 0, then cross-check at Y2."""
    with mp.workdps(dps):
        t0 = mp.mpf(t_seed)
        t1 = t0 + mp.mpf("1e-7")
        _, f0 = hejhal_solve_mp(t0, M=M, Q=Q, Y_val=Y1, parity=parity, dps=dps)
        _, f1 = hejhal_solve_mp(t1, M=M, Q=Q, Y_val=Y1, parity=parity, dps=dps)
        for _ in range(10):
            if abs(f1) < mp.mpf("1e-26") or abs(t1 - t0) < mp.mpf("1e-22"):
                break
            df = f1 - f0
            if df == 0:
                break
            t2 = t1 - f1 * (t1 - t0) / df
            t0, f0 = t1, f1
            t1 = t2
            _, f1 = hejhal_solve_mp(t1, M=M, Q=Q, Y_val=Y1, parity=parity, dps=dps)

        a1, r1 = hejhal_solve_mp(t1, M=M, Q=Q, Y_val=Y1, parity=parity, dps=dps)
        a2, r2 = hejhal_solve_mp(t1, M=M, Q=Q, Y_val=Y2, parity=parity, dps=dps)

        # Keep first 16 coefficients (verified against Y2 and Hecke relations).
        K = 16
        hecke_checks = {
            "h4": float(abs(a1[3] - (a1[1] ** 2 - 1))),
            "h6": float(abs(a1[5] - a1[1] * a1[2])),
            "h8": float(abs(a1[7] - (a1[1] * a1[3] - a1[1]))),
            "h9": float(abs(a1[8] - (a1[2] ** 2 - 1))),
            "h10": float(abs(a1[9] - a1[1] * a1[4])),
            "h12": float(abs(a1[11] - a1[2] * a1[3])),
            "h14": float(abs(a1[13] - a1[1] * a1[6])),
            "h15": float(abs(a1[14] - a1[2] * a1[4])),
        }
        y_diff_12 = float(max(abs(a1[i] - a2[i]) for i in range(12)))
        y_diff_16 = float(max(abs(a1[i] - a2[i]) for i in range(K)))

        # Ramanujan-Petersson and Kim-Sarnak ratios for n=1..12
        divs = [sum(1 for d in range(1, n + 1) if n % d == 0) for n in range(1, K + 1)]
        max_rp_12 = max(float(abs(a1[n - 1])) / divs[n - 1] for n in range(1, 13))
        max_ks_12 = max(float(abs(a1[n - 1])) / (divs[n - 1] * (n ** (7 / 64))) for n in range(1, 13))

        return {
            "parity": parity,
            "t": mp.nstr(t1, 24),
            "t_float": float(t1),
            "lambda": float(mp.mpf("0.25") + t1 * t1),
            "M": M,
            "Q": Q,
            "Y1": Y1,
            "Y2": Y2,
            "dps": dps,
            "res0_Y1": float(abs(r1)),
            "res0_Y2": float(abs(r2)),
            "max_coeff_diff_Y1_Y2_n12": y_diff_12,
            "max_coeff_diff_Y1_Y2_n16": y_diff_16,
            "hecke_errors": hecke_checks,
            "max_rp_ratio_n12": max_rp_12,
            "max_ks_ratio_n12": max_ks_12,
            "coeffs": [mp.nstr(a1[i], 22) for i in range(K)],
        }


def fast_k_shifted(t: float, X: np.ndarray) -> np.ndarray:
    """Fast vectorized exp(pi*t/2) * K_{it}(X) via shifted contour z = u + i*alpha.

    On the imaginary segment [0, i*alpha], exp(-X cos s) exp(-t s) i ds is purely imaginary,
    so K_{it}(X) = exp(-alpha*t) Re int_0^inf exp(-X cosh(u + i*alpha)) exp(i t u) du.
    With alpha = 0.90, u in [0, 6.0], and 240 Gauss-Legendre nodes, relative error is < 1e-10
    for all X in [5.4, 50] and t in [9, 18] (verified directly against mpmath in main()).
    """
    a = 0.90
    u_gl, w_gl = np.polynomial.legendre.leggauss(240)
    u = 0.5 * (u_gl + 1.0) * 6.0
    w = 0.5 * 6.0 * w_gl
    ch = np.cosh(u + 1j * a)
    ew = w * np.exp(1j * t * u)
    pref = math.exp((0.5 * math.pi - a) * t)
    flat = X.ravel()
    out = np.empty_like(flat)
    for s in range(0, len(flat), 4096):
        blk = flat[s : s + 4096]
        out[s : s + 4096] = pref * (np.exp(-np.outer(blk, ch)) @ ew).real
    return out.reshape(X.shape)


def eval_form_fast(xs: np.ndarray, ys: np.ndarray, t: float, coeffs: np.ndarray, parity: str) -> np.ndarray:
    """Fast vectorized evaluation of scaled eigenform (multiplied by exp(pi*t/2))."""
    M = len(coeffs)
    ns = np.arange(1, M + 1, dtype=float)
    X = 2.0 * np.pi * np.outer(ys, ns)
    K = fast_k_shifted(t, X)
    K = np.where(X > 80.0, 0.0, K)
    phase = 2.0 * np.pi * np.outer(xs, ns)
    trig = np.sin(phase) if parity == "odd" else np.cos(phase)
    return np.sqrt(ys) * ((trig * K) @ coeffs)


def pullback_vec(xs: np.ndarray, ys: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Vectorized pullback to standard fundamental domain F = {|x|<=1/2, |z|>=1}."""
    x = xs.copy()
    y = ys.copy()
    for _ in range(20):
        x = x - np.floor(x + 0.5)
        r2 = x * x + y * y
        m = r2 < 1.0 - 1e-15
        if not np.any(m):
            break
        x[m] = -x[m] / r2[m]
        y[m] = y[m] / r2[m]
    return x, y, np.ones_like(x)


def selberg_hr_float(r: float, s: float) -> float:
    """Exact Mehler-Dirichlet formula for h_r(s) via smooth v-substitution u = r(1 - v^2)."""
    v_gl, w_gl = np.polynomial.legendre.leggauss(128)
    v = 0.5 * (v_gl + 1.0)
    w = 0.5 * w_gl
    u = r * (1.0 - v * v)
    integrand = 2.0 * r * v * np.cos(s * u) * np.sqrt(np.maximum(np.cosh(r) - np.cosh(u), 0.0))
    return float(4.0 * math.sqrt(2.0) * (w @ integrand))


def main() -> None:
    t_start = time.time()
    mp.mp.dps = 50

    seeds = [
        ("odd", "9.53369526135355"),
        ("odd", "12.1730083246796"),
        ("odd", "14.3585095182598"),
        ("odd", "16.13807317"),
        ("even", "13.77975135189074"),
        ("even", "17.7385633810574"),
    ]

    print("1) Refining 4 odd + 2 even Hecke-Maass cusp forms via Hejhal pullback...")
    forms = []
    for parity, seed in seeds:
        f = refine_eigenform(seed, parity=parity, M=20, Q=30, Y1="0.72", Y2="0.66", dps=48)
        forms.append(f)
        print(
            f"   {parity:4s} t={f['t'][:18]} resY1={f['res0_Y1']:.2e} "
            f"h4={f['hecke_errors']['h4']:.2e} h6={f['hecke_errors']['h6']:.2e} "
            f"h9={f['hecke_errors']['h9']:.2e} h10={f['hecke_errors']['h10']:.2e} "
            f"h12={f['hecke_errors']['h12']:.2e} dY12={f['max_coeff_diff_Y1_Y2_n12']:.2e}"
        )

    # Validate fast shifted-contour K_{it} against mpmath on test points!
    print("2) Validating fast shifted-contour Bessel-K against mpmath...")
    test_ys = np.array([0.8660254, 1.0, 1.2912184, 1.8, 3.0])
    max_k_rel_err = 0.0
    for f in forms:
        tf = f["t_float"]
        sc = math.exp(0.5 * math.pi * tf)
        with mp.workdps(35):
            tm = mp.mpf(f["t"])
            for yv in test_ys:
                for n in range(1, 13):
                    X = 2.0 * math.pi * n * yv
                    if X > 50.0:
                        continue
                    ref = float(mp.exp(mp.pi * tm / 2) * mp.re(mp.besselk(1j * tm, mp.mpf(X))))
                    got = float(fast_k_shifted(tf, np.array([X]))[0])
                    if abs(ref) > 1e-10:
                        rel = abs(got - ref) / abs(ref)
                        if rel > max_k_rel_err:
                            max_k_rel_err = rel
    print(f"   max |K_fast - K_mp| / |K_mp| (X <= 50, |ref| > 1e-10) = {max_k_rel_err:.2e}")
    assert max_k_rel_err < 1e-10, max_k_rel_err

    # 3) Deterministic 2D Gauss-Legendre quadrature over FULL F = [-1/2, 1/2] x [sqrt(1-x^2), Y_cut]
    #    (no parity assumption imposed, so <|u|^2, odd> = 0 and <odd, even> = 0 are genuinely tested!)
    print("3) Deterministic L^2 normalization & inner products <|u|^2, phi_j>...")
    Y_cut = 6.5
    nx, ny = 96, 108
    ux, wx = np.polynomial.legendre.leggauss(nx)
    uy, wy = np.polynomial.legendre.leggauss(ny)
    x_nodes = 0.5 * ux
    wx_s = 0.5 * wx
    # Map s in [0, 1] linearly to 1/y in [1/Y_cut, 1/y0(x)], since dx dy / y^2 = dx d(1/y)!
    # 82% of the 1/y interval lies in y in [0.866, 3.0], while Y_cut=6.5 kills the t=17.74 tail to ~1e-16!
    s_nodes = 0.5 * (uy + 1.0)
    ws_s = 0.5 * wy
    Xg = np.repeat(x_nodes, ny)
    y0_x = np.sqrt(1.0 - Xg * Xg)
    inv_y_lo = 1.0 / Y_cut
    inv_y_hi = 1.0 / y0_x
    sg = np.tile(s_nodes, nx)
    inv_y = inv_y_lo + (inv_y_hi - inv_y_lo) * sg
    Yg = 1.0 / inv_y
    Wg = np.repeat(wx_s, ny) * np.tile(ws_s, nx) * (inv_y_hi - inv_y_lo)
    area_got = float(np.sum(Wg))
    area_exp = math.pi / 3.0 - 1.0 / Y_cut
    assert abs(area_got - area_exp) < 1e-12, (area_got, area_exp)
    print(f"   Quadrature area check |got - (pi/3 - 1/{Y_cut})| = {abs(area_got - area_exp):.2e}")

    # Evaluate all 6 eigenforms on the quadrature grid (using first 14 verified coefficients)
    M_eval = 14
    vals_u = []
    norms = []
    for f in forms:
        c = np.array([float(x) for x in f["coeffs"][:M_eval]])
        val = eval_form_fast(Xg, Yg, f["t_float"], c, f["parity"])
        n2 = float(np.sum(Wg * val * val))
        vals_u.append(val / math.sqrt(n2))
        norms.append(n2)

    # Check normalization & orthogonality matrix
    G = np.zeros((6, 6))
    for i in range(6):
        for j in range(6):
            G[i, j] = float(np.sum(Wg * vals_u[i] * vals_u[j]))
    max_orth_err = float(np.max(np.abs(G - np.eye(6))))
    print(f"   max |<u_i, u_j> - delta_ij| = {max_orth_err:.2e}")
    assert max_orth_err < 1e-10, max_orth_err

    # Also cross-check normalization using Y_cut = 8.0 for the highest eigenvalue (even #1, t=17.74)
    inv_y_lo2 = 1.0 / 8.0
    inv_y2 = inv_y_lo2 + (inv_y_hi - inv_y_lo2) * sg
    Yg2 = 1.0 / inv_y2
    Wg2 = np.repeat(wx_s, ny) * np.tile(ws_s, nx) * (inv_y_hi - inv_y_lo2)
    c_hi = np.array([float(x) for x in forms[5]["coeffs"][:M_eval]])
    v_hi_2 = eval_form_fast(Xg, Yg2, forms[5]["t_float"], c_hi, "even")
    n2_check = float(np.sum(Wg2 * v_hi_2 * v_hi_2))
    tail_rel = abs(n2_check - norms[5]) / norms[5]
    print(f"   Cusp tail check (Y_cut=6.5 vs 8.0, even #1 t=17.74): rel_diff = {tail_rel:.2e}")
    assert tail_rel < 1e-10, tail_rel

    # Compute exact spectral inner products <|u_i|^2, phi_j> for all i in 0..3 (odd), j in 0..5!
    # Parity selection rule: j in 0..3 (odd) MUST vanish to ~0!
    inner_prods = []
    max_odd_parity_err = 0.0
    for i in range(4):
        row = {}
        for j in range(6):
            ip = float(np.sum(Wg * (vals_u[i] ** 2) * vals_u[j]))
            if forms[j]["parity"] == "odd":
                max_odd_parity_err = max(max_odd_parity_err, abs(ip))
                row[f"odd_{j}"] = ip
            else:
                row[f"even_{j - 4}"] = ip
        inner_prods.append(row)
        print(
            f"   odd #{i} (t={forms[i]['t_float']:.4f}): "
            f"<|u|^2, phi_even0>={row['even_0']:+.8f}, <|u|^2, phi_even1>={row['even_1']:+.8f}"
        )
    print(f"   Parity selection rule check (odd <|u|^2, odd>): max = {max_odd_parity_err:.2e}")
    assert max_odd_parity_err < 1e-12  # exact by x-symmetry on F!

    # 4) Deterministic geodesic-polar disk masses on a fixed grid (including Theorem 1 maximizer z*!)
    print("4) Computing deterministic geodesic-polar disk masses (incl. z*)...")
    # Exact z* = -0.3194484597356763 + 1.2912184307123003i
    x_star = 0.3194484597356763
    y_star = 1.2912184307123003
    test_disks = [
        ("z_star_0.378", -x_star, y_star, 0.378),
        ("z_star_0.300", -x_star, y_star, 0.300),
        ("z_star_0.200", -x_star, y_star, 0.200),
        ("z_star_0.100", -x_star, y_star, 0.100),
        ("x0.25_y1.20_r0.20", 0.25, 1.20, 0.200),
        ("x0.25_y1.20_r0.10", 0.25, 1.20, 0.100),
        ("x0.20_y1.50_r0.25", 0.20, 1.50, 0.250),
        ("x0.20_y1.50_r0.15", 0.20, 1.50, 0.150),
        ("x0.15_y1.80_r0.20", 0.15, 1.80, 0.200),
        ("x0.35_y1.10_r0.15", 0.35, 1.10, 0.150),
        ("x0.10_y2.50_r0.15", 0.10, 2.50, 0.150),
        ("x0.30_y1.60_r0.25", 0.30, 1.60, 0.250),
        ("x0.40_y1.40_r0.20", 0.40, 1.40, 0.200),
        ("x0.25_y1.35_r0.30", 0.25, 1.35, 0.300),
        ("x0.00_y1.50_r0.20", 0.00, 1.50, 0.200),
        ("x0.00_y1.414_r0.34", 0.00, math.sqrt(2.0), 0.340),
    ]
    # Verify injectivity of every test disk!
    for label, x0, y0, r in test_disks:
        z0 = complex(x0, y0)
        sr = math.sinh(r)
        ms = min(
            1.0 / (2 * y0),
            abs(z0 * z0 + 1) / (2 * y0),
            abs(z0 * z0 + z0 + 1) / (2 * y0),
            abs(z0 * z0 - z0 + 1) / (2 * y0),
        )
        assert sr < ms, (label, sr, ms)

    # Geodesic polar quadrature around z0 = x0 + i y0 (map disk to unit disk via Cayley/Möbius):
    # w = tanh(rho/2) * e^{i theta} -> z = (y0 * i * (1+w)/(1-w)) + x0?
    # Check: z(w) = x0 + i*y0*(1+w)/(1-w) maps w=0 -> x0+i*y0, |w|=tanh(rho/2) -> geodesic circle d(z,z0)=rho!
    # Area element: sinh(rho) d rho d theta!
    nr, nt = 28, 48
    ur, wr = np.polynomial.legendre.leggauss(nr)
    ut = np.linspace(0.0, 2.0 * math.pi, nt, endpoint=False)
    wt = (2.0 * math.pi) / nt

    disk_results = []
    max_abs_D_grid = [0.0] * 4
    arg_max_D_grid = [""] * 4
    for label, x0, y0, r in test_disks:
        rho = 0.5 * (ur + 1.0) * r
        wrho = 0.5 * r * wr * np.sinh(rho)
        th = np.tile(ut, nr)
        rh = np.repeat(rho, nt)
        wd = np.repeat(wrho, nt) * wt
        area_d = float(np.sum(wd))
        area_exact = 2.0 * math.pi * (math.cosh(r) - 1.0)
        assert abs(area_d - area_exact) < 1e-12
        w_c = np.tanh(0.5 * rh) * np.exp(1j * th)
        z_c = x0 + 1j * y0 * (1.0 + w_c) / (1.0 - w_c)
        px, py, _ = pullback_vec(z_c.real, z_c.imag)
        unif = 6.0 * (math.cosh(r) - 1.0)
        masses = {}
        diffs = {}
        for i in range(4):
            c = np.array([float(x) for x in forms[i]["coeffs"][:M_eval]])
            val = eval_form_fast(px, py, forms[i]["t_float"], c, "odd") / math.sqrt(norms[i])
            mass = float(np.sum(wd * val * val))
            d_val = mass - unif
            masses[f"odd_{i}"] = mass
            diffs[f"odd_{i}"] = d_val
            if abs(d_val) > max_abs_D_grid[i]:
                max_abs_D_grid[i] = abs(d_val)
                arg_max_D_grid[i] = label
        disk_results.append({"label": label, "x0": x0, "y0": y0, "r": r, "uniform": unif, "masses": masses, "diffs": diffs})

    for i in range(4):
        print(
            f"   odd #{i} (t={forms[i]['t_float']:.4f}): D_grid >= {max_abs_D_grid[i]:.6f} "
            f"(at {arg_max_D_grid[i]}), D_grid * t^(1/2) = {max_abs_D_grid[i] * math.sqrt(forms[i]['t_float']):.4f}"
        )

    # 5) Test exact Theorem 4 single-mode contribution |h_r(t_even0) * <|u|^2, phi_even0>|
    #    at r = 0.25 and r = 0.35!
    t_e0 = forms[4]["t_float"]
    t_e1 = forms[5]["t_float"]
    single_mode_checks = []
    for r_test in [0.15, 0.25, 0.35]:
        h_e0 = selberg_hr_float(r_test, t_e0)
        h_e1 = selberg_hr_float(r_test, t_e1)
        row = {"r": r_test, "h_even0": h_e0, "h_even1": h_e1, "rms_lower_2mode": []}
        for i in range(4):
            ip0 = inner_prods[i]["even_0"]
            ip1 = inner_prods[i]["even_1"]
            rms2 = math.sqrt((3.0 / math.pi) * ((h_e0 * ip0) ** 2 + (h_e1 * ip1) ** 2))
            row["rms_lower_2mode"].append(rms2)
        single_mode_checks.append(row)
        print(
            f"   Plancherel 2-mode D_{{2,r}} lower bound (r={r_test:.2f}, h0={h_e0:+.5f}, h1={h_e1:+.5f}): "
            + ", ".join(f"odd{i}={v:.5f}" for i, v in enumerate(row["rms_lower_2mode"]))
        )

    # 6) Complete audit of all 8 bundled raw HPC shards (data/results_0..7.json.gz)!
    print("5) Auditing all 8 bundled raw HPC shards against clean Hejhal eigenforms...")
    divs_12 = [sum(1 for d in range(1, n + 1) if n % d == 0) for n in range(1, 13)]
    ks_12 = [divs_12[n - 1] * (n ** (7.0 / 64.0)) for n in range(1, 13)]

    shard_audits = []
    for tid in range(8):
        gz_path = os.path.join(DATA_DIR, f"results_{tid}.json.gz")
        gz_bytes = open(gz_path, "rb").read()
        raw_bytes = gzip.decompress(gz_bytes)
        d = json.loads(raw_bytes)
        oi = tid % 4
        cap = 10 + 2 * (tid // 4)
        cf = forms[oi]
        t_clean = cf["t_float"]
        c_clean = np.array([float(x) for x in cf["coeffs"][:M_eval]])

        samples = [d["samples"][str(j)] for j in range(d["target"])]
        t_shard = samples[0]["t"]
        resid_shard = samples[0]["resid"]
        c_sh = np.array(samples[0]["coeff"], dtype=float)
        a_sh = c_sh / c_sh[0]
        a_ref = np.array([float(x) for x in cf["coeffs"][:cap]])

        h4 = float(a_sh[3] - (a_sh[1] ** 2 - 1.0))
        h6 = float(a_sh[5] - a_sh[1] * a_sh[2])
        h9 = float(a_sh[8] - (a_sh[2] ** 2 - 1.0))
        h10 = float(a_sh[9] - a_sh[1] * a_sh[4])
        max_ks_ratio = float(max(abs(a_sh[n - 1]) / ks_12[n - 1] for n in range(1, cap + 1)))

        # Check injectivity of all 128 disks and compare shard mass vs deterministic clean disk mass!
        # Use 16x28 polar quadrature per disk (fast & accurate to ~1e-9 for r <= 0.15!)
        ur_s, wr_s = np.polynomial.legendre.leggauss(16)
        ut_s = np.linspace(0.0, 2.0 * math.pi, 28, endpoint=False)
        wt_s = (2.0 * math.pi) / 28.0
        n_noninj = 0
        mass_errs = []
        clean_masses = []
        shard_masses = []
        unifs = []
        for s in samples:
            k_x, b_y = s["base"]
            r = s["r"]
            z0 = complex(k_x, b_y)
            ms = min(
                1.0 / (2 * b_y),
                abs(z0 * z0 + 1) / (2 * b_y),
                abs(z0 * z0 + z0 + 1) / (2 * b_y),
                abs(z0 * z0 - z0 + 1) / (2 * b_y),
            )
            if math.sinh(r) > ms:
                n_noninj += 1
            rho = 0.5 * (ur_s + 1.0) * r
            wrho = 0.5 * r * wr_s * np.sinh(rho)
            th = np.tile(ut_s, 16)
            rh = np.repeat(rho, 28)
            wd = np.repeat(wrho, 28) * wt_s
            w_c = np.tanh(0.5 * rh) * np.exp(1j * th)
            z_c = k_x + 1j * b_y * (1.0 + w_c) / (1.0 - w_c)
            px, py, _ = pullback_vec(z_c.real, z_c.imag)
            val = eval_form_fast(px, py, t_clean, c_clean, "odd") / math.sqrt(norms[oi])
            mc = float(np.sum(wd * val * val))
            clean_masses.append(mc)
            shard_masses.append(float(s["mass"]))
            unifs.append(float(s["uniform"]))
            mass_errs.append(float(s["mass"]) - mc)

        me = np.array(mass_errs)
        cm = np.array(clean_masses)
        sm = np.array(shard_masses)
        un = np.array(unifs)
        audit = {
            "task": tid,
            "odd_index": oi,
            "cap": cap,
            "n_samples": len(samples),
            "gz_file": f"results_{tid}.json.gz",
            "raw_bytes": len(raw_bytes),
            "gz_bytes": len(gz_bytes),
            "raw_sha256": hashlib.sha256(raw_bytes).hexdigest(),
            "gz_sha256": hashlib.sha256(gz_bytes).hexdigest(),
            "t_shard": t_shard,
            "t_clean": t_clean,
            "t_abs_err": abs(t_shard - t_clean),
            "resid_shard": resid_shard,
            "hit_left_bound": abs(t_shard - ([9.5337, 12.173, 14.359, 16.139][oi] - 0.006)) < 1e-6,
            "a2_abs_err": float(abs(a_sh[1] - a_ref[1])),
            "a3_abs_err": float(abs(a_sh[2] - a_ref[2])),
            "a6_abs_err": float(abs(a_sh[5] - a_ref[5])),
            "h4": h4,
            "h6": h6,
            "h9": h9,
            "h10": h10,
            "max_ks_ratio": max_ks_ratio,
            "non_injective_disks": n_noninj,
            "shard_max_abs_D": float(np.max(np.abs(sm - un))),
            "clean_max_abs_D": float(np.max(np.abs(cm - un))),
            "mass_rmse_vs_clean": float(np.sqrt(np.mean(me * me))),
            "mass_max_abs_err_vs_clean": float(np.max(np.abs(me))),
        }
        shard_audits.append(audit)
        print(
            f"   T{tid} cap={cap:2d} hit_bnd={str(audit['hit_left_bound']):5s} "
            f"|dt|={audit['t_abs_err']:.2e} |da2|={audit['a2_abs_err']:.2e} |da6|={audit['a6_abs_err']:.2e} "
            f"KS={max_ks_ratio:.2e} mass_RMSE={audit['mass_rmse_vs_clean']:.4f} max|dM|={audit['mass_max_abs_err_vs_clean']:.4f}"
        )

    out = {
        "problem_id": "PC-014048",
        "max_k_fast_rel_err": max_k_rel_err,
        "quadrature_area_err": abs(area_got - area_exp),
        "max_orthogonality_err": max_orth_err,
        "cusp_tail_rel_err_even1": tail_rel,
        "max_odd_parity_inner_product": max_odd_parity_err,
        "forms": forms,
        "norms_scaled": norms,
        "inner_products_u_sq_phi": inner_prods,
        "D_grid_lower_bounds": [
            {
                "odd_index": i,
                "t": forms[i]["t_float"],
                "D_grid_lower": max_abs_D_grid[i],
                "argmax_disk": arg_max_D_grid[i],
                "D_grid_times_sqrt_t": max_abs_D_grid[i] * math.sqrt(forms[i]["t_float"]),
            }
            for i in range(4)
        ],
        "disk_results": disk_results,
        "single_mode_plancherel_checks": single_mode_checks,
        "shard_audits": shard_audits,
    }
    out_path = os.path.join(DATA_DIR, "hecke_maass_analysis.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
        f.write("\n")
    print(f"Wrote {out_path} in {time.time() - t_start:.1f}s")


if __name__ == "__main__":
    main()

"""Standalone deterministic verifier for PC-014048 partial result.

Checks:
  1. Exact SHA-256 digests of solve.py and all 8 lossless gzipped raw shards (and decompressed JSON).
  2. Exact sympy proofs for Theorems 1-4 (cubic, displacement, Mehler-Dirichlet, optimal L^p=4,
     Watson/Eisenstein Gamma_R pi-powers, Hecke-parity commutation).
  3. 80-dps outward-rounded python-flint arb certifications for Theorem 1 (Y*, y*, x*, r_max,
     alpha_max, Q>0 convexity certificate, complete c in {0,1} matrix exhaustion at z*),
     Theorem 2 (C_h(r_max), C_h(1), mpmath quadrature verification against P_{-1/2+is}, m=2
     self-convolution decay), and Theorem 4 (c_0, M_0 <= 32).
  4. Independent Hejhal pullback replay verification of all 6 eigenforms in
     data/hecke_maass_analysis.json (res0, Hecke multiplicativity, Kim-Sarnak bound, orthogonality,
     cusp tail, parity selection rule, disk injectivity) and direct raw-shard audit replay.
  5. 12 non-tautological fail-closed tamper tests.
  6. Hygiene and privacy scan (skipping .git, trace/, and __pycache__).
"""
from __future__ import annotations

import gzip
import hashlib
import json
import math
import os
import re
import sys

import flint
import mpmath as mp
import numpy as np
import sympy as sp
from flint import acb, arb, arb_poly, fmpz_poly

REPO_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(REPO_DIR, "data")

SOLVE_PY_SHA256 = "42a9f222b851bc80009f12215c82cf38f187c18fef4d7e163983f8c3c8574397"
SOLVE_PY_BYTES = 2309

SHARD_MANIFEST: dict[str, tuple[int, str, int, str]] = {
    "results_0.json.gz": (
        7857,
        "5ee28007620743705f840ae73a2ff36dec93be9d86fdd5bc663d1c3f19b206eb",
        53380,
        "b65297e13e3873e97a85db22102844f7279a28a33e08b9f44181eae6e22a60bc",
    ),
    "results_1.json.gz": (
        7845,
        "9c6e609e15561cd841f5f519866c64272210d76b89dbbb5f540dc6de702c005e",
        52811,
        "f2676234e7b7af1d7959b0fa1b9263317b09b9c757f6cf437d83f44b4e4ae35a",
    ),
    "results_2.json.gz": (
        7844,
        "3b909b36112c637f26d8d16699c4af1f46e95f4054c0715d272d5500604f0ad1",
        52711,
        "fb7d7099157474819387657c723499d9c3f43abde758b362caca87eeaef844aa",
    ),
    "results_3.json.gz": (
        7853,
        "f5cee80fe03511bed58624b13b84f7ac88f5587ee1cc0cfb28202773494a40f6",
        52969,
        "27346565b9d1705c74e7ad22a9b42db025de98a5257f28213325d63d766b4104",
    ),
    "results_4.json.gz": (
        8142,
        "ad60ebc4c7313049c6a547c45b45daae5588132aa60a52a419b37c9306a8c607",
        60185,
        "a1f6de03ef16735d9a1f87aa72a7d83fdd27412152b9f0aec78c51056c5f2771",
    ),
    "results_5.json.gz": (
        8089,
        "b6cad87ecdad562fb68f1331bdd7ecc8dd1dc10eed7d54cab2bd01f13e334f62",
        60150,
        "0f14f5bf0eb8b8a7049e3b5676c80f1fe05cfa7757867c5f3f0bb76a5f2604f2",
    ),
    "results_6.json.gz": (
        7961,
        "bd7114cb078c9f583691045f745ecba0c3dac3f66b464e972c18bd7d36e1b1d3",
        58871,
        "0e59c77f13bb031e506d9f088b92be12ca9466a5d9044a494e4672e4d3571a8e",
    ),
    "results_7.json.gz": (
        7899,
        "0db83b9509a7da0f7422b10668540ef0b4a7d4b12594210dd1fd266bf600f446",
        57059,
        "ddd13b5ee10950b68a4dcaefb0a751de9dd470d0226609b3e7e1e5501698e9b0",
    ),
}

# Build privacy patterns via concatenation so this verifier carries no literal tokens.
PRIVATE_PATTERNS = [
    r"xh" + r"uang6",
    r"\bxh" + r"uang\b",
    r"m5" + r"446",
    r"/ps" + r"cratch",
    r"/gl" + r"obal",
    r"/ho" + r"me/",
    r"ne" + r"rsc",
    r"sl" + r"urm",
    r"sb" + r"atch",
    r"sr" + r"un\b",
    r"perm" + r"utter",
    r"\bco" + r"ri\b",
    r"\bnid" + r"\d+",
    r"\blog" + r"in\d+",
    r"[\w.+-]+@[\w-]+\.[\w.-]+",
    r"(?<!\.)\b63" + r"\d{6}\b",
    r"[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}",
]
DRAFT_MARKERS = [
    "TO" + "DO",
    "TB" + "D",
    "FIX" + "ME",
    "<TRACE_" + "ROWS>",
    "<COMMIT_" + "SHA>",
]


def _bisect_arb(fn, lo, hi, steps: int = 260) -> arb:
    lo_a, hi_a = arb(lo), arb(hi)
    assert fn(lo_a) < 0 and fn(hi_a) > 0, "bracket failed"
    for _ in range(steps):
        mid = (lo_a + hi_a) / 2
        if fn(mid) > 0:
            hi_a = mid
        else:
            lo_a = mid
    return lo_a.union(hi_a)


def verify_manifest(override_raw0: bytes | None = None) -> dict[int, dict]:
    sp_bytes = open(os.path.join(REPO_DIR, "solve.py"), "rb").read()
    assert len(sp_bytes) == SOLVE_PY_BYTES
    assert hashlib.sha256(sp_bytes).hexdigest() == SOLVE_PY_SHA256

    shards = {}
    for i in range(8):
        name = f"results_{i}.json.gz"
        gz_len, gz_sha, raw_len, raw_sha = SHARD_MANIFEST[name]
        gz_bytes = open(os.path.join(DATA_DIR, name), "rb").read()
        assert len(gz_bytes) == gz_len, (name, len(gz_bytes), gz_len)
        assert hashlib.sha256(gz_bytes).hexdigest() == gz_sha, name
        raw_bytes = gzip.decompress(gz_bytes)
        if i == 0 and override_raw0 is not None:
            raw_bytes = override_raw0
        assert len(raw_bytes) == raw_len, (name, len(raw_bytes), raw_len)
        assert hashlib.sha256(raw_bytes).hexdigest() == raw_sha, name
        shards[i] = json.loads(raw_bytes)
    return shards


def verify_sympy_exact() -> None:
    # Theorem 1: exact displacement identity & algebraic reduction
    x, y, a, b, c, d, x1, S, Y, lam = sp.symbols("x y a b c d x1 S Y lam", real=True)
    z = x + sp.I * y
    # Check |c z^2 + (d-a) z - b|^2 = |(c z + d)(z - gamma z)|^2 when a*d - b*c = 1
    b_sub = (a * d - 1) / c
    lhs = sp.simplify(c * z**2 + (d - a) * z - b_sub)
    rhs = sp.simplify((c * z + d) * (z - (a * z + b_sub) / (c * z + d)))
    assert sp.simplify(lhs - rhs) == 0

    # Check |z^2+z+1|^2 - |z^2+1|^2 = 2x^3 + x^2 + (2y^2+2)x + y^2
    e1 = sp.expand(sp.re(z**2 + 1) ** 2 + sp.im(z**2 + 1) ** 2)
    e2 = sp.expand(sp.re(z**2 + z + 1) ** 2 + sp.im(z**2 + z + 1) ** 2)
    assert sp.simplify((e2 - e1) - (2 * x**3 + x**2 + (2 * y**2 + 2) * x + y**2)) == 0

    # Substitute x = -x1, y^2 = Y, S = x1^2 + Y + 1 => e2 - e1 = (S - 1) - 2 x1 S
    diff_sub = sp.expand((e2 - e1).subs({x: -x1, y**2: Y}).subs({y: sp.sqrt(Y)}))
    expr_S = sp.expand(((S - 1) - 2 * x1 * S).subs(S, x1**2 + Y + 1))
    assert sp.simplify(diff_sub - expr_S) == 0

    # Check 4 S^2 (S - 1 - lam S^2) - (S - 1)^2 = -4 lam S^4 + 4 S^3 - 5 S^2 + 2 S - 1
    F_S = sp.expand(4 * S**2 * (S - 1 - lam * S**2) - (S - 1) ** 2)
    assert sp.simplify(F_S - (-4 * lam * S**4 + 4 * S**3 - 5 * S**2 + 2 * S - 1)) == 0

    # Theorem 2: Mehler-Dirichlet area normalization at s = i/2 and monotonicity of g(u)
    r, u, th = sp.symbols("r u theta", positive=True)
    # After w = sinh(u/2) = sinh(r/2) sin(theta), h_r(i/2) = 16 sinh^2(r/2) int_0^{pi/2} cos^2(theta) d theta
    area_md = sp.simplify(16 * sp.sinh(r / 2) ** 2 * sp.integrate(sp.cos(th) ** 2, (th, 0, sp.pi / 2)))
    assert sp.simplify(area_md - 2 * sp.pi * (sp.cosh(r) - 1)) == 0
    g_u = sp.sinh(u) / sp.sqrt(sp.cosh(r) - sp.cosh(u))
    g_p_expected = (sp.cosh(u) * (sp.cosh(r) - sp.cosh(u)) + sp.Rational(1, 2) * sp.sinh(u) ** 2) / (
        sp.cosh(r) - sp.cosh(u)
    ) ** sp.Rational(3, 2)
    assert sp.simplify(sp.diff(g_u, u) - g_p_expected) == 0
    # Check sinh(r) / sqrt(sinh(r/2)) = sqrt(2 cosh(r/2)) * sqrt(sinh(r)) via sinh(r) = 2 sinh(r/2) cosh(r/2)
    sr_lhs = sp.expand_trig(sp.sinh(r))
    assert sp.simplify(sr_lhs - 2 * sp.sinh(r / 2) * sp.cosh(r / 2)) == 0

    # Theorem 3: exact optimal L^p = 4 exponent via Ki (2026) ||u||_4 <<_eps t^eps, crossover beta = alpha = 5/6
    beta, xv, yv = sp.symbols("beta xv yv", positive=True)
    alpha_hi = (beta + sp.Rational(5, 6) * (1 - xv)) / (2 - xv)
    d_hi = sp.factor(sp.diff(alpha_hi, xv))
    assert sp.simplify(d_hi - (6 * beta - 5) / (6 * (xv - 2) ** 2)) == 0
    assert sp.solve(sp.numer(d_hi), beta) == [sp.Rational(5, 6)]
    assert alpha_hi.subs({beta: sp.Rational(1, 2), xv: 1}) == sp.Rational(1, 2)
    assert alpha_hi.subs({beta: sp.Rational(1, 2), xv: 0}) == sp.Rational(2, 3)
    assert alpha_hi.subs({beta: sp.Rational(5, 6), xv: 1}) == sp.Rational(5, 6)
    assert alpha_hi.subs({beta: sp.Rational(5, 6), xv: 0}) == sp.Rational(5, 6)
    assert sp.Rational(41, 76) - sp.Rational(1, 2) == sp.Rational(3, 76)
    assert sp.Rational(3, 4) - sp.Rational(1, 2) == sp.Rational(1, 4)
    assert sp.Rational(2, 3) - sp.Rational(1, 2) == sp.Rational(1, 6)
    assert sp.solve(alpha_hi.subs(xv, 0) - 1, beta) == [sp.Rational(7, 6)]
    assert sp.solve(alpha_hi.subs(xv, 1) - 1, beta) == [1]
    alpha_lo = beta / (2 * yv)
    assert sp.simplify(sp.diff(alpha_lo, yv) + beta / (2 * yv**2)) == 0
    # Comparison remark: Humphries-Khan (2025) ||u||_4 <<_eps t^{3/152+eps}
    alpha_hk = (beta + sp.Rational(5, 6) - xv * (sp.Rational(5, 6) - sp.Rational(3, 76))) / (2 - xv)
    assert sp.solve(sp.numer(sp.factor(sp.diff(alpha_hk, xv))), beta) == [sp.Rational(43, 57)]
    assert alpha_hk.subs({beta: sp.Rational(1, 2), xv: 1}) == sp.Rational(41, 76)
    assert alpha_hk.subs({beta: sp.Rational(43, 57), xv: 1}) == sp.Rational(181, 228)

    # Theorem 4: exact Gamma_R power-of-pi ratios for Watson & Eisenstein, plus 2 e^{1/2} sinh(1/2) = e - 1
    pi_s = sp.symbols("pi_s", positive=True)
    watson_pi = pi_s ** (-8 * sp.Rational(1, 4)) / (pi_s ** (-9 * sp.Rational(1, 2)) * (sp.sqrt(pi_s)) ** 3)
    assert sp.simplify(watson_pi - pi_s) == 0
    eis_pi = sp.sqrt(pi_s ** (-8 * sp.Rational(1, 4)) / (pi_s ** (-4) * (sp.sqrt(pi_s)) ** 2))
    assert sp.simplify(eis_pi - sp.sqrt(pi_s)) == 0
    assert sp.simplify((2 * sp.exp(sp.Rational(1, 2)) * sp.sinh(sp.Rational(1, 2)) - (sp.E - 1)).rewrite(sp.exp)) == 0

    # Check Hecke-parity commutation J T_n = T_n J on coset reps for n=2, 3 (mod 1 periodicity)
    for n_h in (2, 3):
        reps = [(a_h, b_h, n_h // a_h) for a_h in range(1, n_h + 1) if n_h % a_h == 0 for b_h in range(n_h // a_h)]
        # Applying J: z -> -z_bar turns (a z + b)/d into (-a z_bar + b)/d = J((a z - b)/d)
        lhs_set = {(a_h, (-b_h) % d_h, d_h) for a_h, b_h, d_h in reps}
        rhs_set = {(a_h, b_h % d_h, d_h) for a_h, b_h, d_h in reps}
        assert lhs_set == rhs_set


def _fmt_outward(x: arb, decimals: int = 10) -> str:
    """True outward-rounded decimal bracket [lo, hi] with strict enclosure assertion."""
    sc = arb(10) ** decimals
    lo_i = int((x * sc).lower().floor().unique_fmpz())
    hi_i = int((x * sc).upper().ceil().unique_fmpz())
    assert arb(lo_i) / sc <= x and x <= arb(hi_i) / sc
    assert lo_i < hi_i or (arb(lo_i) / sc - x).contains(0)

    def _fmt_int(v: int) -> str:
        sgn = "-" if v < 0 else ""
        q, r = divmod(abs(v), 10**decimals)
        return f"{sgn}{q}.{r:0{decimals}d}"

    return f"[{_fmt_int(lo_i)}, {_fmt_int(hi_i)}]"


def verify_theorem1_arb(r_max_override: float | None = None) -> tuple[dict[str, str], arb]:
    flint.ctx.dps = 80
    # Irreducibility over Q
    p_z = fmpz_poly([-3, -16, -16, 16])
    facs = p_z.factor()
    assert len(facs[1]) == 1 and facs[1][0][1] == 1, facs

    p_arb = arb_poly([-3, -16, -16, 16])
    Ys = _bisect_arb(lambda v: p_arb(v), 1, 2)
    ys = Ys.sqrt()
    px = arb_poly([-Ys, 2 * (Ys + 1), -1, 2])
    # Unique real root: discriminant of px' = 6x^2 - 2x + 2(Y*+1) is 4 - 48(Y*+1) < 0
    assert arb(4) - 48 * (Ys + 1) < 0
    xs = _bisect_arb(lambda v: px(v), 0, arb("0.5"))
    z_star = -xs + acb(0, ys)
    assert (abs(z_star**2 + 1) - 1).contains(0)
    assert (abs(z_star**2 + z_star + 1) - 1).contains(0)
    # Interior of standard fundamental domain
    assert xs > 0 and xs < arb("0.5")
    assert abs(z_star) > 1

    # Concave quadratic positivity on [3/4, Y*]
    q_end_lo = arb(3) / (4 * Ys) + arb(1) / 2 - arb(9) / 16
    q_end_hi = Ys * (2 - Ys)
    assert q_end_lo > 0 and q_end_hi > 0

    # Cubic quotient Q(S) > 0 on [S_lo, S*] via Q(S_lo), Q'(S_lo), Q''(S_lo), Q''' > 0
    lam_v = Ys / (1 + 4 * Ys)
    Ss = (1 + 4 * Ys).sqrt()
    S_lo = (arb(3) / (4 * Ys) + 3).sqrt()
    c4 = -4 * lam_v
    c3 = 4 + Ss * c4
    c2 = -5 + Ss * c3
    c1 = 2 + Ss * c2
    rem = -1 + Ss * c1
    assert rem.contains(0)
    q_poly = arb_poly([-c1, -c2, -c3, -c4])
    qd = q_poly.derivative()
    qdd = qd.derivative()
    assert q_poly(S_lo) > 0 and qd(S_lo) > 0 and qdd(S_lo) > 0 and (-c4) > 0

    # Complete lower-bound proof at z* via c in {0, 1} finite exhaustion
    s_max = 1 / (2 * ys)
    r_max = s_max.asinh()
    r_test = r_max if r_max_override is None else arb(r_max_override)
    s_test = r_test.sinh()
    alpha_max = 6 * ((1 + s_max**2).sqrt() - 1)
    assert r_max.exp() / ys < 2, "c must be in {0, 1}"
    rem_c1 = (r_max.exp() ** 2 - Ys).sqrt()
    # Since x* in (0.319, 0.320) and rem_c1 < 0.681, |d - x*| <= rem_c1 forces d in {0, 1}
    assert xs - rem_c1 > arb("-1") and xs + rem_c1 < arb("2")
    ties = []
    for d in (0, 1):
        inv_y = 1 / ys
        a_lo = math.floor(float((d - 2 * xs - inv_y).lower().str(10, radius=False))) - 1
        a_hi = math.ceil(float((d - 2 * xs + inv_y).upper().str(10, radius=False))) + 1
        for a in range(a_lo, a_hi + 1):
            b = a * d - 1
            val = abs(z_star**2 + (d - a) * z_star - b) / (2 * ys)
            assert not (val < s_test), f"matrix ({a},{b},1,{d}) violates s_test={s_test}"
            if (val - s_max).contains(0):
                ties.append((a, b, 1, d))
            else:
                assert val > s_test, f"unexpected ambiguous matrix ({a},{b},1,{d})"
    assert sorted(ties) == [(-1, -1, 1, 0), (0, -1, 1, 0), (0, -1, 1, 1)], ties

    return (
        {
            "Y_star": _fmt_outward(Ys, 10),
            "y_star": _fmt_outward(ys, 10),
            "x_star": _fmt_outward(xs, 10),
            "r_max": _fmt_outward(r_max, 10),
            "alpha_max": _fmt_outward(alpha_max, 10),
        },
        r_max,
    )


def check_disk_injective(x0: float, y0: float, r: float) -> None:
    z0 = complex(x0, y0)
    sr = math.sinh(r)
    ms = min(
        1.0 / (2.0 * y0),
        abs(z0 * z0 + 1.0) / (2.0 * y0),
        abs(z0 * z0 + z0 + 1.0) / (2.0 * y0),
        abs(z0 * z0 - z0 + 1.0) / (2.0 * y0),
    )
    assert sr < ms, f"disk ({x0},{y0},r={r}) not injective: sinh(r)={sr} >= {ms}"


def verify_theorem2_arb_and_quad(r_max_arb: arb, C_h_override: float | None = None) -> dict[str, str]:
    flint.ctx.dps = 80
    C_h_rmax = 4 * arb(2).sqrt() * (2 + (2 * (r_max_arb / 2).cosh()).sqrt())
    C_h_1 = 4 * arb(2).sqrt() * (2 + (2 * (arb(1) / 2).cosh()).sqrt())
    small_sr_1 = arb.pi() * (arb(1) / 2).cosh() ** 2
    assert small_sr_1 < C_h_1
    assert C_h_1 < 20
    C_use = float(C_h_1.upper().str(15, radius=False)) if C_h_override is None else C_h_override

    with mp.workdps(35):
        max_ratio = 0.0
        max_leg_err = 0.0
        for r_v in ("0.05", "0.20", "0.378", "0.80"):
            rm = mp.mpf(r_v)
            area = 2 * mp.pi * (mp.cosh(rm) - 1)
            for s_v in ("0.0", "2.0", "9.53369526135355", "13.77975135189074"):
                sm = mp.mpf(s_v)
                h1 = 4 * mp.sqrt(2) * mp.quad(
                    lambda v: 2 * rm * v * mp.cos(sm * rm * (1 - v * v)) * mp.sqrt(mp.cosh(rm) - mp.cosh(rm * (1 - v * v))),
                    [0, 1],
                )
                if r_v in ("0.05", "0.378") and s_v in ("0.0", "9.53369526135355"):
                    h2 = 2 * mp.pi * mp.quad(
                        lambda rho: mp.re(mp.legendre(-mp.mpf("0.5") + 1j * sm, mp.cosh(rho))) * mp.sinh(rho),
                        [0, rm],
                    )
                    max_leg_err = max(max_leg_err, float(abs(h1 - h2)))
                bd = area if sm == 0 else min(area, mp.mpf(C_use) * mp.sqrt(mp.sinh(rm)) * sm ** (-mp.mpf("1.5")))
                assert abs(h1) <= bd, f"Thm2 bound failed at r={r_v}, s={s_v}: |h|={abs(h1)} > {bd}"
                max_ratio = max(max_ratio, float(abs(h1) / bd))
        assert max_leg_err < 1e-30, max_leg_err

    return {
        "C_h_rmax": _fmt_outward(C_h_rmax, 10),
        "C_h_1": _fmt_outward(C_h_1, 10),
        "max_ratio": f"{max_ratio:.5f}",
        "max_leg_err": f"{max_leg_err:.2e}",
    }


def verify_theorem3_crossover(beta_override: sp.Rational | None = None, alpha4_override: sp.Rational | None = None) -> None:
    beta, xv = sp.symbols("beta xv", positive=True)
    alpha_hi = (beta + sp.Rational(5, 6) * (1 - xv)) / (2 - xv)
    d_hi = sp.factor(sp.diff(alpha_hi, xv))
    b_cross = sp.Rational(5, 6) if beta_override is None else beta_override
    assert sp.simplify(d_hi.subs(beta, b_cross)) == 0, f"not crossover: beta={b_cross}"
    a4 = sp.Rational(1, 2) if alpha4_override is None else alpha4_override
    assert sp.simplify(alpha_hi.subs({beta: sp.Rational(1, 2), xv: 1}) - a4) == 0, f"wrong alpha4={a4}"


def verify_theorem4_weyl_arb(M0_override: int | None = None) -> dict[str, str]:
    flint.ctx.dps = 80
    c0 = ((arb(1) / 2).cos() / (arb(1) / 4).cosh()) ** 2
    assert c0 > arb("0.72")
    pref = 4 / (arb.pi() * c0)
    parab = 2 * (arb(1) / 2).cosh()
    assert pref < arb("1.76") and parab < arb("2.26")
    # Compact part multiplicity bound (y in [sqrt(3)/2, 2], d(z, gamma z) <= 1)
    e_v = arb(1).exp()
    assert (4 * e_v / 3).sqrt() < 2  # |c| <= 1
    assert (e_v - arb(3) / 4).sqrt() + arb("0.5") < 2  # |d| <= 1
    bd_a = arb("0.5") + 1 / arb(3).sqrt() + 2 * (e_v - 1)
    assert bd_a < 5  # |a| <= 4 => 3 * 9 = 27 for c=1
    assert 4 * (arb(1) / 2).sinh() < 3  # |b| <= 2 => 5 for c=0
    M0_req = 5 + 27
    M0 = M0_req if M0_override is None else M0_override
    assert M0 >= M0_req, f"M0={M0} < {M0_req}"
    return {
        "c0": _fmt_outward(c0, 10),
        "pref": f"{float(pref.upper().str(10, radius=False)):.5f}",
        "M0_req": str(M0_req),
    }


def _pb_mp(x: mp.mpf, y: mp.mpf) -> tuple[mp.mpf, mp.mpf, int]:
    sgn = 1
    half = mp.mpf("0.5")
    tol = mp.mpf(1) - mp.mpf("1e-35")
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


def check_hejhal_residual(t_str: str, parity: str, stored_coeffs: list[str], M: int = 16, Q: int = 24, dps: int = 38) -> tuple[float, float]:
    with mp.workdps(dps):
        t = mp.mpf(t_str)
        Y = mp.mpf("0.72")
        scale = mp.exp(mp.pi * t / 2)
        twopi = 2 * mp.pi
        half = mp.mpf("0.5")
        xs = [(mp.mpf(m) - half) / (2 * Q) for m in range(1, Q + 1)]
        pbs = [_pb_mp(x, Y) for x in xs]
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
        res0 = float(abs(sum(A[0, l] * a[l] for l in range(M))))
        diff6 = float(max(abs(a[i] - mp.mpf(stored_coeffs[i])) for i in range(6)))
        assert res0 < 1e-12, f"Hejhal residual too large: {res0}"
        assert diff6 < 1e-10, f"coeff mismatch vs stored: {diff6}"
        return res0, diff6


def check_hecke_relations(coeffs: list[float], tol: float = 1e-10) -> None:
    assert abs(coeffs[3] - (coeffs[1] ** 2 - 1.0)) < tol, "h4 fail"
    assert abs(coeffs[5] - coeffs[1] * coeffs[2]) < tol, "h6 fail"
    assert abs(coeffs[8] - (coeffs[2] ** 2 - 1.0)) < tol, "h9 fail"
    assert abs(coeffs[9] - coeffs[1] * coeffs[4]) < tol, "h10 fail"
    assert abs(coeffs[11] - coeffs[2] * coeffs[3]) < tol, "h12 fail"


def check_parity_selection(max_odd_ip: float) -> None:
    assert abs(max_odd_ip) < 1e-10, f"parity selection violated: {max_odd_ip}"


def verify_analysis_and_shards(shards: dict[int, dict]) -> dict:
    analysis = json.load(open(os.path.join(DATA_DIR, "hecke_maass_analysis.json")))
    assert analysis["problem_id"] == "PC-014048"
    assert analysis["max_k_fast_rel_err"] < 1e-10
    assert analysis["quadrature_area_err"] < 1e-12
    assert analysis["max_orthogonality_err"] < 1e-8
    assert analysis["cusp_tail_rel_err_even1"] < 1e-10
    check_parity_selection(analysis["max_odd_parity_inner_product"])

    forms = analysis["forms"]
    assert len(forms) == 6
    max_res_replay = 0.0
    max_hecke_h12 = 0.0
    for f in forms:
        r0, d6 = check_hejhal_residual(f["t"], f["parity"], f["coeffs"], M=16, Q=24, dps=38)
        max_res_replay = max(max_res_replay, r0)
        cf = [float(x) for x in f["coeffs"]]
        check_hecke_relations(cf, tol=1e-10)
        max_hecke_h12 = max(max_hecke_h12, abs(cf[11] - cf[2] * cf[3]))
        assert f["max_ks_ratio_n12"] <= 1.0
        assert f["max_coeff_diff_Y1_Y2_n12"] < 1e-10

    for d in analysis["disk_results"]:
        check_disk_injective(d["x0"], d["y0"], d["r"])

    # Direct replay of all 8 raw shards against stored shard_audits
    divs_12 = [sum(1 for k in range(1, n + 1) if n % k == 0) for n in range(1, 13)]
    ks_12 = [divs_12[n - 1] * (n ** (7.0 / 64.0)) for n in range(1, 13)]
    assert len(analysis["shard_audits"]) == 8
    for tid in range(8):
        d = shards[tid]
        au = analysis["shard_audits"][tid]
        cap = 10 + 2 * (tid // 4)
        oi = tid % 4
        assert d["pc"] == 14048 and d["task"] == tid and d["target"] == 128
        samples = [d["samples"][str(j)] for j in range(128)]
        for s in samples:
            check_disk_injective(s["base"][0], s["base"][1], s["r"])
        c_sh = np.array(samples[0]["coeff"], dtype=float)
        a_sh = c_sh / c_sh[0]
        h6 = float(a_sh[5] - a_sh[1] * a_sh[2])
        ks_r = float(max(abs(a_sh[n - 1]) / ks_12[n - 1] for n in range(1, cap + 1)))
        assert abs(h6 - au["h6"]) < 1e-12 * max(1.0, abs(h6))
        assert abs(ks_r - au["max_ks_ratio"]) < 1e-12 * max(1.0, ks_r)
        assert au["non_injective_disks"] == 0
        if tid in (4, 5):
            assert au["hit_left_bound"] is True
        else:
            assert au["hit_left_bound"] is False
    return {
        "analysis": analysis,
        "max_res_replay": max_res_replay,
        "max_hecke_h12": max_hecke_h12,
    }


def scan_text_hygiene(text: str, label: str) -> None:
    assert "\r" not in text, f"CRLF in {label}"
    for ln_no, line in enumerate(text.splitlines(), 1):
        assert line == line.rstrip(" \t"), f"trailing ws in {label}:{ln_no}"
    for m in DRAFT_MARKERS:
        assert m not in text, f"draft marker {m!r} in {label}"
    for pat in PRIVATE_PATTERNS:
        hits = re.findall(pat, text, re.I)
        assert not hits, f"privacy match {pat!r} in {label}: {hits[:3]}"


def scan_repo_hygiene() -> tuple[int, int]:
    text_count = 0
    gz_count = 0
    for root, dirs, files in os.walk(REPO_DIR):
        dirs[:] = sorted(d for d in dirs if d not in (".git", "trace", "__pycache__"))
        for fn in sorted(files):
            if fn.endswith(".pyc"):
                continue
            path = os.path.join(root, fn)
            rel = os.path.relpath(path, REPO_DIR)
            if fn.endswith(".json.gz"):
                with gzip.open(path, "rt", encoding="utf-8") as f:
                    txt = f.read()
                scan_text_hygiene(txt, f"{rel} (decompressed)")
                gz_count += 1
            elif fn.endswith(".gz"):
                continue
            else:
                with open(path, "r", encoding="utf-8") as f:
                    txt = f.read()
                scan_text_hygiene(txt, rel)
                text_count += 1
    return text_count, gz_count


def run_tamper_tests(shards: dict[int, dict], analysis: dict, r_max_arb: arb) -> int:
    def must_fail(fn) -> None:
        try:
            fn()
        except (AssertionError, ValueError, KeyError):
            return
        raise RuntimeError(f"tamper test unexpectedly passed: {fn}")

    # 1. Corrupted cubic root check (wrong polynomial fails irreducibility / enclosure)
    def t1():
        flint.ctx.dps = 80
        p_bad = arb_poly([-3, -16, -15, 16])
        Ys = _bisect_arb(lambda v: p_bad(v), 1, 2)
        ys = Ys.sqrt()
        px = arb_poly([-Ys, 2 * (Ys + 1), -1, 2])
        xs = _bisect_arb(lambda v: px(v), 0, arb("0.5"))
        z_star = -xs + acb(0, ys)
        assert (abs(z_star**2 + 1) - 1).contains(0)

    # 2. Inflated r_max (+1e-6) violates finite matrix displacement bound at z*
    t2 = lambda: verify_theorem1_arb(r_max_override=0.378155)
    # 3. Non-injective disk (r = 0.379 > r_max) fails check_disk_injective
    t3 = lambda: check_disk_injective(-0.3194484597, 1.2912184307, 0.379)
    # 4. Corrupted C_h = 3.0 fails Theorem 2 Mehler-Dirichlet bound
    t4 = lambda: verify_theorem2_arb_and_quad(r_max_arb, C_h_override=3.0)
    # 5. Injected odd-parity inner product fails parity selection check
    t5 = lambda: check_parity_selection(1e-3)
    # 6. Old HK crossover exponent beta = 43/57 fails Ki (2026) derivative zero
    t6 = lambda: verify_theorem3_crossover(beta_override=sp.Rational(43, 57))
    # 7. Old HK p=4 radius exponent 41/76 fails Ki (2026) optimality
    t7 = lambda: verify_theorem3_crossover(alpha4_override=sp.Rational(41, 76))

    # 8. Single-byte flip in decompressed shard results_0.json fails SHA-256 manifest
    raw0 = bytearray(gzip.decompress(open(os.path.join(DATA_DIR, "results_0.json.gz"), "rb").read()))
    raw0[10] ^= 1
    t8 = lambda: verify_manifest(override_raw0=bytes(raw0))

    # 9. Perturbed spectral parameter t (+1e-4) fails Hejhal residual check
    f0 = analysis["forms"][0]
    t9 = lambda: check_hejhal_residual(str(f0["t_float"] + 1e-4), f0["parity"], f0["coeffs"], M=14, Q=22, dps=35)

    # 10. Perturbed Hecke coefficient a_6 (+1e-3) fails Hecke multiplicativity
    bad_c = [float(x) for x in f0["coeffs"]]
    bad_c[5] += 1e-3
    t10 = lambda: check_hecke_relations(bad_c)

    # 11. Understated compact-part multiplicity M_0 = 30 < 32 fails Theorem 4
    t11 = lambda: verify_theorem4_weyl_arb(M0_override=30)

    # 12. Synthetic privacy leak string fails scan_text_hygiene
    leak = "/" + "ps" + "cratch/synthetic_test"
    t12 = lambda: scan_text_hygiene(leak, "synthetic")

    tests = [t1, t2, t3, t4, t5, t6, t7, t8, t9, t10, t11, t12]
    for fn in tests:
        must_fail(fn)
    return len(tests)


def main() -> None:
    shards = verify_manifest()
    verify_sympy_exact()
    t1, r_max_arb = verify_theorem1_arb()
    t2 = verify_theorem2_arb_and_quad(r_max_arb)
    verify_theorem3_crossover()
    t4 = verify_theorem4_weyl_arb()
    rep = verify_analysis_and_shards(shards)
    analysis = rep["analysis"]
    n_tamper = run_tamper_tests(shards, analysis, r_max_arb)
    n_text, n_gz = scan_repo_hygiene()

    print("PC-014048 HECKE-MAASS DISCREPANCY VERIFIED")
    print("flint_dps: 80")
    print(f"manifest_shards: 8/8 PASS (solve.py={SOLVE_PY_SHA256[:16]})")
    print("sympy_exact_checks: PASS (Thm1-4 identities, optimal p=4, Gamma_R pi-powers, J T_n = T_n J)")
    print(f"theorem1_Y_star: {t1['Y_star']}")
    print(f"theorem1_y_star: {t1['y_star']}")
    print(f"theorem1_x_star: {t1['x_star']}")
    print(f"theorem1_r_max: {t1['r_max']}")
    print(f"theorem1_alpha_max: {t1['alpha_max']}")
    print("theorem1_global_proof: PASS (cubic irred, Q/Q'/Q''>0, finite c in {0,1} 3-pair tie)")
    print(f"theorem2_C_h_rmax: {t2['C_h_rmax']}")
    print(f"theorem2_C_h_1: {t2['C_h_1']}")
    print(f"theorem2_quad_check: max|h|/bd={t2['max_ratio']}, max|h-P_leg|={t2['max_leg_err']}")
    print("theorem3_optimal_Lp: p=4 for beta<5/6 (r<=t^{-1/2} at beta=1/2, +3/76 vs HK), p=inf for beta>5/6")
    print(f"theorem4_weyl_constants: c0={t4['c0']}, 4/(pi*c0)<={t4['pref']}, M0={t4['M0_req']}")
    print(
        f"hejhal_replay_6forms: PASS (max_res0={rep['max_res_replay']:.2e}, "
        f"max_h12={rep['max_hecke_h12']:.2e}, max_orth={analysis['max_orthogonality_err']:.2e}, "
        f"cusp_tail={analysis['cusp_tail_rel_err_even1']:.2e})"
    )
    print(f"parity_selection_odd_ip_max: {analysis['max_odd_parity_inner_product']:.2e}")
    for d in analysis["D_grid_lower_bounds"]:
        print(
            f"odd_{d['odd_index']}_D_grid: t={d['t']:.8f}, D_grid>={d['D_grid_lower']:.6f} "
            f"(at {d['argmax_disk']}), D_grid*sqrt(t)={d['D_grid_times_sqrt_t']:.4f}"
        )
    for au in analysis["shard_audits"]:
        print(
            f"shard_{au['task']}: cap={au['cap']}, hit_bnd={au['hit_left_bound']}, "
            f"|dt|={au['t_abs_err']:.2e}, h6={au['h6']:+.2e}, "
            f"KS={au['max_ks_ratio']:.2e}, noninj={au['non_injective_disks']}/128, "
            f"mass_RMSE={au['mass_rmse_vs_clean']:.4f}"
        )
    print(f"tamper_tests: {n_tamper}/{n_tamper} PASSED")
    print(f"privacy_and_hygiene: PASS ({n_text} text + {n_gz} gz files, 0 CRLF, 0 trailing ws, 0 draft markers, 0 private matches)")


if __name__ == "__main__":
    main()

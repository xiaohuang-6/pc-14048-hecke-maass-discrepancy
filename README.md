# PC-14048: Spherical-cap mass discrepancy for modular Hecke–Maaß cusp forms

**Claim:** partial result (`PC-014048` remains **open** unconditionally).

This repository supplies a self-contained, rigorously certified **partial result** on the spherical-cap (injective geodesic-ball) mass discrepancy

$$D(u) = \sup_{B \subset X \text{ injective}} \left|\int_B |u|^2\,dA - \frac{\mathrm{area}(B)}{\mathrm{area}(X)}\right|, \qquad X = \mathrm{PSL}_2(\mathbb{Z})\backslash\mathbb{H}^2,\quad \mathrm{area}(X) = \frac{\pi}{3},$$

for $L^2(X)$-normalized Hecke–Maaß cusp forms $u$ with Laplace eigenvalue $\lambda = \frac{1}{4} + t^2$.

## What is proved and verified here

1. **Theorem 1 (Exact maximal injective-ball geometry & qualitative QUE deduction):** Exact algebraic determination of the unique (up to $z \mapsto -\bar{z}$) maximizer $z^* = -x^* + iy^*$ of the local injectivity radius on $X$ via the irreducible cubic $16Y^3 - 16Y^2 - 16Y - 3 = 0$, giving $r_{\max} \in [0.3781538063, 0.3781538064]$, sharp area ceiling $\alpha_{\max} = \sup_B \mathrm{area}(B)/\mathrm{area}(X) \in [0.4341376060, 0.4341376061]$, cusp ceiling $y_0 \le 1/(2\sinh r)$, and a complete compact+cusp Portmanteau deduction that Lindenstrauss (2006) + Soundararajan (2010) imply $\lim_{t\to\infty} D(u) = 0$ unconditionally.
2. **Theorem 2 (Exact Mehler–Dirichlet Selberg transform & hyperbolic ball-smoothing inequality):** Closed-form reduction $h_r(s) = 4\sqrt{2}\int_0^r \cos(su)\sqrt{\cosh r - \cosh u}\,du$, explicit elementary decay bound $|h_r(s)| \le \min(2\pi(\cosh r - 1),\, C_h\sqrt{\sinh r}\,|s|^{-3/2})$ with $C_h < 20$ for all $r \in (0, 1]$, parity selection rule eliminating all odd cusp forms $\phi_j$, and an unconditional $m$-fold self-convolution smoothing inequality ($m \ge 2$) with exact unfolding and factored Selberg transform.
3. **Theorem 3 (Unconditional small-ball $t^{-1/2}$ regime & optimality of $p = 4$):** Combining Haseo Ki (2026, `arXiv:2302.02625v2`, *Ann. of Math.* **204**(2), 741–775, `doi:10.4007/annals.2026.204.2.5`, $\|u\|_4 \ll_\varepsilon t^\varepsilon$) and Iwaniec–Sarnak (1995, $\|u\|_\infty \ll_\varepsilon t^{5/12+\varepsilon}$) via Hölder interpolation proves unconditionally that $|\mu_u(B) - \mu(B)| \ll_\varepsilon t^{-1/2+\varepsilon}$ for all injective balls of radius $r \le t^{-1/2}$ (extending Humphries–Khan 2025's $t^{-41/76}$ by $3/76$, Sogge's $t^{-3/4}$ by $1/4$, and $L^\infty$ alone $t^{-2/3}$ by $1/6$), and shows $p = 4$ is uniquely optimal over all $p \in (2, \infty]$ for every target exponent $\beta < 5/6$, crossing over to $p = \infty$ at $\beta = 5/6$, $\alpha = 5/6$. Humphries–Khan (2025, `arXiv:2208.05613v3`) is retained as a brief remark noting its wider congruence-subgroup scope.
4. **Theorem 4 (Self-contained uniform local Weyl law, conditional GLH derivation, Plancherel identity & single-mode lower bound):** Elementary 6-line Selberg pre-trace proof of $\sum_{|t_j|\le T} |\phi_j(z)|^2 + \frac{1}{4\pi}\int_{-T}^T |E(z,\frac12+i\tau)|^2\,d\tau \ll T^2 + yT$ (with explicit compact-part multiplicity bound $M_0 \le 32$), regime-by-regime conditional GLH derivation of $D(u) \ll_\varepsilon t^{-1/2+\varepsilon}$ across two regimes A–B (the former intermediate Regime B, $t^{-41/76} < r \le t^{-1/2}$, is eliminated by Ki 2026; attributing Young 2016 and Humphries–Thorner 2025), exact Plancherel $L^2$-discrepancy formula, and a single-mode $\phi_j$ lower bound on $D(u)$ (for any even cusp form $\phi_j$).
5. **Section 5 (Certified Hejhal pullback computation & complete audit of the 8 bundled shards):** High-precision computation of the first 4 odd ($t \approx 9.5337, 12.1730, 14.3585, 16.1381$) and first 2 even ($t \approx 13.7798, 17.7386$) Hecke–Maaß cusp forms, deterministic geodesic-polar disk-mass lower bounds on $D(u)$ (including at the Theorem 1 maximizer $z^*$), parity selection and Plancherel checks, and a full lossless audit of all 8 bundled raw shards (`data/results_0.json.gz`–`results_7.json.gz`, `448,136 B` raw $\to$ `63,490 B` compressed), documenting the `n=6` Hecke failure, Kim–Sarnak violations, and `cap=12` boundary collapse of the unregularized inversion collocation in `solve.py`.

## Repository layout

| File | Description |
| --- | --- |
| `proof.md` | Full self-contained proofs of Theorems 1–4, Section 5 computational results, caveats, and verified references |
| `hejhal_analysis.py` | Certified Hejhal pullback solver, deterministic quadrature, Plancherel checks, and 8-shard audit |
| `solve.py` | Original exploratory unregularized odd-mode collocation script (retained verbatim for provenance; not certified) |
| `data/results_0.json.gz`–`results_7.json.gz` | Lossless deterministic `gzip -9 -n` (`mtime=0`) archives of all 8 original exploratory shards |
| `data/hecke_maass_analysis.json` | Certified eigenform coefficients, disk masses, inner products, and per-shard audit metrics |
| `candidate.json` | Structured metadata, claim scope, certified intervals, SHA-256 digests, and verified references |
| `log.md` | Concise chronological research and verification log |
| `verify.py` | Standalone `sympy` + 80-dps `python-flint` `arb` + shard-audit + tamper-test + hygiene verifier |
| `verify.sh` | Deterministic verification entry point (stdout matches `check_output.txt` byte-identically) |
| `check_output.txt` | Captured deterministic output of `sh verify.sh` |

## Reproduction

Requires Python 3 with `numpy`, `scipy`, `sympy`, `mpmath`, and `python-flint`. Run:

```sh
sh verify.sh
```

To regenerate `data/hecke_maass_analysis.json` from scratch, run `PYTHONDONTWRITEBYTECODE=1 python3 hejhal_analysis.py` prior to `sh verify.sh`.

Note on verification scope: `verify.py` directly replays all SHA-256 digests, symbolic/80-dps `arb` proofs of Theorems 1–4, Hejhal pullback equations (`M=16, Q=24, dps=38`) and `coeffs[:6]` agreement for all 6 eigenforms, Hecke relations (`h4, h6, h9, h10, h12`) and `n <= 12` Kim–Sarnak checks, disk injectivity for all 16 test disks and all `1024/1024` shard disks, and raw-shard `h6`, `max_ks_ratio`, and `hit_left_bound`. The full-domain `96 x 108` Gram orthogonality, `Y_cut = 6.5 vs 8.0` cusp tail, `max_odd_parity_inner_product`, geodesic-polar `disk_results` masses, `D_grid` lower bounds, `inner_products_u_sq_phi`, `single_mode_plancherel_checks`, and per-shard `mass_RMSE`/`clMaxD` are precomputed by `hejhal_analysis.py` into `data/hecke_maass_analysis.json` and threshold-checked by `verify.py`.

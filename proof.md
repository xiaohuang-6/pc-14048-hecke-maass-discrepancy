# Partial Result on PC-014048: Geometry, Spectral Smoothing, Unconditional Small-Ball Regimes, Conditional GLH Analysis, and Certified Low-Eigenvalue Audit for Modular Hecke–Maaß Discrepancy

**Problem:** `PC-014048` (`PC-14048`) — *Spherical-cap mass discrepancy for modular Hecke–Maaß cusp forms*
**Claim:** **partial result** (`PC-014048` remains **open** unconditionally).

## 0. Problem Statement and Scope

Let $X = \mathrm{PSL}_2(\mathbb{Z})\backslash\mathbb{H}^2$ equipped with the hyperbolic area measure $dA = y^{-2}\,dx\,dy$ of total area $\mathrm{area}(X) = \pi/3$, and write $\mu := \frac{3}{\pi}\,dA$ for the normalized invariant probability measure. Let $u \in L^2(X, dA)$ be a normalized Hecke–Maaß cusp form ($\int_X |u|^2\,dA = 1$, $\Delta u = \lambda u$ with $\Delta = -y^2(\partial_x^2 + \partial_y^2)$ and $\lambda = \frac{1}{4} + t^2$, $t > 0$, vanishing constant Fourier mode at $\infty$, simultaneous eigenfunction of all Hecke operators $T_n$). Write $\mu_u := |u|^2\,dA$, and define the spherical-cap (injective geodesic-ball) mass discrepancy

$$D(u) := \sup_{B \subset X \text{ injective}} \left|\mu_u(B) - \mu(B)\right| = \sup_{B \subset X \text{ injective}} \left|\int_B |u|^2\,dA - \frac{\mathrm{area}(B)}{\mathrm{area}(X)}\right|,$$

where a geodesic ball $B = B(z_0, r)$ lifts injectively to $\mathbb{H}^2$ if $\gamma B_{\mathbb{H}^2}(\tilde z_0, r) \cap B_{\mathbb{H}^2}(\tilde z_0, r) = \emptyset$ for all $\gamma \in \mathrm{PSL}_2(\mathbb{Z})\setminus\{I\}$ (equivalently $r \le r_{\mathrm{inj}}(z_0) := \frac{1}{2}\inf_{\gamma \ne I} d(\tilde z_0, \gamma \tilde z_0)$; open and closed balls yield the same supremum because $\mu_u(\partial B) = \mu(\partial B) = 0$).

`PC-014048` asks whether, for every $\varepsilon > 0$, there exists an **unconditional** constant $C(\varepsilon) > 0$, independent of $u$ and $B$, such that $D(u) \le C(\varepsilon)\,t^{-1/2+\varepsilon}$ (equivalently $C'(\varepsilon)\,\lambda^{-1/4+\varepsilon}$) as $t \to \infty$.

**What is proved here (Theorems 1–4 and Section 5):**
1. **Theorem 1:** Exact algebraic determination of the maximal injective-ball radius $r_{\max}$ and area ceiling $\alpha_{\max}$ on $X$, the universal cusp ceiling $y_0 \le 1/(2\sinh r)$, and a self-contained compact+cusp Portmanteau deduction that Lindenstrauss (2006) + Soundararajan (2010) imply $\lim_{t\to\infty} D(u) = 0$ unconditionally.
2. **Theorem 2:** Exact Mehler–Dirichlet formula for the hyperbolic ball Selberg transform $h_r(s)$, an explicit elementary decay bound $|h_r(s)| \le \min(2\pi(\cosh r - 1),\, C_h\sqrt{\sinh r}\,|s|^{-3/2})$ with $C_h < 20$ on $(0, 1]$, the exact parity selection rule annihilating all odd cusp forms $\phi_j$, and an unconditional $m$-fold self-convolution ball-smoothing inequality ($m \ge 2$).
3. **Theorem 3:** Unconditional $t^{-1/2}$-discrepancy bound for all injective balls of radius $r \le t^{-1/2}$ via Haseo Ki (2026), and an exact phase-transition proof showing $p = 4$ is uniquely optimal over all $p \in (2, \infty]$ for every target exponent $\beta < 5/6$, crossing over to Iwaniec–Sarnak $L^\infty$ at $\beta = 5/6$, $\alpha = 5/6$ (retaining Humphries–Khan 2025 as a remark noting its wider congruence-subgroup scope).
4. **Theorem 4:** A self-contained uniform local Weyl law on all of $X$ (with explicit compact multiplicity $M_0 \le 32$), a regime-by-regime conditional derivation of $D(u) \ll_\varepsilon t^{-1/2+\varepsilon}$ under GLH (attributing Young 2016 and Humphries–Thorner 2025), the exact Plancherel $L^2$-discrepancy identity, and a single-mode $\phi_j$ lower bound on $D(u)$ (for any even cusp form $\phi_j$).
5. **Section 5:** Certified Hejhal pullback computation of the first 4 odd and first 2 even Hecke–Maaß cusp forms, deterministic geodesic-polar disk-mass lower bounds on $D(u)$ (including at the Theorem 1 maximizer $z^*$), numerical verification of parity selection and Plancherel projections, and a complete lossless audit of all 8 bundled exploratory shards (`data/results_0.json.gz`–`results_7.json.gz`).

**What remains open:** No unconditional individual rate of decay for $D(u)$ (not even $O((\log t)^{-\delta})$) is proved here or in the cited literature; establishing $D(u) \le C(\varepsilon)\,t^{-1/2+\varepsilon}$ unconditionally remains open.

---

## 1. Theorem 1 — Exact Maximal Injective-Ball Geometry and Qualitative QUE

<!-- CHECK: Verify cubic irreducibility, Y*/y*/x* enclosures, Q(S) positivity, and finite c in {0,1} matrix check at z*. -->

**Theorem 1.** Let $\mathcal{F} = \{z = x + iy \in \mathbb{H}^2 : |x| \le \frac{1}{2},\, |z| \ge 1\}$ be the standard fundamental domain for $\Gamma = \mathrm{PSL}_2(\mathbb{Z})$.

1. *(Cusp height ceiling)* Every injective geodesic ball $B(z_0, r) \subset X$ centered at $z_0 = x_0 + iy_0 \in \mathcal{F}$ satisfies
   $$y_0 \le \frac{1}{2\sinh r}.$$
2. *(Exact maximal injective-ball radius and area ceiling)* The cubic $P(Y) = 16Y^3 - 16Y^2 - 16Y - 3$ is irreducible over $\mathbb{Q}$ and has a unique positive real root $Y^*$. Let $y^* = \sqrt{Y^*}$ and let $x^*$ be the unique real root of $2x^3 - x^2 + 2(Y^*+1)x - Y^* = 0$ (which lies in $(0, \frac{1}{2})$). Then
   $$\max_{z \in \mathcal{F}} r_{\mathrm{inj}}(z) = r_{\max} := \operatorname{arsinh}\!\left(\frac{1}{2\sqrt{Y^*}}\right),$$
   attained uniquely modulo $\Gamma$ and reflection $J(z) = -\bar{z}$ at the interior point $z^* = -x^* + iy^*$ (and $J(z^*) = x^* + iy^*$), where the three inverse pairs $\{T, T^{-1}\}$, $\{S\}$, and $\{ST, (ST)^{-1}\}$ attain equality simultaneously. In 80-digit outward-rounded interval arithmetic (`python-flint` `arb`):
   - $Y^* \in [1.6672450358, 1.6672450359]$,
   - $y^* \in [1.2912184307, 1.2912184308]$,
   - $x^* \in [0.3194484597, 0.3194484598]$,
   - $r_{\max} \in [0.3781538063, 0.3781538064]$,
   - $\alpha_{\max} := \sup_{B\text{ inj.}} \mu(B) = 6\left(\sqrt{1 + \frac{1}{4Y^*}} - 1\right) \in [0.4341376060, 0.4341376061]$.
3. *(Unconditional qualitative vanishing)* For every sequence of $L^2(X)$-normalized Hecke–Maaß cusp forms $u$ with $t \to \infty$, Lindenstrauss (2006) and Soundararajan (2010) imply $\lim_{t\to\infty} D(u) = 0$ unconditionally (with no explicit rate).

### Proof

**Universal displacement identity.** For any $\gamma = \begin{pmatrix}a & b\\ c & d\end{pmatrix} \in \mathrm{SL}_2(\mathbb{Z})$ with $ad - bc = 1$ and $z = x + iy \in \mathbb{H}^2$, we have $\operatorname{Im}(\gamma z) = y/|cz+d|^2$ and $z - \gamma z = (cz^2 + (d-a)z - b)/(cz+d)$, so the hyperbolic distance identity $\sinh(\frac{1}{2} d(z, w)) = |z - w|/(2\sqrt{\operatorname{Im} z\,\operatorname{Im} w})$ gives

$$\sinh\!\left(\tfrac{1}{2} d(z, \gamma z)\right) = \frac{|cz^2 + (d-a)z - b|}{2y}. \tag{1}$$

Applying (1) to $T = \begin{pmatrix}1 & 1\\ 0 & 1\end{pmatrix}$ yields $\sinh r_{\mathrm{inj}}(z) \le 1/(2y)$, proving part 1.

**Uniqueness of $Y^*$ and $x^*$.** Irreducibility of $P(Y) = 16Y^3 - 16Y^2 - 16Y - 3$ is verified directly by `fmpz_poly.factor()`. Its coefficients exhibit a single sign change $(+, -, -, -)$, so Descartes' rule of signs guarantees a unique positive root $Y^*$. For $p_x(x) = 2x^3 - x^2 + 2(Y^*+1)x - Y^*$, the derivative $p_x'(x) = 6x^2 - 2x + 2(Y^*+1)$ has discriminant $4 - 48(Y^*+1) < 0$ and positive leading coefficient, so $p_x$ is strictly increasing; since $p_x(0) = -Y^* < 0$ and $p_x(\frac{1}{2}) = \frac{1}{4} - \frac{1}{4} + Y^* + 1 - Y^* = 1 > 0$, it has a unique real root $x^* \in (0, \frac{1}{2})$.

**Upper bound on $\mathcal{F}$.** By $J$-symmetry $z \mapsto -\bar{z}$, assume $x \in [-\frac{1}{2}, 0]$. Set $s^* := 1/(2\sqrt{Y^*}) = \sinh r_{\max}$. Applying (1) to $T$, $S = \begin{pmatrix}0 & -1\\ 1 & 0\end{pmatrix}$, and $ST = \begin{pmatrix}0 & -1\\ 1 & 1\end{pmatrix}$ gives

$$\sinh r_{\mathrm{inj}}(z) \le \frac{\min\!\left(1,\, |z^2+1|,\, |z^2+z+1|\right)}{2y}.$$

If $y > y^*$, the $T$-bound gives $\sinh r_{\mathrm{inj}}(z) \le 1/(2y) < s^*$. Now suppose $Y := y^2 \in [\frac{3}{4}, Y^*]$ and write $t_Y := Y/Y^*$. We show no $x \in [-\frac{1}{2}, 0]$ satisfies both $|z^2+1|^2 \ge t_Y$ and $|z^2+z+1|^2 \ge t_Y$ except at $Y = Y^*$ and $x = -x^*$.

First, $|z^2+1|^2 = (x^2 + Y)^2 + 2(x^2 - Y) + 1 = (x^2 + Y + 1)^2 - 4Y$ is strictly increasing in $x^2$. Setting $S := \sqrt{t_Y + 4Y}$, the equation $|z^2+1|^2 = t_Y$ reads $x^2 = x_1(Y)^2 := S - 1 - Y$. Note that $S^2 - (1 + Y)^2 = Y/Y^* + 2Y - 1 - Y^2$ is a concave quadratic in $Y$ that is strictly positive at both endpoints $Y = \frac{3}{4}$ ($> 0.387$) and $Y = Y^*$ ($Y^*(2-Y^*) > 0.554$), hence strictly positive on all of $[\frac{3}{4}, Y^*]$. Thus $x_1(Y) > 0$ is well-defined on $[\frac{3}{4}, Y^*]$, and $|z^2+1|^2 \ge t_Y$ forces $x \le -x_1(Y)$ (in particular, if $x_1(Y) > \frac{1}{2}$ no point in $[-\frac{1}{2}, 0]$ qualifies).

Second, writing $u = x + \frac{1}{2} \in [0, \frac{1}{2}]$, we have $|z^2+z+1|^2 = |(u + iy)^2 + \frac{3}{4}|^2 = (u^2 + Y + \frac{3}{4})^2 - 3Y$, which is strictly increasing in $u^2$, hence strictly increasing in $x$ on $[-\frac{1}{2}, 0]$. Therefore, to rule out any $x \in [-\frac{1}{2}, -x_1(Y)]$ satisfying $|z^2+z+1|^2 \ge t_Y$ (except at $Y = Y^*$, $x = -x^*$), it suffices to show $|z^2+z+1|^2 - |z^2+1|^2 \le 0$ at $x = -x_1(Y)$ with strict inequality for $Y < Y^*$. Using the exact identity

$$|z^2+z+1|^2 - |z^2+1|^2 = 2x^3 + x^2 + (2Y+2)x + Y$$

and substituting $x = -x_1$ and $S = x_1^2 + Y + 1$, we obtain

$$|z^2+z+1|^2 - |z^2+1|^2 = (S - 1) - 2x_1 S.$$

Since $S > 1$ and $x_1 > 0$, this is $\le 0$ if and only if $F := 4S^2(S - 1 - Y) - (S - 1)^2 \ge 0$ (with strict inequality implying strict negativity). Substituting $Y = \lambda S^2$ with $\lambda := Y^*/(1 + 4Y^*)$ yields the quartic

$$F(S) = -4\lambda S^4 + 4S^3 - 5S^2 + 2S - 1.$$

At $Y = Y^*$, $S = S^* := \sqrt{1 + 4Y^*}$ satisfies $F(S^*) = 0$ (verified algebraically because $P(Y^*) = 0$ makes the synthetic-division remainder enclose $0$ in 80-dps `arb`). Factoring $F(S) = (S^* - S)\,Q(S)$ yields a cubic $Q(S)$ whose leading coefficient $4\lambda$ is positive; at the left endpoint $S_{\mathrm{lo}} = \sqrt{3/(4Y^*) + 3}$, 80-dps `arb` certifies $Q(S_{\mathrm{lo}}) > 0$, $Q'(S_{\mathrm{lo}}) > 0$, and $Q''(S_{\mathrm{lo}}) > 0$. Since $Q'''(S) = 24\lambda > 0$, Taylor's theorem gives $Q(S) > 0$ for all $S \in [S_{\mathrm{lo}}, S^*]$. Hence $F(S) > 0$ for all $S \in [S_{\mathrm{lo}}, S^*)$ (i.e. $Y < Y^*$) and $F(S^*) = 0$ uniquely at $Y = Y^*$, where $x = -x_1(Y^*) = -x^*$ satisfies $p_x(x^*) = 0$ and $|z^{*2}+1| = |z^{*2}+z^*+1| = 1$.

**Lower bound at $z^* = -x^* + iy^*$.** Since $0 < x^* < 0.32 < \frac{1}{2}$ and $|z^*| > 1.33 > 1$, $z^*$ lies in the interior of $\mathcal{F}$. Let $\gamma = \begin{pmatrix}a & b\\ c & d\end{pmatrix} \in \mathrm{SL}_2(\mathbb{Z})\setminus\{\pm I\}$ satisfy $d(z^*, \gamma z^*) \le 2r_{\max}$. Since $|\log(\operatorname{Im}(\gamma z^*)/y^*)| \le d(z^*, \gamma z^*) \le 2r_{\max}$, we have $\operatorname{Im}(\gamma z^*)/y^* = |cz^*+d|^{-2} \ge e^{-2r_{\max}}$, i.e. $|cz^*+d| \le e^{r_{\max}}$. Replacing $\gamma$ by $-\gamma$, take $c \ge 0$. From the imaginary part, $c \le e^{r_{\max}}/y^* < 1.131 < 2$, so $c \in \{0, 1\}$.
- For $c = 0$: $a = d = \pm 1$, $b \ne 0$, and (1) gives $|b|/(2y^*) \ge 1/(2y^*) = s^*$, with equality iff $b = \pm 1$ ($\gamma = \pm T^{\pm 1}$).
- For $c = 1$: $|d - x^*| \le \sqrt{e^{2r_{\max}} - Y^*} < 0.681$, forcing $d \in \{0, 1\}$. Since $ad - b = 1$, $b = ad - 1$. The displacement bound $|z^{*2} + (d-a)z^* - b| \le 1$ restricts the imaginary part to $|(d - a - 2x^*)y^*| \le 1$, hence $|d - a - 2x^*| \le 1/y^*$, leaving only $a \in \{-1, 0\}$ for $d = 0$ and $a \in \{0, 1\}$ for $d = 1$ (plus boundary neighbors checked in `verify.py`). Outward-rounded evaluation of (1) gives equality $\sinh(\frac{1}{2}d(z^*, \gamma z^*)) = s^*$ exclusively for $(-1, -1, 1, 0) = (ST)^{-1}$, $(0, -1, 1, 0) = S$, and $(0, -1, 1, 1) = ST$, and strictly larger values for all remaining candidates (e.g. $0.685125...$ for $(1, 0, 1, 1)$).

Thus $r_{\mathrm{inj}}(z^*) = r_{\max}$. Since $\mathrm{area}(B(r)) = 2\pi(\cosh r - 1)$ and $\mathrm{area}(X) = \pi/3$, $\mu(B(r)) = 6(\cosh r - 1)$, giving $\alpha_{\max} = 6(\cosh r_{\max} - 1) = 6(\sqrt{1 + 1/(4Y^*)} - 1)$.

**Proof of part 3.** Let $\eta > 0$. Choose $\delta \in (0, r_{\max})$ so small that $6(\cosh(2\delta) - 1) < \eta/2$, and choose $Y_0 > \max(2e^\delta,\, 1/(2\sinh\delta),\, 6e^\delta/(\pi\eta))$ so that $Y_0' := Y_0 e^{-\delta} > 2$ and $\mu(\{z \in \mathcal{F} : y > Y_0'\}) = 3/(\pi Y_0') < \eta/2$ (hence also $\mu(\{y > Y_0\}) < e^{-\delta}\eta/2 < \eta/2$). By Lindenstrauss (2006) and Soundararajan (2010), $\mu_u \rightharpoonup \mu$ weak-* on $X$ (with no escape of mass), so for all sufficiently large $t$:
- For every injective ball $B(z_0, r)$ with $r \le \delta$: cover the compact set $K = \{z \in \mathcal{F} : y \le Y_0\}$ by finitely many balls $B_1, \dots, B_N$ of radius $\delta$, and let $B_j'$ denote the concentric ball of radius $2\delta$ (so every $B(z_0, r)$ with $z_0 \in K$ lies inside some $B_j'$); if $z_0 \notin K$, then $y_0 > Y_0 > 2e^\delta$, so every point of $B(z_0, r)$ satisfies $y > Y_0' > 2 > 1$, placing $B(z_0, r)$ strictly inside $\{z \in \mathcal{F} : y > Y_0'\}$. Using continuous cutoff functions $\chi_j \in C_c(X)$ with $\mathbf{1}_{B_j'} \le \chi_j \le 1$ and $\mu(\chi_j) < \eta/2$, and $\chi_\infty \in C_b(X)$ with $\mathbf{1}_{\{y > Y_0'\}} \le \chi_\infty \le 1$ and $\mu(\chi_\infty) < \eta/2$, we get $\mu_u(B) < \eta$ and $\mu(B) < \eta$, hence $|\mu_u(B) - \mu(B)| < \eta$.
- For every injective ball $B(z_0, r)$ with $r \in [\delta, r_{\max}]$: part 1 confines the parameter pair $(z_0, r)$ to the **compact** set $\mathcal{K}_\delta := \{(z_0, r) \in \mathcal{F} \times [\delta, r_{\max}] : y_0 \le 1/(2\sinh r)\}$. Covering $\mathcal{K}_\delta$ by finitely many small neighborhoods with continuous inner/outer radial cutoffs $\chi_j^- \le \mathbf{1}_B \le \chi_j^+$ satisfying $\mu(\chi_j^+ - \chi_j^-) < \eta/2$, weak-* convergence gives $|\mu_u(B) - \mu(B)| < \eta$ uniformly on $\mathcal{K}_\delta$ for all sufficiently large $t$.

Since $\eta > 0$ is arbitrary, $\lim_{t\to\infty} D(u) = 0$. $\square$

---

## 2. Theorem 2 — Exact Selberg Transform, Parity Selection, and Ball-Smoothing Inequality

<!-- CHECK: Verify Mehler-Dirichlet Fubini step, integration-by-parts/Bonnet MVT bound, C_h(1), and m >= 2 convolution unfolding. -->

**Theorem 2.**

1. *(Exact Mehler–Dirichlet Selberg transform)* For every $r > 0$ and $s \in \mathbb{C}$, the spherical (Selberg–Harish-Chandra) transform $h_r(s) := 2\pi \int_0^r P_{-1/2+is}(\cosh\rho)\,\sinh\rho\,d\rho$ of the geodesic-ball indicator $\mathbf{1}_{B(r)}$ equals
   $$h_r(s) = 4\sqrt{2}\int_0^r \cos(su)\,\sqrt{\cosh r - \cosh u}\,du. \tag{2}$$
   In particular, $h_r(i/2) = 2\pi(\cosh r - 1) = \mathrm{area}(B(r))$.
2. *(Explicit uniform decay bound)* For every $r \in (0, 1]$ and every $s \in \mathbb{R}$,
   $$|h_r(s)| \le \min\!\left(2\pi(\cosh r - 1),\; C_h(1)\,\sqrt{\sinh r}\,|s|^{-3/2}\right), \tag{3}$$
   where $C_h(r_0) := 4\sqrt{2}\left(2 + \sqrt{2\cosh(r_0/2)}\right)$ satisfies $C_h(r_{\max}) \in [19.3851033384, 19.3851033385]$ and $C_h(1) \in [19.8088872359, 19.8088872360] < 20$ (with $s = 0$ interpreted as $+\infty$ in the second entry).
3. *(Parity selection rule)* Every Hecke–Maaß cusp form $u$ on $X$ satisfies $u(-\bar{z}) = \pm u(z)$, hence $|u(-\bar{z})|^2 = |u(z)|^2$. Consequently $\langle |u|^2, \phi_j \rangle = 0$ identically for every odd Maaß cusp form $\phi_j$.
4. *(Unconditional $m$-fold self-convolution ball-smoothing inequality)* Fix an integer $m \ge 2$ and $\delta \in (0, r_{\max})$. Set $\rho := \delta/(2m)$, $a_\rho := 2\pi(\cosh\rho - 1)$, and let $\psi_{\delta, m}$ be the $m$-fold hyperbolic convolution of $a_\rho^{-1}\mathbf{1}_{B(\rho)}$. For any injective ball $B = B(z_0, r) \subset X$, define the automorphic kernels $K_+(z, z_0) := \sum_{\gamma \in \Gamma} (\mathbf{1}_{B(r+\delta/2)} * \psi_{\delta, m})(\gamma z, z_0)$ and $K_-(z, z_0) := \sum_{\gamma \in \Gamma} (\mathbf{1}_{B(r-\delta/2)} * \psi_{\delta, m})(\gamma z, z_0)$ if $r > \delta$ (and $K_- \equiv 0$ if $r \le \delta$). Then $K_-(z, z_0) \le \mathbf{1}_B(z) \le K_+(z, z_0)$ pointwise on $X$, the spectral expansions of $K_\pm(\cdot, z_0)$ converge absolutely and uniformly on compact subsets of $X$ (and in $L^2(X)$, justifying term-by-term integration against $|u|^2 \in L^2(X)$) with factored transforms
   $$\widehat{K_\pm}(s) = h_{r \pm \delta/2}(s)\left(\frac{h_\rho(s)}{a_\rho}\right)^m \qquad (\widehat{K_-} \equiv 0 \text{ when } r \le \delta), \tag{4}$$
   and for every $L^2(X)$-normalized Hecke–Maaß cusp form $u$,
   $$\left|\mu_u(B) - \mu(B)\right| \le E_{\mathrm{sm}}(r, \delta) + \max_{\sigma \in \{+, -\}} \left|\sum_{\substack{j \ge 1\\\phi_j\text{ even}}} \widehat{K_\sigma}(t_j)\,\langle |u|^2, \phi_j\rangle\,\phi_j(z_0) + \frac{1}{4\pi}\int_{-\infty}^\infty \widehat{K_\sigma}(\tau)\,\langle |u|^2, E(\cdot, \tfrac{1}{2}+i\tau)\rangle\,E(z_0, \tfrac{1}{2}+i\tau)\,d\tau\right|, \tag{5}$$
   where $E_{\mathrm{sm}}(r, \delta) := 6(\cosh(r + \delta/2) - \cosh r)$ if $r > \delta$ (noting $\cosh(r+\delta/2)-\cosh r \ge \cosh r - \cosh(r-\delta/2)$ by convexity of $\cosh$) and $E_{\mathrm{sm}}(r, \delta) := \max(6(\cosh(r+\delta/2) - \cosh r),\, 6(\cosh r - 1))$ if $r \le \delta$.

### Proof

**Part 1.** Insert the Mehler–Dirichlet integral representation $P_{-1/2+is}(\cosh\rho) = \frac{\sqrt{2}}{\pi}\int_0^\rho \frac{\cos(su)\,du}{\sqrt{\cosh\rho - \cosh u}}$ (valid for all $\rho > 0$, $s \in \mathbb{C}$) and apply Fubini's theorem (justified since the integrand is absolutely integrable):

$$h_r(s) = 2\sqrt{2}\int_0^r \cos(su)\left(\int_u^r \frac{\sinh\rho\,d\rho}{\sqrt{\cosh\rho - \cosh u}}\right) du = 4\sqrt{2}\int_0^r \cos(su)\,\sqrt{\cosh r - \cosh u}\,du.$$

At $s = i/2$, $\cos(iu/2) = \cosh(u/2)$ and $\sqrt{\cosh r - \cosh u} = \sqrt{2(\sinh^2(r/2) - \sinh^2(u/2))}$. Substituting $\sinh(u/2) = \sinh(r/2)\sin\theta$ gives $16\sinh^2(r/2)\int_0^{\pi/2}\cos^2\theta\,d\theta = 4\pi\sinh^2(r/2) = 2\pi(\cosh r - 1)$.

**Part 2.** Since $\cos(su) \in [-1, 1]$ and $\cosh(u/2) \ge 1$ for $u \ge 0$, (2) gives $|h_r(s)| \le h_r(0) \le h_r(i/2) = 2\pi(\cosh r - 1)$ for all $r > 0, s \in \mathbb{R}$. By evenness assume $s > 0$.
- *Case $sr < 1$:* Using $\sinh x \le x\cosh x$ and $\sinh r \ge r$, we have $2\pi(\cosh r - 1) = 4\pi\sinh^2(r/2) \le \pi r^2\cosh^2(1/2)$ while $\sqrt{\sinh r}\,s^{-3/2} \ge r^{1/2} r^{3/2} = r^2$. In `arb`, $\pi\cosh^2(1/2) < 3.995 < 19.808 < C_h(1)$, so (3) holds.
- *Case $sr \ge 1$:* Set $\eta := 1/s \le r$ and $f(u) := \sqrt{\cosh r - \cosh u}$. On $[r-\eta, r]$, $\cosh r - \cosh u = \int_u^r \sinh v\,dv \le \eta\sinh r$, so $|\int_{r-\eta}^r \cos(su)f(u)\,du| \le \eta^{3/2}\sqrt{\sinh r} = s^{-3/2}\sqrt{\sinh r}$. On $[0, r-\eta]$, integrate by parts with $dw = \cos(su)\,du$, $w = \sin(su)/s$ (vanishing at $u = 0$):
  $$\int_0^{r-\eta} \cos(su)f(u)\,du = \frac{\sin(s(r-\eta))}{s}f(r-\eta) + \frac{1}{2s}\int_0^{r-\eta} \sin(su)\,g(u)\,du, \qquad g(u) := \frac{\sinh u}{\sqrt{\cosh r - \cosh u}}.$$
  The boundary term is bounded by $s^{-1}\sqrt{\eta\sinh r} = s^{-3/2}\sqrt{\sinh r}$. Since $g'(u) = (\cosh u(\cosh r - \cosh u) + \frac{1}{2}\sinh^2 u)/(\cosh r - \cosh u)^{3/2} > 0$ on $(0, r-\eta]$, Bonnet's second mean value theorem yields $\xi \in [0, r-\eta]$ with $|\int_0^{r-\eta} \sin(su)g(u)\,du| = g(r-\eta)|\int_\xi^{r-\eta} \sin(su)\,du| \le \frac{2}{s}g(r-\eta)$. Hence the integral term times $\frac{1}{2s}$ is bounded by
  $$\frac{1}{s^2}\frac{\sinh r}{\sqrt{\cosh r - \cosh(r-\eta)}} \le \frac{1}{s^2}\frac{\sinh r}{\sqrt{\eta\sinh(r/2)}} = s^{-3/2}\sqrt{2\cosh(r/2)}\,\sqrt{\sinh r},$$
  using $\cosh r - \cosh(r-\eta) = 2\sinh(r-\eta/2)\sinh(\eta/2) \ge \eta\sinh(r/2)$ (as $r - \eta/2 \ge r/2$ and $\sinh(\eta/2) \ge \eta/2$) and $\sinh r = 2\sinh(r/2)\cosh(r/2)$. Summing the three bounds and multiplying by $4\sqrt{2}$ yields (3).

**Part 3.** The reflection $J(z) = -\bar{z}$ is an orientation-reversing isometry of $\mathbb{H}^2$ normalizing $\Gamma$ ($J\gamma J^{-1} = \begin{pmatrix}a & -b\\ -c & d\end{pmatrix} \in \Gamma$) and commuting with $\Delta$. For every $n \ge 1$, the Hecke operator $T_n f(z) = n^{-1/2}\sum_{ad=n,\,0\le b<d} f((az+b)/d)$ satisfies $T_n(f\circ J) = (T_n f)\circ J$ because replacing $b$ by $-b \bmod d$ permutes the residue classes using $f(w+1)=f(w)$. By strong multiplicity one for $\mathrm{GL}_2$ Hecke–Maaß cusp forms (every joint Hecke–Laplace eigenspace on $\Gamma\backslash\mathbb{H}^2$ is one-dimensional), $u\circ J = \pm u$, so $|u(Jz)|^2 = |u(z)|^2$. (If $u$ is directly assumed to be a $J$-eigenform, this follows immediately without invoking multiplicity one.) For any odd cusp form $\phi_j$ ($\phi_j\circ J = -\phi_j$), changing variables $z \mapsto Jz$ yields $\langle |u|^2, \phi_j\rangle = -\langle |u|^2, \phi_j\rangle = 0$.

**Part 4.** By the triangle inequality and $\mathrm{PSL}_2(\mathbb{R})$-invariance, $\psi_{\delta, m}$ is nonnegative, radial, has unit integral $\int_{\mathbb{H}^2} \psi_{\delta, m}(z, w)\,dA(z) = 1$, and is supported in $\overline{B_{\mathbb{H}^2}(w, \delta/2)}$. Therefore $k_{R, \delta, m} := \mathbf{1}_{B(R)} * \psi_{\delta, m}$ takes values in $[0, 1]$, equals $1$ on $B_{\mathbb{H}^2}(z_0, R - \delta/2)$, and vanishes outside $\overline{B_{\mathbb{H}^2}(z_0, R + \delta/2)}$.
- For $R_+ = r + \delta/2$: $k_{R_+, \delta, m}(z, z_0) \ge \mathbf{1}_{B_{\mathbb{H}^2}(z_0, r)}(z)$ on $\mathbb{H}^2$, and nonnegativity implies $K_+(z, z_0) \ge \mathbf{1}_B(z)$ pointwise on $X$.
- For $r > \delta$ and $R_- = r - \delta/2$: $k_{R_-, \delta, m}(z, z_0) \le \mathbf{1}_{B_{\mathbb{H}^2}(z_0, r)}(z)$ on $\mathbb{H}^2$. Since $B(z_0, r)$ lifts injectively to $\mathbb{H}^2$, the translates $\gamma B_{\mathbb{H}^2}(z_0, r)$ are pairwise disjoint, so at most one term of the $\Gamma$-sum is nonzero and $K_-(z, z_0) \le \mathbf{1}_B(z)$ pointwise on $X$.

By convolution on the symmetric space $\mathbb{H}^2 = \mathrm{PSL}_2(\mathbb{R})/\mathrm{PSO}(2)$, the Selberg transform factors into (4). By part 2, $|\widehat{K_\pm}(s)| \ll_{r,\delta,m} (1 + |s|)^{-3(m+1)/2}$; for $m \ge 2$, the exponent is $\le -9/2$, so by the local Weyl law (Theorem 4.1 below) and Cauchy–Schwarz, the dyadic spectral tail decays as $T^{-5/2}$ and converges absolutely and uniformly on compact subsets of $X$ (and in $L^2(X)$, justifying term-by-term integration against $|u|^2 \in L^2(X)$). Exact unfolding gives the constant-mode term $\langle K_\pm(\cdot, z_0), \phi_0\rangle\phi_0 = \frac{3}{\pi}\int_{\mathbb{H}^2} k_{R_\pm,\delta,m}\,dA = 6(\cosh R_\pm - 1)$ (note $r_{\max} + \delta/2 < 1$, so (3) applies to $h_{r+\delta/2}$ and $h_\rho$). Integrating $K_- \le \mathbf{1}_B \le K_+$ against $|u|^2\,dA$, subtracting $\mu(B) = 6(\cosh r - 1)$, and applying part 3 gives (5). $\square$

---

## 3. Theorem 3 — Unconditional Small-Ball Regime and Optimality of $L^4$

<!-- CHECK: Verify Hölder interpolation exponents, derivative sign (6*beta - 5)/(6*(x-2)^2), crossover beta = alpha = 5/6, and Humphries-Khan comparison. -->

**Theorem 3.** Let $u$ be an $L^2(X)$-normalized Hecke–Maaß cusp form with $\lambda = \frac{1}{4} + t^2$. Assume the global $L^4$ bound of Haseo Ki (2026, `arXiv:2302.02625v2`, Theorem 1; *Ann. of Math.* **204**(2), 741–775, `doi:10.4007/annals.2026.204.2.5`),
$$\|u\|_4 \ll_\varepsilon t^\varepsilon \qquad (\text{equivalently } \lambda^\varepsilon),$$
and the sup-norm bound of Iwaniec–Sarnak (1995, *Ann. of Math.* **141**, 301–320),
$$\|u\|_\infty \ll_\varepsilon t^{5/12+\varepsilon}.$$

1. *(Unconditional small-ball discrepancy at `PC-014048`'s exponent $\beta = 1/2$)* For every $\varepsilon > 0$ and every injective geodesic ball $B = B(z_0, r) \subset X$ with $r \le t^{-1/2}$ (well above the Planck scale $t^{-1}$),
   $$\left|\mu_u(B) - \mu(B)\right| \ll_\varepsilon t^{-1/2+\varepsilon}. \tag{6}$$
   This improves the guaranteed radius exponent over Humphries–Khan (2025, `arXiv:2208.05613v3`, giving $r \le t^{-41/76}$) by $\frac{41}{76} - \frac{1}{2} = \frac{3}{76} \approx 0.0395$, over Sogge's (1988) universal $L^4$ bound ($\|u\|_4 \ll \lambda^{1/16}$, giving $r \le t^{-3/4}$) by $\frac{3}{4} - \frac{1}{2} = \frac{1}{4}$, and over Iwaniec–Sarnak $L^\infty$ alone ($r \le t^{-2/3}$) by $\frac{2}{3} - \frac{1}{2} = \frac{1}{6} \approx 0.1667$.
2. *(Exact $L^p$ optimality phase transition)* For any target decay exponent $\beta > 0$, let $\alpha(p; \beta)$ be the smallest radius exponent such that Hölder's inequality $\mu_u(B) \le \|u\|_p^2\,\mathrm{area}(B)^{1-2/p}$ combined with $L^2$–$L^4$–$L^\infty$ interpolation guarantees $|\mu_u(B) - \mu(B)| \ll_\varepsilon t^{-\beta+\varepsilon}$ for all $r \le t^{-\alpha(p;\beta)}$ (using $\mathrm{area}(B) = 4\pi\sinh^2(r/2) \asymp r^2$). Then:
   - For $p \in (2, 4]$: $\alpha(p; \beta) = \frac{\beta}{2(1 - 2/p)}$, strictly minimized at $p = 4$ with $\alpha(4; \beta) = \beta$.
   - For $p \in [4, \infty]$: setting $x = 4/p \in [0, 1]$,
     $$\alpha(p; \beta) = \frac{\beta + \frac{5}{6}(1 - x)}{2 - x}, \qquad \frac{\partial\alpha}{\partial x} = \frac{6\beta - 5}{6(x - 2)^2}.$$
   - Consequently, **$p = 4$ (Ki 2026) is uniquely optimal over all $p \in (2, \infty]$ for every $\beta < \frac{5}{6} \approx 0.8333$** (including $\beta = \frac{1}{2}$), while **$p = \infty$ (Iwaniec–Sarnak) is uniquely optimal for every $\beta > \frac{5}{6}$** (e.g. at the Planck scale $\alpha = 1$, $L^\infty$ gives $\beta = \frac{7}{6}$ vs $L^4$'s $\beta = 1$). The two coincide at $\beta = \frac{5}{6}$, $\alpha = \frac{5}{6}$ (shifting the Humphries–Khan crossover from $\beta = \frac{43}{57}$, $\alpha = \frac{181}{228}$).

### Proof

Note that by strong multiplicity one, any $L^2(X)$-normalized Hecke–Maaß cusp form $u$ is a unit-modulus scalar multiple of a real-valued one (even or odd); in Theorem 1 of Ki (2026, `arXiv:2302.02625v2`), $\int_X u^4\,dA \ll_\varepsilon t^\varepsilon$ holds for Hecke–Maaß cusp forms on $\mathrm{SL}_2(\mathbb{Z})\backslash\mathbb{H}$ (with the even assumption introduced only afterward for the nodal sign-change theorems), and taking the fourth root gives $\|u\|_4 \ll_\varepsilon t^\varepsilon$ after relabeling $\varepsilon$. (The resulting $L^p$ bounds also match Corollary 2 of Ki 2026: $\|u\|_p \ll_\varepsilon t^\varepsilon$ for $2 \le p \le 4$ and $\|u\|_p \ll_\varepsilon t^{\frac{5}{12} - \frac{5}{3p} + \varepsilon}$ for $4 \le p \le \infty$.)

For any $p \in (2, \infty]$, Hölder's inequality with exponents $(p/2, p/(p-2))$ yields $\mu_u(B) = \int_B |u|^2\,dA \le \|u\|_p^2\,\mathrm{area}(B)^{1-2/p}$. Since $0 < \mu(B) = 6(\cosh r - 1) \ll r^2$, we have $|\mu_u(B) - \mu(B)| \le \max(\mu_u(B), \mu(B))$.
- For $p \in (2, 4]$, log-convexity of $L^p$ norms gives $\|u\|_p^2 \le \|u\|_2^{2(1-2y)}\|u\|_4^{4y} = \|u\|_4^{4y} \ll_\varepsilon t^\varepsilon$ where $y := 1 - 2/p \in (0, \frac{1}{2}]$ (relabeling $\varepsilon$), so $\mu_u(B) \ll_\varepsilon t^\varepsilon r^{2y}$. For $r \le t^{-\alpha}$, requiring $-2y\alpha \le -\beta$ gives $\alpha(p; \beta) = \frac{\beta}{2y}$, whose derivative $-\beta/(2y^2) < 0$ attains its unique minimum at $y = \frac{1}{2}$ ($p = 4$), giving $\alpha(4; \beta) = \beta$.
- For $p \in [4, \infty]$, log-convexity gives $\|u\|_p^2 \le \|u\|_4^{2x}\|u\|_\infty^{2(1-x)} \ll_\varepsilon t^{\frac{5}{6}(1-x)+\varepsilon}$ with $x = 4/p \in [0, 1]$, and $\mathrm{area}(B)^{1-2/p} \ll r^{2-x}$, so $\mu_u(B) \ll_\varepsilon t^{\frac{5}{6}(1-x)+\varepsilon}\, r^{2-x}$. Requiring $\frac{5}{6}(1-x) - (2-x)\alpha \le -\beta$ gives the stated rational function $\alpha(p; \beta)$. Differentiating in $x$ yields $(6\beta - 5)/(6(x-2)^2)$ (verified exactly in `sympy`), strictly negative for $\beta < \frac{5}{6}$ (unique minimum at $x = 1$, $p = 4$) and strictly positive for $\beta > \frac{5}{6}$ (unique minimum at $x = 0$, $p = \infty$). At $\beta = \frac{5}{6}$, $\alpha(p; \frac{5}{6}) = \frac{5}{6}(2-x)/(2-x) = \frac{5}{6}$ identically for all $p \in [4, \infty]$.

At the optimal $p$ we always have $2\alpha \ge \beta$ (since $2\beta > \beta$ for $\beta \le \frac{5}{6}$ and $\beta + \frac{5}{6} > \beta$ for $\beta > \frac{5}{6}$), so $\mu(B) \ll r^2 \le t^{-2\alpha} \ll t^{-\beta}$ holds automatically. In particular, at $\beta = \frac{1}{2} < \frac{5}{6}$, $p = 4$ gives $\alpha = \frac{1}{2}$; for $r \le t^{-1/2}$, $\mu(B) \ll r^2 \le t^{-1} \ll t^{-1/2}$, so $|\mu_u(B) - \mu(B)| \ll_\varepsilon t^{-1/2+\varepsilon}$. For Sogge's bound $\|u\|_4 \ll \lambda^{1/16} \asymp t^{1/8}$, $\|u\|_4^2 \ll t^{1/4}$, giving $\alpha = \frac{1}{4} + \frac{1}{2} = \frac{3}{4}$; for Iwaniec–Sarnak $L^\infty$ alone ($x = 0$), $\alpha = \frac{1/2 + 5/6}{2} = \frac{2}{3}$. $\square$

*Remark (Humphries–Khan 2025 — wider congruence-subgroup scope):* Prior to Ki (2026), Humphries and Khan (2025, `arXiv:2208.05613v3`, *Proc. Lond. Math. Soc.* **130**(6), e70061, `doi:10.1112/plms.70061`) proved $\|u\|_4 \ll_\varepsilon \lambda^{3/304+\varepsilon} \asymp t^{3/152+\varepsilon}$ on $\mathrm{SL}_2(\mathbb{Z})\backslash\mathbb{H}$ via spectral reciprocity. Inserting that bound into the same Hölder calculation gives $\alpha_{\mathrm{HK}}(p; \beta) = (\beta + \frac{5}{6} - x(\frac{5}{6} - \frac{3}{76}))/(2-x)$ for $p \in [4, \infty]$, yielding $r \le t^{-41/76}$ at $\beta = \frac{1}{2}$ and crossover $\beta = \frac{43}{57}$, $\alpha = \frac{181}{228}$. Although Ki (2026) supersedes it on the full modular surface by $\frac{3}{76}$, Humphries–Khan (2025, Theorem 1.2) applies more broadly to Hecke–Maaß newforms on Hecke congruence subgroups $\Gamma_0(q)\backslash\mathbb{H}$ and compact arithmetic surfaces $\Gamma^D\backslash\mathbb{H}$ (for fixed squarefree $q$, where $D$ is an indefinite quaternion division algebra over $\mathbb{Q}$ of discriminant $q$).

*Remark (Thorner 2022 and Luo–Sarnak 1995):* For fixed $L^2$ tests, Thorner (2022, `arXiv:2201.01768v1`, Theorem 1) establishes effective logarithmic decay outside an exceptional set of size $O((\log M)^{10^{20}\delta})$ and links the remaining forms to Landau–Siegel zeros. On average over the spectrum, Luo–Sarnak (1995, Theorem 1.5, as quoted in Humphries–Thorner 2025, `arXiv:2403.14591v2`, Sec. 1) prove $|\{\lambda_k \le T\}|^{-1}\sum_{\lambda_k \le T} D(\mu_k)^2 \ll_\varepsilon T^{-1/21+\varepsilon}$. Neither gives an unconditional individual power saving for $D(u)$ on balls $r > t^{-1/2}$.

---

## 4. Theorem 4 — Local Weyl Law, Conditional GLH Bound, Plancherel Identity & Single-Mode Lower Bound

<!-- CHECK: Verify Selberg pre-trace c_0 & M_0<=32 bounds, Watson/Eisenstein Gamma_R pi-powers, all (r, T, y0) regimes, and Plancherel lower bound. -->

**Theorem 4.**

1. *(Self-contained uniform local Weyl law on $X$)* For every $z = x + iy \in \mathcal{F}$ and every $T \ge 1$,
   $$\sum_{|t_j| \le T} |\phi_j(z)|^2 + \frac{1}{4\pi}\int_{-T}^T |E(z, \tfrac{1}{2}+i\tau)|^2\,d\tau \le C_W\,(T^2 + y T), \tag{7}$$
   for an explicit absolute constant $C_W > 0$. Specifically, for $y \ge 2$, one may take $\frac{4}{\pi c_0}(T^2 + 2\cosh(\frac{1}{2})\,y T)$ with $c_0 = (\cos(\frac{1}{2})/\cosh(\frac{1}{4}))^2 \in [0.7239535195, 0.7239535196]$ ($4/(\pi c_0) < 1.76$, $2\cosh(\frac{1}{2}) < 2.26$), and for $y \in [\frac{\sqrt{3}}{2}, 2]$, at most $M_0 \le 32$ group elements contribute, giving $\frac{4 M_0}{\pi c_0} T^2$.
2. *(Conditional GLH resolution via Theorem 2 & Theorem 3)* Assume the Generalized Lindelöf Hypothesis (GLH) for $\zeta(s)$, $L(s, \phi_j)$, $L(s, \mathrm{sym}^2 u)$, and $L(s, \mathrm{sym}^2 u \times \phi_j)$ (as in Young 2016, *Adv. Math.* **286**, 958–1016, and Humphries–Thorner 2025, `arXiv:2403.14591v2`, Sec. 1). Then Theorem 2 (with $m = 2$) together with part 1 and Theorem 3 implies
   $$D(u) \ll_\varepsilon t^{-1/2+\varepsilon} \qquad \text{for every } \varepsilon > 0,$$
   uniformly over all injective geodesic balls $B(z_0, r) \subset X$ (including shrinking balls and cusp-adjacent balls).
3. *(Exact Plancherel $L^2$-discrepancy identity and single-mode lower bound)* For every $r \in (0, r_{\max}]$ and $L^2(X)$-normalized Hecke–Maaß cusp form $u$, let $F_r(z_0) := \int_{B_{\mathbb{H}^2}(z_0, r)} (|u|^2 - \frac{3}{\pi})\,dA$. Then
   $$D_{2, r}(u)^2 := \frac{3}{\pi}\int_X |F_r(z_0)|^2\,dA(z_0) = \frac{3}{\pi}\sum_{\substack{j \ge 1\\\phi_j\text{ even}}} |h_r(t_j)|^2\,|\langle |u|^2, \phi_j\rangle|^2 + \frac{3}{4\pi^2}\int_{-\infty}^\infty |h_r(\tau)|^2\,|\langle |u|^2, E(\cdot, \tfrac{1}{2}+i\tau)\rangle|^2\,d\tau. \tag{8}$$
   Moreover, for any even Maaß cusp form $\phi_j$ and any $r \in (0, r_{\max})$, letting $X_{\mathrm{inj}}(r) := \{z_0 \in X : r_{\mathrm{inj}}(z_0) \ge r\}$,
   $$D(u) \ge \frac{|h_r(t_j)\,\langle |u|^2, \phi_j\rangle| - \int_{X \setminus X_{\mathrm{inj}}(r)} |F_r(z_0)|\,|\phi_j(z_0)|\,dA(z_0)}{\int_{X_{\mathrm{inj}}(r)} |\phi_j(z_0)|\,dA(z_0)}. \tag{9}$$

### Proof

**Part 1.** Set $\rho := 1/(2T) \le \frac{1}{2}$ and apply the Selberg pre-trace formula to the positive-definite automorphic kernel $K(z, w) = \sum_{\gamma\in\Gamma} (\phi_\rho * \phi_\rho)(\gamma z, w)$, where $\phi_\rho = a_\rho^{-1}\mathbf{1}_{B(\rho)}$:

$$\sum_{j \ge 0} \widehat{k}(t_j)\,|\phi_j(z)|^2 + \frac{1}{4\pi}\int_{-\infty}^\infty \widehat{k}(\tau)\,|E(z, \tfrac{1}{2}+i\tau)|^2\,d\tau = \sum_{\gamma \in \Gamma} (\phi_\rho * \phi_\rho)(\gamma z, z),$$

with $\widehat{k}(s) = (h_\rho(s)/a_\rho)^2 \ge 0$ for all $s \in \mathbb{R}$. For $|s| \le T$ and $u \in [0, \rho]$, $|su| \le \frac{1}{2}$, so $\cos(su) \ge \cos(\frac{1}{2}) > 0$; also $\cosh(u/2) \le \cosh(\rho/2) \le \cosh(\frac{1}{4})$. By (2), $h_\rho(s) \ge \cos(\frac{1}{2})\,h_\rho(0) \ge (\cos(\frac{1}{2})/\cosh(\frac{1}{4}))\,a_\rho$, hence $\widehat{k}(s) \ge c_0 > 0.72$ for all $|s| \le T$ (and $\widehat{k}(i/2) = 1 \ge c_0$ for $j = 0$). Also $(\phi_\rho * \phi_\rho)(w, z) \le a_\rho^{-1}\int_{\mathbb{H}^2}\phi_\rho = a_\rho^{-1} \le (\pi\rho^2)^{-1} = \frac{4}{\pi}T^2$, and $(\phi_\rho * \phi_\rho)(\gamma z, z) = 0$ whenever $d(z, \gamma z) > 2\rho = 1/T$.
- *If $y \ge 2$:* For any $\gamma$ with $c \ne 0$, $\operatorname{Im}(\gamma z) = y/|cz+d|^2 \le 1/(c^2 y) \le 1/2$, so $d(z, \gamma z) \ge \log(y/\operatorname{Im}(\gamma z)) \ge 2\log 2 > 1.386 > 1 \ge 2\rho$; thus only $c = 0$ contributes. For $\gamma = \pm T^n$, $d(z, z+n) \le 2\rho \iff |n| \le 2y\sinh\rho \le y\cosh(\frac{1}{2})/T$, so at most $1 + 2y\cosh(\frac{1}{2})/T$ integers $n$ occur. Multiplying by $\frac{4}{\pi c_0}T^2$ gives (7).
- *If $y \in [\frac{\sqrt{3}}{2}, 2]$:* If $d(z, \gamma z) \le 1$, then $\operatorname{Im}(\gamma z) \ge e^{-1}y$, so $|cz+d|^2 \le e$. Thus $|c| \le \sqrt{4e/3} < 1.91 \implies c \in \{0, 1\}$ (up to $\pm I$). For $c = 0$, $|b| \le 2y\sinh(\frac{1}{2}) \le 4\sinh(\frac{1}{2}) < 2.09$, giving $|b| \le 2$ ($5$ elements). For $c = 1$, $|d+x| \le \sqrt{e - 3/4} < 1.41 \implies |d+x| \le 1.41$, hence $|d| \le 1$ ($3$ choices). Writing $\gamma z = a - 1/(z+d)$ (since $b = ad - 1$), $|\operatorname{Re}(\gamma z) - x| \le 2\sqrt{y\operatorname{Im}(\gamma z)}\sinh(\frac{1}{2}) \le 2y e^{1/2}\sinh(\frac{1}{2}) = y(e-1)$ and $|\operatorname{Re}(1/(z+d))| = |x+d|/|z+d|^2 \le 1/(2y)$, so $|a| \le \frac{1}{2} + 1/\sqrt{3} + 2(e-1) < 4.514$, forcing $|a| \le 4$ ($9$ choices). Total elements: $M_0 \le 5 + 3 \cdot 9 = 32$.

**Part 2.** Recall Watson's formula (Watson 2002, Theorem 3; quoted in Thorner 2022, `arXiv:2201.01768v1`, Sec. 1) for $L^2(X)$-normalized Hecke–Maaß cusp forms $u, \phi_j$ ($\phi_j$ even):

$$|\langle \phi_j, |u|^2\rangle|^2 = \frac{1}{8}\,\frac{\Lambda(\tfrac{1}{2}, \phi_j)\,\Lambda(\tfrac{1}{2}, \phi_j \otimes \mathrm{Ad}^2 u)}{\Lambda(1, \mathrm{Ad}^2 \phi_j)\,\Lambda(1, \mathrm{Ad}^2 u)^2} = \frac{\pi}{8}\left|\frac{\Gamma\!\left(\frac{\frac{1}{2}+2it+it_j}{2}\right)\Gamma\!\left(\frac{\frac{1}{2}+2it-it_j}{2}\right)\Gamma\!\left(\frac{\frac{1}{2}+it_j}{2}\right)^2}{\Gamma\!\left(\frac{1+2it}{2}\right)^2\Gamma\!\left(\frac{1+2it_j}{2}\right)}\right|^2 \frac{L(\tfrac{1}{2}, \phi_j)\,L(\tfrac{1}{2}, \phi_j\otimes\mathrm{Ad}^2 u)}{L(1, \mathrm{Ad}^2 \phi_j)\,L(1, \mathrm{Ad}^2 u)^2},$$

and the Rankin–Selberg unfolding identity for Eisenstein series (Thorner 2022, Sec. 1):

$$|\langle E(\cdot, \tfrac{1}{2}+i\tau), |u|^2\rangle| = \frac{\sqrt{\pi}}{2}\left|\frac{\Gamma\!\left(\frac{\frac{1}{2}+2it+i\tau}{2}\right)\Gamma\!\left(\frac{\frac{1}{2}+2it-i\tau}{2}\right)\Gamma\!\left(\frac{\frac{1}{2}+i\tau}{2}\right)^2}{\Gamma\!\left(\frac{1+2it}{2}\right)^2\Gamma\!\left(\frac{1+2i\tau}{2}\right)}\right|\frac{|\zeta(\tfrac{1}{2}+i\tau)\,L(\tfrac{1}{2}+i\tau, \mathrm{Ad}^2 u)|}{L(1, \mathrm{Ad}^2 u)\,|\zeta(1+2i\tau)|}.$$

(Exact $\Gamma_{\mathbb{R}}(s) = \pi^{-s/2}\Gamma(s/2)$ power-of-$\pi$ checks: $\pi^{-8/4}/(\pi^{-9/2}\Gamma(\frac{1}{2})^3) = \pi$ and $\sqrt{\pi^{-8/4}/(\pi^{-4}\Gamma(\frac{1}{2})^2)} = \sqrt{\pi}$.) By Stirling's formula, both Gamma ratios are bounded by $P(s, t)^{1/2} e^{\frac{\pi}{4} Q(s, t)}$ where $Q(s, t) = 4t - |2t + s| - |2t - s|$ ($0$ for $|s| \le 2t$, and $2(2t - |s|)$ for $|s| > 2t$) and $P(s, t) = (1 + |2t+s|)^{-1/2}(1 + |2t-s|)^{-1/2}(1 + |s|)^{-1}$ (as in Young `arXiv:1306.1554v1`, Eq. (5.8)–(5.9), where $t_j^{-1} \asymp (1 + |t_j|)^{-1}$ for cusp forms $t_j \ge 1$). Under GLH and the standard lower bounds $L(1, \mathrm{Ad}^2 u)^{-1} \ll \log(t+3)$, $L(1, \mathrm{Ad}^2\phi_j)^{-1} \ll \log(t_j+3)$, $|\zeta(1+2i\tau)|^{-1} \ll \log(|\tau|+3)$, we have for all $|s| \le 2t + C\log t$ (with $t \ge 10$):

$$|\langle |u|^2, \phi_j\rangle| \ll_\varepsilon t^\varepsilon P(t_j, t)^{1/2}, \qquad |\langle |u|^2, E(\cdot, \tfrac{1}{2}+i\tau)\rangle| \ll_\varepsilon t^\varepsilon P(\tau, t)^{1/2}.$$

(Note: for $|s| \le t$, $P(s, t)^{1/2} \ll t^{-1/2}(1+|s|)^{-1/2}$; for $t \le |s| \le 2t + C\log t$, $P(s, t)^{1/2} \ll t^{-1/4}(1+|s|)^{-1/2}(1+|2t-|s||)^{-1/4} \ll t^{-1/4}(1+|s|)^{-1/2}$.) Notice also that Theorem 1 gives $y_0 \le 1/(2\sinh r) \le 1/(2r)$, hence $r y_0 \le \frac{1}{2}$. Fix $m = 2$ in Theorem 2. With Ki (2026) in Theorem 3, the former intermediate regime $t^{-41/76} < r \le t^{-1/2}$ is eliminated and absorbed into Regime A, leaving just two radius regimes:

- **Regime A ($r \le t^{-1/2}$):** Theorem 3 already yields $|\mu_u(B) - \mu(B)| \ll_\varepsilon t^{-1/2+\varepsilon}$ unconditionally.
- **Regime B ($t^{-1/2} < r \le r_{\max}$; formerly Regime C):** Choose $\delta = t^{-1/2}$. For $t \ge 10$ we have $\delta < r_{\max} < 1$, $r_{\max} + \delta/2 < 1$ (so Theorem 2.2 applies to $h_{r\pm\delta/2}$ and $h_\rho$), $\frac{1}{2}r < r - \delta/2 < r + \delta/2 < \frac{3}{2}r$ (so $r \pm \delta/2 \asymp r$), $\rho = \frac{1}{4}t^{-1/2}$, $y_0 \ll 1/r < t^{1/2}$, and $1 < 1/r < t^{1/2} < t < 2t + C\log t$. Moreover $E_{\mathrm{sm}}(r, \delta) = 6(\cosh(r+\delta/2) - \cosh r) \le 3\delta\sinh(r_{\max} + \frac{1}{2}) \ll t^{-1/2}$. Apply Cauchy–Schwarz on dyadic blocks $|s| \in [T, 2T]$ using part 1 (noting $\sum_{t_j\sim T} 1 \ll T^2$, $\int_{|\tau|\sim T} d\tau \ll T$, and $\sqrt{T^2 + y_0 T} \le T + \sqrt{y_0 T}$, with no discrete cusp forms in $|t_j| < 1$ since $t_1 \approx 9.53$):
  1. *$|s| \le 1/r$:* Using $|h_{r\pm\delta/2}(s)| \ll r^2$, $|h_\rho(s)/a_\rho| \le 1$, and $y_0 \ll 1/r$: the low continuous block $|\tau| \le 1$ contributes $\ll_\varepsilon r^2 t^{-1/2+\varepsilon}(1 + y_0^{1/2}) \ll r^{3/2} t^{-1/2+\varepsilon} \ll t^{-1/2+\varepsilon}$. Each dyadic block $1 \le T \le 1/r$ contributes, for the discrete sum, $\ll_\varepsilon r^2 t^{-1/2+\varepsilon} T^{-1/2}\cdot T(T + \sqrt{y_0 T}) = r^2 t^{-1/2+\varepsilon}(T^{3/2} + y_0^{1/2} T) \ll r^{1/2} t^{-1/2+\varepsilon} \ll t^{-1/2+\varepsilon}$, and for the continuous integral, $\ll_\varepsilon r^2 t^{-1/2+\varepsilon} T^{-1/2}\cdot T^{1/2}(T + \sqrt{y_0 T}) = r^2 t^{-1/2+\varepsilon}(T + y_0^{1/2} T^{1/2}) \ll r t^{-1/2+\varepsilon} \ll t^{-1/2+\varepsilon}$. Summing $O(\log(1/r)) = O(\log t)$ dyadic blocks absorbs the logarithm into $t^\varepsilon$.
  2. *$1/r < |s| \le t^{1/2}$:* Using $|h_{r\pm\delta/2}(s)| \ll r^{1/2} T^{-3/2}$, $|h_\rho(s)/a_\rho| \le 1$, and $P(s, t)^{1/2} \ll t^{-1/2} T^{-1/2}$, discrete contributes $\ll_\varepsilon r^{1/2} T^{-3/2} t^{-1/2+\varepsilon} T^{-1/2} T(T + \sqrt{y_0 T}) = r^{1/2} t^{-1/2+\varepsilon} + (ry_0)^{1/2} t^{-1/2+\varepsilon} T^{-1/2} \ll t^{-1/2+\varepsilon}$ (using $r \le r_{\max} < 1$, $ry_0 \le \frac{1}{2}$, and $T > 1$). Continuous is smaller by $T^{-1/2}$, contributing $\ll_\varepsilon r^{1/2} t^{-1/2+\varepsilon} T^{-1/2} + (ry_0)^{1/2} t^{-1/2+\varepsilon} T^{-1} \ll t^{-1/2+\varepsilon}$. Summing $O(\log t)$ dyadic blocks absorbs the log into $t^\varepsilon$.
  3. *$t^{1/2} < |s| \le t$:* The extra factor $|h_\rho(s)/a_\rho|^2 \ll (\rho T)^{-3} \asymp (T/t^{1/2})^{-3} = t^{3/2} T^{-3}$ gives discrete $\ll_\varepsilon r^{1/2} t^{1+\varepsilon} T^{-3}(1 + \sqrt{y_0/T}) \ll r^{1/2} t^{1+\varepsilon} T^{-3} \ll r^{1/2} t^{-1/2+\varepsilon} \ll t^{-1/2+\varepsilon}$ (since $y_0 \ll 1/r < t^{1/2} < T$, and the geometric sum over $T > t^{1/2}$ is dominated by $T \asymp t^{1/2}$). Continuous is smaller by $T^{-1/2}$.
  4. *$t < |s| \le 2t + C\log t$:* Using $P(s, t)^{1/2} \ll t^{-1/4} T^{-1/2}$ and $|h_\rho(s)/a_\rho|^2 \ll t^{3/2} T^{-3}$ (with $y_0 \ll t^{1/2} < T$, so $T + \sqrt{y_0 T} \ll T$), discrete contributes $\ll_\varepsilon r^{1/2} t^{5/4+\varepsilon} T^{-3} \ll r^{1/2} t^{-7/4+\varepsilon} \ll t^{-1/2}$. Continuous is smaller by $T^{-1/2}$.
  5. *$|s| > 2t + C\log t$:* For $C$ sufficiently large, $e^{\frac{\pi}{4}Q(s,t)} = e^{-\frac{\pi}{2}(|s| - 2t)}$ crushes the polynomial growth in $t$ and $|s|$ from the convexity bound for the $L$-functions and from $T + \sqrt{y_0 T}$, yielding $O(t^{-10})$.

Combining Regimes A–B yields $D(u) \ll_\varepsilon t^{-1/2+\varepsilon}$.

**Part 3.** Since $F_r(z_0)$ is the convolution of $|u|^2 - \frac{3}{\pi} \in L^2(X)$ with the radial point-pair invariant $\mathbf{1}_{B(r)}$, the Selberg transform multiplies each spectral coefficient by $h_r(s)$; the constant mode cancels because $\langle |u|^2 - \frac{3}{\pi}, 1\rangle = 0$, and odd $\phi_j$ vanish by Theorem 2.3. Parseval's identity in $L^2(X)$ gives (8). (Notice the Luo–Sarnak 2004 quantum variance scale $|\langle |u|^2, \phi_j\rangle|^2 \asymp_j t^{-1}$ matches $D_{2,r}(u) \asymp_r t^{-1/2}$, showing why $t^{-1/2}$ is sharp.) For (9), integrating $F_r(z_0)\overline{\phi_j(z_0)}$ over $X$ yields $h_r(t_j)\langle |u|^2, \phi_j\rangle$ identically; splitting $X = X_{\mathrm{inj}}(r) \sqcup (X \setminus X_{\mathrm{inj}}(r))$ and using $|F_r(z_0)| \le D(u)$ on $X_{\mathrm{inj}}(r)$ gives (9) by the triangle inequality. $\square$

---

## 5. Certified Hejhal Computation and Complete Audit of the 8 Exploratory Shards

<!-- CHECK: Verify all numbers against data/hecke_maass_analysis.json and verify.py stdout. -->

### 5.1 Original exploratory script `solve.py` (retained verbatim for provenance)

The 8 bundled exploratory shards (`data/results_0.json.gz`–`results_7.json.gz`, lossless deterministic `gzip -9 -n`, `mtime=0`, `448,136 B` raw $\to$ `63,490 B` compressed) were produced by `solve.py`, which performs an unregularized column-scaled SVD collocation on the inversion arc $|z| = 1$ ($x \in [0.003, 0.499]$) with truncation `cap = 10` (`T0–T3`) or `cap = 12` (`T4–T7`) around four small odd spectral parameters, followed by Monte Carlo integration (`M = 1500` points) over 128 randomly placed disks per shard.

Our audit confirms **two genuine strengths** in `solve.py` (all $8 \times 128 = 1024$ disks lift injectively to $\mathbb{H}^2$, and the importance-sampling Jacobian $0.999/\sqrt{1-x^2}$ and Euclidean-disk representation of hyperbolic balls are algebraically correct), alongside **critical numerical failures** caused by unregularized collocation without horocycle pullback:
- Because $K_{it}(2\pi n y)$ decays exponentially with $n$ on $|z| = 1$ ($y \in [\frac{\sqrt{3}}{2}, 1]$), dividing columns of the collocation matrix by their norms amplifies high-$n$ floating-point noise by $10^{4}$–$10^{26}$.
- Consequently, **all 8 shards violate the unconditional Kim–Sarnak bound** $|a_n| \le d(n)\,n^{7/64}$ (Kim 2003, Appendix 2 by Kim and Sarnak) by factors of $9.95 \times 10^{3}$ to $1.82 \times 10^{26}$, and fail Hecke multiplicativity ($a_6 = a_2 a_3$, $a_9 = a_3^2 - 1$, $a_{10} = a_2 a_5$).
- Worse, on `T4` and `T5` (`cap = 12`, smallest two eigenvalues), the unregularized objective **collapses onto the left optimization bracket** $t_0 - 0.006$, creating a spurious boundary spike that corrupts the $L^2$ normalization and yields falsely small reported discrepancies (`0.0647`, `0.0646` vs true `0.2579`, `0.2049`).

### 5.2 Certified Hejhal pullback computation (`hejhal_analysis.py`)

To obtain certified eigenforms and directly test Theorems 1, 2, and 4, `hejhal_analysis.py` implements Hejhal's horocycle-pullback algorithm (Hejhal 1992, *Mem. AMS* **97**, no. 469) in `mpmath` at `dps = 48` (`M = 20`, `Q = 30`, $Y_1 = 0.72$, independently cross-checked at $Y_2 = 0.66$) for the first **4 odd** and first **2 even** Hecke–Maaß cusp forms:

| Form | Parity | $t$ (refined) | $\lambda = \frac{1}{4}+t^2$ | `res0(Y1)` | `h4` | `h6` | `h12` | $\max_{n\le 12}|\Delta a_n(Y_1,Y_2)|$ |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `odd_0` | odd | `9.53369526135355755434424` | `91.1413453364` | `1.34e-29` | `2.29e-27` | `5.91e-24` | `1.09e-12` | `1.07e-12` |
| `odd_1` | odd | `12.173008324679677849528` | `148.4321316727` | `4.90e-29` | `8.55e-29` | `1.48e-25` | `2.56e-14` | `2.74e-14` |
| `odd_2` | odd | `14.3585095182598127798669` | `206.4167955860` | `1.78e-29` | `9.34e-29` | `4.49e-26` | `2.45e-15` | `2.42e-15` |
| `odd_3` | odd | `16.1380731715210305801983` | `260.6874056894` | `1.64e-40` | `4.33e-39` | `1.91e-37` | `5.36e-27` | `5.29e-27` |
| `even_0` | even | `13.7797513518907389442437` | `190.1315473199` | `4.79e-30` | `7.36e-29` | `1.33e-26` | `4.15e-16` | `4.14e-16` |
| `even_1` | even | `17.7385633810573778932173` | `314.9066308238` | `1.57e-45` | `6.19e-45` | `1.14e-42` | `4.04e-32` | `4.05e-32` |

All 6 forms satisfy the Ramanujan–Petersson bound $|a_n| \le d(n)$ (and hence Kim–Sarnak) for $1 \le n \le 12$ (attaining ratio `1.0000` at $n = 1$). Fast shifted-contour Bessel-$K$ evaluation ($\alpha = 0.90$, $u \in [0, 6.0]$, 240 Gauss–Legendre nodes) agrees with `mpmath` to relative error `2.41e-11` for $X \le 50$. Full-domain 2D Gauss–Legendre quadrature over $\mathcal{F} \cap \{y \le 6.5\}$ (`96 × 108` nodes, linear in $1/y$, no parity imposed) reproduces the truncated area to `3.33e-16`, verifies $6\times 6$ Gram orthonormality to `5.15e-13`, confirms the cusp tail ($Y_{\mathrm{cut}} = 6.5$ vs $8.0$ on the highest mode `even_1`) to `2.30e-15`, and verifies **Theorem 2.3's parity selection rule** numerically: $\max_{i,j\text{ odd}} |\langle |u_i|^2, u_j\rangle| = 2.78 \times 10^{-17}$.

### 5.3 Deterministic disk-mass lower bounds and Plancherel 2-mode checks

Using 2D Gauss–Legendre quadrature in geodesic polar coordinates (`28 × 48` nodes) on 16 certified injective balls (including $B(z^*, 0.378)$ just inside the Theorem 1 maximum $r_{\max} \approx 0.3781538$ and $B(i\sqrt{2}, 0.34)$ straddling the twin antinodes flanking $x = 0$):

| Form | $t$ | $D_{\mathrm{grid}} \le D(u)$ | Maximizing disk ($\mu_u(B)$ vs $\mu(B)$) | $D_{\mathrm{grid}}\sqrt{t}$ | $\langle |u|^2, \phi_{\mathrm{even},0}\rangle$ | $\langle |u|^2, \phi_{\mathrm{even},1}\rangle$ | 2-mode $D_{2,0.35}$ LB |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `odd_0` | `9.5337` | `0.544157` | `x0.00_y1.414_r0.34` (`0.8943` vs `0.3502`) | `1.6802` | `-0.37470060` | `+0.50812432` | `0.02290` |
| `odd_1` | `12.1730` | `0.430741` | `x0.00_y1.414_r0.34` (`0.7809` vs `0.3502`) | `1.5028` | `-0.25686252` | `+0.19587711` | `0.01344` |
| `odd_2` | `14.3585` | `0.162421` | `x0.15_y1.80_r0.20` (`0.2828` vs `0.1204`) | `0.6155` | `-0.24734509` | `+0.11573008` | `0.01224` |
| `odd_3` | `16.1381` | `0.202390` | `z_star_0.378` (`0.6362` vs `0.4338`) | `0.8130` | `-0.36404370` | `-0.16659116` | `0.01799` |

Notably, `odd_0` concentrates `90.08%` of its total $L^2(X)$ mass inside $B(z^*, 0.378)$ (area `43.38%`), and `odd_3` attains its largest grid discrepancy right at $B(z^*, 0.378)$. These low-frequency values are consistent with $O(t^{-1/2})$ scaling but **do not** prove the asymptotic $t \to \infty$ bound.

### 5.4 Complete per-shard audit (`results_0.json.gz`–`results_7.json.gz`)

| Shard | `cap` | Hit left bound? | $|t_{\mathrm{sh}} - t_{\mathrm{cl}}|$ | $|a_2^{\mathrm{sh}} - a_2^{\mathrm{cl}}|$ | `h6` | $\max|a_n|/\mathrm{KS}$ | Non-inj. | `shMaxD` | `clMaxD` | Mass RMSE | Max $|\Delta M|$ |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `T0` | 10 | no | `1.74e-08` | `2.16e-09` | `-1.87e-01` | `1.15e+08` | `0/128` | `0.2469` | `0.2441` | `0.0036` | `0.0197` |
| `T1` | 10 | no | `8.07e-08` | `2.00e-09` | `+2.92e-02` | `1.41e+07` | `0/128` | `0.1898` | `0.2115` | `0.0052` | `0.0330` |
| `T2` | 10 | no | `1.05e-07` | `7.94e-09` | `-2.29e-03` | `9.11e+05` | `0/128` | `0.1653` | `0.1673` | `0.0036` | `0.0164` |
| `T3` | 10 | no | `3.59e-08` | `3.13e-08` | `-5.36e-05` | `9.95e+03` | `0/128` | `0.0661` | `0.0673` | `0.0019` | `0.0069` |
| `T4` | 12 | **yes** | `6.00e-03` | `7.55e-02` | `+2.77e+11` | `1.82e+26` | `0/128` | `0.0647` | `0.2579` | `0.0867` | `0.3185` |
| `T5` | 12 | **yes** | `6.01e-03` | `1.93e-02` | `-1.06e+10` | `5.07e+24` | `0/128` | `0.0646` | `0.2049` | `0.0978` | `0.2656` |
| `T6` | 12 | no | `1.16e-08` | `8.72e-10` | `+2.02e-04` | `4.79e+09` | `0/128` | `0.1665` | `0.1859` | `0.0037` | `0.0193` |
| `T7` | 12 | no | `3.59e-08` | `3.14e-08` | `+8.42e-06` | `1.41e+08` | `0/128` | `0.0754` | `0.0750` | `0.0021` | `0.0101` |

---

## 6. Limitations and Open Problems

- `PC-014048` remains **open unconditionally**: proving $D(u) \le C(\varepsilon)\,t^{-1/2+\varepsilon}$ without GLH requires breakthrough subconvexity (in fact Lindelöf-strength control in the spectral sum) for $\mathrm{GL}_3$ and $\mathrm{GL}_3 \times \mathrm{GL}_2$ $L$-functions, or a fundamentally stronger shifted-convolution estimate.
- Theorem 3 imports the published global $L^4$ bound of Haseo Ki (2026, `arXiv:2302.02625v2`, *Ann. of Math.* **204**(2), 741–775) and the $L^\infty$ bound of Iwaniec–Sarnak (1995) (with Humphries–Khan 2025 noted for comparison and its wider congruence-subgroup scope); Theorem 4.2 imports GLH, Watson's (2002) formula, and standard $\mathrm{Re}(s)=1$ lower bounds. Theorems 1, 2, 4.1, and 4.3 are completely self-contained.
- In Theorem 1.3, the qualitative deduction $\lim_{t\to\infty} D(u) = 0$ imports Lindenstrauss (2006) and Soundararajan (2010).
- Section 5 studies only the first 4 odd and first 2 even Hecke–Maaß cusp forms ($t \le 17.74$); these finite-eigenvalue diagnostics cannot determine asymptotic decay rates.

---

## 7. Verified Primary Sources

1. W. Luo and P. Sarnak, *Quantum ergodicity of eigenfunctions on $\mathrm{PSL}_2(\mathbf{Z})\backslash\mathbf{H}^2$*, *Publ. Math. IHÉS* **81** (1995), 207–237, `doi:10.1007/BF02699377`.
2. H. Iwaniec and P. Sarnak, *$L^\infty$ norms of eigenfunctions of arithmetic surfaces*, *Ann. of Math.* **141** (1995), 301–320, `doi:10.2307/2118522`.
3. W. Luo and P. Sarnak, *Quantum variance for Hecke eigenforms*, *Ann. Sci. ÉNS* **37** (2004), 769–799, `doi:10.1016/j.ansens.2004.08.001`.
4. E. Lindenstrauss, *Invariant measures and arithmetic quantum unique ergodicity*, *Ann. of Math.* **163** (2006), 165–219, `doi:10.4007/annals.2006.163.165`.
5. K. Soundararajan, *Quantum unique ergodicity for $\mathrm{SL}_2(\mathbb{Z})\backslash\mathbb{H}$*, *Ann. of Math.* **172** (2010), 1529–1538, `doi:10.4007/annals.2010.172.1529`.
6. T. C. Watson, *Rankin triple products and quantum chaos*, Ph.D. thesis, Princeton University (2002), Theorem 3 (as quoted in Thorner 2022).
7. M. P. Young, *The quantum unique ergodicity conjecture for thin sets*, *Adv. Math.* **286** (2016), 958–1016, `doi:10.1016/j.aim.2015.09.013`, `arXiv:1306.1554v1` (Eq. (5.8)–(5.9) for the Stirling bound on the Gamma ratio involving $P(t_j, T)$ and $Q(t_j, T)$; Proposition 1.5 is already numbered Proposition 1.5 in v1, while Theorem 6.1 concerns Eisenstein series along a vertical geodesic).
8. P. Humphries, *Equidistribution in shrinking sets and $L^4$-norm bounds for automorphic forms*, *Math. Ann.* **371** (2018), 1497–1543, `doi:10.1007/s00208-018-1677-9`, `arXiv:1705.05488v2`.
9. D. Chatzakos, R. Frot, and N. Raulf, *Quantum ergodicity for shrinking balls in arithmetic hyperbolic manifolds*, `arXiv:2007.11473v2` (2021).
10. J. Thorner, *Effective quantum unique ergodicity for Hecke–Maaß newforms and Landau–Siegel zeros*, *Q. J. Math.* **73** (2022), no. 3, 1089–1102, `doi:10.1093/qmath/haab064`, `arXiv:2201.01768v1`.
11. P. Humphries and R. Khan, *$L^p$-norm bounds for automorphic forms via spectral reciprocity*, *Proc. Lond. Math. Soc.* **130** (2025), no. 6, e70061, `doi:10.1112/plms.70061`, `arXiv:2208.05613v3`.
12. P. Humphries and J. Thorner, *New variants of arithmetic quantum ergodicity*, *Comm. Math. Phys.* **406** (2025), no. 3, Paper No. 59, `doi:10.1007/s00220-024-05203-3`, `arXiv:2403.14591v2`.
13. H. H. Kim, *Functoriality for the exterior square of $\mathrm{GL}_4$ and the symmetric fourth of $\mathrm{GL}_2$* (Appendix 2 by H. H. Kim and P. Sarnak), *J. Amer. Math. Soc.* **16** (2003), 139–183, `doi:10.1090/S0894-0347-02-00410-1`.
14. C. D. Sogge, *Concerning the $L^p$ norm of spectral clusters for second-order elliptic operators on compact manifolds*, *J. Funct. Anal.* **77** (1988), 123–138, `doi:10.1016/0022-1236(88)90081-X`.
15. D. A. Hejhal, *Eigenvalues of the Laplacian for Hecke triangle groups*, *Mem. Amer. Math. Soc.* **97** (1992), no. 469, `doi:10.1090/memo/0469`.
16. H. Ki, *$L^4$-norms and sign changes of Maass forms*, *Ann. of Math.* **204** (2026), no. 2, 741–775, `doi:10.4007/annals.2026.204.2.5`, `arXiv:2302.02625v2`.

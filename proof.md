# Exact Continuum Analysis and 8,192-Row Audit of the Single-Plane-Wave Fulde–Ferrell Benchmark for `PC-002013`

## 1. Scope and Problem Statement

Physics Commons problem **`PC-002013`** (*True ground state resolving the chromomagnetic instability of gapless colour superconductors*) asks for the equilibrium ground state of cold, $\beta$-equilibrated, electrically and color-neutral three-flavor quark matter at intermediate density in the chemical-potential range where homogeneous gapless color-superconducting states (g2SC, gCFL) exhibit a negative eigenvalue of the static transverse gluon Meissner mass-squared matrix.

**This submission does *not* resolve `PC-002013`.** It does not impose electric or color neutrality, does not include three-flavor strange-quark mass splittings, and does not compute the gluon Meissner mass-squared matrix or compare crystalline, gluonic, and meson-current phases in QCD. Instead, it provides a **complete, self-contained, machine-verified analytical characterization and full 8,192-row audit** of the synthetic zero-temperature single-plane-wave Fulde–Ferrell (FF) mismatched BCS effective model accompanying the `PC-2013` benchmark archive (`solve.cpp` and `results_0.json`–`results_3.json`).

In particular, we establish three exact continuum theorems (including finite-cutoff $W$ corrections), audit all 8,192 rows against the exact analytical phase boundaries, and identify a **midpoint-quadrature cusp-aliasing artifact** explaining the apparent negative finite-$q$ curvatures in the raw `task 0` and `task 1` output column `out4`.

---

## 2. Continuum Model Formulation

From `data/solve.cpp.gz`, each row draws independent uniform parameters $u, v \in [0, 1)$ at fixed task index $t \in \{0, 1, 2, 3\}$ ($z = t + 0.5 \in \{0.5, 1.5, 2.5, 3.5\}$), setting
$$h = 0.55 + 0.4\,u \in [0.55, 0.95), \qquad W = 6 + 10\,v \in [6, 16).$$
For a single-plane-wave condensate $\Delta(\mathbf{r}) = \Delta e^{2i\mathbf{q}\cdot\mathbf{r}}$ with dimensionless gap $g = \Delta/\Delta_0$, wavevector scale $q = v_F|\mathbf{q}|/\Delta_0$, and Zeeman/Fermi-surface splitting $h = \delta\mu/\Delta_0$, the angular average over $c = \cos\theta \in [-1, 1]$ is
$$\operatorname{av}(E; q, h) = \frac{1}{2}\int_{-1}^{1} \max(|h + qc|, E)\,dc = \begin{cases} \max(h, E) & (q = 0), \\[4pt] \dfrac{H_E(h + q) - H_E(h - q)}{2q} & (q > 0), \end{cases}$$
where
$$H_E(x) = xE + \operatorname{sgn}(x)\,\frac{1}{2}\bigl(\max(0, |x| - E)\bigr)^2, \qquad H_E'(x) = \max(|x|, E).$$
The continuum zero-temperature subtracted grand potential (in units of $N_0 \Delta_0^2$, with coupling fixed by unit zero-splitting BCS gap $\Delta_0 = 1$) is
$$F_\infty(g, q, h; W) = 2\int_0^W \bigl[\operatorname{av}(x; q, h) - \operatorname{av}(\sqrt{g^2 + x^2}; q, h)\bigr]\,dx + g^2 \operatorname{arsinh}(W). \tag{1}$$
The benchmark `solve.cpp` evaluates Eq. (1) using an $l = 512$ midpoint rule on $[0, W]$, minimizes over the discrete grid $g \in \{1.2 j/64 : j = 1,\dots,64\}$, $q \in \{2.4 k/64 : k = 0,\dots,32\}$ (defaulting to the normal state $(g,q,F)=(0,0,0)$ if no grid point is negative), and outputs the finite-difference curvature at $g = 1$:
$$d_{\mathrm{disc}}(h, W, \varepsilon) = \frac{2\bigl(F_{\mathrm{disc}}(1, \varepsilon, h; W) - F_{\mathrm{disc}}(1, 0, h; W)\bigr)}{\varepsilon^2}, \qquad \varepsilon = 0.01\,z. \tag{2}$$

---

## 3. Theorem 1: Exact Closed-Form Continuum Potential, Finite-$W$ Clogston–Chandrasekhar Limit, and Unstable Sarma Branch

**Statement.** For all $g \ge 0$, $q \ge 0$, $h \ge 0$, and cutoff $W \ge h + q$:

1. **Exact closed form.** The integral (1) evaluates identically to
   $$F_\infty(g, q, h; W) = W^2 + h^2 + \frac{q^2}{3} - \frac{P(h + q; g, W) - P(h - q; g, W)}{q} + g^2\operatorname{arsinh}(W), \tag{3}$$
   where for $q = 0$ the difference quotient is replaced by $2 J(|h|; g, W)$, with $P(u; g, W) = \operatorname{sgn}(u)\,P_+(|u|; g, W)$ and
   $$J_0(g, W) = \frac{1}{2}W\sqrt{W^2 + g^2} + \frac{1}{2}g^2\operatorname{arsinh}\!\left(\frac{W}{g}\right),$$
   $$J(u; g, W) = J_0(g, W) + \mathbf{1}_{u > g}\!\left[\frac{u\sqrt{u^2 - g^2}}{2} - \frac{g^2}{2}\operatorname{arcosh}\!\left(\frac{u}{g}\right)\right],$$
   $$P_+(u; g, W) = u\,J_0(g, W) + \mathbf{1}_{u > g}\!\left[\frac{(u^2 - g^2)^{3/2}}{6} - \frac{g^2}{2}\!\left(u\operatorname{arcosh}\!\left(\frac{u}{g}\right) - \sqrt{u^2 - g^2}\right)\right].$$
2. **Exact unit BCS gap for all $W > 0$.** At $q = 0, h = 0$,
   $$\frac{\partial F_\infty}{\partial g}(g, 0, 0; W) = 2g\bigl[\operatorname{arsinh}(W) - \operatorname{arsinh}(W/g)\bigr],$$
   whose unique positive root is $g^* = 1$ for *every* cutoff $W > 0$, with condensation energy
   $$F_\infty(1, 0, 0; W) = W^2 - W\sqrt{W^2 + 1} = -\frac{1}{2} + \frac{1}{8W^2} + O(W^{-4}). \tag{4}$$
3. **Exact finite-$W$ Clogston–Chandrasekhar (Pauli) limit.** For $q = 0$ and $0 < h \le 1$, the gapped BCS state has $F_\infty(1, 0, h; W) = h^2 + W^2 - W\sqrt{W^2 + 1}$, crossing the normal state $F = 0$ at
   $$h_{\mathrm{CC}}(W) = \sqrt{W\sqrt{W^2 + 1} - W^2} \;\xrightarrow{W \to \infty}\; \frac{1}{\sqrt{2}} \approx 0.707106781187. \tag{5}$$
   At the endpoints of the `PC-2013` cutoff range:
   $$h_{\mathrm{CC}}(6) = 0.7046809078\ldots, \qquad h_{\mathrm{CC}}(16) = 0.7067621029\ldots.$$
4. **Unstable homogeneous Sarma branch.** For $q = 0$ and $0 < g < h \le W$, stationarity gives $\operatorname{arsinh}(W) - \operatorname{arsinh}(W/g) + \operatorname{arcosh}(h/g) = 0$. In the limit $W \to \infty$ this reduces to $\ln g + \operatorname{arcosh}(h/g) = 0$, i.e., $g = \sqrt{2h - 1}$ for $\frac{1}{2} < h < 1$, which is strictly a **local maximum**:
   $$\frac{\partial^2 F_\infty}{\partial g^2}(g, 0, h; \infty) = 2\!\left(1 - \frac{h}{\sqrt{h^2 - g^2}}\right) = 2\!\left(1 - \frac{h}{1 - h}\right) < 0 \quad \left(\tfrac{1}{2} < h < 1\right).$$

**Proof sketch.** By Fubini's theorem, swap the $x$- and $u$-integrals ($u = h + qc \in [h-q, h+q]$). For the normal term, $2\int_0^W \max(|u|, x)\,dx = W^2 + u^2$ for $|u| \le W$, whose uniform average over $[h-q, h+q]$ is $W^2 + h^2 + q^2/3$. For the pairing term, $\int_0^W \max(|u|, \sqrt{g^2+x^2})\,dx = J(|u|; g, W)$ is even in $u$, and direct differentiation confirms $P_+'(u; g, W) = J(u; g, W)$ for both $u < g$ and $u > g$, with continuity at $u = g$. The remaining assertions follow immediately by differentiating Eq. (3) at $q = 0$. Verified numerically in `verify.py` (`P'(u)` finite-difference check $< 10^{-6}$, exact energy & gap stationarity $< 10^{-8}$, CC crossing $< 10^{-12}$, Sarma stationarity $< 10^{-12}$). $\square$

---

## 4. Theorem 2: Exact Fulde–Ferrell Instability Window and Finite-$W$ Upper Critical Splitting

**Statement.** For a single-plane-wave Fulde–Ferrell state with $q = \eta h$ and $\eta > 1$, the small-$g$ expansion of Eq. (3) yields
$$\lim_{g \to 0^+} \frac{F_\infty(g, \eta h, h; W)}{g^2} = \operatorname{arsinh}(W) - \ln W + \ln h - 1 + \frac{1}{2}\ln(\eta^2 - 1) + \frac{1}{2\eta}\ln\!\left(\frac{\eta + 1}{\eta - 1}\right). \tag{6}$$
Minimizing Eq. (6) over $\eta > 1$ gives the exact $\eta$-equation
$$\eta^* = \coth(\eta^*) \implies \eta^* = 1.199678640258\ldots. \tag{7}$$
Setting the minimum of Eq. (6) to zero yields the exact upper critical splitting at $W = \infty$:
$$h_{\mathrm{FF}}(\infty) = \frac{1}{2\sqrt{(\eta^*)^2 - 1}} = \frac{1}{2}\sinh(\eta^*) = 0.754439780769\ldots,$$
$$q^*_{\mathrm{FF}}(\infty) = \eta^* h_{\mathrm{FF}}(\infty) = 0.905085290349\ldots,$$
with FF-to-CC ratio $h_{\mathrm{FF}}(\infty)/h_{\mathrm{CC}}(\infty) = 1.066938969958\ldots$ and FF window width $h_{\mathrm{FF}}(\infty) - h_{\mathrm{CC}}(\infty) = 0.047332999583\ldots$. Moreover, for **every finite cutoff $W \ge h_{\mathrm{FF}}(W)(1 + \eta^*)$**, using $\operatorname{arsinh}(W) - \ln W = \ln(1 + \sqrt{1 + W^{-2}})$, the exact upper critical splitting is
$$h_{\mathrm{FF}}(W) = \frac{2\,h_{\mathrm{FF}}(\infty)}{1 + \sqrt{1 + W^{-2}}} = h_{\mathrm{FF}}(\infty)\!\left(1 - \frac{1}{4W^2} + O(W^{-4})\right). \tag{8}$$
At the endpoints of the `PC-2013` cutoff range:
$$h_{\mathrm{FF}}(6) = 0.7492721426\ldots, \qquad h_{\mathrm{FF}}(16) = 0.7537044586\ldots.$$

**Proof.** For $u > 0$ and $g \ll u \le W$, expanding $J(u; g, W)$ gives
$$J(u; g, W) - \frac{W^2 + u^2}{2} = \frac{g^2}{2}\ln\!\left(\frac{W}{u}\right) + O(g^4),$$
where the $\pm g^2/4$ terms cancel identically. Integrating in $u$ gives the $O(g^2)$ coefficient of $P_+(u; g, W)$ as $\frac{1}{2}u[\ln(W/u) + 1]$. Since $q > h$, $|h - q| = q - h > 0$ and the $O(g^0)$ normal and pairing terms cancel identically ($F_\infty(0, q, h; W) = 0$), yielding Eq. (6). Differentiating the $\eta$-dependent part of Eq. (6) gives
$$\frac{d}{d\eta}\!\left[\frac{1}{2}\ln(\eta^2 - 1) + \frac{1}{2\eta}\ln\frac{\eta + 1}{\eta - 1}\right] = \frac{1}{\eta} - \frac{1}{2\eta^2}\ln\frac{\eta + 1}{\eta - 1} = 0 \iff \ln\frac{\eta + 1}{\eta - 1} = 2\eta \iff \eta = \coth(\eta).$$
Substituting $\frac{1}{2\eta^*}\ln\frac{\eta^*+1}{\eta^*-1} = 1$ back into Eq. (6) cancels the $-1$ identically, leaving $\operatorname{arsinh}(W) - \ln W + \ln(h\sqrt{(\eta^*)^2 - 1}) = 0$, which solves immediately to Eq. (8). Verified in `verify.py` against Eq. (3) at $g = 10^{-3}$ for $W = 6, 10, 16$ (`|F/g^2| < 1e-5`). $\square$

---

## 5. Theorem 3: Exact Finite-$q$ Curvature Identity and Quadrature-Aliasing Artifact

**Statement.** For every $(h, W, \varepsilon)$ satisfying $0 < \varepsilon \le h$ and $h + \varepsilon \le 1$, the exact continuum finite-$q$ curvature at $g = 1$ is identically constant and strictly positive:
$$d_\infty(h, W, \varepsilon) \equiv \frac{2\bigl(F_\infty(1, \varepsilon, h; W) - F_\infty(1, 0, h; W)\bigr)}{\varepsilon^2} = +\frac{2}{3} = 0.666666666667\ldots. \tag{9}$$

**Proof.** When $h + \varepsilon \le 1$, every integration point $u \in [h - \varepsilon, h + \varepsilon]$ satisfies $|u| \le 1 \le \sqrt{1 + x^2}$ for all $x \ge 0$. Hence $\mathbf{1}_{|u| > 1} = 0$ identically and $P(h + \varepsilon; 1, W) - P(h - \varepsilon; 1, W) = 2\varepsilon J_0(1, W)$, so the pairing term is completely independent of $\varepsilon$. Equation (3) reduces to
$$F_\infty(1, \varepsilon, h; W) - F_\infty(1, 0, h; W) = \frac{\varepsilon^2}{3},$$
which yields $d_\infty = +\frac{2}{3}$ immediately. $\square$

**Domain consequence and aliasing diagnosis.** Across the entire `PC-2013` parameter domain ($h \le 0.95$, $\varepsilon = 0.01 z \le 0.035$), we have $h + \varepsilon \le 0.985 < 1$, so the continuum curvature is **strictly $+\frac{2}{3}$ everywhere**. No local finite-$q$ instability exists at $g = 1$ in this parameter range; the negative curvatures observed in `task 0` and `task 1` are **pure numerical artifacts** of evaluating the midpoint rule with step $\Delta x = W/512 \in [0.0117, 0.03125]$ across the piecewise-linear cusp at $x = h$ and dividing the resulting cusp-aliasing error by $\varepsilon^2$. When $\varepsilon = 0.005 < \Delta x$ (`task 0`), the midpoint grid frequently misses $[h - \varepsilon, h + \varepsilon]$ altogether, collapsing $F_{\mathrm{disc}}(1,\varepsilon,h) - F_{\mathrm{disc}}(1,0,h)$ to zero plus floating-point rounding noise.

---

## 6. Full Audit of the 8,192-Row Archive (`results_0.json.gz`–`results_3.json.gz`)

All 6 compressed source artifacts in `data/manifest.json` pass SHA-256 and byte-length verification. All **8,192 rows** ($4$ tasks $\times$ $2,048$ rows) pass schema, finiteness, range, and physical-bound checks, with **0 boundary violations** against the exact analytical limits $h_{\mathrm{CC}}(W)$ and $h_{\mathrm{FF}}(W)$ (`spot_err = 8.46e-09` against an independent Python implementation of `solve.cpp`'s discrete `F_disc` on the first 4 rows of every shard):

| Shard | $z$ | $\varepsilon$ | BCS (`g>0, q=0`) | FF (`g>0, q>0`) | Normal (`g=0`) | `out4` mean | `out4` std | `out4` min | `out4` max | `out4 < 0` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `results_0.json.gz` | 0.5 | 0.005 | 773 | 242 | 1,033 | 0.649668 | 1.113313 | $-5.418\times 10^{-8}$ | 6.013715 | 558 / 2,048 |
| `results_1.json.gz` | 1.5 | 0.015 | 788 | 228 | 1,032 | 0.672490 | 0.389334 | $-2.211\times 10^{-10}$ | 2.064184 | 2 / 2,048 |
| `results_2.json.gz` | 2.5 | 0.025 | 798 | 247 | 1,003 | 0.665300 | 0.138382 | 0.354491 | 1.236850 | 0 / 2,048 |
| `results_3.json.gz` | 3.5 | 0.035 | 816 | 217 | 1,015 | 0.667861 | 0.063418 | 0.548288 | 0.909576 | 0 / 2,048 |
| **Total** | — | — | **3,175 (38.76%)** | **934 (11.40%)** | **4,083 (49.84%)** | — | — | — | — | **560 / 8,192** |

Key quantitative checks:
- **Zero phase-boundary violations:** `0` BCS rows have $h > h_{\mathrm{CC}}(W) + 0.001$; `0` FF rows have $h > h_{\mathrm{FF}}(W)$; `0` Normal rows have $h < h_{\mathrm{FF}}(W) - 0.002$.
- **Exact FF wavevector ratio:** For the $n = 144$ FF rows near $h_{\mathrm{FF}}$ ($h > 0.745$), $q^*/h \in [1.1956, 1.2079]$ with mean **`1.2019`**, matching the exact transcendental root $\eta^* = 1.199678640258$ within the discrete grid step $\Delta q = 2.4/64 = 0.0375$.
- **Curvature convergence:** As $\varepsilon$ increases above $\Delta x = W/512$, `out4` mean stays locked onto $+\frac{2}{3} = 0.666667$ while `out4` std collapses from `1.113313` (`task 0`) to `0.063418` (`task 3`), and negative counts drop strictly from `558` → `2` → `0` → `0`.

---

## 7. Explicit Limitations Relative to Open Problem `PC-002013`

1. The audited benchmark is a **single-channel, zero-temperature, synthetic weak-coupling BCS/FF model** with no color gauge fields, no electric or color neutrality constraints, and no strange-quark mass splitting.
2. In real dense three-flavor QCD, the chromomagnetic instability of gapless 2SC and gCFL matter (`hep-ph/0407049`, `hep-ph/0410401`) produces imaginary Meissner masses for specific gluon channels when gapless quasiparticles are present ($h > g$). Candidate resolutions include multi-plane-wave crystalline pairing (`hep-ph/0008208`, `1302.4264`), gluonic vector condensates (`hep-ph/0507303`), meson supercurrents, and mixed phases (`0709.4635`, `1005.4814`).
3. Determining the true global minimum of neutral three-flavor QCD in the gCFL instability window remains **open**.

---

## 8. Verified Literature References

- K. Fukushima and T. Hatsuda, *The phase diagram of dense QCD*, Rept. Prog. Phys. **74**, 014001 (2011), [arXiv:1005.4814](https://arxiv.org/abs/1005.4814).
- R. Anglani, R. Casalbuoni, M. Ciminale, R. Gatto, N. Ippolito, M. Mannarelli, and M. Ruggieri, *Crystalline color superconductors*, Rev. Mod. Phys. **86**, 509–561 (2014), [arXiv:1302.4264](https://arxiv.org/abs/1302.4264).
- M. G. Alford, K. Rajagopal, T. Schäfer, and A. Schmitt, *Color superconductivity in dense quark matter*, Rev. Mod. Phys. **80**, 1455 (2008), [arXiv:0709.4635](https://arxiv.org/abs/0709.4635).
- M. Huang and I. A. Shovkovy, *Chromomagnetic instability in dense quark matter*, Phys. Rev. D **70**, 051501(R) (2004), [arXiv:hep-ph/0407049](https://arxiv.org/abs/hep-ph/0407049).
- R. Casalbuoni, R. Gatto, M. Mannarelli, G. Nardulli, and M. Ruggieri, *Meissner masses in the gCFL phase of QCD*, [arXiv:hep-ph/0410401](https://arxiv.org/abs/hep-ph/0410401).
- E. V. Gorbar, M. Hashimoto, and V. A. Miransky, *Gluonic phase in neutral two-flavor dense QCD*, Phys. Lett. B **632**, 305–312 (2006), [arXiv:hep-ph/0507303](https://arxiv.org/abs/hep-ph/0507303).
- M. G. Alford, J. A. Bowers, and K. Rajagopal, *Crystalline color superconductivity*, Phys. Rev. D **63**, 074016 (2001), [arXiv:hep-ph/0008208](https://arxiv.org/abs/hep-ph/0008208).

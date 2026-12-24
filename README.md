# PC-002013: Exact Continuum Analysis & 8,192-Row Audit of the Single-Plane-Wave Fulde–Ferrell Benchmark

Partial, machine-verified mathematical-physics contribution to Physics Commons problem **`PC-002013`** (*True ground state resolving the chromomagnetic instability of gapless colour superconductors*).

> **Scope note:** This submission does **not** resolve open problem `PC-002013` in neutral three-flavor QCD. It provides exact closed-form continuum theorems, finite-cutoff phase boundaries, and a complete 8,192-row audit of the synthetic single-plane-wave Fulde–Ferrell (FF) mismatched BCS effective model in the `PC-2013` archive.

## Summary of Verified Results

1. **Theorem 1 (Exact closed-form grand potential & finite-$W$ Clogston–Chandrasekhar limit):**
   - Evaluates the zero-temperature subtracted shell integral $F_\infty(g, q, h; W)$ in exact closed form for all $h + q \le W$.
   - Proves the exact unit BCS gap $g^* = 1$ for every $W > 0$, condensation energy $F_\infty(1, 0, 0; W) = W^2 - W\sqrt{W^2+1}$, exact finite-$W$ Pauli limit $h_{\mathrm{CC}}(W) = \sqrt{W\sqrt{W^2+1} - W^2} \to 1/\sqrt{2} \approx 0.707106781187$ ($h_{\mathrm{CC}}(6) = 0.7046809078$, $h_{\mathrm{CC}}(16) = 0.7067621029$), and instability ($\partial_g^2 F_\infty < 0$) of the homogeneous Sarma branch $g = \sqrt{2h - 1}$.
2. **Theorem 2 (Exact Fulde–Ferrell upper critical splitting & finite-$W$ scaling):**
   - Derives $\eta^* = \coth(\eta^*) = 1.199678640258$, $h_{\mathrm{FF}}(\infty) = \frac{1}{2}\sinh(\eta^*) = 0.754439780769$, $q^*_{\mathrm{FF}}(\infty) = 0.905085290349$, and exact FF window width $h_{\mathrm{FF}}(\infty) - h_{\mathrm{CC}}(\infty) = 0.047332999583$.
   - Proves the exact finite-cutoff law $h_{\mathrm{FF}}(W) = 2 h_{\mathrm{FF}}(\infty)/(1 + \sqrt{1 + W^{-2}})$ ($h_{\mathrm{FF}}(6) = 0.7492721426$, $h_{\mathrm{FF}}(16) = 0.7537044586$).
3. **Theorem 3 (Exact finite-$q$ curvature $d_\infty = +\frac{2}{3}$ & cusp-aliasing diagnosis):**
   - Proves that across the entire `PC-2013` parameter domain ($h \le 0.95$, $\varepsilon \le 0.035 \implies h + \varepsilon < 1$), the exact continuum curvature at $g = 1$ is identically **$d_\infty = +\frac{2}{3}$** (strictly positive; zero gapless quasiparticles).
   - Diagnoses the `558/2,048` negative `out4` values in `task 0` (`min = -5.418e-08`) and `2/2,048` in `task 1` (`min = -2.211e-10`) as midpoint-quadrature cusp-aliasing/rounding artifacts at $\varepsilon < \Delta x = W/512$, disappearing identically at `task 2` and `task 3` (`0/4,096` negative).
4. **Full 8,192-row dataset audit (`results_0.json.gz`–`results_3.json.gz`):**
   - Verifies SHA-256 and byte sizes of all 6 compressed artifacts in `data/manifest.json`.
   - Classifies all 8,192 rows: **3,175 BCS (38.76%)**, **934 FF (11.40%)**, **4,083 Normal (49.84%)** with **0/0/0** phase-boundary violations and spot-check error `8.46e-09` vs `solve.cpp`.
   - Near $h_{\mathrm{FF}}$ ($h > 0.745$, $n = 144$), `q*/h` spans `[1.1956, 1.2079]` with mean **`1.2019`** (matching $\eta^* = 1.199679$).

## Reproduction

Pure Python 3 standard library only (zero external packages):

```sh
PYTHONDONTWRITEBYTECODE=1 sh verify.sh
```

Verified byte-identical across two consecutive runs with **12/12 fail-closed tamper tests** rejected.
- `check_output.txt` SHA-256: `ded07eb513ce2766ebc385a8dd551fd83ccef68ae0abab6b89c420fdfa650250`

## Repository Contents

- `proof.md` — exact closed-form derivations, finite-$W$ laws, 8,192-row audit table, limitations, and verified literature references
- `verify.py` / `verify.sh` — self-contained pure-stdlib verifier + 12/12 fail-closed tamper tests
- `check_output.txt` — exact stdout of `PYTHONDONTWRITEBYTECODE=1 sh verify.sh`
- `candidate.json` — machine-readable summary of verified results and dataset diagnostics
- `log.md` — concise verification log
- `data/` — deterministically compressed (`gzip -9 -n`, `mtime=0`) source artifacts and `data/manifest.json`
- `trace/events.jsonl` — sanitized verification trace

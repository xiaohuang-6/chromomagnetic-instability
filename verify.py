#!/usr/bin/env python3
"""Self-contained pure-stdlib verifier for PC-002013 partial-result submission."""

import gzip
import hashlib
import json
import math
import os
import statistics
import sys
import tempfile

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(BASE_DIR, "data")
MANIFEST_PATH = os.path.join(DATA_DIR, "manifest.json")

EXPECTED_COLS = ["u", "v", "scan", "out1", "out2", "out3", "out4"]
EXPECTED_TOTAL_ROWS = 8192
EXPECTED_BCS = 3175
EXPECTED_FF = 934
EXPECTED_NORM = 4083


def j0_pair(g, W):
    return 0.5 * W * math.hypot(g, W) + 0.5 * g * g * math.asinh(W / g)


def j_pair(u, g, W):
    u = abs(u)
    base = j0_pair(g, W)
    if u <= g:
        return base
    x0 = math.sqrt(u * u - g * g)
    return base + 0.5 * u * x0 - 0.5 * g * g * math.acosh(u / g)


def p_plus_pair(u, g, W):
    base = j0_pair(g, W)
    if u <= g:
        return u * base
    x0 = math.sqrt(u * u - g * g)
    return u * base + (x0 ** 3) / 6.0 - 0.5 * g * g * (u * math.acosh(u / g) - x0)


def p_sym_pair(u, g, W):
    return math.copysign(p_plus_pair(abs(u), g, W), u)


def F_exact_cont(g, q, h, W):
    """Exact closed-form continuum grand potential for h + q <= W."""
    if h + q > W:
        raise ValueError("h + q exceeds cutoff W")
    i_norm = W * W + h * h + (q * q) / 3.0
    if q < 1e-12:
        i_pair = 2.0 * j_pair(h, g, W)
    else:
        i_pair = (p_sym_pair(h + q, g, W) - p_sym_pair(h - q, g, W)) / q
    return i_norm - i_pair + g * g * math.asinh(W)


def F_disc(g, q, h, W, l=512):
    """Exact midpoint-quadrature formula matching solve.cpp."""
    def av(E):
        if q < 1e-10:
            return max(h, E)
        def H(x):
            t = max(0.0, abs(x) - E)
            return x * E + math.copysign(0.5 * t * t, x)
        return (H(h + q) - H(h - q)) / (2.0 * q)

    s = 0.0
    for j in range(l):
        x = W * (j + 0.5) / l
        s += av(x) - av(math.hypot(g, x))
    return 2.0 * W * s / l + g * g * math.asinh(W)


def h_cc_W(W):
    """Exact finite-W Clogston-Chandrasekhar (Pauli) critical splitting."""
    return math.sqrt(W * math.hypot(1.0, W) - W * W)


def solve_eta_star():
    """Unique root eta* > 1 of eta = coth(eta)."""
    lo, hi = 1.05, 1.5
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if 1.0 / math.tanh(mid) > mid:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def h_ff_W(W, eta_star):
    """Exact finite-W Fulde-Ferrell upper critical splitting."""
    h_inf = 1.0 / (2.0 * math.sqrt(eta_star * eta_star - 1.0))
    return h_inf * 2.0 / (1.0 + math.sqrt(1.0 + 1.0 / (W * W)))


def verify_manifest(manifest_path, data_dir):
    with open(manifest_path, "r", encoding="utf-8") as f:
        manifest = json.load(f)
    if manifest.get("schema") != "pc-data-manifest-v1":
        raise ValueError("Invalid manifest schema")
    if manifest.get("problem_id") != "PC-002013":
        raise ValueError("Invalid manifest problem_id")
    artifacts = manifest.get("artifacts", {})
    expected_files = [
        "problem.json.gz",
        "solve.cpp.gz",
        "results_0.json.gz",
        "results_1.json.gz",
        "results_2.json.gz",
        "results_3.json.gz",
    ]
    if set(artifacts.keys()) != set(expected_files):
        raise ValueError("Manifest artifact set mismatch")
    for name in expected_files:
        path = os.path.join(data_dir, name)
        with open(path, "rb") as f:
            raw = f.read()
        digest = hashlib.sha256(raw).hexdigest()
        meta = artifacts[name]
        if digest != meta["sha256"]:
            raise ValueError(f"SHA-256 mismatch for {name}")
        if len(raw) != meta["bytes"]:
            raise ValueError(f"Byte-length mismatch for {name}")
    return len(expected_files)


def verify_theorems(eta_star_override=None, expected_curv=2.0 / 3.0):
    # Theorem 1: exact antiderivative, BCS gap, condensation energy, CC limit, Sarma branch
    g_test, W_test, eps = 0.8, 10.0, 1e-7
    for u in (0.3, 1.0, 1.5):
        fd = (p_plus_pair(u + eps, g_test, W_test) - p_plus_pair(u - eps, g_test, W_test)) / (2.0 * eps)
        err = abs(fd - j_pair(u, g_test, W_test))
        if err > 1e-6:
            raise ValueError(f"P'(u) mismatch at u={u}: {err}")

    for W in (6.0, 10.0, 16.0):
        f_bcs = F_exact_cont(1.0, 0.0, 0.0, W)
        f_exact = W * W - W * math.hypot(1.0, W)
        if abs(f_bcs - f_exact) > 1e-12:
            raise ValueError(f"BCS condensation energy mismatch at W={W}")
        df = (F_exact_cont(1.0 + 1e-6, 0.0, 0.0, W) - F_exact_cont(1.0 - 1e-6, 0.0, 0.0, W)) / 2e-6
        if abs(df) > 1e-8:
            raise ValueError(f"BCS gap stationarity failed at W={W}: {df}")
        hcc = h_cc_W(W)
        if abs(F_exact_cont(1.0, 0.0, hcc, W)) > 1e-12:
            raise ValueError(f"CC crossing failed at W={W}")

    # Sarma branch W -> inf check: g = sqrt(2h - 1) for h in (0.5, 1)
    for h_s in (0.6, 0.75, 0.9):
        g_s = math.sqrt(2.0 * h_s - 1.0)
        stat = math.log(g_s) + math.acosh(h_s / g_s)
        if abs(stat) > 1e-12:
            raise ValueError(f"Sarma stationarity failed at h={h_s}: {stat}")
        # Second derivative d^2/dg^2 F_inf(g, 0, h; inf) = 2 * [1 - h / sqrt(h^2 - g^2)] < 0
        d2 = 2.0 * (1.0 - h_s / math.sqrt(h_s * h_s - g_s * g_s))
        if d2 >= 0.0:
            raise ValueError(f"Sarma branch not a local maximum at h={h_s}: {d2}")

    # Theorem 2: FF transcendental equation & finite-W upper critical splitting
    eta_star = solve_eta_star() if eta_star_override is None else eta_star_override
    if abs(eta_star - 1.0 / math.tanh(eta_star)) > 1e-12:
        raise ValueError("eta* does not satisfy eta = coth(eta)")
    h_ff_inf = 1.0 / (2.0 * math.sqrt(eta_star * eta_star - 1.0))
    if abs(h_ff_inf - 0.5 * math.sinh(eta_star)) > 1e-12:
        raise ValueError("h_FF(inf) identity mismatch")
    q_ff_inf = eta_star * h_ff_inf

    # Check finite-W h_FF(W) against tiny-g F_exact_cont root at W = 6, 10, 16
    for W in (6.0, 10.0, 16.0):
        hw = h_ff_W(W, eta_star)
        g_tiny = 1e-3
        f_at = F_exact_cont(g_tiny, eta_star * hw, hw, W) / (g_tiny * g_tiny)
        if abs(f_at) > 1e-5:
            raise ValueError(f"h_FF(W) coefficient mismatch at W={W}: {f_at}")

    # Theorem 3: exact continuum curvature d_inf = +2/3 across PC-2013 domain
    max_curv_err = 0.0
    for h in (0.55, 0.70, 0.85, 0.95):
        for W in (6.0, 10.0, 16.0):
            for eps_q in (0.005, 0.015, 0.025, 0.035):
                if h + eps_q >= 1.0:
                    raise ValueError("Test point violates h + eps < 1")
                d_val = 2.0 * (F_exact_cont(1.0, eps_q, h, W) - F_exact_cont(1.0, 0.0, h, W)) / (eps_q * eps_q)
                err = abs(d_val - expected_curv)
                if err > max_curv_err:
                    max_curv_err = err
    if max_curv_err > 1e-6:
        raise ValueError(f"Curvature identity error too large: {max_curv_err}")

    return eta_star, h_ff_inf, q_ff_inf, max_curv_err


def load_shards(data_dir):
    shards = []
    for t in range(4):
        path = os.path.join(data_dir, f"results_{t}.json.gz")
        with gzip.open(path, "rt", encoding="utf-8") as f:
            shards.append((t, json.load(f)))
    return shards


def audit_dataset(shards, eta_star, check_spot=True, strict_bcs=True, strict_ff=True, strict_norm=True):
    total_rows = 0
    n_bcs = n_ff = n_norm = 0
    bcs_viol = ff_viol = norm_viol = 0
    max_spot_err = 0.0
    task_stats = []
    ff_near_hc = []

    for t, obj in shards:
        if obj.get("pc") != 2013:
            raise ValueError(f"Shard {t}: unexpected pc={obj.get('pc')}")
        if obj.get("task") != t:
            raise ValueError(f"Shard {t}: unexpected task={obj.get('task')}")
        if obj.get("columns") != EXPECTED_COLS:
            raise ValueError(f"Shard {t}: unexpected columns={obj.get('columns')}")
        rows = obj.get("rows")
        if not isinstance(rows, list) or len(rows) != 2048:
            raise ValueError(f"Shard {t}: expected 2048 rows")

        curvs = []
        tb = tf = tn = tneg = 0
        for idx, row in enumerate(rows):
            if not isinstance(row, list) or len(row) != 7:
                raise ValueError(f"Shard {t} row {idx}: bad length")
            if not all(isinstance(x, (int, float)) and math.isfinite(x) for x in row):
                raise ValueError(f"Shard {t} row {idx}: non-finite value")
            u, v, z, g, q, fmin, curv = row
            if not (0.0 <= u < 1.0 and 0.0 <= v < 1.0):
                raise ValueError(f"Shard {t} row {idx}: u or v out of [0,1)")
            if abs(z - (t + 0.5)) > 1e-12:
                raise ValueError(f"Shard {t} row {idx}: scan z mismatch")
            if not (0.0 <= g <= 1.2 + 1e-12 and 0.0 <= q <= 1.2 + 1e-12 and fmin <= 1e-12):
                raise ValueError(f"Shard {t} row {idx}: physical bound violation")

            h = 0.55 + 0.4 * u
            W = 6.0 + 10.0 * v
            if g == 0.0:
                if q != 0.0 or fmin != 0.0:
                    raise ValueError(f"Shard {t} row {idx}: inconsistent normal row")
                tn += 1
                n_norm += 1
                if h < h_ff_W(W, eta_star) - 0.002:
                    norm_viol += 1
            elif q == 0.0:
                tb += 1
                n_bcs += 1
                if h > h_cc_W(W) + 0.001:
                    bcs_viol += 1
            else:
                tf += 1
                n_ff += 1
                if h > h_ff_W(W, eta_star):
                    ff_viol += 1
                if h > 0.745:
                    ff_near_hc.append(q / h)

            if check_spot and idx < 4:
                eps_q = 0.01 * z
                if g > 0.0:
                    f_ref = F_disc(g, q, h, W, 512)
                    max_spot_err = max(max_spot_err, abs(f_ref - fmin))
                c_ref = 2.0 * (F_disc(1.0, eps_q, h, W, 512) - F_disc(1.0, 0.0, h, W, 512)) / (eps_q * eps_q)
                max_spot_err = max(max_spot_err, abs(c_ref - curv))

            curvs.append(curv)
            if curv < 0.0:
                tneg += 1
            total_rows += 1

        task_stats.append({
            "task": t,
            "z": t + 0.5,
            "eps": 0.01 * (t + 0.5),
            "bcs": tb,
            "ff": tf,
            "norm": tn,
            "mean": statistics.mean(curvs),
            "std": statistics.stdev(curvs),
            "min": min(curvs),
            "max": max(curvs),
            "neg": tneg,
        })

    if total_rows != EXPECTED_TOTAL_ROWS:
        raise ValueError(f"Expected {EXPECTED_TOTAL_ROWS} rows, got {total_rows}")
    if (n_bcs, n_ff, n_norm) != (EXPECTED_BCS, EXPECTED_FF, EXPECTED_NORM):
        raise ValueError(f"Phase counts mismatch: {(n_bcs, n_ff, n_norm)}")
    if strict_bcs and bcs_viol > 0:
        raise ValueError(f"BCS boundary violations: {bcs_viol}")
    if strict_ff and ff_viol > 0:
        raise ValueError(f"FF boundary violations: {ff_viol}")
    if strict_norm and norm_viol > 0:
        raise ValueError(f"Normal boundary violations: {norm_viol}")
    if check_spot and max_spot_err > 1e-8:
        raise ValueError(f"Spot-check solve.cpp mismatch: {max_spot_err}")

    return {
        "total_rows": total_rows,
        "bcs": n_bcs,
        "ff": n_ff,
        "norm": n_norm,
        "bcs_viol": bcs_viol,
        "ff_viol": ff_viol,
        "norm_viol": norm_viol,
        "max_spot_err": max_spot_err,
        "ff_ratio_mean": statistics.mean(ff_near_hc),
        "ff_ratio_n": len(ff_near_hc),
        "ff_ratio_min": min(ff_near_hc),
        "ff_ratio_max": max(ff_near_hc),
        "task_stats": task_stats,
    }


def _clone_shards(shards):
    return [(t, json.loads(json.dumps(obj))) for t, obj in shards]


def run_tamper_tests(shards, eta_star):
    tests = []

    def expect_fail(name, fn):
        try:
            fn()
        except Exception:
            tests.append((name, True))
            return
        tests.append((name, False))

    # 1. Tampered manifest digest
    def t_manifest_sha():
        with tempfile.TemporaryDirectory() as td:
            with open(MANIFEST_PATH, "r", encoding="utf-8") as f:
                m = json.load(f)
            m["artifacts"]["problem.json.gz"]["sha256"] = "0" * 64
            mp = os.path.join(td, "manifest.json")
            with open(mp, "w", encoding="utf-8") as f:
                json.dump(m, f)
            verify_manifest(mp, DATA_DIR)

    # 2. Tampered manifest byte length
    def t_manifest_bytes():
        with tempfile.TemporaryDirectory() as td:
            with open(MANIFEST_PATH, "r", encoding="utf-8") as f:
                m = json.load(f)
            m["artifacts"]["solve.cpp.gz"]["bytes"] += 1
            mp = os.path.join(td, "manifest.json")
            with open(mp, "w", encoding="utf-8") as f:
                json.dump(m, f)
            verify_manifest(mp, DATA_DIR)

    # 3. Wrong eta*
    def t_bad_eta():
        verify_theorems(eta_star_override=1.25)

    # 4. Wrong curvature constant
    def t_bad_curv():
        verify_theorems(expected_curv=1.0 / 3.0)

    # 5. Wrong pc id
    def t_bad_pc():
        s = _clone_shards(shards)
        s[0][1]["pc"] = 9999
        audit_dataset(s, eta_star, check_spot=False)

    # 6. Wrong column schema
    def t_bad_cols():
        s = _clone_shards(shards)
        s[0][1]["columns"][0] = "bad"
        audit_dataset(s, eta_star, check_spot=False)

    # 7. Dropped row
    def t_drop_row():
        s = _clone_shards(shards)
        s[0][1]["rows"].pop()
        audit_dataset(s, eta_star, check_spot=False)

    # 8. NaN entry
    def t_nan_entry():
        s = _clone_shards(shards)
        s[0][1]["rows"][0][6] = float("nan")
        audit_dataset(s, eta_star, check_spot=False)

    # 9. Positive fmin
    def t_pos_fmin():
        s = _clone_shards(shards)
        s[2][1]["rows"][0][5] = 0.01
        audit_dataset(s, eta_star, check_spot=False)

    # 10. Normal row with nonzero q
    def t_inconsistent_norm():
        s = _clone_shards(shards)
        s[0][1]["rows"][0][4] = 0.1
        audit_dataset(s, eta_star, check_spot=False)

    # 11. Tampered curvature value caught by spot check
    def t_spot_curv():
        s = _clone_shards(shards)
        s[0][1]["rows"][0][6] += 1e-4
        audit_dataset(s, eta_star, check_spot=True)

    # 12. Scan z mismatch
    def t_bad_z():
        s = _clone_shards(shards)
        s[1][1]["rows"][0][2] = 9.9
        audit_dataset(s, eta_star, check_spot=False)

    expect_fail("manifest_sha256", t_manifest_sha)
    expect_fail("manifest_bytes", t_manifest_bytes)
    expect_fail("wrong_eta_star", t_bad_eta)
    expect_fail("wrong_curvature_constant", t_bad_curv)
    expect_fail("wrong_pc_id", t_bad_pc)
    expect_fail("wrong_columns", t_bad_cols)
    expect_fail("dropped_row", t_drop_row)
    expect_fail("nan_entry", t_nan_entry)
    expect_fail("positive_fmin", t_pos_fmin)
    expect_fail("inconsistent_normal_row", t_inconsistent_norm)
    expect_fail("spot_check_curvature", t_spot_curv)
    expect_fail("bad_scan_z", t_bad_z)

    passed = sum(1 for _, ok in tests if ok)
    if passed != len(tests):
        failed = [n for n, ok in tests if not ok]
        raise RuntimeError(f"Tamper tests failed to reject: {failed}")
    return passed, len(tests)


def main():
    n_artifacts = verify_manifest(MANIFEST_PATH, DATA_DIR)
    eta_star, h_ff_inf, q_ff_inf, max_curv_err = verify_theorems()
    shards = load_shards(DATA_DIR)
    audit = audit_dataset(shards, eta_star)
    t_ok, t_tot = run_tamper_tests(shards, eta_star)

    print("PC-002013 VERIFICATION PASS")
    print(f"manifest_artifacts_verified: {n_artifacts}/6")
    print(f"h_cc_inf: {1.0 / math.sqrt(2.0):.12f} (W=6: {h_cc_W(6.0):.10f}, W=16: {h_cc_W(16.0):.10f})")
    print(f"eta_star: {eta_star:.12f}")
    print(f"h_ff_inf: {h_ff_inf:.12f} (W=6: {h_ff_W(6.0, eta_star):.10f}, W=16: {h_ff_W(16.0, eta_star):.10f})")
    print(f"q_ff_inf: {q_ff_inf:.12f}")
    print(f"ff_window_inf: {h_ff_inf - 1.0 / math.sqrt(2.0):.12f}")
    print(f"exact_curvature_d_inf: 2/3 (max_err={max_curv_err:.2e})")
    print(
        f"dataset_records_verified: {audit['total_rows']} "
        f"(BCS={audit['bcs']}, FF={audit['ff']}, Norm={audit['norm']}, "
        f"boundary_violations={audit['bcs_viol']}/{audit['ff_viol']}/{audit['norm_viol']}, "
        f"spot_err={audit['max_spot_err']:.2e})"
    )
    print(
        f"ff_ratio_near_hff: n={audit['ff_ratio_n']} "
        f"mean={audit['ff_ratio_mean']:.4f} range=[{audit['ff_ratio_min']:.4f}, {audit['ff_ratio_max']:.4f}]"
    )
    for st in audit["task_stats"]:
        print(
            f"  results_{st['task']}.json.gz: z={st['z']:.1f} eps={st['eps']:.3f} "
            f"BCS={st['bcs']} FF={st['ff']} Norm={st['norm']} "
            f"out4_mean={st['mean']:.6f} out4_std={st['std']:.6f} "
            f"min={st['min']:.3e} max={st['max']:.6f} neg={st['neg']}/2048"
        )
    print(f"tamper_tests_rejected: {t_ok}/{t_tot}")


if __name__ == "__main__":
    main()

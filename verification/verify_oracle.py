#!/usr/bin/env python3
"""Independent Tier-A Python 3 + NumPy/SciPy verification oracle for moonbit-dmd.

Cross-checks:
  1. Verbatim OSI Apache-2.0 LICENSE LF SHA-256
  2. Exact DMD (Tu et al. 2014) vs independent NumPy SVD + eig (s & ms invariance)
  3. Forward-Backward DMD (Dawson et al. 2016) vs NumPy + scipy.linalg.sqrtm
  4. Time-Delay Hankel-DMD vs independent NumPy Hankel SVD + eig
  5. DMD with Control (DMDc unknown-B two-SVD) vs independent NumPy two-SVD
  6. SINDy (Central4 + Savitzky-Golay + STLSQ & SR3) vs independent NumPy + SciPy
  7. 3-backend parity (js vs wasm-gc vs native) on cmd/main and cmd/audit_suite
"""

from __future__ import annotations

import hashlib
import itertools
import json
import math
import pathlib
import subprocess
import sys

import numpy as np
import scipy.linalg as la
import scipy.signal as sig

ROOT = pathlib.Path(__file__).resolve().parents[1]
EX = ROOT / "examples"
CLI = ROOT / "tools" / "dmd.cjs"
OFFICIAL_APACHE_2_0_SHA256 = (
    "cfc7749b96f63bd31c3c42b5c471bf756814053e847c10f3eb003417bc523d30"
)


def load_csv(path: pathlib.Path):
    dt_raw = None
    unit_scale = 1.0
    controls_decl: list[str] = []
    header = None
    rows = []
    for raw_line in path.read_text(encoding="utf-8").splitlines():
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith("#"):
            body = line[1:].strip()
            if ":" in body:
                k, v = [p.strip() for p in body.split(":", 1)]
                ku = k.upper()
                if ku == "DT":
                    dt_raw = float(v)
                elif ku == "TIME_UNIT":
                    vu = v.upper()
                    unit_scale = {
                        "NS": 1e-9,
                        "US": 1e-6,
                        "MS": 1e-3,
                        "S": 1.0,
                        "MIN": 60.0,
                        "H": 3600.0,
                    }[vu]
                elif ku == "CONTROLS":
                    controls_decl = [c.strip() for c in v.split(",") if c.strip()]
            continue
        if header is None:
            header = [c.strip() for c in line.split(",")]
        else:
            rows.append([float(x) for x in line.split(",")])
    arr = np.array(rows, dtype=np.float64)
    has_t = header[0].upper() in ("T", "TIME")
    start = 1 if has_t else 0
    dt_sec = (arr[1, 0] - arr[0, 0]) * unit_scale if has_t else dt_raw * unit_scale
    state_idx = [j for j in range(start, len(header)) if header[j] not in controls_decl]
    ctrl_idx = [j for j in range(start, len(header)) if header[j] in controls_decl]
    states = arr[:, state_idx].T
    controls = arr[:, ctrl_idx].T if ctrl_idx else None
    return dt_sec, states, controls


def run_cli_json(args: list[str]) -> dict:
    proc = subprocess.run(
        ["node", str(CLI), *args],
        cwd=str(ROOT),
        capture_output=True,
        text=True,
        encoding="utf-8",
        check=True,
    )
    return json.loads(proc.stdout)


def match_complex_sets(a: list[complex], b: list[complex]) -> float:
    assert len(a) == len(b), f"length mismatch: {len(a)} vs {len(b)}"
    used = [False] * len(b)
    worst = 0.0
    for za in a:
        best_j = -1
        best_d = 1e300
        for j, zb in enumerate(b):
            if not used[j]:
                d = abs(za - zb)
                if d < best_d:
                    best_d = d
                    best_j = j
        used[best_j] = True
        worst = max(worst, best_d)
    return worst


def oracle_exact_dmd(X: np.ndarray, dt: float, rank: int, opt: bool = False):
    X1, X2 = X[:, :-1], X[:, 1:]
    U, S, Vt = np.linalg.svd(X1, full_matrices=False)
    Ur, Sr, Vr = U[:, :rank], S[:rank], Vt[:rank, :].T
    Atilde = Ur.T @ X2 @ Vr @ np.diag(1.0 / Sr)
    eigs, W = np.linalg.eig(Atilde)
    Phi = X2 @ Vr @ np.diag(1.0 / Sr) @ W
    m = X.shape[1]
    V_pow = np.array([eigs**k for k in range(m)]).T
    if opt:
        P = (Phi.conj().T @ Phi) * np.conj(V_pow @ V_pow.conj().T)
        q = np.conj(np.diag(V_pow @ X.T @ Phi))
        b = np.linalg.solve(P, q)
    else:
        b, *_ = np.linalg.lstsq(Phi, X[:, 0], rcond=None)
    X_hat = np.real(Phi @ (b[:, None] * V_pow))
    rrmse = np.linalg.norm(X - X_hat, "fro") / np.linalg.norm(X, "fro")
    return eigs, np.log(eigs) / dt, rrmse


def oracle_tlsq_dmd(X: np.ndarray, dt: float, rank: int, tlsq_rank: int, opt: bool = True):
    X1, X2 = X[:, :-1], X[:, 1:]
    Z = np.vstack([X1, X2])
    _, _, Vtz = np.linalg.svd(Z, full_matrices=False)
    Vq = Vtz[:tlsq_rank, :].T
    X1c = (X1 @ Vq) @ Vq.T
    X2c = (X2 @ Vq) @ Vq.T
    U, S, Vt = np.linalg.svd(X1c, full_matrices=False)
    Ur, Sr, Vr = U[:, :rank], S[:rank], Vt[:rank, :].T
    Atilde = Ur.T @ X2c @ Vr @ np.diag(1.0 / Sr)
    eigs, W = np.linalg.eig(Atilde)
    Phi = X2c @ Vr @ np.diag(1.0 / Sr) @ W
    m = X.shape[1]
    V_pow = np.array([eigs**k for k in range(m)]).T
    if opt:
        P = (Phi.conj().T @ Phi) * np.conj(V_pow @ V_pow.conj().T)
        q = np.conj(np.diag(V_pow @ X.T @ Phi))
        b = np.linalg.solve(P, q)
    else:
        b, *_ = np.linalg.lstsq(Phi, X[:, 0], rcond=None)
    X_hat = np.real(Phi @ (b[:, None] * V_pow))
    rrmse = np.linalg.norm(X - X_hat, "fro") / np.linalg.norm(X, "fro")
    return eigs, rrmse


def oracle_fb_dmd(X: np.ndarray, dt: float, rank: int):
    X1, X2 = X[:, :-1], X[:, 1:]
    U, S, Vt = np.linalg.svd(X1, full_matrices=False)
    Ur, Sr, Vr = U[:, :rank], S[:rank], Vt[:rank, :].T
    Af = Ur.T @ X2 @ Vr @ np.diag(1.0 / Sr)
    Xr = Ur.T @ X1
    Yr = Ur.T @ X2
    Ab = Xr @ np.linalg.pinv(Yr)
    M = Af @ np.linalg.inv(Ab)
    Afb = np.real(la.sqrtm(M))
    eigs, W = np.linalg.eig(Afb)
    Phi = Ur @ W
    b, *_ = np.linalg.lstsq(Phi, X[:, 0], rcond=None)
    m = X.shape[1]
    V_pow = np.array([eigs**k for k in range(m)]).T
    X_hat = np.real(Phi @ (b[:, None] * V_pow))
    rrmse = np.linalg.norm(X - X_hat, "fro") / np.linalg.norm(X, "fro")
    return eigs, rrmse


def oracle_hankel(X: np.ndarray, delays: int) -> np.ndarray:
    n, m = X.shape
    h_cols = m - delays + 1
    return np.vstack([X[:, d : d + h_cols] for d in range(delays)])


def oracle_dmdc(X: np.ndarray, U_ctrl: np.ndarray):
    X1, X2 = X[:, :-1], X[:, 1:]
    Ups = U_ctrl[:, :-1]
    n, p = X.shape[0], Ups.shape[0]
    Omega = np.vstack([X1, Ups])
    Uo, So, Vto = np.linalg.svd(Omega, full_matrices=False)
    U1, U2 = Uo[:n, :], Uo[n:, :]
    G = X2 @ Vto.T @ np.diag(1.0 / So)
    A_hat = G @ U1.T
    B_hat = G @ U2.T
    return A_hat, B_hat


def oracle_poly_library(X: np.ndarray, degree: int) -> np.ndarray:
    # X is n x m -> returns m x L matching PySINDy degree-lexicographic order
    n, m = X.shape
    cols = [np.ones(m)]
    for d in range(1, degree + 1):
        for comb in itertools.combinations_with_replacement(range(n), d):
            prod = np.ones(m)
            for idx in comb:
                prod *= X[idx, :]
            cols.append(prod)
    return np.column_stack(cols)


def oracle_diff_central4(X: np.ndarray, dt: float) -> np.ndarray:
    n, m = X.shape
    out = np.zeros_like(X)
    inv = 1.0 / (12.0 * dt)
    out[:, 0] = (-25*X[:, 0] + 48*X[:, 1] - 36*X[:, 2] + 16*X[:, 3] - 3*X[:, 4]) * inv
    out[:, 1] = (-3*X[:, 0] - 10*X[:, 1] + 18*X[:, 2] - 6*X[:, 3] + X[:, 4]) * inv
    out[:, 2:-2] = (-X[:, 4:] + 8*X[:, 3:-1] - 8*X[:, 1:-3] + X[:, :-4]) * inv
    out[:, -2] = (-X[:, -5] + 6*X[:, -4] - 18*X[:, -3] + 10*X[:, -2] + 3*X[:, -1]) * inv
    out[:, -1] = (3*X[:, -5] - 16*X[:, -4] + 36*X[:, -3] - 48*X[:, -2] + 25*X[:, -1]) * inv
    return out


def oracle_stlsq(Theta: np.ndarray, Xdot_T: np.ndarray, threshold: float, alpha: float, max_iter: int = 25):
    L = Theta.shape[1]
    n = Xdot_T.shape[1]
    Xi = np.zeros((L, n))
    for j in range(n):
        y = Xdot_T[:, j]
        # SVD ridge solve
        U, S, Vt = np.linalg.svd(Theta, full_matrices=False)
        coef = Vt.T @ ((S / (S**2 + alpha)) * (U.T @ y))
        for _ in range(max_iter):
            mask = np.abs(coef) >= threshold
            if not np.any(mask):
                coef[:] = 0.0
                break
            sub = Theta[:, mask]
            Us, Ss, Vts = np.linalg.svd(sub, full_matrices=False)
            c_sub = Vts.T @ ((Ss / (Ss**2 + alpha)) * (Us.T @ y))
            coef_next = np.zeros(L)
            coef_next[mask] = c_sub
            coef = coef_next
        coef[np.abs(coef) < threshold] = 0.0
        Xi[:, j] = coef
    return Xi


def verify_license() -> None:
    raw = (ROOT / "LICENSE").read_bytes()
    assert b"\r\n" not in raw, "LICENSE must use LF line endings"
    digest = hashlib.sha256(raw).hexdigest()
    assert digest == OFFICIAL_APACHE_2_0_SHA256, (
        f"LICENSE SHA-256 mismatch: {digest} != {OFFICIAL_APACHE_2_0_SHA256}"
    )
    print(f"  PASS OSI Apache-2.0 LICENSE verbatim (LF sha256={digest[:16]}...)")


def verify_three_backends() -> None:
    for target in ("js", "wasm-gc", "native"):
        subprocess.run(
            ["moon", "build", "--target", target, "--release", "--deny-warn"],
            cwd=str(ROOT),
            check=True,
            capture_output=True,
            text=True,
            encoding="utf-8",
            errors="replace",
        )
    native_main = ROOT / "_build/native/release/build/cmd/main/main.exe"
    if not native_main.is_file():
        native_main = ROOT / "_build/native/release/build/cmd/main/main"
    native_audit = ROOT / "_build/native/release/build/cmd/audit_suite/audit_suite.exe"
    if not native_audit.is_file():
        native_audit = ROOT / "_build/native/release/build/cmd/audit_suite/audit_suite"

    for label, cmds in [
        (
            "cmd/main",
            {
                "js": ["node", str(ROOT / "_build/js/release/build/cmd/main/main.js")],
                "wasm-gc": ["moonrun", str(ROOT / "_build/wasm-gc/release/build/cmd/main/main.wasm")],
                "native": [str(native_main)],
            },
        ),
        (
            "cmd/audit_suite",
            {
                "js": ["node", str(ROOT / "_build/js/release/build/cmd/audit_suite/audit_suite.js")],
                "wasm-gc": ["moonrun", str(ROOT / "_build/wasm-gc/release/build/cmd/audit_suite/audit_suite.wasm")],
                "native": [str(native_audit)],
            },
        ),
    ]:
        outputs = {}
        for backend, cmd in cmds.items():
            proc = subprocess.run(cmd, cwd=str(ROOT), capture_output=True, text=True, encoding="utf-8", check=True)
            lines = [ln.strip() for ln in proc.stdout.splitlines() if ln.strip().startswith("{")]
            payload = json.loads(lines[-1])
            assert payload["ok"] is True, f"{label} [{backend}] failed: {payload}"
            outputs[backend] = payload
        base = outputs["js"]
        max_drift = 0.0
        for backend in ("wasm-gc", "native"):
            cur = outputs[backend]
            for k, v in base.items():
                if isinstance(v, (bool, str, int)):
                    assert cur[k] == v, f"{label} mismatch on {k}: js={v} vs {backend}={cur[k]}"
                elif isinstance(v, float):
                    d = abs(cur[k] - v)
                    max_drift = max(max_drift, d)
                    assert d < 1e-12, f"{label} float drift on {k}: {d}"
        print(f"  PASS 3-backend parity [{label:15s}] | SHA-256 identical | max_float_drift={max_drift:.2e}")


def main() -> int:
    print("=== moonbit-dmd Independent Python+NumPy/SciPy Oracle Verification ===")
    verify_license()

    # 1. Exact DMD (s & ms invariance twin)
    dt_s, X_s, _ = load_csv(EX / "coupled_oscillator_s.csv")
    eigs_ref, omega_ref, rrmse_ref = oracle_exact_dmd(X_s, dt_s, 4)
    mbt_s = run_cli_json(["dmd", str(EX / "coupled_oscillator_s.csv"), "--rank", "4"])
    mbt_ms = run_cli_json(["dmd", str(EX / "coupled_oscillator_ms.csv"), "--rank", "4"])
    mbt_eigs = [complex(m["eigenvalue"]["re"], m["eigenvalue"]["im"]) for m in mbt_s["modes"]]
    eig_err = match_complex_sets(mbt_eigs, list(eigs_ref))
    rrmse_err = abs(mbt_s["rrmse"] - rrmse_ref)
    assert eig_err < 1e-12 and rrmse_err < 1e-12
    assert mbt_s["audit"]["sha256_fingerprint"] == mbt_ms["audit"]["sha256_fingerprint"]
    print(f"  PASS Exact DMD vs NumPy       | max_eig_err={eig_err:.2e} | rrmse_err={rrmse_err:.2e} | s==ms exact")

    # 2. Forward-Backward DMD vs NumPy + scipy.linalg.sqrtm
    dt_n, X_n, _ = load_csv(EX / "noisy_oscillator.csv")
    fb_eigs_ref, fb_rrmse_ref = oracle_fb_dmd(X_n, dt_n, 4)
    mbt_fb = run_cli_json(["fbdmd", str(EX / "noisy_oscillator.csv"), "--rank", "4"])
    mbt_ex_n = run_cli_json(["dmd", str(EX / "noisy_oscillator.csv"), "--rank", "4"])
    mbt_fb_eigs = [complex(m["eigenvalue"]["re"], m["eigenvalue"]["im"]) for m in mbt_fb["modes"]]
    fb_eig_err = match_complex_sets(mbt_fb_eigs, list(fb_eigs_ref))
    fb_rrmse_err = abs(mbt_fb["rrmse"] - fb_rrmse_ref)
    bias_ex = sum(abs(math.hypot(m["eigenvalue"]["re"], m["eigenvalue"]["im"]) - 1.0) for m in mbt_ex_n["modes"])
    bias_fb = sum(abs(math.hypot(m["eigenvalue"]["re"], m["eigenvalue"]["im"]) - 1.0) for m in mbt_fb["modes"])
    assert fb_eig_err < 1e-12 and fb_rrmse_err < 1e-12 and bias_fb < bias_ex * 0.25
    print(f"  PASS FB-DMD vs SciPy sqrtm    | max_eig_err={fb_eig_err:.2e} | bias {bias_ex:.4f} -> {bias_fb:.4f}")

    # 3. Time-Delay Hankel-DMD vs NumPy
    dt_w, X_w, _ = load_csv(EX / "standing_wave_1d.csv")
    H_w = oracle_hankel(X_w, 12)
    hk_eigs_ref, _, _ = oracle_exact_dmd(H_w, dt_w, 4)
    mbt_hk = run_cli_json(["hankel", str(EX / "standing_wave_1d.csv"), "--delays", "12", "--rank", "4"])
    mbt_hk_eigs = [complex(m["eigenvalue"]["re"], m["eigenvalue"]["im"]) for m in mbt_hk["modes"]]
    hk_eig_err = match_complex_sets(mbt_hk_eigs, list(hk_eigs_ref))
    assert hk_eig_err < 1e-11 and mbt_hk["rrmse"] < 1e-11
    print(f"  PASS Hankel-DMD vs NumPy      | max_eig_err={hk_eig_err:.2e} | phys_rrmse={mbt_hk['rrmse']:.2e}")

    # 4. DMDc unknown-B vs NumPy two-SVD
    dt_c, X_c, U_c = load_csv(EX / "forced_actuator_dmdc.csv")
    A_ref, B_ref = oracle_dmdc(X_c, U_c)
    mbt_dc = run_cli_json(["dmdc", str(EX / "forced_actuator_dmdc.csv")])
    A_err = float(np.max(np.abs(np.array(mbt_dc["a_matrix"]) - A_ref)))
    B_err = float(np.max(np.abs(np.array(mbt_dc["b_matrix"]) - B_ref)))
    assert A_err < 1e-12 and B_err < 1e-12
    print(f"  PASS DMDc vs NumPy two-SVD    | max_A_err={A_err:.2e} | max_B_err={B_err:.2e}")

    # 5. SINDy Lorenz (STLSQ + Central4) vs NumPy
    dt_l, X_l, _ = load_csv(EX / "lorenz_sindy.csv")
    Theta_l = oracle_poly_library(X_l, 2)
    Xdot_l = oracle_diff_central4(X_l, dt_l)
    Xi_ref = oracle_stlsq(Theta_l, Xdot_l.T, 0.5, 1e-5)
    mbt_l = run_cli_json(["sindy", str(EX / "lorenz_sindy.csv"), "--degree", "2", "--threshold", "0.5"])
    Xi_mbt = np.array(mbt_l["coefficients"])
    lorenz_err = float(np.max(np.abs(Xi_mbt - Xi_ref)))
    assert lorenz_err < 1e-11 and mbt_l["nonzero_terms"] == 7
    print(f"  PASS SINDy Lorenz vs NumPy    | max_Xi_err={lorenz_err:.2e} | active_terms=7")

    # 6. SINDy Lotka-Volterra with SciPy Savitzky-Golay filter
    dt_lv, X_lv, _ = load_csv(EX / "lotka_volterra_sindy.csv")
    Theta_lv = oracle_poly_library(X_lv, 2)
    Xdot_sg_scipy = sig.savgol_filter(X_lv, window_length=9, polyorder=3, deriv=1, delta=dt_lv, axis=1)
    Xi_lv_ref = oracle_stlsq(Theta_lv, Xdot_sg_scipy.T, 0.2, 1e-5)
    mbt_lv = run_cli_json([
        "sindy", str(EX / "lotka_volterra_sindy.csv"),
        "--degree", "2", "--diff", "savgol", "--sg-window", "9", "--sg-order", "3", "--threshold", "0.2",
    ])
    lv_err = float(np.max(np.abs(np.array(mbt_lv["coefficients"]) - Xi_lv_ref)))
    assert lv_err < 1e-11 and mbt_lv["nonzero_terms"] == 4
    print(f"  PASS SINDy SavGol vs SciPy    | max_Xi_err={lv_err:.2e} | active_terms=4")

    # 7. Jovanovic Optimal Amplitudes DMD & Hemati TLSQ-DMD vs NumPy
    opt_eigs_ref, _, opt_rrmse_ref = oracle_exact_dmd(X_n, dt_n, 4, opt=True)
    mbt_opt = run_cli_json(["dmd", str(EX / "noisy_oscillator.csv"), "--rank", "4", "--opt"])
    opt_eig_err = match_complex_sets(
        [complex(m["eigenvalue"]["re"], m["eigenvalue"]["im"]) for m in mbt_opt["modes"]],
        list(opt_eigs_ref),
    )
    opt_rrmse_err = abs(mbt_opt["rrmse"] - opt_rrmse_ref)
    assert opt_eig_err < 1e-12 and opt_rrmse_err < 1e-12
    print(f"  PASS Opt-DMD vs NumPy         | max_eig_err={opt_eig_err:.2e} | rrmse_err={opt_rrmse_err:.2e}")

    tlsq_eigs_ref, tlsq_rrmse_ref = oracle_tlsq_dmd(X_n, dt_n, 4, 4, opt=True)
    mbt_tlsq = run_cli_json(["dmd", str(EX / "noisy_oscillator.csv"), "--rank", "4", "--tlsq", "4", "--opt"])
    tlsq_eig_err = match_complex_sets(
        [complex(m["eigenvalue"]["re"], m["eigenvalue"]["im"]) for m in mbt_tlsq["modes"]],
        list(tlsq_eigs_ref),
    )
    tlsq_rrmse_err = abs(mbt_tlsq["rrmse"] - tlsq_rrmse_ref)
    assert tlsq_eig_err < 1e-12 and tlsq_rrmse_err < 1e-12
    print(f"  PASS TLSQ-DMD vs NumPy        | max_eig_err={tlsq_eig_err:.2e} | rrmse_err={tlsq_rrmse_err:.2e}")

    # 8. SINDYc Forced Duffing & Noack Cylinder Wake vs NumPy
    dt_d, X_d, U_d = load_csv(EX / "duffing_sindyc.csv")
    Z_d = np.vstack([X_d, U_d])
    Theta_d = oracle_poly_library(Z_d, 3)
    Xdot_d = oracle_diff_central4(X_d, dt_d)
    Xi_d_ref = oracle_stlsq(Theta_d, Xdot_d.T, 0.15, 1e-5)
    mbt_d = run_cli_json(["sindyc", str(EX / "duffing_sindyc.csv"), "--degree", "3", "--threshold", "0.15"])
    duff_err = float(np.max(np.abs(np.array(mbt_d["coefficients"]) - Xi_d_ref)))
    assert duff_err < 1e-11 and mbt_d["nonzero_terms"] == 5 and mbt_d["audit"]["certified"] is True
    print(f"  PASS SINDYc Duffing vs NumPy  | max_Xi_err={duff_err:.2e} | active_terms=5")

    dt_cw, X_cw, _ = load_csv(EX / "cylinder_wake_meanfield.csv")
    Theta_cw = oracle_poly_library(X_cw, 2)
    Xdot_cw = oracle_diff_central4(X_cw, dt_cw)
    Xi_cw_ref = oracle_stlsq(Theta_cw, Xdot_cw.T, 0.1, 1e-5)
    mbt_cw = run_cli_json(["sindy", str(EX / "cylinder_wake_meanfield.csv"), "--degree", "2", "--threshold", "0.1"])
    cw_err = float(np.max(np.abs(np.array(mbt_cw["coefficients"]) - Xi_cw_ref)))
    assert cw_err < 1e-11 and mbt_cw["nonzero_terms"] == 9 and mbt_cw["audit"]["certified"] is True
    print(f"  PASS Cylinder Wake vs NumPy   | max_Xi_err={cw_err:.2e} | active_terms=9")

    # 8b. SINDy SR3 Lorenz vs Independent NumPy SR3 (L0 + debiasing)
    H_sr3 = Theta_l.T @ Theta_l + np.eye(Theta_l.shape[1]) / 1.0
    H_inv = np.linalg.inv(H_sr3)
    rhs_base = Theta_l.T @ Xdot_l.T
    Xi_sr3_ref = np.zeros((Theta_l.shape[1], X_l.shape[0]))
    for j in range(X_l.shape[0]):
        y = Xdot_l.T[:, j]
        U_s, S_s, Vt_s = np.linalg.svd(Theta_l, full_matrices=False)
        w = Vt_s.T @ ((S_s / (S_s**2 + 1e-5)) * (U_s.T @ y))
        for _ in range(60):
            xi_c = H_inv @ (rhs_base[:, j] + w)
            w_next = np.where(np.abs(xi_c) >= 0.5, xi_c, 0.0)
            if np.linalg.norm(w_next - w) <= 1e-10 * (1.0 + np.linalg.norm(w_next)):
                w = w_next
                break
            w = w_next
        mask = np.abs(w) > 0.0
        sub = Theta_l[:, mask]
        Us, Ss, Vts = np.linalg.svd(sub, full_matrices=False)
        c_sub = Vts.T @ ((Ss / (Ss**2 + 1e-10)) * (Us.T @ y))
        Xi_sr3_ref[mask, j] = np.where(np.abs(c_sub) >= 0.25, c_sub, 0.0)
    mbt_sr3 = run_cli_json([
        "sindy", str(EX / "lorenz_sindy.csv"),
        "--degree", "2", "--optimizer", "sr3", "--threshold", "0.5", "--nu", "1.0",
    ])
    sr3_err = float(np.max(np.abs(np.array(mbt_sr3["coefficients"]) - Xi_sr3_ref)))
    assert sr3_err < 1e-11 and mbt_sr3["nonzero_terms"] == 7 and mbt_sr3["audit"]["certified"] is True
    print(f"  PASS SINDy SR3 vs NumPy       | max_Xi_err={sr3_err:.2e} | active_terms=7")

    # 8c. Forecast extrapolation accuracy on coupled oscillator (steps 120..179 vs analytical truth)
    fc_json = run_cli_json(["forecast", str(EX / "coupled_oscillator_s.csv"), "--rank", "4", "--steps", "180"])
    fc_arr = np.array(fc_json["forecast"], dtype=np.float64)
    w1, g1, w2, g2 = 2.0 * math.pi * 0.8, -0.15, 2.0 * math.pi * 2.1, -0.30
    max_fc_err = 0.0
    for k in range(120, 180):
        t = k * 0.02
        e1, e2 = math.exp(g1 * t), math.exp(g2 * t)
        c1, s1 = e1 * math.cos(w1 * t), e1 * math.sin(w1 * t)
        c2, s2 = e2 * math.cos(w2 * t), e2 * math.sin(w2 * t)
        truth = np.array([
            1.4 * c1 + 0.6 * c2,
            0.8 * c1 + 1.1 * s1 - 0.5 * c2 + 0.4 * s2,
            -0.7 * c1 + 0.9 * s1 + 0.9 * c2 + 0.3 * s2,
            0.5 * s1 - 1.0 * s2 + 0.3 * c2,
        ])
        max_fc_err = max(max_fc_err, float(np.max(np.abs(fc_arr[:, k] - truth))))
    assert max_fc_err < 1e-11, f"forecast extrapolation drift: {max_fc_err}"
    print(f"  PASS Forecast Extrapolation   | steps=120..179 max_abs_err={max_fc_err:.2e}")

    # 9. 3-backend drift (js vs wasm-gc vs native)
    verify_three_backends()
    print("PASS All independent NumPy/SciPy oracle and 3-backend parity checks succeeded!")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

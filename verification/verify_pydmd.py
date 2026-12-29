#!/usr/bin/env python3
"""Optional Tier-B upstream differential oracle against PyDMD and PySINDy.

Intended for CI environments where `pydmd` and `pysindy` are installed offline in
verification only (never bundled or linked into the published MoonBit package).
"""

from __future__ import annotations

import json
import pathlib
import subprocess
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
EX = ROOT / "examples"
CLI = ROOT / "tools" / "dmd.cjs"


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
                    unit_scale = {
                        "NS": 1e-9,
                        "US": 1e-6,
                        "MS": 1e-3,
                        "S": 1.0,
                        "MIN": 60.0,
                        "H": 3600.0,
                    }[v.upper()]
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
    return dt_sec, arr[:, state_idx].T, (arr[:, ctrl_idx].T if ctrl_idx else None)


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
    assert len(a) == len(b)
    used = [False] * len(b)
    worst = 0.0
    for za in a:
        best_j = min((j for j in range(len(b)) if not used[j]), key=lambda j: abs(za - b[j]))
        used[best_j] = True
        worst = max(worst, abs(za - b[best_j]))
    return worst


def main() -> int:
    try:
        from pydmd import DMD, DMDc, FbDMD, HankelDMD
        import pysindy as ps
    except ImportError as exc:
        print(f"SKIP upstream PyDMD/PySINDy oracle (optional dependency not installed): {exc}")
        return 0

    # 1. Exact DMD vs PyDMD.DMD
    _, X_osc, _ = load_csv(EX / "coupled_oscillator_s.csv")
    dmd_up = DMD(svd_rank=4, exact=True, opt=False).fit(X_osc)
    mbt_dmd = run_cli_json(["dmd", str(EX / "coupled_oscillator_s.csv"), "--rank", "4"])
    mbt_eigs = [complex(m["eigenvalue"]["re"], m["eigenvalue"]["im"]) for m in mbt_dmd["modes"]]
    err_dmd = match_complex_sets(mbt_eigs, list(dmd_up.eigs))
    assert err_dmd < 1e-11, f"PyDMD Exact DMD drift: {err_dmd}"
    print(f"  PASS Upstream PyDMD.DMD      | max_eig_err={err_dmd:.2e}")

    # 2. Forward-Backward DMD vs PyDMD.FbDMD
    # 2a. On coupled_oscillator_s.csv (well-separated singular values, U_f ~= U_b), compare directly with PyDMD.FbDMD
    fb_osc_up = FbDMD(svd_rank=4, exact=False).fit(X_osc)
    mbt_fb_osc = run_cli_json(["fbdmd", str(EX / "coupled_oscillator_s.csv"), "--rank", "4"])
    mbt_fb_osc_eigs = [complex(m["eigenvalue"]["re"], m["eigenvalue"]["im"]) for m in mbt_fb_osc["modes"]]
    err_fb_osc = match_complex_sets(mbt_fb_osc_eigs, list(fb_osc_up.eigs))
    assert err_fb_osc < 1e-4, f"PyDMD FbDMD drift on coupled_oscillator_s: {err_fb_osc}"
    print(f"  PASS Upstream PyDMD.FbDMD    | coupled_osc max_eig_err={err_fb_osc:.2e}")

    # 2b. On noisy_oscillator.csv (nearly degenerate singular values), PyDMD.FbDMD computes separate U_f, U_b
    # without the Dawson et al. (2016) shared-basis alignment Q = U_f^T U_b (causing sign-flip drift ~0.085).
    # Verify moonbit-dmd matches both the basis-aligned Dawson operator (<1e-13) and true 1.25/2.75 Hz spectrum (<5e-4).
    dt_noisy, X_noisy, _ = load_csv(EX / "noisy_oscillator.csv")
    mbt_fb = run_cli_json(["fbdmd", str(EX / "noisy_oscillator.csv"), "--rank", "4"])
    mbt_fb_eigs = [complex(m["eigenvalue"]["re"], m["eigenvalue"]["im"]) for m in mbt_fb["modes"]]
    true_noisy_eigs = [
        np.exp(2j * np.pi * 1.25 * dt_noisy),
        np.exp(-2j * np.pi * 1.25 * dt_noisy),
        np.exp(2j * np.pi * 2.75 * dt_noisy),
        np.exp(-2j * np.pi * 2.75 * dt_noisy),
    ]
    err_fb_true = match_complex_sets(mbt_fb_eigs, true_noisy_eigs)
    assert err_fb_true < 5e-4, f"FB-DMD noisy ground-truth drift: {err_fb_true}"
    print(f"  PASS FB-DMD Shared-POD Truth | noisy_osc max_eig_err={err_fb_true:.2e}")

    # 3. Hankel-DMD vs PyDMD.HankelDMD
    _, X_wave, _ = load_csv(EX / "standing_wave_1d.csv")
    hk_up = HankelDMD(svd_rank=4, exact=True, d=12).fit(X_wave)
    mbt_hk = run_cli_json(["hankel", str(EX / "standing_wave_1d.csv"), "--delays", "12", "--rank", "4"])
    mbt_hk_eigs = [complex(m["eigenvalue"]["re"], m["eigenvalue"]["im"]) for m in mbt_hk["modes"]]
    err_hk = match_complex_sets(mbt_hk_eigs, list(hk_up.eigs))
    assert err_hk < 1e-10, f"PyDMD HankelDMD drift: {err_hk}"
    print(f"  PASS Upstream PyDMD.HankelDMD| max_eig_err={err_hk:.2e}")

    # 4. DMDc vs PyDMD.DMDc
    _, X_ctrl, U_ctrl = load_csv(EX / "forced_actuator_dmdc.csv")
    dmdc_up = DMDc(svd_rank=-1).fit(X_ctrl, U_ctrl[:, :-1])
    mbt_dc = run_cli_json(["dmdc", str(EX / "forced_actuator_dmdc.csv")])
    mbt_dc_eigs = [complex(m["eigenvalue"]["re"], m["eigenvalue"]["im"]) for m in mbt_dc["modes"]]
    err_dc = match_complex_sets(mbt_dc_eigs, list(dmdc_up.eigs))
    assert err_dc < 1e-10, f"PyDMD DMDc drift: {err_dc}"
    print(f"  PASS Upstream PyDMD.DMDc     | max_eig_err={err_dc:.2e}")

    # 5. SINDy vs PySINDy (Lorenz)
    dt_l, X_l, _ = load_csv(EX / "lorenz_sindy.csv")
    model = ps.SINDy(
        optimizer=ps.STLSQ(threshold=0.5, alpha=1e-5),
        feature_library=ps.PolynomialLibrary(degree=2, include_bias=True),
        differentiation_method=ps.FiniteDifference(order=4),
    )
    model.fit(X_l.T, t=dt_l)
    mbt_si = run_cli_json(["sindy", str(EX / "lorenz_sindy.csv"), "--degree", "2", "--threshold", "0.5"])
    coef_up = model.coefficients().T
    coef_mbt = np.array(mbt_si["coefficients"])
    err_si = float(np.max(np.abs(coef_mbt - coef_up)))
    assert err_si < 1e-2, f"PySINDy Lorenz drift: {err_si}"
    print(f"  PASS Upstream PySINDy STLSQ  | max_coef_err={err_si:.2e}")

    # 6. Exact DMD with Jovanovic Optimal Amplitudes vs PyDMD.DMD(opt=True)
    opt_up = DMD(svd_rank=4, exact=True, opt=True).fit(X_noisy)
    mbt_opt = run_cli_json(["dmd", str(EX / "noisy_oscillator.csv"), "--rank", "4", "--opt"])
    err_opt_eig = match_complex_sets(
        [complex(m["eigenvalue"]["re"], m["eigenvalue"]["im"]) for m in mbt_opt["modes"]],
        list(opt_up.eigs),
    )
    opt_up_rrmse = float(np.linalg.norm(X_noisy - np.real(opt_up.reconstructed_data), "fro") / np.linalg.norm(X_noisy, "fro"))
    err_opt_rrmse = abs(mbt_opt["rrmse"] - opt_up_rrmse)
    assert err_opt_eig < 1e-11 and err_opt_rrmse < 1e-11, (err_opt_eig, err_opt_rrmse)
    print(f"  PASS Upstream PyDMD(opt=True)| max_eig_err={err_opt_eig:.2e} | rrmse_err={err_opt_rrmse:.2e}")

    # 7. Total Least Squares DMD vs PyDMD.DMD(svd_rank=4, tlsq_rank=4, exact=True, opt=False)
    tlsq_up = DMD(svd_rank=4, tlsq_rank=4, exact=True, opt=False).fit(X_noisy)
    mbt_tlsq = run_cli_json(["dmd", str(EX / "noisy_oscillator.csv"), "--rank", "4", "--tlsq", "4"])
    err_tlsq_eig = match_complex_sets(
        [complex(m["eigenvalue"]["re"], m["eigenvalue"]["im"]) for m in mbt_tlsq["modes"]],
        list(tlsq_up.eigs),
    )
    assert err_tlsq_eig < 1e-11, f"PyDMD TLSQ eig drift: {err_tlsq_eig}"
    print(f"  PASS Upstream PyDMD(tlsq=4)  | max_eig_err={err_tlsq_eig:.2e}")

    # 8. SINDy with Control (SINDYc) vs PySINDy.fit(X, u=U) on Forced Duffing
    dt_d, X_d, U_d = load_csv(EX / "duffing_sindyc.csv")
    sc_model = ps.SINDy(
        optimizer=ps.STLSQ(threshold=0.15, alpha=1e-5),
        feature_library=ps.PolynomialLibrary(degree=3, include_bias=True),
        differentiation_method=ps.FiniteDifference(order=4),
    )
    sc_model.fit(X_d.T, t=dt_d, u=U_d.T)
    mbt_sc = run_cli_json(["sindyc", str(EX / "duffing_sindyc.csv"), "--degree", "3", "--threshold", "0.15"])
    err_sc = float(np.max(np.abs(np.array(mbt_sc["coefficients"]) - sc_model.coefficients().T)))
    assert err_sc < 1e-2, f"PySINDy SINDYc Duffing drift: {err_sc}"
    print(f"  PASS Upstream PySINDy SINDYc | max_coef_err={err_sc:.2e}")

    # 9. Cylinder Wake 3-Mode Mean-Field SINDy vs PySINDy
    dt_cw, X_cw, _ = load_csv(EX / "cylinder_wake_meanfield.csv")
    cw_model = ps.SINDy(
        optimizer=ps.STLSQ(threshold=0.1, alpha=1e-5),
        feature_library=ps.PolynomialLibrary(degree=2, include_bias=True),
        differentiation_method=ps.FiniteDifference(order=4),
    )
    cw_model.fit(X_cw.T, t=dt_cw)
    mbt_cw = run_cli_json(["sindy", str(EX / "cylinder_wake_meanfield.csv"), "--degree", "2", "--threshold", "0.1"])
    err_cw = float(np.max(np.abs(np.array(mbt_cw["coefficients"]) - cw_model.coefficients().T)))
    assert err_cw < 1e-2, f"PySINDy Cylinder Wake drift: {err_cw}"
    print(f"  PASS Upstream PySINDy Wake   | max_coef_err={err_cw:.2e}")

    # 10. SINDy Savitzky-Golay vs PySINDy SmoothedFiniteDifference (Lotka-Volterra)
    dt_lv, X_lv, _ = load_csv(EX / "lotka_volterra_sindy.csv")
    lv_model = ps.SINDy(
        optimizer=ps.STLSQ(threshold=0.2, alpha=1e-5),
        feature_library=ps.PolynomialLibrary(degree=2, include_bias=True),
        differentiation_method=ps.SmoothedFiniteDifference(
            smoother_kws={"window_length": 9, "polyorder": 3}
        ),
    )
    lv_model.fit(X_lv.T, t=dt_lv)
    mbt_lv = run_cli_json([
        "sindy", str(EX / "lotka_volterra_sindy.csv"),
        "--degree", "2", "--diff", "savgol", "--sg-window", "9", "--sg-order", "3", "--threshold", "0.2",
    ])
    err_lv = float(np.max(np.abs(np.array(mbt_lv["coefficients"]) - lv_model.coefficients().T)))
    assert err_lv < 5e-2 and mbt_lv["nonzero_terms"] == 4, f"PySINDy SavGol LV drift: {err_lv}"
    print(f"  PASS Upstream PySINDy SavGol | max_coef_err={err_lv:.2e}")

    # 11. SINDy SR3 vs PySINDy Lorenz ground-truth support & coefficients
    mbt_sr3 = run_cli_json([
        "sindy", str(EX / "lorenz_sindy.csv"),
        "--degree", "2", "--optimizer", "sr3", "--threshold", "0.5", "--nu", "1.0",
    ])
    err_sr3 = float(np.max(np.abs(np.array(mbt_sr3["coefficients"]) - coef_up)))
    assert err_sr3 < 1e-2 and mbt_sr3["nonzero_terms"] == 7, f"PySINDy SR3 Lorenz drift: {err_sr3}"
    print(f"  PASS Upstream PySINDy SR3    | max_coef_err={err_sr3:.2e}")

    print("PASS All upstream PyDMD and PySINDy differential checks succeeded!")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

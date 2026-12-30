#!/usr/bin/env python3
"""42 end-to-end CLI subprocess contract tests for `tools/dmd.cjs`."""

from __future__ import annotations

import json
import os
import pathlib
import subprocess
import tempfile

ROOT = pathlib.Path(__file__).resolve().parents[1]
CLI = ROOT / "tools" / "dmd.cjs"
EX = ROOT / "examples"


def run_cli(
    args: list[str],
    *,
    stdin_bytes: bytes | None = None,
    cwd: pathlib.Path | None = None,
) -> subprocess.CompletedProcess:
    return subprocess.run(
        ["node", str(CLI), *args],
        cwd=str(cwd or ROOT),
        input=stdin_bytes,
        capture_output=True,
        timeout=30,
    )


def main() -> int:
    passed = 0

    def ok(name: str) -> None:
        nonlocal passed
        passed += 1
        print(f"  [{passed:02d}] PASS {name}")

    # 1. --help
    r = run_cli(["--help"])
    assert r.returncode == 0 and b"moonbit-dmd CLI" in r.stdout
    ok("help flag exits 0")

    # 2. --version
    r = run_cli(["--version"])
    assert r.returncode == 0 and b"moonbit-dmd 0.3.1" in r.stdout
    ok("version flag exits 0")

    # 3. Exact DMD on coupled_oscillator_s.csv
    r = run_cli(["dmd", str(EX / "coupled_oscillator_s.csv"), "--rank", "4"])
    assert r.returncode == 0, r.stderr.decode("utf-8", "replace")
    p_s = json.loads(r.stdout.decode("utf-8"))
    assert p_s["ok"] is True and p_s["schema_version"] == "1.0.0"
    assert p_s["rank"] == 4 and p_s["rrmse"] < 1e-12
    assert p_s["audit"]["certified"] is True
    ok("dmd coupled_oscillator_s.csv")

    # 4. Exact DMD on coupled_oscillator_ms.csv (SI time-unit invariance)
    r = run_cli(["dmd", str(EX / "coupled_oscillator_ms.csv"), "--rank", "4"])
    assert r.returncode == 0
    p_ms = json.loads(r.stdout.decode("utf-8"))
    assert p_ms["dt_seconds"] == p_s["dt_seconds"]
    assert p_ms["audit"]["sha256_fingerprint"] == p_s["audit"]["sha256_fingerprint"]
    ok("dmd coupled_oscillator_ms.csv matches SI SHA-256")

    # 5. Projected DMD (--projected)
    r = run_cli(["dmd", str(EX / "coupled_oscillator_s.csv"), "--rank", "4", "--projected"])
    assert r.returncode == 0
    p_proj = json.loads(r.stdout.decode("utf-8"))
    assert p_proj["rrmse"] < 1e-12 and p_proj["audit"]["certified"] is True
    ok("dmd --projected mode")

    # 6. Forward-Backward DMD on noisy_oscillator.csv
    r = run_cli(["fbdmd", str(EX / "noisy_oscillator.csv"), "--rank", "4"])
    assert r.returncode == 0
    p_fb = json.loads(r.stdout.decode("utf-8"))
    assert p_fb["variant"] == "fb_dmd" and p_fb["audit"]["certified"] is True
    ok("fbdmd noisy_oscillator.csv")

    # 7. Time-Delay Hankel DMD on standing_wave_1d.csv
    r = run_cli(["hankel", str(EX / "standing_wave_1d.csv"), "--delays", "12", "--rank", "4"])
    assert r.returncode == 0
    p_hk = json.loads(r.stdout.decode("utf-8"))
    assert p_hk["variant"] == "hankel_dmd" and p_hk["rrmse"] < 1e-11
    assert p_hk["audit"]["certified"] is True
    ok("hankel standing_wave_1d.csv")

    # 8. Hankel DMD with --fb option
    r = run_cli(["hankel", str(EX / "standing_wave_1d.csv"), "--delays", "10", "--rank", "4", "--fb"])
    assert r.returncode == 0
    assert json.loads(r.stdout.decode("utf-8"))["rrmse"] < 1e-10
    ok("hankel --fb combined option")

    # 9. DMDc on forced_actuator_dmdc.csv
    r = run_cli(["dmdc", str(EX / "forced_actuator_dmdc.csv")])
    assert r.returncode == 0
    p_dc = json.loads(r.stdout.decode("utf-8"))
    assert p_dc["one_step_rrmse"] < 1e-13 and p_dc["rollout_rrmse"] < 1e-13
    assert p_dc["audit"]["certified"] is True
    ok("dmdc forced_actuator_dmdc.csv")

    # 10. SINDy STLSQ on lorenz_sindy.csv
    r = run_cli(["sindy", str(EX / "lorenz_sindy.csv"), "--degree", "2", "--threshold", "0.5"])
    assert r.returncode == 0
    p_si = json.loads(r.stdout.decode("utf-8"))
    assert p_si["nonzero_terms"] == 7 and p_si["audit"]["certified"] is True
    ok("sindy STLSQ lorenz_sindy.csv (7 terms)")

    # 11. SINDy SR3 on lorenz_sindy.csv
    r = run_cli([
        "sindy", str(EX / "lorenz_sindy.csv"),
        "--degree", "2", "--optimizer", "sr3", "--threshold", "0.5", "--nu", "1.0",
    ])
    assert r.returncode == 0
    p_sr3 = json.loads(r.stdout.decode("utf-8"))
    assert p_sr3["optimizer"] == "sr3" and p_sr3["nonzero_terms"] == 7
    ok("sindy SR3 lorenz_sindy.csv (7 terms)")

    # 12. SINDy Savitzky-Golay on lotka_volterra_sindy.csv
    r = run_cli([
        "sindy", str(EX / "lotka_volterra_sindy.csv"),
        "--degree", "2", "--diff", "savgol", "--sg-window", "9", "--sg-order", "3", "--threshold", "0.2",
    ])
    assert r.returncode == 0
    p_lv = json.loads(r.stdout.decode("utf-8"))
    assert p_lv["nonzero_terms"] == 4 and p_lv["audit"]["certified"] is True
    ok("sindy savgol lotka_volterra_sindy.csv (4 terms)")

    # 13. Forecast subcommand
    r = run_cli(["forecast", str(EX / "coupled_oscillator_s.csv"), "--rank", "4", "--steps", "180"])
    assert r.returncode == 0
    p_fc = json.loads(r.stdout.decode("utf-8"))
    assert p_fc["n_steps"] == 180 and len(p_fc["forecast"]) == 4
    ok("forecast 180 steps")

    # 14. Audit pass exits 0
    r = run_cli(["audit", str(EX / "coupled_oscillator_s.csv"), "--mode", "dmd", "--rank", "4"])
    assert r.returncode == 0 and json.loads(r.stdout.decode("utf-8"))["audit"]["certified"] is True
    ok("audit pass exits 0")

    # 15. Audit fail (impossibly tight threshold on noisy oscillator) exits 3
    r = run_cli(["audit", str(EX / "noisy_oscillator.csv"), "--mode", "fbdmd", "--rank", "4", "--max-rrmse", "1e-6"])
    assert r.returncode == 3
    assert json.loads(r.stdout.decode("utf-8"))["audit"]["certified"] is False
    ok("audit gate failure exits 3")

    # 16. Strict audit flag on dmd exits 3 when threshold violated
    r = run_cli(["dmd", str(EX / "noisy_oscillator.csv"), "--rank", "4", "--max-rrmse", "1e-6", "--strict-audit"])
    assert r.returncode == 3
    ok("dmd --strict-audit gate failure exits 3")

    # 17. Diff pass (s vs ms invariance twin) exits 0
    r = run_cli([
        "diff", str(EX / "coupled_oscillator_s.csv"), str(EX / "coupled_oscillator_ms.csv"),
        "--rank", "4", "--tol", "1e-11",
    ])
    assert r.returncode == 0
    p_diff = json.loads(r.stdout.decode("utf-8"))
    assert p_diff["within_tolerance"] is True and p_diff["max_frequency_hz_diff"] < 1e-12
    ok("diff s vs ms twin exits 0")

    # 18. Diff fail (different systems) exits 3
    r = run_cli([
        "diff", str(EX / "coupled_oscillator_s.csv"), str(EX / "noisy_oscillator.csv"),
        "--rank", "4", "--tol", "1e-3",
    ])
    assert r.returncode == 3
    assert json.loads(r.stdout.decode("utf-8"))["within_tolerance"] is False
    ok("diff drift gate failure exits 3")

    # 19. render-svg (dmd + forecast)
    r = run_cli(["render-svg", str(EX / "coupled_oscillator_s.csv"), "--rank", "4", "--forecast-steps", "160"])
    assert r.returncode == 0
    svg_txt = r.stdout.decode("utf-8")
    assert svg_txt.startswith("<svg ") and "</svg>" in svg_txt
    ok("render-svg dmd")

    # 20. render-svg (sindy)
    r = run_cli(["render-svg", str(EX / "lorenz_sindy.csv"), "--mode", "sindy", "--threshold", "0.5"])
    assert r.returncode == 0 and "Sparse Coefficient Matrix" in r.stdout.decode("utf-8")
    ok("render-svg sindy")

    # 21. render-html (dmd)
    r = run_cli(["render-html", str(EX / "coupled_oscillator_s.csv"), "--rank", "4"])
    assert r.returncode == 0
    html_txt = r.stdout.decode("utf-8")
    assert html_txt.startswith("<!DOCTYPE html>") and "CERTIFIED" in html_txt
    ok("render-html dmd")

    # 22. render-html (sindy)
    r = run_cli(["render-html", str(EX / "lotka_volterra_sindy.csv"), "--mode", "sindy", "--threshold", "0.2"])
    assert r.returncode == 0 and "dprey/dt" in r.stdout.decode("utf-8")
    ok("render-html sindy")

    # 23. --stdin raw UTF-8 streaming
    raw_csv = (EX / "coupled_oscillator_s.csv").read_bytes()
    r = run_cli(["dmd", "--stdin", "--rank", "4"], stdin_bytes=raw_csv)
    assert r.returncode == 0
    assert json.loads(r.stdout.decode("utf-8"))["audit"]["sha256_fingerprint"] == p_s["audit"]["sha256_fingerprint"]
    ok("--stdin raw byte parity")

    with tempfile.TemporaryDirectory(prefix="dmd-cli-test-") as td:
        tmp = pathlib.Path(td)

        # 24. UTF-8 BOM parity
        bom_utf8 = tmp / "osc_utf8_bom.csv"
        bom_utf8.write_bytes(b"\xef\xbb\xbf" + raw_csv)
        r = run_cli(["dmd", str(bom_utf8), "--rank", "4"])
        assert r.returncode == 0
        assert json.loads(r.stdout.decode("utf-8"))["audit"]["sha256_fingerprint"] == p_s["audit"]["sha256_fingerprint"]
        ok("UTF-8 BOM raw-byte parity")

        # 25. UTF-16 LE BOM parity
        utf16_le = tmp / "osc_utf16le.csv"
        utf16_le.write_bytes(b"\xff\xfe" + raw_csv.decode("utf-8").encode("utf-16-le"))
        r = run_cli(["dmd", str(utf16_le), "--rank", "4"])
        assert r.returncode == 0
        assert json.loads(r.stdout.decode("utf-8"))["audit"]["sha256_fingerprint"] == p_s["audit"]["sha256_fingerprint"]
        ok("UTF-16 LE BOM raw-byte parity")

        # 26. UTF-16 BE BOM parity
        utf16_be = tmp / "osc_utf16be.csv"
        utf16_be.write_bytes(b"\xfe\xff" + raw_csv.decode("utf-8").encode("utf-16-be"))
        r = run_cli(["dmd", str(utf16_be), "--rank", "4"])
        assert r.returncode == 0
        assert json.loads(r.stdout.decode("utf-8"))["audit"]["sha256_fingerprint"] == p_s["audit"]["sha256_fingerprint"]
        ok("UTF-16 BE BOM raw-byte parity")

        # 27. Invalid UTF-8 rejected with exit 2
        bad_utf8 = tmp / "bad_utf8.csv"
        bad_utf8.write_bytes(b"t,x\n0,1\n\xff\xfe\x80\n")
        r = run_cli(["dmd", str(bad_utf8)])
        assert r.returncode == 2
        ok("invalid UTF-8 exits 2")

        # 28. Lone UTF-16 surrogate rejected with exit 2
        bad_u16 = tmp / "bad_surrogate.csv"
        bad_u16.write_bytes(b"\xff\xfe\x00\xd8")
        r = run_cli(["dmd", str(bad_u16)])
        assert r.returncode == 2
        ok("lone UTF-16 surrogate exits 2")

        # 29. Embedded NUL byte rejected with exit 2
        nul_csv = tmp / "nul.csv"
        nul_csv.write_bytes(b"t,x\n0,1\x00\n1,2\n2,3\n")
        r = run_cli(["dmd", str(nul_csv)])
        assert r.returncode == 2
        ok("embedded NUL byte exits 2")

        # 30. Unknown semantic directive rejected with exit 2
        bad_dir = tmp / "bad_dir.csv"
        bad_dir.write_text("# UNIT: mm\nt,x\n0,1\n1,2\n2,3\n", encoding="utf-8")
        r = run_cli(["dmd", str(bad_dir)])
        assert r.returncode == 2 and b"PARSE_ERROR" in r.stderr
        ok("unknown semantic directive exits 2")

        # 31. --out atomic write + --exclusive collision exits 2
        out_file = tmp / "report.json"
        r1 = run_cli(["dmd", str(EX / "coupled_oscillator_s.csv"), "--rank", "4", "--out", str(out_file), "--exclusive"])
        assert r1.returncode == 0 and out_file.is_file()
        assert json.loads(out_file.read_text(encoding="utf-8"))["ok"] is True
        r2 = run_cli(["dmd", str(EX / "coupled_oscillator_s.csv"), "--rank", "4", "--out", str(out_file), "--exclusive"])
        assert r2.returncode == 2
        ok("--out --exclusive create + collision exits 2")

        # 32. --exclusive without --out exits 2
        r = run_cli(["dmd", str(EX / "coupled_oscillator_s.csv"), "--exclusive"])
        assert r.returncode == 2
        ok("--exclusive without --out exits 2")

        # 33. >16 MiB input file rejected fail-closed with exit 2
        huge = tmp / "oversize.csv"
        with open(huge, "wb") as f:
            f.seek(16 * 1024 * 1024 + 16)
            f.write(b"\n")
        r = run_cli(["dmd", str(huge)])
        assert r.returncode == 2 and b"16 MiB" in r.stderr
        ok(">16 MiB input cap exits 2")

        # 34. Non-ASCII & space path + cross-CWD invocation
        sub = tmp / "模态 数据 dir"
        sub.mkdir(parents=True, exist_ok=True)
        spaced_in = sub / "输入 样本.csv"
        spaced_out = sub / "输出 报告.svg"
        spaced_in.write_bytes(raw_csv)
        r = run_cli(
            ["render-svg", str(spaced_in), "--rank", "4", "--out", str(spaced_out)],
            cwd=sub,
        )
        assert r.returncode == 0 and spaced_out.read_text(encoding="utf-8").startswith("<svg ")
        ok("non-ASCII space path & cross-CWD invocation")

        # 35. Unknown subcommand / unknown flag exits 2
        r_bad_cmd = run_cli(["not-a-cmd"])
        r_bad_flag = run_cli(["dmd", str(EX / "coupled_oscillator_s.csv"), "--bogus-flag"])
        assert r_bad_cmd.returncode == 2 and r_bad_flag.returncode == 2
        ok("unknown subcommand & flag exit 2")

        # 36. Optimal global amplitudes (--opt) reduces noisy RRMSE and certifies
        r_plain = run_cli(["dmd", str(EX / "noisy_oscillator.csv"), "--rank", "4"])
        r_opt = run_cli(["dmd", str(EX / "noisy_oscillator.csv"), "--rank", "4", "--opt"])
        assert r_plain.returncode == 0 and r_opt.returncode == 0
        p_plain = json.loads(r_plain.stdout.decode("utf-8"))
        p_opt = json.loads(r_opt.stdout.decode("utf-8"))
        assert p_opt["variant"] == "exact_dmd_opt"
        assert p_opt["rrmse"] < p_plain["rrmse"] * 0.75 and p_opt["audit"]["certified"] is True
        ok("dmd --opt reduces noisy RRMSE & certifies")

        # 37. TLSQ-DMD (--tlsq 4 --opt) further reduces noisy RRMSE and certifies
        r_tlsq = run_cli(["dmd", str(EX / "noisy_oscillator.csv"), "--rank", "4", "--tlsq", "4", "--opt"])
        assert r_tlsq.returncode == 0
        p_tlsq = json.loads(r_tlsq.stdout.decode("utf-8"))
        assert p_tlsq["variant"] == "tlsq_dmd"
        assert p_tlsq["rrmse"] < 0.04 and p_tlsq["audit"]["certified"] is True
        ok("dmd --tlsq 4 --opt denoises & certifies")

        # 38. SINDYc on forced nonlinear Duffing oscillator discovers exact 5 terms
        r_sc = run_cli(["sindyc", str(EX / "duffing_sindyc.csv"), "--degree", "3", "--threshold", "0.15"])
        assert r_sc.returncode == 0
        p_sc = json.loads(r_sc.stdout.decode("utf-8"))
        assert p_sc["nonzero_terms"] == 5 and p_sc["audit"]["certified"] is True
        ok("sindyc duffing_sindyc.csv (exact 5 terms)")

        # 39. SINDy on Noack/PNAS 3-mode fluid cylinder wake discovers exact 9 terms
        r_cw = run_cli(["sindy", str(EX / "cylinder_wake_meanfield.csv"), "--degree", "2", "--threshold", "0.1"])
        assert r_cw.returncode == 0
        p_cw = json.loads(r_cw.stdout.decode("utf-8"))
        assert p_cw["nonzero_terms"] == 9 and p_cw["audit"]["certified"] is True
        ok("sindy cylinder_wake_meanfield.csv (exact 9 terms)")

        # 40. Hankel-DMD on real historical Hudson's Bay Lynx-Hare (1900-1920) dataset
        r_lh = run_cli(["hankel", str(EX / "lynx_hare_1900_1920.csv"), "--delays", "5", "--rank", "6", "--max-rrmse", "0.45"])
        assert r_lh.returncode == 0
        p_lh = json.loads(r_lh.stdout.decode("utf-8"))
        assert p_lh["audit"]["certified"] is True
        assert any(0.08 < m["frequency_hz"] < 0.13 for m in p_lh["modes"])
        ok("hankel lynx_hare_1900_1920.csv empirical ecology cycle")

        # 41. audit/render-svg/render-html --mode sindyc
        r_au = run_cli(["audit", str(EX / "duffing_sindyc.csv"), "--mode", "sindyc", "--degree", "3", "--threshold", "0.15"])
        r_sv = run_cli(["render-svg", str(EX / "duffing_sindyc.csv"), "--mode", "sindyc", "--degree", "3", "--threshold", "0.15"])
        r_ht = run_cli(["render-html", str(EX / "duffing_sindyc.csv"), "--mode", "sindyc", "--degree", "3", "--threshold", "0.15"])
        assert r_au.returncode == 0 and json.loads(r_au.stdout.decode("utf-8"))["audit"]["certified"] is True
        assert r_sv.returncode == 0 and r_sv.stdout.decode("utf-8").startswith("<svg ")
        assert r_ht.returncode == 0 and "CERTIFIED" in r_ht.stdout.decode("utf-8")
        ok("audit/render-svg/render-html --mode sindyc")

        # 42. Nanoseconds & Hours TIME_UNIT SI invariance via diff gate
        s_lines = (EX / "coupled_oscillator_s.csv").read_text(encoding="utf-8").splitlines()
        ns_lines = []
        for ln in s_lines:
            if ln.startswith("# DT:"):
                ns_lines.append("# DT: 20000000.0")
            elif ln.startswith("# TIME_UNIT:"):
                ns_lines.append("# TIME_UNIT: ns")
            elif ln.startswith("#") or ln.startswith("t,") or not ln.strip():
                ns_lines.append(ln)
            else:
                parts = ln.split(",")
                parts[0] = repr(float(parts[0]) * 1e9)
                ns_lines.append(",".join(parts))
        ns_file = tmp / "osc_ns.csv"
        ns_file.write_text("\n".join(ns_lines) + "\n", encoding="utf-8")
        r_ns = run_cli(["diff", str(EX / "coupled_oscillator_s.csv"), str(ns_file), "--rank", "4", "--tol", "1e-11"])
        assert r_ns.returncode == 0 and json.loads(r_ns.stdout.decode("utf-8"))["within_tolerance"] is True
        ok("TIME_UNIT ns vs s SI invariance diff exits 0")

    print(f"PASS All {passed} CLI subprocess contract tests passed!")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

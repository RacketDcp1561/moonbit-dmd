#!/usr/bin/env python3
"""5-run median Release execution benchmark across JS, Wasm-GC, and Native backends."""

from __future__ import annotations

import json
import os
import pathlib
import statistics
import subprocess
import time

ROOT = pathlib.Path(__file__).resolve().parents[1]
RUNS = 5


def native_exe(pkg_name: str) -> pathlib.Path:
    base = ROOT / "_build" / "native" / "release" / "build" / "cmd" / pkg_name / f"{pkg_name}.exe"
    if base.is_file():
        return base
    alt = ROOT / "_build" / "native" / "release" / "build" / "cmd" / pkg_name / pkg_name
    if alt.is_file():
        return alt
    raise FileNotFoundError(f"Native release binary not found for cmd/{pkg_name}")


def bench_cmd(cmd: list[str]) -> tuple[float, list[float], dict]:
    # 1 warmup run
    w = subprocess.run(cmd, cwd=str(ROOT), capture_output=True, text=True, encoding="utf-8", check=True)
    last_json = json.loads([ln for ln in w.stdout.splitlines() if ln.strip().startswith("{")][-1])
    assert last_json.get("ok") is True, f"Benchmark target returned ok!=True: {last_json}"
    samples_ms: list[float] = []
    for _ in range(RUNS):
        t0 = time.perf_counter()
        subprocess.run(cmd, cwd=str(ROOT), capture_output=True, text=True, encoding="utf-8", check=True)
        samples_ms.append((time.perf_counter() - t0) * 1000.0)
    return statistics.median(samples_ms), samples_ms, last_json


def main() -> int:
    # Ensure release builds exist across all 3 targets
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

    workloads = {
        "cmd/main (Exact+FB+Hankel+DMDc+SINDy+Audit)": {
            "js": ["node", str(ROOT / "_build/js/release/build/cmd/main/main.js")],
            "wasm-gc": ["moonrun", str(ROOT / "_build/wasm-gc/release/build/cmd/main/main.wasm")],
            "native": [str(native_exe("main"))],
        },
        "cmd/audit_suite (UnitTwin+Hankel+DMDc+SINDy+Tamper)": {
            "js": ["node", str(ROOT / "_build/js/release/build/cmd/audit_suite/audit_suite.js")],
            "wasm-gc": ["moonrun", str(ROOT / "_build/wasm-gc/release/build/cmd/audit_suite/audit_suite.wasm")],
            "native": [str(native_exe("audit_suite"))],
        },
    }

    summary = {}
    print("=== moonbit-dmd 5-Run Median Release Benchmark ===")
    for label, cmds in workloads.items():
        summary[label] = {}
        print(f"\nWorkload: {label}")
        for backend, cmd in cmds.items():
            med_ms, samples, payload = bench_cmd(cmd)
            summary[label][backend] = {
                "median_ms": round(med_ms, 2),
                "min_ms": round(min(samples), 2),
                "max_ms": round(max(samples), 2),
            }
            print(
                f"  {backend:7s}: median={med_ms:7.2f} ms "
                f"(min={min(samples):6.2f}, max={max(samples):6.2f}) | ok={payload['ok']}"
            )

    print("\nJSON_SUMMARY=" + json.dumps(summary, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

#!/usr/bin/env python3
"""Build and run the standalone external public-package consumer (`examples/public_consumer`)
inside an isolated `moon work` workspace across JS, Wasm-GC, and Native backends."""

from __future__ import annotations

import json
import os
import shutil
import subprocess
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SKIP = {"_build", ".git", ".mooncakes", "__pycache__", "node_modules"}


def copy_tree(src: Path, dst: Path) -> None:
    def ignore(directory, names):
        return [n for n in names if n in SKIP]

    shutil.copytree(src, dst, ignore=ignore)


def run_cmd(cmd, cwd: Path, env: dict) -> str:
    proc = subprocess.run(
        cmd,
        cwd=str(cwd),
        env=env,
        capture_output=True,
        text=True,
        encoding="utf-8",
    )
    if proc.returncode != 0:
        raise RuntimeError(
            f"Command {cmd} failed ({proc.returncode}):\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
        )
    return proc.stdout


def main() -> int:
    with tempfile.TemporaryDirectory(prefix="dmd-pub-consumer-") as td:
        ws = Path(td)
        product = ws / "product"
        receiver = ws / "receiver"
        copy_tree(ROOT, product)
        shutil.copytree(ROOT / "examples" / "public_consumer", receiver)
        nested = product / "examples" / "public_consumer"
        if nested.exists():
            shutil.rmtree(nested)

        env = os.environ.copy()
        run_cmd(["moon", "work", "init", "./product", "./receiver"], ws, env)
        env["MOON_WORK"] = str((ws / "moon.work").resolve())

        results = {}
        for target in ("js", "wasm-gc", "native"):
            run_cmd(
                ["moon", "-C", str(receiver), "check", "--target", target, "--deny-warn"],
                ws,
                env,
            )
            out = run_cmd(
                ["moon", "-C", str(receiver), "run", ".", "--target", target],
                ws,
                env,
            )
            lines = [ln.strip() for ln in out.splitlines() if ln.strip().startswith("{")]
            assert lines, f"No JSON output from public_consumer on {target}:\n{out}"
            payload = json.loads(lines[-1])
            assert payload["ok"] is True, f"public_consumer ok=False on {target}: {payload}"
            assert payload["dmd_certified"] is True
            assert payload["fbdmd_certified"] is True
            assert payload["hankel_certified"] is True
            assert payload["dmdc_certified"] is True
            assert payload["sindy_certified"] is True
            assert payload["tlsq_certified"] is True
            assert payload["sindyc_certified"] is True
            assert payload["utf16_unit_invariance"] is True
            assert payload["sindy_active_terms"] == 7
            assert payload["sindyc_active_terms"] == 5
            assert payload["svg_bytes"] > 2000
            assert payload["html_bytes"] > 4000
            results[target] = payload
            print(
                f"  PASS public_consumer [{target:7s}] | sha256={payload['dmd_sha256'][:16]} "
                f"| dmd_rrmse={payload['dmd_rrmse']:.2e} | hankel={payload['hankel_rrmse']:.2e} "
                f"| svg={payload['svg_bytes']}B | html={payload['html_bytes']}B"
            )

        base = results["js"]
        for t in ("wasm-gc", "native"):
            cur = results[t]
            for k in (
                "dmd_certified",
                "fbdmd_certified",
                "hankel_certified",
                "dmdc_certified",
                "sindy_certified",
                "tlsq_certified",
                "sindyc_certified",
                "utf16_unit_invariance",
                "dmd_sha256",
                "sindy_active_terms",
                "sindyc_active_terms",
            ):
                assert cur[k] == base[k], (
                    f"Cross-backend mismatch on {k}: js={base[k]} vs {t}={cur[k]}"
                )
            for k in ("dmd_rrmse", "hankel_rrmse", "dmdc_rollout_rrmse"):
                assert abs(cur[k] - base[k]) < 1e-11, (
                    f"Cross-backend float mismatch on {k}: js={base[k]} vs {t}={cur[k]}"
                )

    print("PASS Standalone public-package consumer verified across JS, Wasm-GC, and Native!")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

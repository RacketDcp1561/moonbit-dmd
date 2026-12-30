#!/usr/bin/env python3
"""Verify the publishable Mooncakes ZIP archive produced by `moon package --list`."""

from __future__ import annotations

import argparse
import hashlib
import os
import pathlib
import re
import stat
import zipfile

ROOT = pathlib.Path(__file__).resolve().parents[1]
OFFICIAL_APACHE_2_0_SHA256 = (
    "cfc7749b96f63bd31c3c42b5c471bf756814053e847c10f3eb003417bc523d30"
)

REQUIRED = (
    "moon.mod",
    "moon.pkg",
    "types.mbt",
    "sha256.mbt",
    "complex_linalg.mbt",
    "svd.mbt",
    "eig.mbt",
    "dmd.mbt",
    "hankel_dmd.mbt",
    "dmdc.mbt",
    "sindy.mbt",
    "parser.mbt",
    "audit.mbt",
    "datasets.mbt",
    "svg.mbt",
    "report.mbt",
    "pkg.generated.mbti",
    "LICENSE",
    "NOTICE",
    "SOURCES.md",
    "VALIDATION.md",
    "PROPOSAL.md",
    "README.md",
    "README.mbt.md",
    "tools/dmd.cjs",
    "tools/bench_perf.py",
    "examples/coupled_oscillator_s.csv",
    "examples/coupled_oscillator_ms.csv",
    "examples/noisy_oscillator.csv",
    "examples/standing_wave_1d.csv",
    "examples/forced_actuator_dmdc.csv",
    "examples/lorenz_sindy.csv",
    "examples/lotka_volterra_sindy.csv",
    "examples/lynx_hare_1900_1920.csv",
    "examples/duffing_sindyc.csv",
    "examples/cylinder_wake_meanfield.csv",
)

FORBIDDEN_DIRECTORIES = {
    "_build",
    ".git",
    ".github",
    ".mooncakes",
    ".repos",
    "node_modules",
    "__pycache__",
    "verification",
}
FORBIDDEN_FILES = {"credentials.json", ".env", "id_rsa", "id_ed25519"}


def fail(message: str) -> None:
    raise SystemExit("Mooncakes archive: " + message)


def default_archive() -> pathlib.Path:
    module = (ROOT / "moon.mod").read_text(encoding="utf-8")

    def field(key: str) -> str:
        match = re.search(rf'(?m)^{key}\s*=\s*"([^"]+)"\s*$', module)
        if match is None:
            fail(f"moon.mod has no {key} field")
        return match.group(1)

    name = field("name").replace("/", "-")
    return ROOT / "_build" / "publish" / f"{name}-{field('version')}.zip"


def is_moonbit_source(name: str) -> bool:
    return (
        name.endswith((".mbt", ".mbti", ".mbt.md"))
        or name == "moon.pkg"
        or name.endswith("/moon.pkg")
    )


def local_moonbit_sources() -> set[str]:
    sources = set()
    for directory, children, files in os.walk(ROOT):
        children[:] = [c for c in children if c.lower() not in FORBIDDEN_DIRECTORIES]
        for fname in files:
            path = pathlib.Path(directory) / fname
            rel = path.relative_to(ROOT).as_posix()
            # Exclude standalone nested consumer module from root archive source set
            if rel.startswith("examples/public_consumer/"):
                continue
            if is_moonbit_source(rel):
                sources.add(rel)
    return sources


def verify(archive: pathlib.Path) -> int:
    if not archive.is_file():
        fail(f"missing {archive}")
    try:
        with zipfile.ZipFile(archive) as pkg:
            infos = pkg.infolist()
            names = [info.filename for info in infos]
            if len(names) != len(set(names)):
                fail("duplicate entry names")
            for info in infos:
                name = info.filename
                parts = name.rstrip("/").split("/")
                if (
                    name.startswith("/")
                    or "\\" in name
                    or ":" in name
                    or any(part in ("", ".", "..") for part in parts)
                ):
                    fail(f"unsafe entry name {name!r}")
                if any(part.lower() in FORBIDDEN_DIRECTORIES for part in parts):
                    fail(f"build/cache entry {name!r}")
                if parts[-1].lower() in FORBIDDEN_FILES:
                    fail(f"credential entry {name!r}")
                if stat.S_ISLNK(info.external_attr >> 16):
                    fail(f"symlink entry {name!r}")

            for name in REQUIRED:
                if name not in names:
                    fail(f"missing required file {name}")
                actual = pkg.read(name)
                if not actual:
                    fail(f"empty required file {name}")
                if actual != (ROOT / name).read_bytes():
                    fail(f"stale or altered required file {name}")

            lic_sha = hashlib.sha256(pkg.read("LICENSE")).hexdigest()
            if lic_sha != OFFICIAL_APACHE_2_0_SHA256:
                fail(f"LICENSE sha256 mismatch: {lic_sha}")

            notice_text = pkg.read("NOTICE").decode("utf-8", errors="replace")
            required_notice_markers = (
                "PyDMD",
                "PySINDy",
                "Copyright (c) 2017-2024 PyDMD contributors",
                "Markus Quade, 2019",
                "Brian de Silva and Kathleen Champion 2019",
                "Permission is hereby granted, free of charge",
                'THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND',
            )
            missing_notice = [m for m in required_notice_markers if m not in notice_text]
            if missing_notice:
                fail(
                    "NOTICE missing required verbatim upstream PyDMD/PySINDy MIT clause: "
                    + missing_notice[0]
                )

            expected_sources = local_moonbit_sources()
            archived_sources = {
                n
                for n in names
                if is_moonbit_source(n) and not n.startswith("examples/public_consumer/")
            }
            missing = sorted(expected_sources - archived_sources)
            if missing:
                fail(f"missing MoonBit source {missing[0]}")
            extra = sorted(archived_sources - expected_sources)
            if extra:
                fail(f"unexpected MoonBit source {extra[0]}")
            for name in sorted(expected_sources):
                if pkg.read(name) != (ROOT / name).read_bytes():
                    fail(f"stale or altered MoonBit source {name}")

            corrupt = pkg.testzip()
            if corrupt is not None:
                fail(f"corrupt entry {corrupt}")
    except zipfile.BadZipFile as exc:
        fail(f"invalid ZIP: {exc}")
    return len(infos)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", nargs="?", type=pathlib.Path, default=default_archive())
    args = parser.parse_args()
    count = verify(args.archive)
    print(
        f"PASS Verified Mooncakes archive: {args.archive.name} "
        f"({count} entries, OSI Apache-2.0 LICENSE + PyDMD/PySINDy MIT NOTICE exact)"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

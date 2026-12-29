# Validation & Verification Report (`VALIDATION.md`)

All measurements below were executed directly against the repository at commit HEAD using `moonc v1.0.0-rc3+59b6157b9`, `moon 0.1.20261218`, `moonrun 0.1.20261218`, Node.js `v24.18.0`, Python `3.13.9`, NumPy `2.5.1`, and SciPy `1.18.1`.

---

## 1. Compiler, Static Safety & 3-Backend Test Suite

| Gate | Command | Result |
|---|---|---|
| Compiler Floor | `python tools/check-moonc-version.py` | **PASS** (`moonc 1.0.0-rc3 >= 1.0.0-rc1`) |
| Formatting | `moon fmt --check` | **PASS** (0 diffs) |
| Frozen `.mbti` | `moon info --target wasm-gc` | **PASS** (`// Generated file, DON'T EDIT IT`) |
| Type Check | `moon check --target all --deny-warn` | **PASS** (0 errors, 0 warnings) |
| JS Test Suite | `moon test --target js --deny-warn` | **PASS** (`64/64` tests: 58 in `dmd_test.mbt` + 6 `README.mbt.md` doc-tests) |
| Wasm-GC Test Suite | `moon test --target wasm-gc --deny-warn` | **PASS** (`64/64` tests) |
| Native Test Suite | `moon test --target native --deny-warn` | **PASS** (`64/64` tests) |
| 3-Backend Release Builds | `moon build --target js/wasm-gc/native --release --deny-warn` | **PASS** (all 4 `cmd/` binaries + `js/` foreign library) |
| Static Safety Audit | Scan all non-test `.mbt` for `.unwrap()`, `panic()`, `abort()`, `todo()`, `Err(_) => ()`, `_ => ()` | **PASS** (`0` hits) |
| OSI `LICENSE` Integrity | `verify_osi_license.py --strict-lf` | **PASS** (Apache-2.0, 11,358 B, LF SHA-256 `cfc7749b96f63bd31c3c42b5c471bf756814053e847c10f3eb003417bc523d30`) |

---

## 2. Independent Tier-A Python + NumPy/SciPy Oracle Parity (`verification/verify_oracle.py`)

| Algorithm & Fixture | Reference Solver | Measured Drift vs Oracle | Key Physical / Model Metric |
|---|---|---|---|
| **Exact DMD** (`coupled_oscillator_s.csv`) | NumPy `linalg.svd` + `linalg.eig` | `max_eig_err = 4.97e-16`, `rrmse_err = 3.19e-15` | Recovers $0.8000\text{ Hz}$ ($\gamma=-0.15\text{ s}^{-1}$) & $2.1000\text{ Hz}$ ($\gamma=-0.30\text{ s}^{-1}$), RRMSE `4.75e-14` |
| **SI Time-Unit Invariance** (`coupled_oscillator_s.csv` vs `coupled_oscillator_ms.csv`) | Independent SI scaling check | `max_freq_diff = 0.00e+00 Hz` | Byte-identical audit SHA-256 `6889695181c8d95c...` across `s` and `ms` |
| **Forward-Backward DMD** (`noisy_oscillator.csv`) | NumPy + `scipy.linalg.sqrtm` | `max_eig_err = 8.90e-16` | Cuts sensor-noise eigenvalue damping bias **8.75×** (`0.0035 -> 0.0004`), RRMSE `0.0419` |
| **Time-Delay Hankel-DMD** (`standing_wave_1d.csv`, $d=12$) | NumPy Hankel SVD + `linalg.eig` | `max_eig_err = 9.02e-15` | Resolves scalar 2-frequency wave ($0.5\text{ Hz}, 1.6\text{ Hz}$) to physical RRMSE `6.39e-13` (vs rank-1 DMD RRMSE `> 0.5`) |
| **DMD with Control (DMDc)** (`forced_actuator_dmdc.csv`, unknown $B$) | NumPy Two-SVD | `max_A_err = 8.88e-16`, `max_B_err = 8.60e-16` | One-step RRMSE `5.52e-16`, closed-loop rollout RRMSE `3.58e-15` |
| **SINDy STLSQ + Central4** (`lorenz_sindy.csv`) | Independent NumPy SVD-ridge STLSQ | `max_Xi_err = 7.11e-14` | Discovers exact `7/30` Lorenz-63 terms, deriv RRMSE `8.56e-5`, RK4 rollout RRMSE `1.59e-4` |
| **SINDy Savitzky-Golay + STLSQ** (`lotka_volterra_sindy.csv`, $w=9, p=3$) | `scipy.signal.savgol_filter` + NumPy STLSQ | `max_Xi_err = 1.15e-14` | Discovers exact `4/12` Lotka-Volterra terms, certified RK4 rollout |

Optional Tier-B upstream differential verification against `PyDMD` and `PySINDy` is provided in `verification/verify_pydmd.py` (`python -m py_compile` verified locally; executed in GitHub Actions job `upstream-differential`).

---

## 3. 3-Backend Cross-Parity & Standalone External Consumer

| Target Suite | Backends Tested | SHA-256 Digest Parity | Max Cross-Backend Float Drift |
|---|---|---|---|
| `cmd/main` (Exact+FB+Hankel+DMDc+SINDy+Audit) | `js`, `wasm-gc`, `native` | **100% Identical** (`6889695181c8d95c...`, `eed18646437c0d35...`, `316a854971251665...`, `003f00efa7c697f9...`, `b546c0a71d53de0c...`) | `1.88e-13` |
| `cmd/audit_suite` (UnitTwin+Hankel+DMDc+SINDy+Tamper) | `js`, `wasm-gc`, `native` | **100% Identical** (`s_sha256 == ms_sha256`) | `0.00e+00` |
| `examples/public_consumer` (`tools/ci-public-consumer.py` via `moon work`) | `js`, `wasm-gc`, `native` | **100% Identical** (`6889695181c8d95c...`, incl. UTF-16 LE BOM `ms` twin) | `< 1e-12` |

---

## 4. P0-5 Negative-Control Tamper-Detection Matrix

Every `audit_*` routine independently re-derives operators, eigenpair residuals, trajectories, and RK4 rollouts directly from the raw `SnapshotDataset` without trusting cached fields. All 6 negative-control tamper tests in `dmd_test.mbt` fail closed (`certified == false`):

| Test Case | Injected Perturbation | Expected | Actual |
|---|---|---|---|
| `p0_5_tamper_dmd_eigenvalue_rejected` | `modes[0].eigenvalue += 0.03` | `certified == false` | **PASS** (rejected by eigenpair residual & spectral check) |
| `p0_5_tamper_dmd_frequency_hz_rejected` | `modes[0].frequency_hz += 0.25` | `certified == false` | **PASS** (rejected by continuous spectral consistency check) |
| `p0_5_tamper_dmd_faked_rrmse_rejected` | `result.rrmse += 0.05` | `certified == false` | **PASS** (rejected by independent reconstruction parity check) |
| `p0_5_tamper_hankel_amplitude_rejected` | `modes[0].amplitude *= 1.2` | `certified == false` | **PASS** (rejected by Hankel re-synthesis & energy check) |
| `p0_5_tamper_dmdc_b_matrix_rejected` | `b_matrix[0, 0] += 0.15` | `certified == false` | **PASS** (rejected by independent one-step & rollout audit) |
| `p0_5_tamper_sindy_coefficient_rejected` | `coefficients[1, 0] += 0.4` | `certified == false` | **PASS** (rejected by independent derivative & RK4 rollout audit) |

---

## 5. CLI Contracts & Package Archive Gate

- **CLI Subprocess Contracts (`tools/ci-consumers.py`)**: **35/35 PASS** across all 10 subcommands (`dmd`, `fbdmd`, `hankel`, `dmdc`, `sindy`, `forecast`, `audit`, `diff`, `render-svg`, `render-html`), `--stdin`, `--out --exclusive` collision (`exit 2`), `> 16 MiB` input cap (`exit 2`), UTF-8 BOM / UTF-16 LE BOM / UTF-16 BE BOM raw-byte parity, invalid UTF-8 / lone UTF-16 surrogate / embedded NUL / unknown `# UNIT:` directive rejection (`exit 2`), audit & diff gate failures (`exit 3`), non-ASCII & space paths, and cross-CWD invocation.
- **Mooncakes Package Integrity & Mutant Gate (`tools/ci-package.py`)**: Verifies real `moon package --list` ZIP archive (all 8 governance/doc artifacts + all MoonBit sources + Apache-2.0 SHA-256 + PyDMD/PySINDy `NOTICE`) and rejects **10/10** adversarial ZIP mutants.

---

## 6. 5-Run Median Release Performance Benchmark (`tools/bench_perf.py`)

Measured across 5 timed runs (after 1 warmup) of compiled `--release` artifacts on Windows x86_64:

| Workload | Native Median (min–max) | Wasm-GC Median (min–max) | JS/Node Median (min–max) |
|---|---|---|---|
| `cmd/main` (Exact DMD + FB-DMD + Hankel-DMD + DMDc + SINDy + 5 Audits) | **21.25 ms** (`20.95–21.86 ms`) | **48.71 ms** (`48.00–50.40 ms`) | **118.32 ms** (`111.55–129.00 ms`) |
| `cmd/audit_suite` (SI Unit Twin + Hankel + DMDc + SINDy Lotka-Volterra + Tamper) | **19.74 ms** (`18.47–19.95 ms`) | **43.54 ms** (`41.89–46.48 ms`) | **106.77 ms** (`105.87–110.56 ms`) |

---

## 7. Explicit Out-of-Spec Non-Goals

To maintain strict scope clarity without overclaiming, the following extensions outside the core DMD / DMDc / SINDy ODE specification are explicitly marked as **Out-of-Spec Non-Goals** for `v0.1.0`:

- **PDE / Weak-Form SINDy & Parametric Spatio-Temporal Grids**: Partial spatial derivatives ($\partial_x, \partial_{xx}$) and weak-form integral test functions (`WeakPDELibrary`) are deferred beyond `v0.1.0`; `moonbit-dmd` targets finite-dimensional time-series snapshot matrices and ODE trajectories.
- **Variable-Projection / Nonlinear-Optimization DMD (`BOPDMD` / `OptDMD`)**: Variable-projection Levenberg-Marquardt bagged DMD for non-uniformly sampled snapshots is outside `v0.1.0` (the CSV parser strictly enforces uniform $\Delta t$ fail-closed).
- **Distributed / Out-of-Core Streaming SVD & GPU Backends**: Randomized/streaming SVD for multi-gigabyte CFD tensors and CUDA/WebGPU kernels are outside the pure-MoonBit `MAX_INPUT_BYTES = 16 MiB` in-memory boundary.
- **Multi-Resolution Wavelet DMD (`mrDMD`) & Compressed-Sensing DMD**: Hierarchical recursive time-window splitting and $L_1$ compressed reconstruction are planned future extensions rather than `v0.1.0` guarantees.

# Validation & Verification Report (`VALIDATION.md`)

All measurements below were executed directly against the repository at commit HEAD using `moonc v1.0.0-rc3+59b6157b9`, `moon 0.1.20261218`, `moonrun 0.1.20261218`, Node.js `v24.18.0`, Python `3.13.9`, NumPy `2.5.1`, and SciPy `1.18.1`.

---

## 1. Compiler, Static Safety & 3-Backend Test Suite

| Gate | Command | Result |
|---|---|---|
| Compiler Floor | `python tools/check-moonc-version.py` | **PASS** (`moonc 1.0.0-rc3 >= 1.0.0-rc3`) |
| Formatting | `moon fmt --check` | **PASS** (0 diffs) |
| Frozen `.mbti` | `moon info --target wasm-gc` | **PASS** (`// Generated file, DON'T EDIT IT`) |
| Type Check | `moon check --target all --deny-warn` | **PASS** (0 errors, 0 warnings) |
| JS Test Suite | `moon test --target js --deny-warn` | **PASS** (`96/96` tests: 88 in `dmd_test.mbt` + 8 `README.mbt.md` doc-tests) |
| Wasm-GC Test Suite | `moon test --target wasm-gc --deny-warn` | **PASS** (`96/96` tests) |
| Native Test Suite (Debug) | `moon test --target native --deny-warn` | **PASS** (`96/96` tests) |
| 3-Backend Release Test Suite | `moon test --target js/wasm-gc/native --release --deny-warn` | **PASS** (`96/96` tests on all 3 targets) |
| 3-Backend Release Builds | `moon build --target js/wasm-gc/native --release --deny-warn` | **PASS** (all 4 `cmd/` binaries + `js/` foreign library) |
| Static Safety Audit | Scan all non-test `.mbt` for `.unwrap()`, `panic()`, `abort()`, `todo()`, `Err(_) => ()`, `_ => ()` | **PASS** (`0` hits) |
| OSI `LICENSE` Integrity | `verify_osi_license.py --strict-lf` | **PASS** (Apache-2.0, 11,358 B, LF SHA-256 `cfc7749b96f63bd31c3c42b5c471bf756814053e847c10f3eb003417bc523d30`) |

---

## 2. Independent Tier-A Python + NumPy/SciPy Oracle Parity (`verification/verify_oracle.py`)

| Algorithm & Fixture | Reference Solver | Measured Drift vs Oracle | Key Physical / Model Metric |
|---|---|---|---|
| **Exact DMD** (`coupled_oscillator_s.csv`) | NumPy `linalg.svd` + `linalg.eig` | `max_eig_err = 4.97e-16`, `rrmse_err = 3.19e-15` | Recovers $0.8000\text{ Hz}$ ($\gamma=-0.15\text{ s}^{-1}$) & $2.1000\text{ Hz}$ ($\gamma=-0.30\text{ s}^{-1}$), RRMSE `4.75e-14` |
| **SI Time-Unit Invariance** (`ns`/`us`/`ms`/`s`/`min`/`h`) | Independent SI scaling check | `max_freq_diff = 0.00e+00 Hz` | Byte-identical audit SHA-256 `6889695181c8d95c...` across all 6 time units |
| **Opt-DMD** (`noisy_oscillator.csv`, Jovanović `opt=True`) | NumPy Gram-Vandermonde solve | `max_eig_err = 3.43e-16`, `rrmse_err = 3.96e-16` | Cuts noisy RRMSE `0.0930 -> 0.0521` (-44%) |
| **TLSQ-DMD** (`noisy_oscillator.csv`, `tlsq_rank=4, opt=True`) | NumPy Hemati TLSQ projection | `max_eig_err = 8.50e-16`, `rrmse_err = 2.78e-16` | Cuts noisy RRMSE **2.96×** (`0.0930 -> 0.0314`), certified by `audit_tlsq_dmd` |
| **Forward-Backward DMD** (`noisy_oscillator.csv`) | NumPy + `scipy.linalg.sqrtm` | `max_eig_err = 8.90e-16` | Cuts sensor-noise eigenvalue damping bias **8.75×** (`0.0035 -> 0.0004`), RRMSE `0.0419` |
| **Time-Delay Hankel-DMD** (`standing_wave_1d.csv`, $d=12$) | NumPy Hankel SVD + `linalg.eig` | `max_eig_err = 9.02e-15` | Resolves scalar 2-frequency wave ($0.5\text{ Hz}, 1.6\text{ Hz}$) to physical RRMSE `6.39e-13` (vs rank-1 DMD RRMSE `> 0.5`) |
| **DMD with Control (DMDc)** (`forced_actuator_dmdc.csv`, unknown $B$) | NumPy Two-SVD | `max_A_err = 8.88e-16`, `max_B_err = 8.60e-16` | One-step RRMSE `5.52e-16`, closed-loop rollout RRMSE `3.58e-15` |
| **SINDy STLSQ + Central4** (`lorenz_sindy.csv`) | Independent NumPy SVD-ridge STLSQ | `max_Xi_err = 7.11e-14` | Discovers exact `7/30` Lorenz-63 terms, deriv RRMSE `8.56e-5`, RK4 rollout RRMSE `1.59e-4` |
| **SINDy Savitzky-Golay + STLSQ** (`lotka_volterra_sindy.csv`, $w=9, p=3$) | `scipy.signal.savgol_filter` + NumPy STLSQ | `max_Xi_err = 1.15e-14` | Discovers exact `4/12` Lotka-Volterra terms, certified RK4 rollout |
| **SINDYc Forced Nonlinear ODE** (`duffing_sindyc.csv`, deg=3) | Independent NumPy augmented $\Theta(X,U)$ STLSQ | `max_Xi_err = 6.88e-15` | Discovers exact `5/40` actuated Duffing terms, deriv RRMSE `1.18e-6`, forced RK4 rollout `4.40e-5` |
| **Noack/PNAS 3-Mode Cylinder Wake** (`cylinder_wake_meanfield.csv`) | Independent NumPy degree-2 STLSQ | `max_Xi_err = 1.25e-15` | Discovers exact `9/30` fluid vortex-shedding terms, deriv RRMSE `9.81e-7`, RK4 rollout `1.72e-6` |
| **SINDy SR3 ($L_0$)** (`lorenz_sindy.csv`, $\nu=1.0$) | Independent NumPy SR3 + debiasing | `max_Xi_err = 7.11e-14` | Discovers exact `7/30` Lorenz-63 terms, certified RK4 rollout |
| **Forecast Extrapolation** (`coupled_oscillator_s.csv`, steps `120..179`) | Analytical 2-mode damped oscillator | `max_abs_err = 1.16e-13` | Out-of-sample 60-step forecast exact to 13 digits |
| **Empirical Ecology Benchmark** (`lynx_hare_1900_1920.csv`, Public Domain) | Hudson's Bay 1900–1920 records (21 yrs) | Certified Hankel-DMD (`d=5, r=6`) | Recovers canonical ~9.2-year predator-prey oscillation (`f = 0.1084 cycles/yr`) directly from historical pelts data |

### 2.1 Measured Tier-B Upstream Differential Oracle (`verification/verify_pydmd.py` on GitHub Actions)

Executed live in GitHub Actions job `upstream-differential` ([Run 52668299346](https://github.com/RacketDcp1561/moonbit-dmd/actions/runs/52668299346)) against **`pydmd 2025.8.1`** and **`pysindy 2.1.0`**:

| Upstream Check | Measured Drift vs Upstream | Notes |
|---|---|---|
| `PyDMD.DMD(svd_rank=4, exact=True)` | `max_eig_err = 9.09e-16` | Exact double-precision match |
| `PyDMD.DMD(svd_rank=4, exact=True, opt=True)` | `max_eig_err = 7.79e-16`, `rrmse_err = 1.96e-14` | Exact Jovanović global optimal amplitude match |
| `PyDMD.DMD(svd_rank=4, tlsq_rank=4, exact=True)` | `max_eig_err = 5.55e-16` | Exact Hemati TLSQ subspace denoising match |
| `PyDMD.FbDMD(svd_rank=4)` (`coupled_oscillator_s.csv`) | `max_eig_err = 1.70e-05` | Well-separated singular values ($U_f \approx U_b$) |
| `FB-DMD` Shared-POD Truth (`noisy_oscillator.csv`) | `max_eig_err = 2.02e-04` vs exact $1.25/2.75\text{ Hz}$ | **Shared-POD finding**: `PyDMD 2025.8.1` computes separate $U_f, U_b$ without Dawson et al. (2016) basis alignment $Q = U_f^T U_b$, causing `0.0849` sign-flip drift on near-degenerate noisy singular values; `moonbit-dmd` projects both $\tilde{A}_f, \tilde{A}_b$ into shared $U_r$ and recovers the true frequencies to `2.02e-04` |
| `PyDMD.HankelDMD(svd_rank=4, d=12)` | `max_eig_err = 3.28e-15` | Exact Takens delay-embedding match |
| `PyDMD.DMDc(svd_rank=-1)` | `max_eig_err = 1.32e-15` | Exact autonomous spectrum match |
| `PySINDy.SINDy(STLSQ)` (`lorenz_sindy.csv`) | `max_coef_err = 8.45e-07` | Exact 7/30 sparse support & coefficients |
| `PySINDy.SINDy(SR3)` (`lorenz_sindy.csv`) | `max_coef_err = 8.50e-12` | Exact 7/30 SR3 sparse recovery match |
| `PySINDy.SINDy(SmoothedFiniteDifference)` (`lotka_volterra_sindy.csv`) | `max_coef_err = 2.76e-04` | Exact 4/12 Savitzky-Golay predator-prey match |
| `PySINDy.SINDy.fit(X, u=U)` (`duffing_sindyc.csv`, deg=3) | `max_coef_err = 1.86e-07` | Exact 5/40 actuated Duffing nonlinear ODE match |
| `PySINDy.SINDy(STLSQ)` (`cylinder_wake_meanfield.csv`) | `max_coef_err = 1.13e-05` | Exact 9/30 Noack/PNAS 3-mode fluid wake match |

---

## 3. 3-Backend Cross-Parity & Standalone External Consumer

| Target Suite | Backends Tested | SHA-256 Digest Parity | Max Cross-Backend Float Drift |
|---|---|---|---|
| `cmd/main` (10 Engines: Exact+Opt+TLSQ+FB+Hankel+Lynx-Hare+DMDc+SINDy+SINDYc+Wake + 10 Audits) | `js`, `wasm-gc`, `native` | **100% Identical** across all 10 SHA-256 digests | `1.88e-13` |
| `cmd/audit_suite` (`s==ms==ns==h` SI Invariance + Hankel + DMDc + SINDy + SINDYc + 3 Tamper Checks) | `js`, `wasm-gc`, `native` | **100% Identical** (`s_sha256 == ms_sha256 == ns_sha256 == h_sha256`) | `0.00e+00` |
| `examples/public_consumer` (`tools/ci-public-consumer.py` via `moon work`) | `js`, `wasm-gc`, `native` | **100% Identical** (`6889695181c8d95c...`, incl. UTF-16 LE BOM `ms` twin, TLSQ & SINDYc) | `< 1e-12` |

---

## 4. P0-5 Negative-Control Tamper-Detection Matrix

Every `audit_*` routine independently re-derives operators, eigenpair residuals, reduced operators $\tilde{A}$ (with zero exemptions across Exact, Opt, FB, Hankel, Hankel-FB, TLSQ, and Paired variants), trajectories, and RK4 rollouts directly from the raw data without trusting cached fields. All 13 negative-control tamper tests in `dmd_test.mbt` fail closed (`certified == false`):

| Test Case | Injected Perturbation | Expected | Actual |
|---|---|---|---|
| `p0_5_tamper_dmd_eigenvalue_rejected` | `modes[0].eigenvalue += 0.03` | `certified == false` | **PASS** (rejected by eigenpair residual & spectral check) |
| `p0_5_tamper_dmd_frequency_hz_rejected` | `modes[0].frequency_hz += 0.25` | `certified == false` | **PASS** (rejected by continuous spectral consistency check) |
| `p0_5_tamper_dmd_faked_rrmse_rejected` | `result.rrmse += 0.05` | `certified == false` | **PASS** (rejected by independent reconstruction parity check) |
| `p0_5_tamper_hankel_amplitude_rejected` | `modes[0].amplitude *= 1.2` | `certified == false` | **PASS** (rejected by Hankel re-synthesis & energy check) |
| `p0_5_tamper_hankel_atilde_rejected` | `atilde[0, 0] += 0.05` on `hankel_dmd` | `certified == false` | **PASS** (rejected by independent Hankel $\tilde{A}$ re-derivation) |
| `p0_5_tamper_hankel_fb_atilde_rejected` | `atilde[1, 0] += 0.04` on `hankel_fb_dmd` | `certified == false` | **PASS** (rejected by independent Hankel-FB $\tilde{A}$ re-derivation) |
| `p0_5_tamper_tlsq_atilde_rejected` | `atilde[0, 1] += 0.05` on `tlsq_dmd` | `certified == false` | **PASS** (rejected by `audit_tlsq_dmd` independent TLSQ re-derivation) |
| `dmd_pairs_audit_and_p0_5_tamper_rejected` | `atilde[0, 0] += 0.05` or `rrmse += 0.05` on `paired_dmd` | `certified == false` | **PASS** (rejected by `audit_dmd_pairs` one-step & $\tilde{A}$ audit) |
| `p0_5_tamper_dmdc_b_matrix_rejected` | `b_matrix[0, 0] += 0.15` | `certified == false` | **PASS** (rejected by independent one-step & rollout audit) |
| `dmdc_known_b_audit_and_tamper_rejected` | `a_matrix[0, 0] += 0.10` on known-$B$ DMDc | `certified == false` | **PASS** (rejected by independent DMDc audit) |
| `p0_5_tamper_sindy_coefficient_rejected` | `coefficients[1, 0] += 0.4` | `certified == false` | **PASS** (rejected by independent derivative & RK4 rollout audit) |
| `sindy_multi_audit_and_p0_5_tamper_rejected` | `coefficients[1, 0] += 0.3` on multi-trajectory SINDy | `certified == false` | **PASS** (rejected by `audit_sindy_multi` stacked audit) |
| `p0_5_tamper_sindyc_coefficient_and_rrmse_rejected` | `coefficients[1, 1] += 0.25` or `rollout_rrmse += 0.05` | `certified == false` | **PASS** (rejected by `audit_sindy_control` forced RK4 audit) |

---

## 5. CLI Contracts & Package Archive Gate

- **CLI Subprocess Contracts (`tools/ci-consumers.py`)**: **42/42 PASS** across all 11 subcommands (`dmd` incl. `--opt`/`--tlsq`, `fbdmd`, `hankel`, `dmdc`, `sindy`, `sindyc`, `forecast`, `audit`, `diff`, `render-svg`, `render-html`), `--stdin`, `--out --exclusive` collision (`exit 2`), `> 16 MiB` input cap (`exit 2`), UTF-8 BOM / UTF-16 LE BOM / UTF-16 BE BOM raw-byte parity, `ns`/`ms`/`s` SI invariance, invalid UTF-8 / lone UTF-16 surrogate / embedded NUL / unknown `# UNIT:` directive rejection (`exit 2`), audit & diff gate failures (`exit 3`), non-ASCII & space paths, and cross-CWD invocation.
- **Mooncakes Package Integrity & Mutant Gate (`tools/ci-package.py`)**: Verifies real `moon package --list` ZIP archive (`RacketDcp1561-dmd-0.3.2.zip`, all governance/doc artifacts + 10 fixtures + all MoonBit sources + Apache-2.0 SHA-256 + verbatim PyDMD/PySINDy MIT `NOTICE` clauses) and rejects **11/11** adversarial ZIP mutants.

---

## 6. 5-Run Median Release Performance Benchmark (`tools/bench_perf.py`)

Measured across 5 timed runs (after 1 warmup) of compiled `--release` artifacts on Windows x86_64:

| Workload | Native Median (min–max) | Wasm-GC Median (min–max) | JS/Node Median (min–max) |
|---|---|---|---|
| `cmd/main` (10 Engines: Exact+Opt+TLSQ+FB+Hankel+Lynx-Hare+DMDc+SINDy+SINDYc+Wake + 10 Audits) | **37.92 ms** (`34.51–38.37 ms`) | **63.34 ms** (`61.96–71.92 ms`) | **156.77 ms** (`154.87–178.98 ms`) |
| `cmd/audit_suite` (4-Unit SI Twin `s/ms/ns/h` + Hankel + DMDc + SINDy + SINDYc + 3 Tamper Gates) | **28.41 ms** (`28.29–29.49 ms`) | **56.95 ms** (`53.70–75.54 ms`) | **155.04 ms** (`139.80–161.32 ms`) |

---

## 7. Explicit Out-of-Spec Non-Goals

To maintain strict scope clarity without overclaiming, the following extensions outside the core DMD / DMDc / SINDy / SINDYc ODE specification are explicitly marked as **Out-of-Spec Non-Goals** for `v0.3.2`:

- **PDE / Weak-Form SINDy & Parametric Spatio-Temporal Grids**: Partial spatial derivatives ($\partial_x, \partial_{xx}$) and weak-form integral test functions (`WeakPDELibrary`) are deferred beyond `v0.3.2`; `moonbit-dmd` targets finite-dimensional time-series snapshot matrices and ODE trajectories.
- **Variable-Projection / Nonlinear-Optimization DMD (`BOPDMD` / `OptDMD`)**: Variable-projection Levenberg-Marquardt bagged DMD for non-uniformly sampled snapshots is outside `v0.3.2` (the CSV parser strictly enforces uniform $\Delta t$ fail-closed; non-sequential equal-$\Delta t$ pairs are supported via `fit_dmd_pairs`).
- **Distributed / Out-of-Core Streaming SVD & GPU Backends**: Randomized/streaming SVD for multi-gigabyte CFD tensors and CUDA/WebGPU kernels are outside the pure-MoonBit `MAX_INPUT_BYTES = 16 MiB` in-memory boundary.
- **Multi-Resolution Wavelet DMD (`mrDMD`) & Compressed-Sensing DMD**: Hierarchical recursive time-window splitting and $L_1$ compressed reconstruction are planned future extensions rather than `v0.3.2` guarantees.

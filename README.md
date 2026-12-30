# moonbit-dmd (`RacketDcp1561/dmd`)

> **Install from mooncakes.io**: [https://mooncakes.io/docs/RacketDcp1561/dmd](https://mooncakes.io/docs/RacketDcp1561/dmd) · `moon add RacketDcp1561/dmd@0.3.2` · **License**: Verbatim `Apache-2.0` · **Toolchain**: `moonc >= 1.0.0-rc3` (`js` / `wasm-gc` / `native` debug & `--release`)

Clean-room, zero-dependency pure-MoonBit engine for **Dynamic Mode Decomposition (DMD)** and **Sparse Identification of Nonlinear Dynamics (SINDy)**, inspired by [PyDMD](https://github.com/PyDMD/PyDMD) and [PySINDy](https://github.com/dynamicslab/pysindy).

`moonbit-dmd` runs natively across **JavaScript (`js`)**, **WebAssembly GC (`wasm-gc`)**, and **Native (`native`)** with zero C/Fortran/Python runtime dependencies, zero `.unwrap()`/`panic()`/`abort()`/`todo()` calls in library code, fail-closed UTF-8 & UTF-16 BOM parsing, independent post-hoc audit certificates with SHA-256 fingerprints, and offline SVG/HTML5 visualization.

---

## Highlights & Scope

| Domain | Capabilities Implemented in Pure MoonBit | Key Entry Points |
|---|---|---|
| **Complex Linear Algebra & Spectral Core** | Double-precision `Complex` (Smith division, `ln`, `exp`, `sqrt`), Householder QR, One-Sided Hestenes-Jacobi Economy SVD, Gavish-Donoho (2014) optimal hard threshold, Real Non-Symmetric Upper Hessenberg + Francis Double-Shift QR Real Schur & TREVC Complex Eigensolver, Complex Householder QR Least Squares, Phase-Aligned Matrix Square Root | `svd_economy`, `gavish_donoho_rank`, `eig_real`, `real_schur`, `solve_complex_lstsq`, `matrix_sqrt_aligned` |
| **Exact, Opt, TLSQ, Paired & Forward-Backward DMD** | Tu et al. (2014) Exact/Projected & non-sequential paired DMD, Jovanović et al. (2014) global optimal mode amplitudes (`opt=True`), Hemati et al. (2017) Total Least Squares de-biased DMD (`tlsq_rank`), continuous-time Koopman frequencies $\omega_k = \ln(\lambda_k)/\Delta t$, Dawson et al. (2016) shared-POD Forward-Backward DMD & `fit_fb_dmd_opt`, multi-step & off-grid forecasting | `fit_dmd`, `fit_dmd_opt`, `fit_tlsq_dmd`, `fit_dmd_pairs`, `fit_fb_dmd`, `fit_fb_dmd_opt`, `forecast_dmd`, `predict_dmd_at_times`, `diff_dmd_results` |
| **Time-Delay Hankel-DMD** | Takens $d$-delay Hankel matrix embedding & anti-diagonal de-embedding (both Forward & Forward-Backward modes) to resolve standing waves and scalar multi-frequency signals | `build_hankel_matrix`, `deembed_hankel_matrix`, `fit_hankel_dmd` |
| **DMD with Control (DMDc)** | Proctor, Brunton & Kutz (2016) controlled dynamics $x_{k+1} = A x_k + B u_k$ supporting both unknown-$B$ two-SVD and known-$B$ formulations, autonomous spectrum extraction, and closed-loop forced simulation | `fit_dmdc`, `fit_dmdc_matrix`, `simulate_dmdc`, `simulate_linear_control` |
| **SINDy, Multi-Trajectory SINDy & SINDYc** | 2nd/4th-order central differences + boundary-complete Savitzky-Golay derivative filter, composable polynomial (degree $0..5$) + Fourier ($\sin(k x), \cos(k x)$) libraries, STLSQ & SR3 ($L_0$/$L_1$), multi-trajectory stacking, actuated nonlinear **SINDYc** $\dot{x} = \Theta(x, u)\Xi$, RK4 & forced midpoint-RK4 rollout | `differentiate_trajectory`, `build_feature_specs`, `fit_sindy`, `fit_sindy_multi`, `fit_sindy_control`, `simulate_sindy_ode`, `simulate_sindy_control_ode` |
| **Fail-Closed I/O & 6-Unit SI Invariance** | Pure-MoonBit strict byte decoder (UTF-8, UTF-8 BOM, UTF-16 LE/BE BOM, 16 MiB cap, rejects invalid/overlong UTF-8, lone surrogates, NUL bytes), strict CSV directives (`# NAME`, `# DT`, `# TIME_UNIT: ns\|us\|ms\|s\|min\|h`, `# CONTROLS`), Fortran `D`-exponent support, exact 6-unit physical SI invariance | `decode_text_bytes`, `parse_dmd_bytes`, `parse_dmd_csv`, `encode_dmd_csv` |
| **Independent Audit & Offline Visualization** | Post-hoc independent operator/$\tilde{A}$/eigenpair/RRMSE/RK4 auditors across all variants (zero exemptions) with FIPS 180-4 SHA-256 fingerprints and 13 P0-5 tamper checks; zero-CDN active-row-preserving SVG & HTML5 dashboards | `audit_dmd`, `audit_tlsq_dmd`, `audit_dmd_pairs`, `audit_dmdc`, `audit_sindy`, `audit_sindy_multi`, `audit_sindy_control`, `render_dmd_svg`, `render_sindy_svg`, `render_dmd_html`, `render_sindy_html` |

---

## Architecture & Repository Layout

```text
moonbit-dmd/
├── moon.mod, moon.pkg, pkg.generated.mbti  # MoonBit 1.0 manifest & frozen public interface
├── types.mbt, sha256.mbt                   # Domain types, DmdError, FIPS 180-4 SHA-256
├── complex_linalg.mbt, svd.mbt, eig.mbt    # Complex QR/LU, Jacobi SVD, Francis double-shift QR eigensolver
├── dmd.mbt, hankel_dmd.mbt, dmdc.mbt       # Exact DMD, FB-DMD, Hankel-DMD, DMDc & forecasting
├── sindy.mbt                               # Central2/4 & Savitzky-Golay diff, Poly+Fourier, STLSQ/SR3, RK4
├── parser.mbt, audit.mbt, datasets.mbt     # Fail-closed UTF-8/UTF-16 CSV codec, post-hoc auditors, 10 benchmarks
├── svg.mbt, report.mbt                     # Offline SVG plots, HTML5 dashboards, versioned JSON ("1.0.0")
├── dmd_test.mbt, README.mbt.md             # 88 unit/tamper tests + 8 executable doc-tests (96 total x 3 targets)
├── js/                                     # CJS foreign library backing tools/dmd.cjs
├── cmd/{main,audit_suite,render_svg,render_html}/  # 4 standalone runnable executables
├── examples/                               # 10 CSV benchmarks (incl. 1900-1920 Lynx-Hare) + public_consumer/
├── tools/                                  # dmd.cjs CLI, ci-package/consumers/public-consumer, bench_perf.py
├── verification/                           # Offline NumPy/SciPy oracle + optional PyDMD/PySINDy verifier
└── LICENSE, NOTICE, SOURCES.md, VALIDATION.md, PROPOSAL.md
```

---

## Mathematical Formulation

### 1. Exact DMD & Gavish-Donoho Optimal Rank Selection

Given uniformly sampled snapshots $X = [x_0, \dots, x_{m-2}] \in \mathbb{R}^{n \times (m-1)}$ and $X' = [x_1, \dots, x_{m-1}] \in \mathbb{R}^{n \times (m-1)}$:

1. Compute the economy SVD $X = U \Sigma V^T$ using Householder QR pre-reduction (for tall/wide aspect ratios) followed by one-sided Hestenes-Jacobi sweeps.
2. Truncate to rank $r$ via `Full`, `Fixed(r)`, cumulative energy `Energy(tau)`, or Gavish & Donoho (2014) optimal hard thresholding:
   $$\omega(\beta) = 0.56 \beta^3 - 0.95 \beta^2 + 1.82 \beta + 1.43, \qquad \beta = \frac{\min(n, m-1)}{\max(n, m-1)}, \qquad \tau = \omega(\beta) \cdot \sigma_{\text{med}}$$
3. Form the reduced Koopman operator $\tilde{A} = U_r^T X' V_r \Sigma_r^{-1} \in \mathbb{R}^{r \times r}$ and compute its exact complex eigenpairs $\tilde{A} W = W \Lambda$ via real non-symmetric Francis double-shift QR Schur decomposition (`real_schur`) and triangular back-substitution (`eig_real`).
4. Recover Exact DMD modes $\Phi = X' V_r \Sigma_r^{-1} W$ (or Projected modes $\Phi = U_r W$), initial amplitudes $b = \Phi^+ x_0$ via complex Householder QR least squares, and continuous-time Koopman frequencies:
   $$\omega_k = \frac{\ln(\lambda_k)}{\Delta t}, \qquad f_k = \frac{\operatorname{Im}(\omega_k)}{2\pi}\ \text{[Hz]}, \qquad \gamma_k = \operatorname{Re}(\omega_k)\ \text{[s}^{-1}\text{]}$$

### 2. Forward-Backward DMD (`fit_fb_dmd`)

Additive sensor noise biases standard forward DMD eigenvalues inward ($|\lambda_k| < |\lambda_k^{\text{true}}|$). Following Dawson et al. (2016), `fit_fb_dmd` computes both the forward reduced operator $\tilde{A}_f = U_r^T X' V_r \Sigma_r^{-1}$ and backward reduced operator $\tilde{A}_b = (U_r^T X)(U_r^T X')^+$ inside the shared POD basis $U_r$, then forms the phase-aligned matrix square root:
$$\tilde{A}_{fb} = \left(\tilde{A}_f \tilde{A}_b^{-1}\right)^{1/2}$$
Each eigenvalue root sign is aligned via Rayleigh quotient against $\tilde{A}_f$, preserving exact phase quadrants while cancelling $O(\sigma^2)$ damping bias. On `examples/noisy_oscillator.csv`, FB-DMD cuts total unit-circle eigenvalue bias by **8.75×** (`0.0035 -> 0.0004`) while matching `scipy.linalg.sqrtm` to `8.90e-16`.

### 3. Time-Delay Hankel-DMD (`fit_hankel_dmd`)

For scalar or standing-wave observations ($n = 1$), snapshot DMD is capped at rank 1 and cannot represent complex conjugate oscillations (RRMSE `> 0.5`). `fit_hankel_dmd` lifts the snapshots into a $d$-delay Takens Hankel matrix $H \in \mathbb{R}^{(n d) \times (m - d + 1)}$, performs Exact or FB-DMD in delay coordinates, and recovers physical trajectories via anti-diagonal averaging (`deembed_hankel_matrix`). On `examples/standing_wave_1d.csv` ($d = 12, r = 4$), Hankel-DMD recovers both $0.5\text{ Hz}$ and $1.6\text{ Hz}$ modes with physical RRMSE **`6.39e-13`**.

### 4. DMD with Control (`fit_dmdc`)

For actuated systems $x_{k+1} = A x_k + B u_k$ with control sequence $\Upsilon \in \mathbb{R}^{p \times (m-1)}$:
- **Unknown $B$**: Stacks $\Omega = [X^T, \Upsilon^T]^T$, performs input-space SVD ($\Omega = \tilde{U}\tilde{\Sigma}\tilde{V}^T$) and output-space SVD ($X' = \hat{U}\hat{\Sigma}\hat{V}^T$), recovering $\hat{A} = \hat{U}_r \hat{U}_r^T X' \tilde{V}_q \tilde{\Sigma}_q^{-1} \tilde{U}_1^T$ and $\hat{B} = \hat{U}_r \hat{U}_r^T X' \tilde{V}_q \tilde{\Sigma}_q^{-1} \tilde{U}_2^T$.
- **Known $B$**: Subtracts $B \Upsilon$ from $X'$ and solves for $\hat{A}$ directly via economy SVD of $X$.

### 5. SINDy (`fit_sindy`)

Discovers sparse parsimonious ODEs $\dot{X} \approx \Theta(X)\Xi$ from time-series trajectories:
- **Numerical differentiation**: `Central2`, `Central4` (with exact 5-point 4th-order one-sided boundaries), and boundary-complete `SavitzkyGolay(window, poly_order)` matching `scipy.signal.savgol_filter` to `< 1.2e-14`.
- **Feature library $\Theta(X)$**: Composable polynomial monomials up to degree 5 (`include_bias`) plus optional Fourier harmonics $\sin(k x_j), \cos(k x_j)$.
- **Sparse optimizers**: Sequentially Thresholded Least Squares (`STLSQ(threshold, alpha, max_iter)`) and Sparse Relaxed Regularized Regression (`SR3(threshold, nu, soft, max_iter)`) with support debiasing and classical RK4 trajectory rollout verification.

---

## Quickstart (Local Build & Verification)

> **Live on mooncakes.io**: Published at [https://mooncakes.io/docs/RacketDcp1561/dmd](https://mooncakes.io/docs/RacketDcp1561/dmd) — install directly with `moon add RacketDcp1561/dmd@0.3.2` (verified end-to-end in a fresh external project on `wasm-gc`). Verified green across both GitHub Actions CI jobs (96 3-backend debug & `--release` tests + 42 CLI contracts + 11-mutant package gate + 12 upstream PyDMD/PySINDy differential checks) on `moonc >= 1.0.0-rc3` ([CI Run 52772344325](https://github.com/RacketDcp1561/moonbit-dmd/actions/runs/52772344325)).

### 1. Build & Test Across All 3 Backends

Requires MoonBit `moonc >= 1.0.0-rc3` (verified on `moonc v1.0.0-rc3+59b6157b9`):

```bash
git clone https://github.com/RacketDcp1561/moonbit-dmd.git
cd moonbit-dmd

python3 tools/check-moonc-version.py
moon fmt --check
moon check --target all --deny-warn

# Run all 96 tests (88 unit/tamper tests + 8 README.mbt.md doc-tests) on all 3 targets (debug & release)
moon test --target js --deny-warn
moon test --target wasm-gc --deny-warn
moon test --target native --deny-warn
moon test --target js --release --deny-warn
moon test --target wasm-gc --release --deny-warn
moon test --target native --release --deny-warn

# Build release artifacts (4 cmd executables + js CJS foreign library)
moon build --target js --release --deny-warn
moon build --target wasm-gc --release --deny-warn
moon build --target native --release --deny-warn
```

### 2. Using the Pure-MoonBit Library API

```moonbit
// Parse raw UTF-8 / UTF-16 BOM bytes or CSV text (strict SI time scaling)
let ds = match @dmd.parse_dmd_csv(@dmd.demo_coupled_oscillator_csv()) {
  Ok(d) => d
  Err(e) => fail(e.message())
}

// Fit Exact DMD and verify with an independent post-hoc AuditCertificate
let dmd_res = match @dmd.fit_dmd(ds, @dmd.DmdConfig::default()) {
  Ok(r) => r
  Err(e) => fail(e.message())
}
let cert = @dmd.audit_dmd(ds, dmd_res, @dmd.AuditConfig::default())
assert_true(cert.certified)

// Multi-step future forecasting & offline SVG / HTML5 report generation
let forecast = match @dmd.forecast_dmd(dmd_res, 180) {
  Ok(m) => m
  Err(e) => fail(e.message())
}
let svg = @dmd.render_dmd_svg(ds, dmd_res, Some(forecast))
let html = @dmd.render_dmd_html(ds, dmd_res, Some(forecast), cert)
```

For executable examples covering Exact DMD, `s`/`ms` invariance, FB-DMD, Hankel-DMD, DMDc, and SINDy, see [README.mbt.md](README.mbt.md) and [examples/public_consumer/main.mbt](examples/public_consumer/main.mbt).

---

## Input CSV Specification & Fail-Closed Encoding

`parse_dmd_bytes(raw : Bytes)` and `tools/dmd.cjs` decode raw byte streams strictly in pure MoonBit:
- **Supported encodings**: UTF-8, UTF-8 with BOM (`EF BB BF`), UTF-16 LE with BOM (`FF FE`), UTF-16 BE with BOM (`FE FF`), CRLF/CR/LF line endings, and Fortran `D`/`d` float exponents (`1.5D-2`).
- **Fail-closed rejections**: Empty input, size `> 16 MiB` (`MAX_INPUT_BYTES`), invalid/overlong UTF-8, UTF-8 encoded surrogates, odd-length UTF-16, lone high/low UTF-16 surrogates, embedded NUL bytes, `NaN`/`Inf`, non-uniform timestamps, duplicate column headers, and unrecognized `# KEY:` metadata directives (zero silent semantic ignores).
- **Supported metadata headers**:
  - `# NAME: <label>`
  - `# DT: <positive finite number>`
  - `# TIME_UNIT: ns | us | ms | s | min | h` (all timestamps and `dt` are normalized to canonical SI seconds)
  - `# CONTROLS: <col1,col2,...>` (for DMDc datasets)
  - `# DESCRIPTION: <text>`

---

## CLI Reference (`tools/dmd.cjs`)

After `moon build --target js --release`, invoke the zero-dependency Node CLI (which delegates all decoding, math, auditing, and rendering to the MoonBit JS foreign library):

```bash
# Exact DMD, Jovanovic Optimal Amplitudes (--opt), and Hemati TLSQ-DMD (--tlsq)
node tools/dmd.cjs dmd examples/coupled_oscillator_s.csv --rank 4
node tools/dmd.cjs dmd examples/noisy_oscillator.csv --rank 4 --opt
node tools/dmd.cjs dmd examples/noisy_oscillator.csv --rank 4 --tlsq 4 --opt

# Forward-Backward DMD on noisy oscillator
node tools/dmd.cjs fbdmd examples/noisy_oscillator.csv --rank 4

# Time-Delay Hankel-DMD on scalar 1D standing wave & real Hudson's Bay 1900-1920 Lynx-Hare pelts
node tools/dmd.cjs hankel examples/standing_wave_1d.csv --delays 12 --rank 4
node tools/dmd.cjs hankel examples/lynx_hare_1900_1920.csv --delays 5 --rank 6 --max-rrmse 0.45

# DMD with Control (recovers A, B, autonomous spectrum, closed-loop rollout)
node tools/dmd.cjs dmdc examples/forced_actuator_dmdc.csv

# SINDy & SINDYc sparse equation discovery (STLSQ / SR3 + central4 / savgol)
node tools/dmd.cjs sindy examples/lorenz_sindy.csv --degree 2 --threshold 0.5
node tools/dmd.cjs sindy examples/cylinder_wake_meanfield.csv --degree 2 --threshold 0.1
node tools/dmd.cjs sindy examples/lorenz_sindy.csv --optimizer sr3 --threshold 0.5 --nu 1.0
node tools/dmd.cjs sindy examples/lotka_volterra_sindy.csv --diff savgol --sg-window 9 --sg-order 3 --threshold 0.2
node tools/dmd.cjs sindyc examples/duffing_sindyc.csv --degree 3 --threshold 0.15

# Multi-step forecasting
node tools/dmd.cjs forecast examples/coupled_oscillator_s.csv --rank 4 --steps 180

# CI Audit & SI Unit-Invariance Diff Gates (exit 0 pass, exit 2 input/IO error, exit 3 gate fail)
node tools/dmd.cjs audit examples/coupled_oscillator_s.csv --mode dmd --rank 4
node tools/dmd.cjs diff examples/coupled_oscillator_s.csv examples/coupled_oscillator_ms.csv --rank 4 --tol 1e-11

# Offline SVG & HTML5 report rendering with atomic exclusive output
node tools/dmd.cjs render-svg examples/coupled_oscillator_s.csv --rank 4 --forecast-steps 160 --out spectrum.svg --exclusive
node tools/dmd.cjs render-html examples/lorenz_sindy.csv --mode sindy --threshold 0.5 --out lorenz.html
```

---

## Verified Numerical Accuracy & Release Performance

Full methodology and negative-control tamper results are documented in [VALIDATION.md](VALIDATION.md).

### Independent Python + NumPy/SciPy Oracle Parity (`verification/verify_oracle.py`)

| Benchmark | Independent Oracle | Max Drift vs Oracle | Verified Metric |
|---|---|---|---|
| Exact DMD (`coupled_oscillator_s.csv`) | NumPy SVD + `eig` | `4.97e-16` (eig), `3.19e-15` (RRMSE) | RRMSE `4.75e-14`, $0.8\text{ Hz}$ & $2.1\text{ Hz}$ exact |
| 6-Unit SI Invariance (`ns`/`us`/`ms`/`s`/`min`/`h`) | Cross-unit check | `0.00e+00 Hz` | Byte-identical audit SHA-256 `6889695181c8d95c...` |
| Opt-DMD (`noisy_oscillator.csv`, `--opt`) | NumPy Gram-Vandermonde | `3.43e-16` (eig), `3.96e-16` (RRMSE) | Cuts noisy RRMSE `0.0930 -> 0.0521` (-44%) |
| TLSQ-DMD (`noisy_oscillator.csv`, `--tlsq 4 --opt`) | NumPy Hemati TLSQ | `8.50e-16` (eig), `2.78e-16` (RRMSE) | Cuts noisy RRMSE **2.96×** (`0.0930 -> 0.0314`) |
| FB-DMD (`noisy_oscillator.csv`) | NumPy + `scipy.linalg.sqrtm` | `8.90e-16` (eig) | Cuts noise damping bias **8.75×** (`0.0035 -> 0.0004`) |
| Hankel-DMD (`standing_wave_1d.csv`, $d=12$) | NumPy Hankel SVD + `eig` | `9.02e-15` (eig) | Physical RRMSE `6.39e-13` (rank-1 DMD fails `> 0.5`) |
| DMDc (`forced_actuator_dmdc.csv`) | NumPy two-SVD | `8.88e-16` ($A$), `8.60e-16` ($B$) | One-step `5.52e-16`, rollout `3.58e-15` |
| SINDy STLSQ (`lorenz_sindy.csv`) | NumPy SVD-ridge STLSQ | `7.11e-14` ($\Xi$) | Exact `7/30` Lorenz terms, RK4 rollout `1.59e-4` |
| SINDy SR3 (`lorenz_sindy.csv`, $L_0$) | NumPy SR3 + debiasing | `7.11e-14` ($\Xi$) | Exact `7/30` Lorenz terms, certified RK4 rollout |
| SINDy SavGol (`lotka_volterra_sindy.csv`) | `scipy.signal.savgol_filter` | `1.15e-14` ($\Xi$) | Exact `4/12` predator-prey terms |
| SINDYc Duffing (`duffing_sindyc.csv`, deg=3) | NumPy augmented $\Theta(X,U)$ | `6.88e-15` ($\Xi$) | Exact `5/40` actuated Duffing terms, RK4 `4.40e-5` |
| Cylinder Wake (`cylinder_wake_meanfield.csv`) | NumPy degree-2 STLSQ | `1.25e-15` ($\Xi$) | Exact `9/30` Noack/PNAS vortex-shedding terms, RK4 `1.72e-6` |
| Forecast Extrapolation (`steps=120..179`) | Analytical coupled oscillator | `1.16e-13` (max abs) | 60-step out-of-sample trajectory extrapolation |
| 3-Backend Parity (`js` / `wasm-gc` / `native`) | `cmd/main` (10 engines) & `cmd/audit_suite` | `1.88e-13` / `0.00e+00` | Byte-identical SHA-256 across all 3 targets |

### 5-Run Median Release Timings (`tools/bench_perf.py`)

| Workload | Native | Wasm-GC (`moonrun`) | JS (`node`) |
|---|---|---|---|
| `cmd/main` (10 Engines: Exact + Opt + TLSQ + FB + Hankel + Lynx-Hare + DMDc + SINDy + SINDYc + Wake + 10 Audits) | **37.92 ms** | **63.34 ms** | **156.77 ms** |
| `cmd/audit_suite` (4-Unit SI Twin `s/ms/ns/h` + Hankel + DMDc + SINDy + SINDYc + 3 Tamper Gates) | **28.41 ms** | **56.95 ms** | **155.04 ms** |

---

## Verification & Packaging Gates

Run the complete local verification suite:

```bash
moon package --list
python3 tools/ci-package.py          # Verifies real archive + rejects 11/11 ZIP mutants
python3 tools/ci-consumers.py        # 42 CLI subprocess contract tests
python3 tools/ci-public-consumer.py  # External `moon work` consumer on js, wasm-gc, native
python3 verification/verify_oracle.py # Independent NumPy/SciPy oracle + 3-backend drift + LICENSE SHA-256
python3 tools/bench_perf.py          # 5-run median Release benchmark
```

---

## License & Provenance

- Licensed under the verbatim **Apache License, Version 2.0** ([LICENSE](LICENSE), LF SHA-256 `cfc7749b96f63bd31c3c42b5c471bf756814053e847c10f3eb003417bc523d30`).
- Upstream MIT License attributions for PyDMD and PySINDy are preserved in [NOTICE](NOTICE).
- Full fixture, literature, and oracle provenance is documented in [SOURCES.md](SOURCES.md).

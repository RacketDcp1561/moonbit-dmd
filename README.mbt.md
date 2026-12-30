# RacketDcp1561/dmd — Executable Package Examples

> **Live Package**: [https://mooncakes.io/docs/RacketDcp1561/dmd](https://mooncakes.io/docs/RacketDcp1561/dmd) · `moon add RacketDcp1561/dmd@0.3.2` · Apache-2.0 · `moonc >= 1.0.0-rc3`

Clean-room pure MoonBit Dynamic Mode Decomposition (Exact/Opt/TLSQ/Paired/Forward-Backward/Hankel DMD, DMDc) and Sparse Identification of Nonlinear Dynamics (SINDy, Multi-Trajectory SINDy, and actuated SINDYc with STLSQ & SR3).

All 8 examples below are executed automatically by `moon test` (debug & `--release`) across `js`, `wasm-gc`, and `native`.

## 1. Exact DMD Modal Analysis & Multi-Step Forecasting

```mbt check
///|
test "doc_exact_dmd_and_forecast" {
  let ds = match @dmd.parse_dmd_csv(@dmd.demo_coupled_oscillator_csv()) {
    Ok(d) => d
    Err(e) => fail(e.message())
  }
  let res = match @dmd.fit_dmd(ds, @dmd.DmdConfig::default()) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  assert_eq(res.rank, 4)
  assert_true(res.rrmse < 1.0e-12)
  let fc = match @dmd.forecast_dmd(res, 160) {
    Ok(m) => m
    Err(e) => fail(e.message())
  }
  assert_eq(fc.cols, 160)
  let cert = @dmd.audit_dmd(ds, res, @dmd.AuditConfig::default())
  assert_true(cert.certified)
}
```

## 2. Physical Time-Unit Invariance (`s` vs `ms`)

```mbt check
///|
test "doc_time_unit_invariance" {
  let ds_s = match @dmd.parse_dmd_csv(@dmd.demo_coupled_oscillator_csv()) {
    Ok(d) => d
    Err(e) => fail(e.message())
  }
  let ds_ms = match @dmd.parse_dmd_csv(@dmd.demo_coupled_oscillator_ms_csv()) {
    Ok(d) => d
    Err(e) => fail(e.message())
  }
  let cfg : @dmd.DmdConfig = {
    svd_rank: @dmd.Fixed(4),
    exact_modes: true,
    stability_tol: 1.0e-3,
  }
  let rs = match @dmd.fit_dmd(ds_s, cfg) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let rms = match @dmd.fit_dmd(ds_ms, cfg) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let diff = @dmd.diff_dmd_results(rs, rms, 1.0e-12)
  assert_true(diff.within_tolerance)
}
```

## 3. Forward-Backward DMD Sensor-Noise Bias Correction

```mbt check
///|
test "doc_fb_dmd_noise_correction" {
  let ds = match @dmd.parse_dmd_csv(@dmd.demo_noisy_oscillator_csv()) {
    Ok(d) => d
    Err(e) => fail(e.message())
  }
  let res = match
    @dmd.fit_fb_dmd(ds, {
      svd_rank: @dmd.Fixed(4),
      exact_modes: false,
      stability_tol: 5.0e-3,
    }) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let cert = @dmd.audit_dmd(ds, res, @dmd.AuditConfig::default())
  assert_true(cert.certified)
  assert_true(res.rrmse < 0.1)
}
```

## 4. Time-Delay Hankel-DMD on a 1D Standing Wave

```mbt check
///|
test "doc_hankel_dmd_standing_wave" {
  let ds = match @dmd.parse_dmd_csv(@dmd.demo_standing_wave_csv()) {
    Ok(d) => d
    Err(e) => fail(e.message())
  }
  let res = match
    @dmd.fit_hankel_dmd(ds, {
      delays: 12,
      svd_rank: @dmd.Fixed(4),
      exact_modes: true,
      use_fb: false,
      stability_tol: 1.0e-3,
    }) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  assert_true(res.rrmse < 1.0e-11)
  let cert = @dmd.audit_dmd(ds, res, @dmd.AuditConfig::default())
  assert_true(cert.certified)
}
```

## 5. DMD with Control (DMDc) System Identification

```mbt check
///|
test "doc_dmdc_control_identification" {
  let ds = match @dmd.parse_dmd_csv(@dmd.demo_forced_actuator_csv()) {
    Ok(d) => d
    Err(e) => fail(e.message())
  }
  let res = match @dmd.fit_dmdc(ds, @dmd.DmdcConfig::default()) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  assert_true(res.one_step_rrmse < 1.0e-13)
  assert_true(res.rollout_rrmse < 1.0e-13)
  let cert = @dmd.audit_dmdc(ds, res, @dmd.AuditConfig::default())
  assert_true(cert.certified)
}
```

## 6. SINDy Sparse Governing-Equation Discovery (Lorenz Attractor)

```mbt check
///|
test "doc_sindy_lorenz_discovery" {
  let ds = match @dmd.parse_dmd_csv(@dmd.demo_lorenz_csv()) {
    Ok(d) => d
    Err(e) => fail(e.message())
  }
  let scfg : @dmd.SindyConfig = {
    poly_degree: 2,
    include_bias: true,
    fourier_n_freq: 0,
    diff_method: @dmd.Central4,
    optimizer: @dmd.STLSQ(0.5, 1.0e-5, 25),
  }
  let res = match @dmd.fit_sindy(ds, scfg) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  assert_eq(res.nonzero_terms, 7)
  assert_true(res.derivative_rrmse < 1.0e-3)
  let cert = @dmd.audit_sindy(ds, res, scfg, @dmd.AuditConfig::default())
  assert_true(cert.certified)
}
```

## 7. Total Least Squares DMD (`fit_tlsq_dmd`) & Optimal Global Amplitudes (`fit_dmd_opt`)

```mbt check
///|
test "doc_tlsq_and_optimal_amplitudes_dmd" {
  let ds = match @dmd.parse_dmd_csv(@dmd.demo_noisy_oscillator_csv()) {
    Ok(d) => d
    Err(e) => fail(e.message())
  }
  let cfg : @dmd.DmdConfig = {
    svd_rank: @dmd.Fixed(4),
    exact_modes: true,
    stability_tol: 1.0e-3,
  }
  let opt_res = match @dmd.fit_dmd_opt(ds, cfg) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let tlsq_res = match @dmd.fit_tlsq_dmd(ds, 4, cfg, true) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  assert_true(tlsq_res.rrmse < opt_res.rrmse)
  assert_true(
    @dmd.audit_dmd(ds, opt_res, @dmd.AuditConfig::default()).certified,
  )
  assert_true(
    @dmd.audit_tlsq_dmd(ds, tlsq_res, 4, @dmd.AuditConfig::default()).certified,
  )
}
```

## 8. SINDy with Control (`SINDYc` — Forced Nonlinear Duffing Oscillator)

```mbt check
///|
test "doc_sindyc_forced_duffing_discovery" {
  let ds = match @dmd.parse_dmd_csv(@dmd.demo_duffing_sindyc_csv()) {
    Ok(d) => d
    Err(e) => fail(e.message())
  }
  let scfg : @dmd.SindyConfig = {
    poly_degree: 3,
    include_bias: true,
    fourier_n_freq: 0,
    diff_method: @dmd.Central4,
    optimizer: @dmd.STLSQ(0.15, 1.0e-5, 25),
  }
  let res = match @dmd.fit_sindy_control(ds, scfg) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  assert_eq(res.nonzero_terms, 5)
  assert_true(res.rollout_rrmse < 1.0e-3)
  let cert = @dmd.audit_sindy_control(
    ds,
    res,
    scfg,
    @dmd.AuditConfig::default(),
  )
  assert_true(cert.certified)
}
```

///|
/// Quantize a finite Double deterministically to 9 decimal places for canonical SHA-256 fingerprinting.
fn canonical_float(v : Double) -> String {
  if !v.is_finite() {
    return "NONFINITE"
  }
  let scaled = (v * 1.0e9).round()
  let clean = if scaled == 0.0 { 0.0 } else { scaled / 1.0e9 }
  clean.to_string()
}

///|
/// Compute relative eigenpair residual ||A * phi - lambda * phi||_2 / max(1, |lambda| * ||phi||_2)
/// for a real operator A and complex mode (lambda, phi).
fn real_op_eigen_residual(
  op : DenseMatrix,
  lam : Complex,
  phi : Array[Complex],
) -> Double {
  let n = op.rows
  if op.cols != n || phi.length() != n {
    return 1.0e9
  }
  let mut res_sq = 0.0
  let mut phi_sq = 0.0
  for i = 0; i < n; i = i + 1 {
    let mut ap_i = Complex::zero()
    for j = 0; j < n; j = j + 1 {
      let aij = op.get(i, j)
      if aij != 0.0 {
        ap_i = ap_i.add(phi[j].scale(aij))
      }
    }
    let lp_i = lam.mul(phi[i])
    let diff = ap_i.sub(lp_i)
    res_sq = res_sq + diff.abs_sq()
    phi_sq = phi_sq + phi[i].abs_sq()
  }
  let denom = lam.abs() * phi_sq.sqrt()
  let scale = if denom > 1.0 { denom } else { 1.0 }
  res_sq.sqrt() / scale
}

///|
/// Build independent full-space Koopman operator from raw snapshots (or Hankel matrix)
/// for post-hoc verification of a DMD result across Exact, Opt, FB, Hankel, Hankel-FB, and TLSQ.
fn rebuild_dmd_operators(
  dataset : SnapshotDataset,
  result : DmdResult,
  tlsq_rank_override : Int32,
) -> Result[(DenseMatrix, DenseMatrix, DenseMatrix), DmdError] {
  let data_mat = if result.delay_embeddings > 1 {
    match build_hankel_matrix(dataset.states, result.delay_embeddings) {
      Ok(h) => h
      Err(e) => return Err(e)
    }
  } else {
    dataset.states
  }
  let m = data_mat.cols
  let r = result.rank
  if r <= 0 || m < 3 {
    return Err(InvalidInput("invalid rank or snapshot count during DMD audit"))
  }
  let raw_x1 = match data_mat.slice_cols(0, m - 1) {
    Ok(mat) => mat
    Err(e) => return Err(e)
  }
  let raw_x2 = match data_mat.slice_cols(1, m) {
    Ok(mat) => mat
    Err(e) => return Err(e)
  }
  let (x1, x2) = if result.variant == "tlsq_dmd" {
    let q = if tlsq_rank_override > 0 { tlsq_rank_override } else { r }
    match tlsq_denoise_pairs(raw_x1, raw_x2, q) {
      Ok(pair) => pair
      Err(e) => return Err(e)
    }
  } else {
    (raw_x1, raw_x2)
  }
  let svd = match svd_economy(x1) {
    Ok(s) => s
    Err(e) => return Err(e)
  }
  if r > svd.s.length() || svd.s[r - 1] <= 1.0e-14 * svd.s[0] {
    return Err(
      RankDeficient("reported rank exceeds numerical rank of raw data"),
    )
  }
  let u_r = match svd.u.slice_cols(0, r) {
    Ok(mat) => mat
    Err(e) => return Err(e)
  }
  let v_r = match svd.v.slice_cols(0, r) {
    Ok(mat) => mat
    Err(e) => return Err(e)
  }
  // Exact operator A_exact = X2 * V_r * S_r^{-1} * U_r^T
  let x2_vr = match x2.matmul(v_r) {
    Ok(mat) => mat
    Err(e) => return Err(e)
  }
  let m_mat = DenseMatrix::zeros(data_mat.rows, r)
  for j = 0; j < r; j = j + 1 {
    let inv_s = 1.0 / svd.s[j]
    for i = 0; i < data_mat.rows; i = i + 1 {
      m_mat.set(i, j, x2_vr.get(i, j) * inv_s)
    }
  }
  let ut = u_r.transpose()
  let a_exact = match m_mat.matmul(ut) {
    Ok(mat) => mat
    Err(e) => return Err(e)
  }
  // Projected operator from reported Atilde: A_proj = U_r * result.atilde * U_r^T
  let u_at = match u_r.matmul(result.atilde) {
    Ok(mat) => mat
    Err(e) => return Err(e)
  }
  let a_proj = match u_at.matmul(ut) {
    Ok(mat) => mat
    Err(e) => return Err(e)
  }
  // Recomputed canonical reduced operator Atilde_ref (forward or FB)
  let is_fb = result.variant == "fb_dmd" || result.variant == "hankel_fb_dmd"
  let atilde_ref = if is_fb {
    let y_r = match ut.matmul(x2) {
      Ok(mat) => mat
      Err(e) => return Err(e)
    }
    let x_r = match ut.matmul(x1) {
      Ok(mat) => mat
      Err(e) => return Err(e)
    }
    let at_f = match ut.matmul(m_mat) {
      Ok(mat) => mat
      Err(e) => return Err(e)
    }
    let svd_y = match svd_economy(y_r) {
      Ok(s) => s
      Err(e) => return Err(e)
    }
    let xr_vy = match x_r.matmul(svd_y.v) {
      Ok(mat) => mat
      Err(e) => return Err(e)
    }
    let xr_vy_sinv = DenseMatrix::zeros(r, r)
    for j = 0; j < r; j = j + 1 {
      let inv_s = 1.0 / svd_y.s[j]
      for i = 0; i < r; i = i + 1 {
        xr_vy_sinv.set(i, j, xr_vy.get(i, j) * inv_s)
      }
    }
    let at_b = match xr_vy_sinv.matmul(svd_y.u.transpose()) {
      Ok(mat) => mat
      Err(e) => return Err(e)
    }
    let at_b_inv = match invert_real_matrix(at_b) {
      Ok(inv) => inv
      Err(e) => return Err(e)
    }
    let prod = match at_f.matmul(at_b_inv) {
      Ok(mat) => mat
      Err(e) => return Err(e)
    }
    match matrix_sqrt_aligned(prod, at_f) {
      Ok(mat) => mat
      Err(e) => return Err(e)
    }
  } else {
    match ut.matmul(m_mat) {
      Ok(mat) => mat
      Err(e) => return Err(e)
    }
  }
  Ok((a_exact, a_proj, atilde_ref))
}

///|
/// Core independent DMD auditor with optional explicit `tlsq_rank_override`.
fn audit_dmd_internal(
  dataset : SnapshotDataset,
  result : DmdResult,
  config : AuditConfig,
  tlsq_rank_override : Int32,
) -> AuditCertificate {
  let checks : Array[AuditCheck] = []
  let mut all_ok = true
  // 1. Dimensions, dt, and finiteness check
  let expected_vec_len = dataset.states.rows * result.delay_embeddings
  let mut dims_ok = result.rank > 0 &&
    result.modes.length() == result.rank &&
    result.n_states == dataset.states.rows &&
    result.n_snapshots == dataset.states.cols &&
    result.atilde.rows == result.rank &&
    result.atilde.cols == result.rank &&
    result.atilde.is_finite() &&
    (result.dt_seconds - dataset.dt_seconds).abs() <=
    1.0e-12 * dataset.dt_seconds
  let mut total_energy = 0.0
  for k = 0; k < result.modes.length(); k = k + 1 {
    let m = result.modes[k]
    if !m.eigenvalue.is_finite() ||
      !m.omega.is_finite() ||
      !m.amplitude.is_finite() ||
      !m.frequency_hz.is_finite() ||
      !m.growth_rate.is_finite() ||
      !m.energy.is_finite() ||
      m.mode_vector.length() != expected_vec_len {
      dims_ok = false
    } else {
      for i = 0; i < m.mode_vector.length(); i = i + 1 {
        if !m.mode_vector[i].is_finite() {
          dims_ok = false
        }
      }
      total_energy = total_energy + m.energy
    }
  }
  if !dims_ok {
    all_ok = false
  }
  checks.push({
    name: "dimensions_and_finiteness",
    passed: dims_ok,
    measured: result.rank.to_double(),
    threshold: 1.0,
    detail: if dims_ok {
      "all dimensions, dt_seconds, and complex entries are valid and finite"
    } else {
      "dimension, dt_seconds, or finiteness mismatch against raw dataset"
    },
  })
  // 2. Non-zero modal energy coverage
  let energy_ok = total_energy > 0.0 && result.modes.length() > 0
  if !energy_ok {
    all_ok = false
  }
  checks.push({
    name: "positive_energy_coverage",
    passed: energy_ok,
    measured: total_energy,
    threshold: 0.0,
    detail: if energy_ok {
      "non-zero modal energy coverage verified"
    } else {
      "total modal energy is zero or empty mode set"
    },
  })
  // 3. Continuous-time spectral & energy formula consistency
  let mut max_spec_drift = 0.0
  let mut spec_ok = dims_ok
  if dims_ok {
    for k = 0; k < result.modes.length(); k = k + 1 {
      let m = result.modes[k]
      let omega_ref = if m.eigenvalue.abs() > 1.0e-15 {
        match m.eigenvalue.ln() {
          Ok(l) => l.scale(1.0 / dataset.dt_seconds)
          Err(_e) => {
            spec_ok = false
            Complex::zero()
          }
        }
      } else {
        Complex::zero()
      }
      let freq_ref = omega_ref.im / (2.0 * @math.PI)
      let growth_ref = omega_ref.re
      let mut nsq = 0.0
      for i = 0; i < m.mode_vector.length(); i = i + 1 {
        nsq = nsq + m.mode_vector[i].abs_sq()
      }
      let energy_ref = m.amplitude.abs_sq() * nsq
      let d1 = m.omega.sub(omega_ref).abs()
      let d2 = (m.frequency_hz - freq_ref).abs()
      let d3 = (m.growth_rate - growth_ref).abs()
      let d4 = (m.energy - energy_ref).abs() / (1.0 + energy_ref)
      let d_max = d1.max(d2).max(d3).max(d4)
      if d_max > max_spec_drift {
        max_spec_drift = d_max
      }
    }
    if max_spec_drift > config.consistency_tol {
      spec_ok = false
    }
  }
  if !spec_ok {
    all_ok = false
  }
  checks.push({
    name: "continuous_spectral_consistency",
    passed: spec_ok,
    measured: max_spec_drift,
    threshold: config.consistency_tol,
    detail: if spec_ok {
      "omega = ln(lambda)/dt, frequency_hz, growth_rate, and modal energy match exact formulas"
    } else {
      "reported continuous-time spectral attributes disagree with discrete eigenvalues"
    },
  })
  // 4. Independent Koopman operator & eigenpair residual verification
  let mut max_eig_res = 1.0e9
  let mut eig_ok = false
  let mut atilde_drift = 1.0e9
  if dims_ok {
    match rebuild_dmd_operators(dataset, result, tlsq_rank_override) {
      Ok((a_exact, a_proj, atilde_ref)) => {
        // Strictly check reduced operator Atilde consistency across ALL variants (zero exemptions)
        let (ad, _am) = match
          relative_frobenius_error(atilde_ref, result.atilde) {
          Ok(p) => p
          Err(_e) => (1.0e9, 1.0e9)
        }
        atilde_drift = ad
        let is_fb = result.variant == "fb_dmd" ||
          result.variant == "hankel_fb_dmd"
        let mut worst = 0.0
        for k = 0; k < result.modes.length(); k = k + 1 {
          let m = result.modes[k]
          let res_k = if is_fb {
            real_op_eigen_residual(a_proj, m.eigenvalue, m.mode_vector)
          } else {
            let re = real_op_eigen_residual(
              a_exact,
              m.eigenvalue,
              m.mode_vector,
            )
            let rp = real_op_eigen_residual(a_proj, m.eigenvalue, m.mode_vector)
            if re < rp {
              re
            } else {
              rp
            }
          }
          if res_k > worst {
            worst = res_k
          }
        }
        max_eig_res = worst
        let atilde_ok = atilde_drift <= config.max_eigen_residual
        eig_ok = max_eig_res <= config.max_eigen_residual && atilde_ok
      }
      Err(_e) => {
        max_eig_res = 1.0e9
        eig_ok = false
      }
    }
  }
  if !eig_ok {
    all_ok = false
  }
  checks.push({
    name: "koopman_eigenpair_residual",
    passed: eig_ok,
    measured: max_eig_res,
    threshold: config.max_eigen_residual,
    detail: if eig_ok {
      "independent Koopman operator eigenpair residual verified"
    } else {
      "eigenpair residual or reduced operator drift exceeded threshold (atilde_drift=" +
      atilde_drift.to_string() +
      ")"
    },
  })
  // 5. Independent snapshot reconstruction & reported RRMSE parity
  let mut recomp_rrmse = 1.0e9
  let mut rrmse_drift = 1.0e9
  let mut recon_ok = false
  if dims_ok {
    let synth_res = if result.delay_embeddings > 1 {
      let h_cols = dataset.states.cols - result.delay_embeddings + 1
      match synthesize_dmd_trajectory(result.modes, expected_vec_len, h_cols) {
        Ok(h_rec) =>
          deembed_hankel_matrix(
            h_rec,
            dataset.states.rows,
            result.delay_embeddings,
          )
        Err(e) => Err(e)
      }
    } else {
      synthesize_dmd_trajectory(
        result.modes,
        dataset.states.rows,
        dataset.states.cols,
      )
    }
    match synth_res {
      Ok(recomp_mat) =>
        match relative_frobenius_error(dataset.states, recomp_mat) {
          Ok((rr, _mx)) => {
            recomp_rrmse = rr
            rrmse_drift = (rr - result.rrmse).abs()
            let mat_match = match
              relative_frobenius_error(recomp_mat, result.reconstructed) {
              Ok((md, _mx2)) => md <= config.consistency_tol
              Err(_e) => false
            }
            recon_ok = rr <= config.max_rrmse &&
              rrmse_drift <= config.consistency_tol &&
              mat_match
          }
          Err(_e) => recon_ok = false
        }
      Err(_e) => recon_ok = false
    }
  }
  if !recon_ok {
    all_ok = false
  }
  checks.push({
    name: "independent_reconstruction_rrmse",
    passed: recon_ok,
    measured: recomp_rrmse,
    threshold: config.max_rrmse,
    detail: if recon_ok {
      "independent synthesis matches raw snapshots and reported RRMSE"
    } else {
      "recomputed RRMSE (" +
      recomp_rrmse.to_string() +
      ") failed threshold or disagreed with reported RRMSE (drift=" +
      rrmse_drift.to_string() +
      ")"
    },
  })
  let fp_buf = StringBuilder()
  fp_buf.write_string("dmd|")
  fp_buf.write_string(result.variant)
  fp_buf.write_string("|")
  fp_buf.write_string(result.rank.to_string())
  fp_buf.write_string("|")
  fp_buf.write_string(canonical_float(recomp_rrmse))
  for k = 0; k < result.modes.length(); k = k + 1 {
    let m = result.modes[k]
    fp_buf.write_string("|")
    fp_buf.write_string(canonical_float(m.frequency_hz))
    fp_buf.write_string(",")
    fp_buf.write_string(canonical_float(m.growth_rate))
  }
  let fp = sha256_hex(fp_buf.to_string())
  let summary = if all_ok {
    "CERTIFIED: " +
    result.variant +
    " rank=" +
    result.rank.to_string() +
    " rrmse=" +
    canonical_float(recomp_rrmse)
  } else {
    "REJECTED: " +
    result.variant +
    " failed one or more independent audit checks"
  }
  {
    certified: all_ok,
    algorithm: result.variant,
    checks,
    max_eigen_residual: max_eig_res,
    reconstruction_rrmse: recomp_rrmse,
    summary,
    sha256_fingerprint: fp,
  }
}

///|
/// Independently audit an Exact DMD, Opt-DMD, Forward-Backward DMD, Hankel-DMD,
/// Hankel-FB-DMD, or TLSQ-DMD (when `tlsq_rank == rank`) result directly against
/// raw `dataset` without trusting cached errors or spectral fields.
/// Fails closed (`certified == false`) on any tampered eigenvalue, frequency, mode,
/// amplitude, reduced operator `atilde`, or faked reconstruction error.
pub fn audit_dmd(
  dataset : SnapshotDataset,
  result : DmdResult,
  config : AuditConfig,
) -> AuditCertificate {
  audit_dmd_internal(dataset, result, config, 0)
}

///|
/// Independently audit a TLSQ-DMD result with an explicit `tlsq_rank` (including
/// when `tlsq_rank != result.rank`) directly against raw `dataset`.
pub fn audit_tlsq_dmd(
  dataset : SnapshotDataset,
  result : DmdResult,
  tlsq_rank : Int32,
  config : AuditConfig,
) -> AuditCertificate {
  audit_dmd_internal(dataset, result, config, tlsq_rank)
}

///|
/// Independently audit a DMDc result directly against raw state snapshots and controls.
pub fn audit_dmdc(
  dataset : SnapshotDataset,
  result : DmdcResult,
  config : AuditConfig,
) -> AuditCertificate {
  let checks : Array[AuditCheck] = []
  let mut all_ok = true
  let ctrl = match dataset.controls {
    Some(c) => c
    None => {
      checks.push({
        name: "controls_present",
        passed: false,
        measured: 0.0,
        threshold: 1.0,
        detail: "raw dataset has no control channels for DMDc audit",
      })
      return {
        certified: false,
        algorithm: "dmdc",
        checks,
        max_eigen_residual: 1.0e9,
        reconstruction_rrmse: 1.0e9,
        summary: "REJECTED: missing controls",
        sha256_fingerprint: sha256_hex("dmdc|missing_controls"),
      }
    }
  }
  let n = dataset.states.rows
  let m = dataset.states.cols
  let p = ctrl.rows
  let dims_ok = result.n_states == n &&
    result.n_controls == p &&
    result.n_snapshots == m &&
    result.a_matrix.rows == n &&
    result.a_matrix.cols == n &&
    result.b_matrix.rows == n &&
    result.b_matrix.cols == p &&
    result.a_matrix.is_finite() &&
    result.b_matrix.is_finite() &&
    result.modes.length() == n
  if !dims_ok {
    all_ok = false
  }
  checks.push({
    name: "dimensions_and_finiteness",
    passed: dims_ok,
    measured: n.to_double(),
    threshold: 1.0,
    detail: if dims_ok {
      "A, B, and mode dimensions match raw state and control matrices"
    } else {
      "dimension or finiteness mismatch in DMDc matrices"
    },
  })
  // Independent one-step residual ||X2 - (A X1 + B Upsilon)||_F / ||X2||_F
  let mut one_step_rr = 1.0e9
  let mut one_step_ok = false
  let mut rollout_rr = 1.0e9
  let mut rollout_ok = false
  let mut max_eig_res = 1.0e9
  let mut eig_ok = false
  if dims_ok {
    let x1_res = dataset.states.slice_cols(0, m - 1)
    let x2_res = dataset.states.slice_cols(1, m)
    let up_res = if ctrl.cols == m {
      ctrl.slice_cols(0, m - 1)
    } else {
      Ok(ctrl)
    }
    match (x1_res, x2_res, up_res) {
      (Ok(x1), Ok(x2), Ok(upsilon)) => {
        match (result.a_matrix.matmul(x1), result.b_matrix.matmul(upsilon)) {
          (Ok(ax1), Ok(bu)) =>
            match ax1.add(bu) {
              Ok(pred) =>
                match relative_frobenius_error(x2, pred) {
                  Ok((rr, _mx)) => {
                    one_step_rr = rr
                    let drift = (rr - result.one_step_rrmse).abs()
                    one_step_ok = rr <= config.max_rrmse &&
                      drift <= config.consistency_tol
                  }
                  Err(_e) => one_step_ok = false
                }
              Err(_e) => one_step_ok = false
            }
          _ => one_step_ok = false
        }
        match
          simulate_linear_control(
            result.a_matrix,
            result.b_matrix,
            dataset.states.col(0),
            upsilon,
          ) {
          Ok(roll) =>
            match relative_frobenius_error(dataset.states, roll) {
              Ok((rr, _mx)) => {
                rollout_rr = rr
                let drift = (rr - result.rollout_rrmse).abs()
                rollout_ok = rr <= config.max_rollout_rrmse &&
                  drift <= config.consistency_tol
              }
              Err(_e) => rollout_ok = false
            }
          Err(_e) => rollout_ok = false
        }
      }
      _ => {
        one_step_ok = false
        rollout_ok = false
      }
    }
    let mut worst = 0.0
    for k = 0; k < result.modes.length(); k = k + 1 {
      let mode = result.modes[k]
      let r_k = real_op_eigen_residual(
        result.a_matrix,
        mode.eigenvalue,
        mode.mode_vector,
      )
      if r_k > worst {
        worst = r_k
      }
    }
    max_eig_res = worst
    eig_ok = max_eig_res <= config.max_eigen_residual
  }
  if !one_step_ok || !rollout_ok || !eig_ok {
    all_ok = false
  }
  checks.push({
    name: "dmdc_one_step_residual",
    passed: one_step_ok,
    measured: one_step_rr,
    threshold: config.max_rrmse,
    detail: if one_step_ok {
      "independent one-step residual A X + B Upsilon matches reported error"
    } else {
      "one-step residual failed threshold or disagreed with reported value"
    },
  })
  checks.push({
    name: "dmdc_closed_loop_rollout",
    passed: rollout_ok,
    measured: rollout_rr,
    threshold: config.max_rollout_rrmse,
    detail: if rollout_ok {
      "independent closed-loop forced rollout verified"
    } else {
      "closed-loop rollout failed threshold or disagreed with reported value"
    },
  })
  checks.push({
    name: "autonomous_eigenpair_residual",
    passed: eig_ok,
    measured: max_eig_res,
    threshold: config.max_eigen_residual,
    detail: if eig_ok {
      "autonomous matrix A eigenpair residuals verified"
    } else {
      "autonomous matrix A eigenpair residual exceeded threshold"
    },
  })
  let fp_buf = StringBuilder()
  fp_buf.write_string("dmdc|")
  fp_buf.write_string(canonical_float(one_step_rr))
  fp_buf.write_string("|")
  fp_buf.write_string(canonical_float(rollout_rr))
  for i = 0; i < result.a_matrix.data.length(); i = i + 1 {
    fp_buf.write_string("|")
    fp_buf.write_string(canonical_float(result.a_matrix.data[i]))
  }
  for i = 0; i < result.b_matrix.data.length(); i = i + 1 {
    fp_buf.write_string("|")
    fp_buf.write_string(canonical_float(result.b_matrix.data[i]))
  }
  let fp = sha256_hex(fp_buf.to_string())
  let summary = if all_ok {
    "CERTIFIED: dmdc one_step_rrmse=" +
    canonical_float(one_step_rr) +
    " rollout_rrmse=" +
    canonical_float(rollout_rr)
  } else {
    "REJECTED: dmdc failed one or more independent audit checks"
  }
  {
    certified: all_ok,
    algorithm: "dmdc",
    checks,
    max_eigen_residual: max_eig_res,
    reconstruction_rrmse: rollout_rr,
    summary,
    sha256_fingerprint: fp,
  }
}

///|
/// Independently audit a SINDy result directly against raw `dataset` and `sindy_config`,
/// recomputing derivatives, feature library, derivative residual, sparsity counts, and RK4 rollout.
pub fn audit_sindy(
  dataset : SnapshotDataset,
  result : SindyResult,
  sindy_config : SindyConfig,
  audit_config : AuditConfig,
) -> AuditCertificate {
  let checks : Array[AuditCheck] = []
  let mut all_ok = true
  let n = dataset.states.rows
  let m = dataset.states.cols
  let specs_res = build_feature_specs(
    n,
    sindy_config.poly_degree,
    sindy_config.include_bias,
    sindy_config.fourier_n_freq,
  )
  let xdot_res = differentiate_trajectory(
    dataset.states,
    dataset.dt_seconds,
    sindy_config.diff_method,
  )
  match (specs_res, xdot_res) {
    (Ok(specs), Ok(xdot_ref)) => {
      let l = specs.length()
      let dims_ok = result.coefficients.rows == l &&
        result.coefficients.cols == n &&
        result.coefficients.is_finite() &&
        result.equations.length() == n
      if !dims_ok {
        all_ok = false
      }
      checks.push({
        name: "library_and_dimensions",
        passed: dims_ok,
        measured: l.to_double(),
        threshold: 1.0,
        detail: if dims_ok {
          "coefficient matrix matches feature library and state dimensions"
        } else {
          "coefficient matrix dimensions or finiteness mismatch"
        },
      })
      // Verify sparsity accounting & equation consistency
      let mut nz_count = 0
      let mut eq_match = dims_ok
      if dims_ok {
        for j = 0; j < n; j = j + 1 {
          let eq = result.equations[j]
          if eq.all_coefficients.length() != l {
            eq_match = false
          } else {
            for i = 0; i < l; i = i + 1 {
              let c = result.coefficients.get(i, j)
              if (c - eq.all_coefficients[i]).abs() >
                audit_config.consistency_tol {
                eq_match = false
              }
              if c.abs() > 1.0e-12 {
                nz_count = nz_count + 1
              }
            }
          }
        }
        if nz_count != result.nonzero_terms || nz_count == 0 {
          eq_match = false
        }
      }
      if !eq_match {
        all_ok = false
      }
      checks.push({
        name: "sparsity_and_equation_parity",
        passed: eq_match,
        measured: nz_count.to_double(),
        threshold: 1.0,
        detail: if eq_match {
          "non-zero active term count and symbolic equations match coefficient matrix"
        } else {
          "equation terms or non-zero count disagrees with coefficient matrix"
        },
      })
      // Independent derivative residual ||dX/dt - Theta(X) * Xi||_F / ||dX/dt||_F
      let mut deriv_rr = 1.0e9
      let mut deriv_ok = false
      let mut roll_rr = 1.0e9
      let mut roll_ok = false
      if dims_ok {
        let theta = build_feature_library(dataset.states, specs)
        match theta.matmul(result.coefficients) {
          Ok(pred_t) => {
            let pred = pred_t.transpose()
            match relative_frobenius_error(xdot_ref, pred) {
              Ok((rr, _mx)) => {
                deriv_rr = rr
                let drift = (rr - result.derivative_rrmse).abs()
                deriv_ok = rr <= audit_config.max_rrmse &&
                  drift <= audit_config.consistency_tol
              }
              Err(_e) => deriv_ok = false
            }
          }
          Err(_e) => deriv_ok = false
        }
        match
          simulate_sindy_ode(
            specs,
            result.coefficients,
            dataset.states.col(0),
            dataset.dt_seconds,
            m,
          ) {
          Ok(traj) =>
            match relative_frobenius_error(dataset.states, traj) {
              Ok((rr, _mx)) => {
                roll_rr = rr
                let drift = (rr - result.rollout_rrmse).abs()
                roll_ok = rr <= audit_config.max_rollout_rrmse &&
                  drift <= audit_config.consistency_tol
              }
              Err(_e) => roll_ok = false
            }
          Err(_e) => roll_ok = false
        }
      }
      if !deriv_ok || !roll_ok {
        all_ok = false
      }
      checks.push({
        name: "independent_derivative_rrmse",
        passed: deriv_ok,
        measured: deriv_rr,
        threshold: audit_config.max_rrmse,
        detail: if deriv_ok {
          "independent Theta(X)*Xi derivative residual verified"
        } else {
          "derivative residual failed threshold or disagreed with reported error"
        },
      })
      checks.push({
        name: "independent_rk4_rollout",
        passed: roll_ok,
        measured: roll_rr,
        threshold: audit_config.max_rollout_rrmse,
        detail: if roll_ok {
          "independent RK4 trajectory rollout from x0 verified"
        } else {
          "RK4 trajectory rollout failed threshold or disagreed with reported error"
        },
      })
      let fp_buf = StringBuilder()
      fp_buf.write_string("sindy|")
      fp_buf.write_string(result.optimizer)
      fp_buf.write_string("|")
      fp_buf.write_string(nz_count.to_string())
      fp_buf.write_string("|")
      fp_buf.write_string(canonical_float(deriv_rr))
      for i = 0; i < result.coefficients.data.length(); i = i + 1 {
        fp_buf.write_string("|")
        fp_buf.write_string(canonical_float(result.coefficients.data[i]))
      }
      let fp = sha256_hex(fp_buf.to_string())
      let summary = if all_ok {
        "CERTIFIED: sindy(" +
        result.optimizer +
        ") active_terms=" +
        nz_count.to_string() +
        " deriv_rrmse=" +
        canonical_float(deriv_rr)
      } else {
        "REJECTED: sindy failed one or more independent audit checks"
      }
      {
        certified: all_ok,
        algorithm: "sindy_" + result.optimizer,
        checks,
        max_eigen_residual: deriv_rr,
        reconstruction_rrmse: roll_rr,
        summary,
        sha256_fingerprint: fp,
      }
    }
    _ => {
      checks.push({
        name: "sindy_setup",
        passed: false,
        measured: 1.0e9,
        threshold: 0.0,
        detail: "failed to rebuild SINDy library or numerical derivatives",
      })
      {
        certified: false,
        algorithm: "sindy",
        checks,
        max_eigen_residual: 1.0e9,
        reconstruction_rrmse: 1.0e9,
        summary: "REJECTED: SINDy audit setup failed",
        sha256_fingerprint: sha256_hex("sindy|setup_failed"),
      }
    }
  }
}

///|
/// Independently audit a SINDy with Control (SINDYc) result directly against raw
/// state snapshots, control channels, and `sindy_config`, recomputing derivatives,
/// augmented library Theta(X, U), sparsity counts, derivative residual, and forced RK4 rollout.
pub fn audit_sindy_control(
  dataset : SnapshotDataset,
  result : SindyResult,
  sindy_config : SindyConfig,
  audit_config : AuditConfig,
) -> AuditCertificate {
  let checks : Array[AuditCheck] = []
  let mut all_ok = true
  let ctrl = match dataset.controls {
    Some(c) => c
    None => {
      checks.push({
        name: "controls_present",
        passed: false,
        measured: 0.0,
        threshold: 1.0,
        detail: "raw dataset has no control channels for SINDYc audit",
      })
      return {
        certified: false,
        algorithm: "sindyc",
        checks,
        max_eigen_residual: 1.0e9,
        reconstruction_rrmse: 1.0e9,
        summary: "REJECTED: missing controls for SINDYc",
        sha256_fingerprint: sha256_hex("sindyc|missing_controls"),
      }
    }
  }
  let n = dataset.states.rows
  let p = ctrl.rows
  let specs_res = build_feature_specs(
    n + p,
    sindy_config.poly_degree,
    sindy_config.include_bias,
    sindy_config.fourier_n_freq,
  )
  let xdot_res = differentiate_trajectory(
    dataset.states,
    dataset.dt_seconds,
    sindy_config.diff_method,
  )
  let z_res = stack_state_controls(dataset.states, ctrl)
  match (specs_res, xdot_res, z_res) {
    (Ok(specs), Ok(xdot_ref), Ok(z_mat)) => {
      let l = specs.length()
      let dims_ok = result.coefficients.rows == l &&
        result.coefficients.cols == n &&
        result.coefficients.is_finite() &&
        result.equations.length() == n
      if !dims_ok {
        all_ok = false
      }
      checks.push({
        name: "library_and_dimensions",
        passed: dims_ok,
        measured: l.to_double(),
        threshold: 1.0,
        detail: if dims_ok {
          "SINDYc coefficient matrix matches augmented (state+control) library"
        } else {
          "SINDYc coefficient matrix dimensions or finiteness mismatch"
        },
      })
      let mut nz_count = 0
      let mut eq_match = dims_ok
      if dims_ok {
        for j = 0; j < n; j = j + 1 {
          let eq = result.equations[j]
          if eq.all_coefficients.length() != l {
            eq_match = false
          } else {
            for i = 0; i < l; i = i + 1 {
              let c = result.coefficients.get(i, j)
              if (c - eq.all_coefficients[i]).abs() >
                audit_config.consistency_tol {
                eq_match = false
              }
              if c.abs() > 1.0e-12 {
                nz_count = nz_count + 1
              }
            }
          }
        }
        if nz_count != result.nonzero_terms || nz_count == 0 {
          eq_match = false
        }
      }
      if !eq_match {
        all_ok = false
      }
      checks.push({
        name: "sparsity_and_equation_parity",
        passed: eq_match,
        measured: nz_count.to_double(),
        threshold: 1.0,
        detail: if eq_match {
          "active term count and symbolic actuated equations match coefficient matrix"
        } else {
          "equation terms or non-zero count disagrees with coefficient matrix"
        },
      })
      let mut deriv_rr = 1.0e9
      let mut deriv_ok = false
      let mut roll_rr = 1.0e9
      let mut roll_ok = false
      if dims_ok {
        let theta = build_feature_library(z_mat, specs)
        match theta.matmul(result.coefficients) {
          Ok(pred_t) => {
            let pred = pred_t.transpose()
            match relative_frobenius_error(xdot_ref, pred) {
              Ok((rr, _mx)) => {
                deriv_rr = rr
                let drift = (rr - result.derivative_rrmse).abs()
                deriv_ok = rr <= audit_config.max_rrmse &&
                  drift <= audit_config.consistency_tol
              }
              Err(_e) => deriv_ok = false
            }
          }
          Err(_e) => deriv_ok = false
        }
        match
          simulate_sindy_control_ode(
            specs,
            result.coefficients,
            dataset.states.col(0),
            ctrl,
            dataset.dt_seconds,
          ) {
          Ok(traj) =>
            match relative_frobenius_error(dataset.states, traj) {
              Ok((rr, _mx)) => {
                roll_rr = rr
                let drift = (rr - result.rollout_rrmse).abs()
                roll_ok = rr <= audit_config.max_rollout_rrmse &&
                  drift <= audit_config.consistency_tol
              }
              Err(_e) => roll_ok = false
            }
          Err(_e) => roll_ok = false
        }
      }
      if !deriv_ok || !roll_ok {
        all_ok = false
      }
      checks.push({
        name: "independent_derivative_rrmse",
        passed: deriv_ok,
        measured: deriv_rr,
        threshold: audit_config.max_rrmse,
        detail: if deriv_ok {
          "independent Theta(X,U)*Xi derivative residual verified"
        } else {
          "SINDYc derivative residual failed threshold or disagreed with reported error"
        },
      })
      checks.push({
        name: "independent_forced_rk4_rollout",
        passed: roll_ok,
        measured: roll_rr,
        threshold: audit_config.max_rollout_rrmse,
        detail: if roll_ok {
          "independent forced RK4 trajectory rollout from x0 verified"
        } else {
          "SINDYc forced RK4 rollout failed threshold or disagreed with reported error"
        },
      })
      let fp_buf = StringBuilder()
      fp_buf.write_string("sindyc|")
      fp_buf.write_string(result.optimizer)
      fp_buf.write_string("|")
      fp_buf.write_string(nz_count.to_string())
      fp_buf.write_string("|")
      fp_buf.write_string(canonical_float(deriv_rr))
      for i = 0; i < result.coefficients.data.length(); i = i + 1 {
        fp_buf.write_string("|")
        fp_buf.write_string(canonical_float(result.coefficients.data[i]))
      }
      let fp = sha256_hex(fp_buf.to_string())
      let summary = if all_ok {
        "CERTIFIED: " +
        result.optimizer +
        " active_terms=" +
        nz_count.to_string() +
        " deriv_rrmse=" +
        canonical_float(deriv_rr)
      } else {
        "REJECTED: SINDYc failed one or more independent audit checks"
      }
      {
        certified: all_ok,
        algorithm: result.optimizer,
        checks,
        max_eigen_residual: deriv_rr,
        reconstruction_rrmse: roll_rr,
        summary,
        sha256_fingerprint: fp,
      }
    }
    _ => {
      checks.push({
        name: "sindyc_setup",
        passed: false,
        measured: 1.0e9,
        threshold: 0.0,
        detail: "failed to rebuild SINDYc library or derivatives",
      })
      {
        certified: false,
        algorithm: "sindyc",
        checks,
        max_eigen_residual: 1.0e9,
        reconstruction_rrmse: 1.0e9,
        summary: "REJECTED: SINDYc audit setup failed",
        sha256_fingerprint: sha256_hex("sindyc|setup_failed"),
      }
    }
  }
}

///|
/// Independently audit a non-sequential paired-snapshot Exact DMD result (`fit_dmd_pairs`)
/// directly against raw `(x_snapshots, y_snapshots)` without trusting cached errors or modes.
pub fn audit_dmd_pairs(
  x_snapshots : DenseMatrix,
  y_snapshots : DenseMatrix,
  dt_seconds : Double,
  result : DmdResult,
  config : AuditConfig,
) -> AuditCertificate {
  let checks : Array[AuditCheck] = []
  let mut all_ok = true
  let n = x_snapshots.rows
  let k_pairs = x_snapshots.cols
  let r = result.rank
  let dims_ok = r > 0 &&
    n > 0 &&
    k_pairs >= 2 &&
    y_snapshots.rows == n &&
    y_snapshots.cols == k_pairs &&
    result.n_states == n &&
    result.modes.length() == r &&
    result.atilde.rows == r &&
    result.atilde.cols == r &&
    result.atilde.is_finite() &&
    (result.dt_seconds - dt_seconds).abs() <= 1.0e-12 * dt_seconds
  if !dims_ok {
    all_ok = false
  }
  checks.push({
    name: "dimensions_and_finiteness",
    passed: dims_ok,
    measured: r.to_double(),
    threshold: 1.0,
    detail: if dims_ok {
      "paired DMD dimensions, dt_seconds, and entries are valid"
    } else {
      "paired DMD dimension or dt_seconds mismatch"
    },
  })
  let mut max_eig_res = 1.0e9
  let mut eig_ok = false
  let mut pair_rr = 1.0e9
  let mut pair_ok = false
  if dims_ok {
    match svd_economy(x_snapshots) {
      Ok(svd) =>
        if r <= svd.s.length() && svd.s[r - 1] > 1.0e-14 * svd.s[0] {
          match (svd.u.slice_cols(0, r), svd.v.slice_cols(0, r)) {
            (Ok(u_r), Ok(v_r)) =>
              match y_snapshots.matmul(v_r) {
                Ok(y_vr) => {
                  let m_mat = DenseMatrix::zeros(n, r)
                  for j = 0; j < r; j = j + 1 {
                    let inv_s = 1.0 / svd.s[j]
                    for i = 0; i < n; i = i + 1 {
                      m_mat.set(i, j, y_vr.get(i, j) * inv_s)
                    }
                  }
                  let ut = u_r.transpose()
                  match
                    (
                      ut.matmul(m_mat),
                      m_mat.matmul(ut),
                      u_r.matmul(result.atilde),
                    ) {
                    (Ok(atilde_ref), Ok(a_exact), Ok(u_at)) =>
                      match (u_at.matmul(ut), ut.matmul(x_snapshots)) {
                        (Ok(a_proj), Ok(ut_x)) => {
                          let at_drift = match
                            relative_frobenius_error(atilde_ref, result.atilde) {
                            Ok((ad, _)) => ad
                            Err(_e) => 1.0e9
                          }
                          let mut worst = 0.0
                          for k = 0; k < r; k = k + 1 {
                            let mode = result.modes[k]
                            let re = real_op_eigen_residual(
                              a_exact,
                              mode.eigenvalue,
                              mode.mode_vector,
                            )
                            let rp = real_op_eigen_residual(
                              a_proj,
                              mode.eigenvalue,
                              mode.mode_vector,
                            )
                            let rk = if re < rp { re } else { rp }
                            if rk > worst {
                              worst = rk
                            }
                          }
                          max_eig_res = worst
                          eig_ok = max_eig_res <= config.max_eigen_residual &&
                            at_drift <= config.max_eigen_residual
                          match m_mat.matmul(ut_x) {
                            Ok(y_pred) =>
                              match
                                relative_frobenius_error(y_snapshots, y_pred) {
                                Ok((rr, _)) => {
                                  pair_rr = rr
                                  let drift = (rr - result.rrmse).abs()
                                  pair_ok = rr <= config.max_rrmse &&
                                    drift <= config.consistency_tol
                                }
                                Err(_e) => pair_ok = false
                              }
                            Err(_e) => pair_ok = false
                          }
                        }
                        _ => {
                          eig_ok = false
                          pair_ok = false
                        }
                      }
                    _ => {
                      eig_ok = false
                      pair_ok = false
                    }
                  }
                }
                Err(_e) => {
                  eig_ok = false
                  pair_ok = false
                }
              }
            _ => {
              eig_ok = false
              pair_ok = false
            }
          }
        }
      Err(_e) => {
        eig_ok = false
        pair_ok = false
      }
    }
  }
  if !eig_ok || !pair_ok {
    all_ok = false
  }
  checks.push({
    name: "paired_koopman_eigenpair_residual",
    passed: eig_ok,
    measured: max_eig_res,
    threshold: config.max_eigen_residual,
    detail: if eig_ok {
      "paired snapshot Koopman operator and reduced Atilde verified"
    } else {
      "paired DMD eigenpair residual or Atilde drift exceeded threshold"
    },
  })
  checks.push({
    name: "paired_one_step_rrmse",
    passed: pair_ok,
    measured: pair_rr,
    threshold: config.max_rrmse,
    detail: if pair_ok {
      "independent one-step pair prediction ||Y - A_r X|| matches reported RRMSE"
    } else {
      "paired one-step RRMSE failed threshold or disagreed with reported value"
    },
  })
  let fp_buf = StringBuilder()
  fp_buf.write_string("paired_dmd|")
  fp_buf.write_string(r.to_string())
  fp_buf.write_string("|")
  fp_buf.write_string(canonical_float(pair_rr))
  for k = 0; k < result.modes.length(); k = k + 1 {
    let m = result.modes[k]
    fp_buf.write_string("|")
    fp_buf.write_string(canonical_float(m.frequency_hz))
    fp_buf.write_string(",")
    fp_buf.write_string(canonical_float(m.growth_rate))
  }
  let fp = sha256_hex(fp_buf.to_string())
  {
    certified: all_ok,
    algorithm: "paired_dmd",
    checks,
    max_eigen_residual: max_eig_res,
    reconstruction_rrmse: pair_rr,
    summary: if all_ok {
      "CERTIFIED: paired_dmd rank=" +
      r.to_string() +
      " pair_rrmse=" +
      canonical_float(pair_rr)
    } else {
      "REJECTED: paired_dmd failed independent audit"
    },
    sha256_fingerprint: fp,
  }
}

///|
/// Independently audit a multi-trajectory SINDy result (`fit_sindy_multi`) directly
/// against the raw trajectory ensemble without trusting cached derivatives or rollout errors.
pub fn audit_sindy_multi(
  trajectories : Array[DenseMatrix],
  dt_seconds : Double,
  result : SindyResult,
  sindy_config : SindyConfig,
  audit_config : AuditConfig,
) -> AuditCertificate {
  let checks : Array[AuditCheck] = []
  let mut all_ok = true
  if trajectories.length() == 0 {
    checks.push({
      name: "trajectories_present",
      passed: false,
      measured: 0.0,
      threshold: 1.0,
      detail: "empty trajectory array for multi-trajectory SINDy audit",
    })
    return {
      certified: false,
      algorithm: "sindy_multi",
      checks,
      max_eigen_residual: 1.0e9,
      reconstruction_rrmse: 1.0e9,
      summary: "REJECTED: empty trajectories",
      sha256_fingerprint: sha256_hex("sindy_multi|empty"),
    }
  }
  let n = trajectories[0].rows
  match
    build_feature_specs(
      n,
      sindy_config.poly_degree,
      sindy_config.include_bias,
      sindy_config.fourier_n_freq,
    ) {
    Ok(specs) => {
      let l = specs.length()
      let dims_ok = result.coefficients.rows == l &&
        result.coefficients.cols == n &&
        result.coefficients.is_finite() &&
        result.equations.length() == n
      if !dims_ok {
        all_ok = false
      }
      checks.push({
        name: "library_and_dimensions",
        passed: dims_ok,
        measured: l.to_double(),
        threshold: 1.0,
        detail: if dims_ok {
          "multi-trajectory coefficient matrix matches feature library"
        } else {
          "multi-trajectory coefficient matrix dimensions or finiteness mismatch"
        },
      })
      let mut nz_count = 0
      let mut eq_match = dims_ok
      if dims_ok {
        for j = 0; j < n; j = j + 1 {
          let eq = result.equations[j]
          if eq.all_coefficients.length() != l {
            eq_match = false
          } else {
            for i = 0; i < l; i = i + 1 {
              let c = result.coefficients.get(i, j)
              if (c - eq.all_coefficients[i]).abs() >
                audit_config.consistency_tol {
                eq_match = false
              }
              if c.abs() > 1.0e-12 {
                nz_count = nz_count + 1
              }
            }
          }
        }
        if nz_count != result.nonzero_terms || nz_count == 0 {
          eq_match = false
        }
      }
      if !eq_match {
        all_ok = false
      }
      checks.push({
        name: "sparsity_and_equation_parity",
        passed: eq_match,
        measured: nz_count.to_double(),
        threshold: 1.0,
        detail: if eq_match {
          "multi-trajectory active terms and symbolic equations match coefficients"
        } else {
          "equation terms or sparsity count mismatch"
        },
      })
      let mut deriv_rr = 1.0e9
      let mut deriv_ok = false
      let mut roll_rr = 1.0e9
      let mut roll_ok = false
      if dims_ok {
        let mut stack_ok = true
        let xdots : Array[DenseMatrix] = []
        let thetas : Array[DenseMatrix] = []
        let mut total_m = 0
        for k = 0; k < trajectories.length(); k = k + 1 {
          let tr = trajectories[k]
          if tr.rows != n || tr.cols < 3 {
            stack_ok = false
            break
          }
          match
            differentiate_trajectory(tr, dt_seconds, sindy_config.diff_method) {
            Ok(xd) => {
              xdots.push(xd)
              thetas.push(build_feature_library(tr, specs))
              total_m = total_m + tr.cols
            }
            Err(_e) => {
              stack_ok = false
              break
            }
          }
        }
        if stack_ok && total_m > 0 {
          let theta_all = DenseMatrix::zeros(total_m, l)
          let xdot_all = DenseMatrix::zeros(n, total_m)
          let mut off = 0
          for k = 0; k < xdots.length(); k = k + 1 {
            let th = thetas[k]
            let xd = xdots[k]
            let mk = xd.cols
            for t = 0; t < mk; t = t + 1 {
              for j = 0; j < l; j = j + 1 {
                theta_all.set(off + t, j, th.get(t, j))
              }
              for s = 0; s < n; s = s + 1 {
                xdot_all.set(s, off + t, xd.get(s, t))
              }
            }
            off = off + mk
          }
          match theta_all.matmul(result.coefficients) {
            Ok(pred_t) =>
              match relative_frobenius_error(xdot_all, pred_t.transpose()) {
                Ok((rr, _)) => {
                  deriv_rr = rr
                  let drift = (rr - result.derivative_rrmse).abs()
                  deriv_ok = rr <= audit_config.max_rrmse &&
                    drift <= audit_config.consistency_tol
                }
                Err(_e) => deriv_ok = false
              }
            Err(_e) => deriv_ok = false
          }
          let primary = trajectories[0]
          match
            simulate_sindy_ode(
              specs,
              result.coefficients,
              primary.col(0),
              dt_seconds,
              primary.cols,
            ) {
            Ok(traj) =>
              match relative_frobenius_error(primary, traj) {
                Ok((rr, _)) => {
                  roll_rr = rr
                  let drift = (rr - result.rollout_rrmse).abs()
                  roll_ok = rr <= audit_config.max_rollout_rrmse &&
                    drift <= audit_config.consistency_tol
                }
                Err(_e) => roll_ok = false
              }
            Err(_e) => roll_ok = false
          }
        }
      }
      if !deriv_ok || !roll_ok {
        all_ok = false
      }
      checks.push({
        name: "independent_multi_derivative_rrmse",
        passed: deriv_ok,
        measured: deriv_rr,
        threshold: audit_config.max_rrmse,
        detail: if deriv_ok {
          "independent stacked multi-trajectory derivative residual verified"
        } else {
          "multi-trajectory derivative residual failed threshold or disagreed"
        },
      })
      checks.push({
        name: "independent_primary_rk4_rollout",
        passed: roll_ok,
        measured: roll_rr,
        threshold: audit_config.max_rollout_rrmse,
        detail: if roll_ok {
          "independent primary trajectory RK4 rollout verified"
        } else {
          "primary trajectory RK4 rollout failed threshold or disagreed"
        },
      })
      let fp_buf = StringBuilder()
      fp_buf.write_string("sindy_multi|")
      fp_buf.write_string(result.optimizer)
      fp_buf.write_string("|")
      fp_buf.write_string(nz_count.to_string())
      fp_buf.write_string("|")
      fp_buf.write_string(canonical_float(deriv_rr))
      for i = 0; i < result.coefficients.data.length(); i = i + 1 {
        fp_buf.write_string("|")
        fp_buf.write_string(canonical_float(result.coefficients.data[i]))
      }
      let fp = sha256_hex(fp_buf.to_string())
      {
        certified: all_ok,
        algorithm: "sindy_multi_" + result.optimizer,
        checks,
        max_eigen_residual: deriv_rr,
        reconstruction_rrmse: roll_rr,
        summary: if all_ok {
          "CERTIFIED: sindy_multi(" +
          result.optimizer +
          ") active_terms=" +
          nz_count.to_string() +
          " deriv_rrmse=" +
          canonical_float(deriv_rr)
        } else {
          "REJECTED: sindy_multi failed independent audit"
        },
        sha256_fingerprint: fp,
      }
    }
    Err(_e) => {
      checks.push({
        name: "sindy_multi_setup",
        passed: false,
        measured: 1.0e9,
        threshold: 0.0,
        detail: "failed to rebuild multi-trajectory SINDy feature library",
      })
      {
        certified: false,
        algorithm: "sindy_multi",
        checks,
        max_eigen_residual: 1.0e9,
        reconstruction_rrmse: 1.0e9,
        summary: "REJECTED: sindy_multi setup failed",
        sha256_fingerprint: sha256_hex("sindy_multi|setup_failed"),
      }
    }
  }
}

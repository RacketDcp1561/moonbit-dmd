///|
/// Classify discrete-time eigenvalue stability against the unit circle.
pub fn classify_stability(eigenvalue : Complex, tol : Double) -> StabilityClass {
  let mag = eigenvalue.abs()
  if mag < 1.0 - tol {
    Stable
  } else if mag > 1.0 + tol {
    Unstable
  } else {
    Marginal
  }
}

///|
/// Convert raw eigenvalues, mode matrix Phi, and amplitudes b into sorted DmdMode array.
fn build_sorted_modes(
  eigvals : Array[Complex],
  phi : ComplexMatrix,
  amplitudes : Array[Complex],
  dt_seconds : Double,
  stability_tol : Double,
) -> Result[Array[DmdMode], DmdError] {
  let r = eigvals.length()
  let n = phi.rows
  let raw_modes : Array[DmdMode] = []
  for k = 0; k < r; k = k + 1 {
    let lam = eigvals[k]
    let omega = if lam.abs() > 1.0e-15 {
      match lam.ln() {
        Ok(l) => l.scale(1.0 / dt_seconds)
        Err(e) => return Err(e)
      }
    } else {
      Complex::zero()
    }
    let freq_hz = omega.im / (2.0 * @math.PI)
    let growth_rate = omega.re
    let omega_abs = omega.abs()
    let damping_ratio = if omega_abs > 1.0e-14 {
      -omega.re / omega_abs
    } else {
      0.0
    }
    let period_seconds = if freq_hz.abs() > 1.0e-12 {
      1.0 / freq_hz.abs()
    } else {
      0.0
    }
    let vec = phi.col(k)
    let mut vec_norm_sq = 0.0
    for i = 0; i < n; i = i + 1 {
      vec_norm_sq = vec_norm_sq + vec[i].abs_sq()
    }
    let amp = amplitudes[k]
    let energy = amp.abs_sq() * vec_norm_sq
    raw_modes.push({
      index: k,
      eigenvalue: lam,
      omega,
      frequency_hz: freq_hz,
      growth_rate,
      damping_ratio,
      period_seconds,
      amplitude: amp,
      energy,
      stability: classify_stability(lam, stability_tol),
      mode_vector: vec,
    })
  }
  // Sort deterministically: descending energy, tie-breaking by descending frequency_hz then Re(lambda)
  let order = Array::make(r, 0)
  for i = 0; i < r; i = i + 1 {
    order[i] = i
  }
  for i = 1; i < r; i = i + 1 {
    let key = order[i]
    let mk = raw_modes[key]
    let mut j = i - 1
    while j >= 0 {
      let mj = raw_modes[order[j]]
      let diff_e = mj.energy - mk.energy
      let should_swap = if diff_e.abs() >
        1.0e-12 * (1.0 + mj.energy + mk.energy) {
        mj.energy < mk.energy
      } else if (mj.frequency_hz - mk.frequency_hz).abs() > 1.0e-12 {
        mj.frequency_hz < mk.frequency_hz
      } else {
        mj.eigenvalue.re < mk.eigenvalue.re
      }
      if should_swap {
        order[j + 1] = order[j]
        j = j - 1
      } else {
        break
      }
    }
    order[j + 1] = key
  }
  let sorted : Array[DmdMode] = []
  for idx = 0; idx < r; idx = idx + 1 {
    let m = raw_modes[order[idx]]
    sorted.push({
      index: idx,
      eigenvalue: m.eigenvalue,
      omega: m.omega,
      frequency_hz: m.frequency_hz,
      growth_rate: m.growth_rate,
      damping_ratio: m.damping_ratio,
      period_seconds: m.period_seconds,
      amplitude: m.amplitude,
      energy: m.energy,
      stability: m.stability,
      mode_vector: m.mode_vector,
    })
  }
  Ok(sorted)
}

///|
/// Reconstruct or forecast physical snapshots using discrete eigenvalue powers:
/// x_hat[k] = Re(sum_j phi_j[0..n_states-1] * b_j * lambda_j^k).
pub fn synthesize_dmd_trajectory(
  modes : Array[DmdMode],
  n_states : Int32,
  n_steps : Int32,
) -> Result[DenseMatrix, DmdError] {
  if n_states <= 0 || n_steps <= 0 {
    return Err(InvalidInput("n_states and n_steps must be positive"))
  }
  let r = modes.length()
  let out = DenseMatrix::zeros(n_states, n_steps)
  if r == 0 {
    return Ok(out)
  }
  // Precompute powers lambda_j^t incrementally for each mode
  let cur_pow = Array::make(r, Complex::one())
  for t = 0; t < n_steps; t = t + 1 {
    for j = 0; j < r; j = j + 1 {
      let m = modes[j]
      if m.mode_vector.length() < n_states {
        return Err(DimensionMismatch("mode vector shorter than n_states"))
      }
      let coeff = m.amplitude.mul(cur_pow[j])
      if !coeff.is_finite() {
        return Err(
          NumericalOverflow(
            "unstable mode overflowed during DMD synthesis at step " +
            t.to_string(),
          ),
        )
      }
      for s = 0; s < n_states; s = s + 1 {
        let contrib = m.mode_vector[s].mul(coeff).re
        out.set(s, t, out.get(s, t) + contrib)
      }
      cur_pow[j] = cur_pow[j].mul(m.eigenvalue)
    }
  }
  Ok(out)
}

///|
/// Fit Exact DMD (Tu et al., 2014) to a raw snapshot matrix (n_states x n_snapshots).
pub fn fit_dmd_matrix(
  snapshots : DenseMatrix,
  dt_seconds : Double,
  config : DmdConfig,
) -> Result[DmdResult, DmdError] {
  if dt_seconds <= 0.0 || !dt_seconds.is_finite() {
    return Err(InvalidInput("dt_seconds must be positive and finite"))
  }
  if snapshots.rows <= 0 || snapshots.cols < 3 {
    return Err(
      InvalidInput("Exact DMD requires at least 1 state and 3 snapshots"),
    )
  }
  if !snapshots.is_finite() {
    return Err(NumericalOverflow("snapshots contain non-finite entries"))
  }
  let n = snapshots.rows
  let m = snapshots.cols
  let x1 = match snapshots.slice_cols(0, m - 1) {
    Ok(mat) => mat
    Err(e) => return Err(e)
  }
  let x2 = match snapshots.slice_cols(1, m) {
    Ok(mat) => mat
    Err(e) => return Err(e)
  }
  let svd = match svd_economy(x1) {
    Ok(s) => s
    Err(e) => return Err(e)
  }
  let rank = match select_svd_rank(svd.s, x1.rows, x1.cols, config.svd_rank) {
    Ok(r) => r
    Err(e) => return Err(e)
  }
  let u_r = match svd.u.slice_cols(0, rank) {
    Ok(mat) => mat
    Err(e) => return Err(e)
  }
  let v_r = match svd.v.slice_cols(0, rank) {
    Ok(mat) => mat
    Err(e) => return Err(e)
  }
  // Compute M = X2 * V_r * Sigma_r^{-1} (n x rank)
  let x2_vr = match x2.matmul(v_r) {
    Ok(mat) => mat
    Err(e) => return Err(e)
  }
  let m_mat = DenseMatrix::zeros(n, rank)
  for j = 0; j < rank; j = j + 1 {
    let inv_s = 1.0 / svd.s[j]
    for i = 0; i < n; i = i + 1 {
      m_mat.set(i, j, x2_vr.get(i, j) * inv_s)
    }
  }
  // Reduced Koopman operator Atilde = U_r^T * M (rank x rank)
  let atilde = match u_r.transpose().matmul(m_mat) {
    Ok(mat) => mat
    Err(e) => return Err(e)
  }
  let eig = match eig_real(atilde) {
    Ok(e) => e
    Err(e) => return Err(e)
  }
  // Exact modes Phi = X2 * V_r * Sigma_r^{-1} * W, or projected modes U_r * W
  let phi_proj = match ComplexMatrix::matmul_real_left(u_r, eig.vectors) {
    Ok(mat) => mat
    Err(e) => return Err(e)
  }
  let phi = if config.exact_modes {
    let phi_ex = match ComplexMatrix::matmul_real_left(m_mat, eig.vectors) {
      Ok(mat) => mat
      Err(e) => return Err(e)
    }
    // Guard against zero-eigenvalue exact mode collapse: fallback column to projected mode
    for k = 0; k < rank; k = k + 1 {
      let mut nsq = 0.0
      for i = 0; i < n; i = i + 1 {
        nsq = nsq + phi_ex.get(i, k).abs_sq()
      }
      if nsq <= 1.0e-26 {
        for i = 0; i < n; i = i + 1 {
          phi_ex.set(i, k, phi_proj.get(i, k))
        }
      }
    }
    phi_ex
  } else {
    phi_proj
  }
  // Initial amplitudes b = Phi^+ * x0
  let x0_complex = Array::make(n, Complex::zero())
  for i = 0; i < n; i = i + 1 {
    x0_complex[i] = Complex::from_real(snapshots.get(i, 0))
  }
  let amplitudes = match solve_complex_lstsq(phi, x0_complex) {
    Ok(b) => b
    Err(e) => return Err(e)
  }
  let modes = match
    build_sorted_modes(
      eig.values,
      phi,
      amplitudes,
      dt_seconds,
      config.stability_tol,
    ) {
    Ok(ms) => ms
    Err(e) => return Err(e)
  }
  let reconstructed = match synthesize_dmd_trajectory(modes, n, m) {
    Ok(rec) => rec
    Err(e) => return Err(e)
  }
  let (rrmse, max_abs_error) = match
    relative_frobenius_error(snapshots, reconstructed) {
    Ok(pair) => pair
    Err(e) => return Err(e)
  }
  Ok({
    variant: "exact_dmd",
    n_states: n,
    n_snapshots: m,
    rank,
    dt_seconds,
    delay_embeddings: 1,
    singular_values: svd.s,
    atilde,
    modes,
    reconstructed,
    rrmse,
    max_abs_error,
  })
}

///|
/// Fit Exact DMD to a parsed SnapshotDataset.
pub fn fit_dmd(
  dataset : SnapshotDataset,
  config : DmdConfig,
) -> Result[DmdResult, DmdError] {
  fit_dmd_matrix(dataset.states, dataset.dt_seconds, config)
}

///|
/// Fit Forward-Backward DMD (Dawson et al., 2016) to cancel sensor-noise eigenvalue bias.
/// Computes Atilde_fb = (Atilde_f * Atilde_b^{-1})^{1/2} in the POD subspace U_r.
pub fn fit_fb_dmd_matrix(
  snapshots : DenseMatrix,
  dt_seconds : Double,
  config : DmdConfig,
) -> Result[DmdResult, DmdError] {
  if dt_seconds <= 0.0 || !dt_seconds.is_finite() {
    return Err(InvalidInput("dt_seconds must be positive and finite"))
  }
  if snapshots.rows <= 0 || snapshots.cols < 3 {
    return Err(InvalidInput("FB-DMD requires at least 1 state and 3 snapshots"))
  }
  if !snapshots.is_finite() {
    return Err(NumericalOverflow("snapshots contain non-finite entries"))
  }
  let n = snapshots.rows
  let m = snapshots.cols
  let x1 = match snapshots.slice_cols(0, m - 1) {
    Ok(mat) => mat
    Err(e) => return Err(e)
  }
  let x2 = match snapshots.slice_cols(1, m) {
    Ok(mat) => mat
    Err(e) => return Err(e)
  }
  let svd_f = match svd_economy(x1) {
    Ok(s) => s
    Err(e) => return Err(e)
  }
  let rank = match select_svd_rank(svd_f.s, x1.rows, x1.cols, config.svd_rank) {
    Ok(r) => r
    Err(e) => return Err(e)
  }
  let u_r = match svd_f.u.slice_cols(0, rank) {
    Ok(mat) => mat
    Err(e) => return Err(e)
  }
  let v_r = match svd_f.v.slice_cols(0, rank) {
    Ok(mat) => mat
    Err(e) => return Err(e)
  }
  // Forward reduced operator in POD subspace U_r: Atilde_f = U_r^T X2 V_r Sigma_r^{-1}
  let ut = u_r.transpose()
  let y_r = match ut.matmul(x2) {
    Ok(mat) => mat
    Err(e) => return Err(e)
  }
  let x_r = match ut.matmul(x1) {
    Ok(mat) => mat
    Err(e) => return Err(e)
  }
  let yr_vr = match y_r.matmul(v_r) {
    Ok(mat) => mat
    Err(e) => return Err(e)
  }
  let atilde_f = DenseMatrix::zeros(rank, rank)
  for j = 0; j < rank; j = j + 1 {
    let inv_s = 1.0 / svd_f.s[j]
    for i = 0; i < rank; i = i + 1 {
      atilde_f.set(i, j, yr_vr.get(i, j) * inv_s)
    }
  }
  // Backward reduced operator in same POD subspace: Atilde_b = X_r * Y_r^+
  let svd_y = match svd_economy(y_r) {
    Ok(s) => s
    Err(e) => return Err(e)
  }
  if svd_y.s.length() < rank || svd_y.s[rank - 1] <= 1.0e-13 * svd_y.s[0] {
    return Err(
      SingularMatrix(
        "shifted subspace Y_r is rank-deficient; backward DMD operator is non-invertible",
      ),
    )
  }
  let xr_vy = match x_r.matmul(svd_y.v) {
    Ok(mat) => mat
    Err(e) => return Err(e)
  }
  let xr_vy_sinv = DenseMatrix::zeros(rank, rank)
  for j = 0; j < rank; j = j + 1 {
    let inv_s = 1.0 / svd_y.s[j]
    for i = 0; i < rank; i = i + 1 {
      xr_vy_sinv.set(i, j, xr_vy.get(i, j) * inv_s)
    }
  }
  let atilde_b = match xr_vy_sinv.matmul(svd_y.u.transpose()) {
    Ok(mat) => mat
    Err(e) => return Err(e)
  }
  let atilde_b_inv = match invert_real_matrix(atilde_b) {
    Ok(inv) => inv
    Err(e) => return Err(e)
  }
  let prod = match atilde_f.matmul(atilde_b_inv) {
    Ok(mat) => mat
    Err(e) => return Err(e)
  }
  let atilde_fb = match matrix_sqrt_aligned(prod, atilde_f) {
    Ok(mat) => mat
    Err(e) => return Err(e)
  }
  let eig = match eig_real(atilde_fb) {
    Ok(e) => e
    Err(e) => return Err(e)
  }
  // Projected modes Phi = U_r * W satisfy (U_r Atilde_fb U_r^T) phi = lambda phi identically
  let phi = match ComplexMatrix::matmul_real_left(u_r, eig.vectors) {
    Ok(mat) => mat
    Err(e) => return Err(e)
  }
  let x0_complex = Array::make(n, Complex::zero())
  for i = 0; i < n; i = i + 1 {
    x0_complex[i] = Complex::from_real(snapshots.get(i, 0))
  }
  let amplitudes = match solve_complex_lstsq(phi, x0_complex) {
    Ok(b) => b
    Err(e) => return Err(e)
  }
  let modes = match
    build_sorted_modes(
      eig.values,
      phi,
      amplitudes,
      dt_seconds,
      config.stability_tol,
    ) {
    Ok(ms) => ms
    Err(e) => return Err(e)
  }
  let reconstructed = match synthesize_dmd_trajectory(modes, n, m) {
    Ok(rec) => rec
    Err(e) => return Err(e)
  }
  let (rrmse, max_abs_error) = match
    relative_frobenius_error(snapshots, reconstructed) {
    Ok(pair) => pair
    Err(e) => return Err(e)
  }
  Ok({
    variant: "fb_dmd",
    n_states: n,
    n_snapshots: m,
    rank,
    dt_seconds,
    delay_embeddings: 1,
    singular_values: svd_f.s,
    atilde: atilde_fb,
    modes,
    reconstructed,
    rrmse,
    max_abs_error,
  })
}

///|
/// Fit Forward-Backward DMD to a parsed SnapshotDataset.
pub fn fit_fb_dmd(
  dataset : SnapshotDataset,
  config : DmdConfig,
) -> Result[DmdResult, DmdError] {
  fit_fb_dmd_matrix(dataset.states, dataset.dt_seconds, config)
}

///|
/// Forecast physical states for `n_steps` discrete time steps (t_0 .. t_{n_steps-1})
/// from any Exact DMD, FB-DMD, or Hankel-DMD model.
pub fn forecast_dmd(
  result : DmdResult,
  n_steps : Int32,
) -> Result[DenseMatrix, DmdError] {
  synthesize_dmd_trajectory(result.modes, result.n_states, n_steps)
}

///|
/// Evaluate a DMD model at arbitrary continuous times (in seconds) using exp(omega_k * t).
pub fn predict_dmd_at_times(
  result : DmdResult,
  times_seconds : Array[Double],
) -> Result[DenseMatrix, DmdError] {
  let m = times_seconds.length()
  if m == 0 {
    return Err(InvalidInput("times_seconds must be non-empty"))
  }
  let n = result.n_states
  let r = result.modes.length()
  let out = DenseMatrix::zeros(n, m)
  for t_idx = 0; t_idx < m; t_idx = t_idx + 1 {
    let t = times_seconds[t_idx]
    if !t.is_finite() {
      return Err(InvalidInput("non-finite time in predict_dmd_at_times"))
    }
    for j = 0; j < r; j = j + 1 {
      let mode = result.modes[j]
      let exp_wt = mode.omega.scale(t).exp()
      let coeff = mode.amplitude.mul(exp_wt)
      if !coeff.is_finite() {
        return Err(NumericalOverflow("overflow in continuous DMD prediction"))
      }
      for s = 0; s < n; s = s + 1 {
        out.set(s, t_idx, out.get(s, t_idx) + mode.mode_vector[s].mul(coeff).re)
      }
    }
  }
  Ok(out)
}

///|
/// Compare two DMD results (e.g. unit-invariance twins or regression baseline vs candidate)
/// by greedily matching modes by closest eigenvalue and checking frequency/growth/RRMSE drift.
pub fn diff_dmd_results(
  a : DmdResult,
  b : DmdResult,
  tolerance : Double,
) -> DmdDiffReport {
  if a.rank != b.rank || a.modes.length() != b.modes.length() {
    return {
      within_tolerance: false,
      tolerance,
      rank_a: a.rank,
      rank_b: b.rank,
      max_eigenvalue_diff: 1.0e9,
      max_frequency_hz_diff: 1.0e9,
      max_growth_rate_diff: 1.0e9,
      max_rrmse_diff: (a.rrmse - b.rrmse).abs(),
      detail: "rank mismatch: " +
      a.rank.to_string() +
      " vs " +
      b.rank.to_string(),
    }
  }
  let r = a.modes.length()
  let used = Array::make(r, false)
  let mut max_eig_diff = 0.0
  let mut max_freq_diff = 0.0
  let mut max_growth_diff = 0.0
  for i = 0; i < r; i = i + 1 {
    let ma = a.modes[i]
    let mut best_j = -1
    let mut best_dist = 1.0e300
    for j = 0; j < r; j = j + 1 {
      if !used[j] {
        let mb = b.modes[j]
        let d = ma.eigenvalue.sub(mb.eigenvalue).abs() +
          (ma.frequency_hz - mb.frequency_hz).abs() +
          (ma.growth_rate - mb.growth_rate).abs()
        if d < best_dist {
          best_dist = d
          best_j = j
        }
      }
    }
    if best_j >= 0 {
      used[best_j] = true
      let mb = b.modes[best_j]
      let de = ma.eigenvalue.sub(mb.eigenvalue).abs()
      let df = (ma.frequency_hz - mb.frequency_hz).abs()
      let dg = (ma.growth_rate - mb.growth_rate).abs()
      if de > max_eig_diff {
        max_eig_diff = de
      }
      if df > max_freq_diff {
        max_freq_diff = df
      }
      if dg > max_growth_diff {
        max_growth_diff = dg
      }
    }
  }
  let max_rrmse_diff = (a.rrmse - b.rrmse).abs()
  let ok = max_eig_diff <= tolerance &&
    max_freq_diff <= tolerance &&
    max_growth_diff <= tolerance &&
    max_rrmse_diff <= tolerance
  let detail = if ok {
    "all spectral and reconstruction metrics match within tolerance"
  } else {
    "spectral or reconstruction drift exceeds tolerance"
  }
  {
    within_tolerance: ok,
    tolerance,
    rank_a: a.rank,
    rank_b: b.rank,
    max_eigenvalue_diff: max_eig_diff,
    max_frequency_hz_diff: max_freq_diff,
    max_growth_rate_diff: max_growth_diff,
    max_rrmse_diff,
    detail,
  }
}

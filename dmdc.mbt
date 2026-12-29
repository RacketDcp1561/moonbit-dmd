///|
/// Simulate a discrete-time controlled linear system x_{k+1} = A x_k + B u_k
/// from initial state `x0` driven by control sequence `controls` (p x K).
/// Returns trajectory matrix of shape n x (K + 1).
pub fn simulate_linear_control(
  a_matrix : DenseMatrix,
  b_matrix : DenseMatrix,
  x0 : Array[Double],
  controls : DenseMatrix,
) -> Result[DenseMatrix, DmdError] {
  let n = a_matrix.rows
  let p = b_matrix.cols
  if a_matrix.cols != n || b_matrix.rows != n {
    return Err(DimensionMismatch("A must be n x n and B must be n x p"))
  }
  if x0.length() != n {
    return Err(DimensionMismatch("initial state length mismatch"))
  }
  if controls.rows != p || controls.cols <= 0 {
    return Err(DimensionMismatch("controls must have shape p x K with K >= 1"))
  }
  let steps = controls.cols
  let traj = DenseMatrix::zeros(n, steps + 1)
  for i = 0; i < n; i = i + 1 {
    traj.set(i, 0, x0[i])
  }
  let mut x_cur = x0.copy()
  for k = 0; k < steps; k = k + 1 {
    let u_k = controls.col(k)
    let ax = match a_matrix.matvec(x_cur) {
      Ok(v) => v
      Err(e) => return Err(e)
    }
    let bu = match b_matrix.matvec(u_k) {
      Ok(v) => v
      Err(e) => return Err(e)
    }
    let x_next = Array::make(n, 0.0)
    for i = 0; i < n; i = i + 1 {
      let val = ax[i] + bu[i]
      if !val.is_finite() {
        return Err(
          NumericalOverflow(
            "DMDc simulation overflowed at step " + (k + 1).to_string(),
          ),
        )
      }
      x_next[i] = val
      traj.set(i, k + 1, val)
    }
    x_cur = x_next
  }
  Ok(traj)
}

///|
/// Simulate a fitted DMDc model from initial state `x0` and control sequence `controls`.
pub fn simulate_dmdc(
  result : DmdcResult,
  x0 : Array[Double],
  controls : DenseMatrix,
) -> Result[DenseMatrix, DmdError] {
  simulate_linear_control(result.a_matrix, result.b_matrix, x0, controls)
}

///|
/// Fit Dynamic Mode Decomposition with Control (Proctor, Brunton & Kutz, 2016)
/// to state snapshots (n x m) and actuation inputs (p x (m-1) or p x m).
pub fn fit_dmdc_matrix(
  snapshots : DenseMatrix,
  controls : DenseMatrix,
  dt_seconds : Double,
  config : DmdcConfig,
) -> Result[DmdcResult, DmdError] {
  if dt_seconds <= 0.0 || !dt_seconds.is_finite() {
    return Err(InvalidInput("dt_seconds must be positive and finite"))
  }
  let n = snapshots.rows
  let m = snapshots.cols
  if n <= 0 || m < 3 {
    return Err(InvalidInput("DMDc requires at least 1 state and 3 snapshots"))
  }
  let p = controls.rows
  if p <= 0 {
    return Err(InvalidInput("DMDc requires at least 1 control channel"))
  }
  let upsilon = if controls.cols == m - 1 {
    controls.clone()
  } else if controls.cols == m {
    match controls.slice_cols(0, m - 1) {
      Ok(mat) => mat
      Err(e) => return Err(e)
    }
  } else {
    return Err(
      DimensionMismatch(
        "controls must have " +
        (m - 1).to_string() +
        " or " +
        m.to_string() +
        " columns, got " +
        controls.cols.to_string(),
      ),
    )
  }
  let x1 = match snapshots.slice_cols(0, m - 1) {
    Ok(mat) => mat
    Err(e) => return Err(e)
  }
  let x2 = match snapshots.slice_cols(1, m) {
    Ok(mat) => mat
    Err(e) => return Err(e)
  }
  let (a_mat, b_mat, rank_in, rank_out, is_known_b) = match config.known_b {
    Some(b_known) => {
      if b_known.rows != n || b_known.cols != p {
        return Err(
          DimensionMismatch(
            "known_b must have shape " + n.to_string() + "x" + p.to_string(),
          ),
        )
      }
      // Subtract known control contribution: X2_auto = X2 - B * Upsilon
      let bu = match b_known.matmul(upsilon) {
        Ok(mat) => mat
        Err(e) => return Err(e)
      }
      let x2_auto = match x2.sub(bu) {
        Ok(mat) => mat
        Err(e) => return Err(e)
      }
      let svd_x = match svd_economy(x1) {
        Ok(s) => s
        Err(e) => return Err(e)
      }
      let r_in = match
        select_svd_rank(svd_x.s, x1.rows, x1.cols, config.rank_input) {
        Ok(r) => r
        Err(e) => return Err(e)
      }
      let u_r = match svd_x.u.slice_cols(0, r_in) {
        Ok(mat) => mat
        Err(e) => return Err(e)
      }
      let v_r = match svd_x.v.slice_cols(0, r_in) {
        Ok(mat) => mat
        Err(e) => return Err(e)
      }
      let x2a_v = match x2_auto.matmul(v_r) {
        Ok(mat) => mat
        Err(e) => return Err(e)
      }
      let g = DenseMatrix::zeros(n, r_in)
      for j = 0; j < r_in; j = j + 1 {
        let inv_s = 1.0 / svd_x.s[j]
        for i = 0; i < n; i = i + 1 {
          g.set(i, j, x2a_v.get(i, j) * inv_s)
        }
      }
      let a_est = match g.matmul(u_r.transpose()) {
        Ok(mat) => mat
        Err(e) => return Err(e)
      }
      (a_est, b_known.clone(), r_in, n, true)
    }
    None => {
      // Unknown-B two-SVD DMDc: Omega = [X1; Upsilon] ((n+p) x (m-1))
      let omega = DenseMatrix::zeros(n + p, m - 1)
      for r = 0; r < n; r = r + 1 {
        for c = 0; c < m - 1; c = c + 1 {
          omega.set(r, c, x1.get(r, c))
        }
      }
      for r = 0; r < p; r = r + 1 {
        for c = 0; c < m - 1; c = c + 1 {
          omega.set(n + r, c, upsilon.get(r, c))
        }
      }
      let svd_om = match svd_economy(omega) {
        Ok(s) => s
        Err(e) => return Err(e)
      }
      let q = match
        select_svd_rank(svd_om.s, omega.rows, omega.cols, config.rank_input) {
        Ok(r) => r
        Err(e) => return Err(e)
      }
      let u_om_q = match svd_om.u.slice_cols(0, q) {
        Ok(mat) => mat
        Err(e) => return Err(e)
      }
      let v_om_q = match svd_om.v.slice_cols(0, q) {
        Ok(mat) => mat
        Err(e) => return Err(e)
      }
      let u1 = match u_om_q.slice_rows(0, n) {
        Ok(mat) => mat
        Err(e) => return Err(e)
      }
      let u2 = match u_om_q.slice_rows(n, n + p) {
        Ok(mat) => mat
        Err(e) => return Err(e)
      }
      // Output-space SVD on X2 = U_hat * S_hat * V_hat^T
      let svd_out = match svd_economy(x2) {
        Ok(s) => s
        Err(e) => return Err(e)
      }
      let r_out = match
        select_svd_rank(svd_out.s, x2.rows, x2.cols, config.rank_output) {
        Ok(r) => r
        Err(e) => return Err(e)
      }
      let u_hat = match svd_out.u.slice_cols(0, r_out) {
        Ok(mat) => mat
        Err(e) => return Err(e)
      }
      // Projected X2_proj = U_hat * (U_hat^T * X2)
      let ut_x2 = match u_hat.transpose().matmul(x2) {
        Ok(mat) => mat
        Err(e) => return Err(e)
      }
      let x2_proj = match u_hat.matmul(ut_x2) {
        Ok(mat) => mat
        Err(e) => return Err(e)
      }
      // G = X2_proj * V_om_q * S_om_q^{-1} (n x q)
      let x2p_v = match x2_proj.matmul(v_om_q) {
        Ok(mat) => mat
        Err(e) => return Err(e)
      }
      let g = DenseMatrix::zeros(n, q)
      for j = 0; j < q; j = j + 1 {
        let inv_s = 1.0 / svd_om.s[j]
        for i = 0; i < n; i = i + 1 {
          g.set(i, j, x2p_v.get(i, j) * inv_s)
        }
      }
      let a_est = match g.matmul(u1.transpose()) {
        Ok(mat) => mat
        Err(e) => return Err(e)
      }
      let b_est = match g.matmul(u2.transpose()) {
        Ok(mat) => mat
        Err(e) => return Err(e)
      }
      (a_est, b_est, q, r_out, false)
    }
  }
  // Autonomous spectral decomposition of A_est
  let eig = match eig_real(a_mat) {
    Ok(e) => e
    Err(e) => return Err(e)
  }
  let x0_complex = Array::make(n, Complex::zero())
  for i = 0; i < n; i = i + 1 {
    x0_complex[i] = Complex::from_real(snapshots.get(i, 0))
  }
  let amplitudes = match solve_complex_lstsq(eig.vectors, x0_complex) {
    Ok(b) => b
    Err(e) => return Err(e)
  }
  let modes = match
    build_sorted_modes(
      eig.values,
      eig.vectors,
      amplitudes,
      dt_seconds,
      config.stability_tol,
    ) {
    Ok(ms) => ms
    Err(e) => return Err(e)
  }
  // One-step prediction residual ||X2 - (A X1 + B Upsilon)||_F / ||X2||_F
  let ax1 = match a_mat.matmul(x1) {
    Ok(mat) => mat
    Err(e) => return Err(e)
  }
  let bu = match b_mat.matmul(upsilon) {
    Ok(mat) => mat
    Err(e) => return Err(e)
  }
  let x2_pred = match ax1.add(bu) {
    Ok(mat) => mat
    Err(e) => return Err(e)
  }
  let (one_step_rrmse, _one_step_max) = match
    relative_frobenius_error(x2, x2_pred) {
    Ok(pair) => pair
    Err(e) => return Err(e)
  }
  // Full closed-loop rollout from x0 under control sequence Upsilon
  let rollout_states = match
    simulate_linear_control(a_mat, b_mat, snapshots.col(0), upsilon) {
    Ok(mat) => mat
    Err(e) => return Err(e)
  }
  let (rollout_rrmse, _roll_max) = match
    relative_frobenius_error(snapshots, rollout_states) {
    Ok(pair) => pair
    Err(e) => return Err(e)
  }
  Ok({
    n_states: n,
    n_controls: p,
    n_snapshots: m,
    rank_input: rank_in,
    rank_output: rank_out,
    dt_seconds,
    known_b: is_known_b,
    a_matrix: a_mat,
    b_matrix: b_mat,
    modes,
    one_step_rrmse,
    rollout_states,
    rollout_rrmse,
  })
}

///|
/// Fit DMD with Control (DMDc) to a SnapshotDataset containing control channels.
pub fn fit_dmdc(
  dataset : SnapshotDataset,
  config : DmdcConfig,
) -> Result[DmdcResult, DmdError] {
  match dataset.controls {
    Some(ctrl) =>
      fit_dmdc_matrix(dataset.states, ctrl, dataset.dt_seconds, config)
    None =>
      Err(
        InvalidInput(
          "dataset '" +
          dataset.name +
          "' has no control channels (declare # CONTROLS: ... for DMDc)",
        ),
      )
  }
}

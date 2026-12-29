///|
/// Structured descriptor for a single candidate feature in the SINDy library Theta(X).
#derive(Eq, Debug)
pub(all) enum FeatureSpec {
  Poly(Array[Int32])
  Sin(Int32, Int32)
  Cos(Int32, Int32)
}

///|
/// Build human-readable symbolic name for a FeatureSpec.
pub fn feature_spec_name(
  spec : FeatureSpec,
  state_names : Array[String],
) -> String {
  match spec {
    Poly(exps) => {
      let parts : Array[String] = []
      for i = 0; i < exps.length(); i = i + 1 {
        let e = exps[i]
        if e > 0 {
          let sname = if i < state_names.length() {
            state_names[i]
          } else {
            "x" + i.to_string()
          }
          if e == 1 {
            parts.push(sname)
          } else {
            parts.push(sname + "^" + e.to_string())
          }
        }
      }
      if parts.length() == 0 {
        "1"
      } else {
        let buf = StringBuilder()
        for i = 0; i < parts.length(); i = i + 1 {
          if i > 0 {
            buf.write_string("*")
          }
          buf.write_string(parts[i])
        }
        buf.to_string()
      }
    }
    Sin(idx, freq) => {
      let sname = if idx < state_names.length() {
        state_names[idx]
      } else {
        "x" + idx.to_string()
      }
      if freq == 1 {
        "sin(" + sname + ")"
      } else {
        "sin(" + freq.to_string() + "*" + sname + ")"
      }
    }
    Cos(idx, freq) => {
      let sname = if idx < state_names.length() {
        state_names[idx]
      } else {
        "x" + idx.to_string()
      }
      if freq == 1 {
        "cos(" + sname + ")"
      } else {
        "cos(" + freq.to_string() + "*" + sname + ")"
      }
    }
  }
}

///|
/// Recursive helper generating non-decreasing index combinations of length `deg`
/// (PySINDy PolynomialLibrary canonical ordering).
fn gen_poly_specs(
  n_states : Int32,
  deg : Int32,
  start_idx : Int32,
  cur : Array[Int32],
  out : Array[FeatureSpec],
) -> Unit {
  if deg == 0 {
    out.push(Poly(cur.copy()))
    return
  }
  for i = start_idx; i < n_states; i = i + 1 {
    cur[i] = cur[i] + 1
    gen_poly_specs(n_states, deg - 1, i, cur, out)
    cur[i] = cur[i] - 1
  }
}

///|
/// Construct the SINDy candidate feature specification list (polynomial + optional Fourier).
pub fn build_feature_specs(
  n_states : Int32,
  poly_degree : Int32,
  include_bias : Bool,
  fourier_n_freq : Int32,
) -> Result[Array[FeatureSpec], DmdError] {
  if n_states <= 0 {
    return Err(InvalidInput("n_states must be positive"))
  }
  if poly_degree < 0 || poly_degree > 5 {
    return Err(InvalidInput("poly_degree must be between 0 and 5"))
  }
  if fourier_n_freq < 0 || fourier_n_freq > 10 {
    return Err(InvalidInput("fourier_n_freq must be between 0 and 10"))
  }
  let specs : Array[FeatureSpec] = []
  if include_bias {
    specs.push(Poly(Array::make(n_states, 0)))
  }
  let cur = Array::make(n_states, 0)
  for d = 1; d <= poly_degree; d = d + 1 {
    gen_poly_specs(n_states, d, 0, cur, specs)
  }
  for freq = 1; freq <= fourier_n_freq; freq = freq + 1 {
    for i = 0; i < n_states; i = i + 1 {
      specs.push(Sin(i, freq))
      specs.push(Cos(i, freq))
    }
  }
  if specs.length() == 0 {
    return Err(InvalidInput("SINDy feature library is empty"))
  }
  Ok(specs)
}

///|
/// Evaluate all candidate library functions at a single state vector x.
pub fn evaluate_feature_vector(
  specs : Array[FeatureSpec],
  x : Array[Double],
) -> Array[Double] {
  let l = specs.length()
  let out = Array::make(l, 0.0)
  for idx = 0; idx < l; idx = idx + 1 {
    match specs[idx] {
      Poly(exps) => {
        let mut prod = 1.0
        for j = 0; j < exps.length(); j = j + 1 {
          let e = exps[j]
          if e > 0 {
            let xj = x[j]
            let mut p = 1.0
            for _k = 0; _k < e; _k = _k + 1 {
              p = p * xj
            }
            prod = prod * p
          }
        }
        out[idx] = prod
      }
      Sin(j, freq) => out[idx] = @math.sin(freq.to_double() * x[j])
      Cos(j, freq) => out[idx] = @math.cos(freq.to_double() * x[j])
    }
  }
  out
}

///|
/// Build candidate library design matrix Theta(X) of shape m x L from states X (n x m).
pub fn build_feature_library(
  states : DenseMatrix,
  specs : Array[FeatureSpec],
) -> DenseMatrix {
  let m = states.cols
  let l = specs.length()
  let theta = DenseMatrix::zeros(m, l)
  for t = 0; t < m; t = t + 1 {
    let x_t = states.col(t)
    let row = evaluate_feature_vector(specs, x_t)
    for j = 0; j < l; j = j + 1 {
      theta.set(t, j, row[j])
    }
  }
  theta
}

///|
/// Compute Savitzky-Golay 1st-derivative filter weights for window length `window`,
/// polynomial degree `poly_order`, centered at local offset `center_offset` in [0..window-1].
fn savgol_deriv1_weights(
  window : Int32,
  poly_order : Int32,
  center_offset : Int32,
  dt_seconds : Double,
) -> Result[Array[Double], DmdError] {
  let p1 = poly_order + 1
  // Vandermonde V[j, d] = (j - center_offset)^d
  let v = DenseMatrix::zeros(window, p1)
  for j = 0; j < window; j = j + 1 {
    let s = (j - center_offset).to_double()
    let mut pw = 1.0
    for d = 0; d < p1; d = d + 1 {
      v.set(j, d, pw)
      pw = pw * s
    }
  }
  // Solve (V^T V) c = e_1 so w = (V c) / dt
  let vtv = match v.transpose().matmul(v) {
    Ok(m) => m
    Err(e) => return Err(e)
  }
  let e1 = Array::make(p1, 0.0)
  e1[1] = 1.0
  let c = match solve_real_linear(vtv, e1) {
    Ok(sol) => sol
    Err(e) => return Err(e)
  }
  let weights = Array::make(window, 0.0)
  let inv_dt = 1.0 / dt_seconds
  for j = 0; j < window; j = j + 1 {
    let mut acc = 0.0
    for d = 0; d < p1; d = d + 1 {
      acc = acc + v.get(j, d) * c[d]
    }
    weights[j] = acc * inv_dt
  }
  Ok(weights)
}

///|
/// Numerically differentiate trajectory X (n x m) with uniform time step `dt_seconds`.
/// Returns dX/dt of shape n x m.
pub fn differentiate_trajectory(
  states : DenseMatrix,
  dt_seconds : Double,
  diff_method : DiffMethod,
) -> Result[DenseMatrix, DmdError] {
  if dt_seconds <= 0.0 || !dt_seconds.is_finite() {
    return Err(InvalidInput("dt_seconds must be positive and finite"))
  }
  let n = states.rows
  let m = states.cols
  if n <= 0 || m < 3 {
    return Err(InvalidInput("differentiation requires at least 3 samples"))
  }
  let out = DenseMatrix::zeros(n, m)
  match diff_method {
    Central2 => {
      let inv_2dt = 0.5 / dt_seconds
      for s = 0; s < n; s = s + 1 {
        // 2nd-order one-sided boundaries
        out.set(
          s,
          0,
          (-3.0 * states.get(s, 0) + 4.0 * states.get(s, 1) - states.get(s, 2)) *
          inv_2dt,
        )
        for k = 1; k < m - 1; k = k + 1 {
          out.set(s, k, (states.get(s, k + 1) - states.get(s, k - 1)) * inv_2dt)
        }
        out.set(
          s,
          m - 1,
          (
            3.0 * states.get(s, m - 1) -
            4.0 * states.get(s, m - 2) +
            states.get(s, m - 3)
          ) *
          inv_2dt,
        )
      }
      Ok(out)
    }
    Central4 => {
      if m < 5 {
        return Err(
          InvalidInput("Central4 differentiation requires at least 5 samples"),
        )
      }
      let inv_12dt = 1.0 / (12.0 * dt_seconds)
      for s = 0; s < n; s = s + 1 {
        // 4th-order 5-point one-sided boundaries
        out.set(
          s,
          0,
          (
            -25.0 * states.get(s, 0) +
            48.0 * states.get(s, 1) -
            36.0 * states.get(s, 2) +
            16.0 * states.get(s, 3) -
            3.0 * states.get(s, 4)
          ) *
          inv_12dt,
        )
        out.set(
          s,
          1,
          (
            -3.0 * states.get(s, 0) -
            10.0 * states.get(s, 1) +
            18.0 * states.get(s, 2) -
            6.0 * states.get(s, 3) +
            states.get(s, 4)
          ) *
          inv_12dt,
        )
        for k = 2; k < m - 2; k = k + 1 {
          out.set(
            s,
            k,
            (
              -states.get(s, k + 2) +
              8.0 * states.get(s, k + 1) -
              8.0 * states.get(s, k - 1) +
              states.get(s, k - 2)
            ) *
            inv_12dt,
          )
        }
        out.set(
          s,
          m - 2,
          (
            -states.get(s, m - 5) +
            6.0 * states.get(s, m - 4) -
            18.0 * states.get(s, m - 3) +
            10.0 * states.get(s, m - 2) +
            3.0 * states.get(s, m - 1)
          ) *
          inv_12dt,
        )
        out.set(
          s,
          m - 1,
          (
            3.0 * states.get(s, m - 5) -
            16.0 * states.get(s, m - 4) +
            36.0 * states.get(s, m - 3) -
            48.0 * states.get(s, m - 2) +
            25.0 * states.get(s, m - 1)
          ) *
          inv_12dt,
        )
      }
      Ok(out)
    }
    SavitzkyGolay(window, poly_order) => {
      if window < 3 || window % 2 == 0 {
        return Err(
          InvalidInput("Savitzky-Golay window must be an odd integer >= 3"),
        )
      }
      if poly_order < 1 || poly_order >= window {
        return Err(
          InvalidInput("Savitzky-Golay poly_order must satisfy 1 <= p < window"),
        )
      }
      if m < window {
        return Err(
          InvalidInput(
            "Savitzky-Golay window exceeds number of trajectory samples",
          ),
        )
      }
      let half = window / 2
      let center_w = match
        savgol_deriv1_weights(window, poly_order, half, dt_seconds) {
        Ok(w) => w
        Err(e) => return Err(e)
      }
      // Precompute left/right boundary weights
      let left_ws : Array[Array[Double]] = []
      for k = 0; k < half; k = k + 1 {
        let w = match savgol_deriv1_weights(window, poly_order, k, dt_seconds) {
          Ok(v) => v
          Err(e) => return Err(e)
        }
        left_ws.push(w)
      }
      let right_ws : Array[Array[Double]] = []
      for offset = 0; offset < half; offset = offset + 1 {
        let c_off = half + 1 + offset
        let w = match
          savgol_deriv1_weights(window, poly_order, c_off, dt_seconds) {
          Ok(v) => v
          Err(e) => return Err(e)
        }
        right_ws.push(w)
      }
      for s = 0; s < n; s = s + 1 {
        for k = 0; k < half; k = k + 1 {
          let w = left_ws[k]
          let mut acc = 0.0
          for j = 0; j < window; j = j + 1 {
            acc = acc + w[j] * states.get(s, j)
          }
          out.set(s, k, acc)
        }
        for k = half; k < m - half; k = k + 1 {
          let base = k - half
          let mut acc = 0.0
          for j = 0; j < window; j = j + 1 {
            acc = acc + center_w[j] * states.get(s, base + j)
          }
          out.set(s, k, acc)
        }
        let r_base = m - window
        for offset = 0; offset < half; offset = offset + 1 {
          let k = m - half + offset
          let w = right_ws[offset]
          let mut acc = 0.0
          for j = 0; j < window; j = j + 1 {
            acc = acc + w[j] * states.get(s, r_base + j)
          }
          out.set(s, k, acc)
        }
      }
      Ok(out)
    }
  }
}

///|
/// Extract a column subset of a DenseMatrix by active column indices.
fn select_columns(mat : DenseMatrix, cols : Array[Int32]) -> DenseMatrix {
  let k = cols.length()
  let out = DenseMatrix::zeros(mat.rows, k)
  for j = 0; j < k; j = j + 1 {
    let src_c = cols[j]
    for i = 0; i < mat.rows; i = i + 1 {
      out.set(i, j, mat.get(i, src_c))
    }
  }
  out
}

///|
/// STLSQ (Sequentially Thresholded Least Squares) sparse regression optimizer.
fn optimize_stlsq(
  theta : DenseMatrix,
  xdot_t : DenseMatrix,
  threshold : Double,
  alpha : Double,
  max_iter : Int32,
) -> Result[DenseMatrix, DmdError] {
  if threshold < 0.0 || !threshold.is_finite() {
    return Err(InvalidInput("STLSQ threshold must be finite and >= 0"))
  }
  if alpha < 0.0 || !alpha.is_finite() {
    return Err(InvalidInput("STLSQ alpha must be finite and >= 0"))
  }
  if max_iter <= 0 {
    return Err(InvalidInput("STLSQ max_iter must be >= 1"))
  }
  let l = theta.cols
  let n = xdot_t.cols
  let xi = DenseMatrix::zeros(l, n)
  for target = 0; target < n; target = target + 1 {
    let y = xdot_t.col(target)
    let mut coef = match solve_real_lstsq_ridge(theta, y, alpha) {
      Ok(c) => c
      Err(e) => return Err(e)
    }
    let mut prev_mask = Array::make(l, true)
    for _iter = 0; _iter < max_iter; _iter = _iter + 1 {
      let cur_mask = Array::make(l, false)
      let active : Array[Int32] = []
      let mut changed = false
      for i = 0; i < l; i = i + 1 {
        let keep = coef[i].abs() >= threshold
        cur_mask[i] = keep
        if keep {
          active.push(i)
        }
        if keep != prev_mask[i] {
          changed = true
        }
      }
      if active.length() == 0 {
        coef = Array::make(l, 0.0)
        break
      }
      let sub_theta = select_columns(theta, active)
      let sub_coef = match solve_real_lstsq_ridge(sub_theta, y, alpha) {
        Ok(c) => c
        Err(e) => return Err(e)
      }
      let next_coef = Array::make(l, 0.0)
      for idx = 0; idx < active.length(); idx = idx + 1 {
        next_coef[active[idx]] = sub_coef[idx]
      }
      coef = next_coef
      if !changed && _iter > 0 {
        break
      }
      prev_mask = cur_mask
    }
    // Final cleanup of entries strictly below threshold
    for i = 0; i < l; i = i + 1 {
      if coef[i].abs() < threshold {
        coef[i] = 0.0
      }
      xi.set(i, target, coef[i])
    }
  }
  Ok(xi)
}

///|
/// SR3 (Sparse Relaxed Regularized Regression, Zheng et al. 2019) optimizer
/// with L0 hard thresholding (`soft == false`) or L1 soft thresholding (`soft == true`),
/// followed by support debiasing refit.
fn optimize_sr3(
  theta : DenseMatrix,
  xdot_t : DenseMatrix,
  threshold : Double,
  nu : Double,
  soft : Bool,
  max_iter : Int32,
) -> Result[DenseMatrix, DmdError] {
  if threshold < 0.0 || !threshold.is_finite() {
    return Err(InvalidInput("SR3 threshold must be finite and >= 0"))
  }
  if nu <= 0.0 || !nu.is_finite() {
    return Err(InvalidInput("SR3 relaxation parameter nu must be > 0"))
  }
  if max_iter <= 0 {
    return Err(InvalidInput("SR3 max_iter must be >= 1"))
  }
  let l = theta.cols
  let n = xdot_t.cols
  let inv_nu = 1.0 / nu
  let theta_t = theta.transpose()
  let h_mat = match theta_t.matmul(theta) {
    Ok(m) => m
    Err(e) => return Err(e)
  }
  for i = 0; i < l; i = i + 1 {
    h_mat.set(i, i, h_mat.get(i, i) + inv_nu)
  }
  let h_inv = match invert_real_matrix(h_mat) {
    Ok(inv) => inv
    Err(e) => return Err(e)
  }
  let rhs_base = match theta_t.matmul(xdot_t) {
    Ok(m) => m
    Err(e) => return Err(e)
  }
  let xi = DenseMatrix::zeros(l, n)
  for target = 0; target < n; target = target + 1 {
    let y = xdot_t.col(target)
    let r_col = rhs_base.col(target)
    let mut w = match solve_real_lstsq_ridge(theta, y, 1.0e-5) {
      Ok(c) => c
      Err(e) => return Err(e)
    }
    for _iter = 0; _iter < max_iter; _iter = _iter + 1 {
      // Xi-step: xi_col = H^{-1} * (Theta^T y + w / nu)
      let rhs = Array::make(l, 0.0)
      for i = 0; i < l; i = i + 1 {
        rhs[i] = r_col[i] + inv_nu * w[i]
      }
      let xi_col = match h_inv.matvec(rhs) {
        Ok(v) => v
        Err(e) => return Err(e)
      }
      // W-step: proximal operator (L0 hard or L1 soft threshold)
      let w_next = Array::make(l, 0.0)
      let mut diff_sq = 0.0
      let mut norm_sq = 0.0
      for i = 0; i < l; i = i + 1 {
        let v = xi_col[i]
        let wn = if soft {
          if v > threshold {
            v - threshold
          } else if v < -threshold {
            v + threshold
          } else {
            0.0
          }
        } else if v.abs() >= threshold {
          v
        } else {
          0.0
        }
        w_next[i] = wn
        let d = wn - w[i]
        diff_sq = diff_sq + d * d
        norm_sq = norm_sq + wn * wn
      }
      w = w_next
      if diff_sq.sqrt() <= 1.0e-10 * (1.0 + norm_sq.sqrt()) {
        break
      }
    }
    // Support debiasing refit on discovered nonzero terms
    let active : Array[Int32] = []
    for i = 0; i < l; i = i + 1 {
      if w[i].abs() > 0.0 {
        active.push(i)
      }
    }
    if active.length() > 0 {
      let sub_theta = select_columns(theta, active)
      let sub_coef = match solve_real_lstsq_ridge(sub_theta, y, 1.0e-10) {
        Ok(c) => c
        Err(e) => return Err(e)
      }
      for idx = 0; idx < active.length(); idx = idx + 1 {
        let v = sub_coef[idx]
        if v.abs() >= threshold * 0.5 {
          xi.set(active[idx], target, v)
        }
      }
    }
  }
  Ok(xi)
}

///|
/// Evaluate discovered SINDy ODE right-hand side dx/dt = Xi^T * Theta(x) at state x.
pub fn evaluate_sindy_rhs(
  specs : Array[FeatureSpec],
  coefficients : DenseMatrix,
  x : Array[Double],
) -> Result[Array[Double], DmdError] {
  let l = specs.length()
  if coefficients.rows != l {
    return Err(
      DimensionMismatch("SINDy coefficients row count != feature count"),
    )
  }
  let n = coefficients.cols
  let feats = evaluate_feature_vector(specs, x)
  let dx = Array::make(n, 0.0)
  for j = 0; j < n; j = j + 1 {
    let mut acc = 0.0
    for i = 0; i < l; i = i + 1 {
      let c = coefficients.get(i, j)
      if c != 0.0 {
        acc = acc + c * feats[i]
      }
    }
    if !acc.is_finite() || acc.abs() > 1.0e12 {
      return Err(NumericalOverflow("SINDy ODE evaluation overflowed at state"))
    }
    dx[j] = acc
  }
  Ok(dx)
}

///|
/// Integrate a discovered SINDy ODE system from `x0` for `n_steps` steps of `dt_seconds`
/// using classical 4th-order Runge-Kutta (RK4).
pub fn simulate_sindy_ode(
  specs : Array[FeatureSpec],
  coefficients : DenseMatrix,
  x0 : Array[Double],
  dt_seconds : Double,
  n_steps : Int32,
) -> Result[DenseMatrix, DmdError] {
  let n = coefficients.cols
  if x0.length() != n || n_steps <= 0 || dt_seconds <= 0.0 {
    return Err(InvalidInput("invalid arguments to simulate_sindy_ode"))
  }
  let traj = DenseMatrix::zeros(n, n_steps)
  for i = 0; i < n; i = i + 1 {
    traj.set(i, 0, x0[i])
  }
  let mut x = x0.copy()
  for step = 0; step < n_steps - 1; step = step + 1 {
    let k1 = match evaluate_sindy_rhs(specs, coefficients, x) {
      Ok(v) => v
      Err(e) => return Err(e)
    }
    let x2 = Array::make(n, 0.0)
    for i = 0; i < n; i = i + 1 {
      x2[i] = x[i] + 0.5 * dt_seconds * k1[i]
    }
    let k2 = match evaluate_sindy_rhs(specs, coefficients, x2) {
      Ok(v) => v
      Err(e) => return Err(e)
    }
    let x3 = Array::make(n, 0.0)
    for i = 0; i < n; i = i + 1 {
      x3[i] = x[i] + 0.5 * dt_seconds * k2[i]
    }
    let k3 = match evaluate_sindy_rhs(specs, coefficients, x3) {
      Ok(v) => v
      Err(e) => return Err(e)
    }
    let x4 = Array::make(n, 0.0)
    for i = 0; i < n; i = i + 1 {
      x4[i] = x[i] + dt_seconds * k3[i]
    }
    let k4 = match evaluate_sindy_rhs(specs, coefficients, x4) {
      Ok(v) => v
      Err(e) => return Err(e)
    }
    let x_next = Array::make(n, 0.0)
    for i = 0; i < n; i = i + 1 {
      let val = x[i] +
        dt_seconds / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i])
      if !val.is_finite() || val.abs() > 1.0e9 {
        return Err(
          NumericalOverflow(
            "SINDy RK4 rollout diverged at step " + (step + 1).to_string(),
          ),
        )
      }
      x_next[i] = val
      traj.set(i, step + 1, val)
    }
    x = x_next
  }
  Ok(traj)
}

///|
/// Fit SINDy (Sparse Identification of Nonlinear Dynamics, Brunton et al. 2016)
/// to a raw trajectory matrix (n x m) and uniform sampling step `dt_seconds`.
pub fn fit_sindy_matrix(
  states : DenseMatrix,
  state_names : Array[String],
  dt_seconds : Double,
  config : SindyConfig,
) -> Result[SindyResult, DmdError] {
  let n = states.rows
  let m = states.cols
  if n <= 0 || m < 3 {
    return Err(InvalidInput("SINDy requires at least 1 state and 3 samples"))
  }
  let xdot_true = match
    differentiate_trajectory(states, dt_seconds, config.diff_method) {
    Ok(d) => d
    Err(e) => return Err(e)
  }
  let specs = match
    build_feature_specs(
      n,
      config.poly_degree,
      config.include_bias,
      config.fourier_n_freq,
    ) {
    Ok(s) => s
    Err(e) => return Err(e)
  }
  let feature_names : Array[String] = []
  for i = 0; i < specs.length(); i = i + 1 {
    feature_names.push(feature_spec_name(specs[i], state_names))
  }
  let theta = build_feature_library(states, specs)
  let xdot_t = xdot_true.transpose()
  let coefficients = match config.optimizer {
    STLSQ(thresh, alpha, max_iter) =>
      match optimize_stlsq(theta, xdot_t, thresh, alpha, max_iter) {
        Ok(c) => c
        Err(e) => return Err(e)
      }
    SR3(thresh, nu, soft, max_iter) =>
      match optimize_sr3(theta, xdot_t, thresh, nu, soft, max_iter) {
        Ok(c) => c
        Err(e) => return Err(e)
      }
  }
  let xdot_pred_t = match theta.matmul(coefficients) {
    Ok(p) => p
    Err(e) => return Err(e)
  }
  let xdot_pred = xdot_pred_t.transpose()
  let (derivative_rrmse, _max_d) = match
    relative_frobenius_error(xdot_true, xdot_pred) {
    Ok(pair) => pair
    Err(e) => return Err(e)
  }
  let l = specs.length()
  let equations : Array[SindyEquation] = []
  let mut nonzero_terms = 0
  for j = 0; j < n; j = j + 1 {
    let sname = if j < state_names.length() {
      state_names[j]
    } else {
      "x" + j.to_string()
    }
    let terms : Array[(String, Double)] = []
    let all_c = Array::make(l, 0.0)
    for i = 0; i < l; i = i + 1 {
      let c = coefficients.get(i, j)
      all_c[i] = c
      if c.abs() > 1.0e-12 {
        terms.push((feature_names[i], c))
        nonzero_terms = nonzero_terms + 1
      }
    }
    // Per-state derivative RRMSE and R^2
    let mut sum_y = 0.0
    for t = 0; t < m; t = t + 1 {
      sum_y = sum_y + xdot_true.get(j, t)
    }
    let mean_y = sum_y / m.to_double()
    let mut ss_res = 0.0
    let mut ss_tot = 0.0
    let mut ref_sq = 0.0
    for t = 0; t < m; t = t + 1 {
      let yt = xdot_true.get(j, t)
      let yp = xdot_pred.get(j, t)
      let diff = yt - yp
      ss_res = ss_res + diff * diff
      let dev = yt - mean_y
      ss_tot = ss_tot + dev * dev
      ref_sq = ref_sq + yt * yt
    }
    let eq_rrmse = if ref_sq > 0.0 {
      (ss_res / ref_sq).sqrt()
    } else {
      ss_res.sqrt()
    }
    let r_sq = if ss_tot > 0.0 { 1.0 - ss_res / ss_tot } else { 1.0 }
    equations.push({
      state_name: sname,
      terms,
      all_coefficients: all_c,
      derivative_rrmse: eq_rrmse,
      r_squared: r_sq,
    })
  }
  let (rollout_states, rollout_rrmse) = match
    simulate_sindy_ode(specs, coefficients, states.col(0), dt_seconds, m) {
    Ok(traj) =>
      match relative_frobenius_error(states, traj) {
        Ok((err, _max_e)) => (traj, err)
        Err(_e) => (traj, 1.0e9)
      }
    Err(_e) => (DenseMatrix::zeros(n, m), 1.0e9)
  }
  let total_terms = l * n
  let sparsity_ratio = if total_terms > 0 {
    1.0 - nonzero_terms.to_double() / total_terms.to_double()
  } else {
    0.0
  }
  Ok({
    optimizer: config.optimizer.label(),
    diff_method: config.diff_method.label(),
    poly_degree: config.poly_degree,
    include_bias: config.include_bias,
    fourier_n_freq: config.fourier_n_freq,
    feature_names,
    coefficients,
    equations,
    xdot_true,
    xdot_pred,
    derivative_rrmse,
    rollout_states,
    rollout_rrmse,
    nonzero_terms,
    total_terms,
    sparsity_ratio,
  })
}

///|
/// Fit SINDy to a parsed SnapshotDataset.
pub fn fit_sindy(
  dataset : SnapshotDataset,
  config : SindyConfig,
) -> Result[SindyResult, DmdError] {
  fit_sindy_matrix(
    dataset.states,
    dataset.state_names,
    dataset.dt_seconds,
    config,
  )
}

///|
/// Fit SINDy jointly across multiple independent trajectory realizations (corresponds
/// to PySINDy `multiple_trajectories=True`). Each trajectory is differentiated
/// independently so no spurious boundary jump is introduced between runs, then
/// feature libraries Theta(X^(k)) and derivatives dX^(k)/dt are vertically stacked.
pub fn fit_sindy_multi(
  trajectories : Array[DenseMatrix],
  state_names : Array[String],
  dt_seconds : Double,
  config : SindyConfig,
) -> Result[SindyResult, DmdError] {
  let n_traj = trajectories.length()
  if n_traj == 0 {
    return Err(InvalidInput("fit_sindy_multi requires at least one trajectory"))
  }
  let n = trajectories[0].rows
  if n <= 0 {
    return Err(InvalidInput("trajectories must have at least 1 state"))
  }
  let specs = match
    build_feature_specs(
      n,
      config.poly_degree,
      config.include_bias,
      config.fourier_n_freq,
    ) {
    Ok(s) => s
    Err(e) => return Err(e)
  }
  let l = specs.length()
  let feature_names : Array[String] = []
  for i = 0; i < l; i = i + 1 {
    feature_names.push(feature_spec_name(specs[i], state_names))
  }
  let xdots : Array[DenseMatrix] = []
  let thetas : Array[DenseMatrix] = []
  let mut total_m = 0
  for k = 0; k < n_traj; k = k + 1 {
    let tr = trajectories[k]
    if tr.rows != n || tr.cols < 3 {
      return Err(
        DimensionMismatch(
          "trajectory " +
          k.to_string() +
          " has incompatible state count or fewer than 3 samples",
        ),
      )
    }
    let xd = match
      differentiate_trajectory(tr, dt_seconds, config.diff_method) {
      Ok(d) => d
      Err(e) => return Err(e)
    }
    let th = build_feature_library(tr, specs)
    xdots.push(xd)
    thetas.push(th)
    total_m = total_m + tr.cols
  }
  let theta_all = DenseMatrix::zeros(total_m, l)
  let xdot_all = DenseMatrix::zeros(n, total_m)
  let mut offset = 0
  for k = 0; k < n_traj; k = k + 1 {
    let th = thetas[k]
    let xd = xdots[k]
    let mk = xd.cols
    for t = 0; t < mk; t = t + 1 {
      for j = 0; j < l; j = j + 1 {
        theta_all.set(offset + t, j, th.get(t, j))
      }
      for s = 0; s < n; s = s + 1 {
        xdot_all.set(s, offset + t, xd.get(s, t))
      }
    }
    offset = offset + mk
  }
  let xdot_t = xdot_all.transpose()
  let coefficients = match config.optimizer {
    STLSQ(thresh, alpha, max_iter) =>
      match optimize_stlsq(theta_all, xdot_t, thresh, alpha, max_iter) {
        Ok(c) => c
        Err(e) => return Err(e)
      }
    SR3(thresh, nu, soft, max_iter) =>
      match optimize_sr3(theta_all, xdot_t, thresh, nu, soft, max_iter) {
        Ok(c) => c
        Err(e) => return Err(e)
      }
  }
  let xdot_pred_t = match theta_all.matmul(coefficients) {
    Ok(p) => p
    Err(e) => return Err(e)
  }
  let xdot_pred = xdot_pred_t.transpose()
  let (derivative_rrmse, _max_d) = match
    relative_frobenius_error(xdot_all, xdot_pred) {
    Ok(pair) => pair
    Err(e) => return Err(e)
  }
  let equations : Array[SindyEquation] = []
  let mut nonzero_terms = 0
  for j = 0; j < n; j = j + 1 {
    let sname = if j < state_names.length() {
      state_names[j]
    } else {
      "x" + j.to_string()
    }
    let terms : Array[(String, Double)] = []
    let all_c = Array::make(l, 0.0)
    for i = 0; i < l; i = i + 1 {
      let c = coefficients.get(i, j)
      all_c[i] = c
      if c.abs() > 1.0e-12 {
        terms.push((feature_names[i], c))
        nonzero_terms = nonzero_terms + 1
      }
    }
    let mut sum_y = 0.0
    for t = 0; t < total_m; t = t + 1 {
      sum_y = sum_y + xdot_all.get(j, t)
    }
    let mean_y = sum_y / total_m.to_double()
    let mut ss_res = 0.0
    let mut ss_tot = 0.0
    let mut ref_sq = 0.0
    for t = 0; t < total_m; t = t + 1 {
      let yt = xdot_all.get(j, t)
      let yp = xdot_pred.get(j, t)
      let diff = yt - yp
      ss_res = ss_res + diff * diff
      let dev = yt - mean_y
      ss_tot = ss_tot + dev * dev
      ref_sq = ref_sq + yt * yt
    }
    let eq_rrmse = if ref_sq > 0.0 {
      (ss_res / ref_sq).sqrt()
    } else {
      ss_res.sqrt()
    }
    let r_sq = if ss_tot > 0.0 { 1.0 - ss_res / ss_tot } else { 1.0 }
    equations.push({
      state_name: sname,
      terms,
      all_coefficients: all_c,
      derivative_rrmse: eq_rrmse,
      r_squared: r_sq,
    })
  }
  let primary = trajectories[0]
  let (rollout_states, rollout_rrmse) = match
    simulate_sindy_ode(
      specs,
      coefficients,
      primary.col(0),
      dt_seconds,
      primary.cols,
    ) {
    Ok(traj) =>
      match relative_frobenius_error(primary, traj) {
        Ok((err, _max_e)) => (traj, err)
        Err(_e) => (traj, 1.0e9)
      }
    Err(_e) => (DenseMatrix::zeros(n, primary.cols), 1.0e9)
  }
  let total_terms = l * n
  let sparsity_ratio = if total_terms > 0 {
    1.0 - nonzero_terms.to_double() / total_terms.to_double()
  } else {
    0.0
  }
  Ok({
    optimizer: config.optimizer.label(),
    diff_method: config.diff_method.label(),
    poly_degree: config.poly_degree,
    include_bias: config.include_bias,
    fourier_n_freq: config.fourier_n_freq,
    feature_names,
    coefficients,
    equations,
    xdot_true: xdot_all,
    xdot_pred,
    derivative_rrmse,
    rollout_states,
    rollout_rrmse,
    nonzero_terms,
    total_terms,
    sparsity_ratio,
  })
}

///|
/// Stack state matrix X (n x m) and control matrix U (p x m) vertically into Z ((n+p) x m).
fn stack_state_controls(
  states : DenseMatrix,
  controls : DenseMatrix,
) -> Result[DenseMatrix, DmdError] {
  if states.cols != controls.cols {
    return Err(
      DimensionMismatch(
        "SINDYc states and controls must have equal sample counts",
      ),
    )
  }
  let n = states.rows
  let p = controls.rows
  let m = states.cols
  let z = DenseMatrix::zeros(n + p, m)
  for k = 0; k < m; k = k + 1 {
    for i = 0; i < n; i = i + 1 {
      z.set(i, k, states.get(i, k))
    }
    for c = 0; c < p; c = c + 1 {
      z.set(n + c, k, controls.get(c, k))
    }
  }
  Ok(z)
}

///|
/// Integrate a discovered SINDYc actuated nonlinear ODE dx/dt = Xi^T * Theta(x, u)
/// using classical 4th-order Runge-Kutta (RK4) with midpoint linear control interpolation.
pub fn simulate_sindy_control_ode(
  specs : Array[FeatureSpec],
  coefficients : DenseMatrix,
  x0 : Array[Double],
  controls : DenseMatrix,
  dt_seconds : Double,
) -> Result[DenseMatrix, DmdError] {
  let n = coefficients.cols
  let p = controls.rows
  let m = controls.cols
  if x0.length() != n || p <= 0 || m < 2 || dt_seconds <= 0.0 {
    return Err(InvalidInput("invalid arguments to simulate_sindy_control_ode"))
  }
  let traj = DenseMatrix::zeros(n, m)
  for i = 0; i < n; i = i + 1 {
    traj.set(i, 0, x0[i])
  }
  let mut x = x0.copy()
  let concat = fn(sv : Array[Double], uv : Array[Double]) -> Array[Double] {
    let out = Array::make(n + p, 0.0)
    for i = 0; i < n; i = i + 1 {
      out[i] = sv[i]
    }
    for c = 0; c < p; c = c + 1 {
      out[n + c] = uv[c]
    }
    out
  }
  for step = 0; step < m - 1; step = step + 1 {
    let u0 = controls.col(step)
    let u1 = controls.col(step + 1)
    let umid = Array::make(p, 0.0)
    for c = 0; c < p; c = c + 1 {
      umid[c] = 0.5 * (u0[c] + u1[c])
    }
    let k1 = match evaluate_sindy_rhs(specs, coefficients, concat(x, u0)) {
      Ok(v) => v
      Err(e) => return Err(e)
    }
    let x2 = Array::make(n, 0.0)
    for i = 0; i < n; i = i + 1 {
      x2[i] = x[i] + 0.5 * dt_seconds * k1[i]
    }
    let k2 = match evaluate_sindy_rhs(specs, coefficients, concat(x2, umid)) {
      Ok(v) => v
      Err(e) => return Err(e)
    }
    let x3 = Array::make(n, 0.0)
    for i = 0; i < n; i = i + 1 {
      x3[i] = x[i] + 0.5 * dt_seconds * k2[i]
    }
    let k3 = match evaluate_sindy_rhs(specs, coefficients, concat(x3, umid)) {
      Ok(v) => v
      Err(e) => return Err(e)
    }
    let x4 = Array::make(n, 0.0)
    for i = 0; i < n; i = i + 1 {
      x4[i] = x[i] + dt_seconds * k3[i]
    }
    let k4 = match evaluate_sindy_rhs(specs, coefficients, concat(x4, u1)) {
      Ok(v) => v
      Err(e) => return Err(e)
    }
    let x_next = Array::make(n, 0.0)
    for i = 0; i < n; i = i + 1 {
      let val = x[i] +
        dt_seconds / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i])
      if !val.is_finite() || val.abs() > 1.0e9 {
        return Err(
          NumericalOverflow(
            "SINDYc RK4 rollout diverged at step " + (step + 1).to_string(),
          ),
        )
      }
      x_next[i] = val
      traj.set(i, step + 1, val)
    }
    x = x_next
  }
  Ok(traj)
}

///|
/// Fit SINDy with Control (SINDYc, Brunton, Proctor & Kutz 2016; PySINDy `fit(X, u=U)`):
/// discovers sparse actuated nonlinear governing equations dx/dt = Theta(x, u) * Xi.
pub fn fit_sindy_control_matrix(
  states : DenseMatrix,
  controls : DenseMatrix,
  state_names : Array[String],
  control_names : Array[String],
  dt_seconds : Double,
  config : SindyConfig,
) -> Result[SindyResult, DmdError] {
  let n = states.rows
  let m = states.cols
  let p = controls.rows
  if n <= 0 || p <= 0 || m < 3 || controls.cols != m {
    return Err(
      InvalidInput(
        "SINDYc requires at least 1 state, 1 control channel, and >= 3 aligned samples",
      ),
    )
  }
  let xdot_true = match
    differentiate_trajectory(states, dt_seconds, config.diff_method) {
    Ok(d) => d
    Err(e) => return Err(e)
  }
  let combined_names : Array[String] = []
  for i = 0; i < n; i = i + 1 {
    combined_names.push(
      if i < state_names.length() {
        state_names[i]
      } else {
        "x" + i.to_string()
      },
    )
  }
  for c = 0; c < p; c = c + 1 {
    combined_names.push(
      if c < control_names.length() {
        control_names[c]
      } else {
        "u" + c.to_string()
      },
    )
  }
  let specs = match
    build_feature_specs(
      n + p,
      config.poly_degree,
      config.include_bias,
      config.fourier_n_freq,
    ) {
    Ok(s) => s
    Err(e) => return Err(e)
  }
  let l = specs.length()
  let feature_names : Array[String] = []
  for i = 0; i < l; i = i + 1 {
    feature_names.push(feature_spec_name(specs[i], combined_names))
  }
  let z_mat = match stack_state_controls(states, controls) {
    Ok(z) => z
    Err(e) => return Err(e)
  }
  let theta = build_feature_library(z_mat, specs)
  let xdot_t = xdot_true.transpose()
  let coefficients = match config.optimizer {
    STLSQ(thresh, alpha, max_iter) =>
      match optimize_stlsq(theta, xdot_t, thresh, alpha, max_iter) {
        Ok(c) => c
        Err(e) => return Err(e)
      }
    SR3(thresh, nu, soft, max_iter) =>
      match optimize_sr3(theta, xdot_t, thresh, nu, soft, max_iter) {
        Ok(c) => c
        Err(e) => return Err(e)
      }
  }
  let xdot_pred_t = match theta.matmul(coefficients) {
    Ok(pr) => pr
    Err(e) => return Err(e)
  }
  let xdot_pred = xdot_pred_t.transpose()
  let (derivative_rrmse, _max_d) = match
    relative_frobenius_error(xdot_true, xdot_pred) {
    Ok(pair) => pair
    Err(e) => return Err(e)
  }
  let equations : Array[SindyEquation] = []
  let mut nonzero_terms = 0
  for j = 0; j < n; j = j + 1 {
    let sname = combined_names[j]
    let terms : Array[(String, Double)] = []
    let all_c = Array::make(l, 0.0)
    for i = 0; i < l; i = i + 1 {
      let c = coefficients.get(i, j)
      all_c[i] = c
      if c.abs() > 1.0e-12 {
        terms.push((feature_names[i], c))
        nonzero_terms = nonzero_terms + 1
      }
    }
    let mut sum_y = 0.0
    for t = 0; t < m; t = t + 1 {
      sum_y = sum_y + xdot_true.get(j, t)
    }
    let mean_y = sum_y / m.to_double()
    let mut ss_res = 0.0
    let mut ss_tot = 0.0
    let mut ref_sq = 0.0
    for t = 0; t < m; t = t + 1 {
      let yt = xdot_true.get(j, t)
      let yp = xdot_pred.get(j, t)
      let diff = yt - yp
      ss_res = ss_res + diff * diff
      let dev = yt - mean_y
      ss_tot = ss_tot + dev * dev
      ref_sq = ref_sq + yt * yt
    }
    let eq_rrmse = if ref_sq > 0.0 {
      (ss_res / ref_sq).sqrt()
    } else {
      ss_res.sqrt()
    }
    let r_sq = if ss_tot > 0.0 { 1.0 - ss_res / ss_tot } else { 1.0 }
    equations.push({
      state_name: sname,
      terms,
      all_coefficients: all_c,
      derivative_rrmse: eq_rrmse,
      r_squared: r_sq,
    })
  }
  let (rollout_states, rollout_rrmse) = match
    simulate_sindy_control_ode(
      specs,
      coefficients,
      states.col(0),
      controls,
      dt_seconds,
    ) {
    Ok(traj) =>
      match relative_frobenius_error(states, traj) {
        Ok((err, _max_e)) => (traj, err)
        Err(_e) => (traj, 1.0e9)
      }
    Err(_e) => (DenseMatrix::zeros(n, m), 1.0e9)
  }
  let total_terms = l * n
  let sparsity_ratio = if total_terms > 0 {
    1.0 - nonzero_terms.to_double() / total_terms.to_double()
  } else {
    0.0
  }
  Ok({
    optimizer: "sindyc_" + config.optimizer.label(),
    diff_method: config.diff_method.label(),
    poly_degree: config.poly_degree,
    include_bias: config.include_bias,
    fourier_n_freq: config.fourier_n_freq,
    feature_names,
    coefficients,
    equations,
    xdot_true,
    xdot_pred,
    derivative_rrmse,
    rollout_states,
    rollout_rrmse,
    nonzero_terms,
    total_terms,
    sparsity_ratio,
  })
}

///|
/// Fit SINDy with Control (SINDYc) to a parsed SnapshotDataset declaring `# CONTROLS:`.
pub fn fit_sindy_control(
  dataset : SnapshotDataset,
  config : SindyConfig,
) -> Result[SindyResult, DmdError] {
  match dataset.controls {
    Some(ctrl) =>
      fit_sindy_control_matrix(
        dataset.states,
        ctrl,
        dataset.state_names,
        dataset.control_names,
        dataset.dt_seconds,
        config,
      )
    None =>
      Err(
        InvalidInput(
          "dataset '" +
          dataset.name +
          "' has no control channels (declare # CONTROLS: ... for SINDYc)",
        ),
      )
  }
}

///|
/// Format a discovered SINDy equation into a readable symbolic string,
/// e.g. `dx/dt = -10.0000*x + 10.0000*y`.
pub fn format_sindy_equation(eq : SindyEquation) -> String {
  let buf = StringBuilder()
  buf.write_string("d")
  buf.write_string(eq.state_name)
  buf.write_string("/dt = ")
  if eq.terms.length() == 0 {
    buf.write_string("0")
    return buf.to_string()
  }
  for i = 0; i < eq.terms.length(); i = i + 1 {
    let (fname, coef) = eq.terms[i]
    let rounded = (coef * 10000.0).round() / 10000.0
    if i == 0 {
      if rounded < 0.0 {
        buf.write_string("-")
        buf.write_string((-rounded).to_string())
      } else {
        buf.write_string(rounded.to_string())
      }
    } else if rounded < 0.0 {
      buf.write_string(" - ")
      buf.write_string((-rounded).to_string())
    } else {
      buf.write_string(" + ")
      buf.write_string(rounded.to_string())
    }
    if fname != "1" {
      buf.write_string("*")
      buf.write_string(fname)
    }
  }
  buf.to_string()
}

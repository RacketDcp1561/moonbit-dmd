///|
/// Economy Householder QR factorization A = Q * R for m >= n.
/// Returns (Q: m x n, R: n x n) with orthonormal columns in Q and upper-triangular R.
pub fn householder_qr(
  a : DenseMatrix,
) -> Result[(DenseMatrix, DenseMatrix), DmdError] {
  let m = a.rows
  let n = a.cols
  if m <= 0 || n <= 0 {
    return Err(DimensionMismatch("QR input matrix must be non-empty"))
  }
  if m < n {
    return Err(DimensionMismatch("householder_qr requires rows >= cols"))
  }
  let r_work = a.clone()
  let vs : Array[Array[Double]] = []
  let betas : Array[Double] = []
  for k = 0; k < n; k = k + 1 {
    let len = m - k
    let mut scale = 0.0
    for i = 0; i < len; i = i + 1 {
      let v = r_work.get(k + i, k).abs()
      if v > scale {
        scale = v
      }
    }
    if scale == 0.0 {
      vs.push(Array::make(len, 0.0))
      betas.push(0.0)
      continue
    }
    let mut sum_sq = 0.0
    for i = 0; i < len; i = i + 1 {
      let s = r_work.get(k + i, k) / scale
      sum_sq = sum_sq + s * s
    }
    let norm = scale * sum_sq.sqrt()
    let x0 = r_work.get(k, k)
    let sign = if x0 >= 0.0 { 1.0 } else { -1.0 }
    let v = Array::make(len, 0.0)
    v[0] = x0 + sign * norm
    for i = 1; i < len; i = i + 1 {
      v[i] = r_work.get(k + i, k)
    }
    let mut v_sq = 0.0
    for i = 0; i < len; i = i + 1 {
      v_sq = v_sq + v[i] * v[i]
    }
    if v_sq <= 0.0 {
      vs.push(Array::make(len, 0.0))
      betas.push(0.0)
      continue
    }
    let beta = 2.0 / v_sq
    // Apply reflector to R_work[k..m-1, k..n-1]
    for j = k; j < n; j = j + 1 {
      let mut dot = 0.0
      for i = 0; i < len; i = i + 1 {
        dot = dot + v[i] * r_work.get(k + i, j)
      }
      let f = beta * dot
      for i = 0; i < len; i = i + 1 {
        r_work.set(k + i, j, r_work.get(k + i, j) - f * v[i])
      }
    }
    // Zero strictly below diagonal in column k
    for i = k + 1; i < m; i = i + 1 {
      r_work.set(i, k, 0.0)
    }
    vs.push(v)
    betas.push(beta)
  }
  // Extract upper-triangular R (n x n)
  let r_mat = DenseMatrix::zeros(n, n)
  for i = 0; i < n; i = i + 1 {
    for j = i; j < n; j = j + 1 {
      r_mat.set(i, j, r_work.get(i, j))
    }
  }
  // Accumulate thin Q (m x n) backward from I_{m x n}
  let q_mat = DenseMatrix::zeros(m, n)
  for i = 0; i < n; i = i + 1 {
    q_mat.set(i, i, 1.0)
  }
  for idx = 0; idx < n; idx = idx + 1 {
    let k = n - 1 - idx
    let beta = betas[k]
    if beta == 0.0 {
      continue
    }
    let v = vs[k]
    let len = m - k
    for j = k; j < n; j = j + 1 {
      let mut dot = 0.0
      for i = 0; i < len; i = i + 1 {
        dot = dot + v[i] * q_mat.get(k + i, j)
      }
      let f = beta * dot
      for i = 0; i < len; i = i + 1 {
        q_mat.set(k + i, j, q_mat.get(k + i, j) - f * v[i])
      }
    }
  }
  Ok((q_mat, r_mat))
}

///|
/// Internal one-sided Hestenes-Jacobi SVD for a matrix B of shape m x n (m >= n).
fn jacobi_svd_tall(b_in : DenseMatrix) -> Result[SvdResult, DmdError] {
  let m = b_in.rows
  let n = b_in.cols
  let b = b_in.clone()
  let v = DenseMatrix::identity(n)
  let max_sweeps = 64
  let tol = 1.0e-14
  for _sweep = 0; _sweep < max_sweeps; _sweep = _sweep + 1 {
    let mut converged = true
    for p = 0; p < n - 1; p = p + 1 {
      for q = p + 1; q < n; q = q + 1 {
        let mut app = 0.0
        let mut aqq = 0.0
        let mut apq = 0.0
        for i = 0; i < m; i = i + 1 {
          let bp = b.get(i, p)
          let bq = b.get(i, q)
          app = app + bp * bp
          aqq = aqq + bq * bq
          apq = apq + bp * bq
        }
        let denom = (app * aqq).sqrt()
        if denom <= 1.0e-300 || apq.abs() <= tol * denom {
          continue
        }
        converged = false
        let tau = (aqq - app) / (2.0 * apq)
        let t = if tau >= 0.0 {
          1.0 / (tau + (1.0 + tau * tau).sqrt())
        } else {
          -1.0 / (-tau + (1.0 + tau * tau).sqrt())
        }
        let c = 1.0 / (1.0 + t * t).sqrt()
        let s = c * t
        for i = 0; i < m; i = i + 1 {
          let bp = b.get(i, p)
          let bq = b.get(i, q)
          b.set(i, p, c * bp - s * bq)
          b.set(i, q, s * bp + c * bq)
        }
        for i = 0; i < n; i = i + 1 {
          let vp = v.get(i, p)
          let vq = v.get(i, q)
          v.set(i, p, c * vp - s * vq)
          v.set(i, q, s * vp + c * vq)
        }
      }
    }
    if converged {
      break
    }
  }
  // Compute singular values as column norms of B
  let sigmas = Array::make(n, 0.0)
  let order = Array::make(n, 0)
  for j = 0; j < n; j = j + 1 {
    let mut sum_sq = 0.0
    for i = 0; i < m; i = i + 1 {
      let val = b.get(i, j)
      sum_sq = sum_sq + val * val
    }
    sigmas[j] = sum_sq.sqrt()
    order[j] = j
  }
  // Insertion sort descending by singular value
  for i = 1; i < n; i = i + 1 {
    let key = order[i]
    let key_s = sigmas[key]
    let mut j = i - 1
    while j >= 0 && sigmas[order[j]] < key_s {
      order[j + 1] = order[j]
      j = j - 1
    }
    order[j + 1] = key
  }
  let s_sorted = Array::make(n, 0.0)
  let u_sorted = DenseMatrix::zeros(m, n)
  let v_sorted = DenseMatrix::zeros(n, n)
  let s_max = if n > 0 { sigmas[order[0]] } else { 0.0 }
  let zero_tol = s_max * 1.0e-14
  let mut valid_cols = 0
  for col_idx = 0; col_idx < n; col_idx = col_idx + 1 {
    let src = order[col_idx]
    let sigma = sigmas[src]
    s_sorted[col_idx] = sigma
    for i = 0; i < n; i = i + 1 {
      v_sorted.set(i, col_idx, v.get(i, src))
    }
    if sigma > zero_tol && sigma > 0.0 {
      for i = 0; i < m; i = i + 1 {
        u_sorted.set(i, col_idx, b.get(i, src) / sigma)
      }
      valid_cols = valid_cols + 1
    }
  }
  // Complete any zero-singular-value columns of U via Modified Gram-Schmidt
  for col_idx = valid_cols; col_idx < n; col_idx = col_idx + 1 {
    let mut found = false
    for cand = 0; cand < m; cand = cand + 1 {
      if found {
        break
      }
      let vec = Array::make(m, 0.0)
      vec[cand] = 1.0
      for prev = 0; prev < col_idx; prev = prev + 1 {
        let mut dot = 0.0
        for i = 0; i < m; i = i + 1 {
          dot = dot + u_sorted.get(i, prev) * vec[i]
        }
        for i = 0; i < m; i = i + 1 {
          vec[i] = vec[i] - dot * u_sorted.get(i, prev)
        }
      }
      let mut norm_sq = 0.0
      for i = 0; i < m; i = i + 1 {
        norm_sq = norm_sq + vec[i] * vec[i]
      }
      let norm = norm_sq.sqrt()
      if norm > 1.0e-8 {
        for i = 0; i < m; i = i + 1 {
          u_sorted.set(i, col_idx, vec[i] / norm)
        }
        found = true
      }
    }
  }
  Ok({ u: u_sorted, s: s_sorted, v: v_sorted, })
}

///|
/// Economy Singular Value Decomposition A = U * diag(S) * V^T for any real m x n matrix.
/// Uses Householder QR pre-reduction when m > n (or n > m via transpose) followed by
/// one-sided Hestenes-Jacobi SVD for high relative accuracy.
pub fn svd_economy(a : DenseMatrix) -> Result[SvdResult, DmdError] {
  if a.rows <= 0 || a.cols <= 0 {
    return Err(DimensionMismatch("SVD requires a non-empty matrix"))
  }
  if !a.is_finite() {
    return Err(NumericalOverflow("SVD input contains non-finite entries"))
  }
  if a.rows < a.cols {
    let at = a.transpose()
    match svd_economy(at) {
      Ok(res) => Ok({ u: res.v, s: res.s, v: res.u, })
      Err(e) => Err(e)
    }
  } else if a.rows > a.cols * 2 && a.cols > 1 {
    // Tall matrix acceleration: A = Q * R, SVD(R) = U_r * S * V^T => U = Q * U_r
    let (q_mat, r_mat) = match householder_qr(a) {
      Ok(qr) => qr
      Err(e) => return Err(e)
    }
    let r_svd = match jacobi_svd_tall(r_mat) {
      Ok(s) => s
      Err(e) => return Err(e)
    }
    let u_full = match q_mat.matmul(r_svd.u) {
      Ok(u) => u
      Err(e) => return Err(e)
    }
    Ok({ u: u_full, s: r_svd.s, v: r_svd.v, })
  } else {
    jacobi_svd_tall(a)
  }
}

///|
/// Gavish & Donoho (2014) optimal hard threshold coefficient omega(beta)
/// for unknown noise level (IEEE Trans. Info. Theory, Eq. (4) & (11)).
pub fn gavish_donoho_omega(beta : Double) -> Double {
  0.56 * beta * beta * beta - 0.95 * beta * beta + 1.82 * beta + 1.43
}

///|
/// Compute Gavish-Donoho optimal truncation rank for singular values `s`
/// from an m x n matrix.
pub fn gavish_donoho_rank(
  s : Array[Double],
  rows : Int32,
  cols : Int32,
) -> Int32 {
  let k = s.length()
  if k == 0 {
    return 0
  }
  if k == 1 {
    return if s[0] > 0.0 { 1 } else { 0 }
  }
  let s_max = s[0]
  if s_max <= 0.0 {
    return 0
  }
  // Collect positive singular values above numerical noise floor for median
  let min_dim = if rows < cols { rows } else { cols }
  let max_dim = if rows > cols { rows } else { cols }
  let beta = min_dim.to_double() / max_dim.to_double()
  let omega = gavish_donoho_omega(beta)
  // s is already sorted descending; median is at middle index
  let med = if k % 2 == 1 { s[k / 2] } else { 0.5 * (s[k / 2 - 1] + s[k / 2]) }
  let tau = if med > 1.0e-13 * s_max {
    omega * med
  } else {
    // Low-rank noiseless matrix where median singular value is ~0:
    // retain all numerically nonzero modes above 1e-10 * s_max
    1.0e-10 * s_max
  }
  let mut rank = 0
  for i = 0; i < k; i = i + 1 {
    if s[i] > tau {
      rank = rank + 1
    }
  }
  if rank == 0 && s_max > 0.0 {
    1
  } else {
    rank
  }
}

///|
/// Select truncation rank r from singular values according to `SvdRank`.
pub fn select_svd_rank(
  s : Array[Double],
  rows : Int32,
  cols : Int32,
  strategy : SvdRank,
) -> Result[Int32, DmdError] {
  let k = s.length()
  if k == 0 {
    return Err(RankDeficient("empty singular value spectrum"))
  }
  let s_max = s[0]
  if s_max <= 1.0e-15 {
    return Err(RankDeficient("all singular values are zero"))
  }
  // Maximum numerical rank
  let mut num_rank = 0
  for i = 0; i < k; i = i + 1 {
    if s[i] > 1.0e-13 * s_max {
      num_rank = num_rank + 1
    }
  }
  if num_rank == 0 {
    return Err(RankDeficient("numerical rank is zero"))
  }
  match strategy {
    Full => Ok(num_rank)
    Fixed(req) => {
      if req <= 0 || req > k {
        return Err(
          InvalidInput(
            "requested svd_rank=" +
            req.to_string() +
            " outside valid range 1.." +
            k.to_string(),
          ),
        )
      }
      let effective = if req > num_rank { num_rank } else { req }
      Ok(effective)
    }
    Energy(threshold) => {
      if threshold <= 0.0 || threshold > 1.0 || !threshold.is_finite() {
        return Err(InvalidInput("energy rank threshold must lie in (0, 1]"))
      }
      let mut total_e = 0.0
      for i = 0; i < num_rank; i = i + 1 {
        total_e = total_e + s[i] * s[i]
      }
      let mut acc = 0.0
      let mut r = 0
      for i = 0; i < num_rank; i = i + 1 {
        acc = acc + s[i] * s[i]
        r = r + 1
        if acc >= threshold * total_e {
          break
        }
      }
      Ok(r)
    }
    OptimalGavishDonoho => {
      let gd = gavish_donoho_rank(s, rows, cols)
      let effective = if gd > num_rank {
        num_rank
      } else if gd < 1 {
        1
      } else {
        gd
      }
      Ok(effective)
    }
  }
}

///|
/// Solve real least-squares min_x ||A x - b||_2 (with optional ridge alpha >= 0)
/// via economy SVD or regularized normal equations.
pub fn solve_real_lstsq_ridge(
  a : DenseMatrix,
  b : Array[Double],
  alpha : Double,
) -> Result[Array[Double], DmdError] {
  if a.rows != b.length() {
    return Err(DimensionMismatch("real least-squares row mismatch"))
  }
  if alpha < 0.0 || !alpha.is_finite() {
    return Err(
      InvalidInput("ridge regularization alpha must be finite and >= 0"),
    )
  }
  let svd = match svd_economy(a) {
    Ok(s) => s
    Err(e) => return Err(e)
  }
  let k = svd.s.length()
  let n = a.cols
  let m = a.rows
  // Compute U^T b
  let utb = Array::make(k, 0.0)
  for j = 0; j < k; j = j + 1 {
    let mut dot = 0.0
    for i = 0; i < m; i = i + 1 {
      dot = dot + svd.u.get(i, j) * b[i]
    }
    utb[j] = dot
  }
  let s_max = if k > 0 { svd.s[0] } else { 0.0 }
  let cutoff = s_max * 1.0e-13
  let scaled = Array::make(k, 0.0)
  for j = 0; j < k; j = j + 1 {
    let sj = svd.s[j]
    if alpha > 0.0 {
      scaled[j] = sj * utb[j] / (sj * sj + alpha)
    } else if sj > cutoff {
      scaled[j] = utb[j] / sj
    } else {
      scaled[j] = 0.0
    }
  }
  let x = Array::make(n, 0.0)
  for i = 0; i < n; i = i + 1 {
    let mut acc = 0.0
    for j = 0; j < k; j = j + 1 {
      acc = acc + svd.v.get(i, j) * scaled[j]
    }
    x[i] = acc
  }
  Ok(x)
}

///|
/// Apply a 2x2 Givens similarity transform G^T * T * G at indices (p, p+1)
/// across the full matrix T and accumulate Z <- Z * G.
fn apply_schur_givens(
  t : DenseMatrix,
  z : DenseMatrix,
  p : Int32,
  cs : Double,
  sn : Double,
) -> Unit {
  let n = t.rows
  // Left multiply rows p, p+1 across columns p..n-1
  for j = p; j < n; j = j + 1 {
    let tp = t.get(p, j)
    let tq = t.get(p + 1, j)
    t.set(p, j, cs * tp + sn * tq)
    t.set(p + 1, j, -sn * tp + cs * tq)
  }
  // Right multiply columns p, p+1 across rows 0..p+1
  for i = 0; i <= p + 1; i = i + 1 {
    let tp = t.get(i, p)
    let tq = t.get(i, p + 1)
    t.set(i, p, cs * tp + sn * tq)
    t.set(i, p + 1, -sn * tp + cs * tq)
  }
  // Accumulate orthogonal Schur vectors Z
  for i = 0; i < n; i = i + 1 {
    let zp = z.get(i, p)
    let zq = z.get(i, p + 1)
    z.set(i, p, cs * zp + sn * zq)
    z.set(i, p + 1, -sn * zp + cs * zq)
  }
}

///|
/// Standardize a converged 2x2 diagonal block at (p, p+1) into canonical real Schur form:
/// - If eigenvalues are real: upper-triangular with T[p+1, p] == 0.
/// - If eigenvalues are complex conjugate: T[p, p] == T[p+1, p+1] and T[p, p+1] * T[p+1, p] < 0.
fn standardize_2x2_block(t : DenseMatrix, z : DenseMatrix, p : Int32) -> Unit {
  let a = t.get(p, p)
  let b = t.get(p, p + 1)
  let c = t.get(p + 1, p)
  let d = t.get(p + 1, p + 1)
  if c.abs() <= EPS_MACHINE * (a.abs() + d.abs() + b.abs()) {
    t.set(p + 1, p, 0.0)
    return
  }
  if b.abs() <= EPS_MACHINE * (a.abs() + d.abs() + c.abs()) {
    // 90-degree swap makes it upper-triangular
    apply_schur_givens(t, z, p, 0.0, 1.0)
    t.set(p + 1, p, 0.0)
    return
  }
  let half_diff = 0.5 * (a - d)
  let disc = half_diff * half_diff + b * c
  if disc >= 0.0 {
    // Two real eigenvalues: compute eigenvector of dominant root and triangularize
    let root = disc.sqrt()
    let lam1 = if half_diff >= 0.0 {
      0.5 * (a + d) + root
    } else {
      0.5 * (a + d) - root
    }
    let r00 = a - lam1
    let r11 = d - lam1
    let norm0 = @math.hypot(r00, b)
    let norm1 = @math.hypot(c, r11)
    let (vx, vy) = if norm0 >= norm1 { (b, -r00) } else { (-r11, c) }
    let vnorm = @math.hypot(vx, vy)
    if vnorm > 0.0 {
      apply_schur_givens(t, z, p, vx / vnorm, vy / vnorm)
      t.set(p + 1, p, 0.0)
    }
  } else {
    // Complex conjugate pair: rotate so diagonal entries become equal
    let two_theta = @math.atan2(-(a - d), b + c)
    let theta = 0.5 * two_theta
    apply_schur_givens(t, z, p, @math.cos(theta), @math.sin(theta))
    let avg = 0.5 * (t.get(p, p) + t.get(p + 1, p + 1))
    t.set(p, p, avg)
    t.set(p + 1, p + 1, avg)
  }
}

///|
/// Reduce square real matrix A to upper Hessenberg form H = Q^T * A * Q.
fn hessenberg_reduce(a : DenseMatrix) -> (DenseMatrix, DenseMatrix) {
  let n = a.rows
  let h = a.clone()
  let q = DenseMatrix::identity(n)
  if n <= 2 {
    return (h, q)
  }
  for k = 0; k < n - 2; k = k + 1 {
    let len = n - k - 1
    let mut scale = 0.0
    for i = 0; i < len; i = i + 1 {
      let v = h.get(k + 1 + i, k).abs()
      if v > scale {
        scale = v
      }
    }
    if scale == 0.0 {
      continue
    }
    let mut sum_sq = 0.0
    for i = 0; i < len; i = i + 1 {
      let s = h.get(k + 1 + i, k) / scale
      sum_sq = sum_sq + s * s
    }
    let norm = scale * sum_sq.sqrt()
    let x0 = h.get(k + 1, k)
    let sign = if x0 >= 0.0 { 1.0 } else { -1.0 }
    let v = Array::make(len, 0.0)
    v[0] = x0 + sign * norm
    for i = 1; i < len; i = i + 1 {
      v[i] = h.get(k + 1 + i, k)
    }
    let mut v_sq = 0.0
    for i = 0; i < len; i = i + 1 {
      v_sq = v_sq + v[i] * v[i]
    }
    if v_sq <= 0.0 {
      continue
    }
    let beta = 2.0 / v_sq
    // Left update H[k+1..n-1, k..n-1]
    for j = k; j < n; j = j + 1 {
      let mut dot = 0.0
      for i = 0; i < len; i = i + 1 {
        dot = dot + v[i] * h.get(k + 1 + i, j)
      }
      let f = beta * dot
      for i = 0; i < len; i = i + 1 {
        h.set(k + 1 + i, j, h.get(k + 1 + i, j) - f * v[i])
      }
    }
    for i = k + 2; i < n; i = i + 1 {
      h.set(i, k, 0.0)
    }
    // Right update H[0..n-1, k+1..n-1]
    for i = 0; i < n; i = i + 1 {
      let mut dot = 0.0
      for j = 0; j < len; j = j + 1 {
        dot = dot + h.get(i, k + 1 + j) * v[j]
      }
      let f = beta * dot
      for j = 0; j < len; j = j + 1 {
        h.set(i, k + 1 + j, h.get(i, k + 1 + j) - f * v[j])
      }
    }
    // Accumulate Q[0..n-1, k+1..n-1]
    for i = 0; i < n; i = i + 1 {
      let mut dot = 0.0
      for j = 0; j < len; j = j + 1 {
        dot = dot + q.get(i, k + 1 + j) * v[j]
      }
      let f = beta * dot
      for j = 0; j < len; j = j + 1 {
        q.set(i, k + 1 + j, q.get(i, k + 1 + j) - f * v[j])
      }
    }
  }
  (h, q)
}

///|
/// Compute canonical Real Schur decomposition A = Z * T * Z^T using
/// Francis implicit double-shift QR iteration.
pub fn real_schur(
  a : DenseMatrix,
) -> Result[(DenseMatrix, DenseMatrix), DmdError] {
  if a.rows != a.cols || a.rows <= 0 {
    return Err(
      DimensionMismatch("real_schur requires a non-empty square matrix"),
    )
  }
  if !a.is_finite() {
    return Err(NumericalOverflow("real_schur input has non-finite values"))
  }
  let n = a.rows
  if n == 1 {
    return Ok((a.clone(), DenseMatrix::identity(1)))
  }
  let (t, z) = hessenberg_reduce(a)
  let norm_a = a.frobenius_norm()
  let eps = EPS_MACHINE
  let mut u = n - 1
  let mut iter_block = 0
  let mut total_iters = 0
  let max_total_iters = 80 * n + 200
  while u >= 0 {
    if total_iters > max_total_iters {
      return Err(
        ConvergenceError(
          "Francis QR failed to converge after " +
          total_iters.to_string() +
          " iterations",
        ),
      )
    }
    // Find largest l <= u where T[l, l-1] is negligible
    let mut l = u
    while l > 0 {
      let mut tst = t.get(l - 1, l - 1).abs() + t.get(l, l).abs()
      if tst == 0.0 {
        tst = norm_a
      }
      if t.get(l, l - 1).abs() <= eps * tst {
        t.set(l, l - 1, 0.0)
        break
      }
      l = l - 1
    }
    if l == u {
      // 1x1 block converged
      u = u - 1
      iter_block = 0
    } else if l == u - 1 {
      // 2x2 block converged; standardize into canonical Schur form
      standardize_2x2_block(t, z, l)
      u = u - 2
      iter_block = 0
    } else {
      // Francis implicit double-shift QR step on active submatrix [l..u]
      iter_block = iter_block + 1
      total_iters = total_iters + 1
      let (shift_s, shift_t) = if iter_block % 10 == 0 {
        // Ad-hoc exceptional shift to break cyclic symmetries
        let y = t.get(u, u - 1).abs() + t.get(u - 1, u - 2).abs()
        let bump = if y == 0.0 { 1.0 } else { y }
        if iter_block % 20 == 0 {
          (1.85 * bump, 0.875 * bump * bump)
        } else {
          (1.5 * bump, bump * bump)
        }
      } else {
        // Standard Wilkinson double shift from trailing 2x2 block
        let a11 = t.get(u - 1, u - 1)
        let a12 = t.get(u - 1, u)
        let a21 = t.get(u, u - 1)
        let a22 = t.get(u, u)
        (a11 + a22, a11 * a22 - a12 * a21)
      }
      // Lookback for smallest starting row m in [l..u-2]
      let mut m = u - 2
      let mut p_val = 0.0
      let mut q_val = 0.0
      let mut r_val = 0.0
      while m >= l {
        let h00 = t.get(m, m)
        let h11 = t.get(m + 1, m + 1)
        let h01 = t.get(m, m + 1)
        let h10 = t.get(m + 1, m)
        let h21 = t.get(m + 2, m + 1)
        let mut p0 = h00 * (h00 - shift_s) + shift_t + h01 * h10
        let mut q0 = h10 * (h00 + h11 - shift_s)
        let mut r0 = h10 * h21
        let sc = p0.abs() + q0.abs() + r0.abs()
        if sc > 0.0 {
          p0 = p0 / sc
          q0 = q0 / sc
          r0 = r0 / sc
        }
        p_val = p0
        q_val = q0
        r_val = r0
        if m == l {
          break
        }
        let lhs = t.get(m, m - 1).abs() * (q0.abs() + r0.abs())
        let rhs = eps *
          p0.abs() *
          (t.get(m - 1, m - 1).abs() + h00.abs() + h11.abs())
        if lhs <= rhs {
          break
        }
        m = m - 1
      }
      // Bulge chasing from k = m to u - 1
      for k = m; k <= u - 1; k = k + 1 {
        let has_three = k + 2 <= u
        if k > m {
          p_val = t.get(k, k - 1)
          q_val = t.get(k + 1, k - 1)
          r_val = if has_three { t.get(k + 2, k - 1) } else { 0.0 }
        }
        let scale = p_val.abs() + q_val.abs() + r_val.abs()
        if scale == 0.0 {
          continue
        }
        let ps = p_val / scale
        let qs = q_val / scale
        let rs = if has_three { r_val / scale } else { 0.0 }
        let norm_s = (ps * ps + qs * qs + rs * rs).sqrt()
        let sigma = if ps >= 0.0 { norm_s } else { -norm_s }
        let v0 = ps + sigma
        let v1 = qs
        let v2 = rs
        let v_sq = v0 * v0 + v1 * v1 + v2 * v2
        if v_sq <= 0.0 {
          continue
        }
        let beta = 2.0 / v_sq
        if k > m {
          t.set(k, k - 1, -sigma * scale)
          t.set(k + 1, k - 1, 0.0)
          if has_three {
            t.set(k + 2, k - 1, 0.0)
          }
        }
        // Left multiply rows k..k+(2 or 1) across columns k..n-1
        let col_start = if k > l { k } else { l }
        for j = col_start; j < n; j = j + 1 {
          let mut dot = v0 * t.get(k, j) + v1 * t.get(k + 1, j)
          if has_three {
            dot = dot + v2 * t.get(k + 2, j)
          }
          let f = beta * dot
          t.set(k, j, t.get(k, j) - f * v0)
          t.set(k + 1, j, t.get(k + 1, j) - f * v1)
          if has_three {
            t.set(k + 2, j, t.get(k + 2, j) - f * v2)
          }
        }
        // Right multiply columns k..k+(2 or 1) across rows 0..min(k+3, u)
        let row_end = if k + 3 < u { k + 3 } else { u }
        for i = 0; i <= row_end; i = i + 1 {
          let mut dot = v0 * t.get(i, k) + v1 * t.get(i, k + 1)
          if has_three {
            dot = dot + v2 * t.get(i, k + 2)
          }
          let f = beta * dot
          t.set(i, k, t.get(i, k) - f * v0)
          t.set(i, k + 1, t.get(i, k + 1) - f * v1)
          if has_three {
            t.set(i, k + 2, t.get(i, k + 2) - f * v2)
          }
        }
        // Accumulate orthogonal Schur vectors Z[0..n-1, k..k+(2 or 1)]
        for i = 0; i < n; i = i + 1 {
          let mut dot = v0 * z.get(i, k) + v1 * z.get(i, k + 1)
          if has_three {
            dot = dot + v2 * z.get(i, k + 2)
          }
          let f = beta * dot
          z.set(i, k, z.get(i, k) - f * v0)
          z.set(i, k + 1, z.get(i, k + 1) - f * v1)
          if has_three {
            z.set(i, k + 2, z.get(i, k + 2) - f * v2)
          }
        }
      }
      // Clean negligible strict lower entries below subdiagonal
      for i = l + 2; i <= u; i = i + 1 {
        t.set(i, i - 2, 0.0)
        if i >= l + 3 {
          t.set(i, i - 3, 0.0)
        }
      }
    }
  }
  Ok((t, z))
}

///|
/// Solve 2x2 complex linear system [[a00, a01], [a10, a11]] * [x0, x1] = [b0, b1]
/// with partial pivoting and safe small-pivot regularization.
fn solve_2x2_complex(
  a00 : Complex,
  a01 : Complex,
  a10 : Complex,
  a11 : Complex,
  b0 : Complex,
  b1 : Complex,
  smin : Double,
) -> (Complex, Complex) {
  let det = a00.mul(a11).sub(a01.mul(a10))
  let det_abs = det.abs()
  let safe_det = if det_abs < smin * smin {
    Complex::from_real(smin * smin)
  } else {
    det
  }
  let num0 = b0.mul(a11).sub(a01.mul(b1))
  let num1 = a00.mul(b1).sub(b0.mul(a10))
  let x0 = match num0.div(safe_det) {
    Ok(v) => v
    Err(_e) => Complex::zero()
  }
  let x1 = match num1.div(safe_det) {
    Ok(v) => v
    Err(_e) => Complex::zero()
  }
  (x0, x1)
}

///|
/// Compute all eigenvalues and right eigenvectors of a real non-symmetric matrix A
/// via Francis double-shift real Schur decomposition and triangular back-substitution (TREVC).
pub fn eig_real(a : DenseMatrix) -> Result[EigResult, DmdError] {
  let (t, z) = match real_schur(a) {
    Ok(pair) => pair
    Err(e) => return Err(e)
  }
  let n = a.rows
  let norm_t = t.frobenius_norm()
  let smin = if norm_t > 0.0 { norm_t * 1.0e-15 } else { 1.0e-15 }
  // Identify diagonal blocks: block_size[i] = 1 for 1x1, 2 for start of 2x2, 0 for second row of 2x2
  let block_size = Array::make(n, 1)
  let mut idx = 0
  while idx < n {
    if idx + 1 < n && t.get(idx + 1, idx).abs() > 0.0 {
      block_size[idx] = 2
      block_size[idx + 1] = 0
      idx = idx + 2
    } else {
      block_size[idx] = 1
      idx = idx + 1
    }
  }
  let values : Array[Complex] = []
  let vectors = ComplexMatrix::zeros(n, n)
  let mut col = 0
  let mut blk = 0
  while blk < n {
    if block_size[blk] == 1 {
      let lam = Complex::from_real(t.get(blk, blk))
      let v = Array::make(n, Complex::zero())
      v[blk] = Complex::one()
      let mut i = blk - 1
      while i >= 0 {
        if block_size[i] == 1 {
          let mut rhs = Complex::zero()
          for j = i + 1; j <= blk; j = j + 1 {
            rhs = rhs.sub(v[j].scale(t.get(i, j)))
          }
          let diag = t.get(i, i) - lam.re
          let denom = if diag.abs() < smin {
            if diag >= 0.0 {
              smin
            } else {
              -smin
            }
          } else {
            diag
          }
          v[i] = rhs.scale(1.0 / denom)
          i = i - 1
        } else {
          // Rows (i-1, i) form a 2x2 block
          let r0 = i - 1
          let r1 = i
          let mut rhs0 = Complex::zero()
          let mut rhs1 = Complex::zero()
          for j = r1 + 1; j <= blk; j = j + 1 {
            rhs0 = rhs0.sub(v[j].scale(t.get(r0, j)))
            rhs1 = rhs1.sub(v[j].scale(t.get(r1, j)))
          }
          let (x0, x1) = solve_2x2_complex(
            Complex::from_real(t.get(r0, r0) - lam.re),
            Complex::from_real(t.get(r0, r1)),
            Complex::from_real(t.get(r1, r0)),
            Complex::from_real(t.get(r1, r1) - lam.re),
            rhs0,
            rhs1,
            smin,
          )
          v[r0] = x0
          v[r1] = x1
          i = i - 2
        }
      }
      // Back-transform w = Z * v and normalize
      let mut norm_sq = 0.0
      let w = Array::make(n, Complex::zero())
      for r = 0; r < n; r = r + 1 {
        let mut acc = Complex::zero()
        for k = 0; k <= blk; k = k + 1 {
          acc = acc.add(v[k].scale(z.get(r, k)))
        }
        w[r] = acc
        norm_sq = norm_sq + acc.abs_sq()
      }
      let norm = norm_sq.sqrt()
      let inv_n = if norm > 0.0 { 1.0 / norm } else { 1.0 }
      values.push(lam)
      for r = 0; r < n; r = r + 1 {
        vectors.set(r, col, w[r].scale(inv_n))
      }
      col = col + 1
      blk = blk + 1
    } else {
      // 2x2 complex conjugate block at rows (blk, blk+1)
      let p = blk
      let q = blk + 1
      let alpha = 0.5 * (t.get(p, p) + t.get(q, q))
      let b01 = t.get(p, q)
      let b10 = t.get(q, p)
      let prod = -b01 * b10
      let beta = if prod > 0.0 { prod.sqrt() } else { 0.0 }
      let lam_pos = Complex::new(alpha, beta)
      let lam_neg = Complex::new(alpha, -beta)
      let v = Array::make(n, Complex::zero())
      if b01.abs() >= b10.abs() {
        v[p] = Complex::from_real(b01)
        v[q] = Complex::new(alpha - t.get(p, p), beta)
      } else {
        v[p] = Complex::new(alpha - t.get(q, q), -beta)
        v[q] = Complex::from_real(b10)
      }
      let mut i = p - 1
      while i >= 0 {
        if block_size[i] == 1 {
          let mut rhs = Complex::zero()
          for j = i + 1; j <= q; j = j + 1 {
            rhs = rhs.sub(v[j].scale(t.get(i, j)))
          }
          let diag = Complex::from_real(t.get(i, i)).sub(lam_pos)
          let safe_d = if diag.abs() < smin {
            Complex::from_real(smin)
          } else {
            diag
          }
          v[i] = match rhs.div(safe_d) {
            Ok(val) => val
            Err(_e) => Complex::zero()
          }
          i = i - 1
        } else {
          let r0 = i - 1
          let r1 = i
          let mut rhs0 = Complex::zero()
          let mut rhs1 = Complex::zero()
          for j = r1 + 1; j <= q; j = j + 1 {
            rhs0 = rhs0.sub(v[j].scale(t.get(r0, j)))
            rhs1 = rhs1.sub(v[j].scale(t.get(r1, j)))
          }
          let (x0, x1) = solve_2x2_complex(
            Complex::from_real(t.get(r0, r0)).sub(lam_pos),
            Complex::from_real(t.get(r0, r1)),
            Complex::from_real(t.get(r1, r0)),
            Complex::from_real(t.get(r1, r1)).sub(lam_pos),
            rhs0,
            rhs1,
            smin,
          )
          v[r0] = x0
          v[r1] = x1
          i = i - 2
        }
      }
      // Back-transform w = Z * v and normalize; emit (lam_pos, w) and (lam_neg, conj(w))
      let mut norm_sq = 0.0
      let w = Array::make(n, Complex::zero())
      for r = 0; r < n; r = r + 1 {
        let mut acc = Complex::zero()
        for k = 0; k <= q; k = k + 1 {
          acc = acc.add(v[k].scale(z.get(r, k)))
        }
        w[r] = acc
        norm_sq = norm_sq + acc.abs_sq()
      }
      let norm = norm_sq.sqrt()
      let inv_n = if norm > 0.0 { 1.0 / norm } else { 1.0 }
      values.push(lam_pos)
      values.push(lam_neg)
      for r = 0; r < n; r = r + 1 {
        let wn = w[r].scale(inv_n)
        vectors.set(r, col, wn)
        vectors.set(r, col + 1, wn.conj())
      }
      col = col + 2
      blk = blk + 2
    }
  }
  Ok({ values, vectors, schur_t: t, schur_z: z, })
}

///|
/// Phase-aligned real matrix square root S = M^(1/2) such that S * S = M,
/// choosing each eigenvalue square-root sign to align with the reference operator `ref_op`
/// (ensuring accurate Forward-Backward DMD even for high-frequency left-half-plane modes).
pub fn matrix_sqrt_aligned(
  m : DenseMatrix,
  ref_op : DenseMatrix,
) -> Result[DenseMatrix, DmdError] {
  if m.rows != m.cols || ref_op.rows != m.rows || ref_op.cols != m.cols {
    return Err(
      DimensionMismatch("matrix_sqrt_aligned requires matching square matrices"),
    )
  }
  let n = m.rows
  let eig = match eig_real(m) {
    Ok(e) => e
    Err(err) => return Err(err)
  }
  let w = eig.vectors
  match invert_complex_matrix(w) {
    Ok(w_inv) => {
      let ref_c = ComplexMatrix::from_real(ref_op)
      let diag_sqrt = ComplexMatrix::zeros(n, n)
      for k = 0; k < n; k = k + 1 {
        let mut root = eig.values[k].sqrt()
        // Rayleigh quotient q = (w_k^H * ref_op * w_k) / (w_k^H * w_k)
        let wk = w.col(k)
        let mut num = Complex::zero()
        let mut den = 0.0
        for i = 0; i < n; i = i + 1 {
          let mut rw_i = Complex::zero()
          for j = 0; j < n; j = j + 1 {
            rw_i = rw_i.add(ref_c.get(i, j).mul(wk[j]))
          }
          num = num.add(wk[i].conj().mul(rw_i))
          den = den + wk[i].abs_sq()
        }
        if den > 0.0 {
          let rayleigh = num.scale(1.0 / den)
          let d_pos = root.sub(rayleigh).abs()
          let d_neg = root.neg().sub(rayleigh).abs()
          if d_neg < d_pos {
            root = root.neg()
          }
        }
        diag_sqrt.set(k, k, root)
      }
      let wd = match w.matmul(diag_sqrt) {
        Ok(res) => res
        Err(err) => return Err(err)
      }
      let s_complex = match wd.matmul(w_inv) {
        Ok(res) => res
        Err(err) => return Err(err)
      }
      let out = DenseMatrix::zeros(n, n)
      for i = 0; i < n; i = i + 1 {
        for j = 0; j < n; j = j + 1 {
          out.set(i, j, s_complex.get(i, j).re)
        }
      }
      Ok(out)
    }
    Err(_inv_err) => {
      // Fallback for defective/near-defective M: Denman-Beavers iteration initialized with M
      let mut y = m.clone()
      let mut z_mat = DenseMatrix::identity(n)
      for _iter = 0; _iter < 40; _iter = _iter + 1 {
        let y_inv = match invert_real_matrix(y) {
          Ok(v) => v
          Err(err) => return Err(err)
        }
        let z_inv = match invert_real_matrix(z_mat) {
          Ok(v) => v
          Err(err) => return Err(err)
        }
        let y_next = DenseMatrix::zeros(n, n)
        let z_next = DenseMatrix::zeros(n, n)
        let mut diff_sq = 0.0
        for i = 0; i < y.data.length(); i = i + 1 {
          let yn = 0.5 * (y.data[i] + z_inv.data[i])
          let zn = 0.5 * (z_mat.data[i] + y_inv.data[i])
          let d = yn - y.data[i]
          diff_sq = diff_sq + d * d
          y_next.data[i] = yn
          z_next.data[i] = zn
        }
        y = y_next
        z_mat = z_next
        if diff_sq.sqrt() <= 1.0e-13 * (1.0 + y.frobenius_norm()) {
          break
        }
      }
      Ok(y)
    }
  }
}

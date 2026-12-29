///|
pub fn Complex::new(re : Double, im : Double) -> Complex {
  { re, im, }
}

///|
pub fn Complex::zero() -> Complex {
  { re: 0.0, im: 0.0, }
}

///|
pub fn Complex::one() -> Complex {
  { re: 1.0, im: 0.0, }
}

///|
pub fn Complex::from_real(re : Double) -> Complex {
  { re, im: 0.0, }
}

///|
pub fn Complex::add(self : Complex, other : Complex) -> Complex {
  { re: self.re + other.re, im: self.im + other.im, }
}

///|
pub fn Complex::sub(self : Complex, other : Complex) -> Complex {
  { re: self.re - other.re, im: self.im - other.im, }
}

///|
pub fn Complex::neg(self : Complex) -> Complex {
  { re: -self.re, im: -self.im, }
}

///|
pub fn Complex::scale(self : Complex, s : Double) -> Complex {
  { re: self.re * s, im: self.im * s, }
}

///|
pub fn Complex::mul(self : Complex, other : Complex) -> Complex {
  {
    re: self.re * other.re - self.im * other.im,
    im: self.re * other.im + self.im * other.re,
  }
}

///|
pub fn Complex::conj(self : Complex) -> Complex {
  { re: self.re, im: -self.im, }
}

///|
pub fn Complex::abs(self : Complex) -> Double {
  @math.hypot(self.re, self.im)
}

///|
pub fn Complex::abs_sq(self : Complex) -> Double {
  self.re * self.re + self.im * self.im
}

///|
pub fn Complex::arg(self : Complex) -> Double {
  @math.atan2(self.im, self.re)
}

///|
pub fn Complex::is_finite(self : Complex) -> Bool {
  self.re.is_finite() && self.im.is_finite()
}

///|
/// Overflow-safe complex division (Smith's formula).
pub fn Complex::div(
  self : Complex,
  other : Complex,
) -> Result[Complex, DmdError] {
  let ar = other.re.abs()
  let ai = other.im.abs()
  if ar == 0.0 && ai == 0.0 {
    return Err(SingularMatrix("complex division by zero"))
  }
  if ar >= ai {
    let r = other.im / other.re
    let denom = other.re + other.im * r
    Ok({
      re: (self.re + self.im * r) / denom,
      im: (self.im - self.re * r) / denom,
    })
  } else {
    let r = other.re / other.im
    let denom = other.im + other.re * r
    Ok({
      re: (self.re * r + self.im) / denom,
      im: (self.im * r - self.re) / denom,
    })
  }
}

///|
/// Principal complex natural logarithm ln(z) = ln(|z|) + i * arg(z).
pub fn Complex::ln(self : Complex) -> Result[Complex, DmdError] {
  let r = self.abs()
  if r <= 0.0 || !r.is_finite() {
    return Err(
      NumericalOverflow("complex logarithm of zero or non-finite value"),
    )
  }
  Ok({ re: @math.ln(r), im: @math.atan2(self.im, self.re), })
}

///|
/// Complex exponential exp(a + bi) = exp(a) * (cos(b) + i sin(b)).
pub fn Complex::exp(self : Complex) -> Complex {
  let ea = @math.exp(self.re)
  { re: ea * @math.cos(self.im), im: ea * @math.sin(self.im), }
}

///|
/// Principal complex square root with Re(sqrt(z)) >= 0.
pub fn Complex::sqrt(self : Complex) -> Complex {
  let r = self.abs()
  if r == 0.0 {
    return Complex::zero()
  }
  if self.re >= 0.0 {
    let u = ((r + self.re) * 0.5).sqrt()
    let v = if u > 0.0 { self.im / (2.0 * u) } else { 0.0 }
    { re: u, im: v, }
  } else {
    let v_abs = ((r - self.re) * 0.5).sqrt()
    let v = if self.im < 0.0 { -v_abs } else { v_abs }
    let u = if v_abs > 0.0 { self.im / (2.0 * v) } else { 0.0 }
    { re: u, im: v, }
  }
}

///|
/// Integer power z^n via binary exponentiation (n >= 0).
pub fn Complex::pow_int(self : Complex, exp : Int32) -> Complex {
  if exp == 0 {
    return Complex::one()
  }
  let mut base = self
  let mut n = exp
  if n < 0 {
    match Complex::one().div(self) {
      Ok(inv) => {
        base = inv
        n = -n
      }
      Err(_) => return Complex::zero()
    }
  }
  let mut acc = Complex::one()
  while n > 0 {
    if n % 2 == 1 {
      acc = acc.mul(base)
    }
    base = base.mul(base)
    n = n / 2
  }
  acc
}

///|
/// Safe constructor for a real dense matrix.
pub fn DenseMatrix::new(
  rows : Int32,
  cols : Int32,
  data : Array[Double],
) -> Result[DenseMatrix, DmdError] {
  if rows <= 0 || cols <= 0 {
    return Err(DimensionMismatch("matrix dimensions must be positive"))
  }
  if data.length() != rows * cols {
    return Err(
      DimensionMismatch(
        "expected " +
        (rows * cols).to_string() +
        " elements, got " +
        data.length().to_string(),
      ),
    )
  }
  for i = 0; i < data.length(); i = i + 1 {
    if !data[i].is_finite() {
      return Err(NumericalOverflow("non-finite value in DenseMatrix"))
    }
  }
  Ok({ rows, cols, data: data.copy(), })
}

///|
pub fn DenseMatrix::zeros(rows : Int32, cols : Int32) -> DenseMatrix {
  let r = if rows < 0 { 0 } else { rows }
  let c = if cols < 0 { 0 } else { cols }
  { rows: r, cols: c, data: Array::make(r * c, 0.0), }
}

///|
pub fn DenseMatrix::identity(n : Int32) -> DenseMatrix {
  let m = DenseMatrix::zeros(n, n)
  for i = 0; i < n; i = i + 1 {
    m.data[i * n + i] = 1.0
  }
  m
}

///|
pub fn DenseMatrix::clone(self : DenseMatrix) -> DenseMatrix {
  { rows: self.rows, cols: self.cols, data: self.data.copy(), }
}

///|
pub fn DenseMatrix::get(self : DenseMatrix, r : Int32, c : Int32) -> Double {
  self.data[r * self.cols + c]
}

///|
pub fn DenseMatrix::set(
  self : DenseMatrix,
  r : Int32,
  c : Int32,
  val : Double,
) -> Unit {
  self.data[r * self.cols + c] = val
}

///|
pub fn DenseMatrix::col(self : DenseMatrix, c : Int32) -> Array[Double] {
  let out = Array::make(self.rows, 0.0)
  for r = 0; r < self.rows; r = r + 1 {
    out[r] = self.data[r * self.cols + c]
  }
  out
}

///|
pub fn DenseMatrix::row(self : DenseMatrix, r : Int32) -> Array[Double] {
  let out = Array::make(self.cols, 0.0)
  let base = r * self.cols
  for c = 0; c < self.cols; c = c + 1 {
    out[c] = self.data[base + c]
  }
  out
}

///|
pub fn DenseMatrix::transpose(self : DenseMatrix) -> DenseMatrix {
  let out = DenseMatrix::zeros(self.cols, self.rows)
  for r = 0; r < self.rows; r = r + 1 {
    let base = r * self.cols
    for c = 0; c < self.cols; c = c + 1 {
      out.data[c * self.rows + r] = self.data[base + c]
    }
  }
  out
}

///|
pub fn DenseMatrix::slice_cols(
  self : DenseMatrix,
  start_col : Int32,
  end_col : Int32,
) -> Result[DenseMatrix, DmdError] {
  if start_col < 0 || end_col > self.cols || start_col >= end_col {
    return Err(DimensionMismatch("invalid column slice bounds"))
  }
  let nc = end_col - start_col
  let out = DenseMatrix::zeros(self.rows, nc)
  for r = 0; r < self.rows; r = r + 1 {
    let src_base = r * self.cols + start_col
    let dst_base = r * nc
    for c = 0; c < nc; c = c + 1 {
      out.data[dst_base + c] = self.data[src_base + c]
    }
  }
  Ok(out)
}

///|
pub fn DenseMatrix::slice_rows(
  self : DenseMatrix,
  start_row : Int32,
  end_row : Int32,
) -> Result[DenseMatrix, DmdError] {
  if start_row < 0 || end_row > self.rows || start_row >= end_row {
    return Err(DimensionMismatch("invalid row slice bounds"))
  }
  let nr = end_row - start_row
  let out = DenseMatrix::zeros(nr, self.cols)
  for r = 0; r < nr; r = r + 1 {
    let src_base = (start_row + r) * self.cols
    let dst_base = r * self.cols
    for c = 0; c < self.cols; c = c + 1 {
      out.data[dst_base + c] = self.data[src_base + c]
    }
  }
  Ok(out)
}

///|
pub fn DenseMatrix::matmul(
  self : DenseMatrix,
  other : DenseMatrix,
) -> Result[DenseMatrix, DmdError] {
  if self.cols != other.rows {
    return Err(
      DimensionMismatch(
        "cannot multiply " +
        self.rows.to_string() +
        "x" +
        self.cols.to_string() +
        " by " +
        other.rows.to_string() +
        "x" +
        other.cols.to_string(),
      ),
    )
  }
  let out = DenseMatrix::zeros(self.rows, other.cols)
  for i = 0; i < self.rows; i = i + 1 {
    let a_base = i * self.cols
    let c_base = i * other.cols
    for k = 0; k < self.cols; k = k + 1 {
      let aik = self.data[a_base + k]
      if aik != 0.0 {
        let b_base = k * other.cols
        for j = 0; j < other.cols; j = j + 1 {
          out.data[c_base + j] = out.data[c_base + j] +
            aik * other.data[b_base + j]
        }
      }
    }
  }
  Ok(out)
}

///|
pub fn DenseMatrix::matvec(
  self : DenseMatrix,
  vec : Array[Double],
) -> Result[Array[Double], DmdError] {
  if self.cols != vec.length() {
    return Err(DimensionMismatch("matrix-vector dimension mismatch"))
  }
  let out = Array::make(self.rows, 0.0)
  for i = 0; i < self.rows; i = i + 1 {
    let base = i * self.cols
    let mut acc = 0.0
    for j = 0; j < self.cols; j = j + 1 {
      acc = acc + self.data[base + j] * vec[j]
    }
    out[i] = acc
  }
  Ok(out)
}

///|
pub fn DenseMatrix::add(
  self : DenseMatrix,
  other : DenseMatrix,
) -> Result[DenseMatrix, DmdError] {
  if self.rows != other.rows || self.cols != other.cols {
    return Err(DimensionMismatch("matrix addition dimension mismatch"))
  }
  let out = DenseMatrix::zeros(self.rows, self.cols)
  for i = 0; i < self.data.length(); i = i + 1 {
    out.data[i] = self.data[i] + other.data[i]
  }
  Ok(out)
}

///|
pub fn DenseMatrix::sub(
  self : DenseMatrix,
  other : DenseMatrix,
) -> Result[DenseMatrix, DmdError] {
  if self.rows != other.rows || self.cols != other.cols {
    return Err(DimensionMismatch("matrix subtraction dimension mismatch"))
  }
  let out = DenseMatrix::zeros(self.rows, self.cols)
  for i = 0; i < self.data.length(); i = i + 1 {
    out.data[i] = self.data[i] - other.data[i]
  }
  Ok(out)
}

///|
pub fn DenseMatrix::frobenius_norm(self : DenseMatrix) -> Double {
  let mut max_val = 0.0
  for i = 0; i < self.data.length(); i = i + 1 {
    let v = self.data[i].abs()
    if v > max_val {
      max_val = v
    }
  }
  if max_val == 0.0 {
    return 0.0
  }
  let mut sum_sq = 0.0
  for i = 0; i < self.data.length(); i = i + 1 {
    let scaled = self.data[i] / max_val
    sum_sq = sum_sq + scaled * scaled
  }
  max_val * sum_sq.sqrt()
}

///|
pub fn DenseMatrix::is_finite(self : DenseMatrix) -> Bool {
  for i = 0; i < self.data.length(); i = i + 1 {
    if !self.data[i].is_finite() {
      return false
    }
  }
  true
}

///|
/// Relative Frobenius RMSE ||actual - pred||_F / ||actual||_F.
pub fn relative_frobenius_error(
  actual : DenseMatrix,
  pred : DenseMatrix,
) -> Result[(Double, Double), DmdError] {
  if actual.rows != pred.rows || actual.cols != pred.cols {
    return Err(DimensionMismatch("error comparison matrix mismatch"))
  }
  let mut diff_sq = 0.0
  let mut ref_sq = 0.0
  let mut max_abs = 0.0
  for i = 0; i < actual.data.length(); i = i + 1 {
    let a = actual.data[i]
    let p = pred.data[i]
    if !a.is_finite() || !p.is_finite() {
      return Err(NumericalOverflow("non-finite entry during error computation"))
    }
    let d = a - p
    let ad = d.abs()
    if ad > max_abs {
      max_abs = ad
    }
    diff_sq = diff_sq + d * d
    ref_sq = ref_sq + a * a
  }
  let denom = ref_sq.sqrt()
  let rrmse = if denom > 0.0 { diff_sq.sqrt() / denom } else { diff_sq.sqrt() }
  Ok((rrmse, max_abs))
}

///|
pub fn ComplexMatrix::zeros(rows : Int32, cols : Int32) -> ComplexMatrix {
  let r = if rows < 0 { 0 } else { rows }
  let c = if cols < 0 { 0 } else { cols }
  { rows: r, cols: c, data: Array::make(r * c, Complex::zero()), }
}

///|
pub fn ComplexMatrix::from_real(m : DenseMatrix) -> ComplexMatrix {
  let out = ComplexMatrix::zeros(m.rows, m.cols)
  for i = 0; i < m.data.length(); i = i + 1 {
    out.data[i] = Complex::from_real(m.data[i])
  }
  out
}

///|
pub fn ComplexMatrix::clone(self : ComplexMatrix) -> ComplexMatrix {
  { rows: self.rows, cols: self.cols, data: self.data.copy(), }
}

///|
pub fn ComplexMatrix::get(
  self : ComplexMatrix,
  r : Int32,
  c : Int32,
) -> Complex {
  self.data[r * self.cols + c]
}

///|
pub fn ComplexMatrix::set(
  self : ComplexMatrix,
  r : Int32,
  c : Int32,
  val : Complex,
) -> Unit {
  self.data[r * self.cols + c] = val
}

///|
pub fn ComplexMatrix::col(self : ComplexMatrix, c : Int32) -> Array[Complex] {
  let out = Array::make(self.rows, Complex::zero())
  for r = 0; r < self.rows; r = r + 1 {
    out[r] = self.data[r * self.cols + c]
  }
  out
}

///|
pub fn ComplexMatrix::matmul(
  self : ComplexMatrix,
  other : ComplexMatrix,
) -> Result[ComplexMatrix, DmdError] {
  if self.cols != other.rows {
    return Err(DimensionMismatch("complex matrix multiplication mismatch"))
  }
  let out = ComplexMatrix::zeros(self.rows, other.cols)
  for i = 0; i < self.rows; i = i + 1 {
    let a_base = i * self.cols
    let c_base = i * other.cols
    for k = 0; k < self.cols; k = k + 1 {
      let aik = self.data[a_base + k]
      if aik.re != 0.0 || aik.im != 0.0 {
        let b_base = k * other.cols
        for j = 0; j < other.cols; j = j + 1 {
          out.data[c_base + j] = out.data[c_base + j].add(
            aik.mul(other.data[b_base + j]),
          )
        }
      }
    }
  }
  Ok(out)
}

///|
pub fn ComplexMatrix::matmul_real_left(
  real_a : DenseMatrix,
  complex_b : ComplexMatrix,
) -> Result[ComplexMatrix, DmdError] {
  if real_a.cols != complex_b.rows {
    return Err(DimensionMismatch("real-complex matrix multiplication mismatch"))
  }
  let out = ComplexMatrix::zeros(real_a.rows, complex_b.cols)
  for i = 0; i < real_a.rows; i = i + 1 {
    let a_base = i * real_a.cols
    let c_base = i * complex_b.cols
    for k = 0; k < real_a.cols; k = k + 1 {
      let aik = real_a.data[a_base + k]
      if aik != 0.0 {
        let b_base = k * complex_b.cols
        for j = 0; j < complex_b.cols; j = j + 1 {
          let bkj = complex_b.data[b_base + j]
          let cur = out.data[c_base + j]
          out.data[c_base + j] = {
            re: cur.re + aik * bkj.re,
            im: cur.im + aik * bkj.im,
          }
        }
      }
    }
  }
  Ok(out)
}

///|
/// Solve real square linear system A x = b via Gaussian elimination with partial pivoting.
pub fn solve_real_linear(
  a : DenseMatrix,
  b : Array[Double],
) -> Result[Array[Double], DmdError] {
  if a.rows != a.cols || a.rows != b.length() {
    return Err(DimensionMismatch("real linear system dimension mismatch"))
  }
  let n = a.rows
  let mat = a.clone()
  let rhs = b.copy()
  for k = 0; k < n; k = k + 1 {
    let mut pivot_row = k
    let mut pivot_abs = mat.get(k, k).abs()
    for i = k + 1; i < n; i = i + 1 {
      let v = mat.get(i, k).abs()
      if v > pivot_abs {
        pivot_abs = v
        pivot_row = i
      }
    }
    if pivot_abs <= 1.0e-15 {
      return Err(SingularMatrix("singular real matrix during linear solve"))
    }
    if pivot_row != k {
      for j = k; j < n; j = j + 1 {
        let tmp = mat.get(k, j)
        mat.set(k, j, mat.get(pivot_row, j))
        mat.set(pivot_row, j, tmp)
      }
      let tmp_b = rhs[k]
      rhs[k] = rhs[pivot_row]
      rhs[pivot_row] = tmp_b
    }
    let diag = mat.get(k, k)
    for i = k + 1; i < n; i = i + 1 {
      let factor = mat.get(i, k) / diag
      mat.set(i, k, 0.0)
      for j = k + 1; j < n; j = j + 1 {
        mat.set(i, j, mat.get(i, j) - factor * mat.get(k, j))
      }
      rhs[i] = rhs[i] - factor * rhs[k]
    }
  }
  let x = Array::make(n, 0.0)
  for idx = 0; idx < n; idx = idx + 1 {
    let i = n - 1 - idx
    let mut sum = rhs[i]
    for j = i + 1; j < n; j = j + 1 {
      sum = sum - mat.get(i, j) * x[j]
    }
    let diag = mat.get(i, i)
    if diag.abs() <= 1.0e-15 {
      return Err(SingularMatrix("zero diagonal during real back-substitution"))
    }
    x[i] = sum / diag
  }
  Ok(x)
}

///|
/// Invert a square real matrix A via Gauss-Jordan elimination with partial pivoting.
pub fn invert_real_matrix(a : DenseMatrix) -> Result[DenseMatrix, DmdError] {
  if a.rows != a.cols {
    return Err(DimensionMismatch("cannot invert non-square real matrix"))
  }
  let n = a.rows
  let mat = a.clone()
  let inv = DenseMatrix::identity(n)
  for k = 0; k < n; k = k + 1 {
    let mut pivot_row = k
    let mut pivot_abs = mat.get(k, k).abs()
    for i = k + 1; i < n; i = i + 1 {
      let v = mat.get(i, k).abs()
      if v > pivot_abs {
        pivot_abs = v
        pivot_row = i
      }
    }
    if pivot_abs <= 1.0e-14 {
      return Err(SingularMatrix("real matrix is singular or near-singular"))
    }
    if pivot_row != k {
      for j = 0; j < n; j = j + 1 {
        let tm = mat.get(k, j)
        mat.set(k, j, mat.get(pivot_row, j))
        mat.set(pivot_row, j, tm)
        let ti = inv.get(k, j)
        inv.set(k, j, inv.get(pivot_row, j))
        inv.set(pivot_row, j, ti)
      }
    }
    let diag = mat.get(k, k)
    for j = 0; j < n; j = j + 1 {
      mat.set(k, j, mat.get(k, j) / diag)
      inv.set(k, j, inv.get(k, j) / diag)
    }
    for i = 0; i < n; i = i + 1 {
      if i != k {
        let factor = mat.get(i, k)
        if factor != 0.0 {
          for j = 0; j < n; j = j + 1 {
            mat.set(i, j, mat.get(i, j) - factor * mat.get(k, j))
            inv.set(i, j, inv.get(i, j) - factor * inv.get(k, j))
          }
        }
      }
    }
  }
  Ok(inv)
}

///|
/// Solve complex square linear system A x = b with partial pivoting.
pub fn solve_complex_linear(
  a : ComplexMatrix,
  b : Array[Complex],
) -> Result[Array[Complex], DmdError] {
  if a.rows != a.cols || a.rows != b.length() {
    return Err(DimensionMismatch("complex linear system dimension mismatch"))
  }
  let n = a.rows
  let mat = a.clone()
  let rhs = b.copy()
  for k = 0; k < n; k = k + 1 {
    let mut pivot_row = k
    let mut pivot_abs = mat.get(k, k).abs()
    for i = k + 1; i < n; i = i + 1 {
      let v = mat.get(i, k).abs()
      if v > pivot_abs {
        pivot_abs = v
        pivot_row = i
      }
    }
    if pivot_abs <= 1.0e-15 {
      return Err(SingularMatrix("singular complex matrix during linear solve"))
    }
    if pivot_row != k {
      for j = k; j < n; j = j + 1 {
        let tmp = mat.get(k, j)
        mat.set(k, j, mat.get(pivot_row, j))
        mat.set(pivot_row, j, tmp)
      }
      let tmp_b = rhs[k]
      rhs[k] = rhs[pivot_row]
      rhs[pivot_row] = tmp_b
    }
    let diag = mat.get(k, k)
    for i = k + 1; i < n; i = i + 1 {
      let factor = match mat.get(i, k).div(diag) {
        Ok(f) => f
        Err(e) => return Err(e)
      }
      mat.set(i, k, Complex::zero())
      for j = k + 1; j < n; j = j + 1 {
        mat.set(i, j, mat.get(i, j).sub(factor.mul(mat.get(k, j))))
      }
      rhs[i] = rhs[i].sub(factor.mul(rhs[k]))
    }
  }
  let x = Array::make(n, Complex::zero())
  for idx = 0; idx < n; idx = idx + 1 {
    let i = n - 1 - idx
    let mut sum = rhs[i]
    for j = i + 1; j < n; j = j + 1 {
      sum = sum.sub(mat.get(i, j).mul(x[j]))
    }
    match sum.div(mat.get(i, i)) {
      Ok(val) => x[i] = val
      Err(e) => return Err(e)
    }
  }
  Ok(x)
}

///|
/// Invert a square complex matrix via Gauss-Jordan with partial pivoting.
pub fn invert_complex_matrix(
  a : ComplexMatrix,
) -> Result[ComplexMatrix, DmdError] {
  if a.rows != a.cols {
    return Err(DimensionMismatch("cannot invert non-square complex matrix"))
  }
  let n = a.rows
  let mat = a.clone()
  let inv = ComplexMatrix::zeros(n, n)
  for i = 0; i < n; i = i + 1 {
    inv.set(i, i, Complex::one())
  }
  for k = 0; k < n; k = k + 1 {
    let mut pivot_row = k
    let mut pivot_abs = mat.get(k, k).abs()
    for i = k + 1; i < n; i = i + 1 {
      let v = mat.get(i, k).abs()
      if v > pivot_abs {
        pivot_abs = v
        pivot_row = i
      }
    }
    if pivot_abs <= 1.0e-14 {
      return Err(SingularMatrix("singular complex matrix during inversion"))
    }
    if pivot_row != k {
      for j = 0; j < n; j = j + 1 {
        let tm = mat.get(k, j)
        mat.set(k, j, mat.get(pivot_row, j))
        mat.set(pivot_row, j, tm)
        let ti = inv.get(k, j)
        inv.set(k, j, inv.get(pivot_row, j))
        inv.set(pivot_row, j, ti)
      }
    }
    let diag = mat.get(k, k)
    for j = 0; j < n; j = j + 1 {
      match mat.get(k, j).div(diag) {
        Ok(v) => mat.set(k, j, v)
        Err(e) => return Err(e)
      }
      match inv.get(k, j).div(diag) {
        Ok(v) => inv.set(k, j, v)
        Err(e) => return Err(e)
      }
    }
    for i = 0; i < n; i = i + 1 {
      if i != k {
        let factor = mat.get(i, k)
        if factor.re != 0.0 || factor.im != 0.0 {
          for j = 0; j < n; j = j + 1 {
            mat.set(i, j, mat.get(i, j).sub(factor.mul(mat.get(k, j))))
            inv.set(i, j, inv.get(i, j).sub(factor.mul(inv.get(k, j))))
          }
        }
      }
    }
  }
  Ok(inv)
}

///|
/// Solve complex least squares min_x ||A x - b||_2 via complex Householder QR
/// (when rows >= cols) or Hermitian normal equations with Tikhonov fallback
/// when underdetermined or near-rank-deficient.
pub fn solve_complex_lstsq(
  a : ComplexMatrix,
  b : Array[Complex],
) -> Result[Array[Complex], DmdError] {
  if a.rows != b.length() {
    return Err(DimensionMismatch("complex least-squares row mismatch"))
  }
  let m = a.rows
  let n = a.cols
  if m == 0 || n == 0 {
    return Err(DimensionMismatch("empty complex least-squares problem"))
  }
  // Overdetermined or square: complex Householder QR
  if m >= n {
    let r = a.clone()
    let qtb = b.copy()
    for k = 0; k < n; k = k + 1 {
      let len = m - k
      let mut norm_sq = 0.0
      for i = 0; i < len; i = i + 1 {
        norm_sq = norm_sq + r.get(k + i, k).abs_sq()
      }
      let norm = norm_sq.sqrt()
      if norm <= 1.0e-15 {
        continue
      }
      let x0 = r.get(k, k)
      let x0_abs = x0.abs()
      let phase = if x0_abs > 0.0 {
        x0.scale(1.0 / x0_abs)
      } else {
        Complex::one()
      }
      // v = x + phase * norm * e_0
      let v = Array::make(len, Complex::zero())
      v[0] = x0.add(phase.scale(norm))
      for i = 1; i < len; i = i + 1 {
        v[i] = r.get(k + i, k)
      }
      let mut v_norm_sq = 0.0
      for i = 0; i < len; i = i + 1 {
        v_norm_sq = v_norm_sq + v[i].abs_sq()
      }
      if v_norm_sq <= 1.0e-30 {
        continue
      }
      let beta = 2.0 / v_norm_sq
      // Apply H = I - beta * v * v^H to columns k..n-1 of R
      for j = k; j < n; j = j + 1 {
        let mut dot = Complex::zero()
        for i = 0; i < len; i = i + 1 {
          dot = dot.add(v[i].conj().mul(r.get(k + i, j)))
        }
        let s = dot.scale(beta)
        for i = 0; i < len; i = i + 1 {
          r.set(k + i, j, r.get(k + i, j).sub(v[i].mul(s)))
        }
      }
      // Apply H to qtb
      let mut dot_b = Complex::zero()
      for i = 0; i < len; i = i + 1 {
        dot_b = dot_b.add(v[i].conj().mul(qtb[k + i]))
      }
      let sb = dot_b.scale(beta)
      for i = 0; i < len; i = i + 1 {
        qtb[k + i] = qtb[k + i].sub(v[i].mul(sb))
      }
    }
    // Check if upper-triangular R is well-conditioned
    let mut well_cond = true
    for i = 0; i < n; i = i + 1 {
      if r.get(i, i).abs() <= 1.0e-12 {
        well_cond = false
      }
    }
    if well_cond {
      let x = Array::make(n, Complex::zero())
      for idx = 0; idx < n; idx = idx + 1 {
        let i = n - 1 - idx
        let mut sum = qtb[i]
        for j = i + 1; j < n; j = j + 1 {
          sum = sum.sub(r.get(i, j).mul(x[j]))
        }
        match sum.div(r.get(i, i)) {
          Ok(val) => x[i] = val
          Err(e) => return Err(e)
        }
      }
      return Ok(x)
    }
  }
  // Regularized Hermitian normal equations fallback: (A^H A + ridge I) x = A^H b
  let aha = ComplexMatrix::zeros(n, n)
  let ahb = Array::make(n, Complex::zero())
  for i = 0; i < n; i = i + 1 {
    for j = 0; j < n; j = j + 1 {
      let mut acc = Complex::zero()
      for k = 0; k < m; k = k + 1 {
        acc = acc.add(a.get(k, i).conj().mul(a.get(k, j)))
      }
      aha.set(i, j, acc)
    }
    let mut rhs_i = Complex::zero()
    for k = 0; k < m; k = k + 1 {
      rhs_i = rhs_i.add(a.get(k, i).conj().mul(b[k]))
    }
    ahb[i] = rhs_i
  }
  let mut max_diag = 0.0
  for i = 0; i < n; i = i + 1 {
    let d = aha.get(i, i).abs()
    if d > max_diag {
      max_diag = d
    }
  }
  let ridge = if max_diag > 0.0 { max_diag * 1.0e-12 } else { 1.0e-12 }
  for i = 0; i < n; i = i + 1 {
    aha.set(i, i, aha.get(i, i).add(Complex::from_real(ridge)))
  }
  solve_complex_linear(aha, ahb)
}

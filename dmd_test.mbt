///|
fn assert_near(actual : Double, expected : Double, tol : Double) -> Unit raise {
  let diff = (actual - expected).abs()
  if diff > tol || !actual.is_finite() {
    fail(
      "expected " +
      expected.to_string() +
      " +/- " +
      tol.to_string() +
      ", got " +
      actual.to_string() +
      " (diff=" +
      diff.to_string() +
      ")",
    )
  }
}

///|
fn[T] unwrap_ok(res : Result[T, @dmd.DmdError]) -> T raise {
  match res {
    Ok(v) => v
    Err(e) => fail("unexpected error: " + e.message())
  }
}

///|
fn bytes_from_ints(arr : Array[Int32]) -> Bytes {
  let bs = Array::make(arr.length(), b'\x00')
  for i = 0; i < arr.length(); i = i + 1 {
    bs[i] = arr[i].to_byte()
  }
  Bytes::from_array(bs)
}

///|
fn encode_utf16_bytes(s : String, little_endian : Bool) -> Bytes {
  let out : Array[Byte] = []
  if little_endian {
    out.push(b'\xFF')
    out.push(b'\xFE')
  } else {
    out.push(b'\xFE')
    out.push(b'\xFF')
  }
  for ch in s {
    let cp = ch.to_int()
    if cp <= 0xFFFF {
      let lo = (cp & 0xFF).to_byte()
      let hi = ((cp >> 8) & 0xFF).to_byte()
      if little_endian {
        out.push(lo)
        out.push(hi)
      } else {
        out.push(hi)
        out.push(lo)
      }
    } else {
      let u = cp - 0x10000
      let w1 = 0xD800 + (u >> 10)
      let w2 = 0xDC00 + (u & 0x3FF)
      if little_endian {
        out.push((w1 & 0xFF).to_byte())
        out.push(((w1 >> 8) & 0xFF).to_byte())
        out.push((w2 & 0xFF).to_byte())
        out.push(((w2 >> 8) & 0xFF).to_byte())
      } else {
        out.push(((w1 >> 8) & 0xFF).to_byte())
        out.push((w1 & 0xFF).to_byte())
        out.push(((w2 >> 8) & 0xFF).to_byte())
        out.push((w2 & 0xFF).to_byte())
      }
    }
  }
  Bytes::from_array(out)
}

///|
test "complex_arithmetic_and_smith_division" {
  let a = @dmd.Complex::new(3.0, 4.0)
  let b = @dmd.Complex::new(1.0, -2.0)
  assert_near(a.abs(), 5.0, 1.0e-14)
  let sum = a.add(b)
  assert_near(sum.re, 4.0, 1.0e-14)
  assert_near(sum.im, 2.0, 1.0e-14)
  let prod = a.mul(b)
  assert_near(prod.re, 11.0, 1.0e-14)
  assert_near(prod.im, -2.0, 1.0e-14)
  let quot = unwrap_ok(prod.div(b))
  assert_near(quot.re, a.re, 1.0e-14)
  assert_near(quot.im, a.im, 1.0e-14)
  // Overflow-safe Smith scaling test
  let big_a = @dmd.Complex::new(1.0e200, 2.0e200)
  let big_b = @dmd.Complex::new(1.0e200, 2.0e200)
  let q_big = unwrap_ok(big_a.div(big_b))
  assert_near(q_big.re, 1.0, 1.0e-14)
  assert_near(q_big.im, 0.0, 1.0e-14)
  assert_true(a.div(@dmd.Complex::zero()) is Err(_))
}

///|
test "complex_ln_exp_sqrt_pow_identities" {
  let pts : Array[@dmd.Complex] = [
    @dmd.Complex::new(1.5, 2.3),
    @dmd.Complex::new(-1.2, 0.8),
    @dmd.Complex::new(-2.0, -3.1),
    @dmd.Complex::new(0.7, -1.9),
    @dmd.Complex::new(-4.0, 0.0),
  ]
  for i = 0; i < pts.length(); i = i + 1 {
    let z = pts[i]
    let back = unwrap_ok(z.ln()).exp()
    assert_near(back.re, z.re, 1.0e-13)
    assert_near(back.im, z.im, 1.0e-13)
    let r = z.sqrt()
    let sq = r.mul(r)
    assert_near(sq.re, z.re, 1.0e-13)
    assert_near(sq.im, z.im, 1.0e-13)
    assert_true(r.re >= -1.0e-15)
  }
  let p3 = @dmd.Complex::new(0.0, 1.0).pow_int(3)
  assert_near(p3.re, 0.0, 1.0e-14)
  assert_near(p3.im, -1.0, 1.0e-14)
}

///|
test "complex_linear_and_lstsq_overdetermined" {
  let a = @dmd.ComplexMatrix::zeros(5, 2)
  let x_true = [@dmd.Complex::new(1.5, -0.5), @dmd.Complex::new(-0.8, 2.1)]
  for r = 0; r < 5; r = r + 1 {
    let t = r.to_double() + 1.0
    a.set(r, 0, @dmd.Complex::new(t, 0.5 * t))
    a.set(r, 1, @dmd.Complex::new(-0.3 * t * t, 1.0))
  }
  let b = Array::make(5, @dmd.Complex::zero())
  for r = 0; r < 5; r = r + 1 {
    b[r] = a.get(r, 0).mul(x_true[0]).add(a.get(r, 1).mul(x_true[1]))
  }
  let sol = unwrap_ok(@dmd.solve_complex_lstsq(a, b))
  assert_near(sol[0].re, x_true[0].re, 1.0e-12)
  assert_near(sol[0].im, x_true[0].im, 1.0e-12)
  assert_near(sol[1].re, x_true[1].re, 1.0e-12)
  assert_near(sol[1].im, x_true[1].im, 1.0e-12)
}

///|
test "real_linear_solve_and_matrix_inverse" {
  let a = unwrap_ok(
    @dmd.DenseMatrix::new(3, 3, [2.0, -1.0, 0.5, -3.0, 4.0, 1.0, 1.0, 2.0, 5.0]),
  )
  let b = [1.0, -2.0, 3.0]
  let x = unwrap_ok(@dmd.solve_real_linear(a, b))
  let ax = unwrap_ok(a.matvec(x))
  for i = 0; i < 3; i = i + 1 {
    assert_near(ax[i], b[i], 1.0e-13)
  }
  let inv = unwrap_ok(@dmd.invert_real_matrix(a))
  let prod = unwrap_ok(a.matmul(inv))
  let (err, _) = unwrap_ok(
    @dmd.relative_frobenius_error(@dmd.DenseMatrix::identity(3), prod),
  )
  assert_true(err < 1.0e-14)
  let singular = unwrap_ok(@dmd.DenseMatrix::new(2, 2, [1.0, 2.0, 2.0, 4.0]))
  assert_true(@dmd.invert_real_matrix(singular) is Err(_))
}

///|
test "householder_qr_orthogonality_and_reconstruction" {
  let data : Array[Double] = []
  for r = 0; r < 10; r = r + 1 {
    let x = (r + 1).to_double() * 0.25
    data.push(1.0)
    data.push(x)
    data.push(x * x)
    data.push(@math.sin(x))
  }
  let a = unwrap_ok(@dmd.DenseMatrix::new(10, 4, data))
  let (q, r_mat) = unwrap_ok(@dmd.householder_qr(a))
  let qtq = unwrap_ok(q.transpose().matmul(q))
  let (orth_err, _) = unwrap_ok(
    @dmd.relative_frobenius_error(@dmd.DenseMatrix::identity(4), qtq),
  )
  assert_true(orth_err < 1.0e-14)
  let qr = unwrap_ok(q.matmul(r_mat))
  let (rec_err, _) = unwrap_ok(@dmd.relative_frobenius_error(a, qr))
  assert_true(rec_err < 1.0e-14)
}

///|
test "svd_economy_tall_square_wide" {
  // Tall 16 x 4, square 4 x 4, wide 4 x 16
  let tall_data : Array[Double] = []
  for i = 0; i < 16; i = i + 1 {
    for j = 0; j < 4; j = j + 1 {
      tall_data.push(
        @math.sin((i + 1).to_double() * (j + 1).to_double() * 0.37),
      )
    }
  }
  let tall = unwrap_ok(@dmd.DenseMatrix::new(16, 4, tall_data))
  let wide = tall.transpose()
  let sq = unwrap_ok(tall.transpose().matmul(tall))
  let mats : Array[@dmd.DenseMatrix] = [tall, wide, sq]
  for idx = 0; idx < mats.length(); idx = idx + 1 {
    let mat = mats[idx]
    let svd = unwrap_ok(@dmd.svd_economy(mat))
    let k = svd.s.length()
    for i = 1; i < k; i = i + 1 {
      assert_true(svd.s[i - 1] >= svd.s[i] - 1.0e-14)
    }
    let us = @dmd.DenseMatrix::zeros(mat.rows, k)
    for r = 0; r < mat.rows; r = r + 1 {
      for c = 0; c < k; c = c + 1 {
        us.set(r, c, svd.u.get(r, c) * svd.s[c])
      }
    }
    let rec = unwrap_ok(us.matmul(svd.v.transpose()))
    let (err, _) = unwrap_ok(@dmd.relative_frobenius_error(mat, rec))
    assert_true(err < 1.0e-13)
    let utu = unwrap_ok(svd.u.transpose().matmul(svd.u))
    let (u_err, _) = unwrap_ok(
      @dmd.relative_frobenius_error(@dmd.DenseMatrix::identity(k), utu),
    )
    assert_true(u_err < 1.0e-13)
  }
}

///|
test "svd_rank_deficient_nullspace_completion" {
  // Construct exact rank-2 5x5 matrix A = u1*v1^T + u2*v2^T
  let a = @dmd.DenseMatrix::zeros(5, 5)
  let u1 = [1.0, 2.0, -1.0, 0.5, 1.5]
  let v1 = [0.5, -1.0, 2.0, 1.0, -0.5]
  let u2 = [-0.5, 1.0, 1.5, -2.0, 0.25]
  let v2 = [1.2, 0.3, -0.7, 1.5, 0.8]
  for i = 0; i < 5; i = i + 1 {
    for j = 0; j < 5; j = j + 1 {
      a.set(i, j, u1[i] * v1[j] + u2[i] * v2[j])
    }
  }
  let svd = unwrap_ok(@dmd.svd_economy(a))
  assert_true(svd.s[0] > 1.0)
  assert_true(svd.s[1] > 1.0)
  assert_true(svd.s[2] < 1.0e-12)
  let utu = unwrap_ok(svd.u.transpose().matmul(svd.u))
  let (u_err, _) = unwrap_ok(
    @dmd.relative_frobenius_error(@dmd.DenseMatrix::identity(5), utu),
  )
  assert_true(u_err < 1.0e-13)
}

///|
test "gavish_donoho_optimal_rank_selection" {
  // Exact formula check at beta = 1.0: 0.56 - 0.95 + 1.82 + 1.43 = 2.86
  assert_near(@dmd.gavish_donoho_omega(1.0), 2.86, 1.0e-12)
  let s_noisy = [50.0, 25.0, 12.0, 0.6, 0.55, 0.5, 0.45, 0.4, 0.35, 0.3]
  let r = @dmd.gavish_donoho_rank(s_noisy, 10, 40)
  assert_eq(r, 3)
  let r_clean = @dmd.gavish_donoho_rank([10.0, 5.0, 1.0e-15, 0.0], 4, 20)
  assert_eq(r_clean, 2)
}

///|
test "eig_real_nonsymmetric_complex_conjugate_and_real_mix" {
  // 5x5 matrix with 1 real eigenvalue and 2 complex conjugate pairs + upper coupling
  let a = unwrap_ok(
    @dmd.DenseMatrix::new(5, 5, [
      0.8, 0.5, 0.2, -0.1, 0.3, -0.5, 0.8, 0.1, 0.4, -0.2, 0.0, 0.0, 0.6, 0.7, 0.15,
      0.0, 0.0, -0.7, 0.6, 0.25, 0.1, -0.05, 0.02, 0.03, 0.92,
    ]),
  )
  let eig = unwrap_ok(@dmd.eig_real(a))
  // Verify Schur decomposition A = Z * T * Z^T
  let zt = unwrap_ok(eig.schur_z.matmul(eig.schur_t))
  let rec = unwrap_ok(zt.matmul(eig.schur_z.transpose()))
  let (schur_err, _) = unwrap_ok(@dmd.relative_frobenius_error(a, rec))
  assert_true(schur_err < 1.0e-13)
  // Verify every eigenpair A * w_k = lambda_k * w_k
  for k = 0; k < 5; k = k + 1 {
    let w = eig.vectors.col(k)
    let lam = eig.values[k]
    let mut res_sq = 0.0
    for i = 0; i < 5; i = i + 1 {
      let mut aw_i = @dmd.Complex::zero()
      for j = 0; j < 5; j = j + 1 {
        aw_i = aw_i.add(w[j].scale(a.get(i, j)))
      }
      let diff = aw_i.sub(lam.mul(w[i]))
      res_sq = res_sq + diff.abs_sq()
    }
    assert_true(res_sq.sqrt() < 1.0e-12)
  }
}

///|
test "eig_real_companion_and_permutation_cyclic_matrix" {
  // 4x4 cyclic permutation matrix (eigenvalues are 4th roots of unity: 1, -1, i, -i)
  let p = unwrap_ok(
    @dmd.DenseMatrix::new(4, 4, [
      0.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0,
      0.0,
    ]),
  )
  let eig = unwrap_ok(@dmd.eig_real(p))
  for k = 0; k < 4; k = k + 1 {
    assert_near(eig.values[k].abs(), 1.0, 1.0e-13)
    let lam4 = eig.values[k].pow_int(4)
    assert_near(lam4.re, 1.0, 1.0e-12)
    assert_near(lam4.im, 0.0, 1.0e-12)
  }
}

///|
test "sha256_fips_180_4_test_vectors" {
  assert_eq(
    @dmd.sha256_hex(""),
    "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855",
  )
  assert_eq(
    @dmd.sha256_hex("abc"),
    "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad",
  )
  assert_eq(
    @dmd.sha256_hex("abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq"),
    "248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1",
  )
}

///|
test "decode_bytes_utf8_and_utf8_bom" {
  let raw_bom = bytes_from_ints([
    0xEF, 0xBB, 0xBF, 0x74, 0x2C, 0x78, 0x0D, 0x0A, 0x30, 0x2C, 0x31,
  ])
  let dec = unwrap_ok(@dmd.decode_text_bytes(raw_bom))
  assert_eq(dec, "t,x\n0,1")
}

///|
test "decode_bytes_utf16_le_and_be_bom_with_surrogate_pair" {
  let sample = "# NAME: osc_α_😀\n# DT: 0.1\nt,x\n0,1\n0.1,2\n0.2,3\n"
  let le_bytes = encode_utf16_bytes(sample, true)
  let be_bytes = encode_utf16_bytes(sample, false)
  let dec_le = unwrap_ok(@dmd.decode_text_bytes(le_bytes))
  let dec_be = unwrap_ok(@dmd.decode_text_bytes(be_bytes))
  assert_eq(dec_le, sample)
  assert_eq(dec_be, sample)
  let ds_le = unwrap_ok(@dmd.parse_dmd_bytes(le_bytes))
  let ds_be = unwrap_ok(@dmd.parse_dmd_bytes(be_bytes))
  assert_eq(ds_le.name, "osc_α_😀")
  assert_eq(ds_be.name, "osc_α_😀")
}

///|
test "decode_bytes_rejects_invalid_and_overlong_utf8" {
  // Overlong 2-byte encoding of '/' (C0 AF)
  assert_true(@dmd.decode_text_bytes(bytes_from_ints([0xC0, 0xAF])) is Err(_))
  // Overlong 3-byte encoding (E0 80 AF)
  assert_true(
    @dmd.decode_text_bytes(bytes_from_ints([0xE0, 0x80, 0xAF])) is Err(_),
  )
  // UTF-16 surrogate encoded in UTF-8 (ED A0 80)
  assert_true(
    @dmd.decode_text_bytes(bytes_from_ints([0xED, 0xA0, 0x80])) is Err(_),
  )
  // Truncated 4-byte sequence
  assert_true(
    @dmd.decode_text_bytes(bytes_from_ints([0xF0, 0x9F, 0x98])) is Err(_),
  )
  // Invalid lead byte 0xFF
  assert_true(@dmd.decode_text_bytes(bytes_from_ints([0xFF, 0x41])) is Err(_))
}

///|
test "decode_bytes_rejects_utf16_malformed_and_nul" {
  // Empty stream
  assert_true(@dmd.decode_text_bytes(Bytes::from_array([])) is Err(_))
  // Embedded NUL in UTF-8
  assert_true(
    @dmd.decode_text_bytes(bytes_from_ints([0x61, 0x00, 0x62])) is Err(_),
  )
  // Odd-length UTF-16 LE
  assert_true(
    @dmd.decode_text_bytes(bytes_from_ints([0xFF, 0xFE, 0x41])) is Err(_),
  )
  // Lone high surrogate in UTF-16 LE (0xD800)
  assert_true(
    @dmd.decode_text_bytes(bytes_from_ints([0xFF, 0xFE, 0x00, 0xD8])) is Err(_),
  )
  // Lone low surrogate in UTF-16 BE (0xDC00)
  assert_true(
    @dmd.decode_text_bytes(bytes_from_ints([0xFE, 0xFF, 0xDC, 0x00])) is Err(_),
  )
  // Embedded NUL in UTF-16 LE
  assert_true(
    @dmd.decode_text_bytes(bytes_from_ints([0xFF, 0xFE, 0x00, 0x00])) is Err(_),
  )
}

///|
test "parser_accepts_fortran_d_exponent_and_crlf" {
  let csv = "# Freeform comment without directive key\r\n# NAME: fortran_test\r\n# DT: 1.0D-2\r\n# TIME_UNIT: s\r\nt,x0,x1\r\n0.0D0,1.5D+0,-2.5d-1\r\n1.0D-2,1.4D+0,-2.4d-1\r\n2.0D-2,1.3D+0,-2.3d-1\r\n"
  let ds = unwrap_ok(@dmd.parse_dmd_csv(csv))
  assert_eq(ds.name, "fortran_test")
  assert_near(ds.dt_seconds, 0.01, 1.0e-15)
  assert_near(ds.states.get(0, 0), 1.5, 1.0e-15)
  assert_near(ds.states.get(1, 2), -0.23, 1.0e-15)
}

///|
test "parser_roundtrip_encode_parse_invariance" {
  let ds1 = unwrap_ok(@dmd.parse_dmd_csv(@dmd.demo_forced_actuator_csv()))
  let encoded = @dmd.encode_dmd_csv(ds1)
  let ds2 = unwrap_ok(@dmd.parse_dmd_csv(encoded))
  assert_eq(ds1.name, ds2.name)
  assert_eq(ds1.state_names, ds2.state_names)
  assert_eq(ds1.control_names, ds2.control_names)
  assert_near(ds1.dt_seconds, ds2.dt_seconds, 1.0e-14)
  let (err, _) = unwrap_ok(
    @dmd.relative_frobenius_error(ds1.states, ds2.states),
  )
  assert_true(err < 1.0e-14)
}

///|
test "parser_rejects_unknown_semantic_directives_fail_closed" {
  let bad_directives = [
    "# UNIT: mm\nt,x\n0,1\n1,2\n2,3\n", "# MODE: nonlinear\nt,x\n0,1\n1,2\n2,3\n",
    "# SCALE: 100.0\nt,x\n0,1\n1,2\n2,3\n", "# ENDIAN: big\nt,x\n0,1\n1,2\n2,3\n",
  ]
  for i = 0; i < bad_directives.length(); i = i + 1 {
    match @dmd.parse_dmd_csv(bad_directives[i]) {
      Err(@dmd.ParseError(line, _)) => assert_eq(line, 1)
      _ => fail("expected ParseError at line 1 for unrecognized directive")
    }
  }
}

///|
test "parser_rejects_invalid_time_unit_and_nonuniform_dt" {
  assert_true(
    @dmd.parse_dmd_csv("# TIME_UNIT: furlongs\nt,x\n0,1\n1,2\n2,3\n") is Err(_),
  )
  assert_true(@dmd.parse_dmd_csv("t,x\n0.0,1\n0.1,2\n0.35,3\n") is Err(_))
  assert_true(
    @dmd.parse_dmd_csv("# DT: 0.5\nt,x\n0.0,1\n0.1,2\n0.2,3\n") is Err(_),
  )
  assert_true(
    @dmd.parse_dmd_csv("# DT: 0.1\n# DT: 0.1\nt,x\n0.0,1\n0.1,2\n0.2,3\n")
    is Err(_),
  )
}

///|
test "parser_rejects_nan_inf_wrong_cols_duplicate_headers" {
  assert_true(@dmd.parse_dmd_csv("t,x\n0,NaN\n1,2\n2,3\n") is Err(_))
  assert_true(@dmd.parse_dmd_csv("t,x\n0,Inf\n1,2\n2,3\n") is Err(_))
  assert_true(@dmd.parse_dmd_csv("t,x,y\n0,1,2\n1,2\n2,3,4\n") is Err(_))
  assert_true(@dmd.parse_dmd_csv("t,x,x\n0,1,2\n1,2,3\n2,3,4\n") is Err(_))
  assert_true(
    @dmd.parse_dmd_csv("# CONTROLS: u_missing\nt,x\n0,1\n1,2\n2,3\n") is Err(_),
  )
}

///|
test "parser_dt_only_without_time_column" {
  let csv = "# NAME: no_time_col\n# DT: 25.0\n# TIME_UNIT: ms\nx0,x1\n1,0\n0.9,0.2\n0.8,0.4\n"
  let ds = unwrap_ok(@dmd.parse_dmd_csv(csv))
  assert_near(ds.dt_seconds, 0.025, 1.0e-15)
  assert_near(ds.times_seconds[2], 0.05, 1.0e-15)
  assert_eq(ds.state_names.length(), 2)
}

///|
test "parser_time_units_us_ms_s_min_scaling" {
  let u_us = unwrap_ok(
    @dmd.parse_dmd_csv("# DT: 500\n# TIME_UNIT: us\nx\n1\n2\n3\n"),
  )
  assert_near(u_us.dt_seconds, 5.0e-4, 1.0e-15)
  let u_min = unwrap_ok(
    @dmd.parse_dmd_csv("# DT: 0.5\n# TIME_UNIT: min\nx\n1\n2\n3\n"),
  )
  assert_near(u_min.dt_seconds, 30.0, 1.0e-15)
}

///|
test "exact_dmd_coupled_oscillator_frequencies_and_growth" {
  let ds = unwrap_ok(@dmd.parse_dmd_csv(@dmd.demo_coupled_oscillator_csv()))
  let res = unwrap_ok(
    @dmd.fit_dmd(ds, {
      svd_rank: @dmd.Fixed(4),
      exact_modes: true,
      stability_tol: 1.0e-3,
    }),
  )
  assert_eq(res.rank, 4)
  assert_true(res.rrmse < 1.0e-12)
  // Collect positive frequencies and growth rates
  let mut found_08 = false
  let mut found_21 = false
  for k = 0; k < res.modes.length(); k = k + 1 {
    let m = res.modes[k]
    if (m.frequency_hz - 0.8).abs() < 1.0e-10 {
      assert_near(m.growth_rate, -0.15, 1.0e-10)
      assert_eq(m.stability, @dmd.Stable)
      found_08 = true
    }
    if (m.frequency_hz - 2.1).abs() < 1.0e-10 {
      assert_near(m.growth_rate, -0.30, 1.0e-10)
      assert_eq(m.stability, @dmd.Stable)
      found_21 = true
    }
  }
  assert_true(found_08 && found_21)
  let cert = @dmd.audit_dmd(ds, res, @dmd.AuditConfig::default())
  assert_true(cert.certified)
  assert_true(cert.max_eigen_residual < 1.0e-12)
}

///|
test "exact_dmd_projected_vs_exact_modes" {
  let ds = unwrap_ok(@dmd.parse_dmd_csv(@dmd.demo_coupled_oscillator_csv()))
  let res = unwrap_ok(
    @dmd.fit_dmd(ds, {
      svd_rank: @dmd.Fixed(4),
      exact_modes: false,
      stability_tol: 1.0e-3,
    }),
  )
  assert_true(res.rrmse < 1.0e-12)
  let cert = @dmd.audit_dmd(ds, res, @dmd.AuditConfig::default())
  assert_true(cert.certified)
}

///|
test "exact_dmd_gavish_donoho_and_energy_rank_strategies" {
  let ds = unwrap_ok(@dmd.parse_dmd_csv(@dmd.demo_coupled_oscillator_csv()))
  let r_en = unwrap_ok(
    @dmd.fit_dmd(ds, {
      svd_rank: @dmd.Energy(0.9999),
      exact_modes: true,
      stability_tol: 1.0e-3,
    }),
  )
  assert_eq(r_en.rank, 4)
  // 12-sensor noisy rank-4 oscillator: Gavish-Donoho separates the 4 signal modes from 8 noise modes
  let m = 100
  let n_sensors = 12
  let dt = 0.02
  let mat = @dmd.DenseMatrix::zeros(n_sensors, m)
  let mut seed : UInt64 = 0xCAFEBABE12345678UL
  for k = 0; k < m; k = k + 1 {
    let t = k.to_double() * dt
    let c1 = @math.cos(2.0 * @math.PI * 0.9 * t)
    let s1 = @math.sin(2.0 * @math.PI * 0.9 * t)
    let c2 = @math.cos(2.0 * @math.PI * 2.2 * t)
    let s2 = @math.sin(2.0 * @math.PI * 2.2 * t)
    for ch = 0; ch < n_sensors; ch = ch + 1 {
      let ph = ch.to_double() * 0.55
      seed = seed * 6364136223846793005UL + 1442695040888963407UL
      let noise = ((seed >> 33).to_double() / 1073741824.0 - 1.0) * 0.02
      let v = 1.5 * (@math.cos(ph) * c1 + @math.sin(ph) * s1) +
        0.9 * (@math.cos(2.0 * ph) * c2 - @math.sin(2.0 * ph) * s2) +
        noise
      mat.set(ch, k, v)
    }
  }
  let r_gd = unwrap_ok(
    @dmd.fit_dmd_matrix(mat, dt, {
      svd_rank: @dmd.OptimalGavishDonoho,
      exact_modes: true,
      stability_tol: 1.0e-3,
    }),
  )
  assert_eq(r_gd.rank, 4)
}

///|
test "exact_dmd_time_unit_invariance_s_vs_ms" {
  let ds_s = unwrap_ok(@dmd.parse_dmd_csv(@dmd.demo_coupled_oscillator_csv()))
  let ds_ms = unwrap_ok(
    @dmd.parse_dmd_csv(@dmd.demo_coupled_oscillator_ms_csv()),
  )
  let cfg : @dmd.DmdConfig = {
    svd_rank: @dmd.Fixed(4),
    exact_modes: true,
    stability_tol: 1.0e-3,
  }
  let res_s = unwrap_ok(@dmd.fit_dmd(ds_s, cfg))
  let res_ms = unwrap_ok(@dmd.fit_dmd(ds_ms, cfg))
  let diff = @dmd.diff_dmd_results(res_s, res_ms, 1.0e-12)
  assert_true(diff.within_tolerance)
  assert_true(diff.max_frequency_hz_diff < 1.0e-12)
  assert_true(diff.max_growth_rate_diff < 1.0e-12)
  let cert_s = @dmd.audit_dmd(ds_s, res_s, @dmd.AuditConfig::default())
  let cert_ms = @dmd.audit_dmd(ds_ms, res_ms, @dmd.AuditConfig::default())
  assert_eq(cert_s.sha256_fingerprint, cert_ms.sha256_fingerprint)
}

///|
test "exact_dmd_forecast_and_continuous_time_prediction" {
  let ds = unwrap_ok(@dmd.parse_dmd_csv(@dmd.demo_coupled_oscillator_csv()))
  let res = unwrap_ok(
    @dmd.fit_dmd(ds, {
      svd_rank: @dmd.Fixed(4),
      exact_modes: true,
      stability_tol: 1.0e-3,
    }),
  )
  // Forecast 180 steps (60 steps beyond training window) and verify against analytic truth
  let fc = unwrap_ok(@dmd.forecast_dmd(res, 180))
  let t = 175.0 * 0.02
  let w1 = 2.0 * @math.PI * 0.8
  let w2 = 2.0 * @math.PI * 2.1
  let true_x0 = 1.4 * @math.exp(-0.15 * t) * @math.cos(w1 * t) +
    0.6 * @math.exp(-0.30 * t) * @math.cos(w2 * t)
  assert_near(fc.get(0, 175), true_x0, 1.0e-11)
  // Continuous off-grid evaluation at t = 1.2345 s
  let t_off = 1.2345
  let pred = unwrap_ok(@dmd.predict_dmd_at_times(res, [t_off]))
  let true_off = 1.4 * @math.exp(-0.15 * t_off) * @math.cos(w1 * t_off) +
    0.6 * @math.exp(-0.30 * t_off) * @math.cos(w2 * t_off)
  assert_near(pred.get(0, 0), true_off, 1.0e-11)
}

///|
test "fb_dmd_matches_exact_dmd_on_noiseless_data" {
  let ds = unwrap_ok(@dmd.parse_dmd_csv(@dmd.demo_coupled_oscillator_csv()))
  let cfg : @dmd.DmdConfig = {
    svd_rank: @dmd.Fixed(4),
    exact_modes: true,
    stability_tol: 1.0e-3,
  }
  let r_ex = unwrap_ok(@dmd.fit_dmd(ds, cfg))
  let r_fb = unwrap_ok(@dmd.fit_fb_dmd(ds, cfg))
  let diff = @dmd.diff_dmd_results(r_ex, r_fb, 1.0e-10)
  assert_true(diff.within_tolerance)
  let cert = @dmd.audit_dmd(ds, r_fb, @dmd.AuditConfig::default())
  assert_true(cert.certified)
}

///|
test "fb_dmd_reduces_sensor_noise_eigenvalue_damping_bias" {
  let ds = unwrap_ok(@dmd.parse_dmd_csv(@dmd.demo_noisy_oscillator_csv()))
  let cfg : @dmd.DmdConfig = {
    svd_rank: @dmd.Fixed(4),
    exact_modes: true,
    stability_tol: 5.0e-3,
  }
  let r_ex = unwrap_ok(@dmd.fit_dmd(ds, cfg))
  let r_fb = unwrap_ok(@dmd.fit_fb_dmd(ds, cfg))
  // True undamped oscillator has |lambda_k| == 1.0; Exact DMD biases |lambda| < 1,
  // while Forward-Backward DMD cancels the sensor-noise damping bias.
  let mut bias_ex = 0.0
  let mut bias_fb = 0.0
  for k = 0; k < 4; k = k + 1 {
    bias_ex = bias_ex + (r_ex.modes[k].eigenvalue.abs() - 1.0).abs()
    bias_fb = bias_fb + (r_fb.modes[k].eigenvalue.abs() - 1.0).abs()
  }
  assert_true(bias_fb < bias_ex * 0.25)
  let cert = @dmd.audit_dmd(ds, r_fb, @dmd.AuditConfig::default())
  assert_true(cert.certified)
}

///|
test "dmd_diff_detects_drifted_system" {
  let ds_a = unwrap_ok(@dmd.parse_dmd_csv(@dmd.demo_coupled_oscillator_csv()))
  let ds_b = unwrap_ok(@dmd.parse_dmd_csv(@dmd.demo_noisy_oscillator_csv()))
  let cfg : @dmd.DmdConfig = {
    svd_rank: @dmd.Fixed(4),
    exact_modes: true,
    stability_tol: 1.0e-3,
  }
  let ra = unwrap_ok(@dmd.fit_dmd(ds_a, cfg))
  let rb = unwrap_ok(@dmd.fit_dmd(ds_b, cfg))
  let diff = @dmd.diff_dmd_results(ra, rb, 1.0e-3)
  assert_false(diff.within_tolerance)
}

///|
test "dmd_rejects_invalid_inputs_fail_closed" {
  let tiny = unwrap_ok(@dmd.DenseMatrix::new(2, 2, [1.0, 2.0, 3.0, 4.0]))
  assert_true(
    @dmd.fit_dmd_matrix(tiny, 0.1, @dmd.DmdConfig::default()) is Err(_),
  )
  let m3 = unwrap_ok(
    @dmd.DenseMatrix::new(2, 3, [1.0, 2.0, 3.0, 4.0, 5.0, 6.0]),
  )
  assert_true(@dmd.fit_dmd_matrix(m3, 0.0, @dmd.DmdConfig::default()) is Err(_))
  assert_true(
    @dmd.fit_dmd_matrix(m3, 0.1, {
      svd_rank: @dmd.Fixed(9),
      exact_modes: true,
      stability_tol: 1.0e-3,
    })
    is Err(_),
  )
}

///|
test "hankel_matrix_build_and_deembed_exact_identity" {
  let ds = unwrap_ok(@dmd.parse_dmd_csv(@dmd.demo_standing_wave_csv()))
  let h = unwrap_ok(@dmd.build_hankel_matrix(ds.states, 12))
  assert_eq(h.rows, 12)
  assert_eq(h.cols, ds.states.cols - 11)
  let back = unwrap_ok(@dmd.deembed_hankel_matrix(h, 1, 12))
  let (err, _) = unwrap_ok(@dmd.relative_frobenius_error(ds.states, back))
  assert_true(err < 1.0e-15)
}

///|
test "hankel_dmd_resolves_1d_standing_wave" {
  let ds = unwrap_ok(@dmd.parse_dmd_csv(@dmd.demo_standing_wave_csv()))
  // Standard rank-1 DMD fails badly on 1D standing wave
  let plain = unwrap_ok(
    @dmd.fit_dmd(ds, {
      svd_rank: @dmd.Full,
      exact_modes: true,
      stability_tol: 1.0e-3,
    }),
  )
  assert_true(plain.rrmse > 0.5)
  // Time-delay Hankel-DMD recovers both frequencies (0.5 Hz and 1.6 Hz) to machine precision
  let hk = unwrap_ok(
    @dmd.fit_hankel_dmd(ds, {
      delays: 12,
      svd_rank: @dmd.Fixed(4),
      exact_modes: true,
      use_fb: false,
      stability_tol: 1.0e-3,
    }),
  )
  assert_true(hk.rrmse < 1.0e-11)
  let mut found_05 = false
  let mut found_16 = false
  for k = 0; k < hk.modes.length(); k = k + 1 {
    let m = hk.modes[k]
    if (m.frequency_hz - 0.5).abs() < 1.0e-9 {
      assert_near(m.growth_rate, 0.0, 1.0e-9)
      found_05 = true
    }
    if (m.frequency_hz - 1.6).abs() < 1.0e-9 {
      assert_near(m.growth_rate, -0.12, 1.0e-9)
      found_16 = true
    }
  }
  assert_true(found_05 && found_16)
  let cert = @dmd.audit_dmd(ds, hk, @dmd.AuditConfig::default())
  assert_true(cert.certified)
}

///|
test "hankel_dmd_future_forecast_accuracy" {
  let ds = unwrap_ok(@dmd.parse_dmd_csv(@dmd.demo_standing_wave_csv()))
  let hk = unwrap_ok(
    @dmd.fit_hankel_dmd(ds, {
      delays: 12,
      svd_rank: @dmd.Fixed(4),
      exact_modes: true,
      use_fb: false,
      stability_tol: 1.0e-3,
    }),
  )
  let fc = unwrap_ok(@dmd.forecast_dmd(hk, 200))
  let t = 190.0 * 0.02
  let truth = 1.2 * @math.cos(2.0 * @math.PI * 0.5 * t) +
    0.7 * @math.exp(-0.12 * t) * @math.cos(2.0 * @math.PI * 1.6 * t + 0.4)
  assert_near(fc.get(0, 190), truth, 1.0e-9)
}

///|
test "hankel_dmd_with_fb_option_and_invalid_delays" {
  let ds = unwrap_ok(@dmd.parse_dmd_csv(@dmd.demo_standing_wave_csv()))
  let hk_fb = unwrap_ok(
    @dmd.fit_hankel_dmd(ds, {
      delays: 10,
      svd_rank: @dmd.Fixed(4),
      exact_modes: true,
      use_fb: true,
      stability_tol: 1.0e-3,
    }),
  )
  assert_true(hk_fb.rrmse < 1.0e-10)
  assert_true(@dmd.fit_hankel_dmd(ds, @dmd.HankelConfig::default(1)) is Err(_))
  assert_true(
    @dmd.fit_hankel_dmd(ds, @dmd.HankelConfig::default(500)) is Err(_),
  )
}

///|
test "dmdc_unknown_b_recovers_exact_a_and_b_matrices" {
  let ds = unwrap_ok(@dmd.parse_dmd_csv(@dmd.demo_forced_actuator_csv()))
  let res = unwrap_ok(@dmd.fit_dmdc(ds, @dmd.DmdcConfig::default()))
  assert_false(res.known_b)
  assert_true(res.one_step_rrmse < 1.0e-13)
  assert_true(res.rollout_rrmse < 1.0e-13)
  // Exact A and B ground truth
  let a_true = [0.90, 0.22, 0.00, -0.22, 0.90, 0.08, 0.00, -0.05, 0.85]
  let b_true = [0.15, 0.00, 0.05, 0.12, 0.00, 0.18]
  for i = 0; i < 9; i = i + 1 {
    assert_near(res.a_matrix.data[i], a_true[i], 1.0e-12)
  }
  for i = 0; i < 6; i = i + 1 {
    assert_near(res.b_matrix.data[i], b_true[i], 1.0e-12)
  }
  let cert = @dmd.audit_dmdc(ds, res, @dmd.AuditConfig::default())
  assert_true(cert.certified)
}

///|
test "dmdc_known_b_recovers_exact_a_matrix" {
  let ds = unwrap_ok(@dmd.parse_dmd_csv(@dmd.demo_forced_actuator_csv()))
  let b_known = unwrap_ok(
    @dmd.DenseMatrix::new(3, 2, [0.15, 0.00, 0.05, 0.12, 0.00, 0.18]),
  )
  let res = unwrap_ok(
    @dmd.fit_dmdc(ds, {
      rank_input: @dmd.Full,
      rank_output: @dmd.Full,
      known_b: Some(b_known),
      stability_tol: 1.0e-3,
    }),
  )
  assert_true(res.known_b)
  assert_near(res.a_matrix.get(0, 1), 0.22, 1.0e-12)
  assert_near(res.a_matrix.get(2, 2), 0.85, 1.0e-12)
  let cert = @dmd.audit_dmdc(ds, res, @dmd.AuditConfig::default())
  assert_true(cert.certified)
}

///|
test "dmdc_forced_simulation_custom_control_sequence" {
  let ds = unwrap_ok(@dmd.parse_dmd_csv(@dmd.demo_forced_actuator_csv()))
  let res = unwrap_ok(@dmd.fit_dmdc(ds, @dmd.DmdcConfig::default()))
  let u_step = unwrap_ok(
    @dmd.DenseMatrix::new(2, 3, [1.0, 1.0, 1.0, 0.0, 0.0, 0.0]),
  )
  let traj = unwrap_ok(@dmd.simulate_dmdc(res, [0.0, 0.0, 0.0], u_step))
  // Step 1: x1 = B * [1, 0]^T = [0.15, 0.05, 0.0]
  assert_near(traj.get(0, 1), 0.15, 1.0e-12)
  assert_near(traj.get(1, 1), 0.05, 1.0e-12)
  assert_near(traj.get(2, 1), 0.00, 1.0e-12)
}

///|
test "dmdc_rejects_missing_controls_and_mismatched_dims" {
  let ds_no_ctrl = unwrap_ok(
    @dmd.parse_dmd_csv(@dmd.demo_coupled_oscillator_csv()),
  )
  assert_true(@dmd.fit_dmdc(ds_no_ctrl, @dmd.DmdcConfig::default()) is Err(_))
  let ds_ctrl = unwrap_ok(@dmd.parse_dmd_csv(@dmd.demo_forced_actuator_csv()))
  let bad_b = unwrap_ok(@dmd.DenseMatrix::new(2, 2, [1.0, 0.0, 0.0, 1.0]))
  assert_true(
    @dmd.fit_dmdc(ds_ctrl, {
      rank_input: @dmd.Full,
      rank_output: @dmd.Full,
      known_b: Some(bad_b),
      stability_tol: 1.0e-3,
    })
    is Err(_),
  )
}

///|
test "diff_central2_central4_savgol_accuracy_on_polynomial_and_trig" {
  // f(t) = t^3 - 2*t^2 + 3*t + 1 => f'(t) = 3*t^2 - 4*t + 3
  let m = 40
  let dt = 0.05
  let mat = @dmd.DenseMatrix::zeros(1, m)
  for k = 0; k < m; k = k + 1 {
    let t = k.to_double() * dt
    mat.set(0, k, t * t * t - 2.0 * t * t + 3.0 * t + 1.0)
  }
  let d4 = unwrap_ok(@dmd.differentiate_trajectory(mat, dt, @dmd.Central4))
  let dsg = unwrap_ok(
    @dmd.differentiate_trajectory(mat, dt, @dmd.SavitzkyGolay(9, 3)),
  )
  for k = 0; k < m; k = k + 1 {
    let t = k.to_double() * dt
    let truth = 3.0 * t * t - 4.0 * t + 3.0
    assert_near(d4.get(0, k), truth, 1.0e-11)
    assert_near(dsg.get(0, k), truth, 1.0e-11)
  }
  let d2 = unwrap_ok(@dmd.differentiate_trajectory(mat, dt, @dmd.Central2))
  assert_near(d2.get(0, 20), 3.0 * 1.0 - 4.0 * 1.0 + 3.0, 0.01)
}

///|
test "feature_library_polynomial_and_fourier_construction" {
  let specs = unwrap_ok(@dmd.build_feature_specs(2, 2, true, 1))
  // 1 + x + y + x^2 + x*y + y^2 (6 poly) + sin(x), cos(x), sin(y), cos(y) (4 fourier) = 10
  assert_eq(specs.length(), 10)
  let names = ["u", "v"]
  assert_eq(@dmd.feature_spec_name(specs[0], names), "1")
  assert_eq(@dmd.feature_spec_name(specs[4], names), "u*v")
  assert_eq(@dmd.feature_spec_name(specs[6], names), "sin(u)")
  assert_eq(@dmd.feature_spec_name(specs[9], names), "cos(v)")
}

///|
test "sindy_stlsq_discovers_exact_lorenz_equations" {
  let ds = unwrap_ok(@dmd.parse_dmd_csv(@dmd.demo_lorenz_csv()))
  let scfg : @dmd.SindyConfig = {
    poly_degree: 2,
    include_bias: true,
    fourier_n_freq: 0,
    diff_method: @dmd.Central4,
    optimizer: @dmd.STLSQ(0.5, 1.0e-5, 25),
  }
  let res = unwrap_ok(@dmd.fit_sindy(ds, scfg))
  // Exact Lorenz has 7 nonzero terms out of 30 candidates
  assert_eq(res.nonzero_terms, 7)
  assert_true(res.derivative_rrmse < 1.0e-3)
  assert_true(res.rollout_rrmse < 1.0e-2)
  // Check exact Lorenz coefficients: dx/dt = -10 x + 10 y
  assert_near(res.coefficients.get(1, 0), -10.0, 5.0e-3)
  assert_near(res.coefficients.get(2, 0), 10.0, 5.0e-3)
  // dy/dt = 28 x - y - x*z
  assert_near(res.coefficients.get(1, 1), 28.0, 5.0e-3)
  assert_near(res.coefficients.get(2, 1), -1.0, 5.0e-3)
  assert_near(res.coefficients.get(6, 1), -1.0, 5.0e-3)
  // dz/dt = -8/3 z + x*y
  assert_near(res.coefficients.get(3, 2), -8.0 / 3.0, 5.0e-3)
  assert_near(res.coefficients.get(5, 2), 1.0, 5.0e-3)
  let cert = @dmd.audit_sindy(ds, res, scfg, @dmd.AuditConfig::default())
  assert_true(cert.certified)
}

///|
test "sindy_sr3_l0_discovers_exact_lorenz_equations" {
  let ds = unwrap_ok(@dmd.parse_dmd_csv(@dmd.demo_lorenz_csv()))
  let scfg : @dmd.SindyConfig = {
    poly_degree: 2,
    include_bias: true,
    fourier_n_freq: 0,
    diff_method: @dmd.Central4,
    optimizer: @dmd.SR3(0.5, 1.0, false, 80),
  }
  let res = unwrap_ok(@dmd.fit_sindy(ds, scfg))
  assert_eq(res.nonzero_terms, 7)
  assert_near(res.coefficients.get(1, 0), -10.0, 5.0e-3)
  assert_near(res.coefficients.get(1, 1), 28.0, 5.0e-3)
  assert_near(res.coefficients.get(3, 2), -8.0 / 3.0, 5.0e-3)
  let cert = @dmd.audit_sindy(ds, res, scfg, @dmd.AuditConfig::default())
  assert_true(cert.certified)
}

///|
test "sindy_stlsq_discovers_exact_lotka_volterra_equations" {
  let ds = unwrap_ok(@dmd.parse_dmd_csv(@dmd.demo_lotka_volterra_csv()))
  let scfg : @dmd.SindyConfig = {
    poly_degree: 2,
    include_bias: true,
    fourier_n_freq: 0,
    diff_method: @dmd.Central4,
    optimizer: @dmd.STLSQ(0.2, 1.0e-5, 25),
  }
  let res = unwrap_ok(@dmd.fit_sindy(ds, scfg))
  assert_eq(res.nonzero_terms, 4)
  assert_near(res.coefficients.get(1, 0), 1.5, 5.0e-3)
  assert_near(res.coefficients.get(4, 0), -1.0, 5.0e-3)
  assert_near(res.coefficients.get(2, 1), -1.5, 5.0e-3)
  assert_near(res.coefficients.get(4, 1), 0.75, 5.0e-3)
  let cert = @dmd.audit_sindy(ds, res, scfg, @dmd.AuditConfig::default())
  assert_true(cert.certified)
}

///|
test "sindy_van_der_pol_cubic_oscillator" {
  // Van der Pol: dx/dt = y, dy/dt = mu*(1 - x^2)*y - x with mu = 1.2
  let mu = 1.2
  let dt = 0.02
  let m = 250
  let states = @dmd.DenseMatrix::zeros(2, m)
  let mut x = 2.0
  let mut y = 0.0
  let sub = 10
  let h = dt / sub.to_double()
  for k = 0; k < m; k = k + 1 {
    states.set(0, k, x)
    states.set(1, k, y)
    for _s = 0; _s < sub; _s = _s + 1 {
      let k1x = y
      let k1y = mu * (1.0 - x * x) * y - x
      let x2 = x + 0.5 * h * k1x
      let y2 = y + 0.5 * h * k1y
      let k2x = y2
      let k2y = mu * (1.0 - x2 * x2) * y2 - x2
      let x3 = x + 0.5 * h * k2x
      let y3 = y + 0.5 * h * k2y
      let k3x = y3
      let k3y = mu * (1.0 - x3 * x3) * y3 - x3
      let x4 = x + h * k3x
      let y4 = y + h * k3y
      let k4x = y4
      let k4y = mu * (1.0 - x4 * x4) * y4 - x4
      x = x + h / 6.0 * (k1x + 2.0 * k2x + 2.0 * k3x + k4x)
      y = y + h / 6.0 * (k1y + 2.0 * k2y + 2.0 * k3y + k4y)
    }
  }
  let res = unwrap_ok(
    @dmd.fit_sindy_matrix(states, ["x", "y"], dt, {
      poly_degree: 3,
      include_bias: true,
      fourier_n_freq: 0,
      diff_method: @dmd.Central4,
      optimizer: @dmd.STLSQ(0.2, 1.0e-5, 25),
    }),
  )
  // Exact 4 terms: dx/dt = y; dy/dt = -x + 1.2*y - 1.2*x^2*y
  assert_eq(res.nonzero_terms, 4)
  assert_true(res.derivative_rrmse < 1.0e-3)
  assert_true(res.rollout_rrmse < 1.0e-2)
}

///|
test "sindy_savgol_denoises_noisy_oscillator_discovery" {
  // Linear damped harmonic oscillator with deterministic noise
  let dt = 0.02
  let m = 240
  let states = @dmd.DenseMatrix::zeros(2, m)
  let mut seed : UInt64 = 0x55AA33CC77119922UL
  for k = 0; k < m; k = k + 1 {
    let t = k.to_double() * dt
    let e = @math.exp(-0.2 * t)
    let x = e * @math.cos(2.0 * t)
    let v = e * (-0.2 * @math.cos(2.0 * t) - 2.0 * @math.sin(2.0 * t))
    seed = seed * 6364136223846793005UL + 1442695040888963407UL
    let n1 = ((seed >> 33).to_double() / 1073741824.0 - 1.0) * 0.004
    seed = seed * 6364136223846793005UL + 1442695040888963407UL
    let n2 = ((seed >> 33).to_double() / 1073741824.0 - 1.0) * 0.004
    states.set(0, k, x + n1)
    states.set(1, k, v + n2)
  }
  let res = unwrap_ok(
    @dmd.fit_sindy_matrix(states, ["x", "v"], dt, {
      poly_degree: 2,
      include_bias: true,
      fourier_n_freq: 0,
      diff_method: @dmd.SavitzkyGolay(11, 3),
      optimizer: @dmd.STLSQ(0.15, 1.0e-4, 25),
    }),
  )
  // dx/dt = v; dv/dt = -4.04*x - 0.4*v
  assert_eq(res.nonzero_terms, 3)
  assert_near(res.coefficients.get(2, 0), 1.0, 0.05)
  assert_near(res.coefficients.get(1, 1), -4.04, 0.08)
  assert_near(res.coefficients.get(2, 1), -0.4, 0.08)
}

///|
test "sindy_fourier_library_discovers_nonlinear_pendulum" {
  // Nonlinear damped pendulum: dtheta/dt = omega, domega/dt = -3.0*sin(theta) - 0.25*omega
  let dt = 0.02
  let m = 220
  let states = @dmd.DenseMatrix::zeros(2, m)
  let mut th = 1.4
  let mut om = 0.0
  let h = dt / 10.0
  for k = 0; k < m; k = k + 1 {
    states.set(0, k, th)
    states.set(1, k, om)
    for _s = 0; _s < 10; _s = _s + 1 {
      let k1t = om
      let k1o = -3.0 * @math.sin(th) - 0.25 * om
      let t2 = th + 0.5 * h * k1t
      let o2 = om + 0.5 * h * k1o
      let k2t = o2
      let k2o = -3.0 * @math.sin(t2) - 0.25 * o2
      let t3 = th + 0.5 * h * k2t
      let o3 = om + 0.5 * h * k2o
      let k3t = o3
      let k3o = -3.0 * @math.sin(t3) - 0.25 * o3
      let t4 = th + h * k3t
      let o4 = om + h * k3o
      let k4t = o4
      let k4o = -3.0 * @math.sin(t4) - 0.25 * o4
      th = th + h / 6.0 * (k1t + 2.0 * k2t + 2.0 * k3t + k4t)
      om = om + h / 6.0 * (k1o + 2.0 * k2o + 2.0 * k3o + k4o)
    }
  }
  let res = unwrap_ok(
    @dmd.fit_sindy_matrix(states, ["theta", "omega"], dt, {
      poly_degree: 1,
      include_bias: false,
      fourier_n_freq: 1,
      diff_method: @dmd.Central4,
      optimizer: @dmd.STLSQ(0.15, 1.0e-5, 25),
    }),
  )
  // Features: theta(0), omega(1), sin(theta)(2), cos(theta)(3), sin(omega)(4), cos(omega)(5)
  assert_eq(res.nonzero_terms, 3)
  assert_near(res.coefficients.get(1, 0), 1.0, 1.0e-3)
  assert_near(res.coefficients.get(2, 1), -3.0, 5.0e-3)
  assert_near(res.coefficients.get(1, 1), -0.25, 5.0e-3)
  assert_true(res.rollout_rrmse < 1.0e-3)
}

///|
test "sindy_equation_formatting_and_invalid_config_errors" {
  let ds = unwrap_ok(@dmd.parse_dmd_csv(@dmd.demo_lotka_volterra_csv()))
  let res = unwrap_ok(
    @dmd.fit_sindy(ds, {
      poly_degree: 2,
      include_bias: true,
      fourier_n_freq: 0,
      diff_method: @dmd.Central4,
      optimizer: @dmd.STLSQ(0.2, 1.0e-5, 25),
    }),
  )
  let eq0 = @dmd.format_sindy_equation(res.equations[0])
  assert_true(eq0.contains("dprey/dt ="))
  assert_true(eq0.contains("prey*predator"))
  // Even Savitzky-Golay window rejected
  assert_true(
    @dmd.fit_sindy(ds, {
      poly_degree: 2,
      include_bias: true,
      fourier_n_freq: 0,
      diff_method: @dmd.SavitzkyGolay(8, 3),
      optimizer: @dmd.STLSQ(0.2, 1.0e-5, 25),
    })
    is Err(_),
  )
}

///|
test "p0_5_tamper_dmd_eigenvalue_rejected" {
  let ds = unwrap_ok(@dmd.parse_dmd_csv(@dmd.demo_coupled_oscillator_csv()))
  let res = unwrap_ok(
    @dmd.fit_dmd(ds, {
      svd_rank: @dmd.Fixed(4),
      exact_modes: true,
      stability_tol: 1.0e-3,
    }),
  )
  let bad_modes = res.modes.copy()
  let m0 = bad_modes[0]
  bad_modes[0] = {
    ..m0,
    eigenvalue: m0.eigenvalue.add(@dmd.Complex::new(0.03, 0.0)),
  }
  let tampered : @dmd.DmdResult = { ..res, modes: bad_modes, }
  let cert = @dmd.audit_dmd(ds, tampered, @dmd.AuditConfig::default())
  assert_false(cert.certified)
}

///|
test "p0_5_tamper_dmd_frequency_hz_rejected" {
  let ds = unwrap_ok(@dmd.parse_dmd_csv(@dmd.demo_coupled_oscillator_csv()))
  let res = unwrap_ok(
    @dmd.fit_dmd(ds, {
      svd_rank: @dmd.Fixed(4),
      exact_modes: true,
      stability_tol: 1.0e-3,
    }),
  )
  let bad_modes = res.modes.copy()
  bad_modes[0] = {
    ..bad_modes[0],
    frequency_hz: bad_modes[0].frequency_hz + 0.25,
  }
  let tampered : @dmd.DmdResult = { ..res, modes: bad_modes, }
  let cert = @dmd.audit_dmd(ds, tampered, @dmd.AuditConfig::default())
  assert_false(cert.certified)
}

///|
test "p0_5_tamper_dmd_faked_rrmse_rejected" {
  let ds = unwrap_ok(@dmd.parse_dmd_csv(@dmd.demo_coupled_oscillator_csv()))
  let res = unwrap_ok(
    @dmd.fit_dmd(ds, {
      svd_rank: @dmd.Fixed(4),
      exact_modes: true,
      stability_tol: 1.0e-3,
    }),
  )
  let tampered : @dmd.DmdResult = { ..res, rrmse: res.rrmse + 0.05, }
  let cert = @dmd.audit_dmd(ds, tampered, @dmd.AuditConfig::default())
  assert_false(cert.certified)
}

///|
test "p0_5_tamper_hankel_amplitude_rejected" {
  let ds = unwrap_ok(@dmd.parse_dmd_csv(@dmd.demo_standing_wave_csv()))
  let res = unwrap_ok(
    @dmd.fit_hankel_dmd(ds, {
      delays: 12,
      svd_rank: @dmd.Fixed(4),
      exact_modes: true,
      use_fb: false,
      stability_tol: 1.0e-3,
    }),
  )
  let bad_modes = res.modes.copy()
  bad_modes[0] = {
    ..bad_modes[0],
    amplitude: bad_modes[0].amplitude.scale(1.2),
  }
  let tampered : @dmd.DmdResult = { ..res, modes: bad_modes, }
  let cert = @dmd.audit_dmd(ds, tampered, @dmd.AuditConfig::default())
  assert_false(cert.certified)
}

///|
test "p0_5_tamper_dmdc_b_matrix_rejected" {
  let ds = unwrap_ok(@dmd.parse_dmd_csv(@dmd.demo_forced_actuator_csv()))
  let res = unwrap_ok(@dmd.fit_dmdc(ds, @dmd.DmdcConfig::default()))
  let bad_b = res.b_matrix.clone()
  bad_b.set(0, 0, bad_b.get(0, 0) + 0.15)
  let tampered : @dmd.DmdcResult = { ..res, b_matrix: bad_b, }
  let cert = @dmd.audit_dmdc(ds, tampered, @dmd.AuditConfig::default())
  assert_false(cert.certified)
}

///|
test "p0_5_tamper_sindy_coefficient_rejected" {
  let ds = unwrap_ok(@dmd.parse_dmd_csv(@dmd.demo_lotka_volterra_csv()))
  let scfg : @dmd.SindyConfig = {
    poly_degree: 2,
    include_bias: true,
    fourier_n_freq: 0,
    diff_method: @dmd.Central4,
    optimizer: @dmd.STLSQ(0.2, 1.0e-5, 25),
  }
  let res = unwrap_ok(@dmd.fit_sindy(ds, scfg))
  let bad_c = res.coefficients.clone()
  bad_c.set(1, 0, bad_c.get(1, 0) + 0.4)
  let tampered : @dmd.SindyResult = { ..res, coefficients: bad_c, }
  let cert = @dmd.audit_sindy(ds, tampered, scfg, @dmd.AuditConfig::default())
  assert_false(cert.certified)
}

///|
test "render_dmd_svg_and_html_well_formed" {
  let ds = unwrap_ok(@dmd.parse_dmd_csv(@dmd.demo_coupled_oscillator_csv()))
  let res = unwrap_ok(
    @dmd.fit_dmd(ds, {
      svd_rank: @dmd.Fixed(4),
      exact_modes: true,
      stability_tol: 1.0e-3,
    }),
  )
  let fc = unwrap_ok(@dmd.forecast_dmd(res, 160))
  let cert = @dmd.audit_dmd(ds, res, @dmd.AuditConfig::default())
  let svg = @dmd.render_dmd_svg(ds, res, Some(fc))
  assert_true(svg.has_prefix("<svg "))
  assert_true(svg.contains("</svg>"))
  assert_true(svg.contains("<circle"))
  assert_true(svg.contains("<polyline"))
  let html = @dmd.render_dmd_html(ds, res, Some(fc), cert)
  assert_true(html.has_prefix("<!DOCTYPE html>"))
  assert_true(html.contains("CERTIFIED"))
  assert_true(html.contains(cert.sha256_fingerprint))
  assert_false(html.contains("https://"))
}

///|
test "render_sindy_svg_and_html_well_formed" {
  let ds = unwrap_ok(@dmd.parse_dmd_csv(@dmd.demo_lorenz_csv()))
  let scfg : @dmd.SindyConfig = {
    poly_degree: 2,
    include_bias: true,
    fourier_n_freq: 0,
    diff_method: @dmd.Central4,
    optimizer: @dmd.STLSQ(0.5, 1.0e-5, 25),
  }
  let res = unwrap_ok(@dmd.fit_sindy(ds, scfg))
  let cert = @dmd.audit_sindy(ds, res, scfg, @dmd.AuditConfig::default())
  let svg = @dmd.render_sindy_svg(ds, res)
  assert_true(svg.has_prefix("<svg "))
  assert_true(svg.contains("Sparse Coefficient Matrix"))
  let html = @dmd.render_sindy_html(ds, res, cert)
  assert_true(html.has_prefix("<!DOCTYPE html>"))
  assert_true(html.contains("dx/dt ="))
}

///|
test "render_dmdc_svg_and_html_well_formed" {
  let ds = unwrap_ok(@dmd.parse_dmd_csv(@dmd.demo_forced_actuator_csv()))
  let res = unwrap_ok(@dmd.fit_dmdc(ds, @dmd.DmdcConfig::default()))
  let cert = @dmd.audit_dmdc(ds, res, @dmd.AuditConfig::default())
  let svg = @dmd.render_dmdc_svg(ds, res)
  assert_true(svg.has_prefix("<svg "))
  let html = @dmd.render_dmdc_html(ds, res, cert)
  assert_true(html.has_prefix("<!DOCTYPE html>"))
  assert_true(html.contains("CERTIFIED"))
}

///|
test "json_serializers_emit_schema_version_and_valid_structure" {
  let ds = unwrap_ok(@dmd.parse_dmd_csv(@dmd.demo_coupled_oscillator_csv()))
  let res = unwrap_ok(
    @dmd.fit_dmd(ds, {
      svd_rank: @dmd.Fixed(4),
      exact_modes: true,
      stability_tol: 1.0e-3,
    }),
  )
  let cert = @dmd.audit_dmd(ds, res, @dmd.AuditConfig::default())
  let j_dmd = @dmd.dmd_result_to_json(ds, res, Some(cert))
  assert_true(j_dmd.contains("\"schema_version\":\"1.0.0\""))
  assert_true(j_dmd.contains("\"certified\":true"))
  let fc = unwrap_ok(@dmd.forecast_dmd(res, 140))
  let j_fc = @dmd.forecast_to_json(ds, res, fc)
  assert_true(j_fc.contains("\"n_steps\":140"))
  let j_diff = @dmd.diff_to_json(@dmd.diff_dmd_results(res, res, 1.0e-12))
  assert_true(j_diff.contains("\"within_tolerance\":true"))
  let j_err = @dmd.error_to_json(@dmd.InvalidInput("bad rank"))
  assert_true(j_err.contains("\"ok\":false"))
}

///|
test "time_unit_ns_us_ms_s_min_h_si_invariance" {
  let base_ds = unwrap_ok(
    @dmd.parse_dmd_csv(@dmd.demo_coupled_oscillator_csv()),
  )
  let cfg : @dmd.DmdConfig = {
    svd_rank: @dmd.Fixed(4),
    exact_modes: true,
    stability_tol: 1.0e-3,
  }
  let base_res = unwrap_ok(@dmd.fit_dmd(base_ds, cfg))
  let base_cert = @dmd.audit_dmd(base_ds, base_res, @dmd.AuditConfig::default())
  let units : Array[@dmd.TimeUnit] = [
    @dmd.Nanoseconds,
    @dmd.Microseconds,
    @dmd.Milliseconds,
    @dmd.Minutes,
    @dmd.Hours,
  ]
  for i = 0; i < units.length(); i = i + 1 {
    let u = units[i]
    let scaled_ds : @dmd.SnapshotDataset = {
      ..base_ds,
      time_unit: u,
      dt_raw: base_ds.dt_seconds / u.to_seconds(),
    }
    let csv = @dmd.encode_dmd_csv(scaled_ds)
    let reparsed = unwrap_ok(@dmd.parse_dmd_csv(csv))
    assert_eq(reparsed.time_unit, u)
    assert_near(reparsed.dt_seconds, base_ds.dt_seconds, 1.0e-14)
    let r = unwrap_ok(@dmd.fit_dmd(reparsed, cfg))
    let diff = @dmd.diff_dmd_results(base_res, r, 1.0e-11)
    assert_true(diff.within_tolerance)
    let cert = @dmd.audit_dmd(reparsed, r, @dmd.AuditConfig::default())
    assert_true(cert.certified)
    assert_eq(cert.sha256_fingerprint, base_cert.sha256_fingerprint)
  }
}

///|
test "dmd_optimal_amplitudes_reduces_noisy_rrmse_and_audits" {
  let ds = unwrap_ok(@dmd.parse_dmd_csv(@dmd.demo_noisy_oscillator_csv()))
  let cfg : @dmd.DmdConfig = {
    svd_rank: @dmd.Fixed(4),
    exact_modes: true,
    stability_tol: 1.0e-3,
  }
  let plain = unwrap_ok(@dmd.fit_dmd(ds, cfg))
  let opt = unwrap_ok(@dmd.fit_dmd_opt(ds, cfg))
  assert_eq(opt.variant, "exact_dmd_opt")
  assert_true(opt.rrmse < plain.rrmse * 0.75)
  let cert = @dmd.audit_dmd(ds, opt, @dmd.AuditConfig::default())
  assert_true(cert.certified)
}

///|
test "dmd_optimal_amplitudes_exact_on_noiseless_oscillator" {
  let ds = unwrap_ok(@dmd.parse_dmd_csv(@dmd.demo_coupled_oscillator_csv()))
  let opt = unwrap_ok(
    @dmd.fit_dmd_opt(ds, {
      svd_rank: @dmd.Fixed(4),
      exact_modes: true,
      stability_tol: 1.0e-3,
    }),
  )
  assert_true(opt.rrmse < 1.0e-12)
  assert_true(@dmd.audit_dmd(ds, opt, @dmd.AuditConfig::default()).certified)
}

///|
test "tlsq_dmd_denoises_noisy_oscillator_and_audits" {
  let ds = unwrap_ok(@dmd.parse_dmd_csv(@dmd.demo_noisy_oscillator_csv()))
  let cfg : @dmd.DmdConfig = {
    svd_rank: @dmd.Fixed(4),
    exact_modes: true,
    stability_tol: 1.0e-3,
  }
  let plain = unwrap_ok(@dmd.fit_dmd(ds, cfg))
  let tlsq = unwrap_ok(@dmd.fit_tlsq_dmd(ds, 4, cfg, true))
  assert_eq(tlsq.variant, "tlsq_dmd")
  assert_true(tlsq.rrmse < plain.rrmse * 0.5)
  // Both audit_dmd (when tlsq_rank == rank) and audit_tlsq_dmd certify cleanly
  assert_true(@dmd.audit_dmd(ds, tlsq, @dmd.AuditConfig::default()).certified)
  assert_true(
    @dmd.audit_tlsq_dmd(ds, tlsq, 4, @dmd.AuditConfig::default()).certified,
  )
  // Also test tlsq_rank != rank (tlsq_rank=6, svd_rank=4) via audit_tlsq_dmd
  let tlsq6 = unwrap_ok(@dmd.fit_tlsq_dmd(ds, 6, cfg, true))
  assert_true(
    @dmd.audit_tlsq_dmd(ds, tlsq6, 6, @dmd.AuditConfig::default()).certified,
  )
}

///|
test "tlsq_dmd_invalid_rank_rejected" {
  let ds = unwrap_ok(@dmd.parse_dmd_csv(@dmd.demo_noisy_oscillator_csv()))
  assert_true(
    @dmd.fit_tlsq_dmd(ds, 0, @dmd.DmdConfig::default(), false) is Err(_),
  )
}

///|
test "dmd_pairs_recovers_modes_from_shuffled_non_sequential_pairs" {
  let ds = unwrap_ok(@dmd.parse_dmd_csv(@dmd.demo_coupled_oscillator_csv()))
  let m = ds.states.cols
  let n = ds.states.rows
  let k_pairs = m - 1
  // Permute snapshot pairs non-sequentially (stride 7 mod k_pairs, gcd(7, 119)=7 -> use stride 5, gcd(5,119)=1)
  let x_mat = @dmd.DenseMatrix::zeros(n, k_pairs)
  let y_mat = @dmd.DenseMatrix::zeros(n, k_pairs)
  for j = 0; j < k_pairs; j = j + 1 {
    let src = j * 5 % k_pairs
    for s = 0; s < n; s = s + 1 {
      x_mat.set(s, j, ds.states.get(s, src))
      y_mat.set(s, j, ds.states.get(s, src + 1))
    }
  }
  let cfg : @dmd.DmdConfig = {
    svd_rank: @dmd.Fixed(4),
    exact_modes: true,
    stability_tol: 1.0e-3,
  }
  let seq_res = unwrap_ok(@dmd.fit_dmd(ds, cfg))
  let pair_res = unwrap_ok(@dmd.fit_dmd_pairs(x_mat, y_mat, ds.dt_seconds, cfg))
  assert_eq(pair_res.variant, "paired_dmd")
  assert_true(pair_res.rrmse < 1.0e-12)
  let diff = @dmd.diff_dmd_results(seq_res, pair_res, 1.0e-11)
  assert_true(diff.within_tolerance)
}

///|
test "hankel_fb_dmd_sets_variant_and_passes_strict_atilde_audit" {
  let ds = unwrap_ok(@dmd.parse_dmd_csv(@dmd.demo_standing_wave_csv()))
  let res = unwrap_ok(
    @dmd.fit_hankel_dmd(ds, {
      delays: 10,
      svd_rank: @dmd.Fixed(4),
      exact_modes: true,
      use_fb: true,
      stability_tol: 1.0e-3,
    }),
  )
  assert_eq(res.variant, "hankel_fb_dmd")
  assert_true(res.rrmse < 1.0e-10)
  let cert = @dmd.audit_dmd(ds, res, @dmd.AuditConfig::default())
  assert_true(cert.certified)
}

///|
test "sindy_multi_trajectory_lorenz_discovers_exact_7_terms" {
  let dt = 0.01
  let sigma = 10.0
  let rho = 28.0
  let beta = 8.0 / 3.0
  let gen_traj = fn(x0 : Array[Double], m : Int32) -> @dmd.DenseMatrix {
    let mat = @dmd.DenseMatrix::zeros(3, m)
    let mut s = x0.copy()
    let h = dt / 10.0
    for k = 0; k < m; k = k + 1 {
      mat.set(0, k, s[0])
      mat.set(1, k, s[1])
      mat.set(2, k, s[2])
      for _sub = 0; _sub < 10; _sub = _sub + 1 {
        let f = fn(v : Array[Double]) -> Array[Double] {
          [
            sigma * (v[1] - v[0]),
            v[0] * (rho - v[2]) - v[1],
            v[0] * v[1] - beta * v[2],
          ]
        }
        let k1 = f(s)
        let k2 = f([
          s[0] + 0.5 * h * k1[0],
          s[1] + 0.5 * h * k1[1],
          s[2] + 0.5 * h * k1[2],
        ])
        let k3 = f([
          s[0] + 0.5 * h * k2[0],
          s[1] + 0.5 * h * k2[1],
          s[2] + 0.5 * h * k2[2],
        ])
        let k4 = f([s[0] + h * k3[0], s[1] + h * k3[1], s[2] + h * k3[2]])
        s = [
          s[0] + h / 6.0 * (k1[0] + 2.0 * k2[0] + 2.0 * k3[0] + k4[0]),
          s[1] + h / 6.0 * (k1[1] + 2.0 * k2[1] + 2.0 * k3[1] + k4[1]),
          s[2] + h / 6.0 * (k1[2] + 2.0 * k2[2] + 2.0 * k3[2] + k4[2]),
        ]
      }
    }
    mat
  }
  let t1 = gen_traj([-8.0, 8.0, 27.0], 110)
  let t2 = gen_traj([5.0, -4.0, 20.0], 110)
  let t3 = gen_traj([1.0, 2.0, 15.0], 110)
  let res = unwrap_ok(
    @dmd.fit_sindy_multi([t1, t2, t3], ["x", "y", "z"], dt, {
      poly_degree: 2,
      include_bias: true,
      fourier_n_freq: 0,
      diff_method: @dmd.Central4,
      optimizer: @dmd.STLSQ(0.5, 1.0e-5, 25),
    }),
  )
  assert_eq(res.nonzero_terms, 7)
  assert_true(res.derivative_rrmse < 1.0e-3)
  assert_true(res.rollout_rrmse < 5.0e-3)
  assert_near(res.coefficients.get(1, 0), -10.0, 5.0e-3)
  assert_near(res.coefficients.get(2, 0), 10.0, 5.0e-3)
  assert_near(res.coefficients.get(1, 1), 28.0, 5.0e-3)
}

///|
test "sindy_multi_trajectory_rejects_empty_and_mismatched_dims" {
  assert_true(
    @dmd.fit_sindy_multi([], ["x"], 0.01, @dmd.SindyConfig::default()) is Err(_),
  )
  let a = @dmd.DenseMatrix::zeros(2, 10)
  let b = @dmd.DenseMatrix::zeros(3, 10)
  assert_true(
    @dmd.fit_sindy_multi([a, b], ["x", "y"], 0.01, @dmd.SindyConfig::default())
    is Err(_),
  )
}

///|
test "sindyc_duffing_discovers_exact_5_terms_and_passes_audit" {
  let ds = unwrap_ok(@dmd.parse_dmd_csv(@dmd.demo_duffing_sindyc_csv()))
  let scfg : @dmd.SindyConfig = {
    poly_degree: 3,
    include_bias: true,
    fourier_n_freq: 0,
    diff_method: @dmd.Central4,
    optimizer: @dmd.STLSQ(0.15, 1.0e-5, 25),
  }
  let res = unwrap_ok(@dmd.fit_sindy_control(ds, scfg))
  assert_eq(res.nonzero_terms, 5)
  assert_true(res.derivative_rrmse < 1.0e-4)
  assert_true(res.rollout_rrmse < 1.0e-3)
  let eq1 = @dmd.format_sindy_equation(res.equations[1])
  assert_true(eq1.contains("x^3"))
  assert_true(eq1.contains("*u"))
  let cert = @dmd.audit_sindy_control(
    ds,
    res,
    scfg,
    @dmd.AuditConfig::default(),
  )
  assert_true(cert.certified)
}

///|
test "sindyc_sr3_duffing_discovers_exact_5_terms" {
  let ds = unwrap_ok(@dmd.parse_dmd_csv(@dmd.demo_duffing_sindyc_csv()))
  let scfg : @dmd.SindyConfig = {
    poly_degree: 3,
    include_bias: true,
    fourier_n_freq: 0,
    diff_method: @dmd.Central4,
    optimizer: @dmd.SR3(0.15, 1.0, false, 80),
  }
  let res = unwrap_ok(@dmd.fit_sindy_control(ds, scfg))
  assert_eq(res.nonzero_terms, 5)
  assert_true(
    @dmd.audit_sindy_control(ds, res, scfg, @dmd.AuditConfig::default()).certified,
  )
}

///|
test "sindyc_rejects_dataset_without_controls" {
  let ds = unwrap_ok(@dmd.parse_dmd_csv(@dmd.demo_lorenz_csv()))
  assert_true(@dmd.fit_sindy_control(ds, @dmd.SindyConfig::default()) is Err(_))
}

///|
test "cylinder_wake_meanfield_sindy_discovers_exact_9_terms" {
  let ds = unwrap_ok(@dmd.parse_dmd_csv(@dmd.demo_cylinder_wake_csv()))
  let scfg : @dmd.SindyConfig = {
    poly_degree: 2,
    include_bias: true,
    fourier_n_freq: 0,
    diff_method: @dmd.Central4,
    optimizer: @dmd.STLSQ(0.1, 1.0e-5, 25),
  }
  let res = unwrap_ok(@dmd.fit_sindy(ds, scfg))
  assert_eq(res.nonzero_terms, 9)
  assert_true(res.derivative_rrmse < 1.0e-4)
  assert_true(res.rollout_rrmse < 1.0e-4)
  assert_true(
    @dmd.audit_sindy(ds, res, scfg, @dmd.AuditConfig::default()).certified,
  )
}

///|
test "lynx_hare_1900_1920_empirical_ecology_hankel_and_sindy" {
  let ds = unwrap_ok(@dmd.parse_dmd_csv(@dmd.demo_lynx_hare_1900_1920_csv()))
  assert_eq(ds.states.rows, 2)
  assert_eq(ds.states.cols, 21)
  assert_near(ds.states.get(0, 0), 30.0, 1.0e-12)
  assert_near(ds.states.get(1, 0), 4.0, 1.0e-12)
  assert_near(ds.states.get(0, 20), 24.7, 1.0e-12)
  assert_near(ds.states.get(1, 20), 8.6, 1.0e-12)
  let hk = unwrap_ok(
    @dmd.fit_hankel_dmd(ds, {
      delays: 5,
      svd_rank: @dmd.Fixed(6),
      exact_modes: true,
      use_fb: false,
      stability_tol: 1.0e-2,
    }),
  )
  // Dominant non-DC oscillatory mode recovers ~9-10 year predator-prey cycle
  let mut found_cycle = false
  for i = 0; i < hk.modes.length(); i = i + 1 {
    let m = hk.modes[i]
    if m.frequency_hz > 0.08 &&
      m.frequency_hz < 0.13 &&
      m.period_seconds > 7.5 &&
      m.period_seconds < 12.5 {
      found_cycle = true
    }
  }
  assert_true(found_cycle)
  // Independent audit certifies operator & reconstruction when threshold allows empirical noise
  let acfg : @dmd.AuditConfig = {
    ..@dmd.AuditConfig::default(),
    max_rrmse: 0.45,
  }
  assert_true(@dmd.audit_dmd(ds, hk, acfg).certified)
}

///|
test "p0_5_tamper_hankel_atilde_rejected" {
  let ds = unwrap_ok(@dmd.parse_dmd_csv(@dmd.demo_standing_wave_csv()))
  let res = unwrap_ok(
    @dmd.fit_hankel_dmd(ds, {
      delays: 12,
      svd_rank: @dmd.Fixed(4),
      exact_modes: true,
      use_fb: false,
      stability_tol: 1.0e-3,
    }),
  )
  assert_true(@dmd.audit_dmd(ds, res, @dmd.AuditConfig::default()).certified)
  let bad_atilde = res.atilde.clone()
  bad_atilde.set(0, 0, bad_atilde.get(0, 0) + 0.05)
  let tampered : @dmd.DmdResult = { ..res, atilde: bad_atilde, }
  assert_false(
    @dmd.audit_dmd(ds, tampered, @dmd.AuditConfig::default()).certified,
  )
}

///|
test "p0_5_tamper_hankel_fb_atilde_rejected" {
  let ds = unwrap_ok(@dmd.parse_dmd_csv(@dmd.demo_standing_wave_csv()))
  let res = unwrap_ok(
    @dmd.fit_hankel_dmd(ds, {
      delays: 10,
      svd_rank: @dmd.Fixed(4),
      exact_modes: true,
      use_fb: true,
      stability_tol: 1.0e-3,
    }),
  )
  assert_true(@dmd.audit_dmd(ds, res, @dmd.AuditConfig::default()).certified)
  let bad_atilde = res.atilde.clone()
  bad_atilde.set(1, 0, bad_atilde.get(1, 0) + 0.04)
  let tampered : @dmd.DmdResult = { ..res, atilde: bad_atilde, }
  assert_false(
    @dmd.audit_dmd(ds, tampered, @dmd.AuditConfig::default()).certified,
  )
}

///|
test "p0_5_tamper_tlsq_atilde_rejected" {
  let ds = unwrap_ok(@dmd.parse_dmd_csv(@dmd.demo_noisy_oscillator_csv()))
  let res = unwrap_ok(
    @dmd.fit_tlsq_dmd(
      ds,
      4,
      { svd_rank: @dmd.Fixed(4), exact_modes: true, stability_tol: 1.0e-3, },
      true,
    ),
  )
  let bad_atilde = res.atilde.clone()
  bad_atilde.set(0, 1, bad_atilde.get(0, 1) + 0.05)
  let tampered : @dmd.DmdResult = { ..res, atilde: bad_atilde, }
  assert_false(
    @dmd.audit_tlsq_dmd(ds, tampered, 4, @dmd.AuditConfig::default()).certified,
  )
}

///|
test "p0_5_tamper_sindyc_coefficient_and_rrmse_rejected" {
  let ds = unwrap_ok(@dmd.parse_dmd_csv(@dmd.demo_duffing_sindyc_csv()))
  let scfg : @dmd.SindyConfig = {
    poly_degree: 3,
    include_bias: true,
    fourier_n_freq: 0,
    diff_method: @dmd.Central4,
    optimizer: @dmd.STLSQ(0.15, 1.0e-5, 25),
  }
  let res = unwrap_ok(@dmd.fit_sindy_control(ds, scfg))
  let bad_c = res.coefficients.clone()
  bad_c.set(1, 1, bad_c.get(1, 1) + 0.25)
  let tampered_c : @dmd.SindyResult = { ..res, coefficients: bad_c, }
  assert_false(
    @dmd.audit_sindy_control(ds, tampered_c, scfg, @dmd.AuditConfig::default()).certified,
  )
  let tampered_r : @dmd.SindyResult = {
    ..res,
    rollout_rrmse: res.rollout_rrmse + 0.05,
  }
  assert_false(
    @dmd.audit_sindy_control(ds, tampered_r, scfg, @dmd.AuditConfig::default()).certified,
  )
}

///|
test "svg_sindy_high_degree_preserves_all_active_rows" {
  // Degree-3 Duffing SINDYc has 20 features; x^3 is at index 10 and must be rendered
  let ds = unwrap_ok(@dmd.parse_dmd_csv(@dmd.demo_duffing_sindyc_csv()))
  let scfg : @dmd.SindyConfig = {
    poly_degree: 3,
    include_bias: true,
    fourier_n_freq: 0,
    diff_method: @dmd.Central4,
    optimizer: @dmd.STLSQ(0.15, 1.0e-5, 25),
  }
  let res = unwrap_ok(@dmd.fit_sindy_control(ds, scfg))
  let svg = @dmd.render_sindy_svg(ds, res)
  assert_true(svg.contains("x^3"))
  assert_true(svg.contains(">u<"))
  assert_true(svg.contains("dv/dt"))
}

///|
test "parser_rejects_duplicate_name_controls_empty_controls_and_post_header_directives" {
  let dup_name = "# NAME: a\n# NAME: b\nt,x\n0,1\n1,2\n2,3\n"
  assert_true(@dmd.parse_dmd_csv(dup_name) is Err(_))
  let dup_ctrl = "# CONTROLS: u\n# CONTROLS: u\nt,x,u\n0,1,0\n1,2,0\n2,3,0\n"
  assert_true(@dmd.parse_dmd_csv(dup_ctrl) is Err(_))
  let empty_ctrl = "# CONTROLS:   \nt,x\n0,1\n1,2\n2,3\n"
  assert_true(@dmd.parse_dmd_csv(empty_ctrl) is Err(_))
  let late_dir = "t,x\n0,1\n# TIME_UNIT: ms\n1,2\n2,3\n"
  assert_true(@dmd.parse_dmd_csv(late_dir) is Err(_))
}

///|
test "parser_encode_roundtrip_controls_and_non_zero_t0" {
  let raw = "# NAME: shifted_ctrl\n# TIME_UNIT: h\n# CONTROLS: u0\nt,x0,u0\n2.5,1.0,0.5\n3.0,1.2,0.4\n3.5,1.5,0.3\n4.0,1.7,0.2\n"
  let ds = unwrap_ok(@dmd.parse_dmd_csv(raw))
  assert_eq(ds.time_unit, @dmd.Hours)
  assert_near(ds.dt_seconds, 1800.0, 1.0e-12)
  assert_near(ds.times_seconds[0], 9000.0, 1.0e-12)
  let re = unwrap_ok(@dmd.parse_dmd_csv(@dmd.encode_dmd_csv(ds)))
  assert_eq(re.time_unit, @dmd.Hours)
  assert_near(re.dt_seconds, ds.dt_seconds, 1.0e-12)
  assert_near(re.times_seconds[0], ds.times_seconds[0], 1.0e-12)
  assert_eq(re.control_names.length(), 1)
}

///|
test "fb_dmd_opt_combines_debiasing_with_optimal_amplitudes" {
  let ds = unwrap_ok(@dmd.parse_dmd_csv(@dmd.demo_noisy_oscillator_csv()))
  let cfg : @dmd.DmdConfig = {
    svd_rank: @dmd.Fixed(4),
    exact_modes: false,
    stability_tol: 1.0e-3,
  }
  let fb = unwrap_ok(@dmd.fit_fb_dmd(ds, cfg))
  let fb_opt = unwrap_ok(@dmd.fit_fb_dmd_opt(ds, cfg))
  assert_true(fb_opt.rrmse < fb.rrmse)
  assert_true(@dmd.audit_dmd(ds, fb_opt, @dmd.AuditConfig::default()).certified)
}

///|
test "forecast_and_predict_at_times_on_hankel_dmd_accurate" {
  let ds = unwrap_ok(@dmd.parse_dmd_csv(@dmd.demo_standing_wave_csv()))
  let hk = unwrap_ok(
    @dmd.fit_hankel_dmd(ds, {
      delays: 12,
      svd_rank: @dmd.Fixed(4),
      exact_modes: true,
      use_fb: false,
      stability_tol: 1.0e-3,
    }),
  )
  // Extrapolate 30 steps past training window (150 -> 180) and compare against exact analytical wave
  let fc = unwrap_ok(@dmd.forecast_dmd(hk, 180))
  let w1 = 2.0 * @math.PI * 0.5
  let w2 = 2.0 * @math.PI * 1.6
  for k = 150; k < 180; k = k + 1 {
    let t = k.to_double() * 0.02
    let y_true = 1.2 * @math.cos(w1 * t) +
      0.7 * @math.exp(-0.12 * t) * @math.cos(w2 * t + 0.4)
    assert_near(fc.get(0, k), y_true, 1.0e-8)
  }
  // Off-grid continuous prediction at non-integer sample times
  let ts = [0.015, 0.735, 2.415, 3.255]
  let pred = unwrap_ok(@dmd.predict_dmd_at_times(hk, ts))
  for i = 0; i < ts.length(); i = i + 1 {
    let t = ts[i]
    let y_true = 1.2 * @math.cos(w1 * t) +
      0.7 * @math.exp(-0.12 * t) * @math.cos(w2 * t + 0.4)
    assert_near(pred.get(0, i), y_true, 1.0e-8)
  }
}

///|
test "dmd_pairs_audit_and_p0_5_tamper_rejected" {
  let ds = unwrap_ok(@dmd.parse_dmd_csv(@dmd.demo_coupled_oscillator_csv()))
  let n = ds.states.rows
  let k_pairs = ds.states.cols - 1
  let x_mat = @dmd.DenseMatrix::zeros(n, k_pairs)
  let y_mat = @dmd.DenseMatrix::zeros(n, k_pairs)
  for j = 0; j < k_pairs; j = j + 1 {
    let src = j * 5 % k_pairs
    for s = 0; s < n; s = s + 1 {
      x_mat.set(s, j, ds.states.get(s, src))
      y_mat.set(s, j, ds.states.get(s, src + 1))
    }
  }
  let res = unwrap_ok(
    @dmd.fit_dmd_pairs(x_mat, y_mat, ds.dt_seconds, {
      svd_rank: @dmd.Fixed(4),
      exact_modes: true,
      stability_tol: 1.0e-3,
    }),
  )
  let acfg = @dmd.AuditConfig::default()
  assert_true(
    @dmd.audit_dmd_pairs(x_mat, y_mat, ds.dt_seconds, res, acfg).certified,
  )
  // Tamper atilde -> rejected
  let bad_at = res.atilde.clone()
  bad_at.set(0, 0, bad_at.get(0, 0) + 0.05)
  assert_false(
    @dmd.audit_dmd_pairs(
      x_mat,
      y_mat,
      ds.dt_seconds,
      { ..res, atilde: bad_at, },
      acfg,
    ).certified,
  )
  // Fake rrmse -> rejected
  assert_false(
    @dmd.audit_dmd_pairs(
      x_mat,
      y_mat,
      ds.dt_seconds,
      { ..res, rrmse: res.rrmse + 0.05, },
      acfg,
    ).certified,
  )
}

///|
test "sindy_multi_audit_and_p0_5_tamper_rejected" {
  let ds = unwrap_ok(@dmd.parse_dmd_csv(@dmd.demo_lorenz_csv()))
  let t1 = unwrap_ok(ds.states.slice_cols(0, 110))
  let t2 = unwrap_ok(ds.states.slice_cols(110, 220))
  let scfg : @dmd.SindyConfig = {
    poly_degree: 2,
    include_bias: true,
    fourier_n_freq: 0,
    diff_method: @dmd.Central4,
    optimizer: @dmd.STLSQ(0.5, 1.0e-5, 25),
  }
  let res = unwrap_ok(
    @dmd.fit_sindy_multi([t1, t2], ds.state_names, ds.dt_seconds, scfg),
  )
  assert_eq(res.nonzero_terms, 7)
  let acfg = @dmd.AuditConfig::default()
  assert_true(
    @dmd.audit_sindy_multi([t1, t2], ds.dt_seconds, res, scfg, acfg).certified,
  )
  let bad_c = res.coefficients.clone()
  bad_c.set(1, 0, bad_c.get(1, 0) + 0.3)
  assert_false(
    @dmd.audit_sindy_multi(
      [t1, t2],
      ds.dt_seconds,
      { ..res, coefficients: bad_c, },
      scfg,
      acfg,
    ).certified,
  )
}

///|
test "dmdc_known_b_audit_and_tamper_rejected" {
  let ds = unwrap_ok(@dmd.parse_dmd_csv(@dmd.demo_forced_actuator_csv()))
  let b_known = unwrap_ok(
    @dmd.DenseMatrix::new(3, 2, [0.15, 0.0, 0.05, 0.12, 0.0, 0.18]),
  )
  let res = unwrap_ok(
    @dmd.fit_dmdc(ds, {
      rank_input: @dmd.Full,
      rank_output: @dmd.Full,
      known_b: Some(b_known),
      stability_tol: 1.0e-3,
    }),
  )
  assert_true(res.known_b)
  assert_true(res.one_step_rrmse < 1.0e-13)
  assert_true(res.rollout_rrmse < 1.0e-13)
  let acfg = @dmd.AuditConfig::default()
  assert_true(@dmd.audit_dmdc(ds, res, acfg).certified)
  let bad_a = res.a_matrix.clone()
  bad_a.set(0, 0, bad_a.get(0, 0) + 0.1)
  assert_false(@dmd.audit_dmdc(ds, { ..res, a_matrix: bad_a, }, acfg).certified)
}

///|
test "sindy_sr3_l1_soft_threshold_and_audit" {
  let ds = unwrap_ok(@dmd.parse_dmd_csv(@dmd.demo_lotka_volterra_csv()))
  let scfg : @dmd.SindyConfig = {
    poly_degree: 2,
    include_bias: true,
    fourier_n_freq: 0,
    diff_method: @dmd.Central4,
    optimizer: @dmd.SR3(0.2, 1.0, true, 120),
  }
  let res = unwrap_ok(@dmd.fit_sindy(ds, scfg))
  assert_eq(res.nonzero_terms, 4)
  assert_true(
    @dmd.audit_sindy(ds, res, scfg, @dmd.AuditConfig::default()).certified,
  )
}

///|
test "dmd_gavish_donoho_and_energy_rank_strategies_audit" {
  // Energy(0.9999) retains all 4 modes on full-rank 4x119 coupled oscillator
  let ds_osc = unwrap_ok(@dmd.parse_dmd_csv(@dmd.demo_coupled_oscillator_csv()))
  let r_en = unwrap_ok(
    @dmd.fit_dmd(ds_osc, {
      svd_rank: @dmd.Energy(0.9999),
      exact_modes: true,
      stability_tol: 1.0e-3,
    }),
  )
  assert_eq(r_en.rank, 4)
  assert_true(
    @dmd.audit_dmd(ds_osc, r_en, @dmd.AuditConfig::default()).certified,
  )
  // Gavish-Donoho optimal hard threshold recovers exact rank 4 on 12x139 Hankel matrix
  let ds_wave = unwrap_ok(@dmd.parse_dmd_csv(@dmd.demo_standing_wave_csv()))
  let r_gd = unwrap_ok(
    @dmd.fit_hankel_dmd(ds_wave, @dmd.HankelConfig::default(12)),
  )
  assert_eq(r_gd.rank, 4)
  assert_true(r_gd.rrmse < 1.0e-11)
  assert_true(
    @dmd.audit_dmd(ds_wave, r_gd, @dmd.AuditConfig::default()).certified,
  )
}

///|
test "dmd_single_state_and_1x1_schur_edge_case" {
  let m = 40
  let dt = 0.05
  let states = @dmd.DenseMatrix::zeros(1, m)
  for k = 0; k < m; k = k + 1 {
    states.set(0, k, 2.5 * @math.exp(-0.5 * k.to_double() * dt))
  }
  let res = unwrap_ok(
    @dmd.fit_dmd_matrix(states, dt, @dmd.DmdConfig::default()),
  )
  assert_eq(res.rank, 1)
  assert_near(res.modes[0].growth_rate, -0.5, 1.0e-12)
  assert_near(res.modes[0].frequency_hz, 0.0, 1.0e-12)
  assert_true(res.rrmse < 1.0e-13)
}

///|
test "sindy_fourier_pendulum_passes_independent_audit" {
  let buf = StringBuilder()
  buf.write_string(
    "# NAME: pendulum_fourier\n# DT: 0.02\n# TIME_UNIT: s\nt,theta,omega\n",
  )
  let dt = 0.02
  let h = dt / 10.0
  let mut th = 1.4
  let mut om = 0.0
  for k = 0; k < 200; k = k + 1 {
    buf.write_string((k.to_double() * dt).to_string())
    buf.write_string(",")
    buf.write_string(th.to_string())
    buf.write_string(",")
    buf.write_string(om.to_string())
    buf.write_string("\n")
    for _s = 0; _s < 10; _s = _s + 1 {
      let k1t = om
      let k1o = -3.0 * @math.sin(th) - 0.25 * om
      let k2t = om + 0.5 * h * k1o
      let k2o = -3.0 * @math.sin(th + 0.5 * h * k1t) - 0.25 * k2t
      let k3t = om + 0.5 * h * k2o
      let k3o = -3.0 * @math.sin(th + 0.5 * h * k2t) - 0.25 * k3t
      let k4t = om + h * k3o
      let k4o = -3.0 * @math.sin(th + h * k3t) - 0.25 * k4t
      th = th + h / 6.0 * (k1t + 2.0 * k2t + 2.0 * k3t + k4t)
      om = om + h / 6.0 * (k1o + 2.0 * k2o + 2.0 * k3o + k4o)
    }
  }
  let ds = unwrap_ok(@dmd.parse_dmd_csv(buf.to_string()))
  let scfg : @dmd.SindyConfig = {
    poly_degree: 1,
    include_bias: false,
    fourier_n_freq: 1,
    diff_method: @dmd.Central4,
    optimizer: @dmd.STLSQ(0.15, 1.0e-5, 25),
  }
  let res = unwrap_ok(@dmd.fit_sindy(ds, scfg))
  assert_eq(res.nonzero_terms, 3)
  assert_true(
    @dmd.audit_sindy(ds, res, scfg, @dmd.AuditConfig::default()).certified,
  )
}

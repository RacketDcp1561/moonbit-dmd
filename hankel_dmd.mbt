///|
/// Build a Takens time-delay Hankel embedding matrix H of shape (n * d) x (m - d + 1)
/// from a snapshot matrix of shape n x m.
pub fn build_hankel_matrix(
  snapshots : DenseMatrix,
  delays : Int32,
) -> Result[DenseMatrix, DmdError] {
  if delays <= 0 {
    return Err(InvalidInput("Hankel delays must be >= 1"))
  }
  let n = snapshots.rows
  let m = snapshots.cols
  let h_cols = m - delays + 1
  if h_cols < 3 {
    return Err(
      InvalidInput(
        "not enough snapshots (" +
        m.to_string() +
        ") for delays=" +
        delays.to_string() +
        " (need at least delays + 2 snapshots)",
      ),
    )
  }
  let h = DenseMatrix::zeros(n * delays, h_cols)
  for d = 0; d < delays; d = d + 1 {
    for s = 0; s < n; s = s + 1 {
      let row_idx = d * n + s
      for j = 0; j < h_cols; j = j + 1 {
        h.set(row_idx, j, snapshots.get(s, j + d))
      }
    }
  }
  Ok(h)
}

///|
/// Anti-diagonal averaging to de-embed a reconstructed Hankel matrix (n*d x h_cols)
/// back to a physical trajectory (n x (h_cols + d - 1)).
pub fn deembed_hankel_matrix(
  hankel : DenseMatrix,
  n_states : Int32,
  delays : Int32,
) -> Result[DenseMatrix, DmdError] {
  if n_states <= 0 || delays <= 0 || hankel.rows != n_states * delays {
    return Err(DimensionMismatch("invalid dimensions for Hankel de-embedding"))
  }
  let h_cols = hankel.cols
  let m = h_cols + delays - 1
  let out = DenseMatrix::zeros(n_states, m)
  let counts = Array::make(m, 0)
  for d = 0; d < delays; d = d + 1 {
    for j = 0; j < h_cols; j = j + 1 {
      let t = j + d
      counts[t] = counts[t] + 1
      for s = 0; s < n_states; s = s + 1 {
        out.set(s, t, out.get(s, t) + hankel.get(d * n_states + s, j))
      }
    }
  }
  for t = 0; t < m; t = t + 1 {
    let c = counts[t].to_double()
    if c > 0.0 {
      for s = 0; s < n_states; s = s + 1 {
        out.set(s, t, out.get(s, t) / c)
      }
    }
  }
  Ok(out)
}

///|
/// Fit Time-Delay Hankel DMD (HAVOK / Takens-embedded Koopman DMD) to a snapshot matrix.
/// Accurately resolves standing waves and low-dimensional / scalar multi-frequency signals
/// where rank-1 snapshot DMD cannot represent complex conjugate oscillations.
pub fn fit_hankel_dmd_matrix(
  snapshots : DenseMatrix,
  dt_seconds : Double,
  config : HankelConfig,
) -> Result[DmdResult, DmdError] {
  if config.delays < 2 {
    return Err(InvalidInput("Hankel-DMD requires delays >= 2"))
  }
  let n = snapshots.rows
  let m = snapshots.cols
  let h = match build_hankel_matrix(snapshots, config.delays) {
    Ok(mat) => mat
    Err(e) => return Err(e)
  }
  let base_cfg : DmdConfig = {
    svd_rank: config.svd_rank,
    exact_modes: config.exact_modes,
    stability_tol: config.stability_tol,
  }
  let h_res = if config.use_fb {
    match fit_fb_dmd_matrix(h, dt_seconds, base_cfg) {
      Ok(r) => r
      Err(e) => return Err(e)
    }
  } else {
    match fit_dmd_matrix(h, dt_seconds, base_cfg) {
      Ok(r) => r
      Err(e) => return Err(e)
    }
  }
  let reconstructed = match
    deembed_hankel_matrix(h_res.reconstructed, n, config.delays) {
    Ok(mat) => mat
    Err(e) => return Err(e)
  }
  let (rrmse, max_abs_error) = match
    relative_frobenius_error(snapshots, reconstructed) {
    Ok(pair) => pair
    Err(e) => return Err(e)
  }
  Ok({
    variant: if config.use_fb {
      "hankel_fb_dmd"
    } else {
      "hankel_dmd"
    },
    n_states: n,
    n_snapshots: m,
    rank: h_res.rank,
    dt_seconds,
    delay_embeddings: config.delays,
    singular_values: h_res.singular_values,
    atilde: h_res.atilde,
    modes: h_res.modes,
    reconstructed,
    rrmse,
    max_abs_error,
  })
}

///|
/// Fit Time-Delay Hankel DMD to a parsed SnapshotDataset.
pub fn fit_hankel_dmd(
  dataset : SnapshotDataset,
  config : HankelConfig,
) -> Result[DmdResult, DmdError] {
  fit_hankel_dmd_matrix(dataset.states, dataset.dt_seconds, config)
}

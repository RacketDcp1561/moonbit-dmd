///|
fn escape_xml(s : String) -> String {
  let buf = StringBuilder()
  for ch in s {
    if ch == '&' {
      buf.write_string("&amp;")
    } else if ch == '<' {
      buf.write_string("&lt;")
    } else if ch == '>' {
      buf.write_string("&gt;")
    } else if ch == '"' {
      buf.write_string("&quot;")
    } else if ch == '\'' {
      buf.write_string("&#39;")
    } else {
      buf.write_char(ch)
    }
  }
  buf.to_string()
}

///|
fn fmt_fixed(v : Double, decimals : Int32) -> String {
  if !v.is_finite() {
    return "0"
  }
  let mut scale = 1.0
  for _i = 0; _i < decimals; _i = _i + 1 {
    scale = scale * 10.0
  }
  let rounded = (v * scale).round() / scale
  let clean = if rounded == 0.0 { 0.0 } else { rounded }
  clean.to_string()
}

///|
fn stability_color(st : StabilityClass) -> String {
  match st {
    Stable => "#34d399"
    Marginal => "#38bdf8"
    Unstable => "#f87171"
  }
}

///|
/// Render an offline self-contained SVG showing the Koopman eigenvalue unit-circle spectrum
/// and the time-domain state reconstruction / forecast overlay.
pub fn render_dmd_svg(
  dataset : SnapshotDataset,
  result : DmdResult,
  forecast : DenseMatrix?,
) -> String {
  let buf = StringBuilder()
  buf.write_string(
    "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 1120 520\" width=\"1120\" height=\"520\">\n",
  )
  buf.write_string(
    "<rect width=\"1120\" height=\"520\" rx=\"12\" fill=\"#0f172a\"/>\n",
  )
  buf.write_string(
    "<text x=\"28\" y=\"36\" fill=\"#f8fafc\" font-family=\"ui-monospace,Consolas,monospace\" font-size=\"18\" font-weight=\"700\">moonbit-dmd | " +
    escape_xml(result.variant) +
    " — " +
    escape_xml(dataset.name) +
    "</text>\n",
  )
  buf.write_string(
    "<text x=\"28\" y=\"58\" fill=\"#94a3b8\" font-family=\"ui-monospace,Consolas,monospace\" font-size=\"12\">rank=" +
    result.rank.to_string() +
    " | dt=" +
    fmt_fixed(result.dt_seconds, 6) +
    "s | delays=" +
    result.delay_embeddings.to_string() +
    " | RRMSE=" +
    fmt_fixed(result.rrmse, 6) +
    "</text>\n",
  )
  // Left Panel: Unit-circle eigenvalue spectrum
  buf.write_string(
    "<rect x=\"24\" y=\"76\" width=\"420\" height=\"400\" rx=\"10\" fill=\"#1e293b\" stroke=\"#334155\" stroke-width=\"1\"/>\n",
  )
  buf.write_string(
    "<text x=\"42\" y=\"102\" fill=\"#e2e8f0\" font-family=\"ui-monospace,Consolas,monospace\" font-size=\"13\" font-weight=\"600\">Discrete Koopman Spectrum (Unit Circle)</text>\n",
  )
  let cx = 234.0
  let cy = 286.0
  let mut max_rad = 1.15
  for k = 0; k < result.modes.length(); k = k + 1 {
    let mag = result.modes[k].eigenvalue.abs()
    if mag * 1.15 > max_rad {
      max_rad = mag * 1.15
    }
  }
  let px_per_unit = 155.0 / max_rad
  let unit_r = px_per_unit
  // Axes and unit circle
  buf.write_string(
    "<line x1=\"56\" y1=\"" +
    fmt_fixed(cy, 1) +
    "\" x2=\"412\" y2=\"" +
    fmt_fixed(cy, 1) +
    "\" stroke=\"#475569\" stroke-dasharray=\"4,4\"/>\n",
  )
  buf.write_string(
    "<line x1=\"" +
    fmt_fixed(cx, 1) +
    "\" y1=\"122\" x2=\"" +
    fmt_fixed(cx, 1) +
    "\" y2=\"450\" stroke=\"#475569\" stroke-dasharray=\"4,4\"/>\n",
  )
  buf.write_string(
    "<circle cx=\"" +
    fmt_fixed(cx, 1) +
    "\" cy=\"" +
    fmt_fixed(cy, 1) +
    "\" r=\"" +
    fmt_fixed(unit_r, 1) +
    "\" fill=\"none\" stroke=\"#64748b\" stroke-width=\"1.5\" stroke-dasharray=\"6,4\"/>\n",
  )
  // Max mode energy for marker radius scaling
  let mut max_e = 1.0e-12
  for k = 0; k < result.modes.length(); k = k + 1 {
    if result.modes[k].energy > max_e {
      max_e = result.modes[k].energy
    }
  }
  for k = 0; k < result.modes.length(); k = k + 1 {
    let mode = result.modes[k]
    let px = cx + mode.eigenvalue.re * px_per_unit
    let py = cy - mode.eigenvalue.im * px_per_unit
    let rel_e = (mode.energy / max_e).sqrt()
    let rad = 4.5 + 5.5 * rel_e
    let color = stability_color(mode.stability)
    buf.write_string(
      "<circle cx=\"" +
      fmt_fixed(px, 2) +
      "\" cy=\"" +
      fmt_fixed(py, 2) +
      "\" r=\"" +
      fmt_fixed(rad, 2) +
      "\" fill=\"" +
      color +
      "\" fill-opacity=\"0.85\" stroke=\"#0f172a\" stroke-width=\"1.2\"/>\n",
    )
    if k < 4 && mode.frequency_hz >= 0.0 {
      buf.write_string(
        "<text x=\"" +
        fmt_fixed(px + 9.0, 1) +
        "\" y=\"" +
        fmt_fixed(py - 6.0, 1) +
        "\" fill=\"#cbd5e1\" font-family=\"ui-monospace,Consolas,monospace\" font-size=\"10\">" +
        fmt_fixed(mode.frequency_hz, 2) +
        " Hz</text>\n",
      )
    }
  }
  // Legend inside left panel
  buf.write_string(
    "<circle cx=\"46\" cy=\"460\" r=\"4\" fill=\"#34d399\"/><text x=\"55\" y=\"464\" fill=\"#94a3b8\" font-family=\"ui-monospace,Consolas,monospace\" font-size=\"10\">stable</text>",
  )
  buf.write_string(
    "<circle cx=\"116\" cy=\"460\" r=\"4\" fill=\"#38bdf8\"/><text x=\"125\" y=\"464\" fill=\"#94a3b8\" font-family=\"ui-monospace,Consolas,monospace\" font-size=\"10\">marginal</text>",
  )
  buf.write_string(
    "<circle cx=\"202\" cy=\"460\" r=\"4\" fill=\"#f87171\"/><text x=\"211\" y=\"464\" fill=\"#94a3b8\" font-family=\"ui-monospace,Consolas,monospace\" font-size=\"10\">unstable</text>\n",
  )
  // Right Panel: Time-Domain Reconstruction & Forecast
  buf.write_string(
    "<rect x=\"464\" y=\"76\" width=\"632\" height=\"400\" rx=\"10\" fill=\"#1e293b\" stroke=\"#334155\" stroke-width=\"1\"/>\n",
  )
  let s0_name = if dataset.state_names.length() > 0 {
    dataset.state_names[0]
  } else {
    "x0"
  }
  buf.write_string(
    "<text x=\"482\" y=\"102\" fill=\"#e2e8f0\" font-family=\"ui-monospace,Consolas,monospace\" font-size=\"13\" font-weight=\"600\">State Trajectory &amp; Modal Reconstruction (" +
    escape_xml(s0_name) +
    ")</text>\n",
  )
  let px0 = 508.0
  let py0 = 122.0
  let pw = 564.0
  let ph = 310.0
  let m_obs = dataset.states.cols
  let m_total = match forecast {
    Some(fc) => if fc.cols > m_obs { fc.cols } else { m_obs }
    None => m_obs
  }
  let mut y_min = dataset.states.get(0, 0)
  let mut y_max = y_min
  for k = 0; k < m_obs; k = k + 1 {
    let v1 = dataset.states.get(0, k)
    let v2 = result.reconstructed.get(0, k)
    if v1 < y_min {
      y_min = v1
    }
    if v1 > y_max {
      y_max = v1
    }
    if v2 < y_min {
      y_min = v2
    }
    if v2 > y_max {
      y_max = v2
    }
  }
  match forecast {
    Some(fc) =>
      for k = 0; k < fc.cols; k = k + 1 {
        let vf = fc.get(0, k)
        if vf < y_min {
          y_min = vf
        }
        if vf > y_max {
          y_max = vf
        }
      }
    None => ()
  }
  let span = if (y_max - y_min).abs() < 1.0e-9 { 1.0 } else { y_max - y_min }
  let pad = span * 0.1
  let lo = y_min - pad
  let hi = y_max + pad
  let map_x = fn(k : Int32) -> Double {
    if m_total <= 1 {
      px0
    } else {
      px0 + k.to_double() / (m_total - 1).to_double() * pw
    }
  }
  let map_y = fn(v : Double) -> Double { py0 + (hi - v) / (hi - lo) * ph }
  // Shaded forecast region if extending beyond training window
  if m_total > m_obs {
    let split_x = map_x(m_obs - 1)
    let fc_w = px0 + pw - split_x
    buf.write_string(
      "<rect x=\"" +
      fmt_fixed(split_x, 1) +
      "\" y=\"" +
      fmt_fixed(py0, 1) +
      "\" width=\"" +
      fmt_fixed(fc_w, 1) +
      "\" height=\"" +
      fmt_fixed(ph, 1) +
      "\" fill=\"#38bdf8\" fill-opacity=\"0.08\"/>\n",
    )
    buf.write_string(
      "<line x1=\"" +
      fmt_fixed(split_x, 1) +
      "\" y1=\"" +
      fmt_fixed(py0, 1) +
      "\" x2=\"" +
      fmt_fixed(split_x, 1) +
      "\" y2=\"" +
      fmt_fixed(py0 + ph, 1) +
      "\" stroke=\"#38bdf8\" stroke-dasharray=\"4,4\"/>\n",
    )
  }
  // Grid lines
  for g = 0; g <= 4; g = g + 1 {
    let gy = py0 + g.to_double() / 4.0 * ph
    buf.write_string(
      "<line x1=\"" +
      fmt_fixed(px0, 1) +
      "\" y1=\"" +
      fmt_fixed(gy, 1) +
      "\" x2=\"" +
      fmt_fixed(px0 + pw, 1) +
      "\" y2=\"" +
      fmt_fixed(gy, 1) +
      "\" stroke=\"#334155\" stroke-width=\"0.8\"/>\n",
    )
  }
  // True series polyline
  buf.write_string(
    "<polyline fill=\"none\" stroke=\"#38bdf8\" stroke-width=\"2.2\" points=\"",
  )
  for k = 0; k < m_obs; k = k + 1 {
    if k > 0 {
      buf.write_string(" ")
    }
    buf.write_string(
      fmt_fixed(map_x(k), 1) +
      "," +
      fmt_fixed(map_y(dataset.states.get(0, k)), 1),
    )
  }
  buf.write_string("\"/>\n")
  // Reconstructed or Forecast polyline
  buf.write_string(
    "<polyline fill=\"none\" stroke=\"#f59e0b\" stroke-width=\"2.0\" stroke-dasharray=\"6,3\" points=\"",
  )
  match forecast {
    Some(fc) =>
      for k = 0; k < fc.cols; k = k + 1 {
        if k > 0 {
          buf.write_string(" ")
        }
        buf.write_string(
          fmt_fixed(map_x(k), 1) + "," + fmt_fixed(map_y(fc.get(0, k)), 1),
        )
      }
    None =>
      for k = 0; k < m_obs; k = k + 1 {
        if k > 0 {
          buf.write_string(" ")
        }
        buf.write_string(
          fmt_fixed(map_x(k), 1) +
          "," +
          fmt_fixed(map_y(result.reconstructed.get(0, k)), 1),
        )
      }
  }
  buf.write_string("\"/>\n")
  buf.write_string(
    "<line x1=\"484\" y1=\"460\" x2=\"504\" y2=\"460\" stroke=\"#38bdf8\" stroke-width=\"2.5\"/><text x=\"510\" y=\"464\" fill=\"#94a3b8\" font-family=\"ui-monospace,Consolas,monospace\" font-size=\"10\">measured</text>",
  )
  buf.write_string(
    "<line x1=\"584\" y1=\"460\" x2=\"604\" y2=\"460\" stroke=\"#f59e0b\" stroke-width=\"2.2\" stroke-dasharray=\"5,3\"/><text x=\"610\" y=\"464\" fill=\"#94a3b8\" font-family=\"ui-monospace,Consolas,monospace\" font-size=\"10\">DMD model</text>\n",
  )
  buf.write_string("</svg>\n")
  buf.to_string()
}

///|
/// Render an offline self-contained SVG showing the SINDy sparse coefficient heatmap
/// and the discovered-ODE RK4 rollout vs ground-truth trajectory.
pub fn render_sindy_svg(
  dataset : SnapshotDataset,
  result : SindyResult,
) -> String {
  let buf = StringBuilder()
  buf.write_string(
    "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 1120 520\" width=\"1120\" height=\"520\">\n",
  )
  buf.write_string(
    "<rect width=\"1120\" height=\"520\" rx=\"12\" fill=\"#0f172a\"/>\n",
  )
  buf.write_string(
    "<text x=\"28\" y=\"36\" fill=\"#f8fafc\" font-family=\"ui-monospace,Consolas,monospace\" font-size=\"18\" font-weight=\"700\">moonbit-dmd | SINDy (" +
    escape_xml(result.optimizer) +
    ") — " +
    escape_xml(dataset.name) +
    "</text>\n",
  )
  buf.write_string(
    "<text x=\"28\" y=\"58\" fill=\"#94a3b8\" font-family=\"ui-monospace,Consolas,monospace\" font-size=\"12\">active_terms=" +
    result.nonzero_terms.to_string() +
    "/" +
    result.total_terms.to_string() +
    " | deriv_RRMSE=" +
    fmt_fixed(result.derivative_rrmse, 6) +
    " | rollout_RRMSE=" +
    fmt_fixed(result.rollout_rrmse, 6) +
    "</text>\n",
  )
  // Left Panel: Coefficient Heatmap
  buf.write_string(
    "<rect x=\"24\" y=\"76\" width=\"460\" height=\"416\" rx=\"10\" fill=\"#1e293b\" stroke=\"#334155\" stroke-width=\"1\"/>\n",
  )
  buf.write_string(
    "<text x=\"42\" y=\"102\" fill=\"#e2e8f0\" font-family=\"ui-monospace,Consolas,monospace\" font-size=\"13\" font-weight=\"600\">Sparse Coefficient Matrix Xi</text>\n",
  )
  let l = result.feature_names.length()
  let n = result.equations.length()
  // Prioritize every active non-zero feature row first so high-degree terms are never clipped
  let row_indices : Array[Int32] = []
  let selected = Array::make(l, false)
  for i = 0; i < l; i = i + 1 {
    let mut active = false
    for j = 0; j < n; j = j + 1 {
      if result.coefficients.get(i, j).abs() >= 1.0e-12 {
        active = true
      }
    }
    if active {
      row_indices.push(i)
      selected[i] = true
    }
  }
  for i = 0; i < l; i = i + 1 {
    if row_indices.length() >= 12 {
      break
    }
    if !selected[i] {
      row_indices.push(i)
      selected[i] = true
    }
  }
  // Keep original feature ordering for readability
  for a = 1; a < row_indices.length(); a = a + 1 {
    let key = row_indices[a]
    let mut b = a - 1
    while b >= 0 && row_indices[b] > key {
      row_indices[b + 1] = row_indices[b]
      b = b - 1
    }
    row_indices[b + 1] = key
  }
  let max_rows = row_indices.length()
  let max_cols = if n > 5 { 5 } else { n }
  let mut max_c = 1.0e-9
  for r_idx = 0; r_idx < max_rows; r_idx = r_idx + 1 {
    let i = row_indices[r_idx]
    for j = 0; j < max_cols; j = j + 1 {
      let a = result.coefficients.get(i, j).abs()
      if a > max_c {
        max_c = a
      }
    }
  }
  let cell_w = if max_cols > 0 { 320.0 / max_cols.to_double() } else { 80.0 }
  let cell_h = if max_rows > 0 { 330.0 / max_rows.to_double() } else { 24.0 }
  for j = 0; j < max_cols; j = j + 1 {
    let tx = 140.0 + (j.to_double() + 0.5) * cell_w
    buf.write_string(
      "<text x=\"" +
      fmt_fixed(tx, 1) +
      "\" y=\"124\" text-anchor=\"middle\" fill=\"#cbd5e1\" font-family=\"ui-monospace,Consolas,monospace\" font-size=\"11\">d" +
      escape_xml(result.equations[j].state_name) +
      "/dt</text>\n",
    )
  }
  for r_idx = 0; r_idx < max_rows; r_idx = r_idx + 1 {
    let i = row_indices[r_idx]
    let cy = 132.0 + r_idx.to_double() * cell_h
    buf.write_string(
      "<text x=\"130\" y=\"" +
      fmt_fixed(cy + cell_h * 0.65, 1) +
      "\" text-anchor=\"end\" fill=\"#94a3b8\" font-family=\"ui-monospace,Consolas,monospace\" font-size=\"10\">" +
      escape_xml(result.feature_names[i]) +
      "</text>\n",
    )
    for j = 0; j < max_cols; j = j + 1 {
      let val = result.coefficients.get(i, j)
      let cx = 140.0 + j.to_double() * cell_w
      let fill = if val.abs() < 1.0e-12 {
        "#0f172a"
      } else if val > 0.0 {
        "#0284c7"
      } else {
        "#dc2626"
      }
      let opacity = if val.abs() < 1.0e-12 {
        0.55
      } else {
        0.35 + 0.65 * (val.abs() / max_c).sqrt()
      }
      buf.write_string(
        "<rect x=\"" +
        fmt_fixed(cx + 2.0, 1) +
        "\" y=\"" +
        fmt_fixed(cy + 2.0, 1) +
        "\" width=\"" +
        fmt_fixed(cell_w - 4.0, 1) +
        "\" height=\"" +
        fmt_fixed(cell_h - 4.0, 1) +
        "\" rx=\"3\" fill=\"" +
        fill +
        "\" fill-opacity=\"" +
        fmt_fixed(opacity, 2) +
        "\"/>\n",
      )
      if val.abs() >= 1.0e-12 {
        buf.write_string(
          "<text x=\"" +
          fmt_fixed(cx + cell_w * 0.5, 1) +
          "\" y=\"" +
          fmt_fixed(cy + cell_h * 0.65, 1) +
          "\" text-anchor=\"middle\" fill=\"#f8fafc\" font-family=\"ui-monospace,Consolas,monospace\" font-size=\"10\">" +
          fmt_fixed(val, 2) +
          "</text>\n",
        )
      }
    }
  }
  // Right Panel: RK4 Rollout vs Measured Trajectory
  buf.write_string(
    "<rect x=\"504\" y=\"76\" width=\"592\" height=\"416\" rx=\"10\" fill=\"#1e293b\" stroke=\"#334155\" stroke-width=\"1\"/>\n",
  )
  buf.write_string(
    "<text x=\"522\" y=\"102\" fill=\"#e2e8f0\" font-family=\"ui-monospace,Consolas,monospace\" font-size=\"13\" font-weight=\"600\">Measured Trajectory vs Discovered-ODE RK4 Rollout</text>\n",
  )
  let px0 = 544.0
  let py0 = 122.0
  let pw = 524.0
  let ph = 324.0
  let m = dataset.states.cols
  let mut y_min = dataset.states.get(0, 0)
  let mut y_max = y_min
  let show_states = if n > 2 { 2 } else { n }
  for s = 0; s < show_states; s = s + 1 {
    for k = 0; k < m; k = k + 1 {
      let v1 = dataset.states.get(s, k)
      let v2 = result.rollout_states.get(s, k)
      if v1 < y_min {
        y_min = v1
      }
      if v1 > y_max {
        y_max = v1
      }
      if v2.is_finite() && v2 < y_min {
        y_min = v2
      }
      if v2.is_finite() && v2 > y_max {
        y_max = v2
      }
    }
  }
  let span = if (y_max - y_min).abs() < 1.0e-9 { 1.0 } else { y_max - y_min }
  let lo = y_min - span * 0.08
  let hi = y_max + span * 0.08
  let true_colors : Array[String] = ["#38bdf8", "#34d399"]
  let pred_colors : Array[String] = ["#f59e0b", "#f472b6"]
  for s = 0; s < show_states; s = s + 1 {
    buf.write_string(
      "<polyline fill=\"none\" stroke=\"" +
      true_colors[s] +
      "\" stroke-width=\"2.0\" points=\"",
    )
    for k = 0; k < m; k = k + 1 {
      if k > 0 {
        buf.write_string(" ")
      }
      let x = px0 + k.to_double() / (m - 1).to_double() * pw
      let y = py0 + (hi - dataset.states.get(s, k)) / (hi - lo) * ph
      buf.write_string(fmt_fixed(x, 1) + "," + fmt_fixed(y, 1))
    }
    buf.write_string("\"/>\n")
    buf.write_string(
      "<polyline fill=\"none\" stroke=\"" +
      pred_colors[s] +
      "\" stroke-width=\"1.8\" stroke-dasharray=\"5,3\" points=\"",
    )
    for k = 0; k < m; k = k + 1 {
      if k > 0 {
        buf.write_string(" ")
      }
      let x = px0 + k.to_double() / (m - 1).to_double() * pw
      let y = py0 + (hi - result.rollout_states.get(s, k)) / (hi - lo) * ph
      buf.write_string(fmt_fixed(x, 1) + "," + fmt_fixed(y, 1))
    }
    buf.write_string("\"/>\n")
  }
  buf.write_string("</svg>\n")
  buf.to_string()
}

///|
/// Render an offline SVG for DMDc autonomous spectrum and closed-loop forced rollout.
pub fn render_dmdc_svg(
  dataset : SnapshotDataset,
  result : DmdcResult,
) -> String {
  let pseudo_dmd : DmdResult = {
    variant: "dmdc",
    n_states: result.n_states,
    n_snapshots: result.n_snapshots,
    rank: result.modes.length(),
    dt_seconds: result.dt_seconds,
    delay_embeddings: 1,
    singular_values: [],
    atilde: result.a_matrix,
    modes: result.modes,
    reconstructed: result.rollout_states,
    rrmse: result.rollout_rrmse,
    max_abs_error: 0.0,
  }
  render_dmd_svg(dataset, pseudo_dmd, None)
}

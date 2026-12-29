///|
/// JSON Schema version emitted by all structured CLI and library serializers.
pub const SCHEMA_VERSION : String = "1.0.0"

///|
fn json_escape(s : String) -> String {
  let buf = StringBuilder()
  buf.write_char('"')
  for ch in s {
    if ch == '"' {
      buf.write_string("\\\"")
    } else if ch == '\\' {
      buf.write_string("\\\\")
    } else if ch == '\n' {
      buf.write_string("\\n")
    } else if ch == '\r' {
      buf.write_string("\\r")
    } else if ch == '\t' {
      buf.write_string("\\t")
    } else {
      buf.write_char(ch)
    }
  }
  buf.write_char('"')
  buf.to_string()
}

///|
fn json_num(v : Double) -> String {
  if !v.is_finite() {
    "null"
  } else if v == 0.0 {
    "0"
  } else {
    v.to_string()
  }
}

///|
fn json_bool(b : Bool) -> String {
  if b {
    "true"
  } else {
    "false"
  }
}

///|
fn json_complex(c : Complex) -> String {
  "{\"re\":" + json_num(c.re) + ",\"im\":" + json_num(c.im) + "}"
}

///|
fn json_mode(m : DmdMode) -> String {
  let buf = StringBuilder()
  buf.write_string("{\"index\":")
  buf.write_string(m.index.to_string())
  buf.write_string(",\"eigenvalue\":")
  buf.write_string(json_complex(m.eigenvalue))
  buf.write_string(",\"omega\":")
  buf.write_string(json_complex(m.omega))
  buf.write_string(",\"frequency_hz\":")
  buf.write_string(json_num(m.frequency_hz))
  buf.write_string(",\"growth_rate\":")
  buf.write_string(json_num(m.growth_rate))
  buf.write_string(",\"damping_ratio\":")
  buf.write_string(json_num(m.damping_ratio))
  buf.write_string(",\"period_seconds\":")
  buf.write_string(json_num(m.period_seconds))
  buf.write_string(",\"amplitude\":")
  buf.write_string(json_complex(m.amplitude))
  buf.write_string(",\"energy\":")
  buf.write_string(json_num(m.energy))
  buf.write_string(",\"stability\":")
  buf.write_string(json_escape(m.stability.label()))
  buf.write_string("}")
  buf.to_string()
}

///|
fn json_dense_matrix(m : DenseMatrix) -> String {
  let buf = StringBuilder()
  buf.write_string("[")
  for r = 0; r < m.rows; r = r + 1 {
    if r > 0 {
      buf.write_string(",")
    }
    buf.write_string("[")
    for c = 0; c < m.cols; c = c + 1 {
      if c > 0 {
        buf.write_string(",")
      }
      buf.write_string(json_num(m.get(r, c)))
    }
    buf.write_string("]")
  }
  buf.write_string("]")
  buf.to_string()
}

///|
/// Serialize an AuditCertificate to versioned JSON.
pub fn audit_to_json(cert : AuditCertificate) -> String {
  let buf = StringBuilder()
  buf.write_string("{\"schema_version\":")
  buf.write_string(json_escape(SCHEMA_VERSION))
  buf.write_string(",\"certified\":")
  buf.write_string(json_bool(cert.certified))
  buf.write_string(",\"algorithm\":")
  buf.write_string(json_escape(cert.algorithm))
  buf.write_string(",\"max_eigen_residual\":")
  buf.write_string(json_num(cert.max_eigen_residual))
  buf.write_string(",\"reconstruction_rrmse\":")
  buf.write_string(json_num(cert.reconstruction_rrmse))
  buf.write_string(",\"summary\":")
  buf.write_string(json_escape(cert.summary))
  buf.write_string(",\"sha256_fingerprint\":")
  buf.write_string(json_escape(cert.sha256_fingerprint))
  buf.write_string(",\"checks\":[")
  for i = 0; i < cert.checks.length(); i = i + 1 {
    if i > 0 {
      buf.write_string(",")
    }
    let ch = cert.checks[i]
    buf.write_string("{\"name\":")
    buf.write_string(json_escape(ch.name))
    buf.write_string(",\"passed\":")
    buf.write_string(json_bool(ch.passed))
    buf.write_string(",\"measured\":")
    buf.write_string(json_num(ch.measured))
    buf.write_string(",\"threshold\":")
    buf.write_string(json_num(ch.threshold))
    buf.write_string(",\"detail\":")
    buf.write_string(json_escape(ch.detail))
    buf.write_string("}")
  }
  buf.write_string("]}")
  buf.to_string()
}

///|
/// Serialize a DmdResult (Exact DMD, FB-DMD, or Hankel-DMD) with optional AuditCertificate to JSON.
pub fn dmd_result_to_json(
  dataset : SnapshotDataset,
  result : DmdResult,
  audit : AuditCertificate?,
) -> String {
  let buf = StringBuilder()
  buf.write_string("{\"ok\":true,\"schema_version\":")
  buf.write_string(json_escape(SCHEMA_VERSION))
  buf.write_string(",\"dataset\":")
  buf.write_string(json_escape(dataset.name))
  buf.write_string(",\"time_unit\":")
  buf.write_string(json_escape(dataset.time_unit.label()))
  buf.write_string(",\"dt_seconds\":")
  buf.write_string(json_num(result.dt_seconds))
  buf.write_string(",\"variant\":")
  buf.write_string(json_escape(result.variant))
  buf.write_string(",\"n_states\":")
  buf.write_string(result.n_states.to_string())
  buf.write_string(",\"n_snapshots\":")
  buf.write_string(result.n_snapshots.to_string())
  buf.write_string(",\"rank\":")
  buf.write_string(result.rank.to_string())
  buf.write_string(",\"delay_embeddings\":")
  buf.write_string(result.delay_embeddings.to_string())
  buf.write_string(",\"rrmse\":")
  buf.write_string(json_num(result.rrmse))
  buf.write_string(",\"max_abs_error\":")
  buf.write_string(json_num(result.max_abs_error))
  buf.write_string(",\"singular_values\":[")
  for i = 0; i < result.singular_values.length(); i = i + 1 {
    if i > 0 {
      buf.write_string(",")
    }
    buf.write_string(json_num(result.singular_values[i]))
  }
  buf.write_string("],\"modes\":[")
  for i = 0; i < result.modes.length(); i = i + 1 {
    if i > 0 {
      buf.write_string(",")
    }
    buf.write_string(json_mode(result.modes[i]))
  }
  buf.write_string("]")
  match audit {
    Some(cert) => {
      buf.write_string(",\"audit\":")
      buf.write_string(audit_to_json(cert))
    }
    None => ()
  }
  buf.write_string("}")
  buf.to_string()
}

///|
/// Serialize a DMDc result with optional AuditCertificate to JSON.
pub fn dmdc_result_to_json(
  dataset : SnapshotDataset,
  result : DmdcResult,
  audit : AuditCertificate?,
) -> String {
  let buf = StringBuilder()
  buf.write_string("{\"ok\":true,\"schema_version\":")
  buf.write_string(json_escape(SCHEMA_VERSION))
  buf.write_string(",\"dataset\":")
  buf.write_string(json_escape(dataset.name))
  buf.write_string(",\"dt_seconds\":")
  buf.write_string(json_num(result.dt_seconds))
  buf.write_string(",\"n_states\":")
  buf.write_string(result.n_states.to_string())
  buf.write_string(",\"n_controls\":")
  buf.write_string(result.n_controls.to_string())
  buf.write_string(",\"n_snapshots\":")
  buf.write_string(result.n_snapshots.to_string())
  buf.write_string(",\"rank_input\":")
  buf.write_string(result.rank_input.to_string())
  buf.write_string(",\"rank_output\":")
  buf.write_string(result.rank_output.to_string())
  buf.write_string(",\"known_b\":")
  buf.write_string(json_bool(result.known_b))
  buf.write_string(",\"one_step_rrmse\":")
  buf.write_string(json_num(result.one_step_rrmse))
  buf.write_string(",\"rollout_rrmse\":")
  buf.write_string(json_num(result.rollout_rrmse))
  buf.write_string(",\"a_matrix\":")
  buf.write_string(json_dense_matrix(result.a_matrix))
  buf.write_string(",\"b_matrix\":")
  buf.write_string(json_dense_matrix(result.b_matrix))
  buf.write_string(",\"modes\":[")
  for i = 0; i < result.modes.length(); i = i + 1 {
    if i > 0 {
      buf.write_string(",")
    }
    buf.write_string(json_mode(result.modes[i]))
  }
  buf.write_string("]")
  match audit {
    Some(cert) => {
      buf.write_string(",\"audit\":")
      buf.write_string(audit_to_json(cert))
    }
    None => ()
  }
  buf.write_string("}")
  buf.to_string()
}

///|
/// Serialize a SINDy result with optional AuditCertificate to JSON.
pub fn sindy_result_to_json(
  dataset : SnapshotDataset,
  result : SindyResult,
  audit : AuditCertificate?,
) -> String {
  let buf = StringBuilder()
  buf.write_string("{\"ok\":true,\"schema_version\":")
  buf.write_string(json_escape(SCHEMA_VERSION))
  buf.write_string(",\"dataset\":")
  buf.write_string(json_escape(dataset.name))
  buf.write_string(",\"dt_seconds\":")
  buf.write_string(json_num(dataset.dt_seconds))
  buf.write_string(",\"optimizer\":")
  buf.write_string(json_escape(result.optimizer))
  buf.write_string(",\"diff_method\":")
  buf.write_string(json_escape(result.diff_method))
  buf.write_string(",\"nonzero_terms\":")
  buf.write_string(result.nonzero_terms.to_string())
  buf.write_string(",\"total_terms\":")
  buf.write_string(result.total_terms.to_string())
  buf.write_string(",\"sparsity_ratio\":")
  buf.write_string(json_num(result.sparsity_ratio))
  buf.write_string(",\"derivative_rrmse\":")
  buf.write_string(json_num(result.derivative_rrmse))
  buf.write_string(",\"rollout_rrmse\":")
  buf.write_string(json_num(result.rollout_rrmse))
  buf.write_string(",\"feature_names\":[")
  for i = 0; i < result.feature_names.length(); i = i + 1 {
    if i > 0 {
      buf.write_string(",")
    }
    buf.write_string(json_escape(result.feature_names[i]))
  }
  buf.write_string("],\"equations\":[")
  for i = 0; i < result.equations.length(); i = i + 1 {
    if i > 0 {
      buf.write_string(",")
    }
    let eq = result.equations[i]
    buf.write_string("{\"state\":")
    buf.write_string(json_escape(eq.state_name))
    buf.write_string(",\"formula\":")
    buf.write_string(json_escape(format_sindy_equation(eq)))
    buf.write_string(",\"derivative_rrmse\":")
    buf.write_string(json_num(eq.derivative_rrmse))
    buf.write_string(",\"r_squared\":")
    buf.write_string(json_num(eq.r_squared))
    buf.write_string(",\"terms\":[")
    for k = 0; k < eq.terms.length(); k = k + 1 {
      if k > 0 {
        buf.write_string(",")
      }
      let (fname, coef) = eq.terms[k]
      buf.write_string("{\"feature\":")
      buf.write_string(json_escape(fname))
      buf.write_string(",\"coef\":")
      buf.write_string(json_num(coef))
      buf.write_string("}")
    }
    buf.write_string("]}")
  }
  buf.write_string("],\"coefficients\":")
  buf.write_string(json_dense_matrix(result.coefficients))
  match audit {
    Some(cert) => {
      buf.write_string(",\"audit\":")
      buf.write_string(audit_to_json(cert))
    }
    None => ()
  }
  buf.write_string("}")
  buf.to_string()
}

///|
/// Serialize a DMD multi-step forecast result to JSON.
pub fn forecast_to_json(
  dataset : SnapshotDataset,
  result : DmdResult,
  forecast : DenseMatrix,
) -> String {
  let buf = StringBuilder()
  buf.write_string("{\"ok\":true,\"schema_version\":")
  buf.write_string(json_escape(SCHEMA_VERSION))
  buf.write_string(",\"dataset\":")
  buf.write_string(json_escape(dataset.name))
  buf.write_string(",\"variant\":")
  buf.write_string(json_escape(result.variant))
  buf.write_string(",\"dt_seconds\":")
  buf.write_string(json_num(result.dt_seconds))
  buf.write_string(",\"n_states\":")
  buf.write_string(forecast.rows.to_string())
  buf.write_string(",\"n_steps\":")
  buf.write_string(forecast.cols.to_string())
  buf.write_string(",\"rrmse\":")
  buf.write_string(json_num(result.rrmse))
  buf.write_string(",\"forecast\":")
  buf.write_string(json_dense_matrix(forecast))
  buf.write_string("}")
  buf.to_string()
}

///|
/// Serialize a DmdDiffReport to JSON.
pub fn diff_to_json(report : DmdDiffReport) -> String {
  let buf = StringBuilder()
  buf.write_string("{\"ok\":true,\"schema_version\":")
  buf.write_string(json_escape(SCHEMA_VERSION))
  buf.write_string(",\"within_tolerance\":")
  buf.write_string(json_bool(report.within_tolerance))
  buf.write_string(",\"tolerance\":")
  buf.write_string(json_num(report.tolerance))
  buf.write_string(",\"rank_a\":")
  buf.write_string(report.rank_a.to_string())
  buf.write_string(",\"rank_b\":")
  buf.write_string(report.rank_b.to_string())
  buf.write_string(",\"max_eigenvalue_diff\":")
  buf.write_string(json_num(report.max_eigenvalue_diff))
  buf.write_string(",\"max_frequency_hz_diff\":")
  buf.write_string(json_num(report.max_frequency_hz_diff))
  buf.write_string(",\"max_growth_rate_diff\":")
  buf.write_string(json_num(report.max_growth_rate_diff))
  buf.write_string(",\"max_rrmse_diff\":")
  buf.write_string(json_num(report.max_rrmse_diff))
  buf.write_string(",\"detail\":")
  buf.write_string(json_escape(report.detail))
  buf.write_string("}")
  buf.to_string()
}

///|
/// Format a DmdError as a structured JSON error payload.
pub fn error_to_json(err : DmdError) -> String {
  "{\"ok\":false,\"schema_version\":" +
  json_escape(SCHEMA_VERSION) +
  ",\"code\":" +
  json_escape(err.code()) +
  ",\"error\":" +
  json_escape(err.message()) +
  "}"
}

///|
/// Render an offline self-contained HTML5 modal analysis dashboard for DMD/FB-DMD/Hankel-DMD.
pub fn render_dmd_html(
  dataset : SnapshotDataset,
  result : DmdResult,
  forecast : DenseMatrix?,
  audit : AuditCertificate,
) -> String {
  let svg = render_dmd_svg(dataset, result, forecast)
  let badge_cls = if audit.certified { "badge-ok" } else { "badge-fail" }
  let badge_txt = if audit.certified { "CERTIFIED" } else { "REJECTED" }
  let buf = StringBuilder()
  buf.write_string("<!DOCTYPE html>\n<html lang=\"en\">\n<head>\n")
  buf.write_string("<meta charset=\"utf-8\"/>\n")
  buf.write_string(
    "<meta name=\"viewport\" content=\"width=device-width,initial-scale=1\"/>\n",
  )
  buf.write_string(
    "<title>moonbit-dmd Report — " + escape_xml(dataset.name) + "</title>\n",
  )
  buf.write_string(
    "<style>body{margin:0;background:#020617;color:#e2e8f0;font-family:ui-sans-serif,system-ui,sans-serif;padding:24px;}",
  )
  buf.write_string(
    ".wrap{max-width:1160px;margin:0 auto;}.cards{display:grid;grid-template-columns:repeat(4,1fr);gap:14px;margin:18px 0;}",
  )
  buf.write_string(
    ".card{background:#0f172a;border:1px solid #1e293b;border-radius:10px;padding:14px;}.label{font-size:12px;color:#94a3b8;text-transform:uppercase;}",
  )
  buf.write_string(
    ".val{font-size:20px;font-weight:700;margin-top:4px;font-family:ui-monospace,Consolas,monospace;}",
  )
  buf.write_string(
    ".badge-ok{background:#065f46;color:#a7f3d0;padding:4px 10px;border-radius:999px;font-size:12px;font-weight:700;}",
  )
  buf.write_string(
    ".badge-fail{background:#7f1d1d;color:#fecaca;padding:4px 10px;border-radius:999px;font-size:12px;font-weight:700;}",
  )
  buf.write_string(
    "table{width:100%;border-collapse:collapse;background:#0f172a;border-radius:10px;overflow:hidden;margin-top:18px;font-family:ui-monospace,Consolas,monospace;font-size:12px;}",
  )
  buf.write_string(
    "th,td{padding:10px 12px;border-bottom:1px solid #1e293b;text-align:left;}th{background:#1e293b;color:#cbd5e1;}</style>\n",
  )
  buf.write_string("</head>\n<body>\n<div class=\"wrap\">\n")
  buf.write_string(
    "<h1>moonbit-dmd Modal Analysis Report <span class=\"" +
    badge_cls +
    "\">" +
    badge_txt +
    "</span></h1>\n",
  )
  buf.write_string("<div class=\"cards\">\n")
  buf.write_string(
    "<div class=\"card\"><div class=\"label\">Variant / Rank</div><div class=\"val\">" +
    escape_xml(result.variant) +
    " (r=" +
    result.rank.to_string() +
    ")</div></div>\n",
  )
  buf.write_string(
    "<div class=\"card\"><div class=\"label\">Reconstruction RRMSE</div><div class=\"val\">" +
    fmt_fixed(result.rrmse, 6) +
    "</div></div>\n",
  )
  buf.write_string(
    "<div class=\"card\"><div class=\"label\">Max Eigen Residual</div><div class=\"val\">" +
    fmt_fixed(audit.max_eigen_residual, 9) +
    "</div></div>\n",
  )
  buf.write_string(
    "<div class=\"card\"><div class=\"label\">Sampling dt (SI)</div><div class=\"val\">" +
    fmt_fixed(result.dt_seconds, 6) +
    " s</div></div>\n",
  )
  buf.write_string("</div>\n")
  buf.write_string(svg)
  buf.write_string(
    "<h2>Koopman Eigenmodes (Ranked by Modal Energy)</h2>\n<table><thead><tr><th>#</th><th>Re(lambda)</th><th>Im(lambda)</th><th>Freq (Hz)</th><th>Growth (1/s)</th><th>Energy</th><th>Stability</th></tr></thead><tbody>\n",
  )
  for k = 0; k < result.modes.length(); k = k + 1 {
    let m = result.modes[k]
    buf.write_string("<tr><td>" + m.index.to_string() + "</td>")
    buf.write_string("<td>" + fmt_fixed(m.eigenvalue.re, 6) + "</td>")
    buf.write_string("<td>" + fmt_fixed(m.eigenvalue.im, 6) + "</td>")
    buf.write_string("<td>" + fmt_fixed(m.frequency_hz, 4) + "</td>")
    buf.write_string("<td>" + fmt_fixed(m.growth_rate, 4) + "</td>")
    buf.write_string("<td>" + fmt_fixed(m.energy, 4) + "</td>")
    buf.write_string("<td>" + escape_xml(m.stability.label()) + "</td></tr>\n")
  }
  buf.write_string("</tbody></table>\n")
  buf.write_string(
    "<p style=\"color:#64748b;font-size:12px;margin-top:16px;\">Audit SHA-256 fingerprint: <code>" +
    escape_xml(audit.sha256_fingerprint) +
    "</code></p>\n",
  )
  buf.write_string("</div>\n</body>\n</html>\n")
  buf.to_string()
}

///|
/// Render an offline self-contained HTML5 dashboard for SINDy discovered equations.
pub fn render_sindy_html(
  dataset : SnapshotDataset,
  result : SindyResult,
  audit : AuditCertificate,
) -> String {
  let svg = render_sindy_svg(dataset, result)
  let badge_cls = if audit.certified { "badge-ok" } else { "badge-fail" }
  let badge_txt = if audit.certified { "CERTIFIED" } else { "REJECTED" }
  let buf = StringBuilder()
  buf.write_string("<!DOCTYPE html>\n<html lang=\"en\">\n<head>\n")
  buf.write_string("<meta charset=\"utf-8\"/>\n")
  buf.write_string(
    "<title>moonbit-dmd SINDy Report — " +
    escape_xml(dataset.name) +
    "</title>\n",
  )
  buf.write_string(
    "<style>body{margin:0;background:#020617;color:#e2e8f0;font-family:ui-sans-serif,system-ui,sans-serif;padding:24px;}",
  )
  buf.write_string(
    ".wrap{max-width:1160px;margin:0 auto;}.eq{background:#0f172a;border:1px solid #1e293b;border-radius:8px;padding:12px 16px;margin:8px 0;font-family:ui-monospace,Consolas,monospace;font-size:14px;color:#38bdf8;}",
  )
  buf.write_string(
    ".badge-ok{background:#065f46;color:#a7f3d0;padding:4px 10px;border-radius:999px;font-size:12px;font-weight:700;}",
  )
  buf.write_string(
    ".badge-fail{background:#7f1d1d;color:#fecaca;padding:4px 10px;border-radius:999px;font-size:12px;font-weight:700;}</style>\n",
  )
  buf.write_string("</head>\n<body>\n<div class=\"wrap\">\n")
  buf.write_string(
    "<h1>moonbit-dmd SINDy Governing Equation Discovery <span class=\"" +
    badge_cls +
    "\">" +
    badge_txt +
    "</span></h1>\n",
  )
  buf.write_string(svg)
  buf.write_string("<h2>Discovered Sparse ODEs</h2>\n")
  for i = 0; i < result.equations.length(); i = i + 1 {
    buf.write_string(
      "<div class=\"eq\">" +
      escape_xml(format_sindy_equation(result.equations[i])) +
      "</div>\n",
    )
  }
  buf.write_string(
    "<p style=\"color:#64748b;font-size:12px;margin-top:16px;\">Audit SHA-256 fingerprint: <code>" +
    escape_xml(audit.sha256_fingerprint) +
    "</code></p>\n",
  )
  buf.write_string("</div>\n</body>\n</html>\n")
  buf.to_string()
}

///|
/// Render an offline self-contained HTML5 dashboard for DMDc.
pub fn render_dmdc_html(
  dataset : SnapshotDataset,
  result : DmdcResult,
  audit : AuditCertificate,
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
  render_dmd_html(dataset, pseudo_dmd, None, audit)
}

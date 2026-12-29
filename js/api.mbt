///|
fn parse_rank(rank : Int32) -> @dmd.SvdRank {
  if rank == 0 {
    @dmd.OptimalGavishDonoho
  } else if rank < 0 {
    @dmd.Full
  } else {
    @dmd.Fixed(rank)
  }
}

///|
fn make_audit_cfg(max_rrmse : Double) -> @dmd.AuditConfig {
  let base = @dmd.AuditConfig::default()
  let r_lim = if max_rrmse > 0.0 && max_rrmse.is_finite() {
    max_rrmse
  } else {
    base.max_rrmse
  }
  {
    max_rrmse: r_lim,
    max_eigen_residual: base.max_eigen_residual,
    max_rollout_rrmse: if r_lim > base.max_rollout_rrmse {
      r_lim
    } else {
      base.max_rollout_rrmse
    },
    consistency_tol: base.consistency_tol,
  }
}

///|
fn parse_sindy_config(
  poly_degree : Int32,
  fourier_freq : Int32,
  diff_mode : String,
  sg_window : Int32,
  sg_order : Int32,
  optimizer : String,
  threshold : Double,
  alpha_or_nu : Double,
) -> Result[@dmd.SindyConfig, @dmd.DmdError] {
  let dm = if diff_mode == "" || diff_mode == "central4" {
    @dmd.Central4
  } else if diff_mode == "central2" {
    @dmd.Central2
  } else if diff_mode == "savgol" || diff_mode == "savitzky_golay" {
    @dmd.SavitzkyGolay(sg_window, sg_order)
  } else {
    return Err(
      @dmd.InvalidInput(
        "unknown diff_mode '" +
        diff_mode +
        "' (expected central2, central4, or savgol)",
      ),
    )
  }
  let opt = if optimizer == "" || optimizer == "stlsq" {
    @dmd.STLSQ(threshold, alpha_or_nu, 25)
  } else if optimizer == "sr3" || optimizer == "sr3_l0" {
    @dmd.SR3(threshold, alpha_or_nu, false, 60)
  } else if optimizer == "sr3_l1" {
    @dmd.SR3(threshold, alpha_or_nu, true, 60)
  } else {
    return Err(
      @dmd.InvalidInput(
        "unknown optimizer '" + optimizer + "' (expected stlsq, sr3, or sr3_l1)",
      ),
    )
  }
  Ok({
    poly_degree,
    include_bias: true,
    fourier_n_freq: fourier_freq,
    diff_method: dm,
    optimizer: opt,
  })
}

///|
fn json_str_escape(s : String) -> String {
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
fn content_envelope(fmt : String, content : String) -> String {
  "{\"ok\":true,\"schema_version\":" +
  json_str_escape(@dmd.SCHEMA_VERSION) +
  ",\"format\":" +
  json_str_escape(fmt) +
  ",\"content\":" +
  json_str_escape(content) +
  "}"
}

///|
#export_name("demo_dataset_csv")
pub fn demo_dataset_csv(name : String) -> String {
  if name == "coupled_oscillator_s" {
    @dmd.demo_coupled_oscillator_csv()
  } else if name == "coupled_oscillator_ms" {
    @dmd.demo_coupled_oscillator_ms_csv()
  } else if name == "noisy_oscillator" {
    @dmd.demo_noisy_oscillator_csv()
  } else if name == "standing_wave_1d" {
    @dmd.demo_standing_wave_csv()
  } else if name == "forced_actuator_dmdc" {
    @dmd.demo_forced_actuator_csv()
  } else if name == "lorenz_sindy" {
    @dmd.demo_lorenz_csv()
  } else if name == "lotka_volterra_sindy" {
    @dmd.demo_lotka_volterra_csv()
  } else if name == "lynx_hare_1900_1920" {
    @dmd.demo_lynx_hare_1900_1920_csv()
  } else if name == "duffing_sindyc" {
    @dmd.demo_duffing_sindyc_csv()
  } else if name == "cylinder_wake_meanfield" {
    @dmd.demo_cylinder_wake_csv()
  } else {
    ""
  }
}

///|
#export_name("run_dmd_bytes")
pub fn run_dmd_bytes(
  raw : Bytes,
  rank : Int32,
  exact_modes : Bool,
  max_rrmse : Double,
) -> String {
  let ds = match @dmd.parse_dmd_bytes(raw) {
    Ok(d) => d
    Err(e) => return @dmd.error_to_json(e)
  }
  let cfg : @dmd.DmdConfig = {
    svd_rank: parse_rank(rank),
    exact_modes,
    stability_tol: 1.0e-3,
  }
  let res = match @dmd.fit_dmd(ds, cfg) {
    Ok(r) => r
    Err(e) => return @dmd.error_to_json(e)
  }
  let cert = @dmd.audit_dmd(ds, res, make_audit_cfg(max_rrmse))
  @dmd.dmd_result_to_json(ds, res, Some(cert))
}

///|
#export_name("run_dmd_opt_bytes")
pub fn run_dmd_opt_bytes(
  raw : Bytes,
  rank : Int32,
  exact_modes : Bool,
  max_rrmse : Double,
) -> String {
  let ds = match @dmd.parse_dmd_bytes(raw) {
    Ok(d) => d
    Err(e) => return @dmd.error_to_json(e)
  }
  let cfg : @dmd.DmdConfig = {
    svd_rank: parse_rank(rank),
    exact_modes,
    stability_tol: 1.0e-3,
  }
  let res = match @dmd.fit_dmd_opt(ds, cfg) {
    Ok(r) => r
    Err(e) => return @dmd.error_to_json(e)
  }
  let cert = @dmd.audit_dmd(ds, res, make_audit_cfg(max_rrmse))
  @dmd.dmd_result_to_json(ds, res, Some(cert))
}

///|
#export_name("run_tlsq_dmd_bytes")
pub fn run_tlsq_dmd_bytes(
  raw : Bytes,
  rank : Int32,
  tlsq_rank : Int32,
  exact_modes : Bool,
  use_opt : Bool,
  max_rrmse : Double,
) -> String {
  let ds = match @dmd.parse_dmd_bytes(raw) {
    Ok(d) => d
    Err(e) => return @dmd.error_to_json(e)
  }
  let cfg : @dmd.DmdConfig = {
    svd_rank: parse_rank(rank),
    exact_modes,
    stability_tol: 1.0e-3,
  }
  let res = match @dmd.fit_tlsq_dmd(ds, tlsq_rank, cfg, use_opt) {
    Ok(r) => r
    Err(e) => return @dmd.error_to_json(e)
  }
  let cert = @dmd.audit_tlsq_dmd(ds, res, tlsq_rank, make_audit_cfg(max_rrmse))
  @dmd.dmd_result_to_json(ds, res, Some(cert))
}

///|
#export_name("run_fbdmd_bytes")
pub fn run_fbdmd_bytes(raw : Bytes, rank : Int32, max_rrmse : Double) -> String {
  let ds = match @dmd.parse_dmd_bytes(raw) {
    Ok(d) => d
    Err(e) => return @dmd.error_to_json(e)
  }
  let cfg : @dmd.DmdConfig = {
    svd_rank: parse_rank(rank),
    exact_modes: false,
    stability_tol: 1.0e-3,
  }
  let res = match @dmd.fit_fb_dmd(ds, cfg) {
    Ok(r) => r
    Err(e) => return @dmd.error_to_json(e)
  }
  let cert = @dmd.audit_dmd(ds, res, make_audit_cfg(max_rrmse))
  @dmd.dmd_result_to_json(ds, res, Some(cert))
}

///|
#export_name("run_hankel_bytes")
pub fn run_hankel_bytes(
  raw : Bytes,
  delays : Int32,
  rank : Int32,
  use_fb : Bool,
  max_rrmse : Double,
) -> String {
  let ds = match @dmd.parse_dmd_bytes(raw) {
    Ok(d) => d
    Err(e) => return @dmd.error_to_json(e)
  }
  let cfg : @dmd.HankelConfig = {
    delays,
    svd_rank: parse_rank(rank),
    exact_modes: true,
    use_fb,
    stability_tol: 1.0e-3,
  }
  let res = match @dmd.fit_hankel_dmd(ds, cfg) {
    Ok(r) => r
    Err(e) => return @dmd.error_to_json(e)
  }
  let cert = @dmd.audit_dmd(ds, res, make_audit_cfg(max_rrmse))
  @dmd.dmd_result_to_json(ds, res, Some(cert))
}

///|
#export_name("run_dmdc_bytes")
pub fn run_dmdc_bytes(
  raw : Bytes,
  rank_in : Int32,
  rank_out : Int32,
  max_rrmse : Double,
) -> String {
  let ds = match @dmd.parse_dmd_bytes(raw) {
    Ok(d) => d
    Err(e) => return @dmd.error_to_json(e)
  }
  let cfg : @dmd.DmdcConfig = {
    rank_input: parse_rank(rank_in),
    rank_output: parse_rank(rank_out),
    known_b: None,
    stability_tol: 1.0e-3,
  }
  let res = match @dmd.fit_dmdc(ds, cfg) {
    Ok(r) => r
    Err(e) => return @dmd.error_to_json(e)
  }
  let cert = @dmd.audit_dmdc(ds, res, make_audit_cfg(max_rrmse))
  @dmd.dmdc_result_to_json(ds, res, Some(cert))
}

///|
#export_name("run_sindy_bytes")
pub fn run_sindy_bytes(
  raw : Bytes,
  poly_degree : Int32,
  fourier_freq : Int32,
  diff_mode : String,
  sg_window : Int32,
  sg_order : Int32,
  optimizer : String,
  threshold : Double,
  alpha_or_nu : Double,
  max_rrmse : Double,
) -> String {
  let ds = match @dmd.parse_dmd_bytes(raw) {
    Ok(d) => d
    Err(e) => return @dmd.error_to_json(e)
  }
  let cfg = match
    parse_sindy_config(
      poly_degree, fourier_freq, diff_mode, sg_window, sg_order, optimizer, threshold,
      alpha_or_nu,
    ) {
    Ok(c) => c
    Err(e) => return @dmd.error_to_json(e)
  }
  let res = match @dmd.fit_sindy(ds, cfg) {
    Ok(r) => r
    Err(e) => return @dmd.error_to_json(e)
  }
  let cert = @dmd.audit_sindy(ds, res, cfg, make_audit_cfg(max_rrmse))
  @dmd.sindy_result_to_json(ds, res, Some(cert))
}

///|
#export_name("run_sindyc_bytes")
pub fn run_sindyc_bytes(
  raw : Bytes,
  poly_degree : Int32,
  fourier_freq : Int32,
  diff_mode : String,
  sg_window : Int32,
  sg_order : Int32,
  optimizer : String,
  threshold : Double,
  alpha_or_nu : Double,
  max_rrmse : Double,
) -> String {
  let ds = match @dmd.parse_dmd_bytes(raw) {
    Ok(d) => d
    Err(e) => return @dmd.error_to_json(e)
  }
  let cfg = match
    parse_sindy_config(
      poly_degree, fourier_freq, diff_mode, sg_window, sg_order, optimizer, threshold,
      alpha_or_nu,
    ) {
    Ok(c) => c
    Err(e) => return @dmd.error_to_json(e)
  }
  let res = match @dmd.fit_sindy_control(ds, cfg) {
    Ok(r) => r
    Err(e) => return @dmd.error_to_json(e)
  }
  let cert = @dmd.audit_sindy_control(ds, res, cfg, make_audit_cfg(max_rrmse))
  @dmd.sindy_result_to_json(ds, res, Some(cert))
}

///|
#export_name("run_forecast_bytes")
pub fn run_forecast_bytes(
  raw : Bytes,
  mode : String,
  delays : Int32,
  rank : Int32,
  n_steps : Int32,
) -> String {
  let ds = match @dmd.parse_dmd_bytes(raw) {
    Ok(d) => d
    Err(e) => return @dmd.error_to_json(e)
  }
  let fit_res = if mode == "fbdmd" {
    @dmd.fit_fb_dmd(ds, {
      svd_rank: parse_rank(rank),
      exact_modes: false,
      stability_tol: 1.0e-3,
    })
  } else if mode == "hankel" {
    @dmd.fit_hankel_dmd(ds, {
      delays,
      svd_rank: parse_rank(rank),
      exact_modes: true,
      use_fb: false,
      stability_tol: 1.0e-3,
    })
  } else if mode == "" || mode == "dmd" {
    @dmd.fit_dmd(ds, {
      svd_rank: parse_rank(rank),
      exact_modes: true,
      stability_tol: 1.0e-3,
    })
  } else {
    Err(
      @dmd.InvalidInput(
        "unknown forecast mode '" + mode + "' (expected dmd, fbdmd, or hankel)",
      ),
    )
  }
  let res = match fit_res {
    Ok(r) => r
    Err(e) => return @dmd.error_to_json(e)
  }
  let fc = match @dmd.forecast_dmd(res, n_steps) {
    Ok(mat) => mat
    Err(e) => return @dmd.error_to_json(e)
  }
  @dmd.forecast_to_json(ds, res, fc)
}

///|
#export_name("run_audit_bytes")
pub fn run_audit_bytes(
  raw : Bytes,
  mode : String,
  delays : Int32,
  rank : Int32,
  poly_degree : Int32,
  threshold : Double,
  max_rrmse : Double,
) -> String {
  let ds = match @dmd.parse_dmd_bytes(raw) {
    Ok(d) => d
    Err(e) => return @dmd.error_to_json(e)
  }
  let acfg = make_audit_cfg(max_rrmse)
  if mode == "" || mode == "dmd" {
    match
      @dmd.fit_dmd(ds, {
        svd_rank: parse_rank(rank),
        exact_modes: true,
        stability_tol: 1.0e-3,
      }) {
      Ok(r) => {
        let cert = @dmd.audit_dmd(ds, r, acfg)
        "{\"ok\":true,\"audit\":" + @dmd.audit_to_json(cert) + "}"
      }
      Err(e) => @dmd.error_to_json(e)
    }
  } else if mode == "fbdmd" {
    match
      @dmd.fit_fb_dmd(ds, {
        svd_rank: parse_rank(rank),
        exact_modes: false,
        stability_tol: 1.0e-3,
      }) {
      Ok(r) => {
        let cert = @dmd.audit_dmd(ds, r, acfg)
        "{\"ok\":true,\"audit\":" + @dmd.audit_to_json(cert) + "}"
      }
      Err(e) => @dmd.error_to_json(e)
    }
  } else if mode == "hankel" {
    match
      @dmd.fit_hankel_dmd(ds, {
        delays,
        svd_rank: parse_rank(rank),
        exact_modes: true,
        use_fb: false,
        stability_tol: 1.0e-3,
      }) {
      Ok(r) => {
        let cert = @dmd.audit_dmd(ds, r, acfg)
        "{\"ok\":true,\"audit\":" + @dmd.audit_to_json(cert) + "}"
      }
      Err(e) => @dmd.error_to_json(e)
    }
  } else if mode == "dmdc" {
    match
      @dmd.fit_dmdc(ds, {
        rank_input: parse_rank(rank),
        rank_output: @dmd.Full,
        known_b: None,
        stability_tol: 1.0e-3,
      }) {
      Ok(r) => {
        let cert = @dmd.audit_dmdc(ds, r, acfg)
        "{\"ok\":true,\"audit\":" + @dmd.audit_to_json(cert) + "}"
      }
      Err(e) => @dmd.error_to_json(e)
    }
  } else if mode == "sindy" {
    let scfg : @dmd.SindyConfig = {
      poly_degree,
      include_bias: true,
      fourier_n_freq: 0,
      diff_method: @dmd.Central4,
      optimizer: @dmd.STLSQ(threshold, 1.0e-5, 25),
    }
    match @dmd.fit_sindy(ds, scfg) {
      Ok(r) => {
        let cert = @dmd.audit_sindy(ds, r, scfg, acfg)
        "{\"ok\":true,\"audit\":" + @dmd.audit_to_json(cert) + "}"
      }
      Err(e) => @dmd.error_to_json(e)
    }
  } else if mode == "sindyc" {
    let scfg : @dmd.SindyConfig = {
      poly_degree,
      include_bias: true,
      fourier_n_freq: 0,
      diff_method: @dmd.Central4,
      optimizer: @dmd.STLSQ(threshold, 1.0e-5, 25),
    }
    match @dmd.fit_sindy_control(ds, scfg) {
      Ok(r) => {
        let cert = @dmd.audit_sindy_control(ds, r, scfg, acfg)
        "{\"ok\":true,\"audit\":" + @dmd.audit_to_json(cert) + "}"
      }
      Err(e) => @dmd.error_to_json(e)
    }
  } else {
    @dmd.error_to_json(
      @dmd.InvalidInput(
        "unknown audit mode '" +
        mode +
        "' (expected dmd, fbdmd, hankel, dmdc, sindy, or sindyc)",
      ),
    )
  }
}

///|
#export_name("run_diff_bytes")
pub fn run_diff_bytes(
  raw_a : Bytes,
  raw_b : Bytes,
  mode : String,
  delays : Int32,
  rank : Int32,
  tol : Double,
) -> String {
  let dsa = match @dmd.parse_dmd_bytes(raw_a) {
    Ok(d) => d
    Err(e) => return @dmd.error_to_json(e)
  }
  let dsb = match @dmd.parse_dmd_bytes(raw_b) {
    Ok(d) => d
    Err(e) => return @dmd.error_to_json(e)
  }
  let fit_pair = if mode == "fbdmd" {
    let cfg : @dmd.DmdConfig = {
      svd_rank: parse_rank(rank),
      exact_modes: false,
      stability_tol: 1.0e-3,
    }
    (@dmd.fit_fb_dmd(dsa, cfg), @dmd.fit_fb_dmd(dsb, cfg))
  } else if mode == "hankel" {
    let cfg : @dmd.HankelConfig = {
      delays,
      svd_rank: parse_rank(rank),
      exact_modes: true,
      use_fb: false,
      stability_tol: 1.0e-3,
    }
    (@dmd.fit_hankel_dmd(dsa, cfg), @dmd.fit_hankel_dmd(dsb, cfg))
  } else if mode == "" || mode == "dmd" {
    let cfg : @dmd.DmdConfig = {
      svd_rank: parse_rank(rank),
      exact_modes: true,
      stability_tol: 1.0e-3,
    }
    (@dmd.fit_dmd(dsa, cfg), @dmd.fit_dmd(dsb, cfg))
  } else {
    return @dmd.error_to_json(
      @dmd.InvalidInput(
        "unknown diff mode '" + mode + "' (expected dmd, fbdmd, or hankel)",
      ),
    )
  }
  match fit_pair {
    (Ok(ra), Ok(rb)) => @dmd.diff_to_json(@dmd.diff_dmd_results(ra, rb, tol))
    (Err(e), _) => @dmd.error_to_json(e)
    (_, Err(e)) => @dmd.error_to_json(e)
  }
}

///|
#export_name("run_render_svg_bytes")
pub fn run_render_svg_bytes(
  raw : Bytes,
  mode : String,
  delays : Int32,
  rank : Int32,
  poly_degree : Int32,
  threshold : Double,
  forecast_steps : Int32,
) -> String {
  let ds = match @dmd.parse_dmd_bytes(raw) {
    Ok(d) => d
    Err(e) => return @dmd.error_to_json(e)
  }
  if mode == "sindy" {
    let scfg : @dmd.SindyConfig = {
      poly_degree,
      include_bias: true,
      fourier_n_freq: 0,
      diff_method: @dmd.Central4,
      optimizer: @dmd.STLSQ(threshold, 1.0e-5, 25),
    }
    match @dmd.fit_sindy(ds, scfg) {
      Ok(r) => content_envelope("svg", @dmd.render_sindy_svg(ds, r))
      Err(e) => @dmd.error_to_json(e)
    }
  } else if mode == "sindyc" {
    let scfg : @dmd.SindyConfig = {
      poly_degree,
      include_bias: true,
      fourier_n_freq: 0,
      diff_method: @dmd.Central4,
      optimizer: @dmd.STLSQ(threshold, 1.0e-5, 25),
    }
    match @dmd.fit_sindy_control(ds, scfg) {
      Ok(r) => content_envelope("svg", @dmd.render_sindy_svg(ds, r))
      Err(e) => @dmd.error_to_json(e)
    }
  } else if mode == "dmdc" {
    match @dmd.fit_dmdc(ds, @dmd.DmdcConfig::default()) {
      Ok(r) => content_envelope("svg", @dmd.render_dmdc_svg(ds, r))
      Err(e) => @dmd.error_to_json(e)
    }
  } else {
    let fit_res = if mode == "fbdmd" {
      @dmd.fit_fb_dmd(ds, {
        svd_rank: parse_rank(rank),
        exact_modes: false,
        stability_tol: 1.0e-3,
      })
    } else if mode == "hankel" {
      @dmd.fit_hankel_dmd(ds, {
        delays,
        svd_rank: parse_rank(rank),
        exact_modes: true,
        use_fb: false,
        stability_tol: 1.0e-3,
      })
    } else if mode == "" || mode == "dmd" {
      @dmd.fit_dmd(ds, {
        svd_rank: parse_rank(rank),
        exact_modes: true,
        stability_tol: 1.0e-3,
      })
    } else {
      Err(@dmd.InvalidInput("unknown render-svg mode '" + mode + "'"))
    }
    match fit_res {
      Ok(r) => {
        let fc : @dmd.DenseMatrix? = if forecast_steps > ds.states.cols {
          match @dmd.forecast_dmd(r, forecast_steps) {
            Ok(m) => Some(m)
            Err(_e) => None
          }
        } else {
          None
        }
        content_envelope("svg", @dmd.render_dmd_svg(ds, r, fc))
      }
      Err(e) => @dmd.error_to_json(e)
    }
  }
}

///|
#export_name("run_render_html_bytes")
pub fn run_render_html_bytes(
  raw : Bytes,
  mode : String,
  delays : Int32,
  rank : Int32,
  poly_degree : Int32,
  threshold : Double,
  forecast_steps : Int32,
) -> String {
  let ds = match @dmd.parse_dmd_bytes(raw) {
    Ok(d) => d
    Err(e) => return @dmd.error_to_json(e)
  }
  let acfg = @dmd.AuditConfig::default()
  if mode == "sindy" {
    let scfg : @dmd.SindyConfig = {
      poly_degree,
      include_bias: true,
      fourier_n_freq: 0,
      diff_method: @dmd.Central4,
      optimizer: @dmd.STLSQ(threshold, 1.0e-5, 25),
    }
    match @dmd.fit_sindy(ds, scfg) {
      Ok(r) => {
        let cert = @dmd.audit_sindy(ds, r, scfg, acfg)
        content_envelope("html", @dmd.render_sindy_html(ds, r, cert))
      }
      Err(e) => @dmd.error_to_json(e)
    }
  } else if mode == "sindyc" {
    let scfg : @dmd.SindyConfig = {
      poly_degree,
      include_bias: true,
      fourier_n_freq: 0,
      diff_method: @dmd.Central4,
      optimizer: @dmd.STLSQ(threshold, 1.0e-5, 25),
    }
    match @dmd.fit_sindy_control(ds, scfg) {
      Ok(r) => {
        let cert = @dmd.audit_sindy_control(ds, r, scfg, acfg)
        content_envelope("html", @dmd.render_sindy_html(ds, r, cert))
      }
      Err(e) => @dmd.error_to_json(e)
    }
  } else if mode == "dmdc" {
    match @dmd.fit_dmdc(ds, @dmd.DmdcConfig::default()) {
      Ok(r) => {
        let cert = @dmd.audit_dmdc(ds, r, acfg)
        content_envelope("html", @dmd.render_dmdc_html(ds, r, cert))
      }
      Err(e) => @dmd.error_to_json(e)
    }
  } else {
    let fit_res = if mode == "fbdmd" {
      @dmd.fit_fb_dmd(ds, {
        svd_rank: parse_rank(rank),
        exact_modes: false,
        stability_tol: 1.0e-3,
      })
    } else if mode == "hankel" {
      @dmd.fit_hankel_dmd(ds, {
        delays,
        svd_rank: parse_rank(rank),
        exact_modes: true,
        use_fb: false,
        stability_tol: 1.0e-3,
      })
    } else if mode == "" || mode == "dmd" {
      @dmd.fit_dmd(ds, {
        svd_rank: parse_rank(rank),
        exact_modes: true,
        stability_tol: 1.0e-3,
      })
    } else {
      Err(@dmd.InvalidInput("unknown render-html mode '" + mode + "'"))
    }
    match fit_res {
      Ok(r) => {
        let cert = @dmd.audit_dmd(ds, r, acfg)
        let fc : @dmd.DenseMatrix? = if forecast_steps > ds.states.cols {
          match @dmd.forecast_dmd(r, forecast_steps) {
            Ok(m) => Some(m)
            Err(_e) => None
          }
        } else {
          None
        }
        content_envelope("html", @dmd.render_dmd_html(ds, r, fc, cert))
      }
      Err(e) => @dmd.error_to_json(e)
    }
  }
}

///|
fn main {
  let osc_res = @dmd.parse_dmd_csv(@dmd.demo_coupled_oscillator_csv())
  let noisy_res = @dmd.parse_dmd_csv(@dmd.demo_noisy_oscillator_csv())
  let wave_res = @dmd.parse_dmd_csv(@dmd.demo_standing_wave_csv())
  let ctrl_res = @dmd.parse_dmd_csv(@dmd.demo_forced_actuator_csv())
  let lorenz_res = @dmd.parse_dmd_csv(@dmd.demo_lorenz_csv())
  match (osc_res, noisy_res, wave_res, ctrl_res, lorenz_res) {
    (Ok(osc), Ok(noisy), Ok(wave), Ok(ctrl), Ok(lorenz)) => {
      let dmd_fit = @dmd.fit_dmd(osc, {
        svd_rank: @dmd.Fixed(4),
        exact_modes: true,
        stability_tol: 1.0e-3,
      })
      let fb_fit = @dmd.fit_fb_dmd(noisy, {
        svd_rank: @dmd.Fixed(4),
        exact_modes: false,
        stability_tol: 1.0e-3,
      })
      let hk_fit = @dmd.fit_hankel_dmd(wave, {
        delays: 12,
        svd_rank: @dmd.Fixed(4),
        exact_modes: true,
        use_fb: false,
        stability_tol: 1.0e-3,
      })
      let dmdc_fit = @dmd.fit_dmdc(ctrl, @dmd.DmdcConfig::default())
      let scfg : @dmd.SindyConfig = {
        poly_degree: 2,
        include_bias: true,
        fourier_n_freq: 0,
        diff_method: @dmd.Central4,
        optimizer: @dmd.STLSQ(0.5, 1.0e-5, 25),
      }
      let sindy_fit = @dmd.fit_sindy(lorenz, scfg)
      match (dmd_fit, fb_fit, hk_fit, dmdc_fit, sindy_fit) {
        (Ok(r_dmd), Ok(r_fb), Ok(r_hk), Ok(r_dmdc), Ok(r_sindy)) => {
          let acfg = @dmd.AuditConfig::default()
          let c_dmd = @dmd.audit_dmd(osc, r_dmd, acfg)
          let c_fb = @dmd.audit_dmd(noisy, r_fb, acfg)
          let c_hk = @dmd.audit_dmd(wave, r_hk, acfg)
          let c_dmdc = @dmd.audit_dmdc(ctrl, r_dmdc, acfg)
          let c_sindy = @dmd.audit_sindy(lorenz, r_sindy, scfg, acfg)
          let all_cert = c_dmd.certified &&
            c_fb.certified &&
            c_hk.certified &&
            c_dmdc.certified &&
            c_sindy.certified
          let buf = StringBuilder()
          buf.write_string("{\"ok\":")
          buf.write_string(if all_cert { "true" } else { "false" })
          buf.write_string(",\"schema_version\":\"")
          buf.write_string(@dmd.SCHEMA_VERSION)
          buf.write_string("\",\"exact_dmd_rrmse\":")
          buf.write_string(r_dmd.rrmse.to_string())
          buf.write_string(",\"exact_dmd_dom_freq_hz\":")
          buf.write_string(r_dmd.modes[0].frequency_hz.abs().to_string())
          buf.write_string(",\"exact_dmd_sha256\":\"")
          buf.write_string(c_dmd.sha256_fingerprint)
          buf.write_string("\",\"fb_dmd_rrmse\":")
          buf.write_string(r_fb.rrmse.to_string())
          buf.write_string(",\"fb_dmd_sha256\":\"")
          buf.write_string(c_fb.sha256_fingerprint)
          buf.write_string("\",\"hankel_dmd_rrmse\":")
          buf.write_string(r_hk.rrmse.to_string())
          buf.write_string(",\"hankel_dmd_sha256\":\"")
          buf.write_string(c_hk.sha256_fingerprint)
          buf.write_string("\",\"dmdc_one_step_rrmse\":")
          buf.write_string(r_dmdc.one_step_rrmse.to_string())
          buf.write_string(",\"dmdc_rollout_rrmse\":")
          buf.write_string(r_dmdc.rollout_rrmse.to_string())
          buf.write_string(",\"dmdc_sha256\":\"")
          buf.write_string(c_dmdc.sha256_fingerprint)
          buf.write_string("\",\"sindy_active_terms\":")
          buf.write_string(r_sindy.nonzero_terms.to_string())
          buf.write_string(",\"sindy_deriv_rrmse\":")
          buf.write_string(r_sindy.derivative_rrmse.to_string())
          buf.write_string(",\"sindy_rollout_rrmse\":")
          buf.write_string(r_sindy.rollout_rrmse.to_string())
          buf.write_string(",\"sindy_sha256\":\"")
          buf.write_string(c_sindy.sha256_fingerprint)
          buf.write_string("\"}")
          println(buf.to_string())
        }
        _ => println("{\"ok\":false,\"error\":\"fit failure in cmd/main\"}")
      }
    }
    _ =>
      println("{\"ok\":false,\"error\":\"dataset parse failure in cmd/main\"}")
  }
}

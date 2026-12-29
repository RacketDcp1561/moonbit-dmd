///|
fn main {
  let osc_res = @dmd.parse_dmd_csv(@dmd.demo_coupled_oscillator_csv())
  let noisy_res = @dmd.parse_dmd_csv(@dmd.demo_noisy_oscillator_csv())
  let wave_res = @dmd.parse_dmd_csv(@dmd.demo_standing_wave_csv())
  let ctrl_res = @dmd.parse_dmd_csv(@dmd.demo_forced_actuator_csv())
  let lorenz_res = @dmd.parse_dmd_csv(@dmd.demo_lorenz_csv())
  let duff_res = @dmd.parse_dmd_csv(@dmd.demo_duffing_sindyc_csv())
  let wake_res = @dmd.parse_dmd_csv(@dmd.demo_cylinder_wake_csv())
  let lynx_res = @dmd.parse_dmd_csv(@dmd.demo_lynx_hare_1900_1920_csv())
  match
    (
      osc_res, noisy_res, wave_res, ctrl_res, lorenz_res, duff_res, wake_res, lynx_res,
    ) {
    (
      Ok(osc),
      Ok(noisy),
      Ok(wave),
      Ok(ctrl),
      Ok(lorenz),
      Ok(duff),
      Ok(wake),
      Ok(lynx),
    ) => {
      let cfg4 : @dmd.DmdConfig = {
        svd_rank: @dmd.Fixed(4),
        exact_modes: true,
        stability_tol: 1.0e-3,
      }
      let dmd_fit = @dmd.fit_dmd(osc, cfg4)
      let opt_fit = @dmd.fit_dmd_opt(noisy, cfg4)
      let tlsq_fit = @dmd.fit_tlsq_dmd(noisy, 4, cfg4, true)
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
      let lynx_fit = @dmd.fit_hankel_dmd(lynx, {
        delays: 5,
        svd_rank: @dmd.Fixed(6),
        exact_modes: true,
        use_fb: false,
        stability_tol: 1.0e-2,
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
      let dcfg : @dmd.SindyConfig = {
        poly_degree: 3,
        include_bias: true,
        fourier_n_freq: 0,
        diff_method: @dmd.Central4,
        optimizer: @dmd.STLSQ(0.15, 1.0e-5, 25),
      }
      let sindyc_fit = @dmd.fit_sindy_control(duff, dcfg)
      let wcfg : @dmd.SindyConfig = {
        poly_degree: 2,
        include_bias: true,
        fourier_n_freq: 0,
        diff_method: @dmd.Central4,
        optimizer: @dmd.STLSQ(0.1, 1.0e-5, 25),
      }
      let wake_fit = @dmd.fit_sindy(wake, wcfg)
      match
        (
          dmd_fit, opt_fit, tlsq_fit, fb_fit, hk_fit, lynx_fit, dmdc_fit, sindy_fit,
          sindyc_fit, wake_fit,
        ) {
        (
          Ok(r_dmd),
          Ok(r_opt),
          Ok(r_tlsq),
          Ok(r_fb),
          Ok(r_hk),
          Ok(r_lynx),
          Ok(r_dmdc),
          Ok(r_sindy),
          Ok(r_sindyc),
          Ok(r_wake),
        ) => {
          let acfg = @dmd.AuditConfig::default()
          let c_dmd = @dmd.audit_dmd(osc, r_dmd, acfg)
          let c_opt = @dmd.audit_dmd(noisy, r_opt, acfg)
          let c_tlsq = @dmd.audit_tlsq_dmd(noisy, r_tlsq, 4, acfg)
          let c_fb = @dmd.audit_dmd(noisy, r_fb, acfg)
          let c_hk = @dmd.audit_dmd(wave, r_hk, acfg)
          let c_lynx = @dmd.audit_dmd(lynx, r_lynx, { ..acfg, max_rrmse: 0.45, })
          let c_dmdc = @dmd.audit_dmdc(ctrl, r_dmdc, acfg)
          let c_sindy = @dmd.audit_sindy(lorenz, r_sindy, scfg, acfg)
          let c_sindyc = @dmd.audit_sindy_control(duff, r_sindyc, dcfg, acfg)
          let c_wake = @dmd.audit_sindy(wake, r_wake, wcfg, acfg)
          let all_cert = c_dmd.certified &&
            c_opt.certified &&
            c_tlsq.certified &&
            c_fb.certified &&
            c_hk.certified &&
            c_lynx.certified &&
            c_dmdc.certified &&
            c_sindy.certified &&
            c_sindyc.certified &&
            c_wake.certified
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
          buf.write_string("\",\"opt_dmd_rrmse\":")
          buf.write_string(r_opt.rrmse.to_string())
          buf.write_string(",\"opt_dmd_sha256\":\"")
          buf.write_string(c_opt.sha256_fingerprint)
          buf.write_string("\",\"tlsq_dmd_rrmse\":")
          buf.write_string(r_tlsq.rrmse.to_string())
          buf.write_string(",\"tlsq_dmd_sha256\":\"")
          buf.write_string(c_tlsq.sha256_fingerprint)
          buf.write_string("\",\"fb_dmd_rrmse\":")
          buf.write_string(r_fb.rrmse.to_string())
          buf.write_string(",\"fb_dmd_sha256\":\"")
          buf.write_string(c_fb.sha256_fingerprint)
          buf.write_string("\",\"hankel_dmd_rrmse\":")
          buf.write_string(r_hk.rrmse.to_string())
          buf.write_string(",\"hankel_dmd_sha256\":\"")
          buf.write_string(c_hk.sha256_fingerprint)
          buf.write_string("\",\"lynx_hare_sha256\":\"")
          buf.write_string(c_lynx.sha256_fingerprint)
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
          buf.write_string("\",\"sindyc_active_terms\":")
          buf.write_string(r_sindyc.nonzero_terms.to_string())
          buf.write_string(",\"sindyc_rollout_rrmse\":")
          buf.write_string(r_sindyc.rollout_rrmse.to_string())
          buf.write_string(",\"sindyc_sha256\":\"")
          buf.write_string(c_sindyc.sha256_fingerprint)
          buf.write_string("\",\"wake_active_terms\":")
          buf.write_string(r_wake.nonzero_terms.to_string())
          buf.write_string(",\"wake_sha256\":\"")
          buf.write_string(c_wake.sha256_fingerprint)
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

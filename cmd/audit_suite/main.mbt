///|
fn main {
  let osc_s_res = @dmd.parse_dmd_csv(@dmd.demo_coupled_oscillator_csv())
  let osc_ms_res = @dmd.parse_dmd_csv(@dmd.demo_coupled_oscillator_ms_csv())
  let wave_res = @dmd.parse_dmd_csv(@dmd.demo_standing_wave_csv())
  let ctrl_res = @dmd.parse_dmd_csv(@dmd.demo_forced_actuator_csv())
  let lv_res = @dmd.parse_dmd_csv(@dmd.demo_lotka_volterra_csv())
  match (osc_s_res, osc_ms_res, wave_res, ctrl_res, lv_res) {
    (Ok(osc_s), Ok(osc_ms), Ok(wave), Ok(ctrl), Ok(lv)) => {
      let cfg : @dmd.DmdConfig = {
        svd_rank: @dmd.Fixed(4),
        exact_modes: true,
        stability_tol: 1.0e-3,
      }
      let r_s = @dmd.fit_dmd(osc_s, cfg)
      let r_ms = @dmd.fit_dmd(osc_ms, cfg)
      let r_hk = @dmd.fit_hankel_dmd(wave, {
        delays: 12,
        svd_rank: @dmd.Fixed(4),
        exact_modes: true,
        use_fb: false,
        stability_tol: 1.0e-3,
      })
      let r_dc = @dmd.fit_dmdc(ctrl, @dmd.DmdcConfig::default())
      let scfg : @dmd.SindyConfig = {
        poly_degree: 2,
        include_bias: true,
        fourier_n_freq: 0,
        diff_method: @dmd.Central4,
        optimizer: @dmd.STLSQ(0.2, 1.0e-5, 25),
      }
      let r_si = @dmd.fit_sindy(lv, scfg)
      match (r_s, r_ms, r_hk, r_dc, r_si) {
        (Ok(d_s), Ok(d_ms), Ok(d_hk), Ok(d_dc), Ok(d_si)) => {
          let acfg = @dmd.AuditConfig::default()
          let cert_s = @dmd.audit_dmd(osc_s, d_s, acfg)
          let cert_ms = @dmd.audit_dmd(osc_ms, d_ms, acfg)
          let cert_hk = @dmd.audit_dmd(wave, d_hk, acfg)
          let cert_dc = @dmd.audit_dmdc(ctrl, d_dc, acfg)
          let cert_si = @dmd.audit_sindy(lv, d_si, scfg, acfg)
          let unit_diff = @dmd.diff_dmd_results(d_s, d_ms, 1.0e-11)
          // Negative control tamper check: perturb reported RRMSE
          let tampered : @dmd.DmdResult = {
            variant: d_s.variant,
            n_states: d_s.n_states,
            n_snapshots: d_s.n_snapshots,
            rank: d_s.rank,
            dt_seconds: d_s.dt_seconds,
            delay_embeddings: d_s.delay_embeddings,
            singular_values: d_s.singular_values,
            atilde: d_s.atilde,
            modes: d_s.modes,
            reconstructed: d_s.reconstructed,
            rrmse: d_s.rrmse + 0.05,
            max_abs_error: d_s.max_abs_error,
          }
          let tamper_cert = @dmd.audit_dmd(osc_s, tampered, acfg)
          let tamper_rejected = !tamper_cert.certified
          let all_ok = cert_s.certified &&
            cert_ms.certified &&
            cert_hk.certified &&
            cert_dc.certified &&
            cert_si.certified &&
            unit_diff.within_tolerance &&
            tamper_rejected
          let buf = StringBuilder()
          buf.write_string("{\"ok\":")
          buf.write_string(if all_ok { "true" } else { "false" })
          buf.write_string(",\"unit_invariance_ok\":")
          buf.write_string(
            if unit_diff.within_tolerance {
              "true"
            } else {
              "false"
            },
          )
          buf.write_string(",\"unit_max_freq_diff_hz\":")
          buf.write_string(unit_diff.max_frequency_hz_diff.to_string())
          buf.write_string(",\"tamper_rejected\":")
          buf.write_string(if tamper_rejected { "true" } else { "false" })
          buf.write_string(",\"s_sha256\":\"")
          buf.write_string(cert_s.sha256_fingerprint)
          buf.write_string("\",\"ms_sha256\":\"")
          buf.write_string(cert_ms.sha256_fingerprint)
          buf.write_string("\",\"hankel_sha256\":\"")
          buf.write_string(cert_hk.sha256_fingerprint)
          buf.write_string("\",\"dmdc_sha256\":\"")
          buf.write_string(cert_dc.sha256_fingerprint)
          buf.write_string("\",\"sindy_lv_active_terms\":")
          buf.write_string(d_si.nonzero_terms.to_string())
          buf.write_string(",\"sindy_lv_sha256\":\"")
          buf.write_string(cert_si.sha256_fingerprint)
          buf.write_string("\"}")
          println(buf.to_string())
        }
        _ =>
          println("{\"ok\":false,\"error\":\"fit failure in cmd/audit_suite\"}")
      }
    }
    _ =>
      println("{\"ok\":false,\"error\":\"parse failure in cmd/audit_suite\"}")
  }
}

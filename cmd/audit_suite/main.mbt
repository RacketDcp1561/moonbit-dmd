///|
fn main {
  let osc_s_res = @dmd.parse_dmd_csv(@dmd.demo_coupled_oscillator_csv())
  let osc_ms_res = @dmd.parse_dmd_csv(@dmd.demo_coupled_oscillator_ms_csv())
  let wave_res = @dmd.parse_dmd_csv(@dmd.demo_standing_wave_csv())
  let ctrl_res = @dmd.parse_dmd_csv(@dmd.demo_forced_actuator_csv())
  let lv_res = @dmd.parse_dmd_csv(@dmd.demo_lotka_volterra_csv())
  let duff_res = @dmd.parse_dmd_csv(@dmd.demo_duffing_sindyc_csv())
  match (osc_s_res, osc_ms_res, wave_res, ctrl_res, lv_res, duff_res) {
    (Ok(osc_s), Ok(osc_ms), Ok(wave), Ok(ctrl), Ok(lv), Ok(duff)) => {
      let cfg : @dmd.DmdConfig = {
        svd_rank: @dmd.Fixed(4),
        exact_modes: true,
        stability_tol: 1.0e-3,
      }
      // Also synthesize ns and h SI-invariance twins via encode/parse round-trip
      let ns_csv = @dmd.encode_dmd_csv({
        ..osc_s,
        time_unit: @dmd.Nanoseconds,
        dt_raw: osc_s.dt_seconds / @dmd.Nanoseconds.to_seconds(),
      })
      let hr_csv = @dmd.encode_dmd_csv({
        ..osc_s,
        time_unit: @dmd.Hours,
        dt_raw: osc_s.dt_seconds / @dmd.Hours.to_seconds(),
      })
      match (@dmd.parse_dmd_csv(ns_csv), @dmd.parse_dmd_csv(hr_csv)) {
        (Ok(osc_ns), Ok(osc_hr)) => {
          let r_s = @dmd.fit_dmd(osc_s, cfg)
          let r_ms = @dmd.fit_dmd(osc_ms, cfg)
          let r_ns = @dmd.fit_dmd(osc_ns, cfg)
          let r_hr = @dmd.fit_dmd(osc_hr, cfg)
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
          let dcfg : @dmd.SindyConfig = {
            poly_degree: 3,
            include_bias: true,
            fourier_n_freq: 0,
            diff_method: @dmd.Central4,
            optimizer: @dmd.STLSQ(0.15, 1.0e-5, 25),
          }
          let r_sc = @dmd.fit_sindy_control(duff, dcfg)
          match (r_s, r_ms, r_ns, r_hr, r_hk, r_dc, r_si, r_sc) {
            (
              Ok(d_s),
              Ok(d_ms),
              Ok(d_ns),
              Ok(d_hr),
              Ok(d_hk),
              Ok(d_dc),
              Ok(d_si),
              Ok(d_sc),
            ) => {
              let acfg = @dmd.AuditConfig::default()
              let cert_s = @dmd.audit_dmd(osc_s, d_s, acfg)
              let cert_ms = @dmd.audit_dmd(osc_ms, d_ms, acfg)
              let cert_ns = @dmd.audit_dmd(osc_ns, d_ns, acfg)
              let cert_hr = @dmd.audit_dmd(osc_hr, d_hr, acfg)
              let cert_hk = @dmd.audit_dmd(wave, d_hk, acfg)
              let cert_dc = @dmd.audit_dmdc(ctrl, d_dc, acfg)
              let cert_si = @dmd.audit_sindy(lv, d_si, scfg, acfg)
              let cert_sc = @dmd.audit_sindy_control(duff, d_sc, dcfg, acfg)
              let unit_diff_ms = @dmd.diff_dmd_results(d_s, d_ms, 1.0e-11)
              let unit_diff_ns = @dmd.diff_dmd_results(d_s, d_ns, 1.0e-11)
              let unit_diff_hr = @dmd.diff_dmd_results(d_s, d_hr, 1.0e-11)
              let unit_ok = unit_diff_ms.within_tolerance &&
                unit_diff_ns.within_tolerance &&
                unit_diff_hr.within_tolerance &&
                cert_s.sha256_fingerprint == cert_ms.sha256_fingerprint &&
                cert_s.sha256_fingerprint == cert_ns.sha256_fingerprint &&
                cert_s.sha256_fingerprint == cert_hr.sha256_fingerprint
              // P0-5 negative controls: (1) RRMSE tamper, (2) Hankel Atilde tamper, (3) SINDYc coeff tamper
              let tamper_rrmse = !@dmd.audit_dmd(
                  osc_s,
                  { ..d_s, rrmse: d_s.rrmse + 0.05, },
                  acfg,
                ).certified
              let bad_hk_at = d_hk.atilde.clone()
              bad_hk_at.set(0, 0, bad_hk_at.get(0, 0) + 0.05)
              let tamper_hk = !@dmd.audit_dmd(
                  wave,
                  { ..d_hk, atilde: bad_hk_at, },
                  acfg,
                ).certified
              let bad_sc_c = d_sc.coefficients.clone()
              bad_sc_c.set(1, 1, bad_sc_c.get(1, 1) + 0.25)
              let tamper_sc = !@dmd.audit_sindy_control(
                  duff,
                  { ..d_sc, coefficients: bad_sc_c, },
                  dcfg,
                  acfg,
                ).certified
              let tamper_rejected = tamper_rrmse && tamper_hk && tamper_sc
              let all_ok = cert_s.certified &&
                cert_ms.certified &&
                cert_ns.certified &&
                cert_hr.certified &&
                cert_hk.certified &&
                cert_dc.certified &&
                cert_si.certified &&
                cert_sc.certified &&
                unit_ok &&
                tamper_rejected
              let buf = StringBuilder()
              buf.write_string("{\"ok\":")
              buf.write_string(if all_ok { "true" } else { "false" })
              buf.write_string(",\"unit_invariance_ok\":")
              buf.write_string(if unit_ok { "true" } else { "false" })
              buf.write_string(",\"unit_max_freq_diff_hz\":")
              buf.write_string(unit_diff_ms.max_frequency_hz_diff.to_string())
              buf.write_string(",\"tamper_rejected\":")
              buf.write_string(if tamper_rejected { "true" } else { "false" })
              buf.write_string(",\"s_sha256\":\"")
              buf.write_string(cert_s.sha256_fingerprint)
              buf.write_string("\",\"ms_sha256\":\"")
              buf.write_string(cert_ms.sha256_fingerprint)
              buf.write_string("\",\"ns_sha256\":\"")
              buf.write_string(cert_ns.sha256_fingerprint)
              buf.write_string("\",\"h_sha256\":\"")
              buf.write_string(cert_hr.sha256_fingerprint)
              buf.write_string("\",\"hankel_sha256\":\"")
              buf.write_string(cert_hk.sha256_fingerprint)
              buf.write_string("\",\"dmdc_sha256\":\"")
              buf.write_string(cert_dc.sha256_fingerprint)
              buf.write_string("\",\"sindy_lv_active_terms\":")
              buf.write_string(d_si.nonzero_terms.to_string())
              buf.write_string(",\"sindy_lv_sha256\":\"")
              buf.write_string(cert_si.sha256_fingerprint)
              buf.write_string("\",\"sindyc_active_terms\":")
              buf.write_string(d_sc.nonzero_terms.to_string())
              buf.write_string(",\"sindyc_sha256\":\"")
              buf.write_string(cert_sc.sha256_fingerprint)
              buf.write_string("\"}")
              println(buf.to_string())
            }
            _ =>
              println(
                "{\"ok\":false,\"error\":\"fit failure in cmd/audit_suite\"}",
              )
          }
        }
        _ =>
          println(
            "{\"ok\":false,\"error\":\"unit roundtrip parse failure in cmd/audit_suite\"}",
          )
      }
    }
    _ =>
      println("{\"ok\":false,\"error\":\"parse failure in cmd/audit_suite\"}")
  }
}

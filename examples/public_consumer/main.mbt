///|
fn encode_utf16_le_with_bom(s : String) -> Bytes {
  let out : Array[Byte] = [b'\xFF', b'\xFE']
  for ch in s {
    let cp = ch.to_int()
    out.push((cp & 0xFF).to_byte())
    out.push(((cp >> 8) & 0xFF).to_byte())
  }
  Bytes::from_array(out)
}

///|
fn main {
  let osc_s_res = @dmd.parse_dmd_csv(@dmd.demo_coupled_oscillator_csv())
  let osc_ms_res = @dmd.parse_dmd_bytes(
    encode_utf16_le_with_bom(@dmd.demo_coupled_oscillator_ms_csv()),
  )
  let noisy_res = @dmd.parse_dmd_csv(@dmd.demo_noisy_oscillator_csv())
  let wave_res = @dmd.parse_dmd_csv(@dmd.demo_standing_wave_csv())
  let ctrl_res = @dmd.parse_dmd_csv(@dmd.demo_forced_actuator_csv())
  let lorenz_res = @dmd.parse_dmd_csv(@dmd.demo_lorenz_csv())
  let duffing_res = @dmd.parse_dmd_csv(@dmd.demo_duffing_sindyc_csv())
  match
    (
      osc_s_res,
      osc_ms_res,
      noisy_res,
      wave_res,
      ctrl_res,
      lorenz_res,
      duffing_res,
    ) {
    (
      Ok(osc_s),
      Ok(osc_ms),
      Ok(noisy),
      Ok(wave),
      Ok(ctrl),
      Ok(lorenz),
      Ok(duffing),
    ) => {
      let cfg : @dmd.DmdConfig = {
        svd_rank: @dmd.Fixed(4),
        exact_modes: true,
        stability_tol: 1.0e-3,
      }
      let r_s = @dmd.fit_dmd(osc_s, cfg)
      let r_ms = @dmd.fit_dmd(osc_ms, cfg)
      let r_fb = @dmd.fit_fb_dmd(noisy, {
        svd_rank: @dmd.Fixed(4),
        exact_modes: false,
        stability_tol: 1.0e-3,
      })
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
        optimizer: @dmd.STLSQ(0.5, 1.0e-5, 25),
      }
      let r_si = @dmd.fit_sindy(lorenz, scfg)
      let r_tlsq = @dmd.fit_tlsq_dmd(noisy, 4, cfg, true)
      let dcfg : @dmd.SindyConfig = {
        poly_degree: 3,
        include_bias: true,
        fourier_n_freq: 0,
        diff_method: @dmd.Central4,
        optimizer: @dmd.STLSQ(0.15, 1.0e-5, 25),
      }
      let r_sc = @dmd.fit_sindy_control(duffing, dcfg)
      match (r_s, r_ms, r_fb, r_hk, r_dc, r_si, r_tlsq, r_sc) {
        (
          Ok(d_s),
          Ok(d_ms),
          Ok(d_fb),
          Ok(d_hk),
          Ok(d_dc),
          Ok(d_si),
          Ok(d_tlsq),
          Ok(d_sc),
        ) => {
          let acfg = @dmd.AuditConfig::default()
          let c_s = @dmd.audit_dmd(osc_s, d_s, acfg)
          let c_ms = @dmd.audit_dmd(osc_ms, d_ms, acfg)
          let c_fb = @dmd.audit_dmd(noisy, d_fb, acfg)
          let c_hk = @dmd.audit_dmd(wave, d_hk, acfg)
          let c_dc = @dmd.audit_dmdc(ctrl, d_dc, acfg)
          let c_si = @dmd.audit_sindy(lorenz, d_si, scfg, acfg)
          let c_tlsq = @dmd.audit_tlsq_dmd(noisy, d_tlsq, 4, acfg)
          let c_sc = @dmd.audit_sindy_control(duffing, d_sc, dcfg, acfg)
          let diff = @dmd.diff_dmd_results(d_s, d_ms, 1.0e-12)
          let fc_res = @dmd.forecast_dmd(d_s, 160)
          match fc_res {
            Ok(fc) => {
              let svg = @dmd.render_dmd_svg(osc_s, d_s, Some(fc))
              let html = @dmd.render_dmd_html(osc_s, d_s, Some(fc), c_s)
              let ok = c_s.certified &&
                c_ms.certified &&
                c_fb.certified &&
                c_hk.certified &&
                c_dc.certified &&
                c_si.certified &&
                c_tlsq.certified &&
                c_sc.certified &&
                diff.within_tolerance &&
                c_s.sha256_fingerprint == c_ms.sha256_fingerprint
              let buf = StringBuilder()
              buf.write_string("{\"ok\":")
              buf.write_string(if ok { "true" } else { "false" })
              buf.write_string(",\"dmd_certified\":")
              buf.write_string(if c_s.certified { "true" } else { "false" })
              buf.write_string(",\"fbdmd_certified\":")
              buf.write_string(if c_fb.certified { "true" } else { "false" })
              buf.write_string(",\"hankel_certified\":")
              buf.write_string(if c_hk.certified { "true" } else { "false" })
              buf.write_string(",\"dmdc_certified\":")
              buf.write_string(if c_dc.certified { "true" } else { "false" })
              buf.write_string(",\"sindy_certified\":")
              buf.write_string(if c_si.certified { "true" } else { "false" })
              buf.write_string(",\"tlsq_certified\":")
              buf.write_string(if c_tlsq.certified { "true" } else { "false" })
              buf.write_string(",\"sindyc_certified\":")
              buf.write_string(if c_sc.certified { "true" } else { "false" })
              buf.write_string(",\"sindyc_active_terms\":")
              buf.write_string(d_sc.nonzero_terms.to_string())
              buf.write_string(",\"utf16_unit_invariance\":")
              buf.write_string(if diff.within_tolerance { "true" } else { "false" })
              buf.write_string(",\"dmd_sha256\":\"")
              buf.write_string(c_s.sha256_fingerprint)
              buf.write_string("\",\"sindy_active_terms\":")
              buf.write_string(d_si.nonzero_terms.to_string())
              buf.write_string(",\"dmd_rrmse\":")
              buf.write_string(d_s.rrmse.to_string())
              buf.write_string(",\"hankel_rrmse\":")
              buf.write_string(d_hk.rrmse.to_string())
              buf.write_string(",\"dmdc_rollout_rrmse\":")
              buf.write_string(d_dc.rollout_rrmse.to_string())
              buf.write_string(",\"svg_bytes\":")
              buf.write_string(svg.length().to_string())
              buf.write_string(",\"html_bytes\":")
              buf.write_string(html.length().to_string())
              buf.write_string("}")
              println(buf.to_string())
            }
            Err(e) => println(@dmd.error_to_json(e))
          }
        }
        _ => println("{\"ok\":false,\"error\":\"fit failure\"}")
      }
    }
    _ => println("{\"ok\":false,\"error\":\"parse failure\"}")
  }
}

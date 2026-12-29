///|
fn main {
  match @dmd.parse_dmd_csv(@dmd.demo_coupled_oscillator_csv()) {
    Ok(ds) =>
      match
        @dmd.fit_dmd(ds, {
          svd_rank: @dmd.Fixed(4),
          exact_modes: true,
          stability_tol: 1.0e-3,
        }) {
        Ok(res) => {
          let cert = @dmd.audit_dmd(ds, res, @dmd.AuditConfig::default())
          match @dmd.forecast_dmd(res, 160) {
            Ok(fc) => println(@dmd.render_dmd_html(ds, res, Some(fc), cert))
            Err(e) => println(@dmd.error_to_json(e))
          }
        }
        Err(e) => println(@dmd.error_to_json(e))
      }
    Err(e) => println(@dmd.error_to_json(e))
  }
}

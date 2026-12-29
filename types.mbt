///|
/// Maximum raw input size accepted by fail-closed byte decoders (16 MiB).
pub const MAX_INPUT_BYTES : Int32 = 16777216

///|
/// Machine epsilon for IEEE-754 double precision.
pub const EPS_MACHINE : Double = 2.220446049250313e-16

///|
/// Structured error type returned across all parsing, linear algebra,
/// decomposition, sparse identification, and auditing routines.
#derive(Eq, Debug)
pub(all) enum DmdError {
  InvalidInput(String)
  ParseError(Int32, String)
  EncodingError(String)
  DimensionMismatch(String)
  SingularMatrix(String)
  RankDeficient(String)
  ConvergenceError(String)
  NumericalOverflow(String)
}

///|
pub fn DmdError::message(self : DmdError) -> String {
  match self {
    InvalidInput(msg) => "invalid input: " + msg
    ParseError(line, msg) => "line " + line.to_string() + ": " + msg
    EncodingError(msg) => "encoding error: " + msg
    DimensionMismatch(msg) => "dimension mismatch: " + msg
    SingularMatrix(msg) => "singular matrix: " + msg
    RankDeficient(msg) => "rank deficient: " + msg
    ConvergenceError(msg) => "convergence failure: " + msg
    NumericalOverflow(msg) => "numerical overflow: " + msg
  }
}

///|
pub fn DmdError::code(self : DmdError) -> String {
  match self {
    InvalidInput(_) => "INVALID_INPUT"
    ParseError(_, _) => "PARSE_ERROR"
    EncodingError(_) => "ENCODING_ERROR"
    DimensionMismatch(_) => "DIMENSION_MISMATCH"
    SingularMatrix(_) => "SINGULAR_MATRIX"
    RankDeficient(_) => "RANK_DEFICIENT"
    ConvergenceError(_) => "CONVERGENCE_ERROR"
    NumericalOverflow(_) => "NUMERICAL_OVERFLOW"
  }
}

///|
/// Double-precision complex number.
#derive(Eq, Debug)
pub(all) struct Complex {
  re : Double
  im : Double
}

///|
/// Row-major dense real matrix.
#derive(Debug)
pub(all) struct DenseMatrix {
  rows : Int32
  cols : Int32
  data : Array[Double]
}

///|
/// Row-major dense complex matrix.
#derive(Debug)
pub(all) struct ComplexMatrix {
  rows : Int32
  cols : Int32
  data : Array[Complex]
}

///|
/// Physical time unit for snapshot timestamps and sampling intervals.
#derive(Eq, Debug)
pub(all) enum TimeUnit {
  Nanoseconds
  Microseconds
  Milliseconds
  Seconds
  Minutes
  Hours
}

///|
pub fn TimeUnit::to_seconds(self : TimeUnit) -> Double {
  match self {
    Nanoseconds => 1.0e-9
    Microseconds => 1.0e-6
    Milliseconds => 1.0e-3
    Seconds => 1.0
    Minutes => 60.0
    Hours => 3600.0
  }
}

///|
pub fn TimeUnit::label(self : TimeUnit) -> String {
  match self {
    Nanoseconds => "ns"
    Microseconds => "us"
    Milliseconds => "ms"
    Seconds => "s"
    Minutes => "min"
    Hours => "h"
  }
}

///|
/// SVD rank truncation strategy (compatible with PyDMD conventions).
#derive(Eq, Debug)
pub(all) enum SvdRank {
  Full
  Fixed(Int32)
  Energy(Double)
  OptimalGavishDonoho
}

///|
/// Discrete-time stability classification of a Koopman eigenvalue.
#derive(Eq, Debug)
pub(all) enum StabilityClass {
  Stable
  Marginal
  Unstable
}

///|
pub fn StabilityClass::label(self : StabilityClass) -> String {
  match self {
    Stable => "stable"
    Marginal => "marginal"
    Unstable => "unstable"
  }
}

///|
/// Numerical differentiation scheme for SINDy trajectory derivatives.
#derive(Eq, Debug)
pub(all) enum DiffMethod {
  Central2
  Central4
  SavitzkyGolay(Int32, Int32)
}

///|
pub fn DiffMethod::label(self : DiffMethod) -> String {
  match self {
    Central2 => "central2"
    Central4 => "central4"
    SavitzkyGolay(w, p) =>
      "savitzky_golay(w=" + w.to_string() + ",p=" + p.to_string() + ")"
  }
}

///|
/// Sparse regression optimizer for SINDy.
#derive(Eq, Debug)
pub(all) enum SindyOptimizer {
  STLSQ(Double, Double, Int32)
  SR3(Double, Double, Bool, Int32)
}

///|
pub fn SindyOptimizer::label(self : SindyOptimizer) -> String {
  match self {
    STLSQ(_, _, _) => "stlsq"
    SR3(_, _, _, _) => "sr3"
  }
}

///|
/// Parsed dynamical-system snapshot / trajectory dataset in canonical SI seconds.
#derive(Debug)
pub(all) struct SnapshotDataset {
  name : String
  dt_raw : Double
  time_unit : TimeUnit
  dt_seconds : Double
  state_names : Array[String]
  control_names : Array[String]
  times_seconds : Array[Double]
  states : DenseMatrix
  controls : DenseMatrix?
}

///|
/// Configuration for Exact DMD and Forward-Backward DMD.
#derive(Eq, Debug)
pub(all) struct DmdConfig {
  svd_rank : SvdRank
  exact_modes : Bool
  stability_tol : Double
}

///|
pub fn DmdConfig::default() -> DmdConfig {
  { svd_rank: Full, exact_modes: true, stability_tol: 1.0e-3, }
}

///|
/// Configuration for Time-Delay Hankel DMD.
#derive(Eq, Debug)
pub(all) struct HankelConfig {
  delays : Int32
  svd_rank : SvdRank
  exact_modes : Bool
  use_fb : Bool
  stability_tol : Double
}

///|
pub fn HankelConfig::default(delays : Int32) -> HankelConfig {
  {
    delays,
    svd_rank: OptimalGavishDonoho,
    exact_modes: true,
    use_fb: false,
    stability_tol: 1.0e-3,
  }
}

///|
/// Configuration for DMD with Control (DMDc).
#derive(Debug)
pub(all) struct DmdcConfig {
  rank_input : SvdRank
  rank_output : SvdRank
  known_b : DenseMatrix?
  stability_tol : Double
}

///|
pub fn DmdcConfig::default() -> DmdcConfig {
  { rank_input: Full, rank_output: Full, known_b: None, stability_tol: 1.0e-3, }
}

///|
/// Configuration for Sparse Identification of Nonlinear Dynamics (SINDy).
#derive(Eq, Debug)
pub(all) struct SindyConfig {
  poly_degree : Int32
  include_bias : Bool
  fourier_n_freq : Int32
  diff_method : DiffMethod
  optimizer : SindyOptimizer
}

///|
pub fn SindyConfig::default() -> SindyConfig {
  {
    poly_degree: 2,
    include_bias: true,
    fourier_n_freq: 0,
    diff_method: Central4,
    optimizer: STLSQ(0.1, 1.0e-5, 25),
  }
}

///|
/// Economy Singular Value Decomposition result A = U * diag(S) * V^T.
#derive(Debug)
pub(all) struct SvdResult {
  u : DenseMatrix
  s : Array[Double]
  v : DenseMatrix
}

///|
/// Complex eigendecomposition result of a real non-symmetric matrix A * W = W * diag(values).
#derive(Debug)
pub(all) struct EigResult {
  values : Array[Complex]
  vectors : ComplexMatrix
  schur_t : DenseMatrix
  schur_z : DenseMatrix
}

///|
/// Single Koopman / DMD spatio-temporal mode.
#derive(Debug)
pub(all) struct DmdMode {
  index : Int32
  eigenvalue : Complex
  omega : Complex
  frequency_hz : Double
  growth_rate : Double
  damping_ratio : Double
  period_seconds : Double
  amplitude : Complex
  energy : Double
  stability : StabilityClass
  mode_vector : Array[Complex]
}

///|
/// Result of Exact DMD, Forward-Backward DMD, or Time-Delay Hankel DMD.
#derive(Debug)
pub(all) struct DmdResult {
  variant : String
  n_states : Int32
  n_snapshots : Int32
  rank : Int32
  dt_seconds : Double
  delay_embeddings : Int32
  singular_values : Array[Double]
  atilde : DenseMatrix
  modes : Array[DmdMode]
  reconstructed : DenseMatrix
  rrmse : Double
  max_abs_error : Double
}

///|
/// Result of DMD with Control (DMDc).
#derive(Debug)
pub(all) struct DmdcResult {
  n_states : Int32
  n_controls : Int32
  n_snapshots : Int32
  rank_input : Int32
  rank_output : Int32
  dt_seconds : Double
  known_b : Bool
  a_matrix : DenseMatrix
  b_matrix : DenseMatrix
  modes : Array[DmdMode]
  one_step_rrmse : Double
  rollout_states : DenseMatrix
  rollout_rrmse : Double
}

///|
/// Discovered sparse governing equation for one state variable.
#derive(Debug)
pub(all) struct SindyEquation {
  state_name : String
  terms : Array[(String, Double)]
  all_coefficients : Array[Double]
  derivative_rrmse : Double
  r_squared : Double
}

///|
/// Result of SINDy sparse system identification.
#derive(Debug)
pub(all) struct SindyResult {
  optimizer : String
  diff_method : String
  poly_degree : Int32
  include_bias : Bool
  fourier_n_freq : Int32
  feature_names : Array[String]
  coefficients : DenseMatrix
  equations : Array[SindyEquation]
  xdot_true : DenseMatrix
  xdot_pred : DenseMatrix
  derivative_rrmse : Double
  rollout_states : DenseMatrix
  rollout_rrmse : Double
  nonzero_terms : Int32
  total_terms : Int32
  sparsity_ratio : Double
}

///|
/// Tolerance configuration for independent post-hoc audit certificates.
#derive(Eq, Debug)
pub(all) struct AuditConfig {
  max_rrmse : Double
  max_eigen_residual : Double
  max_rollout_rrmse : Double
  consistency_tol : Double
}

///|
pub fn AuditConfig::default() -> AuditConfig {
  {
    max_rrmse: 0.15,
    max_eigen_residual: 1.0e-7,
    max_rollout_rrmse: 0.25,
    consistency_tol: 1.0e-8,
  }
}

///|
/// Individual verification check inside an AuditCertificate.
#derive(Eq, Debug)
pub(all) struct AuditCheck {
  name : String
  passed : Bool
  measured : Double
  threshold : Double
  detail : String
}

///|
/// Post-hoc independent verification certificate with SHA-256 fingerprint.
#derive(Eq, Debug)
pub(all) struct AuditCertificate {
  certified : Bool
  algorithm : String
  checks : Array[AuditCheck]
  max_eigen_residual : Double
  reconstruction_rrmse : Double
  summary : String
  sha256_fingerprint : String
}

///|
/// Comparison summary between two DMD results (for CLI `diff` gate).
#derive(Eq, Debug)
pub(all) struct DmdDiffReport {
  within_tolerance : Bool
  tolerance : Double
  rank_a : Int32
  rank_b : Int32
  max_eigenvalue_diff : Double
  max_frequency_hz_diff : Double
  max_growth_rate_diff : Double
  max_rrmse_diff : Double
  detail : String
}

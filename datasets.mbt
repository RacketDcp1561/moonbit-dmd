///|
fn format_num(v : Double) -> String {
  if v.abs() < 1.0e-15 {
    "0.0"
  } else {
    v.to_string()
  }
}

///|
/// Generate canonical 4-state, 2-mode damped coupled harmonic oscillator CSV in seconds.
/// Exact physical modes: f1 = 0.8 Hz (growth = -0.15 /s), f2 = 2.1 Hz (growth = -0.30 /s).
pub fn demo_coupled_oscillator_csv() -> String {
  build_coupled_oscillator_csv(false)
}

///|
/// Exact physical twin of `demo_coupled_oscillator_csv()` expressed in milliseconds (`# TIME_UNIT: ms`).
/// Must produce identical continuous-time frequencies (Hz) and growth rates (1/s) to machine precision.
pub fn demo_coupled_oscillator_ms_csv() -> String {
  build_coupled_oscillator_csv(true)
}

///|
fn build_coupled_oscillator_csv(in_ms : Bool) -> String {
  let buf = StringBuilder()
  if in_ms {
    buf.write_string("# NAME: coupled_oscillator_ms\n")
    buf.write_string("# DT: 20.0\n")
    buf.write_string("# TIME_UNIT: ms\n")
    buf.write_string(
      "# DESCRIPTION: Two-mode damped coupled oscillator in milliseconds (SI invariance twin)\n",
    )
  } else {
    buf.write_string("# NAME: coupled_oscillator_s\n")
    buf.write_string("# DT: 0.02\n")
    buf.write_string("# TIME_UNIT: s\n")
    buf.write_string(
      "# DESCRIPTION: Two-mode damped coupled oscillator in seconds\n",
    )
  }
  buf.write_string("t,x0,x1,x2,x3\n")
  let dt = 0.02
  let w1 = 2.0 * @math.PI * 0.8
  let g1 = -0.15
  let w2 = 2.0 * @math.PI * 2.1
  let g2 = -0.30
  let n_samples = 120
  for k = 0; k < n_samples; k = k + 1 {
    let t = k.to_double() * dt
    let e1 = @math.exp(g1 * t)
    let e2 = @math.exp(g2 * t)
    let c1 = e1 * @math.cos(w1 * t)
    let s1 = e1 * @math.sin(w1 * t)
    let c2 = e2 * @math.cos(w2 * t)
    let s2 = e2 * @math.sin(w2 * t)
    let x0 = 1.4 * c1 + 0.6 * c2
    let x1 = 0.8 * c1 + 1.1 * s1 - 0.5 * c2 + 0.4 * s2
    let x2 = -0.7 * c1 + 0.9 * s1 + 0.9 * c2 + 0.3 * s2
    let x3 = 0.5 * s1 - 1.0 * s2 + 0.3 * c2
    let t_out = if in_ms { t * 1000.0 } else { t }
    buf.write_string(format_num(t_out))
    buf.write_string(",")
    buf.write_string(format_num(x0))
    buf.write_string(",")
    buf.write_string(format_num(x1))
    buf.write_string(",")
    buf.write_string(format_num(x2))
    buf.write_string(",")
    buf.write_string(format_num(x3))
    buf.write_string("\n")
  }
  buf.to_string()
}

///|
/// Generate a 4-state marginally stable oscillatory system with deterministic
/// additive sensor noise to demonstrate Forward-Backward DMD bias correction.
pub fn demo_noisy_oscillator_csv() -> String {
  let buf = StringBuilder()
  buf.write_string("# NAME: noisy_oscillator\n")
  buf.write_string("# DT: 0.02\n")
  buf.write_string("# TIME_UNIT: s\n")
  buf.write_string(
    "# DESCRIPTION: Two-frequency undamped oscillator with deterministic additive sensor noise\n",
  )
  buf.write_string("t,s0,s1,s2,s3\n")
  let dt = 0.02
  let w1 = 2.0 * @math.PI * 1.25
  let w2 = 2.0 * @math.PI * 2.75
  let mut state : UInt64 = 0x123456789ABCDEF1UL
  let next_noise = fn() -> Double {
    // Deterministic Box-Muller-like sum of 6 uniforms in [-1, 1] scaled to sigma ~ 0.045
    let mut acc = 0.0
    for _j = 0; _j < 6; _j = _j + 1 {
      state = state * 6364136223846793005UL + 1442695040888963407UL
      let u = (state >> 33).to_double() / 1073741824.0 - 1.0
      acc = acc + u
    }
    acc * 0.025
  }
  let n_samples = 160
  for k = 0; k < n_samples; k = k + 1 {
    let t = k.to_double() * dt
    let c1 = @math.cos(w1 * t)
    let s1 = @math.sin(w1 * t)
    let c2 = @math.cos(w2 * t)
    let s2 = @math.sin(w2 * t)
    let y0 = 1.4 * c1 + 0.8 * c2 + next_noise()
    let y1 = 1.4 * s1 + 0.8 * s2 + next_noise()
    let y2 = -0.8 * c1 + 1.4 * c2 + next_noise()
    let y3 = -0.8 * s1 + 1.4 * s2 + next_noise()
    buf.write_string(format_num(t))
    buf.write_string(",")
    buf.write_string(format_num(y0))
    buf.write_string(",")
    buf.write_string(format_num(y1))
    buf.write_string(",")
    buf.write_string(format_num(y2))
    buf.write_string(",")
    buf.write_string(format_num(y3))
    buf.write_string("\n")
  }
  buf.to_string()
}

///|
/// Generate a 1D scalar standing wave with two distinct oscillatory frequencies
/// (0.5 Hz undamped + 1.6 Hz lightly damped) where rank-1 snapshot DMD fails
/// and Time-Delay Hankel-DMD succeeds to near machine precision.
pub fn demo_standing_wave_csv() -> String {
  let buf = StringBuilder()
  buf.write_string("# NAME: standing_wave_1d\n")
  buf.write_string("# DT: 0.02\n")
  buf.write_string("# TIME_UNIT: s\n")
  buf.write_string(
    "# DESCRIPTION: Scalar two-frequency standing wave for Time-Delay Hankel-DMD\n",
  )
  buf.write_string("t,y\n")
  let dt = 0.02
  let w1 = 2.0 * @math.PI * 0.5
  let w2 = 2.0 * @math.PI * 1.6
  let n_samples = 150
  for k = 0; k < n_samples; k = k + 1 {
    let t = k.to_double() * dt
    let y = 1.2 * @math.cos(w1 * t) +
      0.7 * @math.exp(-0.12 * t) * @math.cos(w2 * t + 0.4)
    buf.write_string(format_num(t))
    buf.write_string(",")
    buf.write_string(format_num(y))
    buf.write_string("\n")
  }
  buf.to_string()
}

///|
/// Generate a 3-state, 2-control discrete linear dynamical system x_{k+1} = A x_k + B u_k
/// for DMD with Control (DMDc) system identification.
pub fn demo_forced_actuator_csv() -> String {
  let buf = StringBuilder()
  buf.write_string("# NAME: forced_actuator_dmdc\n")
  buf.write_string("# DT: 0.05\n")
  buf.write_string("# TIME_UNIT: s\n")
  buf.write_string("# CONTROLS: u0,u1\n")
  buf.write_string(
    "# DESCRIPTION: 3-state 2-actuator discrete linear system for DMDc identification\n",
  )
  buf.write_string("t,x0,x1,x2,u0,u1\n")
  // Exact A and B matrices:
  // A = [[0.90, 0.22, 0.00], [-0.22, 0.90, 0.08], [0.00, -0.05, 0.85]]
  // B = [[0.15, 0.00], [0.05, 0.12], [0.00, 0.18]]
  let dt = 0.05
  let mut x0 = 1.0
  let mut x1 = -0.5
  let mut x2 = 0.4
  let n_samples = 120
  for k = 0; k < n_samples; k = k + 1 {
    let t = k.to_double() * dt
    let u0 = @math.sin(1.7 * t) + 0.4 * @math.cos(4.1 * t)
    let u1 = @math.cos(2.3 * t) + (if k % 20 < 10 { 0.5 } else { -0.5 })
    buf.write_string(format_num(t))
    buf.write_string(",")
    buf.write_string(format_num(x0))
    buf.write_string(",")
    buf.write_string(format_num(x1))
    buf.write_string(",")
    buf.write_string(format_num(x2))
    buf.write_string(",")
    buf.write_string(format_num(u0))
    buf.write_string(",")
    buf.write_string(format_num(u1))
    buf.write_string("\n")
    let nx0 = 0.90 * x0 + 0.22 * x1 + 0.15 * u0
    let nx1 = -0.22 * x0 + 0.90 * x1 + 0.08 * x2 + 0.05 * u0 + 0.12 * u1
    let nx2 = -0.05 * x1 + 0.85 * x2 + 0.18 * u1
    x0 = nx0
    x1 = nx1
    x2 = nx2
  }
  buf.to_string()
}

///|
/// Generate RK4-integrated Lorenz chaotic attractor trajectory (sigma=10, rho=28, beta=8/3)
/// for SINDy nonlinear governing-equation discovery.
pub fn demo_lorenz_csv() -> String {
  let buf = StringBuilder()
  buf.write_string("# NAME: lorenz_attractor\n")
  buf.write_string("# DT: 0.01\n")
  buf.write_string("# TIME_UNIT: s\n")
  buf.write_string(
    "# DESCRIPTION: Lorenz-63 chaotic attractor (sigma=10, rho=28, beta=8/3) via fine RK4\n",
  )
  buf.write_string("t,x,y,z\n")
  let sigma = 10.0
  let rho = 28.0
  let beta = 8.0 / 3.0
  let rhs = fn(s : Array[Double]) -> Array[Double] {
    [
      sigma * (s[1] - s[0]),
      s[0] * (rho - s[2]) - s[1],
      s[0] * s[1] - beta * s[2],
    ]
  }
  let dt = 0.01
  let substeps = 10
  let h = dt / substeps.to_double()
  let mut st : Array[Double] = [-8.0, 8.0, 27.0]
  let n_samples = 220
  for k = 0; k < n_samples; k = k + 1 {
    let t = k.to_double() * dt
    buf.write_string(format_num(t))
    buf.write_string(",")
    buf.write_string(format_num(st[0]))
    buf.write_string(",")
    buf.write_string(format_num(st[1]))
    buf.write_string(",")
    buf.write_string(format_num(st[2]))
    buf.write_string("\n")
    for _sub = 0; _sub < substeps; _sub = _sub + 1 {
      let k1 = rhs(st)
      let s2 = [
        st[0] + 0.5 * h * k1[0],
        st[1] + 0.5 * h * k1[1],
        st[2] + 0.5 * h * k1[2],
      ]
      let k2 = rhs(s2)
      let s3 = [
        st[0] + 0.5 * h * k2[0],
        st[1] + 0.5 * h * k2[1],
        st[2] + 0.5 * h * k2[2],
      ]
      let k3 = rhs(s3)
      let s4 = [st[0] + h * k3[0], st[1] + h * k3[1], st[2] + h * k3[2]]
      let k4 = rhs(s4)
      st = [
        st[0] + h / 6.0 * (k1[0] + 2.0 * k2[0] + 2.0 * k3[0] + k4[0]),
        st[1] + h / 6.0 * (k1[1] + 2.0 * k2[1] + 2.0 * k3[1] + k4[1]),
        st[2] + h / 6.0 * (k1[2] + 2.0 * k2[2] + 2.0 * k3[2] + k4[2]),
      ]
    }
  }
  buf.to_string()
}

///|
/// Generate RK4-integrated Lotka-Volterra predator-prey trajectory
/// (du/dt = 1.5*u - 1.0*u*v, dv/dt = 0.75*u*v - 1.5*v) for SINDy identification.
pub fn demo_lotka_volterra_csv() -> String {
  let buf = StringBuilder()
  buf.write_string("# NAME: lotka_volterra\n")
  buf.write_string("# DT: 0.02\n")
  buf.write_string("# TIME_UNIT: s\n")
  buf.write_string(
    "# DESCRIPTION: Lotka-Volterra predator-prey nonlinear ODE trajectory via fine RK4\n",
  )
  buf.write_string("t,prey,predator\n")
  let rhs = fn(s : Array[Double]) -> Array[Double] {
    [1.5 * s[0] - 1.0 * s[0] * s[1], 0.75 * s[0] * s[1] - 1.5 * s[1]]
  }
  let dt = 0.02
  let substeps = 10
  let h = dt / substeps.to_double()
  let mut st : Array[Double] = [1.8, 1.0]
  let n_samples = 240
  for k = 0; k < n_samples; k = k + 1 {
    let t = k.to_double() * dt
    buf.write_string(format_num(t))
    buf.write_string(",")
    buf.write_string(format_num(st[0]))
    buf.write_string(",")
    buf.write_string(format_num(st[1]))
    buf.write_string("\n")
    for _sub = 0; _sub < substeps; _sub = _sub + 1 {
      let k1 = rhs(st)
      let s2 = [st[0] + 0.5 * h * k1[0], st[1] + 0.5 * h * k1[1]]
      let k2 = rhs(s2)
      let s3 = [st[0] + 0.5 * h * k2[0], st[1] + 0.5 * h * k2[1]]
      let k3 = rhs(s3)
      let s4 = [st[0] + h * k3[0], st[1] + h * k3[1]]
      let k4 = rhs(s4)
      st = [
        st[0] + h / 6.0 * (k1[0] + 2.0 * k2[0] + 2.0 * k3[0] + k4[0]),
        st[1] + h / 6.0 * (k1[1] + 2.0 * k2[1] + 2.0 * k3[1] + k4[1]),
      ]
    }
  }
  buf.to_string()
}

///|
/// Authentic historical Hudson's Bay Company Snowshoe Hare & Canadian Lynx fur-trapping
/// time series (1900-1920, in thousands of pelts; Elton & Nicholson 1942 / Odum 1953).
/// Public-domain empirical ecological dataset used in Brunton & Kutz and PySINDy tutorials.
/// Time column `t` encodes elapsed years (0..20 corresponding to 1900..1920; dt = 1.0 year).
pub fn demo_lynx_hare_1900_1920_csv() -> String {
  let rows : Array[(Double, Double, Double)] = [
    (0.0, 30.0, 4.0),
    (1.0, 47.2, 6.1),
    (2.0, 70.2, 9.8),
    (3.0, 77.4, 35.2),
    (4.0, 36.3, 59.4),
    (5.0, 20.6, 41.7),
    (6.0, 18.1, 19.0),
    (7.0, 21.4, 13.0),
    (8.0, 22.0, 8.3),
    (9.0, 25.4, 9.1),
    (10.0, 27.1, 7.4),
    (11.0, 40.3, 8.0),
    (12.0, 57.0, 12.3),
    (13.0, 76.6, 19.5),
    (14.0, 52.3, 45.7),
    (15.0, 19.5, 51.1),
    (16.0, 11.2, 29.7),
    (17.0, 7.6, 15.8),
    (18.0, 14.6, 9.7),
    (19.0, 16.2, 10.1),
    (20.0, 24.7, 8.6),
  ]
  let buf = StringBuilder()
  buf.write_string("# NAME: lynx_hare_1900_1920\n")
  buf.write_string("# DT: 1.0\n")
  buf.write_string("# TIME_UNIT: s\n")
  buf.write_string(
    "# DESCRIPTION: Hudson's Bay Company empirical Hare-Lynx pelts (1900-1920, thousands; 1 unit = 1 year; Public Domain)\n",
  )
  buf.write_string("t,hare,lynx\n")
  for i = 0; i < rows.length(); i = i + 1 {
    let (t, h, l) = rows[i]
    buf.write_string(format_num(t))
    buf.write_string(",")
    buf.write_string(format_num(h))
    buf.write_string(",")
    buf.write_string(format_num(l))
    buf.write_string("\n")
  }
  buf.to_string()
}

///|
/// Generate RK4-integrated forced Duffing nonlinear oscillator trajectory with actuation u(t)
/// (dx/dt = v, dv/dt = x - 0.3*v - x^3 + 0.8*u) for SINDy with Control (SINDYc).
pub fn demo_duffing_sindyc_csv() -> String {
  let buf = StringBuilder()
  buf.write_string("# NAME: duffing_sindyc\n")
  buf.write_string("# DT: 0.02\n")
  buf.write_string("# TIME_UNIT: s\n")
  buf.write_string("# CONTROLS: u\n")
  buf.write_string(
    "# DESCRIPTION: Forced nonlinear Duffing oscillator (dx/dt=v, dv/dt=x-0.3*v-x^3+0.8*u) for SINDYc\n",
  )
  buf.write_string("t,x,v,u\n")
  let ctrl_fn = fn(t : Double) -> Double {
    1.5 * @math.sin(1.3 * t) + 0.8 * @math.cos(2.9 * t)
  }
  let rhs = fn(x : Double, v : Double, t : Double) -> (Double, Double) {
    let u = ctrl_fn(t)
    (v, x - 0.3 * v - x * x * x + 0.8 * u)
  }
  let dt = 0.02
  let substeps = 10
  let h = dt / substeps.to_double()
  let mut x = 0.5
  let mut v = 0.2
  let n_samples = 360
  for k = 0; k < n_samples; k = k + 1 {
    let t = k.to_double() * dt
    let u = ctrl_fn(t)
    buf.write_string(format_num(t))
    buf.write_string(",")
    buf.write_string(format_num(x))
    buf.write_string(",")
    buf.write_string(format_num(v))
    buf.write_string(",")
    buf.write_string(format_num(u))
    buf.write_string("\n")
    for sub = 0; sub < substeps; sub = sub + 1 {
      let ts = t + sub.to_double() * h
      let (k1x, k1v) = rhs(x, v, ts)
      let (k2x, k2v) = rhs(x + 0.5 * h * k1x, v + 0.5 * h * k1v, ts + 0.5 * h)
      let (k3x, k3v) = rhs(x + 0.5 * h * k2x, v + 0.5 * h * k2v, ts + 0.5 * h)
      let (k4x, k4v) = rhs(x + h * k3x, v + h * k3v, ts + h)
      x = x + h / 6.0 * (k1x + 2.0 * k2x + 2.0 * k3x + k4x)
      v = v + h / 6.0 * (k1v + 2.0 * k2v + 2.0 * k3v + k4v)
    }
  }
  buf.to_string()
}

///|
/// Generate RK4-integrated Noack et al. (2003) / Brunton et al. (2016) PNAS 3-mode
/// fluid cylinder-wake vortex-shedding mean-field oscillator:
///   dx/dt = 0.25*x - 1.0*y - 0.25*x*z
///   dy/dt = 1.0*x + 0.25*y - 0.25*y*z
///   dz/dt = -1.0*z + 1.0*x^2 + 1.0*y^2
pub fn demo_cylinder_wake_csv() -> String {
  let buf = StringBuilder()
  buf.write_string("# NAME: cylinder_wake_meanfield\n")
  buf.write_string("# DT: 0.02\n")
  buf.write_string("# TIME_UNIT: s\n")
  buf.write_string(
    "# DESCRIPTION: Noack (2003) / Brunton (2016) 3-mode cylinder wake mean-field vortex shedding ODE\n",
  )
  buf.write_string("t,x,y,z\n")
  let mu = 0.25
  let omega = 1.0
  let a_coef = -0.25
  let lam = 1.0
  let rhs = fn(s : Array[Double]) -> Array[Double] {
    [
      mu * s[0] - omega * s[1] + a_coef * s[0] * s[2],
      omega * s[0] + mu * s[1] + a_coef * s[1] * s[2],
      -lam * (s[2] - s[0] * s[0] - s[1] * s[1]),
    ]
  }
  let dt = 0.02
  let substeps = 10
  let h = dt / substeps.to_double()
  let mut st : Array[Double] = [0.2, 0.0, 1.4]
  let n_samples = 360
  for k = 0; k < n_samples; k = k + 1 {
    let t = k.to_double() * dt
    buf.write_string(format_num(t))
    buf.write_string(",")
    buf.write_string(format_num(st[0]))
    buf.write_string(",")
    buf.write_string(format_num(st[1]))
    buf.write_string(",")
    buf.write_string(format_num(st[2]))
    buf.write_string("\n")
    for _sub = 0; _sub < substeps; _sub = _sub + 1 {
      let k1 = rhs(st)
      let s2 = [
        st[0] + 0.5 * h * k1[0],
        st[1] + 0.5 * h * k1[1],
        st[2] + 0.5 * h * k1[2],
      ]
      let k2 = rhs(s2)
      let s3 = [
        st[0] + 0.5 * h * k2[0],
        st[1] + 0.5 * h * k2[1],
        st[2] + 0.5 * h * k2[2],
      ]
      let k3 = rhs(s3)
      let s4 = [st[0] + h * k3[0], st[1] + h * k3[1], st[2] + h * k3[2]]
      let k4 = rhs(s4)
      st = [
        st[0] + h / 6.0 * (k1[0] + 2.0 * k2[0] + 2.0 * k3[0] + k4[0]),
        st[1] + h / 6.0 * (k1[1] + 2.0 * k2[1] + 2.0 * k3[1] + k4[1]),
        st[2] + h / 6.0 * (k1[2] + 2.0 * k2[2] + 2.0 * k3[2] + k4[2]),
      ]
    }
  }
  buf.to_string()
}

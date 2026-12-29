///|
/// Strictly decode raw bytes into a normalized LF String.
/// Supports UTF-8 (with optional BOM), UTF-16 LE BOM (FF FE), and UTF-16 BE BOM (FE FF).
/// Fails closed on empty/oversized streams (>16 MiB), invalid/overlong UTF-8,
/// truncated multibyte sequences, lone UTF-16 surrogates, odd-length UTF-16, or NUL bytes.
pub fn decode_text_bytes(raw : Bytes) -> Result[String, DmdError] {
  let n = raw.length()
  if n == 0 {
    return Err(EncodingError("empty input byte stream"))
  }
  if n > MAX_INPUT_BYTES {
    return Err(
      InvalidInput(
        "input byte length " +
        n.to_string() +
        " exceeds 16 MiB limit (" +
        MAX_INPUT_BYTES.to_string() +
        ")",
      ),
    )
  }
  // Check UTF-16 LE BOM (FF FE)
  if n >= 2 && raw[0] == b'\xFF' && raw[1] == b'\xFE' {
    return decode_utf16_strict(raw, 2, true)
  }
  // Check UTF-16 BE BOM (FE FF)
  if n >= 2 && raw[0] == b'\xFE' && raw[1] == b'\xFF' {
    return decode_utf16_strict(raw, 2, false)
  }
  // Check UTF-8 BOM (EF BB BF)
  let start = if n >= 3 &&
    raw[0] == b'\xEF' &&
    raw[1] == b'\xBB' &&
    raw[2] == b'\xBF' {
    3
  } else {
    0
  }
  decode_utf8_strict(raw, start)
}

///|
fn decode_utf16_strict(
  raw : Bytes,
  start : Int32,
  little_endian : Bool,
) -> Result[String, DmdError] {
  let rem = raw.length() - start
  if rem % 2 != 0 {
    return Err(EncodingError("truncated odd-length UTF-16 byte stream"))
  }
  let buf = StringBuilder()
  let mut i = start
  let n = raw.length()
  let mut prev_cr = false
  while i < n {
    let b0 = raw[i].to_int()
    let b1 = raw[i + 1].to_int()
    let unit = if little_endian { b0 | (b1 << 8) } else { (b0 << 8) | b1 }
    i = i + 2
    if unit == 0 {
      return Err(EncodingError("embedded NUL code unit in UTF-16 input"))
    }
    let cp = if unit >= 0xD800 && unit <= 0xDBFF {
      // High surrogate must be followed by low surrogate
      if i >= n {
        return Err(
          EncodingError("truncated lone high surrogate in UTF-16 input"),
        )
      }
      let lb0 = raw[i].to_int()
      let lb1 = raw[i + 1].to_int()
      let low = if little_endian { lb0 | (lb1 << 8) } else { (lb0 << 8) | lb1 }
      i = i + 2
      if low < 0xDC00 || low > 0xDFFF {
        return Err(
          EncodingError("invalid low surrogate following high surrogate"),
        )
      }
      0x10000 + ((unit - 0xD800) << 10) + (low - 0xDC00)
    } else if unit >= 0xDC00 && unit <= 0xDFFF {
      return Err(EncodingError("unexpected lone low surrogate in UTF-16 input"))
    } else {
      unit
    }
    if cp == 13 {
      buf.write_char('\n')
      prev_cr = true
    } else if cp == 10 {
      if !prev_cr {
        buf.write_char('\n')
      }
      prev_cr = false
    } else {
      match cp.to_char() {
        Some(ch) => buf.write_char(ch)
        None =>
          return Err(EncodingError("invalid Unicode scalar value in UTF-16"))
      }
      prev_cr = false
    }
  }
  Ok(buf.to_string())
}

///|
fn decode_utf8_strict(raw : Bytes, start : Int32) -> Result[String, DmdError] {
  let buf = StringBuilder()
  let n = raw.length()
  let mut i = start
  let mut prev_cr = false
  while i < n {
    let b0 = raw[i].to_int()
    if b0 == 0 {
      return Err(EncodingError("embedded NUL byte at offset " + i.to_string()))
    }
    let cp = if b0 <= 0x7F {
      i = i + 1
      b0
    } else if b0 >= 0xC2 && b0 <= 0xDF {
      if i + 1 >= n {
        return Err(EncodingError("truncated 2-byte UTF-8 sequence"))
      }
      let b1 = raw[i + 1].to_int()
      if (b1 & 0xC0) != 0x80 {
        return Err(EncodingError("invalid 2-byte UTF-8 continuation byte"))
      }
      i = i + 2
      ((b0 & 0x1F) << 6) | (b1 & 0x3F)
    } else if b0 >= 0xE0 && b0 <= 0xEF {
      if i + 2 >= n {
        return Err(EncodingError("truncated 3-byte UTF-8 sequence"))
      }
      let b1 = raw[i + 1].to_int()
      let b2 = raw[i + 2].to_int()
      if (b1 & 0xC0) != 0x80 || (b2 & 0xC0) != 0x80 {
        return Err(EncodingError("invalid 3-byte UTF-8 continuation byte"))
      }
      if b0 == 0xE0 && b1 < 0xA0 {
        return Err(EncodingError("overlong 3-byte UTF-8 encoding"))
      }
      if b0 == 0xED && b1 > 0x9F {
        return Err(EncodingError("UTF-16 surrogate encoded in UTF-8"))
      }
      i = i + 3
      ((b0 & 0x0F) << 12) | ((b1 & 0x3F) << 6) | (b2 & 0x3F)
    } else if b0 >= 0xF0 && b0 <= 0xF4 {
      if i + 3 >= n {
        return Err(EncodingError("truncated 4-byte UTF-8 sequence"))
      }
      let b1 = raw[i + 1].to_int()
      let b2 = raw[i + 2].to_int()
      let b3 = raw[i + 3].to_int()
      if (b1 & 0xC0) != 0x80 || (b2 & 0xC0) != 0x80 || (b3 & 0xC0) != 0x80 {
        return Err(EncodingError("invalid 4-byte UTF-8 continuation byte"))
      }
      if b0 == 0xF0 && b1 < 0x90 {
        return Err(EncodingError("overlong 4-byte UTF-8 encoding"))
      }
      if b0 == 0xF4 && b1 > 0x8F {
        return Err(EncodingError("UTF-8 code point above U+10FFFF"))
      }
      i = i + 4
      ((b0 & 0x07) << 18) |
      ((b1 & 0x3F) << 12) |
      ((b2 & 0x3F) << 6) |
      (b3 & 0x3F)
    } else {
      return Err(
        EncodingError("invalid UTF-8 lead byte at offset " + i.to_string()),
      )
    }
    if cp == 13 {
      buf.write_char('\n')
      prev_cr = true
    } else if cp == 10 {
      if !prev_cr {
        buf.write_char('\n')
      }
      prev_cr = false
    } else {
      match cp.to_char() {
        Some(ch) => buf.write_char(ch)
        None =>
          return Err(EncodingError("invalid Unicode scalar value in UTF-8"))
      }
      prev_cr = false
    }
  }
  Ok(buf.to_string())
}

///|
fn trim_ascii(s : String) -> String {
  let chars : Array[Char] = []
  for ch in s {
    chars.push(ch)
  }
  let mut start = 0
  let mut end = chars.length()
  while start < end &&
        (
          chars[start] == ' ' ||
          chars[start] == '\t' ||
          chars[start] == '\r' ||
          chars[start] == '\n'
        ) {
    start = start + 1
  }
  while end > start &&
        (
          chars[end - 1] == ' ' ||
          chars[end - 1] == '\t' ||
          chars[end - 1] == '\r' ||
          chars[end - 1] == '\n'
        ) {
    end = end - 1
  }
  let buf = StringBuilder()
  for i = start; i < end; i = i + 1 {
    buf.write_char(chars[i])
  }
  buf.to_string()
}

///|
fn to_ascii_upper(s : String) -> String {
  let buf = StringBuilder()
  for ch in s {
    buf.write_char(ch.to_ascii_uppercase())
  }
  buf.to_string()
}

///|
fn split_char(s : String, sep : Char) -> Array[String] {
  let out : Array[String] = []
  let mut buf = StringBuilder()
  for ch in s {
    if ch == sep {
      out.push(buf.to_string())
      buf = StringBuilder()
    } else {
      buf.write_char(ch)
    }
  }
  out.push(buf.to_string())
  out
}

///|
fn is_directive_key(key : String) -> Bool {
  if key.is_empty() {
    return false
  }
  for ch in key {
    let ok = ch.is_ascii_alphabetic() ||
      ch.is_ascii_digit() ||
      ch == '_' ||
      ch == '-'
    if !ok {
      return false
    }
  }
  true
}

///|
/// Parse a strict finite floating-point scalar (supporting standard & Fortran D-exponents).
fn parse_strict_double(raw : String, line : Int32) -> Result[Double, DmdError] {
  let t = trim_ascii(raw)
  if t.is_empty() {
    return Err(ParseError(line, "empty numeric field"))
  }
  // Reject NaN/Inf tokens explicitly and normalize Fortran D/d exponent to e
  let lower_buf = StringBuilder()
  let norm_buf = StringBuilder()
  for ch in t {
    lower_buf.write_char(ch.to_ascii_lowercase())
    if ch == 'D' || ch == 'd' {
      norm_buf.write_char('e')
    } else {
      norm_buf.write_char(ch)
    }
  }
  let lower = lower_buf.to_string()
  if lower == "nan" ||
    lower == "+nan" ||
    lower == "-nan" ||
    lower == "inf" ||
    lower == "+inf" ||
    lower == "-inf" ||
    lower == "infinity" ||
    lower == "+infinity" ||
    lower == "-infinity" {
    return Err(ParseError(line, "non-finite numeric token '" + t + "'"))
  }
  let norm = norm_buf.to_string()
  let parsed : Result[Double, DmdError] = Ok(@string.parse_double(norm)) catch {
    _err => Err(ParseError(line, "invalid float literal '" + t + "'"))
  }
  match parsed {
    Ok(v) =>
      if v.is_finite() {
        Ok(v)
      } else {
        Err(ParseError(line, "numeric literal overflowed to non-finite value"))
      }
    Err(e) => Err(e)
  }
}

///|
fn parse_time_unit(raw : String, line : Int32) -> Result[TimeUnit, DmdError] {
  let u = to_ascii_upper(trim_ascii(raw))
  if u == "NS" || u == "NSEC" || u == "NANOSECOND" || u == "NANOSECONDS" {
    Ok(Nanoseconds)
  } else if u == "US" ||
    u == "USEC" ||
    u == "MICROSECOND" ||
    u == "MICROSECONDS" {
    Ok(Microseconds)
  } else if u == "MS" ||
    u == "MSEC" ||
    u == "MILLISECOND" ||
    u == "MILLISECONDS" {
    Ok(Milliseconds)
  } else if u == "S" || u == "SEC" || u == "SECOND" || u == "SECONDS" {
    Ok(Seconds)
  } else if u == "MIN" || u == "MINUTE" || u == "MINUTES" {
    Ok(Minutes)
  } else if u == "H" || u == "HR" || u == "HRS" || u == "HOUR" || u == "HOURS" {
    Ok(Hours)
  } else {
    Err(
      ParseError(
        line,
        "unsupported TIME_UNIT '" +
        trim_ascii(raw) +
        "' (expected ns, us, ms, s, min, or h)",
      ),
    )
  }
}

///|
/// Parse dynamical-system snapshot/trajectory CSV text with strict metadata directives
/// (`# NAME:`, `# DT:`, `# TIME_UNIT:`, `# CONTROLS:`, `# DESCRIPTION:`) and fail-closed
/// validation of unrecognized semantic directives, column counts, finite floats, and uniform dt.
pub fn parse_dmd_csv(raw_text : String) -> Result[SnapshotDataset, DmdError] {
  // Normalize CRLF/CR and strip leading U+FEFF if present
  let clean_buf = StringBuilder()
  let mut first = true
  let mut prev_cr = false
  for ch in raw_text {
    if first && ch.to_int() == 0xFEFF {
      first = false
      continue
    }
    first = false
    if ch == '\u0000' {
      return Err(EncodingError("embedded NUL character in CSV text"))
    }
    if ch == '\r' {
      clean_buf.write_char('\n')
      prev_cr = true
    } else if ch == '\n' {
      if !prev_cr {
        clean_buf.write_char('\n')
      }
      prev_cr = false
    } else {
      clean_buf.write_char(ch)
      prev_cr = false
    }
  }
  let lines = split_char(clean_buf.to_string(), '\n')
  let mut name = "untitled"
  let mut name_seen = false
  let mut dt_header : Double? = None
  let mut time_unit = Seconds
  let mut time_unit_seen = false
  let mut declared_controls : Array[String] = []
  let mut controls_seen = false
  let mut header_cols : Array[String]? = None
  let mut has_time_col = false
  let rows_data : Array[Array[Double]] = []
  for idx = 0; idx < lines.length(); idx = idx + 1 {
    let line_no = idx + 1
    let trimmed = trim_ascii(lines[idx])
    if trimmed.is_empty() {
      continue
    }
    if trimmed.has_prefix("#") {
      // Check for metadata directive `# KEY: value`
      let rest_chars : Array[Char] = []
      let mut skip_hash = true
      for ch in trimmed {
        if skip_hash {
          skip_hash = false
        } else {
          rest_chars.push(ch)
        }
      }
      let rest_buf = StringBuilder()
      for k = 0; k < rest_chars.length(); k = k + 1 {
        rest_buf.write_char(rest_chars[k])
      }
      let rest = trim_ascii(rest_buf.to_string())
      match rest.find(":") {
        Some(colon_pos) => {
          let key_raw = match rest.get_view(start=0, end=colon_pos) {
            Some(v) => trim_ascii(v.to_owned())
            None => ""
          }
          let val_raw = match rest.get_view(start=colon_pos + 1) {
            Some(v) => trim_ascii(v.to_owned())
            None => ""
          }
          if is_directive_key(key_raw) {
            if header_cols is Some(_) {
              return Err(
                ParseError(
                  line_no,
                  "metadata directive '# " +
                  key_raw +
                  ":' is not allowed after CSV header/data rows",
                ),
              )
            }
            let key_up = to_ascii_upper(key_raw)
            if key_up == "NAME" {
              if name_seen {
                return Err(ParseError(line_no, "duplicate # NAME directive"))
              }
              if val_raw.is_empty() {
                return Err(ParseError(line_no, "empty # NAME directive"))
              }
              name = val_raw
              name_seen = true
            } else if key_up == "DT" {
              match dt_header {
                Some(_) =>
                  return Err(ParseError(line_no, "duplicate # DT directive"))
                None => ()
              }
              let v = match parse_strict_double(val_raw, line_no) {
                Ok(d) => d
                Err(e) => return Err(e)
              }
              if v <= 0.0 {
                return Err(
                  ParseError(line_no, "# DT must be strictly positive"),
                )
              }
              dt_header = Some(v)
            } else if key_up == "TIME_UNIT" {
              if time_unit_seen {
                return Err(
                  ParseError(line_no, "duplicate # TIME_UNIT directive"),
                )
              }
              time_unit = match parse_time_unit(val_raw, line_no) {
                Ok(u) => u
                Err(e) => return Err(e)
              }
              time_unit_seen = true
            } else if key_up == "CONTROLS" {
              if controls_seen {
                return Err(
                  ParseError(line_no, "duplicate # CONTROLS directive"),
                )
              }
              let parts = split_char(val_raw, ',')
              let parsed_ctrl : Array[String] = []
              for k = 0; k < parts.length(); k = k + 1 {
                let cname = trim_ascii(parts[k])
                if !cname.is_empty() {
                  parsed_ctrl.push(cname)
                }
              }
              if parsed_ctrl.length() == 0 {
                return Err(ParseError(line_no, "empty # CONTROLS directive"))
              }
              declared_controls = parsed_ctrl
              controls_seen = true
            } else if key_up == "DESCRIPTION" {
              // Informational description metadata
              let _desc = val_raw
            } else {
              return Err(
                ParseError(
                  line_no,
                  "unrecognized metadata directive '# " +
                  key_raw +
                  ":' (fail-closed)",
                ),
              )
            }
          }
        }
        None => ()
      }
      continue
    }
    match header_cols {
      None => {
        let raw_cols = split_char(trimmed, ',')
        let cols : Array[String] = []
        for k = 0; k < raw_cols.length(); k = k + 1 {
          let cname = trim_ascii(raw_cols[k])
          if cname.is_empty() {
            return Err(ParseError(line_no, "empty column name in CSV header"))
          }
          for prev = 0; prev < cols.length(); prev = prev + 1 {
            if cols[prev] == cname {
              return Err(
                ParseError(
                  line_no,
                  "duplicate column name '" + cname + "' in CSV header",
                ),
              )
            }
          }
          cols.push(cname)
        }
        if cols.length() == 0 {
          return Err(ParseError(line_no, "CSV header has no columns"))
        }
        let first_up = to_ascii_upper(cols[0])
        has_time_col = first_up == "T" || first_up == "TIME"
        header_cols = Some(cols)
      }
      Some(cols) => {
        let raw_cells = split_char(trimmed, ',')
        if raw_cells.length() != cols.length() {
          return Err(
            ParseError(
              line_no,
              "expected " +
              cols.length().to_string() +
              " columns, found " +
              raw_cells.length().to_string(),
            ),
          )
        }
        let vals = Array::make(cols.length(), 0.0)
        for k = 0; k < cols.length(); k = k + 1 {
          vals[k] = match parse_strict_double(raw_cells[k], line_no) {
            Ok(v) => v
            Err(e) => return Err(e)
          }
        }
        rows_data.push(vals)
      }
    }
  }
  let cols = match header_cols {
    Some(c) => c
    None => return Err(ParseError(1, "missing CSV header row"))
  }
  let m = rows_data.length()
  if m < 3 {
    return Err(
      InvalidInput(
        "snapshot dataset requires at least 3 time rows, got " + m.to_string(),
      ),
    )
  }
  // Validate declared control names exist in header
  let start_sig_col = if has_time_col { 1 } else { 0 }
  for ci = 0; ci < declared_controls.length(); ci = ci + 1 {
    let cname = declared_controls[ci]
    let mut found = false
    for j = start_sig_col; j < cols.length(); j = j + 1 {
      if cols[j] == cname {
        found = true
      }
    }
    if !found {
      return Err(
        InvalidInput(
          "declared control column '" + cname + "' not found in CSV header",
        ),
      )
    }
  }
  // Partition columns into state indices and control indices
  let state_indices : Array[Int32] = []
  let state_names : Array[String] = []
  let control_indices : Array[Int32] = []
  let control_names : Array[String] = []
  for j = start_sig_col; j < cols.length(); j = j + 1 {
    let cname = cols[j]
    let mut is_ctrl = false
    for ci = 0; ci < declared_controls.length(); ci = ci + 1 {
      if declared_controls[ci] == cname {
        is_ctrl = true
      }
    }
    if is_ctrl {
      control_indices.push(j)
      control_names.push(cname)
    } else {
      state_indices.push(j)
      state_names.push(cname)
    }
  }
  if state_indices.length() == 0 {
    return Err(InvalidInput("dataset must contain at least one state column"))
  }
  let unit_scale = time_unit.to_seconds()
  let times_seconds = Array::make(m, 0.0)
  let (dt_raw, dt_seconds) = if has_time_col {
    let t0 = rows_data[0][0]
    let dt0 = rows_data[1][0] - t0
    if dt0 <= 0.0 {
      return Err(InvalidInput("time column must be strictly increasing"))
    }
    for k = 0; k < m; k = k + 1 {
      let tk = rows_data[k][0]
      if k > 0 {
        let step = tk - rows_data[k - 1][0]
        if step <= 0.0 {
          return Err(
            InvalidInput(
              "non-increasing timestamp at sample index " + k.to_string(),
            ),
          )
        }
        if (step - dt0).abs() > 1.0e-4 * dt0 {
          return Err(
            InvalidInput(
              "non-uniform time spacing at sample index " + k.to_string(),
            ),
          )
        }
      }
      times_seconds[k] = tk * unit_scale
    }
    match dt_header {
      Some(hdr_dt) =>
        if (hdr_dt - dt0).abs() > 1.0e-4 * dt0 {
          return Err(
            InvalidInput(
              "# DT header (" +
              hdr_dt.to_string() +
              ") disagrees with time column spacing (" +
              dt0.to_string() +
              ")",
            ),
          )
        }
      None => ()
    }
    (dt0, dt0 * unit_scale)
  } else {
    match dt_header {
      Some(hdr_dt) => {
        let dts = hdr_dt * unit_scale
        for k = 0; k < m; k = k + 1 {
          times_seconds[k] = k.to_double() * dts
        }
        (hdr_dt, dts)
      }
      None =>
        return Err(
          InvalidInput(
            "dataset without 't'/'time' column must declare # DT: <positive value>",
          ),
        )
    }
  }
  let n_states = state_indices.length()
  let states = DenseMatrix::zeros(n_states, m)
  for k = 0; k < m; k = k + 1 {
    for si = 0; si < n_states; si = si + 1 {
      states.set(si, k, rows_data[k][state_indices[si]])
    }
  }
  let controls : DenseMatrix? = if control_indices.length() > 0 {
    let p = control_indices.length()
    let cmat = DenseMatrix::zeros(p, m)
    for k = 0; k < m; k = k + 1 {
      for ci = 0; ci < p; ci = ci + 1 {
        cmat.set(ci, k, rows_data[k][control_indices[ci]])
      }
    }
    Some(cmat)
  } else {
    None
  }
  Ok({
    name,
    dt_raw,
    time_unit,
    dt_seconds,
    state_names,
    control_names,
    times_seconds,
    states,
    controls,
  })
}

///|
/// Strictly decode raw bytes (UTF-8 / UTF-8 BOM / UTF-16 LE BOM / UTF-16 BE BOM)
/// and parse as a dynamical-system SnapshotDataset.
pub fn parse_dmd_bytes(raw : Bytes) -> Result[SnapshotDataset, DmdError] {
  let text = match decode_text_bytes(raw) {
    Ok(t) => t
    Err(e) => return Err(e)
  }
  parse_dmd_csv(text)
}

///|
/// Serialize a SnapshotDataset back to canonical CSV format with metadata headers.
pub fn encode_dmd_csv(dataset : SnapshotDataset) -> String {
  let buf = StringBuilder()
  buf.write_string("# NAME: ")
  buf.write_string(dataset.name)
  buf.write_string("\n# DT: ")
  buf.write_string(dataset.dt_raw.to_string())
  buf.write_string("\n# TIME_UNIT: ")
  buf.write_string(dataset.time_unit.label())
  buf.write_string("\n")
  if dataset.control_names.length() > 0 {
    buf.write_string("# CONTROLS: ")
    for i = 0; i < dataset.control_names.length(); i = i + 1 {
      if i > 0 {
        buf.write_string(",")
      }
      buf.write_string(dataset.control_names[i])
    }
    buf.write_string("\n")
  }
  buf.write_string("t")
  for i = 0; i < dataset.state_names.length(); i = i + 1 {
    buf.write_string(",")
    buf.write_string(dataset.state_names[i])
  }
  for i = 0; i < dataset.control_names.length(); i = i + 1 {
    buf.write_string(",")
    buf.write_string(dataset.control_names[i])
  }
  buf.write_string("\n")
  let inv_scale = 1.0 / dataset.time_unit.to_seconds()
  let m = dataset.states.cols
  for k = 0; k < m; k = k + 1 {
    let t_raw = dataset.times_seconds[k] * inv_scale
    buf.write_string(t_raw.to_string())
    for s = 0; s < dataset.states.rows; s = s + 1 {
      buf.write_string(",")
      buf.write_string(dataset.states.get(s, k).to_string())
    }
    match dataset.controls {
      Some(ctrl) =>
        for c = 0; c < ctrl.rows; c = c + 1 {
          buf.write_string(",")
          buf.write_string(ctrl.get(c, k).to_string())
        }
      None => ()
    }
    buf.write_string("\n")
  }
  buf.to_string()
}

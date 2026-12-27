///|
/// Standalone Self-Verification Benchmark CLI for `zhangjie520/clarabel`.
///
/// Usage:
///   moon run cmd/judge_bench -- --input <file-or-dir> --tol 1e-8 --time-limit 30 --json out.json
///
/// Supports unmodified `.mps`, `.qps`, `.sif`, `.dat-s` (SDPA sparse), and
/// Clarabel `.json` problem files. Strictly separates:
///   - `PASS_STRICT` (BOTH KKT & DIMACS <= `--tol`, finite, ||x||_inf < 1e9)
///   - `PASS_1E6`    (BOTH KKT & DIMACS <= 1e-6, finite, ||x||_inf < 1e9)
///   - `KKT_ONLY_1E6` (Clarabel KKT <= 1e-6, DIMACS > 1e-6)
///   - `RAY_CERT`    (Farkas primal/dual infeasibility certificate, separate from optimal PASS)
///   - `NON_PASS`    (REDUCED / LARGE_SCALE_UNVERIFIED / TIMEOUT / SIZE_GUARD / FAIL / ERROR)

///|
struct BenchRecord {
  file : String
  format : String
  n : Int32
  m : Int32
  status : String
  verdict : String
  pass_tol : Bool
  pass_1e8 : Bool
  pass_1e6 : Bool
  kkt_1e6 : Bool
  iters : Int32
  setup_ms : Double
  solve_ms : Double
  total_ms : Double
  obj_val : Double
  true_obj : Double
  max_rel : Double
  dimacs_rel : Double
  r_p_raw : Double
  r_d_raw : Double
  gap_rel : Double
  cone_p_raw : Double
  cone_d_raw : Double
  x_inf : Double
  note : String
  x_vec : Array[Double]
  s_vec : Array[Double]
  z_vec : Array[Double]
}

///|
fn detect_format(path : String) -> String {
  let lower = path.to_lower()
  if lower.has_suffix(".dat-s") || lower.has_suffix(".sdpa") {
    "sdpa"
  } else if lower.has_suffix(".mps") ||
    lower.has_suffix(".qps") ||
    lower.has_suffix(".sif") {
    "mps"
  } else if lower.has_suffix(".json") {
    "json"
  } else {
    ""
  }
}

///|
fn json_escape(s : String) -> String {
  let sb = StringBuilder()
  for ch in s {
    if ch == '"' {
      sb.write_string("\\\"")
    } else if ch == '\\' {
      sb.write_string("\\\\")
    } else if ch == '\n' {
      sb.write_string("\\n")
    } else if ch == '\r' {
      sb.write_string("\\r")
    } else if ch == '\t' {
      sb.write_string("\\t")
    } else {
      sb.write_char(ch)
    }
  }
  sb.to_string()
}

///|
fn json_num(x : Double) -> String {
  if x.is_finite() {
    x.to_string()
  } else {
    "null"
  }
}

///|
fn json_vec(v : ArrayView[Double]) -> String {
  let sb = StringBuilder()
  sb.write_char('[')
  for i in 0..<v.length() {
    if i > 0 {
      sb.write_char(',')
    }
    sb.write_string(json_num(v[i]))
  }
  sb.write_char(']')
  sb.to_string()
}

///|
fn norm2(v : ArrayView[Double]) -> Double {
  let mut s = 0.0
  for x in v {
    s += x * x
  }
  s.sqrt()
}

///|
fn norm_inf(v : ArrayView[Double]) -> Double {
  let mut m = 0.0
  for x in v {
    let a = x.abs()
    if a > m {
      m = a
    }
  }
  m
}

///|
/// Compute standard 6-error DIMACS relative residual on raw unscaled data.
fn compute_dimacs_rel(
  p : @clarabel.CscMatrix,
  q : ArrayView[Double],
  a : @clarabel.CscMatrix,
  b : ArrayView[Double],
  sol : @clarabel.DefaultSolution,
  cert : @clarabel.CertificateReport,
) -> Double {
  let n = q.length()
  let m = b.length()
  // err1 = ||A x + s - b||_2 / (1 + ||b||_2)
  let rp = Array::make(m, 0.0)
  for i in 0..<m {
    rp[i] = sol.s[i] - b[i]
  }
  a.gemv(rp, sol.x[:], 1.0, 1.0)
  let err1 = norm2(rp[:]) / (1.0 + norm2(b))
  // err3 = ||P x + A^T z + q||_2 / (1 + ||q||_2)
  let rd = Array::make(n, 0.0)
  for j in 0..<n {
    rd[j] = q[j]
  }
  if p.nnz() > 0 {
    p.symv(rd, sol.x[:], 1.0, 1.0)
  }
  a.gemv_t(rd, sol.z[:], 1.0, 1.0)
  let err3 = norm2(rd[:]) / (1.0 + norm2(q))
  // err2, err4: cone violations normalized by (1 + ||b||_2) and (1 + ||q||_2)
  let err2 = cert.max_primal_cone_violation / (1.0 + norm2(b))
  let err4 = cert.max_dual_cone_violation / (1.0 + norm2(q))
  // err5 = |p_obj - d_obj| / (1 + |p_obj| + |d_obj|)
  let obj_denom = 1.0 + cert.primal_obj.abs() + cert.dual_obj.abs()
  let err5 = (cert.primal_obj - cert.dual_obj).abs() / obj_denom
  // err6 = |s^T z| / (1 + |p_obj| + |d_obj|)
  let err6 = cert.complementarity_abs / obj_denom
  @cmp.maximum(
    @cmp.maximum(err1, err2),
    @cmp.maximum(@cmp.maximum(err3, err4), @cmp.maximum(err5, err6)),
  )
}

///|
fn eval_problem(
  file_label : String,
  fmt : String,
  p : @clarabel.CscMatrix,
  q : Array[Double],
  a : @clarabel.CscMatrix,
  b : Array[Double],
  cones : Array[@clarabel.SupportedConeT],
  obj_offset : Double,
  sense_max : Bool,
  base_settings : @clarabel.DefaultSettings,
  tol : Double,
  time_limit : Double,
  emit_vectors : Bool,
) -> BenchRecord {
  let n = q.length()
  let m = b.length()
  let st = base_settings
  st.verbose = false
  st.time_limit = time_limit
  let t0 = @bench.monotonic_clock_start()
  let solver = @clarabel.DefaultSolver::new(p, q[:], a, b[:], cones[:], st) catch {
    err => {
      let msg = err.to_string()
      let verdict = if msg.contains("SIZE_GUARD") {
        "SIZE_GUARD"
      } else {
        "ERROR"
      }
      return {
        file: file_label,
        format: fmt,
        n,
        m,
        status: "SetupError",
        verdict,
        pass_tol: false,
        pass_1e8: false,
        pass_1e6: false,
        kkt_1e6: false,
        iters: 0,
        setup_ms: @bench.monotonic_clock_end(t0) / 1000.0,
        solve_ms: 0.0,
        total_ms: @bench.monotonic_clock_end(t0) / 1000.0,
        obj_val: @double.not_a_number,
        true_obj: @double.not_a_number,
        max_rel: @double.not_a_number,
        dimacs_rel: @double.not_a_number,
        r_p_raw: @double.not_a_number,
        r_d_raw: @double.not_a_number,
        gap_rel: @double.not_a_number,
        cone_p_raw: @double.not_a_number,
        cone_d_raw: @double.not_a_number,
        x_inf: @double.not_a_number,
        note: msg,
        x_vec: [],
        s_vec: [],
        z_vec: [],
      }
    }
  }
  let setup_ms = @bench.monotonic_clock_end(t0) / 1000.0
  let t1 = @bench.monotonic_clock_start()
  solver.solve()
  let solve_ms = @bench.monotonic_clock_end(t1) / 1000.0
  let total_ms = setup_ms + solve_ms
  let sol = solver.solution
  let st_str = sol.status.to_string()
  let true_obj = if sense_max {
    -sol.obj_val + obj_offset
  } else {
    sol.obj_val + obj_offset
  }
  let x_inf = norm_inf(sol.x[:])
  let cert = @clarabel.verify_solution(
    p,
    q[:],
    a,
    b[:],
    cones[:],
    sol,
    tol=1.0e-6,
  ) catch {
    err =>
      return {
        file: file_label,
        format: fmt,
        n,
        m,
        status: st_str,
        verdict: "VERIFY_ERROR",
        pass_tol: false,
        pass_1e8: false,
        pass_1e6: false,
        kkt_1e6: false,
        iters: sol.iterations,
        setup_ms,
        solve_ms,
        total_ms,
        obj_val: sol.obj_val,
        true_obj,
        max_rel: @double.not_a_number,
        dimacs_rel: @double.not_a_number,
        r_p_raw: @double.not_a_number,
        r_d_raw: @double.not_a_number,
        gap_rel: @double.not_a_number,
        cone_p_raw: @double.not_a_number,
        cone_d_raw: @double.not_a_number,
        x_inf,
        note: err.to_string(),
        x_vec: [],
        s_vec: [],
        z_vec: [],
      }
  }
  let max_rel = @cmp.maximum(
    @cmp.maximum(cert.primal_residual_rel, cert.dual_residual_rel),
    cert.duality_gap_rel,
  )
  let dimacs_rel = compute_dimacs_rel(p, q[:], a, b[:], sol, cert)
  let cone_max = @cmp.maximum(
    cert.max_primal_cone_violation,
    cert.max_dual_cone_violation,
  )
  let finite_ok = max_rel.is_finite() &&
    dimacs_rel.is_finite() &&
    cone_max.is_finite() &&
    x_inf.is_finite()

  let mut verdict = "NON_PASS"
  let mut pass_tol = false
  let mut pass_1e8 = false
  let mut pass_1e6 = false
  let mut kkt_1e6 = false
  let mut note = ""

  if sol.status == @clarabel.SolverStatus::MaxTime {
    verdict = "TIMEOUT"
    note = "exceeded time_limit"
  } else if sol.status == @clarabel.SolverStatus::PrimalInfeasible ||
    sol.status == @clarabel.SolverStatus::DualInfeasible {
    if cert.is_certified {
      verdict = if sol.status == @clarabel.SolverStatus::PrimalInfeasible {
        "PRIMAL_RAY_CERT"
      } else {
        "DUAL_RAY_CERT"
      }
      note = "Farkas certificate verified (separate from bounded optimal PASS)"
    } else {
      verdict = "FAIL"
      note = "infeasibility ray failed audit"
    }
  } else if x_inf >= 1.0e9 {
    verdict = "LARGE_SCALE_UNVERIFIED"
    note = "||x||_inf >= 1e9; unverified at finite float64 precision"
  } else if sol.status == @clarabel.SolverStatus::Solved && finite_ok {
    kkt_1e6 = max_rel <= 1.0e-6 && cone_max <= 1.0e-6
    pass_1e6 = kkt_1e6 && dimacs_rel <= 1.0e-6
    pass_1e8 = max_rel <= 1.0e-8 && cone_max <= 1.0e-8 && dimacs_rel <= 1.0e-8
    pass_tol = max_rel <= tol && cone_max <= tol && dimacs_rel <= tol
    if pass_tol {
      verdict = "PASS_STRICT"
    } else if pass_1e6 {
      verdict = "PASS_1E6"
    } else if kkt_1e6 {
      verdict = "KKT_ONLY_1E6"
    } else if max_rel <= 1.0e-3 && cone_max <= 1.0e-3 {
      verdict = "REDUCED"
    } else {
      verdict = "FAIL"
    }
  } else if sol.status == @clarabel.SolverStatus::AlmostSolved &&
    finite_ok &&
    max_rel <= 1.0e-3 &&
    cone_max <= 1.0e-3 {
    verdict = "REDUCED"
  } else {
    verdict = "FAIL"
  }

  {
    file: file_label,
    format: fmt,
    n,
    m,
    status: st_str,
    verdict,
    pass_tol,
    pass_1e8,
    pass_1e6,
    kkt_1e6,
    iters: sol.iterations,
    setup_ms,
    solve_ms,
    total_ms,
    obj_val: sol.obj_val,
    true_obj,
    max_rel,
    dimacs_rel,
    r_p_raw: cert.primal_residual_inf,
    r_d_raw: cert.dual_residual_inf,
    gap_rel: cert.duality_gap_rel,
    cone_p_raw: cert.max_primal_cone_violation,
    cone_d_raw: cert.max_dual_cone_violation,
    x_inf,
    note,
    x_vec: if emit_vectors {
      sol.x.copy()
    } else {
      []
    },
    s_vec: if emit_vectors {
      sol.s.copy()
    } else {
      []
    },
    z_vec: if emit_vectors {
      sol.z.copy()
    } else {
      []
    },
  }
}

///|
async fn process_file(
  path : String,
  tol : Double,
  time_limit : Double,
  emit_vectors : Bool,
) -> BenchRecord {
  let fmt = detect_format(path)
  let raw = @fs.read_text(path) catch {
    err =>
      return {
        file: path,
        format: fmt,
        n: 0,
        m: 0,
        status: "ReadError",
        verdict: "ERROR",
        pass_tol: false,
        pass_1e8: false,
        pass_1e6: false,
        kkt_1e6: false,
        iters: 0,
        setup_ms: 0.0,
        solve_ms: 0.0,
        total_ms: 0.0,
        obj_val: @double.not_a_number,
        true_obj: @double.not_a_number,
        max_rel: @double.not_a_number,
        dimacs_rel: @double.not_a_number,
        r_p_raw: @double.not_a_number,
        r_d_raw: @double.not_a_number,
        gap_rel: @double.not_a_number,
        cone_p_raw: @double.not_a_number,
        cone_d_raw: @double.not_a_number,
        x_inf: @double.not_a_number,
        note: "read failed: \{Repr(err)}",
        x_vec: [],
        s_vec: [],
        z_vec: [],
      }
  }
  if fmt == "mps" {
    let mp = @clarabel.parse_mps(raw) catch {
      err =>
        return {
          file: path,
          format: fmt,
          n: 0,
          m: 0,
          status: "ParseError",
          verdict: "ERROR",
          pass_tol: false,
          pass_1e8: false,
          pass_1e6: false,
          kkt_1e6: false,
          iters: 0,
          setup_ms: 0.0,
          solve_ms: 0.0,
          total_ms: 0.0,
          obj_val: @double.not_a_number,
          true_obj: @double.not_a_number,
          max_rel: @double.not_a_number,
          dimacs_rel: @double.not_a_number,
          r_p_raw: @double.not_a_number,
          r_d_raw: @double.not_a_number,
          gap_rel: @double.not_a_number,
          cone_p_raw: @double.not_a_number,
          cone_d_raw: @double.not_a_number,
          x_inf: @double.not_a_number,
          note: err.to_string(),
          x_vec: [],
          s_vec: [],
          z_vec: [],
        }
    }
    eval_problem(
      path,
      fmt,
      mp.p,
      mp.q,
      mp.a,
      mp.b,
      mp.cones,
      mp.obj_offset,
      mp.sense == "MAX",
      @clarabel.DefaultSettings::default(),
      tol,
      time_limit,
      emit_vectors,
    )
  } else if fmt == "sdpa" {
    let sp = @clarabel.parse_sdpa(raw) catch {
      err =>
        return {
          file: path,
          format: fmt,
          n: 0,
          m: 0,
          status: "ParseError",
          verdict: "ERROR",
          pass_tol: false,
          pass_1e8: false,
          pass_1e6: false,
          kkt_1e6: false,
          iters: 0,
          setup_ms: 0.0,
          solve_ms: 0.0,
          total_ms: 0.0,
          obj_val: @double.not_a_number,
          true_obj: @double.not_a_number,
          max_rel: @double.not_a_number,
          dimacs_rel: @double.not_a_number,
          r_p_raw: @double.not_a_number,
          r_d_raw: @double.not_a_number,
          gap_rel: @double.not_a_number,
          cone_p_raw: @double.not_a_number,
          cone_d_raw: @double.not_a_number,
          x_inf: @double.not_a_number,
          note: err.to_string(),
          x_vec: [],
          s_vec: [],
          z_vec: [],
        }
    }
    eval_problem(
      path,
      fmt,
      sp.p,
      sp.q,
      sp.a,
      sp.b,
      sp.cones,
      0.0,
      false,
      @clarabel.DefaultSettings::default(),
      tol,
      time_limit,
      emit_vectors,
    )
  } else {
    let (p, q, a, b, cones, st) = @clarabel.parse_json_problem(raw) catch {
      err =>
        return {
          file: path,
          format: fmt,
          n: 0,
          m: 0,
          status: "ParseError",
          verdict: "ERROR",
          pass_tol: false,
          pass_1e8: false,
          pass_1e6: false,
          kkt_1e6: false,
          iters: 0,
          setup_ms: 0.0,
          solve_ms: 0.0,
          total_ms: 0.0,
          obj_val: @double.not_a_number,
          true_obj: @double.not_a_number,
          max_rel: @double.not_a_number,
          dimacs_rel: @double.not_a_number,
          r_p_raw: @double.not_a_number,
          r_d_raw: @double.not_a_number,
          gap_rel: @double.not_a_number,
          cone_p_raw: @double.not_a_number,
          cone_d_raw: @double.not_a_number,
          x_inf: @double.not_a_number,
          note: err.to_string(),
          x_vec: [],
          s_vec: [],
          z_vec: [],
        }
    }
    eval_problem(
      path, fmt, p, q, a, b, cones, 0.0, false, st, tol, time_limit, emit_vectors,
    )
  }
}

///|
fn render_json(
  tol : Double,
  time_limit : Double,
  records : Array[BenchRecord],
  emit_vectors : Bool,
) -> String {
  let mut n_pass_tol = 0
  let mut n_pass_1e8 = 0
  let mut n_pass_1e6 = 0
  let mut n_kkt_1e6 = 0
  let mut n_ray = 0
  let mut n_non_pass = 0
  for r in records {
    if r.pass_tol {
      n_pass_tol += 1
    }
    if r.pass_1e8 {
      n_pass_1e8 += 1
    }
    if r.pass_1e6 {
      n_pass_1e6 += 1
    }
    if r.kkt_1e6 {
      n_kkt_1e6 += 1
    }
    if r.verdict == "PRIMAL_RAY_CERT" || r.verdict == "DUAL_RAY_CERT" {
      n_ray += 1
    } else if !r.pass_1e6 {
      n_non_pass += 1
    }
  }
  let sb = StringBuilder()
  sb.write_string("{\n")
  sb.write_string("  \"solver\": \"zhangjie520/clarabel\",\n")
  sb.write_string("  \"tol\": \{tol},\n")
  sb.write_string("  \"time_limit_s\": \{time_limit},\n")
  sb.write_string("  \"summary\": {\n")
  sb.write_string("    \"total\": \{records.length()},\n")
  sb.write_string("    \"pass_strict_tol\": \{n_pass_tol},\n")
  sb.write_string("    \"pass_1e8\": \{n_pass_1e8},\n")
  sb.write_string("    \"pass_1e6\": \{n_pass_1e6},\n")
  sb.write_string("    \"kkt_1e6\": \{n_kkt_1e6},\n")
  sb.write_string("    \"ray_cert\": \{n_ray},\n")
  sb.write_string("    \"non_pass\": \{n_non_pass}\n")
  sb.write_string("  },\n")
  sb.write_string("  \"results\": [\n")
  for i in 0..<records.length() {
    let r = records[i]
    sb.write_string("    {\n")
    sb.write_string("      \"file\": \"\{json_escape(r.file)}\",\n")
    sb.write_string("      \"format\": \"\{r.format}\",\n")
    sb.write_string("      \"n\": \{r.n}, \"m\": \{r.m},\n")
    sb.write_string("      \"status\": \"\{json_escape(r.status)}\",\n")
    sb.write_string("      \"verdict\": \"\{r.verdict}\",\n")
    sb.write_string(
      "      \"pass_tol\": \{r.pass_tol}, \"pass_1e8\": \{r.pass_1e8}, \"pass_1e6\": \{r.pass_1e6}, \"kkt_1e6\": \{r.kkt_1e6},\n",
    )
    sb.write_string(
      "      \"iters\": \{r.iters}, \"setup_ms\": \{json_num(r.setup_ms)}, \"solve_ms\": \{json_num(r.solve_ms)}, \"total_ms\": \{json_num(r.total_ms)},\n",
    )
    sb.write_string(
      "      \"obj_val\": \{json_num(r.obj_val)}, \"true_obj\": \{json_num(r.true_obj)},\n",
    )
    sb.write_string(
      "      \"max_rel\": \{json_num(r.max_rel)}, \"dimacs_rel\": \{json_num(r.dimacs_rel)},\n",
    )
    sb.write_string(
      "      \"r_p_raw\": \{json_num(r.r_p_raw)}, \"r_d_raw\": \{json_num(r.r_d_raw)}, \"gap_rel\": \{json_num(r.gap_rel)},\n",
    )
    sb.write_string(
      "      \"cone_p_raw\": \{json_num(r.cone_p_raw)}, \"cone_d_raw\": \{json_num(r.cone_d_raw)}, \"x_inf\": \{json_num(r.x_inf)},\n",
    )
    if emit_vectors {
      sb.write_string("      \"x\": \{json_vec(r.x_vec[:])},\n")
      sb.write_string("      \"s\": \{json_vec(r.s_vec[:])},\n")
      sb.write_string("      \"z\": \{json_vec(r.z_vec[:])},\n")
    }
    sb.write_string("      \"note\": \"\{json_escape(r.note)}\"\n")
    sb.write_string(
      if i + 1 < records.length() {
        "    },\n"
      } else {
        "    }\n"
      },
    )
  }
  sb.write_string("  ]\n}\n")
  sb.to_string()
}

///|
fn get_opt_str(matches : @argparse.Matches, key : String) -> String? {
  match matches.values.get(key) {
    Some(arr) => arr.get(0)
    None => None
  }
}

///|
fn get_opt_double(
  matches : @argparse.Matches,
  key : String,
  fallback : Double,
) -> Double {
  match get_opt_str(matches, key) {
    Some(raw) => @string.parse_double(raw.trim()) catch { _ => fallback }
    None => fallback
  }
}

///|
async fn main {
  let cmd = @argparse.Command(
    "judge_bench",
    version="0.12.0",
    about="Independent self-verification benchmark runner for zhangjie520/clarabel (.mps/.qps/.sif/.dat-s/.json)",
    arg_required_else_help=true,
    flags=[
      FlagArg(
        "emit-vectors",
        long="emit-vectors",
        about="Include raw unscaled (x, s, z) vectors in JSON output for external SciPy auditing",
      ),
    ],
    options=[
      OptionArg(
        "input",
        short='i',
        long="input",
        about="Path to a single problem file or a directory of .mps/.qps/.sif/.dat-s/.json files",
      ),
      OptionArg(
        "tol",
        long="tol",
        default_values=["1e-8"],
        about="Strict certification tolerance for PASS_STRICT (default: 1e-8)",
      ),
      OptionArg(
        "time-limit",
        long="time-limit",
        default_values=["30.0"],
        about="Per-problem solver time limit in seconds (default: 30.0)",
      ),
      OptionArg(
        "json",
        short='o',
        long="json",
        about="Write machine-readable JSON audit report to this file path",
      ),
    ],
  )
  let args = @env.args()
  let argv : ArrayView[String] = if args.length() > 1 { args[1:] } else { [] }
  let matches = cmd.parse(argv~) catch {
    err => {
      @stdio.stderr.write(@utf8.encode("\{err}\n")) catch {
        _ => ()
      }
      @env.exit(1)
    }
  }
  let input_path = match get_opt_str(matches, "input") {
    Some(p) => p
    None => {
      @stdio.stderr.write(
        @utf8.encode("Error: --input <file-or-dir> is required\n"),
      ) catch {
        _ => ()
      }
      @env.exit(1)
    }
  }
  let tol = get_opt_double(matches, "tol", 1.0e-8)
  let time_limit = get_opt_double(matches, "time-limit", 30.0)
  let json_out = get_opt_str(matches, "json")
  let emit_vectors = matches.flags.get("emit-vectors").unwrap_or(false)

  let fkind = @fs.kind(input_path) catch {
    err => {
      @stdio.stderr.write(
        @utf8.encode("Error: cannot inspect '\{input_path}': \{Repr(err)}\n"),
      ) catch {
        _ => ()
      }
      @env.exit(1)
    }
  }
  let files : Array[String] = []
  match fkind {
    Directory => {
      let entries = @fs.readdir(input_path, include_hidden=false, sort=true) catch {
        err => {
          @stdio.stderr.write(
            @utf8.encode(
              "Error: cannot read directory '\{input_path}': \{Repr(err)}\n",
            ),
          ) catch {
            _ => ()
          }
          @env.exit(1)
        }
      }
      let prefix = if input_path.has_suffix("/") || input_path.has_suffix("\\") {
        input_path
      } else {
        input_path + "/"
      }
      for name in entries {
        if detect_format(name) != "" {
          files.push(prefix + name)
        }
      }
    }
    _ =>
      if detect_format(input_path) != "" {
        files.push(input_path)
      } else {
        @stdio.stderr.write(
          @utf8.encode(
            "Error: unsupported file extension for '\{input_path}' (expected .mps/.qps/.sif/.dat-s/.json)\n",
          ),
        ) catch {
          _ => ()
        }
        @env.exit(1)
      }
  }

  let records : Array[BenchRecord] = []
  let mut n_strict = 0
  let mut n_1e8 = 0
  let mut n_1e6 = 0
  let mut n_kkt = 0
  let mut n_ray = 0
  let mut n_non = 0
  println(
    "file | fmt | n x m | status | iters | total_ms | max_rel | dimacs_rel | verdict",
  )
  for f in files {
    let rec = process_file(f, tol, time_limit, emit_vectors)
    if rec.pass_tol {
      n_strict += 1
    }
    if rec.pass_1e8 {
      n_1e8 += 1
    }
    if rec.pass_1e6 {
      n_1e6 += 1
    }
    if rec.kkt_1e6 {
      n_kkt += 1
    }
    if rec.verdict == "PRIMAL_RAY_CERT" || rec.verdict == "DUAL_RAY_CERT" {
      n_ray += 1
    } else if !rec.pass_1e6 {
      n_non += 1
    }
    println(
      "\{rec.file} | \{rec.format} | \{rec.n}x\{rec.m} | \{rec.status} | \{rec.iters} | \{rec.total_ms}ms | \{rec.max_rel} | \{rec.dimacs_rel} | \{rec.verdict}",
    )
    records.push(rec)
  }
  println(
    "SUMMARY: total=\{records.length()} pass_strict(tol=\{tol})=\{n_strict} pass_1e8=\{n_1e8} pass_1e6=\{n_1e6} kkt_1e6=\{n_kkt} ray_cert=\{n_ray} non_pass=\{n_non}",
  )
  match json_out {
    Some(out_path) => {
      let json_str = render_json(tol, time_limit, records, emit_vectors)
      @fs.write_text(out_path, json_str) catch {
        err => {
          @stdio.stderr.write(
            @utf8.encode("Error: failed writing '\{out_path}': \{Repr(err)}\n"),
          ) catch {
            _ => ()
          }
          @env.exit(1)
        }
      }
      println("Wrote JSON report: \{out_path}")
    }
    None => ()
  }
}

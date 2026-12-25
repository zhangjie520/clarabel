///|
/// Comprehensive test suite for pure-MoonBit MPS/QPS (`parse_mps`) and
/// SDPA `.dat-s` (`parse_sdpa`) industry-standard optimization parsers.

///|
test "mps_lp_production_with_ranges_bounds_and_markers" {
  // Multi-section LP exercising:
  // - comments (*), NAME, OBJSENSE, OBJNAME, ROWS (N/E/L/G)
  // - COLUMNS with 2-pair lines, Fortran 'D' exponent, duplicate summation, 'MARKER' skip
  // - RHS (including objective row offset and ignored secondary RHS vector)
  // - RANGES on E (+ and -), L, and G rows (plus ignored secondary RANGE vector)
  // - BOUNDS (LO, UP, FX, FR, MI, PL, BV, LI, UI, negative UP, anonymous/named)
  let mps =
    #|* Classic production-mix LP with all MPS sections
    #|NAME          PRODMIX
    #|OBJSENSE
    #|  MIN
    #|OBJNAME
    #|  COST
    #|ROWS
    #| N  COST
    #| N  FREE_EXTRA
    #| E  BAL
    #| L  CAP
    #| G  DEM
    #| E  RNG_POS
    #| E  RNG_NEG
    #|COLUMNS
    #|    X1        COST       2.0D+00   BAL        1.0
    #|    X1        CAP        1.0       DEM        1.0
    #|    X1        FREE_EXTRA 5.0       RNG_POS    1.0
    #|    X2        COST       1.5       COST       1.5
    #|    X2        BAL        1.0       CAP        2.0
    #|    X2        DEM        1.0       RNG_NEG    1.0
    #|    MARK0     'MARKER'   'INTORG'
    #|    X3        COST       1.0       BAL        1.0
    #|    X3        CAP        1.0       RNG_POS    1.0
    #|    X4        COST      -1.0       RNG_NEG    1.0
    #|    MARK1     'MARKER'   'INTEND'
    #|    X5        COST       0.5       CAP        0.5
    #|    X6        COST       0.25      CAP        0.25
    #|RHS
    #|    RHS1      COST       1.5       BAL        5.0
    #|    RHS1      CAP        8.0       DEM        2.0
    #|    RHS1      RNG_POS    2.0       RNG_NEG    3.0
    #|    RHS2      BAL      999.0
    #|RANGES
    #|    RNG1      CAP        6.0       DEM        4.0
    #|    RNG1      RNG_POS    3.0       RNG_NEG   -2.5
    #|    RNG2      CAP        0.1
    #|BOUNDS
    #| LO BND1      X1         0.5
    #| UP BND1      X1         4.0
    #| FX BND1      X3         1.0
    #| FR BND1      X4
    #| LO BND1      X4        -1.0
    #| UP BND1      X4         2.0
    #| BV BND1      X5
    #| MI BND1      X6
    #| PL BND1      X6
    #| LI BND1      X2         0.0
    #| UI BND1      X2         5.0
    #| UP BND2      X1         0.0
    #|ENDATA
  let prob = @clarabel.parse_mps(mps)
  assert_eq(prob.name, "PRODMIX")
  assert_eq(prob.sense, "MIN")
  assert_eq(prob.var_names.length(), 6)
  assert_true((prob.obj_offset + 1.5).abs() < 1.0e-12)
  let rep = prob.validate()
  assert_eq(rep.n_vars, 6)
  let solver = prob.to_solver()
  solver.solve()
  assert_eq(solver.solution.status, @clarabel.SolverStatus::Solved)
  let cert = @clarabel.verify_solution(
    prob.p,
    prob.q[:],
    prob.a,
    prob.b[:],
    prob.cones[:],
    solver.solution,
  )
  assert_true(cert.is_certified)
  // X3 fixed to 1.0, X1 + X2 + X3 = 5.0
  assert_true((solver.solution.x[2] - 1.0).abs() < 1.0e-6)
  assert_true(
    (solver.solution.x[0] + solver.solution.x[1] + solver.solution.x[2] - 5.0).abs() <
    1.0e-6,
  )
  // True objective includes obj_offset (-1.5)
  let true_obj = prob.true_objective(solver.solution.obj_val)
  assert_true((true_obj - (solver.solution.obj_val - 1.5)).abs() < 1.0e-12)
}

///|
test "mps_max_sense_and_anonymous_rhs_bounds" {
  // maximize 3 x + 2 y - 1 (via RHS COST = 1)
  // s.t. x + y <= 4, x <= 2, y <= 3, x >= 0, y >= 0, z <= -1 (negative UP -> z in (-inf, -1])
  // Optimal: x = 2, y = 2, z = -1 (cost 0.5*z maximized at z = -1) => 6 + 4 - 0.5 - 1 = 8.5
  let mps =
    #|NAME MAXLP
    #|OBJSENSE MAX
    #|OBJNAME OBJ
    #|ROWS
    #| N OBJ
    #| L R1
    #|COLUMNS
    #|  X OBJ 3.0 R1 1.0
    #|  Y OBJ 2.0 R1 1.0
    #|  Z OBJ 0.5
    #|RHS
    #|  OBJ 1.0 R1 4.0
    #|BOUNDS
    #|  UP X 2.0
    #|  UP Y 3.0
    #|  UP Z -1.0
    #|ENDATA
  let prob = @clarabel.parse_mps(mps)
  assert_eq(prob.sense, "MAX")
  let solver = prob.to_solver()
  solver.solve()
  assert_eq(solver.solution.status, @clarabel.SolverStatus::Solved)
  let x = solver.solution.x
  assert_true((x[0] - 2.0).abs() < 1.0e-6)
  assert_true((x[1] - 2.0).abs() < 1.0e-6)
  assert_true((x[2] + 1.0).abs() < 1.0e-6)
  let true_obj = prob.true_objective(solver.solution.obj_val)
  assert_true((true_obj - 8.5).abs() < 1.0e-6)
}

///|
test "qps_quadobj_and_qmatrix_exact_parity" {
  // Canonical Clarabel QP:
  // min 0.5 * (4 x1^2 + 2 x1 x2 + 2 x2^2) + x1 + x2
  // s.t. x1 + x2 = 1, 0 <= x1 <= 0.7, 0 <= x2 <= 0.7
  // Exact optimum: x1 = 0.3, x2 = 0.7, obj = 1.88
  let qps_quadobj =
    #|NAME CLARABEL_QP_QUADOBJ
    #|ROWS
    #| N  OBJ
    #| E  SUM1
    #|COLUMNS
    #|    X1  OBJ   1.0   SUM1  1.0
    #|    X2  OBJ   1.0   SUM1  1.0
    #|RHS
    #|    B   SUM1  1.0
    #|BOUNDS
    #| UP BND X1    0.7
    #| UP BND X2    0.7
    #|QUADOBJ
    #|    X1  X1    4.0
    #|    X2  X1    1.0
    #|    X2  X2    2.0
    #|ENDATA
  let p1 = @clarabel.parse_mps(qps_quadobj)
  let s1 = p1.to_solver()
  s1.solve()
  assert_eq(s1.solution.status, @clarabel.SolverStatus::Solved)
  assert_true((s1.solution.obj_val - 1.88).abs() < 1.0e-7)
  assert_true((s1.solution.x[0] - 0.3).abs() < 1.0e-6)
  assert_true((s1.solution.x[1] - 0.7).abs() < 1.0e-6)
  assert_true(
    @clarabel.verify_solution(
      p1.p,
      p1.q[:],
      p1.a,
      p1.b[:],
      p1.cones[:],
      s1.solution,
    ).is_certified,
  )

  // Equivalent QPS using full symmetric QMATRIX (lists both (X1, X2) and (X2, X1))
  let qps_qmatrix =
    #|NAME CLARABEL_QP_QMATRIX
    #|ROWS
    #| N  OBJ
    #| E  SUM1
    #|COLUMNS
    #|    X1  OBJ   1.0   SUM1  1.0
    #|    X2  OBJ   1.0   SUM1  1.0
    #|RHS
    #|    B   SUM1  1.0
    #|BOUNDS
    #| UP BND X1    0.7
    #| UP BND X2    0.7
    #|QMATRIX
    #|    X1  X1    4.0
    #|    X1  X2    1.0
    #|    X2  X1    1.0
    #|    X2  X2    2.0
    #|ENDATA
  let p2 = @clarabel.parse_mps(qps_qmatrix)
  let s2 = p2.to_solver()
  s2.solve()
  assert_eq(s2.solution.status, @clarabel.SolverStatus::Solved)
  assert_true((s2.solution.obj_val - 1.88).abs() < 1.0e-7)
  assert_true((s2.solution.x[0] - 0.3).abs() < 1.0e-6)
  assert_true((s2.solution.x[1] - 0.7).abs() < 1.0e-6)
}

///|
test "mps_primal_infeasible_farkas_certificate" {
  // x1 >= 3 and x1 <= 1 -> certified PrimalInfeasible
  let mps =
    #|NAME INFEAS_LP
    #|ROWS
    #| N OBJ
    #| L C1
    #|COLUMNS
    #|  X1 OBJ 1.0 C1 1.0
    #|RHS
    #|  R C1 1.0
    #|BOUNDS
    #|  LO B X1 3.0
    #|ENDATA
  let prob = @clarabel.parse_mps(mps)
  let solver = prob.to_solver()
  solver.solve()
  assert_eq(solver.solution.status, @clarabel.SolverStatus::PrimalInfeasible)
  let cert = @clarabel.verify_solution(
    prob.p,
    prob.q[:],
    prob.a,
    prob.b[:],
    prob.cones[:],
    solver.solution,
  )
  assert_true(cert.is_certified)
}

///|
test "sdpa_max_eigenvalue_and_multiblock_mixed_sdp_lp" {
  // 1. Analytical 2x2 maximum-eigenvalue SDP:
  //    min x_1 s.t. x_1 * I - [[1, 1], [1, 1]] >= 0  => x_1* = 2.0
  let sdpa_eig =
    #|" Analytical 2x2 max-eigenvalue SDP
    #|1 = mDIM
    #|1 = nBLOCK
    #|2 = bLOCKsTRUCT
    #|1.0
    #|0 1 1 1 1.0
    #|0 1 1 2 1.0
    #|0 1 2 2 1.0
    #|1 1 1 1 1.0
    #|1 1 2 2 1.0
  let p1 = @clarabel.parse_sdpa(sdpa_eig)
  assert_eq(p1.m_dim, 1)
  assert_eq(p1.n_blocks, 1)
  let rep1 = p1.validate()
  assert_eq(rep1.n_vars, 1)
  let s1 = p1.to_solver()
  s1.solve()
  assert_eq(s1.solution.status, @clarabel.SolverStatus::Solved)
  assert_true((s1.solution.obj_val - 2.0).abs() < 1.0e-7)
  assert_true(
    @clarabel.verify_solution(
      p1.p,
      p1.q[:],
      p1.a,
      p1.b[:],
      p1.cones[:],
      s1.solution,
    ).is_certified,
  )
  let slacks = p1.extract_slack_blocks(s1.solution)
  let duals = p1.extract_dual_blocks(s1.solution)
  assert_eq(slacks.length(), 1)
  assert_eq(duals.length(), 1)
  // Optimal slack X = 2*I - [[1,1],[1,1]] = [[1,-1],[-1,1]]
  assert_true((slacks[0][0][0] - 1.0).abs() < 1.0e-5)
  assert_true((slacks[0][0][1] + 1.0).abs() < 1.0e-5)
  // Optimal dual Y = [[0.5, 0.5], [0.5, 0.5]] (tr(Y) = 1, <F0, Y> = 2)
  assert_true((duals[0][0][0] - 0.5).abs() < 1.0e-5)
  assert_true((duals[0][0][1] - 0.5).abs() < 1.0e-5)

  // 2. Multi-block mixed PSD (3x3) + diagonal LP (-2) with SDPLIB punctuation & lower-tri i>j
  //    min 2 x_1 + 3 x_2
  //    s.t. Block 1 (3x3 PSD): x_1 I + x_2 * [[0,1,0],[1,0,1],[0,1,0]] - [[1,0.5,0],[0.5,1,0.5],[0,0.5,1]] >= 0
  //         Block 2 (2D diag): x_1 >= 0.5, x_2 >= 0.25
  let sdpa_mixed =
    #|* Multi-block mixed PSD + diagonal LP SDPLIB format
    #|2 = mDIM
    #|2 = nBLOCK
    #|{3, -2} = bLOCKsTRUCT
    #|(2.0, 3.0)
    #|0 1 1 1 1.0
    #|0 1 2 1 0.5
    #|0 1 2 2 1.0
    #|0 1 3 2 0.5
    #|0 1 3 3 1.0
    #|0 2 1 1 0.5
    #|0 2 2 2 0.25
    #|1 1 1 1 1.0
    #|1 1 2 2 1.0
    #|1 1 3 3 1.0
    #|1 2 1 1 1.0
    #|2 1 1 2 1.0
    #|2 1 2 3 1.0
    #|2 2 2 2 1.0
  let p2 = @clarabel.parse_sdpa(sdpa_mixed)
  assert_eq(p2.cones.length(), 2)
  let s2 = p2.to_solver()
  s2.solve()
  assert_eq(s2.solution.status, @clarabel.SolverStatus::Solved)
  assert_true(
    @clarabel.verify_solution(
      p2.p,
      p2.q[:],
      p2.a,
      p2.b[:],
      p2.cones[:],
      s2.solution,
    ).is_certified,
  )
  let blocks2 = p2.extract_slack_blocks(s2.solution)
  assert_eq(blocks2.length(), 2)
  assert_eq(blocks2[0].length(), 3)
  assert_eq(blocks2[1].length(), 2)
  assert_true(s2.solution.x[0] >= 0.5 - 1.0e-6)
  assert_true(s2.solution.x[1] >= 0.25 - 1.0e-6)
}

///|
test "sdpa_c5_maxcut_exact_goemans_williamson_bound" {
  // C5 pentagon Max-Cut SDP dual in SDPA format:
  // (D) max <0.25 * L, Y> s.t. Y_ii = 1 (i=1..5), Y >= 0
  // where L = diag(2,2,2,2,2) - A(C5), so F_0 = 0.25 * L:
  //   diag = 0.5, edges (1,2),(2,3),(3,4),(4,5),(1,5) = -0.25
  // (P) min sum_{i=1}^5 x_i s.t. diag(x) - F_0 >= 0
  // Exact value = (5/2) * (1 - cos(4*pi/5)) = 5*(5+sqrt(5))/8 = 4.522542485937369
  let sdpa_c5 =
    #|" C5 Max-Cut SDP (Goemans-Williamson upper bound = 4.522542486)
    #|5 = mDIM
    #|1 = nBLOCK
    #|5 = bLOCKsTRUCT
    #|1.0 1.0 1.0 1.0 1.0
    #|0 1 1 1 0.5
    #|0 1 2 2 0.5
    #|0 1 3 3 0.5
    #|0 1 4 4 0.5
    #|0 1 5 5 0.5
    #|0 1 1 2 -0.25
    #|0 1 2 3 -0.25
    #|0 1 3 4 -0.25
    #|0 1 4 5 -0.25
    #|0 1 1 5 -0.25
    #|1 1 1 1 1.0
    #|2 1 2 2 1.0
    #|3 1 3 3 1.0
    #|4 1 4 4 1.0
    #|5 1 5 5 1.0
  let prob = @clarabel.parse_sdpa(sdpa_c5)
  let solver = prob.to_solver()
  solver.solve()
  assert_eq(solver.solution.status, @clarabel.SolverStatus::Solved)
  assert_true((solver.solution.obj_val - 4.522542485937369).abs() < 1.0e-6)
  assert_true(
    @clarabel.verify_solution(
      prob.p,
      prob.q[:],
      prob.a,
      prob.b[:],
      prob.cones[:],
      solver.solution,
    ).is_certified,
  )
}

///|
test "mps_and_sdpa_parser_error_diagnostics" {
  // Invalid MPS inputs
  let bad_mps : Array[String] = [
    "", "NAME EMPTY\nROWS\n N OBJ\nENDATA", "NAME BADSEC\nFOOBAR\nENDATA", "NAME BADSENSE\nOBJSENSE SIDEWAYS\nROWS\n N OBJ\nENDATA",
    "NAME BADSENSE2\nOBJSENSE\n  SIDEWAYS\nROWS\n N OBJ\nENDATA", "NAME BADROW\nROWS\n X R1\nENDATA",
    "NAME DUPROW\nROWS\n N R1\n L R1\nENDATA", "NAME SHORTROW\nROWS\n N\nENDATA",
    "NAME BADCOL\nROWS\n N OBJ\nCOLUMNS\n  X1 OBJ\nENDATA", "NAME UNKROWCOL\nROWS\n N OBJ\nCOLUMNS\n  X1 NOPE 1.0\nENDATA",
    "NAME BADNUM\nROWS\n N OBJ\nCOLUMNS\n  X1 OBJ notanumber\nENDATA", "NAME UNKROWRHS\nROWS\n N OBJ\nCOLUMNS\n  X1 OBJ 1.0\nRHS\n  R NOPE 1.0\nENDATA",
    "NAME SHORTRHS\nROWS\n N OBJ\nCOLUMNS\n  X1 OBJ 1.0\nRHS\n  R\nENDATA", "NAME UNKROWRNG\nROWS\n N OBJ\nCOLUMNS\n  X1 OBJ 1.0\nRANGES\n  R NOPE 1.0\nENDATA",
    "NAME SHORTRNG\nROWS\n N OBJ\nCOLUMNS\n  X1 OBJ 1.0\nRANGES\n  R\nENDATA", "NAME BADBND\nROWS\n N OBJ\nCOLUMNS\n  X1 OBJ 1.0\nBOUNDS\n  ZZ B X1 1.0\nENDATA",
    "NAME SHORTBND\nROWS\n N OBJ\nCOLUMNS\n  X1 OBJ 1.0\nBOUNDS\n  LO B\nENDATA",
    "NAME UNKVARBND\nROWS\n N OBJ\nCOLUMNS\n  X1 OBJ 1.0\nBOUNDS\n  LO B NOPE 1.0\nENDATA",
    "NAME BADQUAD\nROWS\n N OBJ\nCOLUMNS\n  X1 OBJ 1.0\nQUADOBJ\n  X1 NOPE 1.0\nENDATA",
    "NAME BADQMAT\nROWS\n N OBJ\nCOLUMNS\n  X1 OBJ 1.0\nQMATRIX\n  NOPE X1 1.0\nENDATA",
    "NAME BADOBJNAME\nOBJNAME MISSING\nROWS\n N OBJ\nCOLUMNS\n  X1 OBJ 1.0\nENDATA",
  ]
  for raw in bad_mps {
    let mut caught = false
    try {
      let _ = @clarabel.parse_mps(raw)
    } catch {
      @clarabel.SolverError::BadInputData(_) => caught = true
      _ => ()
    }
    assert_true(caught)
  }

  // Invalid SDPA inputs
  let bad_sdpa : Array[String] = [
    "", "0\n1\n1\n1.0", "1\n0\n1\n1.0", "1\n1\n0\n1.0", "1\n2\n1\n", "1\n1\n1 2\n1.0",
    "2\n1\n1\n1.0\n", "1\n1\n1\n1.0 2.0\n", "1\n1\n1\n1.0\n0 1 1 1", "1\n1\n2\n1.0\n2 1 1 1 1.0",
    "1\n1\n2\n1.0\n0 2 1 1 1.0", "1\n1\n2\n1.0\n0 1 3 1 1.0", "1\n1\n-2\n1.0\n0 1 1 2 1.0",
    "1\n1\n2\n1.0\n0 1 1 1 badfloat", "badint\n1\n1\n1.0",
  ]
  for raw in bad_sdpa {
    let mut caught = false
    try {
      let _ = @clarabel.parse_sdpa(raw)
    } catch {
      @clarabel.SolverError::BadInputData(_) => caught = true
      _ => ()
    }
    assert_true(caught)
  }
}

///|
test "real_third_party_netlib_afiro_mm_hs35_sdplib_truss1" {
  // 1. Unmodified Netlib AFIRO (SHA256: 04992b87e57e..., Gay 1985 / HiGHS: -464.7531428571)
  let afiro =
    #|NAME          AFIRO
    #|ROWS
    #| E  R09
    #| E  R10
    #| L  X05
    #| L  X21
    #| E  R12
    #| E  R13
    #| L  X17
    #| L  X18
    #| L  X19
    #| L  X20
    #| E  R19
    #| E  R20
    #| L  X27
    #| L  X44
    #| E  R22
    #| E  R23
    #| L  X40
    #| L  X41
    #| L  X42
    #| L  X43
    #| L  X45
    #| L  X46
    #| L  X47
    #| L  X48
    #| L  X49
    #| L  X50
    #| L  X51
    #| N  COST
    #|COLUMNS
    #|    X01       X48               .301   R09                -1.
    #|    X01       R10              -1.06   X05                 1.
    #|    X02       X21                -1.   R09                 1.
    #|    X02       COST               -.4
    #|    X03       X46                -1.   R09                 1.
    #|    X04       X50                 1.   R10                 1.
    #|    X06       X49               .301   R12                -1.
    #|    X06       R13              -1.06   X17                 1.
    #|    X07       X49               .313   R12                -1.
    #|    X07       R13              -1.06   X18                 1.
    #|    X08       X49               .313   R12                -1.
    #|    X08       R13               -.96   X19                 1.
    #|    X09       X49               .326   R12                -1.
    #|    X09       R13               -.86   X20                 1.
    #|    X10       X45              2.364   X17                -1.
    #|    X11       X45              2.386   X18                -1.
    #|    X12       X45              2.408   X19                -1.
    #|    X13       X45              2.429   X20                -1.
    #|    X14       X21                1.4   R12                 1.
    #|    X14       COST              -.32
    #|    X15       X47                -1.   R12                 1.
    #|    X16       X51                 1.   R13                 1.
    #|    X22       X46               .109   R19                -1.
    #|    X22       R20               -.43   X27                 1.
    #|    X23       X44                -1.   R19                 1.
    #|    X23       COST               -.6
    #|    X24       X48                -1.   R19                 1.
    #|    X25       X45                -1.   R19                 1.
    #|    X26       X50                 1.   R20                 1.
    #|    X28       X47               .109   R22               -.43
    #|    X28       R23                 1.   X40                 1.
    #|    X29       X47               .108   R22               -.43
    #|    X29       R23                 1.   X41                 1.
    #|    X30       X47               .108   R22               -.39
    #|    X30       R23                 1.   X42                 1.
    #|    X31       X47               .107   R22               -.37
    #|    X31       R23                 1.   X43                 1.
    #|    X32       X45              2.191   X40                -1.
    #|    X33       X45              2.219   X41                -1.
    #|    X34       X45              2.249   X42                -1.
    #|    X35       X45              2.279   X43                -1.
    #|    X36       X44                1.4   R23                -1.
    #|    X36       COST              -.48
    #|    X37       X49                -1.   R23                 1.
    #|    X38       X51                 1.   R22                 1.
    #|    X39       R23                 1.   COST               10.
    #|RHS
    #|    B         X50               310.   X51               300.
    #|    B         X05                80.   X17                80.
    #|    B         X27               500.   R23                44.
    #|    B         X40               500.
    #|ENDATA
  let p_af = @clarabel.parse_mps(afiro)
  assert_eq(p_af.name, "AFIRO")
  assert_eq(p_af.var_names.length(), 32)
  let s_af = p_af.to_solver()
  s_af.solve()
  assert_eq(s_af.solution.status, @clarabel.SolverStatus::Solved)
  assert_true(
    (p_af.true_objective(s_af.solution.obj_val) + 464.75314285714285).abs() <
    1.0e-5,
  )
  assert_true(
    @clarabel.verify_solution(
      p_af.p,
      p_af.q[:],
      p_af.a,
      p_af.b[:],
      p_af.cones[:],
      s_af.solution,
    ).is_certified,
  )

  // 2. Unmodified Maros-Meszaros HS35 (SHA256: 85e38f54d969..., exact optimum = 1/9)
  let hs35 =
    #|NAME          HS35
    #|ROWS
    #|  N OBJ.FUNC
    #|  G R------1
    #|COLUMNS
    #|    C------1  OBJ.FUNC  -.800000e+01   R------1  -.100000e+01
    #|    C------2  OBJ.FUNC  -.600000e+01   R------1  -.100000e+01
    #|    C------3  OBJ.FUNC  -.400000e+01   R------1  -.200000e+01
    #|RHS
    #|    RHS       OBJ.FUNC  -.900000e+01
    #|    RHS       R------1  -.300000e+01
    #|RANGES
    #|BOUNDS
    #|QUADOBJ
    #|    C------1  C------1  0.400000e+01
    #|    C------1  C------2  0.200000e+01
    #|    C------1  C------3  0.200000e+01
    #|    C------2  C------2  0.400000e+01
    #|    C------3  C------3  0.200000e+01
    #|ENDATA
  let p_hs = @clarabel.parse_mps(hs35)
  assert_eq(p_hs.name, "HS35")
  let s_hs = p_hs.to_solver()
  s_hs.solve()
  assert_eq(s_hs.solution.status, @clarabel.SolverStatus::Solved)
  assert_true(
    (p_hs.true_objective(s_hs.solution.obj_val) - 1.0 / 9.0).abs() < 1.0e-6,
  )
  assert_true(
    @clarabel.verify_solution(
      p_hs.p,
      p_hs.q[:],
      p_hs.a,
      p_hs.b[:],
      p_hs.cones[:],
      s_hs.solution,
    ).is_certified,
  )

  // 3. Unmodified SDPLIB 1.2 truss1 (SHA256: 07bfaa5beaee..., Borchers 1999: -8.999996)
  let truss1 =
    #|6 
    #|7 
    #|2 2 2 2 2 2 1 
    #|-1.0 -0.0 -2.0 -0.0 -0.0 -0.0 
    #|0 7 1 1 -1.0 
    #|1 1 2 2 -1.0 
    #|1 2 2 2 -1.0 
    #|1 3 2 2 -1.0 
    #|1 4 2 2 -1.0 
    #|1 5 2 2 -1.0 
    #|1 6 2 2 -1.0 
    #|2 2 1 2 -1.000000999999999918 
    #|2 5 1 2 -5.0e-01 
    #|2 6 1 2 3.240558000000000158e-07 
    #|3 2 1 2 -7.137334999999999900e-08 
    #|3 5 1 2 4.999998999999999416e-01 
    #|3 6 1 2 1.0 
    #|4 3 1 2 -5.000000999999999474e-01 
    #|4 4 1 2 -9.999993999999998717e-01 
    #|4 6 1 2 -3.240558000000000158e-07 
    #|5 3 1 2 -5.000002000000000058e-01 
    #|5 4 1 2 2.486843000000000082e-07 
    #|5 6 1 2 -1.0 
    #|6 1 1 1 -1.0 
    #|6 2 1 1 -1.0 
    #|6 3 1 1 -1.0 
    #|6 4 1 1 -1.0 
    #|6 5 1 1 -1.0 
    #|6 6 1 1 -1.0 
    #|6 7 1 1 1.0 
  let p_tr = @clarabel.parse_sdpa(truss1)
  assert_eq(p_tr.m_dim, 6)
  assert_eq(p_tr.n_blocks, 7)
  let s_tr = p_tr.to_solver()
  s_tr.solve()
  assert_eq(s_tr.solution.status, @clarabel.SolverStatus::Solved)
  assert_true((s_tr.solution.obj_val + 8.999996).abs() < 1.0e-4)
  assert_true(
    @clarabel.verify_solution(
      p_tr.p,
      p_tr.q[:],
      p_tr.a,
      p_tr.b[:],
      p_tr.cones[:],
      s_tr.solution,
    ).is_certified,
  )
}

///|
test "mps_ibm_fixed_column_embedded_spaces_forplan_pattern" {
  // Regression test for real Netlib `forplan.mps` IBM fixed-column embedded-space
  // row, column, RHS, RANGES, and BOUNDS identifiers (e.g., "DEDO3 1R", "BR   1 1", "RHS 1").
  let fixed_mps =
    #|NAME          FORPLAN_MINI
    #|ROWS
    #| N  OBJ 1
    #| E  DEDO3 1R
    #| E  DEDO3 2R
    #| L  CAP   1A
    #|COLUMNS
    #|    BR   1 1  OBJ 1          2.00000   DEDO3 1R        1.00000
    #|    BR   1 1  CAP   1A       1.00000
    #|    A$ 4-8 1  OBJ 1          3.00000   DEDO3 1R        1.00000
    #|    A$ 4-8 1  DEDO3 2R       1.00000   CAP   1A        2.00000
    #|    C    9 2  OBJ 1          1.00000   DEDO3 2R        1.00000
    #|RHS
    #|    RHS 1     DEDO3 1R       3.00000   DEDO3 2R        2.00000
    #|    RHS 1     CAP   1A       5.00000
    #|RANGES
    #|    RNG 1     CAP   1A       4.00000
    #|BOUNDS
    #| LO BND 1     BR   1 1       0.50000
    #| UP BND 1     A$ 4-8 1       2.00000
    #|ENDATA
  let prob = @clarabel.parse_mps(fixed_mps)
  assert_eq(prob.var_names.length(), 3)
  assert_eq(prob.var_names[0], "BR   1 1")
  assert_eq(prob.var_names[1], "A$ 4-8 1")
  assert_eq(prob.var_names[2], "C    9 2")
  let solver = prob.to_solver()
  solver.solve()
  assert_eq(solver.solution.status, @clarabel.SolverStatus::Solved)
  // BR=3, A$=0, C=2 => OBJ = 2*3 + 3*0 + 1*2 = 8.0 (CAP=3 in [1, 5], all bounds satisfied)
  assert_true(
    (prob.true_objective(solver.solution.obj_val) - 8.0).abs() < 1.0e-6,
  )
  assert_true(
    @clarabel.verify_solution(
      prob.p,
      prob.q[:],
      prob.a,
      prob.b[:],
      prob.cones[:],
      solver.solution,
    ).is_certified,
  )
}

///|
test "mps_model_transformation_invariance_and_dual_infeasible" {
  // 1. Model transformation invariance:
  //    Permuting variables, splitting duplicate entries, and positive row scaling (x100 / x0.01)
  //    must preserve exact optimal objective and certification.
  let base_qps =
    #|NAME BASE_QP
    #|ROWS
    #| N OBJ
    #| E SUM1
    #| L CAP
    #|COLUMNS
    #|  X1 OBJ 1.0 SUM1 1.0
    #|  X1 CAP 2.0
    #|  X2 OBJ -0.5 SUM1 1.0
    #|  X2 CAP 1.0
    #|RHS
    #|  R SUM1 1.0 CAP 1.6
    #|QUADOBJ
    #|  X1 X1 4.0
    #|  X1 X2 1.0
    #|  X2 X2 2.0
    #|ENDATA
  let transformed_qps =
    #|NAME TRANSFORMED_QP
    #|ROWS
    #| N OBJ
    #| L CAP
    #| E SUM1
    #|COLUMNS
    #|  X2 OBJ -0.25 OBJ -0.25
    #|  X2 SUM1 100.0 CAP 0.01
    #|  X1 OBJ 0.4 OBJ 0.6
    #|  X1 SUM1 100.0 CAP 0.02
    #|RHS
    #|  R SUM1 100.0 CAP 0.016
    #|QMATRIX
    #|  X2 X2 2.0
    #|  X2 X1 1.0
    #|  X1 X2 1.0
    #|  X1 X1 4.0
    #|ENDATA
  let p1 = @clarabel.parse_mps(base_qps)
  let s1 = p1.to_solver()
  s1.solve()
  let p2 = @clarabel.parse_mps(transformed_qps)
  let s2 = p2.to_solver()
  s2.solve()
  assert_eq(s1.solution.status, @clarabel.SolverStatus::Solved)
  assert_eq(s2.solution.status, @clarabel.SolverStatus::Solved)
  assert_true((s1.solution.obj_val - s2.solution.obj_val).abs() < 1.0e-7)
  // X1 is index 0 in p1 and index 1 in p2
  assert_true((s1.solution.x[0] - s2.solution.x[1]).abs() < 1.0e-6)
  assert_true((s1.solution.x[1] - s2.solution.x[0]).abs() < 1.0e-6)
  assert_true(
    @clarabel.verify_solution(
      p2.p,
      p2.q[:],
      p2.a,
      p2.b[:],
      p2.cones[:],
      s2.solution,
    ).is_certified,
  )

  // 2. Unbounded LP (DualInfeasible): min -x1 - x2 s.t. x1 - x2 <= 1, x1 >= 0, x2 >= 0
  //    Must be certified DualInfeasible (NEVER false Solved).
  let unb_mps =
    #|NAME UNBOUNDED_LP
    #|ROWS
    #| N OBJ
    #| L C1
    #|COLUMNS
    #|  X1 OBJ -1.0 C1 1.0
    #|  X2 OBJ -1.0 C1 -1.0
    #|RHS
    #|  R C1 1.0
    #|ENDATA
  let p_unb = @clarabel.parse_mps(unb_mps)
  let s_unb = p_unb.to_solver()
  s_unb.solve()
  assert_eq(s_unb.solution.status, @clarabel.SolverStatus::DualInfeasible)
  let cert_unb = @clarabel.verify_solution(
    p_unb.p,
    p_unb.q[:],
    p_unb.a,
    p_unb.b[:],
    p_unb.cones[:],
    s_unb.solution,
  )
  assert_true(cert_unb.is_certified)
}

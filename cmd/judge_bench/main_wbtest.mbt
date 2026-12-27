///|
test "judge_bench_eval_strict_pass_infeasible_and_json" {
  assert_eq(detect_format("model.MPS"), "mps")
  assert_eq(detect_format("model.SIF"), "mps")
  assert_eq(detect_format("prob.dat-s"), "sdpa")
  assert_eq(detect_format("case.json"), "json")
  assert_eq(detect_format("notes.txt"), "")
  assert_eq(json_escape("a\"b\\c\nd"), "a\\\"b\\\\c\\nd")
  assert_eq(json_num(@double.not_a_number), "null")

  // 1. Bounded strictly-certified QP -> PASS_STRICT
  let pb = @clarabel.ProblemBuilder::new(2)
  pb.add_quad_term(0, 0, 4.0)
  pb.add_quad_term(1, 0, 1.0)
  pb.add_quad_term(1, 1, 2.0)
  pb.set_q([1.0, 1.0][:])
  pb.add_eq_constraint([(0, 1.0), (1, 1.0)][:], 1.0)
  pb.add_box_bounds(0, Some(0.0), Some(0.7))
  pb.add_box_bounds(1, Some(0.0), Some(0.7))
  let (p, q, a, b, cones) = pb.build()
  let r1 = eval_problem(
    "smoke_qp.json",
    "json",
    p,
    q,
    a,
    b,
    cones,
    0.0,
    false,
    @clarabel.DefaultSettings::default(),
    1.0e-8,
    10.0,
    true,
  )
  assert_eq(r1.verdict, "PASS_STRICT")
  assert_true(r1.pass_tol && r1.pass_1e8 && r1.pass_1e6 && r1.kkt_1e6)
  assert_eq(r1.x_vec.length(), 2)

  // 2. Primal infeasible LP -> PRIMAL_RAY_CERT (never counted as bounded PASS!)
  let a_inf = @clarabel.CscMatrix::from_dense([[1.0], [-1.0]])
  let p_inf = @clarabel.CscMatrix::zeros(1, 1)
  let r2 = eval_problem(
    "infeas_lp.json",
    "json",
    p_inf,
    [1.0],
    a_inf,
    [-1.0, -1.0],
    [@clarabel.NonnegativeConeT(2)],
    0.0,
    false,
    @clarabel.DefaultSettings::default(),
    1.0e-8,
    10.0,
    false,
  )
  assert_eq(r2.verdict, "PRIMAL_RAY_CERT")
  assert_false(r2.pass_1e6)

  // 3. Render JSON report and verify summary bucket separation
  let out = render_json(1.0e-8, 10.0, [r1, r2], true)
  assert_true(out.contains("\"pass_strict_tol\": 1"))
  assert_true(out.contains("\"ray_cert\": 1"))
  assert_true(out.contains("\"non_pass\": 0"))
}

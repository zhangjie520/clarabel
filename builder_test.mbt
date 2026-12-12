///|
/// Unit tests for CscBuilder, CscMatrix::try_from_triplets, validate_problem,
/// and ProblemBuilder.

///|
test "builder_csc_duplicate_merge_and_drop_zeros" {
  let b = @clarabel.CscBuilder::new(4, 4)
  // Unsorted entries with duplicates, including exact cancellation at (2, 1)
  b.push(2, 1, 3.5)
  b.push(0, 3, -1.0)
  b.push(2, 1, -3.5)
  b.push(1, 0, 2.0)
  b.push(1, 0, 0.5)
  b.push(3, 3, 4.0)
  assert_eq(b.nrows(), 4)
  assert_eq(b.ncols(), 4)
  assert_eq(b.nnz_pending(), 6)

  // Default keeps structural zero at (2, 1)
  let m_keep = b.build()
  assert_eq(m_keep.nnz(), 4)
  assert_eq(m_keep.get_entry(1, 0), Some(2.5))
  assert_eq(m_keep.get_entry(2, 1), Some(0.0))
  assert_eq(m_keep.get_entry(0, 3), Some(-1.0))
  assert_eq(m_keep.get_entry(3, 3), Some(4.0))
  // Column 2 is empty
  assert_eq(m_keep.colptr[2], m_keep.colptr[3])

  // drop_zeros=true prunes cancelled (2, 1)
  let m_drop = b.build(drop_zeros=true)
  assert_eq(m_drop.nnz(), 3)
  assert_eq(m_drop.get_entry(2, 1), None)
  assert_eq(m_drop.get_entry(1, 0), Some(2.5))
}

///|
test "builder_csc_triu_filter_strict_and_sym_helpers" {
  let b = @clarabel.CscBuilder::square(3)
  b.push_triplets(
    [(0, 0, 2.0), (1, 0, 99.0), (0, 2, 1.5), (2, 1, -5.0), (2, 2, 3.0)][:],
  )
  // Non-strict build_triu filters out (1, 0) and (2, 1)
  let triu = b.build_triu()
  assert_true(triu.is_triu())
  assert_eq(triu.nnz(), 3)
  assert_eq(triu.get_entry(0, 0), Some(2.0))
  assert_eq(triu.get_entry(0, 2), Some(1.5))
  assert_eq(triu.get_entry(2, 2), Some(3.0))
  assert_eq(triu.get_entry(1, 0), None)

  // Strict build_triu rejects lower-triangular entries
  let strict_err = try {
    ignore(b.build_triu(strict=true))
    false
  } catch {
    @clarabel.SolverError::BadInputData(_) => true
    _ => false
  }
  assert_true(strict_err)

  // push_sym automatically folds lower triangle into upper triangle and sums duplicates
  let sym = @clarabel.CscBuilder::square(3)
  sym.push_sym(2, 0, 1.25)
  sym.push_sym(0, 2, 0.75)
  sym.push_triu(1, 1, 4.0)
  let sym_mat = sym.build_triu(strict=true)
  assert_true(sym_mat.is_triu())
  assert_eq(sym_mat.get_entry(0, 2), Some(2.0))
  assert_eq(sym_mat.get_entry(1, 1), Some(4.0))

  // push_triu rejects row > col immediately
  let push_triu_err = try {
    sym.push_triu(2, 1, 1.0)
    false
  } catch {
    @clarabel.SolverError::BadInputData(_) => true
    _ => false
  }
  assert_true(push_triu_err)
}

///|
test "builder_csc_block_helpers_and_bounds_errors" {
  let b = @clarabel.CscBuilder::new(5, 5)
  b.push_identity_block(0, 0, 2, scale=-2.0)
  b.push_diag(2, 2, [3.0, 4.0][:])
  b.push_dense_block(3, 0, [[0.0, 1.5], [2.5, 0.0]][:])
  let m = b.build()
  assert_eq(m.get_entry(0, 0), Some(-2.0))
  assert_eq(m.get_entry(1, 1), Some(-2.0))
  assert_eq(m.get_entry(2, 2), Some(3.0))
  assert_eq(m.get_entry(3, 3), Some(4.0))
  assert_eq(m.get_entry(3, 1), Some(1.5))
  assert_eq(m.get_entry(4, 0), Some(2.5))

  // Out-of-bounds row/col and non-finite value checks
  let oob_row = try {
    b.push(5, 0, 1.0)
    false
  } catch {
    @clarabel.SolverError::BadInputData(_) => true
    _ => false
  }
  assert_true(oob_row)

  let oob_col = try {
    b.push(0, -1, 1.0)
    false
  } catch {
    @clarabel.SolverError::BadInputData(_) => true
    _ => false
  }
  assert_true(oob_col)

  let nan_val = try {
    b.push(0, 0, @double.not_a_number)
    false
  } catch {
    @clarabel.SolverError::BadInputData(_) => true
    _ => false
  }
  assert_true(nan_val)

  let neg_dim = try {
    ignore(@clarabel.CscBuilder::new(-1, 2))
    false
  } catch {
    @clarabel.SolverError::BadInputData(_) => true
    _ => false
  }
  assert_true(neg_dim)

  // Non-square build_triu rejected
  let rect = @clarabel.CscBuilder::new(2, 3)
  let rect_triu_err = try {
    ignore(rect.build_triu())
    false
  } catch {
    @clarabel.SolverError::BadInputData(_) => true
    _ => false
  }
  assert_true(rect_triu_err)

  // CscMatrix::try_from_triplets error safety
  let t_ok = @clarabel.CscMatrix::try_from_triplets(
    2,
    2,
    [1, 0, 1][:],
    [0, 1, 0][:],
    [2.0, -3.0, 5.0][:],
  )
  assert_eq(t_ok.get_entry(1, 0), Some(7.0))
  assert_eq(t_ok.get_entry(0, 1), Some(-3.0))

  let t_bad = try {
    ignore(
      @clarabel.CscMatrix::try_from_triplets(
        2,
        2,
        [0, 3][:],
        [0, 0][:],
        [1.0, 2.0][:],
      ),
    )
    false
  } catch {
    @clarabel.SolverError::BadInputData(_) => true
    _ => false
  }
  assert_true(t_bad)
}

///|
test "validator_reports_warnings_and_rejects_bad_inputs" {
  // Full symmetric P (non-triu) + zero-dim cone + unbounded nonneg RHS triggers warnings
  let p_full = @clarabel.CscMatrix::from_dense([[4.0, 1.0], [1.0, 2.0]])
  let q = [1.0, -1.0]
  let a = @clarabel.CscMatrix::from_dense([[1.0, 1.0], [1.0, 0.0]])
  let b = [1.0, 1.0e25]
  let cones : Array[@clarabel.SupportedConeT] = [
    @clarabel.ZeroConeT(1),
    @clarabel.ZeroConeT(0),
    @clarabel.NonnegativeConeT(1),
  ]
  let report = @clarabel.validate_problem(p_full, q[:], a, b[:], cones[:])
  assert_eq(report.n_vars, 2)
  assert_eq(report.n_constraints, 2)
  assert_false(report.p_is_triu)
  assert_true(report.has_zero_dim_cone)
  assert_eq(report.cone_count, 3)
  assert_true(report.warnings.length() >= 3)

  // Reject NaN in q
  let bad_q = try {
    ignore(
      @clarabel.validate_problem(
        p_full,
        [@double.not_a_number, 0.0][:],
        a,
        b[:],
        cones[:],
      ),
    )
    false
  } catch {
    @clarabel.SolverError::BadInputData(_) => true
    _ => false
  }
  assert_true(bad_q)

  // Reject +inf in ZeroConeT RHS
  let bad_b_zero = try {
    ignore(
      @clarabel.validate_problem(
        p_full,
        q[:],
        a,
        [@double.infinity, 1.0][:],
        cones[:],
      ),
    )
    false
  } catch {
    @clarabel.SolverError::BadInputData(_) => true
    _ => false
  }
  assert_true(bad_b_zero)

  // Reject invalid PowerConeT alpha
  let bad_cone = try {
    let a3 = @clarabel.CscMatrix::zeros(3, 2)
    ignore(
      @clarabel.validate_problem(
        p_full,
        q[:],
        a3,
        [0.0, 0.0, 0.0][:],
        [@clarabel.PowerConeT(1.2)][:],
      ),
    )
    false
  } catch {
    @clarabel.SolverError::BadInputData(_) => true
    _ => false
  }
  assert_true(bad_cone)

  // Reject cone total dimension mismatch
  let bad_dim = try {
    ignore(
      @clarabel.validate_problem(
        p_full,
        q[:],
        a,
        b[:],
        [@clarabel.NonnegativeConeT(3)][:],
      ),
    )
    false
  } catch {
    @clarabel.SolverError::BadInputData(_) => true
    _ => false
  }
  assert_true(bad_dim)
}

///|
test "problem_builder_end_to_end_qp_and_socp" {
  // Build standard QP: min 0.5 x^T [[4, 1], [1, 2]] x + [1, 1]^T x
  // s.t. x0 + x1 == 1, 0 <= x0 <= 0.7, 0 <= x1 <= 0.7
  let pb = @clarabel.ProblemBuilder::new(2)
  pb.add_quad_term(0, 0, 4.0)
  pb.add_quad_term(1, 0, 1.0) // lower-triangle entry folded automatically
  pb.add_quad_term(1, 1, 2.0)
  pb.set_q([1.0, 1.0][:])
  pb.add_eq_constraint([(0, 1.0), (1, 1.0)][:], 1.0)
  pb.add_box_bounds(0, Some(0.0), Some(0.7))
  pb.add_box_bounds(1, Some(0.0), Some(0.7))
  assert_eq(pb.nvars(), 2)
  assert_eq(pb.nconstraints(), 5)

  let solver = pb.build_solver()
  solver.solve()
  assert_eq(solver.solution.status, @clarabel.SolverStatus::Solved)
  // Exact analytical solution: x = [0.3, 0.7], obj = 1.88
  assert_true((solver.solution.x[0] - 0.3).abs() <= 1.0e-7)
  assert_true((solver.solution.x[1] - 0.7).abs() <= 1.0e-7)
  assert_true((solver.solution.obj_val - 1.88).abs() <= 1.0e-7)

  // Build SOCP via add_cone_block:
  // min t  s.t.  ||(x0 - 3, x1 + 4)||_2 <= t,  x0 + x1 == 1
  // Analytical min: distance from (3, -4) to line x0 + x1 = 1 is |3 - 4 - 1| / sqrt(2) = sqrt(2)
  let socp = @clarabel.ProblemBuilder::new(3) // [x0, x1, t]
  socp.set_linear_term(2, 1.0)
  socp.add_eq_constraint([(0, 1.0), (1, 1.0)][:], 1.0)
  socp.add_cone_block(
    [[(2, -1.0)], [(0, -1.0)], [(1, -1.0)]][:],
    [0.0, -3.0, 4.0][:],
    @clarabel.SecondOrderConeT(3),
  )
  let s2 = socp.build_solver()
  s2.solve()
  assert_eq(s2.solution.status, @clarabel.SolverStatus::Solved)
  assert_true((s2.solution.obj_val - @clarabel.SQRT_2).abs() <= 1.0e-7)
  assert_true((s2.solution.x[0] - 4.0).abs() <= 1.0e-7)
  assert_true((s2.solution.x[1] - -3.0).abs() <= 1.0e-7)
}

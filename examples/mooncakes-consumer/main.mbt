///|
/// Standalone downstream consumer installing `zhangjie520/clarabel` strictly
/// from `mooncakes.io` (zero local path dependencies).

///|
fn main {
  // 1. Unmodified Maros-Meszaros HS35 (.qps) — exact optimum = 1/9 = 0.1111111111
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
  try {
    let mp = @clarabel.parse_mps(hs35)
    let _ = mp.validate()
    let solver = mp.to_solver()
    solver.solve()
    let cert = @clarabel.verify_solution(
      mp.p,
      mp.q[:],
      mp.a,
      mp.b[:],
      mp.cones[:],
      solver.solution,
    )
    let true_obj = mp.true_objective(solver.solution.obj_val)
    println(
      "[1/3] Maros-Meszaros HS35: status=" +
      solver.solution.status.to_string() +
      " iters=" +
      solver.solution.iterations.to_string() +
      " true_obj=" +
      true_obj.to_string() +
      " ref=0.1111111111 certified=" +
      cert.is_certified.to_string() +
      " raw_r_prim=" +
      cert.primal_residual_inf.to_string(),
    )
  } catch {
    e => abort("HS35 failed: " + e.to_string())
  }

  // 2. Unmodified SDPLIB 1.2 truss1 (.dat-s) — Borchers 1999 ref = -8.999996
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
  try {
    let sp = @clarabel.parse_sdpa(truss1)
    let _ = sp.validate()
    let solver = sp.to_solver()
    solver.solve()
    let cert = @clarabel.verify_solution(
      sp.p,
      sp.q[:],
      sp.a,
      sp.b[:],
      sp.cones[:],
      solver.solution,
    )
    println(
      "[2/3] SDPLIB truss1: status=" +
      solver.solution.status.to_string() +
      " iters=" +
      solver.solution.iterations.to_string() +
      " obj=" +
      solver.solution.obj_val.to_string() +
      " ref=-8.999996 certified=" +
      cert.is_certified.to_string() +
      " raw_r_dual=" +
      cert.dual_residual_inf.to_string(),
    )
  } catch {
    e => abort("truss1 failed: " + e.to_string())
  }

  // 3. Explicit Unbounded LP -> certified DualInfeasible (0 false Solved)
  let unb =
    #|NAME UNBOUNDED_CHECK
    #|ROWS
    #| N OBJ
    #| L C1
    #|COLUMNS
    #|  X1 OBJ -1.0 C1 1.0
    #|  X2 OBJ -1.0 C1 -1.0
    #|RHS
    #|  R C1 1.0
    #|ENDATA
  try {
    let up = @clarabel.parse_mps(unb)
    let solver = up.to_solver()
    solver.solve()
    let cert = @clarabel.verify_solution(
      up.p,
      up.q[:],
      up.a,
      up.b[:],
      up.cones[:],
      solver.solution,
    )
    println(
      "[3/3] Unbounded LP guard: status=" +
      solver.solution.status.to_string() +
      " farkas_certified=" +
      cert.is_certified.to_string(),
    )
  } catch {
    e => abort("unbounded check failed: " + e.to_string())
  }
}

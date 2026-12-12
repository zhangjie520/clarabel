///|
/// Problem presolver: eliminates unbounded nonnegative constraints and restores original
/// primal/dual solutions after solve.

///|
priv struct Presolver {
  keep_logical : Array[Bool]
  mfull : Int32
  infbound : Double
}

///|
fn Presolver::try_new(
  b : Array[Double],
  cones : Array[SupportedConeT],
  settings : DefaultSettings,
) -> Presolver? {
  if !settings.presolve_enable {
    return None
  }
  let infbound = get_infinity()
  let thresh = (1.0 - EPSILON * 10.0) * infbound
  let keep_logical = Array::make(b.length(), true)
  let mut mreduced = b.length()
  let mut idx = 0
  for c in cones {
    let nv = c.nvars()
    match c {
      NonnegativeConeT(_) =>
        for _ in 0..<nv {
          if b[idx] > thresh {
            keep_logical[idx] = false
            mreduced -= 1
          }
          idx += 1
        }
      _ => idx += nv
    }
  }
  if mreduced < b.length() {
    Some({ keep_logical, mfull: b.length(), infbound, })
  } else {
    None
  }
}

///|
fn Presolver::presolve(
  self : Presolver,
  a : CscMatrix,
  b : Array[Double],
  cones : Array[SupportedConeT],
) -> (CscMatrix, Array[Double], Array[SupportedConeT]) {
  let a_new = a.select_rows(self.keep_logical[:])
  let b_new : Array[Double] = []
  for i in 0..<b.length() {
    if self.keep_logical[i] {
      b_new.push(b[i])
    }
  }
  let cones_new : Array[SupportedConeT] = []
  let mut idx = 0
  for c in cones {
    let nv = c.nvars()
    match c {
      NonnegativeConeT(_) => {
        let mut nkeep = 0
        for k in 0..<nv {
          if self.keep_logical[idx + k] {
            nkeep += 1
          }
        }
        if nkeep > 0 {
          cones_new.push(NonnegativeConeT(nkeep))
        }
      }
      _ => cones_new.push(c)
    }
    idx += nv
  }
  (a_new, b_new, cones_new)
}

///|
fn Presolver::reverse_presolve(
  self : Presolver,
  sol : DefaultSolution,
  var_x : Array[Double],
  var_s : Array[Double],
  var_z : Array[Double],
) -> Unit {
  slice_copy_from(MutSlice::from_array(sol.x), MutSlice::from_array(var_x))
  let mut ctr = 0
  for i in 0..<self.mfull {
    if self.keep_logical[i] {
      sol.s[i] = var_s[ctr]
      sol.z[i] = var_z[ctr]
      ctr += 1
    } else {
      sol.s[i] = self.infbound
      sol.z[i] = 0.0
    }
  }
}

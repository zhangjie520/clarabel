///|
/// Ruiz equilibration scaling data for Clarabel problem matrices and vectors.

///|
#derive(Debug)
pub(all) struct DefaultEquilibrationData {
  d : Array[Double]
  dinv : Array[Double]
  e : Array[Double]
  einv : Array[Double]
  mut c : Double
}

///|
pub fn DefaultEquilibrationData::new(
  n : Int32,
  m : Int32,
) -> DefaultEquilibrationData {
  {
    d: Array::make(n, 1.0),
    dinv: Array::make(n, 1.0),
    e: Array::make(m, 1.0),
    einv: Array::make(m, 1.0),
    c: 1.0,
  }
}

///|
fn kkt_col_norms(
  p : CscMatrix,
  a : CscMatrix,
  norm_lhs : Array[Double],
  norm_rhs : Array[Double],
) -> Unit {
  p.col_norms_sym(norm_lhs)
  a.col_norms_no_reset(norm_lhs)
  a.row_norms(norm_rhs)
}

///|
fn scale_data_full(
  p : CscMatrix,
  a : CscMatrix,
  q : Array[Double],
  b : Array[Double],
  d : Array[Double]?,
  e : Array[Double],
) -> Unit {
  match d {
    Some(d_arr) => {
      p.lrscale(d_arr[:], d_arr[:])
      a.lrscale(e[:], d_arr[:])
      slice_hadamard(MutSlice::from_array(q), MutSlice::from_array(d_arr))
    }
    None => a.lscale(e[:])
  }
  slice_hadamard(MutSlice::from_array(b), MutSlice::from_array(e))
}

///|
fn equilibrate_problem(
  p : CscMatrix,
  q : Array[Double],
  a : CscMatrix,
  b : Array[Double],
  equil : DefaultEquilibrationData,
  cones : CompositeCone,
  settings : DefaultSettings,
) -> Unit {
  if !settings.equilibrate_enable {
    return
  }
  let d = equil.d
  let e = equil.e
  let dwork = equil.dinv
  let ework = equil.einv
  let scale_min = settings.equilibrate_min_scaling
  let scale_max = settings.equilibrate_max_scaling
  for _ in 0..<settings.equilibrate_max_iter {
    kkt_col_norms(p, a, dwork, ework)
    for i in 0..<dwork.length() {
      let v = if dwork[i] == 0.0 { 1.0 } else { 1.0 / dwork[i].sqrt() }
      dwork[i] = clip(v, scale_min / d[i], scale_max / d[i])
    }
    for i in 0..<ework.length() {
      let v = if ework[i] == 0.0 { 1.0 } else { 1.0 / ework[i].sqrt() }
      ework[i] = clip(v, scale_min / e[i], scale_max / e[i])
    }
    scale_data_full(p, a, q, b, Some(dwork), ework)
    slice_hadamard(MutSlice::from_array(d), MutSlice::from_array(dwork))
    slice_hadamard(MutSlice::from_array(e), MutSlice::from_array(ework))
    p.col_norms(dwork)
    let mean_col_norm_p = vec_mean(dwork[:])
    let inf_norm_q = vec_norm_inf(q[:])
    if mean_col_norm_p != 0.0 && inf_norm_q != 0.0 {
      let scale_cost = @cmp.maximum(inf_norm_q, mean_col_norm_p)
      let ctmp = clip(
        1.0 / scale_cost,
        scale_min / equil.c,
        scale_max / equil.c,
      )
      p.scale(ctmp)
      slice_scale(MutSlice::from_array(q), ctmp)
      equil.c *= ctmp
    }
  }
  if cones.rectify_equilibration(ework, e) {
    scale_data_full(p, a, q, b, None, ework)
    slice_hadamard(MutSlice::from_array(e), MutSlice::from_array(ework))
  }
  for i in 0..<d.length() {
    equil.dinv[i] = 1.0 / d[i]
  }
  for i in 0..<e.length() {
    equil.einv[i] = 1.0 / e[i]
  }
}

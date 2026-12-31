///|
/// Machine-checked formal verification of discrete solver safety invariants
/// via `moon prove` (Why3 + Z3 SMT solver).
///
/// Every contract below corresponds directly to an index, layout, memory-budget,
/// or loop-progress invariant in `zhangjie520/clarabel` (`cones.mbt`, `dense.mbt`,
/// `schur_kkt.mbt`, `csc.mbt`, `qdldl.mbt`, `amd.mbt`).

///|
/// 1. Triangular packed svec dimension `n * (n + 1) / 2` for an `n x n` PSD cone:
/// proves exact half-product identity and non-negativity without 32-bit overflow up to `n = 10000`.
pub fn triangular_number(
  n : Int32,
) -> Int32 where {
  proof_require: n >= 0 && n <= 10000,
  proof_ensure: result => result >= 0 && result * 2 == n * (n + 1),
} {
  let q = n / 2
  if n == 2 * q {
    q * (n + 1)
  } else {
    proof_assert n == 2 * q + 1
    n * (q + 1)
  }
}

///|
/// 2. Column-major upper-triangle svec index for `(row, col)` with `0 <= row <= col < n`:
/// proves every packed PSD entry lies strictly inside `[0, n * (n + 1) / 2)`.
pub fn svec_index(
  row : Int32,
  col : Int32,
  n : Int32,
) -> Int32 where {
  proof_require: n >= 1 && n <= 10000 && 0 <= row && row <= col && col < n,
  proof_ensure: result => 0 <= result && result * 2 < n * (n + 1),
} {
  let base = triangular_number(col)
  let upper = triangular_number(n)
  proof_assert col + 1 <= n
  proof_assert (col + 1) * (col + 2) <= n * (n + 1)
  proof_assert 2 * (base + col) < (col + 1) * (col + 2)
  proof_assert base + col < upper
  base + row
}

///|
/// 3. Strict row monotonicity of column-major svec packing:
/// within any column `col`, `r1 < r2` implies `svec(r1, col) < svec(r2, col)`.
pub fn svec_index_mono_row(
  r1 : Int32,
  r2 : Int32,
  col : Int32,
  n : Int32,
) -> Bool where {
  proof_require: n >= 1 &&
  n <= 10000 &&
  0 <= r1 &&
  r1 < r2 &&
  r2 <= col &&
  col < n,
  proof_ensure: result => result == true,
} {
  let base = triangular_number(col)
  base + r1 < base + r2
}

///|
/// 4. Strict column monotonicity of column-major svec packing:
/// across distinct columns `c1 < c2`, every entry in column `c1` strictly precedes
/// every entry in column `c2` (together with `svec_index_mono_row`, proves injectivity).
pub fn svec_index_mono_col(
  r1 : Int32,
  c1 : Int32,
  r2 : Int32,
  c2 : Int32,
  n : Int32,
) -> Bool where {
  proof_require: n >= 2 &&
  n <= 10000 &&
  0 <= r1 &&
  r1 <= c1 &&
  c1 < c2 &&
  c2 < n &&
  0 <= r2 &&
  r2 <= c2,
  proof_ensure: result => result == true,
} {
  let b1 = triangular_number(c1)
  let b2 = triangular_number(c2)
  proof_assert c1 + 1 <= c2
  proof_assert (c1 + 1) * (c1 + 2) <= c2 * (c2 + 1)
  proof_assert 2 * (b1 + c1) < (c1 + 1) * (c1 + 2)
  proof_assert 2 * (b1 + c1) < 2 * b2
  b1 + r1 < b2 + r2
}

///|
/// 5. Diagonal svec position `(k, k)` equals `triangular_number(k + 1) - 1` and is in-bounds.
pub fn svec_diagonal_index(
  k : Int32,
  n : Int32,
) -> Int32 where {
  proof_require: n >= 1 && n <= 10000 && 0 <= k && k < n,
  proof_ensure: result => {
    (result + 1) * 2 == (k + 1) * (k + 2) &&
    0 <= result &&
    result * 2 < n * (n + 1)
  },
} {
  let base = triangular_number(k)
  let idx = base + k
  proof_assert (idx + 1) * 2 == k * (k + 1) + 2 * k + 2
  proof_assert k + 1 <= n
  proof_assert (k + 1) * (k + 2) <= n * (n + 1)
  idx
}

///|
/// 6. PSD matrix dimension never exceeds its packed triangular svec length (`d <= d*(d+1)/2`).
pub fn psd_dim_le_svec_len(
  d : Int32,
) -> Bool where {
  proof_require: d >= 0 && d <= 10000,
  proof_ensure: result => result == true,
} {
  let m = triangular_number(d)
  proof_assert 2 * d <= d * (d + 1)
  d <= m
}

///|
/// 7. Column-major dense matrix linear offset `col * nrows + row`:
/// proves zero out-of-bounds access and overflow safety for `nrows, ncols <= 16384`.
pub fn dense_col_major_index(
  row : Int32,
  col : Int32,
  nrows : Int32,
  ncols : Int32,
) -> Int32 where {
  proof_require: nrows >= 1 &&
  ncols >= 1 &&
  nrows <= 16384 &&
  ncols <= 16384 &&
  0 <= row &&
  row < nrows &&
  0 <= col &&
  col < ncols,
  proof_ensure: result => 0 <= result && result < nrows * ncols,
} {
  col * nrows + row
}

///|
/// 8. Lower-triangle symmetric Schur complement index (`add_schur_lower` in `schur_kkt.mbt`):
/// proves strict bounds `[0, n * n)` without integer overflow.
pub fn schur_lower_index(
  i : Int32,
  j : Int32,
  n : Int32,
) -> Int32 where {
  proof_require: n >= 1 && n <= 16384 && 0 <= i && i < n && 0 <= j && j < n,
  proof_ensure: result => 0 <= result && result < n * n,
} {
  if i >= j {
    j * n + i
  } else {
    i * n + j
  }
}

///|
/// 9. Exact symmetry of lower-triangle Schur complement indexing: `idx(i, j) == idx(j, i)`.
pub fn schur_lower_index_symmetric(
  i : Int32,
  j : Int32,
  n : Int32,
) -> Bool where {
  proof_require: n >= 1 && n <= 16384 && 0 <= i && i < n && 0 <= j && j < n,
  proof_ensure: result => result == true,
} {
  let ij = if i >= j { j * n + i } else { i * n + j }
  let ji = if j >= i { i * n + j } else { j * n + i }
  ij == ji
}

///|
/// 10. Int64 Dual-Schur memory budget computation (`8 * (n*n + n*m0 + m0*m0)`):
/// proves non-negativity and overflow-free 64-bit byte accounting up to `n, m0 <= 10000`.
pub fn schur_mem_budget_bytes(
  n : Int64,
  m0 : Int64,
) -> Int64 where {
  proof_require: n >= 0L && n <= 10000L && m0 >= 0L && m0 <= 10000L,
  proof_ensure: result => result >= 0L && result >= 8L * n * n,
} {
  let n2 = n * n
  let nm = n * m0
  let m2 = m0 * m0
  proof_assert n2 >= 0L && nm >= 0L && m2 >= 0L
  8L * (n2 + nm + m2)
}

///|
/// 11. CSC column slice length `col_end - col_start` when `0 <= col_start <= col_end <= nnz`:
/// proves every column slice has non-negative count and stays within `nzval[0..<nnz]`.
pub fn csc_col_nnz(
  col_start : Int32,
  col_end : Int32,
  nnz : Int32,
) -> Int32 where {
  proof_require: nnz >= 0 &&
  0 <= col_start &&
  col_start <= col_end &&
  col_end <= nnz,
  proof_ensure: result => result >= 0 && col_start + result == col_end,
} {
  col_end - col_start
}

///|
/// 12. Sequential composite cone offset partition `[offset, offset + dim)` inside `[0, total_m]`.
pub fn cone_partition_end(
  offset : Int32,
  dim : Int32,
  total_m : Int32,
) -> Int32 where {
  proof_require: 0 <= offset &&
  offset <= total_m &&
  0 <= dim &&
  dim <= total_m - offset,
  proof_ensure: result => offset <= result && result <= total_m,
} {
  offset + dim
}

///|
/// 13. L1-cache tile endpoint `min(start + block_size, limit)` for blocked Cholesky/GEMM loops:
/// overflow-free Int32 guard proving strict forward progress (`start < result`) and `result <= limit`.
pub fn tile_end_clamped(
  start : Int32,
  block_size : Int32,
  limit : Int32,
) -> Int32 where {
  proof_require: 0 <= start && start < limit && block_size > 0,
  proof_ensure: result => start < result && result <= limit,
} {
  if block_size >= limit - start {
    limit
  } else {
    start + block_size
  }
}

///|
/// 14. Supernodal LDL^T panel width clamping (`qdldl.mbt`):
/// guarantees every supernode width lies strictly in `[1, max_width]`.
pub fn supernode_width_clamped(
  raw_width : Int32,
  max_width : Int32,
) -> Int32 where {
  proof_require: max_width >= 1,
  proof_ensure: result => 1 <= result && result <= max_width,
} {
  if raw_width < 1 {
    1
  } else if raw_width > max_width {
    max_width
  } else {
    raw_width
  }
}

///|
/// 15. Quotient-Graph AMD degree bucket clamping (`amd.mbt`):
/// guarantees every degree bucket lookup lies strictly in `[0, n - 1]`.
pub fn amd_degree_bucket_clamped(
  deg : Int32,
  n : Int32,
) -> Int32 where {
  proof_require: n >= 1,
  proof_ensure: result => 0 <= result && result < n,
} {
  if deg < 0 {
    0
  } else if deg >= n {
    n - 1
  } else {
    deg
  }
}

///|
/// Pure-MoonBit Clarabel conic interior-point solver package.
///
/// Supports LP, QP, SOCP, Exponential Cone, 3D Power Cone, Generalized Power Cone,
/// and Semidefinite (PSD Triangle) optimization in standard conic form:
///
///   minimize   (1/2) x^T P x + q^T x
///   subject to A x + s = b,   s in K
///
/// Core entry points:
/// - `CscMatrix::new` / `CscMatrix::from_dense` / `CscMatrix::new_from_triplets`
/// - `SupportedConeT` (`ZeroConeT`, `NonnegativeConeT`, `SecondOrderConeT`,
///   `ExponentialConeT`, `PowerConeT`, `GenPowerConeT`, `PSDTriangleConeT`)
/// - `DefaultSettings::default`
/// - `DefaultSolver::new` / `DefaultSolver::solve`
/// - `DefaultSolver::from_json_str` / `DefaultSolver::to_json_str`

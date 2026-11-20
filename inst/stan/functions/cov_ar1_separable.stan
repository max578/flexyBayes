// The separable AR1 x AR1 residual with no nugget on one complete grid of
// n1 x n2 plots: V = D (A1 (x) A2) D, with A_n(rho) the AR1 correlation
// rho^|i - j| among n positions and D = diag(d1) (x) diag(d2) the plots'
// standard deviations. The residuals are an n2 x n1 matrix E, one column
// per level of the first factor, so the second factor runs fastest.

// The AR1 precision Q_n(rho), the inverse of A_n(rho), times X, with
// n = rows(X). Q is tridiagonal: (1 + rho^2) / (1 - rho^2) on the diagonal
// except 1 / (1 - rho^2) at both ends, and -rho / (1 - rho^2) beside it.
matrix fb_ar1_precision_times(matrix X, real rho) {
  int n = rows(X);
  if (n == 1) {
    return X;
  }
  matrix[n, cols(X)] out;
  real c = 1 / (1 - square(rho));
  out[1] = c * (X[1] - rho * X[2]);
  for (k in 2:(n - 1)) {
    out[k] = c * ((1 + square(rho)) * X[k] - rho * (X[k - 1] + X[k + 1]));
  }
  out[n] = c * (X[n] - rho * X[n - 1]);
  return out;
}

// The normal log density of E under V. log|V| is in closed form, with
// log|A_n(rho)| = (n - 1) log(1 - rho^2), and the quadratic form
// vec(F)' (A1 (x) A2)^-1 vec(F) = sum((Q2 F) .* (F Q1)), F = E scaled by D,
// is O(n1 n2).
real fb_ar1_separable_lpdf(matrix E, vector d1, vector d2, real rho1,
                           real rho2) {
  int n2 = rows(E);
  int n1 = cols(E);
  matrix[n2, n1] F = diag_pre_multiply(inv(d2), diag_post_multiply(E, inv(d1)));
  real log_det = 2 * n2 * sum(log(d1)) + 2 * n1 * sum(log(d2))
                 + n2 * (n1 - 1) * log1m(square(rho1))
                 + n1 * (n2 - 1) * log1m(square(rho2));
  real q = sum(fb_ar1_precision_times(F, rho2)
               .* fb_ar1_precision_times(F', rho1)');
  return -0.5 * (n1 * n2 * log(2 * pi()) + log_det + q);
}

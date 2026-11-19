// ar1(f): the first-order autoregressive correlation rho^|i - j| among the
// n levels of f, in their order. This is its exact Cholesky factor: the
// first column holds rho^(i - 1), and every later column j holds
// sqrt(1 - rho^2) rho^(i - j) on and below the diagonal.
matrix fb_ar1_factor(real rho, int n) {
  matrix[n, n] L = rep_matrix(0, n, n);
  real s = sqrt(1 - square(rho));
  for (i in 1:n) {
    L[i, 1] = pow(rho, i - 1);
    for (j in 2:i) {
      L[i, j] = s * pow(rho, i - j);
    }
  }
  return L;
}

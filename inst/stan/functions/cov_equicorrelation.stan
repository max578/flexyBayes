// cor(f):g and corh(f):g: one correlation rho shared by every pair of the
// w levels of f. The correlation matrix is (1 - rho) I + rho J, positive
// definite for -1 / (w - 1) < rho < 1, and this is its Cholesky factor.
matrix fb_equicor_factor(real rho, int w) {
  return cholesky_decompose(add_diag(rep_matrix(rho, w, w), 1 - rho));
}

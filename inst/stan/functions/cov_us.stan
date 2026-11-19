// us(f):g: an unstructured covariance among the levels of f, written as
// one standard deviation per level and the Cholesky factor of their
// correlation matrix. The term's outer Cholesky factor is diag(sd) * L.
matrix fb_us_factor(vector sd, matrix L) {
  return diag_pre_multiply(sd, L);
}

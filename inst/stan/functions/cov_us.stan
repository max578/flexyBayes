// us(f):g and corgh(f):g: an unstructured covariance among the levels of
// f, written as one standard deviation per level and the Cholesky factor
// of their correlation matrix. The term's outer Cholesky factor is
// diag(sd) * L.
matrix fb_us_factor(vector sd, matrix L) {
  return diag_pre_multiply(sd, L);
}
// chol(f):g, the same covariance G = diag(sd) L L' diag(sd) reported as
// ASReml reports its Cholesky parameterisation, G = U D U' with U unit
// lower triangular and D diagonal. The factor diag(sd) L has diagonal
// sd .* diagonal(L), so U is that factor with each column divided by its
// diagonal entry and D is the square of the diagonal.
matrix fb_chol_unit_factor(vector sd, matrix L) {
  return diag_post_multiply(diag_pre_multiply(sd, L), inv(sd .* diagonal(L)));
}
vector fb_chol_diagonal(vector sd, matrix L) {
  return square(sd .* diagonal(L));
}

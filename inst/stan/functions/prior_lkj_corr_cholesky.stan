// LKJ prior with shape eta on the Cholesky factor L of a correlation
// matrix. Stan's lkj_corr_cholesky_lpdf includes the LKJ normalising
// constant when it is called as an _lpdf, so the density integrates to one
// over the Cholesky factors of the correlation matrices of L's dimension.
real fb_lkj_corr_cholesky_lpdf(matrix L, real eta) {
  return lkj_corr_cholesky_lpdf(L | eta);
}

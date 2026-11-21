// chol(f, k):g with k below w - 1: G = U D U' among the w levels of f, with
// U unit lower triangular whose entries below the diagonal are zero outside
// its first k sub-diagonals, and D diagonal. The band entries are read by
// row, then by column, as ASReml lists them: U[2, 1], then for each later
// row a the entries U[a, b] with a - k <= b < a. The term's outer Cholesky
// factor is U diag(sqrt(D)).
matrix fb_chol_banded_unit(vector band, int w, int k) {
  matrix[w, w] U = identity_matrix(w);
  int pos = 1;
  for (a in 2:w) {
    for (b in max(1, a - k):(a - 1)) {
      U[a, b] = band[pos];
      pos += 1;
    }
  }
  return U;
}

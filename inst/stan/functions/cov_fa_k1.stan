// fa K1: fa(f, k):g and rr(f, k):g over a plain genotype factor g. Requires
// module fa_core.
//
// Kernel K1 (fa_marg_*): the scores and the specific effects are integrated
// out, one multivariate normal per genotype,
//   y_g ~ N(mu_g, Z_g G Z_g' + D_g),
// where Z_g maps the rows of genotype g to their environments and D_g is the
// diagonal residual variance of those rows. mu holds every other term of the
// linear predictor. The rows of genotype g are
//   idx[start[g] : (start[g] + len[g] - 1)],
// in any order, so the data need not be sorted; env[i] is the environment of
// row i. A genotype level with no rows (len[g] = 0) is allowed. Missing
// genotype-environment cells need nothing beyond the rows that are present.
//
// K1 is evaluated through cell statistics, exactly. The rows of genotype g in
// environment e form a cell c; they share u_ge, and their residuals are
// independent. With precisions 1 / d_i, the cell precision A_c = sum 1 / d_i
// and the precision-weighted mean rbar_c = sum(r_i / d_i) / A_c, r = y - mu,
// the rows' density factorises as
//   prod_i N(r_i | u_ge, d_i) = N(rbar_c | u_ge, 1 / A_c) * h_c,
//   log h_c = -1/2 [(m_c - 1) log(2 pi) + sum log d_i + log A_c + SS_c],
//   SS_c = sum (r_i - rbar_c)^2 / d_i,
// and h_c does not involve u. So, with E the environments of g's cells,
//   log p(y_g) = log N(rbar | 0, G[E, E] + diag(1 ./ A)) + sum_c log h_c,
// and u_g given y_g depends on the data only through rbar. Each genotype
// costs one Cholesky factor of size (environments of g) instead of (rows of
// g). Cells are found by environment number, not from runs of rows, so the
// rows of a genotype may come in any order and cannot be mis-grouped.

// Log density of the rows ix of one genotype, r[ix] ~ N(0, Z G Z' + diag(d[ix])),
// from its cell statistics (see the K1 comment at the top). Internal to K1.
real fa_marg_one(vector r, vector d, matrix G, array[] int env, array[] int ix) {
  int p = rows(G);
  int m = size(ix);
  array[m] int ev = env[ix];
  int nc = fa_n_cells(ev, p);
  array[nc] int ce = fa_cell_env(ev, p);
  array[m] int cell = fa_cell_of(ev, ce, p);
  vector[m] rg = r[ix];
  vector[m] dg = d[ix];
  matrix[nc, 2] st = fa_cell_stats(rg, dg, cell, nc);
  real ssw = 0;
  for (i in 1:m) {
    ssw += square(rg[i] - st[cell[i], 2]) / dg[i];
  }
  return multi_normal_cholesky_lpdf(col(st, 2) | rep_vector(0, nc),
                                    cholesky_decompose(add_diag(G[ce, ce], inv(col(st, 1)))))
         - 0.5 * ((m - nc) * log(2 * pi()) + sum(log(dg)) + sum(log(col(st, 1))) + ssw);
}

// K1: log density of all rows, the factor-analytic effect integrated out per
// genotype. Normalised (the 2 * pi constants are included).
real fa_marg_lpdf(vector y, vector mu, vector sigma, matrix Lambda, vector psi,
                  data array[] int env, data array[] int idx, data array[] int start,
                  data array[] int len, data vector wt, data vector kv) {
  int N = rows(y);
  int p = rows(Lambda);
  matrix[p, p] G;
  vector[N] r;
  vector[N] d;
  real lp = 0;
  fa_marg_check(y, mu, sigma, Lambda, psi, env, idx, start, len, wt, kv);
  G = fa_build_G(Lambda, psi);
  r = y - mu;
  d = square(sigma) ./ wt + kv;
  for (g in 1:size(start)) {
    if (len[g] > 0) {
      lp += fa_marg_one(r, d, G, env, idx[start[g]:(start[g] + len[g] - 1)]);
    }
  }
  return lp;
}

// K1 per-genotype log likelihood, for loo. Element g is the log density of
// all rows of genotype g; the elements sum to fa_marg_lpdf. Given mu (which
// carries every other term, including other random effects), the likelihood
// factorises by genotype, not by row: the rows of one genotype share u_g and
// are dependent, so a pointwise log likelihood by row would be wrong and
// leave-one-out is leave-one-genotype-out. A genotype with no rows gets 0.
vector fa_marg_loglik_gen(vector y, vector mu, vector sigma, matrix Lambda, vector psi,
                          data array[] int env, data array[] int idx, data array[] int start,
                          data array[] int len, data vector wt, data vector kv) {
  int N = rows(y);
  int p = rows(Lambda);
  int n = size(start);
  matrix[p, p] G;
  vector[N] r;
  vector[N] d;
  vector[n] ll = rep_vector(0, n);
  fa_marg_check(y, mu, sigma, Lambda, psi, env, idx, start, len, wt, kv);
  G = fa_build_G(Lambda, psi);
  r = y - mu;
  d = square(sigma) ./ wt + kv;
  for (g in 1:n) {
    if (len[g] > 0) {
      ll[g] = fa_marg_one(r, d, G, env, idx[start[g]:(start[g] + len[g] - 1)]);
    }
  }
  return ll;
}

// K1 conditional means at the given parameters, one row per genotype:
// columns 1..k hold E[f_g | y_g] and columns (k + 1)..(k + p) hold
// E[u_g | y_g] = G Z_g' (Z_g G Z_g' + D_g)^{-1} (y_g - mu_g), for all p
// environments, including those in which genotype g has no rows. A genotype
// with no rows gets its prior mean, 0. The scores follow the orientation of
// Lambda: rotating Lambda by R rotates the score columns by R. Computed from
// the cell statistics: Z_g' (Z_g G Z_g' + D_g)^{-1} r_g equals
// (G[E, E] + diag(1 ./ A))^{-1} rbar placed in the environments E.
matrix fa_marg_cond_mean(vector y, vector mu, vector sigma, matrix Lambda, vector psi,
                         data array[] int env, data array[] int idx, data array[] int start,
                         data array[] int len, data vector wt, data vector kv) {
  int N = rows(y);
  int p = rows(Lambda);
  int k = cols(Lambda);
  int n = size(start);
  matrix[p, p] G;
  vector[N] r;
  vector[N] d;
  matrix[n, k + p] out = rep_matrix(0, n, k + p);
  fa_marg_check(y, mu, sigma, Lambda, psi, env, idx, start, len, wt, kv);
  G = fa_build_G(Lambda, psi);
  r = y - mu;
  d = square(sigma) ./ wt + kv;
  for (g in 1:n) {
    if (len[g] > 0) {
      array[len[g]] int ix = idx[start[g]:(start[g] + len[g] - 1)];
      array[len[g]] int ev = env[ix];
      int nc = fa_n_cells(ev, p);
      array[nc] int ce = fa_cell_env(ev, p);
      array[len[g]] int cell = fa_cell_of(ev, ce, p);
      matrix[nc, 2] st = fa_cell_stats(r[ix], d[ix], cell, nc);
      vector[p] za = fa_cell_solve(G, ce, col(st, 1), col(st, 2));
      vector[k] fm = Lambda' * za;
      vector[p] um = Lambda * fm;
      if (rows(psi) > 0) {
        um += square(psi) .* za;
      }
      out[g, 1:k] = fm';
      out[g, (k + 1):(k + p)] = um';
    }
  }
  return out;
}

// K1 one joint draw of (f_g, u_g) from their conditional distribution given
// y_g at the given parameters, same layout as fa_marg_cond_mean. The draw uses
// conditioning by simulation (Matheron's rule): draw f*, delta* and the
// residual from the prior, form the simulated rows r*, and correct with the
// same kriging weights as the mean,
//   (f, delta) = (f*, delta*) + Cov((f, delta), y_g) Sigma_g^{-1} (r_g - r*).
// No factorisation of the conditional covariance is needed, so the draw is
// exact also when that covariance is singular (rr, or a zero specific SD).
// Since (f, delta) given y_g depends on y_g only through the cell means, the
// data simulated are the cell means, rbar* = u*[E] + N(0, diag(1 ./ A)), and
// the correction is (f, delta) += (Lambda', diag(psi^2)) za with
// za = (G[E, E] + diag(1 ./ A))^{-1} (rbar - rbar*) placed in E.
matrix fa_marg_cond_rng(vector y, vector mu, vector sigma, matrix Lambda, vector psi,
                        data array[] int env, data array[] int idx, data array[] int start,
                        data array[] int len, data vector wt, data vector kv) {
  int N = rows(y);
  int p = rows(Lambda);
  int k = cols(Lambda);
  int n = size(start);
  matrix[p, p] G;
  vector[N] r;
  vector[N] d;
  matrix[n, k + p] out;
  fa_marg_check(y, mu, sigma, Lambda, psi, env, idx, start, len, wt, kv);
  G = fa_build_G(Lambda, psi);
  r = y - mu;
  d = square(sigma) ./ wt + kv;
  for (g in 1:n) {
    vector[k] fs = to_vector(normal_rng(rep_vector(0, k), 1));
    vector[p] ds = rep_vector(0, p);
    if (rows(psi) > 0) {
      ds = psi .* to_vector(normal_rng(rep_vector(0, p), 1));
    }
    if (len[g] > 0) {
      array[len[g]] int ix = idx[start[g]:(start[g] + len[g] - 1)];
      array[len[g]] int ev = env[ix];
      int nc = fa_n_cells(ev, p);
      array[nc] int ce = fa_cell_env(ev, p);
      array[len[g]] int cell = fa_cell_of(ev, ce, p);
      matrix[nc, 2] st = fa_cell_stats(r[ix], d[ix], cell, nc);
      vector[p] us = Lambda * fs + ds;
      vector[nc] rbs = us[ce] + sqrt(inv(col(st, 1))) .* to_vector(normal_rng(rep_vector(0, nc), 1));
      vector[p] za = fa_cell_solve(G, ce, col(st, 1), col(st, 2) - rbs);
      fs += Lambda' * za;
      if (rows(psi) > 0) {
        ds += square(psi) .* za;
      }
    }
    out[g, 1:k] = fs';
    out[g, (k + 1):(k + p)] = (Lambda * fs + ds)';
  }
  return out;
}

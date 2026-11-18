// fa K2: fa(f, k):vm(g, K) over a known relationship matrix K. Requires module
// fa_core.
//
// Kernel K2 with the scores integrated out: fa(env, k):vm(gen, K), K known (n x n).
//   vec(U) ~ N(0, G (x) K),  G = Lambda * Lambda' + diag(psi^2),
//   y_i = mu_i + U[gen_i, env_i] + e_i,  e_i ~ N(0, sigma[i]^2 / wt[i]).
// sigma is per row and must be constant within an environment.
// Both forms return the same normalised log density of y. They differ in cost and in
// the designs they accept.
//
// Form A (fa_k2m_eig_lpdf): every genotype in every environment, with the summed
// weight of a cell the same for all genotypes of an environment. The rows reduce
// to weighted cell means Rbar (n x p) with noise variance 1 / A_e, A_e = w_e / sigma_e^2,
// and a within-cell term that does not involve U. With K = QK diag(dK) QK',
// the rows of QK' Rbar are independent, row i ~ N_p(0, dK[i] G + diag(1 ./ A)).
//
// Form B (fa_k2m_wb_lpdf): any design. With r_e the residuals of environment e scaled
// by sqrt(wt), H_e = W_e^{1/2} Z_e LK (LK LK' = K) and the scores F = LK Zf,
// vec(Zf) ~ N(0, I),
//   r = M vec(Zf) + N(0, B),  M_e = Lambda[e, ]' (x) H_e,  B_e = psi_e^2 H_e H_e' + sigma_e^2 I.
// B_e = V_e diag(dd) V_e' + sigma_e^2 (I - V_e V_e'), dd = psi_e^2 s_e + sigma_e^2, from the
// eigenbasis H_e H_e' = V_e diag(s_e) V_e' (see form B below). Woodbury on M gives one Cholesky factor of size n k.
// Data per environment: Q_e = V_e' H_e (m_e x n) and Rres_e = H_e' H_e - Q_e' Q_e (n x n).

// Rejects unless form A applies: every (genotype, environment) cell has rows, and the
// summed weight of the cells of an environment is the same for all genotypes.
void fa_k2m_eig_check(int n, int p, data array[] int gen, data array[] int env,
                      data vector wt) {
  matrix[n, p] w = rep_matrix(0, n, p);
  for (i in 1:size(gen)) {
    w[gen[i], env[i]] += wt[i];
  }
  for (e in 1:p) {
    for (g in 1:n) {
      if (w[g, e] <= 0) {
        reject("fa_k2m_eig: genotype ", g, " has no rows in environment ", e);
      }
      if (abs(w[g, e] - w[1, e]) > 1e-12 * w[1, e]) {
        reject("fa_k2m_eig: the summed weight of the cells of environment ", e,
               " differs between genotypes");
      }
    }
  }
}

// Form A. QK (n x n) and dK are the eigenvectors and eigenvalues of K.
real fa_k2m_eig_lpdf(vector y, vector mu, vector sigma, matrix Lambda, vector psi,
                     data array[] int gen, data array[] int env, data matrix QK,
                     data vector dK, data vector wt) {
  int N = rows(y);
  int p = rows(Lambda);
  int n = rows(QK);
  matrix[p, p] G = fa_build_G(Lambda, psi);
  matrix[n, p] w = rep_matrix(0, n, p);
  matrix[n, p] S = rep_matrix(0, n, p);
  vector[p] s2 = rep_vector(-1, p);
  vector[N] r = y - mu;
  matrix[n, p] Rbar;
  matrix[n, p] Yt;
  vector[p] inv_A;
  real ssw = 0;
  real lp;
  for (i in 1:N) {
    if (s2[env[i]] < 0) {
      s2[env[i]] = square(sigma[i]);
    } else if (square(sigma[i]) != s2[env[i]]) {
      reject("fa_k2m_eig: sigma varies within environment ", env[i]);
    }
    w[gen[i], env[i]] += wt[i];
    S[gen[i], env[i]] += wt[i] * r[i];
  }
  Rbar = S ./ w;
  for (i in 1:N) {
    ssw += wt[i] * square(r[i] - Rbar[gen[i], env[i]]) / s2[env[i]];
  }
  for (e in 1:p) {
    inv_A[e] = s2[e] / w[1, e];
  }
  // within-cell part: -1/2 [(N - n p) log(2 pi) + sum log d_i + sum_c log A_c + SS]
  lp = -0.5 * ((N - n * p) * log(2 * pi()) + sum(log(s2[env])) - sum(log(wt))
               - n * sum(log(inv_A)) + ssw);
  Yt = QK' * Rbar;
  for (i in 1:n) {
    lp += multi_normal_cholesky_lpdf(Yt[i]' | rep_vector(0, p),
                                     cholesky_decompose(add_diag(dK[i] * G, inv_A)));
  }
  return lp;
}

// Form B. The rows of environment e are idx[start[e] : (start[e] + len[e] - 1)],
// in any order. With A_e = W_e^{1/2} Z_e K Z_e' W_e^{1/2} = V_e diag(s_e) V_e',
// computed once from the data and keeping the m[e] eigenvalues above a relative
// tolerance, V holds the eigenvectors of environment e in its rows
// start[e] .. start[e] + len[e] - 1, in the order of those rows of idx, and in
// columns 1..m[e]; s[e, 1:m[e]] holds the eigenvalues. H (N x n) holds sqrt(wt) times
// the row of LK of each row's genotype, in the same row positions as V. Q stacks Q_e in
// its rows qstart[e] .. qstart[e] + m[e] - 1. A psi of length 0 gives rr.
real fa_k2m_wb_lpdf(vector y, vector mu, vector sigma, matrix Lambda, vector psi,
                    data array[] int idx, data array[] int start, data array[] int len,
                    data array[] int m, data matrix V, data matrix s, data vector wt,
                    data matrix H, data matrix Q, data array[] int qstart,
                    data array[] matrix Rres) {
  int N = rows(y);
  int p = rows(Lambda);
  int k = cols(Lambda);
  int n = cols(H);
  matrix[n * k, n * k] C = diag_matrix(rep_vector(1, n * k));
  vector[n * k] b = rep_vector(0, n * k);
  real quad = 0;
  real logdet = 0;
  matrix[n * k, n * k] LC;
  for (e in 1:p) {
    if (len[e] > 0) {
      array[len[e]] int ix = idx[start[e]:(start[e] + len[e] - 1)];
      int me = m[e];
      real s2 = square(sigma[ix[1]]);
      matrix[len[e], me] Ve = V[start[e]:(start[e] + len[e] - 1), 1:me];
      matrix[me, n] Qe = Q[qstart[e]:(qstart[e] + me - 1)];
      vector[len[e]] r;
      vector[me] t;
      vector[me] dd;
      vector[n] z;
      matrix[n, n] Pe;
      if (max(sigma[ix]) != min(sigma[ix])) {
        reject("fa_k2m_wb: sigma varies within environment ", e);
      }
      r = (y[ix] - mu[ix]) .* sqrt(wt[ix]);
      t = Ve' * r;
      if (rows(psi) > 0) {
        dd = square(psi[e]) * s[e, 1:me]' + s2;
      } else {
        dd = rep_vector(s2, me);
      }
      quad += dot_self(t ./ sqrt(dd)) + (dot_self(r) - dot_self(t)) / s2;
      logdet += sum(log(dd)) + (len[e] - me) * log(s2);
      z = Qe' * (t ./ dd) + (H[start[e]:(start[e] + len[e] - 1)]' * r - Qe' * t) / s2;
      Pe = crossprod(diag_pre_multiply(inv_sqrt(dd), Qe)) + Rres[e] / s2;
      for (j in 1:k) {
        int o1 = (j - 1) * n;
        b[(o1 + 1):(o1 + n)] += Lambda[e, j] * z;
        for (j2 in 1:k) {
          int o2 = (j2 - 1) * n;
          C[(o1 + 1):(o1 + n), (o2 + 1):(o2 + n)] += (Lambda[e, j] * Lambda[e, j2]) * Pe;
        }
      }
    }
  }
  LC = cholesky_decompose(C);
  quad -= dot_self(mdivide_left_tri_low(LC, b));
  logdet += 2 * sum(log(diagonal(LC)));
  return -0.5 * (N * log(2 * pi()) + logdet + quad) + 0.5 * sum(log(wt));
}

// K2 conditional effects, on the form-B data, for any design (form-A fits
// read them too). With w = Var(y)^{-1} (y - mu), the weighted residuals of
// environment e scaled by sqrt(wt), and z_e = H_e' w_e (one column of Zw,
// n x p), Cov(U[, e], y_e') = G[e, e'] LK H_e'' and Cov(F[, j], y_e') =
// Lambda[e', j] LK H_e'', so
//   E[U | y] = LK Zw G,  E[F | y] = LK Zw Lambda.
// Var(y)^{-1} is applied by Woodbury on M, as in fa_k2m_wb_lpdf: with
// C a = b, the weighted residuals less M a, w_e = B_e^{-1} (r_e - H_e v_e),
// v_e = A Lambda[e, ]', A the n x k matrix of a, and
// H_e' B_e^{-1} H_e = P_e, so z_e = (H_e' B_e^{-1} r_e) - P_e v_e.

// Zw (n x p) for the residuals r = y - mu, not yet scaled by sqrt(wt).
matrix fa_k2m_wb_zw(vector r, vector sigma, matrix Lambda, vector psi,
                    data array[] int idx, data array[] int start, data array[] int len,
                    data array[] int m, data matrix V, data matrix s, data vector wt,
                    data matrix H, data matrix Q, data array[] int qstart,
                    data array[] matrix Rres) {
  int p = rows(Lambda);
  int k = cols(Lambda);
  int n = cols(H);
  matrix[n * k, n * k] C = diag_matrix(rep_vector(1, n * k));
  vector[n * k] b = rep_vector(0, n * k);
  matrix[n, p] Zw = rep_matrix(0, n, p);
  vector[n * k] a;
  matrix[n, k] A;
  for (e in 1:p) {
    if (len[e] > 0) {
      array[len[e]] int ix = idx[start[e]:(start[e] + len[e] - 1)];
      int me = m[e];
      real s2 = square(sigma[ix[1]]);
      matrix[len[e], me] Ve = V[start[e]:(start[e] + len[e] - 1), 1:me];
      matrix[me, n] Qe = Q[qstart[e]:(qstart[e] + me - 1)];
      vector[len[e]] re;
      vector[me] t;
      vector[me] dd;
      matrix[n, n] Pe;
      if (max(sigma[ix]) != min(sigma[ix])) {
        reject("fa_k2m_wb_zw: sigma varies within environment ", e);
      }
      re = r[ix] .* sqrt(wt[ix]);
      t = Ve' * re;
      if (rows(psi) > 0) {
        dd = square(psi[e]) * s[e, 1:me]' + s2;
      } else {
        dd = rep_vector(s2, me);
      }
      Zw[, e] = Qe' * (t ./ dd) + (H[start[e]:(start[e] + len[e] - 1)]' * re - Qe' * t) / s2;
      Pe = crossprod(diag_pre_multiply(inv_sqrt(dd), Qe)) + Rres[e] / s2;
      for (j in 1:k) {
        int o1 = (j - 1) * n;
        b[(o1 + 1):(o1 + n)] += Lambda[e, j] * Zw[, e];
        for (j2 in 1:k) {
          int o2 = (j2 - 1) * n;
          C[(o1 + 1):(o1 + n), (o2 + 1):(o2 + n)] += (Lambda[e, j] * Lambda[e, j2]) * Pe;
        }
      }
    }
  }
  a = mdivide_left_spd(C, b);
  A = to_matrix(a, n, k);
  for (e in 1:p) {
    if (len[e] > 0) {
      array[len[e]] int ix = idx[start[e]:(start[e] + len[e] - 1)];
      int me = m[e];
      real s2 = square(sigma[ix[1]]);
      matrix[me, n] Qe = Q[qstart[e]:(qstart[e] + me - 1)];
      vector[n] v = A * Lambda[e]';
      vector[me] dd;
      if (rows(psi) > 0) {
        dd = square(psi[e]) * s[e, 1:me]' + s2;
      } else {
        dd = rep_vector(s2, me);
      }
      Zw[, e] -= Qe' * ((Qe * v) ./ dd) + Rres[e] * v / s2;
    }
  }
  return Zw;
}

// K2 conditional means at the given parameters, one row per genotype:
// columns 1..k hold E[F | y] and columns (k + 1)..(k + p) hold E[U | y],
// in every environment, including those in which a genotype has no rows.
// LK is the lower Cholesky factor of K that built H. The scores follow the
// orientation of Lambda.
matrix fa_k2m_cond_mean(vector y, vector mu, vector sigma, matrix Lambda, vector psi,
                        data array[] int idx, data array[] int start, data array[] int len,
                        data array[] int m, data matrix V, data matrix s, data vector wt,
                        data matrix H, data matrix Q, data array[] int qstart,
                        data array[] matrix Rres, data matrix LK) {
  matrix[rows(LK), rows(Lambda)] LZ = LK * fa_k2m_wb_zw(y - mu, sigma, Lambda, psi, idx, start,
                                                        len, m, V, s, wt, H, Q, qstart, Rres);
  return append_col(LZ * Lambda, LZ * fa_build_G(Lambda, psi));
}

// K2 one joint draw of (F, U) from their conditional distribution given y,
// same layout as fa_k2m_cond_mean, by conditioning on simulation (Matheron's
// rule): F* = LK Zf, Delta*[, e] = psi_e LK Zd[, e] (Zf, Zd standard normal),
// U* = F* Lambda' + Delta*, rows simulated as y*_i - mu_i = U*[gen_i, env_i]
// + sigma_i / sqrt(wt_i) eps_i (read through H, whose row i is sqrt(wt_i)
// times row gen_i of LK), and the correction with Zw* of (y - y*):
// F = F* + LK Zw* Lambda, Delta = Delta* + LK Zw* diag(psi^2).
matrix fa_k2m_cond_rng(vector y, vector mu, vector sigma, matrix Lambda, vector psi,
                       data array[] int idx, data array[] int start, data array[] int len,
                       data array[] int m, data matrix V, data matrix s, data vector wt,
                       data matrix H, data matrix Q, data array[] int qstart,
                       data array[] matrix Rres, data matrix LK) {
  int N = rows(y);
  int p = rows(Lambda);
  int k = cols(Lambda);
  int n = rows(LK);
  matrix[n, k] Zf = to_matrix(normal_rng(rep_vector(0, n * k), 1), n, k);
  matrix[n, p] Zd = rep_matrix(0, n, p);
  matrix[n, p] Wd;
  vector[N] rs = rep_vector(0, N);
  matrix[n, p] LZ;
  matrix[n, k] Fs;
  matrix[n, p] Ds;
  if (rows(psi) > 0) {
    Zd = to_matrix(normal_rng(rep_vector(0, n * p), 1), n, p);
  }
  Wd = Zf * Lambda';
  if (rows(psi) > 0) {
    Wd += diag_post_multiply(Zd, psi);
  }
  for (e in 1:p) {
    if (len[e] > 0) {
      array[len[e]] int ix = idx[start[e]:(start[e] + len[e] - 1)];
      vector[len[e]] sw = sqrt(wt[ix]);
      rs[ix] = (H[start[e]:(start[e] + len[e] - 1)] * Wd[, e]) ./ sw
               + sigma[ix] ./ sw .* to_vector(normal_rng(rep_vector(0, len[e]), 1));
    }
  }
  LZ = LK * fa_k2m_wb_zw(y - mu - rs, sigma, Lambda, psi, idx, start, len, m, V, s, wt, H, Q,
                         qstart, Rres);
  Fs = LK * Zf + LZ * Lambda;
  if (rows(psi) > 0) {
    Ds = LK * diag_post_multiply(Zd, psi) + diag_post_multiply(LZ, square(psi));
  } else {
    Ds = rep_matrix(0, n, p);
  }
  return append_col(Fs, Fs * Lambda' + Ds);
}

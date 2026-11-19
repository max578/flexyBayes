// fa core: the factor-analytic covariance shared by kernels K1 and K2 (modules
// fa_k1 and fa_k2 require it).
//
// Model. For genotype g and environment e (p environments, k factors),
//   u_ge = sum_j Lambda[e, j] * f_gj + delta_ge,
//   f_g ~ N(0, I_k),  delta_ge ~ N(0, psi[e]^2),
// so Var(u_g) = G = Lambda * Lambda' + diag(psi^2). Lambda (p x k) has no zero
// pattern and no sign constraint. It is identified only up to
// Lambda -> Lambda * R with R orthogonal (k x k); G, the correlations, the
// effects u and the K1 log densities are invariant under that map, and the K2
// density, which conditions on the scores F, under (Lambda, F) -> (Lambda * R,
// F * R). The loadings are rotated after sampling, outside Stan.
// rr: a psi of length 0 means no specific effects, so G = Lambda * Lambda'.
//
// Residual. Row i has variance sigma[i]^2 / wt[i] + kv[i]. sigma is the
// residual SD of the row (one per environment, or one per any row group), wt a
// known precision weight (1 when there is none) and kv a known variance added
// to it (0 when there is none).

// G = Lambda * Lambda' + diag(psi^2); a psi of length 0 gives G = Lambda * Lambda'.
// (Not named fa_G, so that a host program may name its generated G fa_G.)
matrix fa_build_G(matrix Lambda, vector psi) {
  if (rows(psi) == 0) {
    return tcrossprod(Lambda);
  }
  if (rows(psi) != rows(Lambda)) {
    reject("fa_build_G: psi has length ", rows(psi), "; it must be 0 (rr) or rows(Lambda) = ",
           rows(Lambda));
  }
  return add_diag(tcrossprod(Lambda), square(psi));
}

// Rejects unless the index sets idx[start[g] : (start[g] + len[g] - 1)] use
// every one of the N rows exactly once.
void fa_check_index_sets(int N, data array[] int idx, data array[] int start,
                         data array[] int len) {
  array[N] int seen = rep_array(0, N);
  array[N] int pos = rep_array(0, N);
  if (size(idx) != N) {
    reject("fa kernel: idx has ", size(idx), " entries for ", N, " rows");
  }
  if (size(start) != size(len)) {
    reject("fa kernel: start has ", size(start), " entries and len has ", size(len));
  }
  for (g in 1:size(start)) {
    if (len[g] < 0) {
      reject("fa kernel: len[", g, "] is negative");
    }
    if (len[g] > 0) {
      if (start[g] < 1 || start[g] + len[g] - 1 > N) {
        reject("fa kernel: the index set of group ", g, " runs outside 1..", N);
      }
      for (j in start[g]:(start[g] + len[g] - 1)) {
        pos[j] += 1;
      }
    }
  }
  for (i in 1:N) {
    if (idx[i] < 1 || idx[i] > N) {
      reject("fa kernel: idx[", i, "] = ", idx[i], " is not a row number");
    }
    seen[idx[i]] += 1;
  }
  for (i in 1:N) {
    if (pos[i] != 1) {
      reject("fa kernel: position ", i, " of idx belongs to ", pos[i],
             " index sets; each position must belong to exactly one");
    }
    if (seen[i] != 1) {
      reject("fa kernel: row ", i, " appears ", seen[i], " times in idx");
    }
  }
}

// Size checks shared by the K1 functions.
void fa_marg_check(vector y, vector mu, vector sigma, matrix Lambda, vector psi,
                   data array[] int env, data array[] int idx, data array[] int start,
                   data array[] int len, data vector wt, data vector kv) {
  int N = rows(y);
  if (rows(mu) != N || rows(sigma) != N || size(env) != N || rows(wt) != N
      || rows(kv) != N) {
    reject("fa_marg: y, mu, sigma, env, wt and kv must each have one entry per row (",
           N, ")");
  }
  if (rows(psi) != 0 && rows(psi) != rows(Lambda)) {
    reject("fa_marg: psi has length ", rows(psi), "; it must be 0 (rr) or rows(Lambda) = ",
           rows(Lambda));
  }
  fa_check_index_sets(N, idx, start, len);
}

// Cells of one genotype, internal to K1. ev holds the environment of each of
// the genotype's rows, in any order. fa_n_cells() counts the environments
// present, fa_cell_env() lists them in increasing order (the cell order), and
// fa_cell_of() gives the cell number of each row.
int fa_n_cells(array[] int ev, int p) {
  array[p] int seen = rep_array(0, p);
  for (i in 1:size(ev)) {
    seen[ev[i]] = 1;
  }
  return sum(seen);
}

array[] int fa_cell_env(array[] int ev, int p) {
  array[p] int seen = rep_array(0, p);
  int nc = fa_n_cells(ev, p);
  array[nc] int ce = rep_array(0, nc);
  int c = 0;
  for (i in 1:size(ev)) {
    seen[ev[i]] = 1;
  }
  for (e in 1:p) {
    if (seen[e] == 1) {
      c += 1;
      ce[c] = e;
    }
  }
  return ce;
}

array[] int fa_cell_of(array[] int ev, array[] int ce, int p) {
  array[p] int cell_of_env = rep_array(0, p);
  array[size(ev)] int out;
  for (c in 1:size(ce)) {
    cell_of_env[ce[c]] = c;
  }
  for (i in 1:size(ev)) {
    out[i] = cell_of_env[ev[i]];
  }
  return out;
}

// Sufficient statistics of the cells, internal to K1. r and d are the
// residuals and residual variances of one genotype's rows, cell[i] the cell of
// row i. Column 1: the cell precision A_c = sum 1 / d_i. Column 2: the
// precision-weighted cell mean rbar_c = sum(r_i / d_i) / A_c.
matrix fa_cell_stats(vector r, vector d, array[] int cell, int nc) {
  vector[nc] A = rep_vector(0, nc);
  vector[nc] S = rep_vector(0, nc);
  for (i in 1:rows(r)) {
    A[cell[i]] += 1 / d[i];
    S[cell[i]] += r[i] / d[i];
  }
  return append_col(A, S ./ A);
}

// (G[ce, ce] + diag(1 ./ A))^{-1} b, placed in the cells' environments of a
// vector of length rows(G), zero elsewhere. Internal to K1. This is
// Z_g' Sigma_g^{-1} r_g of the row-level formula when b = rbar.
vector fa_cell_solve(matrix G, array[] int ce, vector A, vector b) {
  matrix[size(ce), size(ce)] L = cholesky_decompose(add_diag(G[ce, ce], inv(A)));
  vector[rows(G)] za = rep_vector(0, rows(G));
  za[ce] = mdivide_right_tri_low(mdivide_left_tri_low(L, b)', L)';
  return za;
}

// The specific SDs of every level of f: psi_free at the levels in `free`,
// zero at the levels `zero =` names. np = 0 for rr() gives a psi of length 0.
vector fa_psi_full(vector psi_free, array[] int free, int np) {
  vector[np] out = rep_vector(0, np);
  out[free] = psi_free;
  return out;
}

// The correlations of G above the diagonal, column by column.
vector fa_cor_upper(matrix G, int ncor) {
  int p = rows(G);
  vector[ncor] out;
  int c = 0;
  for (j in 2:p) {
    for (i in 1:(j - 1)) {
      c += 1;
      out[c] = G[i, j] / sqrt(G[i, i] * G[j, j]);
    }
  }
  return out;
}

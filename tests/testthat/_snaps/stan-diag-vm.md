# the diagonal program is written as recorded

    Code
      cat(program, sep = "\n")
    Output
      // flexyBayes native Stan program, IR schema 1
      functions {
        // module gaussian 1
        // Gaussian family, identity link: the response given the linear predictor
        // and the residual standard deviation.
        real fb_gaussian_lpdf(vector y, vector eta, real sigma) {
          return normal_lpdf(y | eta, sigma);
        }
        // module id 1
        // id(): independent effects with one standard deviation, written
        // non-centred. The standardised effects z carry the density, and the
        // effects are sd * z.
        real fb_id_lpdf(vector z) {
          return std_normal_lpdf(z);
        }
        
        vector fb_id_effects(vector z, real sd) {
          return sd * z;
        }
      }
      data {
        int<lower=1> N;
        vector[N] y;
        int<lower=0> K;
        matrix[N, K] X;
        int<lower=1> W_1;
        int<lower=1> J_1;
        int<lower=0, upper=N> M_1;
        array[M_1] int<lower=1, upper=N> obs_1;
        array[M_1] int<lower=1, upper=W_1 * J_1> idx_1;
        int<lower=1> J_2;
        array[N] int<lower=1, upper=J_2> idx_2;
      }
      parameters {
        vector[K] b;
        real<lower=0> sigma;
        vector<lower=0>[W_1] sd_1;
        vector[W_1 * J_1] z_1;
        real<lower=0> sd_2;
        vector[J_2] z_2;
      }
      transformed parameters {
        vector[W_1 * J_1] u_1 = to_vector(diag_pre_multiply(sd_1, to_matrix(z_1, W_1, J_1)));
        vector[J_2] u_2 = fb_id_effects(z_2, sd_2);
      }
      model {
        vector[N] eta = X * b;
        eta[obs_1] += u_1[idx_1];
        eta += u_2[idx_2];
        target += normal_lpdf(b | 0, 7.5);
        target += lognormal_lpdf(sigma | 0, 0.6);
        target += lognormal_lpdf(sd_1 | 0, 0.6);
        target += std_normal_lpdf(z_1);
        target += lognormal_lpdf(sd_2 | 0, 0.6);
        target += fb_id_lpdf(z_2);
        target += fb_gaussian_lpdf(y | eta, sigma);
      }

# the vm program is written as recorded, and vm + ide are two terms

    Code
      cat(program, sep = "\n")
    Output
      // flexyBayes native Stan program, IR schema 1
      functions {
        // module gaussian 1
        // Gaussian family, identity link: the response given the linear predictor
        // and the residual standard deviation.
        real fb_gaussian_lpdf(vector y, vector eta, real sigma) {
          return normal_lpdf(y | eta, sigma);
        }
        // module id 1
        // id(): independent effects with one standard deviation, written
        // non-centred. The standardised effects z carry the density, and the
        // effects are sd * z.
        real fb_id_lpdf(vector z) {
          return std_normal_lpdf(z);
        }
        
        vector fb_id_effects(vector z, real sd) {
          return sd * z;
        }
      }
      data {
        int<lower=1> N;
        vector[N] y;
        int<lower=0> K;
        matrix[N, K] X;
        int<lower=1> J_1;
        array[N] int<lower=1, upper=J_1> idx_1;
        cholesky_factor_cov[J_1] LK_1;
        int<lower=1> J_2;
        array[N] int<lower=1, upper=J_2> idx_2;
      }
      parameters {
        vector[K] b;
        real<lower=0> sigma;
        real<lower=0> sd_1;
        vector[J_1] z_1;
        real<lower=0> sd_2;
        vector[J_2] z_2;
      }
      transformed parameters {
        vector[J_1] u_1 = sd_1 * (LK_1 * z_1);
        vector[J_2] u_2 = fb_id_effects(z_2, sd_2);
      }
      model {
        vector[N] eta = X * b;
        eta += u_1[idx_1];
        eta += u_2[idx_2];
        target += normal_lpdf(b | 0, 7.5);
        target += lognormal_lpdf(sigma | 0, 0.6);
        target += lognormal_lpdf(sd_1 | 0, 0.6);
        target += std_normal_lpdf(z_1);
        target += lognormal_lpdf(sd_2 | 0, 0.6);
        target += fb_id_lpdf(z_2);
        target += fb_gaussian_lpdf(y | eta, sigma);
      }


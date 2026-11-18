# the random-intercept program is written as recorded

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
      }
      parameters {
        vector[K] b;
        real<lower=0> sigma;
        real<lower=0> sd_1;
        vector[J_1] z_1;
      }
      transformed parameters {
        vector[J_1] u_1 = fb_id_effects(z_1, sd_1);
      }
      model {
        vector[N] eta = X * b;
        eta += u_1[idx_1];
        target += normal_lpdf(b | 0, 100);
        target += lognormal_lpdf(sigma | 0, 1);
        target += lognormal_lpdf(sd_1 | 0, 1);
        target += fb_id_lpdf(z_1);
        target += fb_gaussian_lpdf(y | eta, sigma);
      }


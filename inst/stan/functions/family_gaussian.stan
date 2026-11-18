// Gaussian family, identity link: the response given the linear predictor
// and the residual standard deviation.
real fb_gaussian_lpdf(vector y, vector eta, real sigma) {
  return normal_lpdf(y | eta, sigma);
}

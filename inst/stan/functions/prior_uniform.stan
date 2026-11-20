// Uniform prior on the interval (a, b): the density 1 / (b - a) on the
// interval and zero outside it, so it integrates to one.
real fb_uniform_lpdf(real x, real a, real b) {
  if (x < a || x > b) {
    return negative_infinity();
  }
  return -log(b - a);
}

// The same prior on each element of a vector.
real fb_uniform_lpdf(vector x, real a, real b) {
  if (min(x) < a || max(x) > b) {
    return negative_infinity();
  }
  return -rows(x) * log(b - a);
}

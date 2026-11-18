// Half-normal prior on a standard deviation: the zero-centred normal
// density folded onto the positive half line, so it integrates to one.
real fb_half_normal_lpdf(real x, real scale) {
  return normal_lpdf(x | 0, scale) + log2();
}

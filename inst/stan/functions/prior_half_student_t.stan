// Half-Student-t prior on a scale: the zero-centred Student-t density
// folded onto the positive half line, so it integrates to one.
real fb_half_student_t_lpdf(real x, real nu, real scale) {
  return student_t_lpdf(x | nu, 0, scale) + log2();
}

// The same prior on each element of a vector of scales.
real fb_half_student_t_lpdf(vector x, real nu, real scale) {
  return student_t_lpdf(x | nu, 0, scale) + rows(x) * log2();
}

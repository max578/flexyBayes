// id(): independent effects with one standard deviation, written
// non-centred. The standardised effects z carry the density, and the
// effects are sd * z.
real fb_id_lpdf(vector z) {
  return std_normal_lpdf(z);
}

vector fb_id_effects(vector z, real sd) {
  return sd * z;
}

/* The J/psi mass in the AL1 potential through the C interface. */
#include <math.h>
#include <stdio.h>

#include "qs.h"

int main(void) {
  /* model, quark, antiquark, L, S, level */
  const double m = qs_meson_mass("{\"family\":\"AL1\"}", 'c', 'c', 0, 1, 0);
  if (isnan(m)) {
    fprintf(stderr, "%s\n", qs_last_error());
    return 1;
  }
  printf("qs %s: J/psi %.4f GeV\n", qs_version(), m);
  return 0;
}

#include "../../src/solve/rankwidth_tripartite.h"
#include "dlx4sop/simd.h"

#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static long double sample(uint64_t *state) {
  *state = *state * UINT64_C(6364136223846793005) + 1;
  return (long double)(int32_t)(*state >> 48) / 32768 - 1;
}

int main(int argc, char **argv) {
  if ((argc != 5 && argc != 6) || (strcmp(argv[1], "double") && strcmp(argv[1], "long-double"))) {
    fprintf(stderr, "usage: %s double|long-double LOG2_SIDE CROSSOVER ITERATIONS [LOG2_INNER]\n",
            argv[0]);
    return EXIT_FAILURE;
  }
  const unsigned dim = (unsigned)strtoul(argv[2], NULL, 10);
  const size_t crossover = strtoul(argv[3], NULL, 10);
  const unsigned iterations = (unsigned)strtoul(argv[4], NULL, 10);
  const unsigned inner_dim = argc == 6 ? (unsigned)strtoul(argv[5], NULL, 10) : dim;
  if (dim < 5 || dim > 12 || !iterations || inner_dim < dim || inner_dim > 12 ||
      (crossover && (crossover < 2 || (crossover & (crossover - 1))))) {
    return EXIT_FAILURE;
  }
  const size_t side = (size_t)1 << dim, inner = (size_t)1 << inner_dim;
  const size_t leaf = crossover && side >= crossover ? crossover / 2 : 0;
  rw_tripartite_t plan = {.dim = {dim + inner_dim, dim + inner_dim, 2 * dim},
                          .p_ab = inner_dim,
                          .p_ac = dim,
                          .p_bc = dim,
                          .gamma_re = 1};
  const bool f64 = !strcmp(argv[1], "double");
  const size_t elem_size = f64 ? sizeof(double) : sizeof(long double);
  const qsop_simd_vtable_t *simd = qsop_simd_resolve(QSOP_SIMD_KERNEL_AUTO);
  int status = EXIT_FAILURE;
  void *p[6] = {0};
  uint64_t seed = 1, vectorized_ops = 0;
  for (size_t i = 0; i < 6; i++) {
    const size_t cells = side * (i < 4 ? inner : side);
    p[i] = malloc(cells * elem_size);
    if (!p[i]) {
      goto cleanup;
    }
    if (i < 4) {
      for (size_t j = 0; j < cells; j++) {
        if (f64) {
          ((double *)p[i])[j] = (double)sample(&seed);
        } else {
          ((long double *)p[i])[j] = sample(&seed);
        }
      }
    }
  }
  for (unsigned i = 0; i < iterations; i++) {
    uint64_t ns, ops;
    plan.strassen_leaf = leaf;
    if (f64) {
      ops = rw_tripartite_contract_f64(&plan, p[0], p[1], p[2], p[3], p[4], p[5], NULL, &ns, simd,
                                       &vectorized_ops);
    } else {
      ops = rw_tripartite_contract_l(&plan, p[0], p[1], p[2], p[3], p[4], p[5], NULL, &ns);
    }
    if (!ops) {
      goto cleanup;
    }
    const long double checksum = f64 ? (long double)((double *)p[4])[0] : ((long double *)p[4])[0];
    printf("%s,%zu,%zu,%zu,%" PRIu64 ",%.9Lg\n", argv[1], side, inner, leaf, ns, checksum);
  }
  status = EXIT_SUCCESS;
cleanup:
  for (size_t i = 0; i < 6; i++) {
    free(p[i]);
  }
  return status;
}

#include "dlx4sop/qsop_solve.h"

int main(void) {
  qsop_error_t error = {0};
  qsop_instance_t *qsop = NULL;
  qsop_rankwidth_decomposition_t *decomposition = NULL;
  qsop_result_t *result = NULL;
  /* Skip decomposition diagnostics so the timeout measures the count-table solve. */
  const bool ok = qsop_parse_file(stdin, "<stdin>", &qsop, &error) &&
                  qsop_rankwidth_decomposition_generate(qsop, QSOP_RANKWIDTH_GENERATOR_LEFT_DEEP,
                                                        &decomposition, &error) &&
                  qsop_solve_rankwidth_mode_trace_stats(qsop, decomposition, qsop->nvars,
                                                        QSOP_RANKWIDTH_SOLVE_COUNT_TABLE, &result,
                                                        NULL, NULL, &error) &&
                  qsop_result_write_residue_vector(stdout, result, &error);
  if (!ok) {
    fprintf(stderr, "%s\n", error.message);
  }
  qsop_result_free(result);
  qsop_rankwidth_decomposition_free(decomposition);
  qsop_free(qsop);
  return ok ? 0 : 1;
}

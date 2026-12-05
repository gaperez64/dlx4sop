#ifndef DLX4SOP_COST_H
#define DLX4SOP_COST_H

#include "rankwidth_internal.h"

typedef struct {
  uint64_t ns, peak_bytes, work;
} qsop_cost_t;

#define RW_BEST_OPTIONAL_BUDGET_CAP_NS UINT64_C(5000000000)
#define BRANCH_RANKWIDTH_DELEGATE_MAX_WIDTH 12U

typedef enum {
  QSOP_BUDGET_IMPLICIT_BEST,
  QSOP_BUDGET_EXPLICIT_BEST,
  QSOP_BUDGET_DISPATCH_BEST,
  QSOP_BUDGET_PROBE,
  QSOP_BUDGET_EXACT_RETRY,
  QSOP_BUDGET_HALF,
} qsop_budget_policy_t;

/* The forecast, cap, and allowance share units. Probe allowances convert ns to work. */
uint64_t qsop_search_budget(qsop_budget_policy_t policy, uint64_t forecast);
#define QSOP_EXACT_RETRY_WORKSPACE_BYTES (8U * 1024U * 1024U)
qsop_cost_t qsop_cost_exact_retry_base(const qsop_instance_t *qsop);
uint64_t qsop_cost_exact_retry_scan_work(const qsop_instance_t *qsop);
uint64_t qsop_cost_exact_retry_conversion_work(uint64_t modulus, uint64_t scan_work);
uint64_t qsop_cost_exact_retry_proof_work(uint32_t occupied, uint64_t order, uint64_t scan_work);
bool qsop_exact_retry_reserve(qsop_work_budget_t *budget, uint64_t *bytes_left, qsop_cost_t cost,
                              uint64_t workspace_cap, qsop_error_t *error);
uint64_t exact_retry_work_budget(const qsop_instance_t *qsop, const qsop_solve_stats_t *floating);

qsop_branch_policy_t branch_policy_normalize(const qsop_branch_policy_t *in);
qsop_branch_policy_t branch_single_policy_normalize(const qsop_branch_policy_t *in);
uint64_t treewidth_table_forecast(uint32_t width, uint32_t r);
qsop_cost_t qsop_cost_treewidth(const qsop_branch_policy_t *policy, bool usable, uint32_t width,
                                uint64_t dp_work);
uint64_t qsop_cost_qpf_term_bound(uint64_t modulus, uint32_t magic);
uint64_t qsop_cost_qpf_ns(const qsop_branch_policy_t *policy, bool affordable, uint64_t term_sum);
qsop_cost_t qsop_cost_treewidth_retry(const qsop_instance_t *qsop,
                                      const qsop_branch_policy_t *policy, uint32_t width,
                                      uint64_t dp_work, bool full_solve);
typedef enum {
  QSOP_COUNT_COST_DISPATCH,
  QSOP_COUNT_COST_RETRY,
  QSOP_COUNT_COST_BEST_AUTO,
  QSOP_COUNT_COST_BEST_PAIR,
} qsop_count_cost_t;

qsop_cost_t qsop_cost_rankwidth_count(const qsop_branch_policy_t *policy,
                                      const qsop_instance_t *qsop,
                                      const rw_decomposition_score_t *score,
                                      qsop_count_cost_t mode);
uint64_t qsop_cost_count_table_bytes(const qsop_instance_t *qsop, uint64_t entries);
uint64_t branch_rankwidth_single_cost_ns(const qsop_branch_policy_t *policy, uint64_t solve_ns,
                                         uint64_t plan_ns);
qsop_cost_t qsop_cost_rankwidth_single(const qsop_branch_policy_t *policy,
                                       const rw_decomposition_score_t *score, uint64_t plan_ns,
                                       uint32_t width_cap, uint64_t wide_budget_ns);
uint64_t branch_rankwidth_preprobe_estimate_ns(const qsop_branch_policy_t *policy, uint32_t nvars,
                                               uint32_t prefix_cut_rank, uint64_t table_r_factor);
uint64_t branch_oum_forecast_ns(uint32_t nvars, uint32_t k);
uint64_t rankwidth_probe_estimate_ns(const qsop_branch_policy_t *policy, uint32_t nvars);
uint64_t branch_rankwidth_probe_work(const qsop_branch_policy_t *policy, uint32_t nvars);

int compare_decomposition_scores(rw_decomposition_score_t left, rw_decomposition_score_t right);
uint64_t best_budget_forecast(rw_decomposition_score_t balanced,
                              rw_decomposition_score_t left_deep);
uint64_t generator_estimated_ns(const qsop_instance_t *qsop, qsop_rankwidth_generator_t generator);
uint64_t dispatch_candidate_budget_ns(const qsop_instance_t *qsop,
                                      qsop_rankwidth_generator_t generator);
uint64_t sparse_treewidth_estimated_ns(const qsop_instance_t *qsop);
uint64_t qsop_cost_exact_generator_scoring_ns(const qsop_instance_t *qsop);
uint64_t best_extra_estimate_ns(const qsop_instance_t *qsop, qsop_rankwidth_generator_t generator);
qsop_work_budget_t qsop_cost_work_budget(uint64_t estimated_ns);
qsop_cost_t qsop_cost_exact_component(uint32_t size);

#endif

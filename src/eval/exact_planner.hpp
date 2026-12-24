#pragma once

#include <utility>

#include "exact_types.hpp"
#include "exact_compiled_math_lowering.hpp"
#include "exact_transition_lowering.hpp"
#include "exact_outcome_planning.hpp"
#include "exact_expr_canonicalization.hpp"
#include "exact_kernel_planning.hpp"
#include "exact_compiled_math_finalize.hpp"
#include "compiled_integral_planning.hpp"

namespace accumulatr::eval {
namespace detail {

inline ExactVariantBuildState initialize_exact_variant_plan(
    runtime::ExactEvaluationProgram program,
    const std::size_t n_outcome_codes,
    ExactComplexityMetrics *complexity_metrics = nullptr,
    const std::vector<semantic::Index> &first_competitors = {}) {
  ExactVariantBuildState build;
  build.program = std::move(program);
  build.complexity_metrics = complexity_metrics;
  compile_exact_support_context(&build);
  compile_program_source_runtime_fields(&build);
  analyze_aggregate_pool_transition_safety(&build);
  compile_source_kernels(&build);
  compile_exact_expr_kernels(&build);
  compile_shared_trigger_state_table(&build);
  compile_exact_outcome_transition_scenarios(&build, n_outcome_codes, first_competitors);
  return build;
}

inline ExactVariantPlan finish_exact_variant_plan(ExactVariantBuildState build,
    std::shared_ptr<const runtime::ExactEvaluationProgram> geometry = {}) {
  compiled_math_plan_root_executions(&build.compiled_math);
  compile_source_product_execution_programs(&build);
  compile_source_node_programs(&build);
  compile_cumulative_integral_dependencies(&build);
  for (semantic::Index i = 0; i < build.program.layout.n_leaves; ++i) {
    build.compiled_math.time_sources.push_back(compile_source_product_kernel_program(&build, i, 0));
  }
  compile_source_program_cache_slots(&build.compiled_math);
  finalize_compiled_math_time_slots(&build.compiled_math);
  validate_compiled_source_program_references(build.compiled_math);
  exact_complexity_finalize(&build);
  compiled_math_release_planning_fields(&build.compiled_math);

  return finalize_exact_variant_plan(std::move(build), std::move(geometry));
}

inline ExactVariantPlan make_exact_variant_plan(
    runtime::ExactEvaluationProgram program,
    const std::vector<semantic::OutcomeSpec> &outcomes,
    const std::size_t n_outcome_codes,
    ExactComplexityMetrics *complexity_metrics = nullptr) {
  std::vector<semantic::Index> first_competitors;
  auto canonical = ExactExprCanonicalizer(program).run(first_competitors);
  auto build = initialize_exact_variant_plan(std::move(canonical), n_outcome_codes,
                                             complexity_metrics, first_competitors);
  build.no_response = compile_terminal_no_response_plan(build, outcomes);
  // Later ranks use the original competitors retained in the model geometry.
  build.compiled_outcomes = compile_exact_outcome_plans(&build, first_competitors.empty()
      ? build.program.outcome_competitor_expr_roots : first_competitors);
  compile_finite_response_distribution_roots(&build);
  auto plan = finish_exact_variant_plan(std::move(build));
  // Compile integral reductions for the original offsets, then omit silent
  // states from all race evaluations. Their weights enter missing mass once.
  const auto &silent = plan.no_response.silent_states;
  if (!silent.empty()) {
    auto &states = plan.trigger_state_table.states;
    auto next = silent.begin();
    auto out = states.begin();
    for (const auto &state : states) {
      if (next != silent.end() && state.shared_started_offset == next->shared_started_offset)
        ++next;
      else
        *out++ = state;
    }
    states.erase(out, states.end());
  }
  return plan;
}

} // namespace detail
} // namespace accumulatr::eval

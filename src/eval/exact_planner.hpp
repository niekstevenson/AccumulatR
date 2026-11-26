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
    ExactComplexityMetrics *complexity_metrics = nullptr) {
  ExactVariantBuildState build;
  build.program = std::move(program);
  build.complexity_metrics = complexity_metrics;
  canonicalize_exact_evaluation_program_expressions(&build.program);
  compile_exact_support_context(&build);
  compile_program_source_runtime_fields(&build);
  analyze_aggregate_pool_transition_safety(&build);
  compile_source_kernels(&build);
  compile_exact_expr_kernels(&build);
  compile_shared_trigger_state_table(&build);
  compile_exact_outcome_transition_scenarios(&build, n_outcome_codes);
  return build;
}

inline ExactVariantPlan finish_exact_variant_plan(ExactVariantBuildState build,
    std::shared_ptr<const runtime::ExactEvaluationProgram> geometry = {}) {
  compiled_math_plan_root_executions(&build.compiled_math);
  compile_source_product_execution_programs(&build);
  compile_source_node_programs(&build);
  compile_cumulative_integral_dependencies(&build);
  for (semantic::Index i = 0; i < build.program.layout.n_leaves; ++i) {
    if (static_cast<leaf::DistKind>(build.program.leaf_descriptors[i].dist_kind) == leaf::DistKind::Exgauss)
      build.compiled_math.exgauss_time_sources.push_back(compile_source_product_kernel_program(&build, i, 0));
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
    const std::size_t n_outcome_codes,
    ExactComplexityMetrics *complexity_metrics = nullptr) {
  auto build = initialize_exact_variant_plan(std::move(program), n_outcome_codes, complexity_metrics);
  build.no_response = compile_terminal_no_response_plan(build);
  auto competitor_plans = compile_target_competitor_plans(&build);
  build.compiled_outcomes =
      compile_exact_outcome_plans(&build, competitor_plans);
  compile_finite_response_distribution_roots(&build);
  return finish_exact_variant_plan(std::move(build));
}

} // namespace detail
} // namespace accumulatr::eval

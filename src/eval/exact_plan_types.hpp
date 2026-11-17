#pragma once

#include <limits>
#include <map>
#include <memory>
#include <utility>
#include <vector>

#include "compiled_math_types.hpp"
#include "exact_common_types.hpp"
#include "exact_metrics.hpp"
#include "exact_region_types.hpp"
#include "exact_support_types.hpp"
#include "exact_transition_types.hpp"
#include "../runtime/exact_evaluation_program.hpp"

namespace accumulatr::eval {
namespace detail {

struct ExactProjectionPlannerState;

struct ExactOutcomePlan {
  std::vector<ExactSymbolicTransitionScenario> scenarios;
};

struct ExactCompetitorRegionPlan {
  semantic::Index expr_root{semantic::kInvalidIndex};
  bool wins_readiness_ties{false};
  std::vector<semantic::Index> outcome_indices;
  std::vector<ExactSymbolicTransitionScenario> scenarios;
};

struct ExactOutcomeRegionCompileContext {
  std::vector<ExactSymbolicTransitionScenario> scenarios;
  std::vector<ExactCompetitorRegionPlan> competitors;
};

struct ExactCompiledOutcomePlan {
  semantic::Index terminal_probability_root_id{semantic::kInvalidIndex};
  semantic::Index terminal_survival_root_id{semantic::kInvalidIndex};
  double terminal_relative_tolerance[2]{1e-9, 1e-9};
  semantic::Index total_probability_root_id{semantic::kInvalidIndex};
};

struct ExactTerminalNoResponsePlan {
  bool direct_leaf_failure_product{false};
  std::vector<semantic::Index> leaf_indices;
};

struct ExactExprDistributionKey {
  semantic::Index expr_id{semantic::kInvalidIndex};
  CompiledMathValueKind value_kind{CompiledMathValueKind::Cdf};
  semantic::Index time_id{
      static_cast<semantic::Index>(CompiledMathTimeSlot::Observed)};
  semantic::Index source_view_id{0};
};

struct ExactExprDistributionPlan {
  ExactExprDistributionKey key;
  semantic::Index root_id{semantic::kInvalidIndex};
  bool compiling{false};
};

struct ExactSourceProgramCompileKey {
  semantic::Index source_id{semantic::kInvalidIndex};
  semantic::Index source_view_id{0};
  bool cdf_strict{false};

  bool operator==(const ExactSourceProgramCompileKey &other) const noexcept {
    return source_id == other.source_id &&
           source_view_id == other.source_view_id && cdf_strict == other.cdf_strict;
  }
};

struct ExactSourceProgramCompileKeyHash {
  std::size_t operator()(
      const ExactSourceProgramCompileKey &key) const noexcept {
    std::size_t seed = static_cast<std::size_t>(key.source_id);
    seed ^= (static_cast<std::size_t>(key.source_view_id) * 2U + key.cdf_strict) +
            0x9e3779b97f4a7c15ULL + (seed << 6U) + (seed >> 2U);
    return seed;
  }
};

struct ExactVariantBuildState {
  runtime::ExactEvaluationProgram program;
  std::vector<semantic::Index> outcome_index_by_code;
  std::vector<ExactOutcomePlan> outcomes;
  std::vector<ExactCompiledOutcomePlan> compiled_outcomes;
  ExactTerminalNoResponsePlan no_response;
  semantic::Index finite_response_density_root_id{
      semantic::kInvalidIndex};
  semantic::Index finite_response_survival_root_id{
      semantic::kInvalidIndex};
  std::vector<ExactExprDistributionPlan> expr_distributions;
  mutable std::shared_ptr<ExactProjectionPlannerState> projection_planner;
  ExactComplexityMetrics *complexity_metrics{nullptr};
  CompiledMathProgram compiled_math;
  std::vector<ExactExprKernel> expr_kernels;
  std::vector<ExactSourceKernel> source_kernels;
  std::vector<std::uint8_t> source_kernel_independent;
  std::vector<std::vector<semantic::Index>> leaf_supports;
  std::vector<std::vector<semantic::Index>> pool_supports;
  std::vector<std::vector<semantic::Index>> expr_supports;
  std::vector<std::uint8_t> pool_transition_can_stay_aggregate;
  semantic::Index source_count{0};
  ExactCompiledTriggerStateTable trigger_state_table;
  std::unordered_map<
      ExactSourceProgramCompileKey,
      semantic::Index,
      ExactSourceProgramCompileKeyHash>
      source_kernel_program_index;
  std::unordered_map<
      ExactSourceProgramCompileKey,
      semantic::Index,
      ExactSourceProgramCompileKeyHash>
      source_base_program_index;

};

struct ExactVariantPlan {
  std::shared_ptr<const runtime::ExactEvaluationProgram> geometry;
  semantic::Index joint_probability_root_id{semantic::kInvalidIndex};
  std::vector<semantic::Index> observation_time_slots;
  std::vector<runtime::LeafRuntimeDescriptor> leaf_descriptors;
  std::vector<semantic::Index> leaf_trigger_index;
  semantic::Index expr_count{0};
  std::vector<semantic::Index> outcome_index_by_code;
  std::vector<ExactCompiledOutcomePlan> compiled_outcomes;
  ExactTerminalNoResponsePlan no_response;
  semantic::Index finite_response_density_root_id{
      semantic::kInvalidIndex};
  semantic::Index finite_response_survival_root_id{
      semantic::kInvalidIndex};
  CompiledMathProgram compiled_math;
  semantic::Index source_count{0};
  ExactCompiledTriggerStateTable trigger_state_table;
};

inline ExactVariantPlan finalize_exact_variant_plan(
    ExactVariantBuildState &&build,
    std::shared_ptr<const runtime::ExactEvaluationProgram> geometry = {}) {
  ExactVariantPlan plan;
  plan.geometry = std::move(geometry);
  plan.leaf_descriptors = std::move(build.program.leaf_descriptors);
  plan.leaf_trigger_index.reserve(plan.leaf_descriptors.size());
  for (const auto &leaf : plan.leaf_descriptors) {
    plan.leaf_trigger_index.push_back(leaf.trigger_index);
  }
  plan.expr_count =
      static_cast<semantic::Index>(build.program.expr_kind.size());
  plan.outcome_index_by_code = std::move(build.outcome_index_by_code);
  plan.compiled_outcomes = std::move(build.compiled_outcomes);
  plan.no_response = std::move(build.no_response);
  plan.finite_response_density_root_id =
      build.finite_response_density_root_id;
  plan.finite_response_survival_root_id =
      build.finite_response_survival_root_id;
  plan.compiled_math = std::move(build.compiled_math);
  plan.source_count = build.source_count;
  plan.trigger_state_table = std::move(build.trigger_state_table);
  if (!plan.geometry) {
    build.program.leaf_descriptors = plan.leaf_descriptors;
    plan.geometry = std::make_shared<const runtime::ExactEvaluationProgram>(std::move(build.program));
  }
  return plan;
}



inline bool expr_supports_overlap(const ExactVariantBuildState &plan,
                                  const semantic::Index lhs_expr_idx,
                                  const semantic::Index rhs_expr_idx) {
  if (lhs_expr_idx == semantic::kInvalidIndex ||
      rhs_expr_idx == semantic::kInvalidIndex) {
    return false;
  }
  return supports_overlap(
      plan.expr_supports[static_cast<std::size_t>(lhs_expr_idx)],
      plan.expr_supports[static_cast<std::size_t>(rhs_expr_idx)]);
}

inline semantic::Index source_ordinal(const ExactVariantBuildState &plan,
                                      const semantic::SourceKind kind,
                                      const semantic::Index index) {
  if (kind == semantic::SourceKind::Leaf && index >= 0 &&
      index < plan.program.layout.n_leaves) {
    return index;
  }
  if (kind == semantic::SourceKind::Pool && index >= 0 &&
      index < plan.program.layout.n_pools) {
    return plan.program.layout.n_leaves + index;
  }
  return semantic::kInvalidIndex;
}

} // namespace detail
} // namespace accumulatr::eval

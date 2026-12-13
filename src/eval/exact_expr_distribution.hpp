#pragma once

#include "exact_region_compiler.hpp"

namespace accumulatr::eval {
namespace detail {

inline bool exact_expr_distribution_key_equal(
    const ExactExprDistributionKey &lhs,
    const ExactExprDistributionKey &rhs) noexcept {
  return lhs.expr_id == rhs.expr_id &&
         lhs.value_kind == rhs.value_kind &&
         lhs.time_id == rhs.time_id &&
         lhs.source_view_id == rhs.source_view_id;
}

inline bool exact_expr_distribution_region(
    const ExactVariantBuildState &plan,
    const semantic::Index expr_id,
    const CompiledMathValueKind value_kind,
    const semantic::Index time_id,
    ExactOrderRegionBuilder *builder,
    ExactOrderRegionExpr *out) {
  if (value_kind == CompiledMathValueKind::Density) {
    return exact_order_region_expr_at_time(plan, expr_id, time_id, builder, out);
  }
  if (value_kind == CompiledMathValueKind::Cdf) {
    return exact_order_region_expr_satisfied_at_time(
        plan, expr_id, time_id, builder, out);
  }
  if (value_kind == CompiledMathValueKind::Survival) {
    if (!plan.expr_kernels[expr_id].monotone) {
      return false;
    }
    return exact_order_region_monotone_relation(plan, expr_id, time_id, false, false, out);
  }
  return false;
}

struct ExactExprDistributionLowering {
  ExactExprDistributionKey key;
  ExactOrderRegionExpr region;
  ExactProjectionCost cost;
  ExactOrderRegionBuilder builder;
  semantic::Index integral_upper_time_id{semantic::kInvalidIndex};
  bool integrate_density{false};
  bool complement_result{false};
};

inline ExactOrderRegionBuilder exact_expr_distribution_seed_builder(
    const semantic::Index time_id) {
  ExactOrderRegionBuilder builder;
  exact_order_region_reserve_time(&builder, time_id);
  return builder;
}

inline bool exact_expr_distribution_prepare_region(
    const ExactVariantBuildState &plan,
    const ExactExprDistributionKey &key,
    ExactExprDistributionLowering *out) {
  auto builder =
      exact_expr_distribution_seed_builder(key.time_id);
  ExactOrderRegionExpr region;
  if (!exact_expr_distribution_region(
          plan,
          key.expr_id,
          key.value_kind,
          key.time_id,
          &builder,
          &region)) {
    return false;
  }
  region =
      exact_order_region_minimize_positive_union(
          exact_order_region_simplify(std::move(region)));

  ExactOrderRegionExpr planned_metric_region;
  ExactProjectionCost cost;
  for (const auto &term : region.terms) {
    ExactProjectionPlanPtr projection_plan;
    if (!exact_projection_plan_cell_memoized(
            plan,
            term,
            {},
            {},
            builder,
            &projection_plan)) {
      return false;
    }
    builder = projection_plan->builder_after;
    cost = exact_projection_cost_sum(cost, projection_plan->cost);
    exact_projection_collect_metric_cells(
        *projection_plan, &planned_metric_region);
  }
  region =
      exact_order_region_minimize_positive_union(
          exact_order_region_simplify(std::move(planned_metric_region)));
  cost.symbolic_cells = static_cast<semantic::Index>(region.terms.size());
  out->key = key;
  out->region = std::move(region);
  out->cost = cost;
  out->builder = builder;
  out->integrate_density = false;
  out->complement_result = false;
  return true;
}

inline bool exact_expr_distribution_prepare_complement_survival(
    const ExactVariantBuildState &plan,
    const ExactExprDistributionKey &key,
    ExactExprDistributionLowering *out) {
  if (key.value_kind != CompiledMathValueKind::Cdf) {
    return false;
  }
  auto survival_key = key;
  survival_key.value_kind = CompiledMathValueKind::Survival;
  ExactExprDistributionLowering candidate;
  if (!exact_expr_distribution_prepare_region(plan, survival_key, &candidate)) {
    return false;
  }
  candidate.complement_result = true;
  candidate.cost.compiled_nodes += 1;
  *out = std::move(candidate);
  return true;
}

inline bool exact_expr_distribution_prepare_integrated_density(
    const ExactVariantBuildState &plan,
    const ExactExprDistributionKey &key,
    ExactExprDistributionLowering *out) {
  if (key.value_kind != CompiledMathValueKind::Cdf) {
    return false;
  }
  auto density_key = key;
  density_key.value_kind = CompiledMathValueKind::Density;
  density_key.time_id = static_cast<semantic::Index>(CompiledMathTimeSlot::Active);
  ExactExprDistributionLowering candidate;
  if (!exact_expr_distribution_prepare_region(plan, density_key, &candidate)) {
    return false;
  }
  candidate.integrate_density = true;
  candidate.integral_upper_time_id = key.time_id;
  candidate.cost.integral_nodes += 1;
  candidate.cost.max_integral_depth =
      static_cast<semantic::Index>(candidate.cost.max_integral_depth + 1);
  *out = std::move(candidate);
  return true;
}

// Independent completions use the same product rule. A release contributes
// its density, with all other inputs finished (all_of) or pending (first_of
// and inhibit). Only the reference of a guard can release it.
inline semantic::Index compile_independent_distribution(
    ExactVariantBuildState *plan, const ExactExprDistributionKey &key) {
  using semantic::ExprKind;
  using semantic::Index;
  using Value = CompiledMathValueKind;
  using Op = CompiledMathNodeKind;
  const auto &node = plan->expr_kernels[key.expr_id];
  if (key.source_view_id != 0 || !node.has_completion) return semantic::kInvalidIndex;
  const bool guard = node.kind == ExprKind::Guard;
  const auto count = guard ? 2 : node.children.size;
  const auto child = [&](Index i) {
    if (guard) return i == 0 ? node.guard_ref_expr_id : node.guard_blocker_expr_id;
    return plan->program.expr_args[node.children.offset + i];
  };
  if (count < 2) return semantic::kInvalidIndex;
  if (count == 2) {
    if (expr_supports_overlap(*plan, child(0), child(1))) return semantic::kInvalidIndex;
  } else {
    std::vector<bool> used(plan->program.layout.n_leaves);
    for (Index i = 0; i < count; ++i) {
      for (const auto leaf : plan->expr_supports[child(i)]) {
        if (used[leaf]) return semantic::kInvalidIndex;
        used[leaf] = true;
      }
    }
  }

  auto &math = plan->compiled_math;
  const auto sibling = node.kind == ExprKind::And ? Value::Cdf : Value::Survival;
  const bool integrate = guard && key.value_kind == Value::Cdf;
  const auto time = integrate ? static_cast<Index>(CompiledMathTimeSlot::Active) : key.time_id;
  std::vector<Index> factors(count);
  for (Index i = guard ? 1 : 0; i < count; ++i) {
    factors[i] = compile_expr_value_node(plan, child(i), sibling, time, 0);
  }
  if (!guard && key.value_kind != Value::Density) {
    const auto product = compiled_math_algebra_node(&math, Op::Product, std::move(factors), sibling);
    return key.value_kind == sibling ? product
        : compiled_math_unary_node(&math, Op::Complement, product, key.value_kind);
  }

  const auto releases = guard ? 1 : count;
  std::vector<Index> terms;
  terms.reserve(releases);
  for (Index i = 0; i < releases; ++i) {
    const auto saved = factors[i];
    factors[i] = compile_expr_value_node(plan, child(i), Value::Density, time, 0);
    terms.push_back(compiled_math_algebra_node(&math, Op::Product, factors, Value::Density));
    factors[i] = saved;
  }
  const auto density = compiled_math_algebra_node(
      &math, Op::CleanSignedSum, std::move(terms), Value::Density);
  if (!integrate) return density;
  return compile_integral_zero_to_current_node(plan, density, key.time_id, 0, time);
}

inline semantic::Index compile_expr_distribution_lowering_root(
    ExactVariantBuildState *plan,
    ExactExprDistributionLowering lowering) {
  semantic::Index node{semantic::kInvalidIndex};
  if (lowering.integrate_density) {
    const auto density_node =
        compile_expr_distribution_node(
            plan,
            lowering.key.expr_id,
            CompiledMathValueKind::Density,
            lowering.key.time_id,
            lowering.key.source_view_id);
    const auto integral_node =
        compile_integral_zero_to_current_node(
            plan,
            density_node,
            lowering.integral_upper_time_id,
            lowering.key.source_view_id,
            lowering.key.time_id);
    node = integral_node;
  } else {
    exact_complexity_observe_region(plan, lowering.region);

    std::vector<semantic::Index> terms;
    terms.reserve(lowering.region.terms.size());
    auto builder = lowering.builder;
    for (const auto &term : lowering.region.terms) {
      semantic::Index term_root{semantic::kInvalidIndex};
      if (!exact_order_region_lower_term_root(
              plan,
              term,
              lowering.key.source_view_id,
              &builder,
              &term_root)) {
        throw std::runtime_error("exact expression term lowering failed");
      }
      terms.push_back(compiled_math_root_node_id(plan->compiled_math, term_root));
    }

    node =
        terms.empty()
            ? compiled_math_constant(&plan->compiled_math, 0.0)
            : compiled_math_algebra_node(
                  &plan->compiled_math,
                  CompiledMathNodeKind::CleanSignedSum,
                  std::move(terms),
                  lowering.key.value_kind);
  }

  if (lowering.complement_result) {
    node =
        compiled_math_unary_node(
            &plan->compiled_math,
            CompiledMathNodeKind::Complement,
            node,
            CompiledMathValueKind::Cdf);
  }
  return compiled_math_make_root(&plan->compiled_math, node);
}

inline semantic::Index compile_expr_distribution_root_uncached(
    ExactVariantBuildState *plan,
    const ExactExprDistributionKey &key) {
  const auto direct = compile_independent_distribution(plan, key);
  if (direct != semantic::kInvalidIndex) return compiled_math_make_root(&plan->compiled_math, direct);

  ExactExprDistributionLowering best;
  if (!exact_expr_distribution_prepare_region(*plan, key, &best)) {
    throw std::runtime_error("exact expression distribution lowering failed");
  }

  ExactExprDistributionLowering complement_survival;
  if (exact_expr_distribution_prepare_complement_survival(
          *plan, key, &complement_survival) &&
      exact_projection_cost_less(complement_survival.cost, best.cost)) {
    best = std::move(complement_survival);
  }

  ExactExprDistributionLowering integrated_density;
  if (exact_expr_distribution_prepare_integrated_density(
          *plan, key, &integrated_density) &&
      exact_projection_cost_less(integrated_density.cost, best.cost)) {
    best = std::move(integrated_density);
  }

  return compile_expr_distribution_lowering_root(plan, std::move(best));
}

inline semantic::Index compile_expr_distribution_node(
    ExactVariantBuildState *plan,
    const semantic::Index expr_id,
    const CompiledMathValueKind value_kind,
    const semantic::Index time_id,
    const semantic::Index source_view_id) {
  if (value_kind == CompiledMathValueKind::Survival &&
      !plan->expr_kernels[expr_id].monotone) {
    return compiled_math_unary_node(
        &plan->compiled_math,
        CompiledMathNodeKind::Complement,
        compile_expr_distribution_node(
            plan,
            expr_id,
            CompiledMathValueKind::Cdf,
            time_id,
            source_view_id),
        CompiledMathValueKind::Survival);
  }

  ExactExprDistributionKey key;
  key.expr_id = expr_id;
  key.value_kind = value_kind;
  key.time_id = time_id;
  key.source_view_id =
      source_view_id == semantic::kInvalidIndex ? 0 : source_view_id;

  for (const auto &entry : plan->expr_distributions) {
    if (!exact_expr_distribution_key_equal(entry.key, key)) continue;
    if (entry.compiling) {
      throw std::runtime_error(
          "recursive exact expression distribution compilation");
    }
    return compiled_math_root_node_id(plan->compiled_math, entry.root_id);
  }

  const auto entry_idx = plan->expr_distributions.size();
  plan->expr_distributions.push_back(
      ExactExprDistributionPlan{key, semantic::kInvalidIndex, true});
  const auto root_id = compile_expr_distribution_root_uncached(plan, key);
  plan->expr_distributions[entry_idx].root_id = root_id;
  plan->expr_distributions[entry_idx].compiling = false;
  return compiled_math_root_node_id(plan->compiled_math, root_id);
}

} // namespace detail
} // namespace accumulatr::eval

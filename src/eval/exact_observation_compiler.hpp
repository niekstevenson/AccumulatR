#pragma once

#include "exact_planner.hpp"

namespace accumulatr::eval::detail {

// Negative symbolic time ids distinguish fixed observations from integration
// variables. They become ordinary frame slots when the observation is compiled.
inline semantic::Index exact_observation_time(std::size_t rank, std::size_t count) {
  return rank + 1U == count ? 0 : -2 - static_cast<semantic::Index>(rank);
}

inline std::vector<semantic::Index> compile_observation_time_slots(
    CompiledMathProgram *math, std::size_t count) {
  semantic::Index next = static_cast<semantic::Index>(CompiledMathTimeSlot::Infinity) + 1;
  const auto include = [&](semantic::Index time) { next = std::max(next, time + 1); };
  for (const auto &node : math->nodes) {
    include(node.time_id);
    if (compiled_math_is_source_value_node(node.kind) || compiled_math_is_integral_node(node.kind) ||
        node.kind == CompiledMathNodeKind::TimeGate || node.kind == CompiledMathNodeKind::StrictTimeGate) include(node.aux_id);
    if (compiled_math_is_integral_node(node.kind)) include(node.aux2_id);
  }
  for (const auto &view : math->source_time_bindings) for (const auto &binding : view) include(binding.second);
  std::vector<semantic::Index> slots(count, 0);
  for (std::size_t i = 0; i + 1U < count; ++i) slots[i] = next++;
  const auto remap = [&](semantic::Index &time) { if (time < -1) time = slots[-time - 2]; };
  for (auto &node : math->nodes) {
    remap(node.time_id);
    if (compiled_math_is_source_value_node(node.kind) || compiled_math_is_integral_node(node.kind) ||
        node.kind == CompiledMathNodeKind::TimeGate || node.kind == CompiledMathNodeKind::StrictTimeGate) remap(node.aux_id);
    if (compiled_math_is_integral_node(node.kind)) remap(node.aux2_id);
  }
  for (auto &kernel : math->integral_kernels) remap(kernel.bind_time_id);
  for (auto &factor : math->source_value_factors) {
    remap(factor.time_id);
    remap(factor.time_cap_id);
  }
  for (auto &channel : math->source_product_channels) {
    remap(channel.time_id);
    remap(channel.time_cap_id);
  }
  for (auto &view : math->source_time_bindings) for (auto &binding : view) remap(binding.second);
  return slots;
}

inline ExactVariantPlan compile_exact_observation(
    const ExactVariantPlan &model, const std::vector<semantic::Index> &codes) {
  auto build = initialize_exact_variant_plan(*model.geometry, model.outcome_index_by_code.size() - 1U);
  const auto &roots = build.program.outcome_expr_root;
  std::vector<std::vector<ExactCompetitorRegionPlan>> competitors(codes.size());
  ExactOrderRegionBuilder builder;
  std::vector<std::vector<ExactOutcomeRegionBranch>> ranks;
  std::vector<bool> observed(roots.size(), false);
  // At strictly increasing ranks, survival at the last applicable rank
  // implies all earlier survival constraints on the same competitor.
  std::vector<std::size_t> last(build.expr_kernels.size(), 0);
  for (std::size_t rank = 0; rank < codes.size(); ++rank) {
    const auto target = build.outcome_index_by_code[codes[rank]];
    if (target == semantic::kInvalidIndex) continue;
    observed[target] = true;
    competitors[rank] = compile_target_competitors(build, target, build.program.outcome_competitor_expr_roots);
    for (const auto &competitor : competitors[rank]) {
      last[competitor.expr_root] = rank;
    }
  }
  // An observed event rules out globally incompatible alternatives at every rank.
  // This removes redundant competitor histories before their regions are expanded.
  std::vector<bool> possible(roots.size(), true);
  for (std::size_t i = 0; i < roots.size(); ++i) {
    if (observed[i]) continue;
    for (std::size_t j = 0; j < observed.size() && possible[i]; ++j) {
      if (!observed[j]) continue;
      bool overlap = false;
      for (const auto &a : build.scenarios_by_expr[roots[i]]) {
        for (const auto &b : build.scenarios_by_expr[roots[j]]) {
          if (exact_order_region_transitions_overlap(build, a.transition, b.transition, false)) {
            overlap = true;
            break;
          }
        }
        if (overlap) break;
      }
      possible[i] = overlap;
    }
  }
  std::vector<bool> used(roots.size(), false);
  for (std::size_t rank = 0; rank < codes.size(); ++rank) {
    const auto target = build.outcome_index_by_code[codes[rank]];
    if (target == semantic::kInvalidIndex || used[target]) {
      ranks.emplace_back();
      break;
    }
    ExactOutcomeRegionCompileContext context{build.scenarios_by_expr[roots[target]], {}};
    for (const auto &competitor : competitors[rank]) {
      if (last[competitor.expr_root] != rank) continue;
      const auto index = competitor.outcome_index;
      if (index != semantic::kInvalidIndex && (observed[index] || !possible[index])) continue;
      context.competitors.push_back(competitor);
    }
    auto &branches = ranks.emplace_back();
    const auto time = exact_observation_time(rank, codes.size());
    const auto replace_time = [&](ExactOrderRegionExpr &region) {
      for (auto &cell : region.terms) exact_order_region_replace_time(&cell, 0, time);
    };
    for (std::size_t scenario = 0; scenario < context.scenarios.size(); ++scenario) {
      auto next = exact_order_region_scenario_branches(&build, context, scenario, &builder);
      for (auto &branch : next) {
        replace_time(branch.target);
        for (auto &region : branch.competitors) replace_time(region);
        branches.push_back(std::move(branch));
      }
    }
    used[target] = true;
  }
  std::vector<const ExactOrderRegionExpr *> factors;
  std::vector<semantic::Index> nodes;
  const auto combine = [&](auto &&self, std::size_t rank) -> void {
    if (rank == ranks.size()) {
      ExactRegionFactorCompiler compiler(&build, builder);
      for (const auto *factor : factors) compiler.append(*factor);
      nodes.push_back(compiler.compile());
      return;
    }
    for (const auto &branch : ranks[rank]) {
      const auto size = factors.size();
      factors.push_back(&branch.target);
      for (const auto &competitor : branch.competitors) factors.push_back(&competitor);
      self(self, rank + 1U);
      factors.resize(size);
    }
  };
  combine(combine, 0U);
  const auto root = compiled_math_make_root(&build.compiled_math,
      compiled_math_algebra_node(&build.compiled_math, CompiledMathNodeKind::Sum, std::move(nodes)));
  auto slots = compile_observation_time_slots(&build.compiled_math, codes.size());
  auto result = finish_exact_variant_plan(std::move(build), model.geometry);
  result.joint_probability_root_id = root;
  // Even an impossible sequence still receives all its observation times.
  result.compiled_math.time_slot_count = std::max(
      result.compiled_math.time_slot_count, *std::max_element(slots.begin(), slots.end()) + 1);
  result.observation_time_slots = std::move(slots);
  return result;
}

} // namespace accumulatr::eval::detail

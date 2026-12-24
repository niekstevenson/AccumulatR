#pragma once

#include <algorithm>

#include "exact_types.hpp"
#include "compiled_probability.hpp"
#include "exact_compiled_math_lowering.hpp"
#include "exact_expr_distribution.hpp"
#include "exact_transition_lowering.hpp"

namespace accumulatr::eval {
namespace detail {

// The first finite leaf wins whenever every leaf has an immediate route
// whose only conditions are that other leaves have not finished earlier.
inline bool first_leaf_always_wins(const ExactVariantBuildState &plan) {
  const auto n = plan.program.layout.n_leaves;
  if (n == 0 || plan.source_count != n) return false;
  std::vector<bool> covered(n);
  for (const auto root : plan.program.outcome_expr_root) {
    for (const auto &scenario : plan.scenarios_by_expr[root]) {
      const auto &t = scenario.transition;
      if (t.readiness.empty() && t.source_order_facts.empty() &&
          plan.source_kernels[t.release_source_id].kind == CompiledSourceChannelKernelKind::LeafAbsolute &&
          std::all_of(t.guards.guards.begin(), t.guards.guards.end(), [](const auto &guard) {
            return guard.kind == ExactTransitionGuardKind::SourceAfter;
          })) {
        covered[t.release_source_id] = true;
      }
    }
  }
  return std::all_of(covered.begin(), covered.end(), [](bool value) { return value; });
}

inline ExactTerminalNoResponsePlan compile_terminal_no_response_plan(
    const ExactVariantBuildState &plan,
    const std::vector<semantic::OutcomeSpec> &outcomes) {
  if (first_leaf_always_wins(plan)) {
    const auto &leaves = plan.program.leaf_descriptors;
    return {true, std::any_of(leaves.begin(), leaves.end(), [](const auto &leaf) {
      return leaf.trigger_index == semantic::kInvalidIndex;
    }), {}};
  }
  ExactTerminalNoResponsePlan terminal;
  using semantic::ExprKind;
  using semantic::Index;
  // Ordered so conjunction takes the minimum and disjunction the maximum.
  enum Completion : std::uint8_t { Never, Maybe, Always, Unset };
  const auto &program = plan.program;
  const auto &table = plan.trigger_state_table;
  std::vector<Completion> sources(plan.source_count);
  std::vector<Completion> expressions(plan.expr_kernels.size());

  const auto no_visible_outcome = [&] {
    for (std::size_t i = 0; i < outcomes.size(); ++i)
      if (!outcomes[i].mapping.maps_to_missing && expressions[program.outcome_expr_root[i]] != Never)
        return false;
    return true;
  };
  for (const auto &state : table.states) {
    std::fill(sources.begin(), sources.end(), Unset);
    const auto source = [&](auto &&self, Index id) -> Completion {
      auto &result = sources[id];
      if (result != Unset) return result;
      const auto &kernel = plan.source_kernels[id];
      if (kernel.kind == CompiledSourceChannelKernelKind::PoolKOfN) {
        Index certain = 0, possible = 0;
        for (Index j = 0; j < kernel.pool_member_count; ++j) {
          const auto member = program.pool_member_source_ids[kernel.pool_member_offset + j];
          const auto status = self(self, member);
          certain += status == Always;
          possible += status != Never;
        }
        result = certain >= kernel.pool_k ? Always : possible < kernel.pool_k ? Never : Maybe;
      } else {
        const auto trigger = program.leaf_descriptors[id].trigger_index;
        const auto started = trigger == semantic::kInvalidIndex ? 1U :
            table.shared_started_values[state.shared_started_offset + trigger];
        // Independent triggers are marginalized, so either start is possible.
        result = started == 1U ? Always : started == 0U ? Never : Maybe;
        if (kernel.kind == CompiledSourceChannelKernelKind::LeafOnsetConvolution) {
          result = std::min(result, self(self, kernel.onset_source_id));
        }
      }
      return result;
    };

    // Under the hypothesis that no outcome finishes, a failed guard
    // implies blocker <= reference (including when both are absent).
    std::vector<bool> absent(expressions.size());
    std::vector<std::vector<Index>> blockers(expressions.size());
    const auto precedes = [&](Index a, Index b) {
      const auto &required = blockers[b];
      return std::find(required.begin(), required.end(), a) != required.end();
    };
    for (auto root : program.outcome_expr_root) absent[root] = true;
    for (bool initial = true;; initial = false) {
      for (std::size_t i = 0; i < plan.expr_kernels.size(); ++i) {
        const auto &node = plan.expr_kernels[i];
        auto &result = expressions[i];
        switch (node.kind) {
        case ExprKind::Event:
          result = source(source, node.event_source_id);
          break;
        case ExprKind::And:
        case ExprKind::Or: {
          const bool all = node.kind == ExprKind::And;
          result = all ? Always : Never;
          for (Index j = 0; j < node.children.size; ++j) {
            const auto child = expressions[program.expr_args[node.children.offset + j]];
            result = all ? std::min(result, child) : std::max(result, child);
          }
          break;
        }
        case ExprKind::Guard:
          // A possible blocker leaves the finishing order unresolved.
          result = expressions[node.guard_ref_expr_id];
          if (expressions[node.guard_blocker_expr_id] != Never &&
              !precedes(node.guard_ref_expr_id, node.guard_blocker_expr_id))
            result = std::min(result, Maybe);
          break;
        case ExprKind::Impossible:
          result = Never;
          break;
        case ExprKind::Not:
        case ExprKind::TrueExpr:
          // A condition alone supplies no finite release time.
          result = Maybe;
          break;
        }
      }
      // Before assuming any event order, a state with no possible visible
      // outcome contributes its full weight, even if a hidden event finishes.
      if (initial && table.states.size() > 1 && no_visible_outcome()) {
        terminal.silent_states.push_back(state);
        break;
      }
      // Propagate absence down disjunctions and through conjunctions
      // with just one unresolved requirement. Never branch on an order.
      bool contradiction = false;
      bool added_order = false;
      for (Index i = static_cast<Index>(expressions.size()); i-- > 0;) {
        if (!absent[i] || expressions[i] == Never) continue;
        if (expressions[i] == Always) {
          contradiction = true;
          break;
        }
        const auto &node = plan.expr_kernels[i];
        if (node.kind == ExprKind::Guard && node.has_completion) {
          const auto ref = node.guard_ref_expr_id, blocker = node.guard_blocker_expr_id;
          if (expressions[blocker] == Never || precedes(ref, blocker)) {
            absent[ref] = true;
          } else if (!precedes(blocker, ref)) {
            blockers[ref].push_back(blocker);
            added_order = true;
          }
        } else if (node.kind == ExprKind::And || node.kind == ExprKind::Or) {
          Index unresolved = semantic::kInvalidIndex;
          for (Index j = 0; j < node.children.size; ++j) {
            const auto child = program.expr_args[node.children.offset + j];
            if (node.kind == ExprKind::Or) absent[child] = true;
            else if (expressions[child] != Always) {
              if (unresolved != semantic::kInvalidIndex) {
                unresolved = semantic::kInvalidIndex;
                break;
              }
              unresolved = child;
            }
          }
          if (unresolved != semantic::kInvalidIndex) absent[unresolved] = true;
        }
      }
      if (contradiction) break;
      if (added_order) continue;

      // Every finite reference of a failed guard needs a strictly earlier
      // blocker. Start with no releases and admit only reachable events.
      // A cycle cannot supply its own first event, even with shared blockers.
      std::vector<bool> reachable(expressions.size());
      bool changed;
      do {
        changed = false;
        for (Index i = 0; i < static_cast<Index>(expressions.size()); ++i) {
          if (reachable[i] || absent[i] || expressions[i] == Never) continue;
          if (std::any_of(blockers[i].begin(), blockers[i].end(),
                          [&](Index blocker) { return !reachable[blocker]; })) continue;
          const auto &node = plan.expr_kernels[i];
          if (node.kind == ExprKind::Guard && !reachable[node.guard_ref_expr_id]) continue;
          if (node.kind == ExprKind::And || node.kind == ExprKind::Or) {
            const auto start = program.expr_args.begin() + node.children.offset;
            const auto end = start + node.children.size;
            const auto ready = [&](Index child) { return reachable[child]; };
            if (node.kind == ExprKind::And ? !std::all_of(start, end, ready)
                                           : !std::any_of(start, end, ready)) continue;
          }
          reachable[i] = changed = true;
        }
      } while (changed);
      for (std::size_t i = 0; i < expressions.size(); ++i)
        if (!reachable[i] && expressions[i] == Always) contradiction = true;
      if (!contradiction) return {};
      break;
    }
  }
  if (terminal.silent_states.size() == table.states.size()) return {};
  terminal.guaranteed_completion = terminal.silent_states.empty();
  return terminal;
}

inline semantic::Index compile_outcome_probability_root(
    ExactVariantBuildState *plan,
    const ExactOutcomeRegionCompileContext &outcome_context) {
  std::vector<semantic::Index> scenario_nodes;
  scenario_nodes.reserve(outcome_context.scenarios.size());
  for (std::size_t i = 0; i < outcome_context.scenarios.size(); ++i) {
    const auto root = exact_order_region_probability_root(plan, outcome_context, i);
    scenario_nodes.push_back(compiled_math_root_node_id(plan->compiled_math, root));
  }
  return compiled_math_make_root(
      &plan->compiled_math,
      compiled_math_algebra_node(
          &plan->compiled_math,
          CompiledMathNodeKind::CleanSignedSum,
          std::move(scenario_nodes),
          CompiledMathValueKind::Scalar));
}

inline void compile_finite_response_distribution_roots(
    ExactVariantBuildState *plan) {
  if (plan->compiled_outcomes.empty()) {
    return;
  }
  if (plan->no_response.direct_leaf_race) {
    std::vector<semantic::Index> survival_nodes;
    survival_nodes.reserve(plan->program.layout.n_leaves);
    for (semantic::Index leaf = 0; leaf < plan->program.layout.n_leaves; ++leaf) {
      survival_nodes.push_back(compile_expr_source_node(
          plan,
          CompiledMathNodeKind::SourceSurvival,
          leaf));
    }
    plan->finite_response_survival_root_id = compiled_math_make_root(
        &plan->compiled_math,
        compiled_math_algebra_node(
            &plan->compiled_math,
            CompiledMathNodeKind::Product,
            std::move(survival_nodes),
            CompiledMathValueKind::Survival));
    return;
  }
  std::vector<semantic::Index> outcome_density_nodes;
  outcome_density_nodes.reserve(plan->compiled_outcomes.size());
  for (const auto &outcome : plan->compiled_outcomes) {
    outcome_density_nodes.push_back(compiled_math_root_node_id(
        plan->compiled_math, outcome.total_probability_root_id));
  }
  plan->finite_response_density_root_id = compiled_math_make_root(
      &plan->compiled_math,
      compiled_math_algebra_node(
          &plan->compiled_math,
          CompiledMathNodeKind::CleanSignedSum,
          std::move(outcome_density_nodes),
          CompiledMathValueKind::Density));
}

inline std::vector<ExactCompiledOutcomePlan> compile_exact_outcome_plans(
    ExactVariantBuildState *plan,
    const std::vector<semantic::Index> &competitor_roots) {
  const auto &roots = plan->program.outcome_expr_root;
  std::vector<ExactCompiledOutcomePlan> compiled_outcomes;
  compiled_outcomes.reserve(roots.size());
  for (semantic::Index target = 0; target < static_cast<semantic::Index>(roots.size()); ++target) {
    ExactOutcomeRegionCompileContext compile_context{
        plan->scenarios_by_expr[roots[target]],
        compile_target_competitors(*plan, target, competitor_roots)};
    ExactCompiledOutcomePlan compiled_outcome;
    compiled_outcome.total_probability_root_id =
        compile_outcome_probability_root(plan, compile_context);
    compile_outcome_terminal_roots(&plan->compiled_math,
        compiled_outcome.total_probability_root_id, &compiled_outcome.terminal_probability_root_id,
        &compiled_outcome.terminal_survival_root_id);
    const semantic::Index terminal_roots[]{compiled_outcome.terminal_probability_root_id,
                                         compiled_outcome.terminal_survival_root_id};
    for (std::size_t i = 0; i < 2; ++i) {
      if (probability_expression_sign(plan->compiled_math,
              plan->compiled_math.roots[terminal_roots[i]].node_id) > 0)
        compiled_outcome.terminal_relative_tolerance[i] = 1e-5;
    }
    compiled_outcomes.push_back(std::move(compiled_outcome));
  }

  return compiled_outcomes;
}


} // namespace detail
} // namespace accumulatr::eval

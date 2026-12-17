#pragma once

#include "exact_transition_lowering.hpp"
#include "exact_types.hpp"
#include "exact_region.hpp"
#include "exact_compiled_math_lowering.hpp"
#include "exact_projection_planner.hpp"

namespace accumulatr::eval {
namespace detail {

inline bool exact_order_region_expr_relation(
    const ExactVariantBuildState &plan,
    semantic::Index expr_id,
    semantic::Index time_id,
    bool before,
    bool inclusive,
    ExactOrderRegionBuilder *builder,
    ExactOrderRegionExpr *out);

inline bool exact_order_region_guard_relation(
    const ExactVariantBuildState &plan,
    const ExactExprKernel &kernel,
    semantic::Index time_id,
    bool before,
    bool inclusive,
    ExactOrderRegionBuilder *builder,
    ExactOrderRegionExpr *out);

inline ExactOrderRegionExpr exact_order_region_subtract_region(
    ExactOrderRegionExpr domain,
    const ExactOrderRegionExpr &covered);

inline bool exact_order_region_truth_at_time(
    const ExactVariantBuildState &plan,
    const ExactTransitionGuardSet &guards,
    semantic::Index time_id,
    ExactOrderRegionBuilder *builder,
    ExactOrderRegionExpr *out,
    bool before_inclusive = true);

inline bool exact_order_region_transition_requirements_fail_at_times(
    const ExactVariantBuildState &plan,
    const ExactSymbolicTransitionTime &transition,
    const ExactTransitionGuardSet &guards,
    semantic::Index readiness_time_id,
    semantic::Index guard_time_id,
    ExactOrderRegionBuilder *builder,
    ExactOrderRegionExpr *out,
    bool readiness_inclusive = true);

inline bool exact_order_region_apply_source_order_facts(
    ExactOrderRegionExpr *region,
    const std::vector<ExactSourceOrderFact> &facts,
    ExactOrderRegionBuilder *builder);

inline bool exact_order_region_expr_relation_factor(
    const semantic::Index expr_id,
    const semantic::Index time_id,
    const bool before,
    const bool inclusive,
    ExactOrderRegionExpr *out) {
  if (expr_id == semantic::kInvalidIndex ||
      time_id == semantic::kInvalidIndex) {
    return false;
  }
  ExactOrderRegionExpr expr = exact_order_region_one();
  exact_order_region_append_expr_factor(
      &expr.terms.back(), expr_id, time_id, before, false, inclusive);
  *out = std::move(expr);
  return true;
}

inline bool exact_order_region_symbolic_transition_at_time(
    const ExactVariantBuildState &plan,
    const ExactSymbolicTransitionTime &transition,
    const semantic::Index time_id,
    ExactOrderRegionBuilder *builder,
    ExactOrderRegionExpr *out) {
  const auto release_source_id =
      transition.release_source_id;
  if (release_source_id == semantic::kInvalidIndex) {
    return false;
  }
  ExactOrderRegionExpr region = exact_order_region_one();
  exact_order_region_append_exact(
      &region.terms.back(), release_source_id, time_id);

  ExactOrderRegionExpr readiness;
  if (!exact_order_region_truth_at_time(
          plan,
          transition.readiness,
          time_id,
          builder,
          &readiness)) {
    return false;
  }
  region = exact_order_region_conjoin(std::move(region), std::move(readiness));

  ExactOrderRegionExpr guards;
  if (!exact_order_region_truth_at_time(
          plan,
          transition.guards,
          time_id,
          builder,
          &guards)) {
    return false;
  }
  region = exact_order_region_conjoin(std::move(region), std::move(guards));

  if (!exact_order_region_apply_source_order_facts(
          &region,
          transition.source_order_facts,
          builder)) {
    return false;
  }
  *out = std::move(region);
  return true;
}

inline bool exact_order_region_expr_transition_at_time(
    const ExactVariantBuildState &plan,
    const semantic::Index expr_id,
    const semantic::Index time_id,
    ExactOrderRegionBuilder *builder,
    ExactOrderRegionExpr *out) {
  if (expr_id == semantic::kInvalidIndex ||
      time_id == semantic::kInvalidIndex) {
    return false;
  }
  ExactOrderRegionExpr combined = exact_order_region_zero();
  auto scenarios = build_expr_transition_scenarios(plan, expr_id);
  for (const auto &scenario : scenarios) {
    ExactOrderRegionExpr branch;
    if (!exact_order_region_symbolic_transition_at_time(
            plan,
            scenario.transition,
            time_id,
            builder,
            &branch)) {
      return false;
    }
    combined = exact_order_region_union(
        std::move(combined), std::move(branch));
  }
  *out = exact_order_region_minimize_positive_union(
      exact_order_region_simplify(std::move(combined)));
  return true;
}

inline bool exact_order_region_expr_transition_before_or_at(
    const ExactVariantBuildState &plan,
    const semantic::Index expr_id,
    const semantic::Index time_id,
    const bool inclusive,
    ExactOrderRegionBuilder *builder,
    ExactOrderRegionExpr *out) {
  const auto transition_time_id = exact_order_region_new_time(builder);
  ExactOrderRegionExpr at_time;
  if (!exact_order_region_expr_transition_at_time(
          plan,
          expr_id,
          transition_time_id,
          builder,
          &at_time)) {
    return false;
  }
  for (auto &term : at_time.terms) {
    exact_order_region_append_time_order(
        &term, transition_time_id, time_id, !inclusive);
  }
  *out = exact_order_region_simplify(std::move(at_time));
  return true;
}

inline bool exact_order_region_transition_not_before(
    const ExactVariantBuildState &plan,
    const ExactSymbolicTransitionTime &transition,
    const semantic::Index time_id,
    const bool inclusive,
    ExactOrderRegionBuilder *builder,
    ExactOrderRegionExpr *out) {
  const auto source = transition.release_source_id;
  if (source == semantic::kInvalidIndex) return false;

  *out = exact_order_region_one();
  exact_order_region_append_lower(&out->terms.front(), source, time_id, inclusive);
  if (transition.readiness.empty() && transition.guards.empty()) return true;

  // An earlier release also loses if its requirements failed at release.
  const auto release = exact_order_region_new_time(builder);
  ExactOrderRegionExpr failed;
  if (!exact_order_region_transition_requirements_fail_at_times(
          plan, transition, transition.guards, release, release, builder, &failed)) {
    return false;
  }
  for (auto &term : failed.terms) {
    exact_order_region_append_time_order(&term, release, time_id, inclusive);
    exact_order_region_append_exact(&term, source, release);
  }
  *out = exact_order_region_union(*out, failed);
  return true;
}

inline bool exact_order_region_expr_transition_not_before_or_after(
    const ExactVariantBuildState &plan,
    const semantic::Index expr_id,
    const semantic::Index time_id,
    const bool inclusive,
    ExactOrderRegionBuilder *builder,
    ExactOrderRegionExpr *out) {
  ExactOrderRegionExpr combined = exact_order_region_one();
  for (const auto &scenario : build_expr_transition_scenarios(plan, expr_id)) {
    ExactOrderRegionExpr scenario_not_before;
    if (!exact_order_region_transition_not_before(
            plan, scenario.transition, time_id, inclusive, builder, &scenario_not_before)) {
      return false;
    }
    combined =
        exact_order_region_conjoin(
            std::move(combined),
            std::move(scenario_not_before));
  }
  *out = exact_order_region_minimize_positive_union(
      exact_order_region_simplify(std::move(combined)));
  return true;
}

// Push the requested inequality down to the sources. In particular,
// min(X) >= t and max(X) <= t are conjunctions, with no choice of winner.
inline bool exact_order_region_monotone_relation(
    const ExactVariantBuildState &plan,
    const semantic::Index expr_id,
    const semantic::Index time_id,
    const bool before,
    const bool inclusive,
    ExactOrderRegionExpr *out) {
  using semantic::ExprKind;
  const auto &node = plan.expr_kernels[expr_id];
  if (node.kind == ExprKind::Impossible || node.kind == ExprKind::TrueExpr) {
    *out = (node.kind == ExprKind::TrueExpr) == before
               ? exact_order_region_one() : exact_order_region_zero();
    return true;
  }
  if (node.kind == ExprKind::Event) {
    *out = exact_order_region_one();
    const auto kind = before ? ExactRegionAtomKind::SourceUpper : ExactRegionAtomKind::SourceLower;
    exact_region_append_atom(&out->terms.front(),
        exact_region_source_atom(kind, node.event_source_id, time_id, inclusive));
    return true;
  }
  const bool all = (node.kind == ExprKind::And) == before;
  *out = all ? exact_order_region_one() : exact_order_region_zero();
  for (semantic::Index i = 0; i < node.children.size; ++i) {
    const auto child = plan.program.expr_args[node.children.offset + i];
    ExactOrderRegionExpr part;
    if (!exact_order_region_monotone_relation(
            plan, child, time_id, before, inclusive, &part)) return false;
    *out = all ? exact_order_region_conjoin(*out, part) : exact_order_region_union(*out, part);
  }
  return true;
}

inline bool exact_order_region_expr_satisfied_at_time(
    const ExactVariantBuildState &plan,
    const semantic::Index expr_id,
    const semantic::Index time_id,
    ExactOrderRegionBuilder *builder,
    ExactOrderRegionExpr *out) {
  using semantic::ExprKind;
  if (expr_id == semantic::kInvalidIndex) return false;
  if (plan.expr_kernels[expr_id].monotone) {
    return exact_order_region_monotone_relation(plan, expr_id, time_id, true, true, out);
  }
  const auto &node = plan.expr_kernels[expr_id];
  if (node.kind == ExprKind::Not) {
    return exact_order_region_expr_relation(
        plan, plan.program.expr_args[node.children.offset], time_id, false, true, builder, out);
  }
  if (node.kind == ExprKind::Guard) {
    return exact_order_region_guard_relation(plan, node, time_id, true, true, builder, out);
  }
  if (node.kind == ExprKind::Or) {
    // Partition overlapping routes by first completion before integrating a latent release.
    return exact_order_region_expr_transition_before_or_at(
        plan, expr_id, time_id, true, builder, out);
  }
  *out = exact_order_region_one();
  for (semantic::Index i = 0; i < node.children.size; ++i) {
    const auto child = plan.program.expr_args[node.children.offset + i];
    ExactOrderRegionExpr part;
    if (!exact_order_region_expr_satisfied_at_time(plan, child, time_id, builder, &part)) return false;
    *out = exact_order_region_conjoin(*out, part);
  }
  return true;
}

// A guard succeeds at the reference time exactly when the blocker has
// not finished earlier. Its complement also includes a late reference.
inline bool exact_order_region_guard_relation(
    const ExactVariantBuildState &plan,
    const ExactExprKernel &kernel,
    const semantic::Index time_id,
    const bool before,
    const bool inclusive,
    ExactOrderRegionBuilder *builder,
    ExactOrderRegionExpr *out) {
  const auto ref = kernel.guard_ref_expr_id;
  const auto blocker = kernel.guard_blocker_expr_id;
  const auto release = exact_order_region_new_time(builder);
  ExactOrderRegionExpr early, condition;
  if (!exact_order_region_expr_at_time(plan, ref, release, builder, &early)) return false;
  for (auto &term : early.terms) {
    exact_order_region_append_time_order(&term, release, time_id, before != inclusive);
  }
  if (!exact_order_region_expr_relation(
          plan, blocker, release, !before, before, builder, &condition)) return false;
  *out = exact_order_region_conjoin(early, condition);
  if (!before) {
    ExactOrderRegionExpr late;
    if (!exact_order_region_expr_relation(
            plan, ref, time_id, false, inclusive, builder, &late)) return false;
    *out = exact_order_region_union(late, *out);
  }
  return true;
}

inline bool exact_order_region_expr_relation(
    const ExactVariantBuildState &plan,
    const semantic::Index expr_id,
    const semantic::Index time_id,
    const bool before,
    const bool inclusive,
    ExactOrderRegionBuilder *builder,
    ExactOrderRegionExpr *out) {
  if (expr_id == semantic::kInvalidIndex) return false;
  const auto &kernel = plan.expr_kernels[expr_id];
  if (kernel.kind == semantic::ExprKind::Event)
    return exact_order_region_monotone_relation(plan, expr_id, time_id, before, inclusive, out);
  if ((kernel.kind == semantic::ExprKind::And || kernel.kind == semantic::ExprKind::Or ||
       kernel.kind == semantic::ExprKind::Guard) &&
      kernel.has_completion) {
    return exact_order_region_expr_relation_factor(expr_id, time_id, before, inclusive, out);
  }
  if (kernel.kind == semantic::ExprKind::Guard) {
    return exact_order_region_guard_relation(plan, kernel, time_id, before, inclusive, builder, out);
  }
  const auto expand = before ? exact_order_region_expr_transition_before_or_at
                             : exact_order_region_expr_transition_not_before_or_after;
  return expand(plan, expr_id, time_id, inclusive, builder, out);
}

inline bool exact_order_region_expr_at_time(
    const ExactVariantBuildState &plan,
    const semantic::Index expr_id,
    const semantic::Index time_id,
    ExactOrderRegionBuilder *builder,
    ExactOrderRegionExpr *out) {
  if (expr_id == semantic::kInvalidIndex) return false;
  const auto &kernel = plan.expr_kernels[expr_id];
  if (kernel.kind != semantic::ExprKind::Guard) {
    return exact_order_region_expr_transition_at_time(plan, expr_id, time_id, builder, out);
  }
  ExactOrderRegionExpr release, allowed;
  if (!exact_order_region_expr_at_time(plan, kernel.guard_ref_expr_id, time_id, builder, &release) ||
      !exact_order_region_expr_relation(
        plan, kernel.guard_blocker_expr_id, time_id, false, true, builder, &allowed)) {
    return false;
  }
  *out = exact_order_region_conjoin(std::move(release), std::move(allowed));
  return true;
}

inline bool exact_order_region_append_source_order_fact(
    ExactRegionCell *term,
    const ExactSourceOrderFact &fact,
    ExactOrderRegionBuilder *builder) {
  const auto before_time =
      exact_order_region_exact_time_for_source(*term, fact.before_source_id);
  const auto after_time =
      exact_order_region_exact_time_for_source(*term, fact.after_source_id);
  if (before_time != semantic::kInvalidIndex &&
      after_time != semantic::kInvalidIndex) {
    exact_order_region_append_time_order(term, before_time, after_time);
    return !term->impossible;
  }
  if (before_time != semantic::kInvalidIndex) {
    exact_order_region_append_lower(term, fact.after_source_id, before_time);
    return !term->impossible;
  }
  if (after_time != semantic::kInvalidIndex) {
    exact_order_region_append_upper(term, fact.before_source_id, after_time);
    return !term->impossible;
  }
  const auto upper_bounds = exact_region_upper_source_atoms(*term);
  const auto has_after_upper =
      std::any_of(
          upper_bounds.begin(),
          upper_bounds.end(),
          [&](const ExactOrderRegionSourceTime &bound) {
            return bound.source_id == fact.after_source_id;
          });
  if (has_after_upper && builder != nullptr) {
    const auto ordered_after_time = exact_order_region_new_time(builder);
    exact_order_region_append_exact(
        term, fact.after_source_id, ordered_after_time);
    exact_order_region_append_upper(
        term, fact.before_source_id, ordered_after_time);
    return !term->impossible;
  }
  return true;
}

inline bool exact_order_region_target_scenario(
    const ExactVariantBuildState &plan,
    const ExactSymbolicTransitionTime &transition,
    ExactOrderRegionBuilder *builder,
    ExactOrderRegionExpr *out) {
  const auto observed_time_id =
      static_cast<semantic::Index>(CompiledMathTimeSlot::Observed);
  return exact_order_region_symbolic_transition_at_time(
      plan, transition, observed_time_id, builder, out);
}

inline bool exact_order_region_transition_requirements_at_times(
    const ExactVariantBuildState &plan,
    const ExactSymbolicTransitionTime &transition,
    const ExactTransitionGuardSet &guards,
    const semantic::Index release_time_id,
    const semantic::Index readiness_time_id,
    const semantic::Index guard_time_id,
    ExactOrderRegionBuilder *builder,
    ExactOrderRegionExpr *out,
    const bool readiness_inclusive = true) {
  const auto release_source_id =
      transition.release_source_id;
  ExactOrderRegionExpr region = exact_order_region_one();
  exact_order_region_append_exact(
      &region.terms.back(), release_source_id, release_time_id);

  ExactOrderRegionExpr readiness;
  if (!exact_order_region_truth_at_time(
          plan,
          transition.readiness,
          readiness_time_id,
          builder,
          &readiness,
          readiness_inclusive)) {
    return false;
  }
  region = exact_order_region_conjoin(region, readiness);

  ExactOrderRegionExpr blockers;
  if (!exact_order_region_truth_at_time(
          plan,
          guards,
          guard_time_id,
          builder,
          &blockers)) {
    return false;
  }
  region = exact_order_region_conjoin(region, blockers);

  *out = std::move(region);
  return true;
}

// A readiness requirement uses the requested tie policy. A blocker only
// cancels a release if it finished strictly earlier. Negating a condition
// reverses both the direction and the inclusion of its endpoint.
inline bool exact_order_region_guard_at_time(
    const ExactVariantBuildState &plan,
    const ExactTransitionGuard &guard,
    const semantic::Index time_id,
    ExactOrderRegionBuilder *builder,
    ExactOrderRegionExpr *out,
    const bool before_inclusive,
    const bool negate = false) {
  using Kind = ExactTransitionGuardKind;
  const bool ready = guard.kind == Kind::SourceBefore || guard.kind == Kind::ExprBefore;
  const bool before = ready != negate;
  // Identical leaf releases were removed during transition lowering.
  // Distinct continuous leaves cannot tie, but a pool can release at a member.
  const bool can_tie = guard.kind != Kind::SourceAfter ||
                       guard.subject_id >= plan.program.layout.n_leaves;
  const bool inclusive = (ready ? before_inclusive : can_tie) != negate;
  if (guard.kind == Kind::SourceBefore || guard.kind == Kind::SourceAfter) {
    *out = exact_order_region_one();
    const auto kind = before ? ExactRegionAtomKind::SourceUpper : ExactRegionAtomKind::SourceLower;
    exact_region_append_atom(&out->terms.front(),
        exact_region_source_atom(kind, guard.subject_id, time_id, inclusive));
    return true;
  }
  return exact_order_region_expr_relation(
      plan, guard.subject_id, time_id, before, inclusive, builder, out);
}

// Readiness is the latest prerequisite. Assign tied maxima to the first
// prerequisite attaining them, so the branches are disjoint even when they
// introduce different latent releases.
inline bool exact_order_region_readiness_transition_at_time(
    const ExactVariantBuildState &plan,
    const ExactTransitionGuardSet &readiness,
    const semantic::Index time_id,
    ExactOrderRegionBuilder *builder,
    ExactOrderRegionExpr *out) {
  const auto &guards = readiness.guards;
  *out = exact_order_region_zero();
  for (std::size_t i = 0; i < guards.size(); ++i) {
    const auto &active = guards[i];
    ExactOrderRegionExpr branch;
    if (active.kind == ExactTransitionGuardKind::SourceBefore) {
      branch = exact_order_region_one();
      exact_order_region_append_exact(&branch.terms.front(), active.subject_id, time_id);
    } else if (!exact_order_region_expr_at_time(
                   plan, active.subject_id, time_id, builder, &branch)) {
      return false;
    }
    for (std::size_t j = 0; j < guards.size(); ++j) {
      if (i == j) continue;
      ExactOrderRegionExpr ready;
      if (!exact_order_region_guard_at_time(
              plan, guards[j], time_id, builder, &ready, j > i)) return false;
      branch = exact_order_region_conjoin(branch, ready);
    }
    exact_order_region_append_expr(out, std::move(branch));
  }
  return true;
}

inline bool exact_order_region_truth_at_time(
    const ExactVariantBuildState &plan,
    const ExactTransitionGuardSet &guards,
    const semantic::Index time_id,
    ExactOrderRegionBuilder *builder,
    ExactOrderRegionExpr *out,
    const bool before_inclusive) {
  ExactOrderRegionExpr region = exact_order_region_one();
  for (const auto &guard : guards.guards) {
    ExactOrderRegionExpr guard_region;
    if (!exact_order_region_guard_at_time(
            plan, guard, time_id, builder, &guard_region, before_inclusive)) {
      return false;
    }
    region = exact_order_region_conjoin(region, guard_region);
  }
  *out = std::move(region);
  return true;
}

inline bool exact_order_region_apply_source_order_facts(
    ExactOrderRegionExpr *region,
    const std::vector<ExactSourceOrderFact> &facts,
    ExactOrderRegionBuilder *builder) {
  for (const auto &fact : facts) {
    for (auto &term : region->terms) {
      exact_order_region_append_source_order_fact(&term, fact, builder);
    }
  }
  region->terms.erase(
      std::remove_if(
          region->terms.begin(),
          region->terms.end(),
          [](const ExactRegionCell &term) {
            return term.impossible || term.sign == 0.0;
          }),
      region->terms.end());
  return true;
}

struct ExactOrderRegionTargetBranch {
  ExactOrderRegionExpr expr;
  semantic::Index readiness_time_id{semantic::kInvalidIndex};
};

inline bool exact_order_region_target_branches(
    const ExactVariantBuildState &plan,
    const ExactSymbolicTransitionTime &transition,
    const bool expose_readiness_time,
    ExactOrderRegionBuilder *builder,
    std::vector<ExactOrderRegionTargetBranch> *out) {
  if (!expose_readiness_time ||
      transition.readiness.empty()) {
    ExactOrderRegionExpr target;
    if (!exact_order_region_target_scenario(
            plan, transition, builder, &target)) {
      return false;
    }
    out->push_back(
        ExactOrderRegionTargetBranch{
            std::move(target),
            semantic::kInvalidIndex});
    return true;
  }

  const auto observed_time_id =
      static_cast<semantic::Index>(CompiledMathTimeSlot::Observed);
  const auto zero_time_id =
      static_cast<semantic::Index>(CompiledMathTimeSlot::Zero);
  const auto release_source_id =
      transition.release_source_id;

  ExactOrderRegionExpr base = exact_order_region_one();
  exact_order_region_append_exact(
      &base.terms.back(), release_source_id, observed_time_id);
  ExactOrderRegionExpr tail;
  if (!exact_order_region_truth_at_time(
          plan, transition.guards, observed_time_id, builder, &tail)) {
    return false;
  }
  base = exact_order_region_conjoin(base, tail);

  auto append_branch =
      [&](ExactOrderRegionExpr branch,
      const semantic::Index readiness_time_id) -> bool {
        if (!exact_order_region_apply_source_order_facts(
                &branch,
                transition.source_order_facts,
                builder)) {
          return false;
        }
        out->push_back(
            ExactOrderRegionTargetBranch{std::move(branch), readiness_time_id});
        return true;
      };

  ExactOrderRegionExpr initial_ready;
  if (!exact_order_region_truth_at_time(
          plan,
          transition.readiness,
          zero_time_id,
          builder,
          &initial_ready)) {
    return false;
  }
  if (!initial_ready.terms.empty()) {
    if (!append_branch(
            exact_order_region_conjoin(base, initial_ready),
            zero_time_id)) {
      return false;
    }
  }

  const auto readiness_time_id = exact_order_region_new_time(builder);
  ExactOrderRegionExpr readiness;
  if (!exact_order_region_readiness_transition_at_time(
          plan,
          transition.readiness,
          readiness_time_id,
          builder,
          &readiness)) {
    return false;
  }
  for (auto &readiness_term : readiness.terms) {
    exact_order_region_append_time_order(
        &readiness_term, readiness_time_id, observed_time_id);
  }
  if (!append_branch(
          exact_order_region_conjoin(base, readiness),
          readiness_time_id)) {
    return false;
  }
  return true;
}

inline bool exact_order_region_needs_target_readiness_time(
    const ExactOutcomeRegionCompileContext &outcome_context,
    const ExactSymbolicTransitionTime &transition,
    const bool has_overlapping_release) {
  if (transition.readiness.empty()) {
    return false;
  }
  if (has_overlapping_release) {
    return true;
  }
  for (const auto &competitor : outcome_context.competitors) {
    for (const auto &scenario : competitor.scenarios) {
      if (transition.release_source_id == scenario.transition.release_source_id) {
        return true;
      }
    }
  }
  return false;
}

inline bool exact_transition_guard_equal(
    const ExactTransitionGuard &lhs,
    const ExactTransitionGuard &rhs) noexcept {
  return lhs.kind == rhs.kind && lhs.subject_id == rhs.subject_id;
}

inline void exact_order_region_erase_transition_guard_once(
    std::vector<ExactTransitionGuard> *guards,
    const ExactTransitionGuard &guard) {
  const auto it = std::find_if(
      guards->begin(),
      guards->end(),
      [&](const ExactTransitionGuard &existing) {
        return exact_transition_guard_equal(existing, guard);
      });
  if (it != guards->end()) {
    guards->erase(it);
  }
}

inline ExactTransitionGuardSet exact_order_region_guards_excluding(
    ExactTransitionGuardSet guards,
    const ExactTransitionGuardSet &covered_guards) {
  for (const auto &guard : covered_guards.guards) {
    exact_order_region_erase_transition_guard_once(
        &guards.guards, guard);
  }
  return guards;
}

inline void exact_order_region_append_union(
    ExactOrderRegionExpr *dst,
    ExactOrderRegionExpr src) {
  if (src.terms.empty()) {
    return;
  }
  if (dst->terms.empty()) {
    *dst = std::move(src);
    return;
  }
  *dst = exact_order_region_union(*dst, src);
}

inline bool exact_order_region_truth_not_at_time(
    const ExactVariantBuildState &plan,
    const ExactTransitionGuardSet &guards,
    const semantic::Index time_id,
    ExactOrderRegionBuilder *builder,
    ExactOrderRegionExpr *out,
    const bool before_inclusive = true) {
  ExactOrderRegionExpr combined = exact_order_region_zero();
  for (const auto &guard : guards.guards) {
    ExactOrderRegionExpr failure;
    if (!exact_order_region_guard_at_time(
            plan, guard, time_id, builder, &failure, before_inclusive, true)) {
      return false;
    }
    exact_order_region_append_union(&combined, std::move(failure));
  }
  *out = std::move(combined);
  return true;
}

inline bool exact_order_region_transition_requirements_fail_at_times(
    const ExactVariantBuildState &plan,
    const ExactSymbolicTransitionTime &transition,
    const ExactTransitionGuardSet &guards,
    const semantic::Index readiness_time_id,
    const semantic::Index guard_time_id,
    ExactOrderRegionBuilder *builder,
    ExactOrderRegionExpr *out,
    const bool readiness_inclusive) {
  ExactOrderRegionExpr failure = exact_order_region_zero();
  if (!transition.readiness.empty()) {
    ExactOrderRegionExpr readiness_fail;
    if (!exact_order_region_truth_not_at_time(
            plan,
            transition.readiness,
            readiness_time_id,
            builder,
            &readiness_fail,
            readiness_inclusive)) {
      return false;
    }
    exact_order_region_append_union(&failure, std::move(readiness_fail));
  }

  ExactOrderRegionExpr blocker_fail;
  if (!exact_order_region_truth_not_at_time(
          plan,
          guards,
          guard_time_id,
          builder,
          &blocker_fail)) {
    return false;
  }
  exact_order_region_append_union(&failure, std::move(blocker_fail));
  *out = std::move(failure);
  return true;
}

inline ExactOrderRegionExpr exact_order_region_subtract_region(
    ExactOrderRegionExpr domain,
    const ExactOrderRegionExpr &covered) {
  domain = exact_order_region_simplify(std::move(domain));
  for (const auto &term : exact_order_region_simplify(covered).terms) {
    domain = exact_order_region_subtract_expr(domain, term);
    if (domain.terms.empty()) {
      break;
    }
  }
  return exact_order_region_simplify(std::move(domain));
}

inline bool exact_order_region_expr_has_positive_measure(
    ExactOrderRegionExpr region) {
  region =
      exact_order_region_minimize_positive_union(
          exact_order_region_simplify(std::move(region)));
  for (const auto &term : region.terms) {
    if (term.sign > 0.0 &&
        exact_order_region_cell_has_positive_measure(term)) {
      return true;
    }
  }
  return false;
}

inline bool exact_order_region_materialize_relation_factors(
    const ExactVariantBuildState &plan,
    ExactOrderRegionExpr region,
    ExactOrderRegionBuilder *builder,
    ExactOrderRegionExpr *out) {
  region =
      exact_order_region_minimize_positive_union(
          exact_order_region_simplify(std::move(region)));
  bool changed = true;
  while (changed) {
    changed = false;
    ExactOrderRegionExpr next = exact_order_region_zero();
    for (const auto &term : region.terms) {
      bool expanded = false;
      for (const auto &factor : exact_region_expr_atoms(term)) {
        if (factor.density) continue;
        ExactOrderRegionExpr materialized;
        if (!exact_projection_materialize_relation_factor(
                plan,
                term,
                factor,
                builder,
                &materialized)) {
          continue;
        }
        exact_order_region_append_expr(&next, std::move(materialized));
        changed = true;
        expanded = true;
        break;
      }
      if (!expanded) {
        next.terms.push_back(term);
      }
    }
    region =
        exact_order_region_minimize_positive_union(
            exact_order_region_simplify(std::move(next)));
  }
  *out = std::move(region);
  return true;
}

inline bool exact_order_region_apply_transition_order_facts(
    ExactOrderRegionExpr *region,
    const ExactSymbolicTransitionTime &transition,
    ExactOrderRegionBuilder *builder) {
  return exact_order_region_apply_source_order_facts(
      region,
      transition.source_order_facts,
      builder);
}

inline bool exact_order_region_transitions_overlap(
    const ExactVariantBuildState &plan,
    const ExactSymbolicTransitionTime &target,
    const ExactSymbolicTransitionTime &other,
    const bool same_time = true) {
  ExactOrderRegionBuilder builder;
  const auto time_id =
      static_cast<semantic::Index>(CompiledMathTimeSlot::Observed);
  ExactOrderRegionExpr target_region;
  ExactOrderRegionExpr other_region;
  if (!exact_order_region_symbolic_transition_at_time(
          plan, target, time_id, &builder, &target_region) ||
      !exact_order_region_symbolic_transition_at_time(
          plan, other, same_time ? time_id : exact_order_region_new_time(&builder),
          &builder, &other_region)) {
    throw std::runtime_error("transition overlap lowering failed");
  }
  auto overlap = exact_order_region_conjoin(target_region, other_region);
  if (!exact_order_region_materialize_relation_factors(
          plan, std::move(overlap), &builder, &overlap)) {
    throw std::runtime_error("transition overlap expansion failed");
  }
  return exact_order_region_expr_has_positive_measure(std::move(overlap));
}

inline bool exact_order_region_transition_strict_precedence(
    const ExactVariantBuildState &plan,
    const ExactSymbolicTransitionTime &competitor,
    ExactOrderRegionBuilder *builder,
    ExactOrderRegionExpr *out) {
  const auto observed_time_id =
      static_cast<semantic::Index>(CompiledMathTimeSlot::Observed);
  const auto competitor_time_id = exact_order_region_new_time(builder);
  ExactOrderRegionExpr wins;
  if (!exact_order_region_symbolic_transition_at_time(
          plan,
          competitor,
          competitor_time_id,
          builder,
          &wins)) {
    return false;
  }
  for (auto &term : wins.terms) {
    exact_order_region_append_time_order(
        &term, competitor_time_id, observed_time_id);
  }
  *out =
      exact_order_region_minimize_positive_union(
          exact_order_region_simplify(std::move(wins)));
  return true;
}

inline bool exact_order_region_transition_coincident_precedence(
    const ExactVariantBuildState &plan,
    const ExactSymbolicTransitionTime &target,
    const ExactSymbolicTransitionTime &competitor,
    const semantic::Index target_readiness_time_id,
    const bool wins_readiness_ties,
    ExactOrderRegionBuilder *builder,
    ExactOrderRegionExpr *out) {
  if (target.readiness.empty() &&
      (!competitor.readiness.empty() || !wins_readiness_ties)) {
    *out = exact_order_region_zero();
    return true;
  }
  const auto observed_time_id =
      static_cast<semantic::Index>(CompiledMathTimeSlot::Observed);
  const auto readiness_time_id =
      target_readiness_time_id == semantic::kInvalidIndex
          ? static_cast<semantic::Index>(CompiledMathTimeSlot::Zero)
          : target_readiness_time_id;
  ExactOrderRegionExpr wins;
  if (!exact_order_region_transition_requirements_at_times(
          plan,
          competitor,
          competitor.guards,
          observed_time_id,
          readiness_time_id,
          observed_time_id,
          builder,
          &wins,
          wins_readiness_ties)) {
    return false;
  }
  if (!exact_order_region_apply_transition_order_facts(
          &wins, competitor, builder)) {
    return false;
  }
  *out =
      exact_order_region_minimize_positive_union(
          exact_order_region_simplify(std::move(wins)));
  return true;
}

inline bool exact_order_region_competitor_scenario_can_win_on_branch(
    const ExactVariantBuildState &plan,
    const ExactSymbolicTransitionTime &target,
    const ExactSymbolicTransitionTime &competitor,
    const bool coincident,
    const ExactOrderRegionExpr &target_branch,
    const semantic::Index target_readiness_time_id,
    const bool wins_readiness_ties,
    ExactOrderRegionBuilder builder,
    bool *can_win) {
  ExactOrderRegionExpr wins;
  if (coincident) {
    if (!exact_order_region_transition_coincident_precedence(
            plan, target, competitor, target_readiness_time_id,
            wins_readiness_ties, &builder, &wins)) return false;
  } else if (!exact_order_region_transition_strict_precedence(
                 plan, competitor, &builder, &wins)) {
    return false;
  }
  ExactOrderRegionExpr overlap =
      exact_order_region_conjoin(target_branch, wins);
  if (!exact_order_region_materialize_relation_factors(
          plan,
          std::move(overlap),
          &builder,
          &overlap)) {
    return false;
  }
  *can_win = exact_order_region_expr_has_positive_measure(std::move(overlap));
  return true;
}

inline bool exact_order_region_transition_no_coincident_precedence(
    const ExactVariantBuildState &plan,
    const ExactSymbolicTransitionTime &target,
    const ExactSymbolicTransitionTime &competitor,
    const semantic::Index target_readiness_time_id,
    const bool wins_readiness_ties,
    ExactOrderRegionBuilder *builder,
    ExactOrderRegionExpr *out) {
  if (target.readiness.empty() &&
      (!competitor.readiness.empty() || !wins_readiness_ties)) {
    *out = exact_order_region_one();
    return true;
  }
  const auto observed_time_id =
      static_cast<semantic::Index>(CompiledMathTimeSlot::Observed);
  const auto readiness_time_id =
      target_readiness_time_id == semantic::kInvalidIndex
          ? static_cast<semantic::Index>(CompiledMathTimeSlot::Zero)
          : target_readiness_time_id;
  const auto guards =
      exact_order_region_guards_excluding(
          competitor.guards,
          target.guards);
  return exact_order_region_transition_requirements_fail_at_times(
      plan,
      competitor,
      guards,
      readiness_time_id,
      observed_time_id,
      builder,
      out,
      wins_readiness_ties);
}

inline bool exact_order_region_competitor_plan_non_win(
    const ExactVariantBuildState &plan,
    const ExactSymbolicTransitionScenario &target,
    const ExactCompetitorRegionPlan &competitor,
    const ExactOrderRegionExpr &target_branch,
    const semantic::Index target_readiness_time_id,
    ExactOrderRegionBuilder *builder,
    ExactOrderRegionExpr *out) {
  const auto observed = static_cast<semantic::Index>(CompiledMathTimeSlot::Observed);
  // A distinct release only needs a survival constraint. Keep it symbolic
  // until the planner knows which other factors share its sources.
  const auto release = target.transition.release_source_id;
  if (std::none_of(competitor.scenarios.begin(), competitor.scenarios.end(),
          [&](const auto &other) { return other.transition.release_source_id == release; })) {
    // A blocker still pending at the target time cannot have stopped an
    // earlier competitor. Retain just the reference's survival constraint.
    auto id = competitor.expr_root;
    const auto &node = plan.expr_kernels[id];
    if (node.kind == semantic::ExprKind::Guard &&
        expr_certainly_not_completed_by_active(plan, target, node.guard_blocker_expr_id))
      id = node.guard_ref_expr_id;
    if (plan.expr_kernels[id].kind == semantic::ExprKind::Event)
      return exact_order_region_monotone_relation(plan, id, observed, false, true, out);
    return exact_order_region_expr_relation_factor(
        id, observed, false, true, out);
  }
  ExactOrderRegionExpr non_win = exact_order_region_one();
  for (const auto &scenario : competitor.scenarios) {
    const auto &transition = scenario.transition;
    const bool coincident = target.transition.release_source_id == transition.release_source_id;
    bool can_win;
    if (!exact_order_region_competitor_scenario_can_win_on_branch(
            plan, target.transition, transition, coincident,
            target_branch, target_readiness_time_id,
            competitor.wins_readiness_ties, *builder, &can_win)) {
      return false;
    }
    if (!can_win) continue;

    ExactOrderRegionExpr loss;
    if (coincident) {
      if (!exact_order_region_transition_no_coincident_precedence(
              plan, target.transition, transition, target_readiness_time_id,
              competitor.wins_readiness_ties, builder, &loss)) return false;
    } else if (!exact_order_region_transition_not_before(
                   plan, transition, observed, true, builder, &loss)) {
      return false;
    }
    non_win = exact_order_region_conjoin(non_win, loss);
  }
  *out = std::move(non_win);
  return true;
}

inline bool exact_order_region_expand_relation_factor(
    const ExactVariantBuildState &plan,
    const ExactOrderRegionExprValueFactor &factor,
    ExactOrderRegionBuilder *builder,
    ExactOrderRegionExpr *out) {
  if (factor.density) {
    return false;
  }
  if (plan.expr_kernels[factor.expr_id].monotone) {
    return exact_order_region_monotone_relation(
        plan, factor.expr_id, factor.time_id, factor.before, factor.inclusive, out);
  }
  const auto &kernel = plan.expr_kernels[factor.expr_id];
  if (kernel.kind == semantic::ExprKind::Guard) {
    return exact_order_region_guard_relation(
        plan, kernel, factor.time_id, factor.before, factor.inclusive, builder, out);
  }
  const auto expand = factor.before ? exact_order_region_expr_transition_before_or_at
                                    : exact_order_region_expr_transition_not_before_or_after;
  return expand(plan, factor.expr_id, factor.time_id, factor.inclusive, builder, out);
}

inline void exact_complexity_observe_region(
    ExactVariantBuildState *plan,
    const ExactOrderRegionExpr &region) {
  if (plan->complexity_metrics == nullptr) {
    return;
  }
  auto &metrics = *plan->complexity_metrics;
  ++metrics.symbolic_region_count;
  const auto cell_count =
      static_cast<semantic::Index>(region.terms.size());
  metrics.symbolic_cell_count += cell_count;
  metrics.max_symbolic_cells_per_region =
      std::max(metrics.max_symbolic_cells_per_region, cell_count);
  for (std::size_t i = 0; i < region.terms.size(); ++i) {
    const auto &term = region.terms[i];
    if (term.sign < 0.0) {
      ++metrics.negative_symbolic_cell_count;
    }
    for (const auto &factor : exact_region_expr_atoms(term)) {
      if (!factor.density) {
        ++metrics.expr_relation_atom_count;
      }
    }
    for (std::size_t j = i + 1U; j < region.terms.size(); ++j) {
      auto intersection =
          exact_order_region_intersect_terms(term, region.terms[j]);
      exact_order_region_canonicalize_term(&intersection);
      if (exact_order_region_cell_has_positive_measure(intersection)) {
        ++metrics.overlapping_symbolic_cell_pair_count;
      }
    }
  }
}

// Partition a conjunction of geometric factors by shared random dependencies.
class ExactRegionFactorCompiler {
  struct Factor {
    ExactOrderRegionExpr region;
    std::vector<std::pair<ExactRegionVarKind, semantic::Index>> dependencies;
  };

public:
  ExactRegionFactorCompiler(
      ExactVariantBuildState *plan, ExactOrderRegionBuilder builder)
      : plan_(plan), builder_(builder) {}

  void append(ExactOrderRegionExpr region) {
    Factor factor{std::move(region), {}};
    const auto add_var = [&](const ExactRegionVar var) {
      if (var.kind == ExactRegionVarKind::Time) {
        if (exact_region_time_is_latent_variable(var.id)) {
          factor.dependencies.emplace_back(var.kind, var.id);
        }
        return;
      }
      const auto &support = var.kind == ExactRegionVarKind::ExprTime
          ? plan_->expr_supports[var.id]
          : planned_source_support_for_id(*plan_, var.id);
      for (const auto leaf : support) {
        factor.dependencies.emplace_back(ExactRegionVarKind::SourceTime, leaf);
      }
    };
    for (const auto &term : factor.region.terms) {
      for (const auto &atom : term.atoms) {
        add_var(atom.lhs);
        add_var(atom.rhs);
      }
      for (const auto &equality : term.equalities) {
        add_var(exact_region_time_var(equality.lhs_time_id));
        add_var(exact_region_time_var(equality.rhs_time_id));
      }
    }
    std::sort(factor.dependencies.begin(), factor.dependencies.end());
    factor.dependencies.erase(
        std::unique(factor.dependencies.begin(), factor.dependencies.end()),
        factor.dependencies.end());
    factors_.push_back(std::move(factor));
  }

  semantic::Index compile() {
    const auto independent = independent_product();
    if (independent != semantic::kInvalidIndex) return independent;

    // Partition once, before expanding any outcomes. Observed times are
    // fixed inputs, so only shared sources and latent times connect factors.
    const auto n = factors_.size();
    std::vector<std::size_t> parent(n);
    const auto find = [&](std::size_t i) {
      while (parent[i] != i) {
        parent[i] = parent[parent[i]];
        i = parent[i];
      }
      return i;
    };
    std::map<std::pair<ExactRegionVarKind, semantic::Index>, std::size_t> owners;
    for (std::size_t i = 0; i < n; ++i) {
      parent[i] = i;
      for (const auto &dependency : factors_[i].dependencies) {
        const auto [owner, inserted] = owners.emplace(dependency, i);
        if (!inserted) parent[find(i)] = find(owner->second);
      }
    }
    std::vector<ExactOrderRegionExpr> components(n);
    for (std::size_t i = 0; i < n; ++i) {
      auto &component = components[find(i)];
      const auto &factor = factors_[i].region;
      if (factor.terms.empty()) return compiled_math_constant(&plan_->compiled_math, 0.0);
      if (component.terms.empty()) {
        component = std::move(factors_[i].region);
      } else {
        component = exact_order_region_conjoin(component, factor);
        if (component.terms.empty()) return compiled_math_constant(&plan_->compiled_math, 0.0);
      }
    }
    std::vector<semantic::Index> nodes;
    for (auto &component : components) {
      if (!component.terms.empty()) nodes.push_back(project(std::move(component)));
    }
    return compiled_math_algebra_node(
        &plan_->compiled_math, CompiledMathNodeKind::Product, std::move(nodes));
  }

private:
  // A conjunction of fixed-time observations on distinct absolute clocks
  // is already a single product. Shared sources and latent times still
  // require partitioning and projection.
  semantic::Index independent_product() {
    using Op = CompiledMathNodeKind;
    using Atom = ExactRegionAtomKind;
    std::vector<bool> seen(plan_->program.layout.n_leaves);
    auto product = exact_order_region_one();
    auto &atoms = product.terms.front().atoms;
    atoms.reserve(factors_.size());
    for (const auto &factor : factors_) {
      if (factor.region.terms.size() != 1) return semantic::kInvalidIndex;
      const auto &term = factor.region.terms.front();
      if (term.impossible || term.sign != 1 || !term.equalities.empty()) return semantic::kInvalidIndex;
      for (const auto &atom : term.atoms) {
        const auto source = atom.lhs.id;
        if (atom.lhs.kind != ExactRegionVarKind::SourceTime ||
            exact_region_time_is_latent_variable(atom.rhs.id) ||
            plan_->source_kernels[source].kind != CompiledSourceChannelKernelKind::LeafAbsolute ||
            seen[source]) return semantic::kInvalidIndex;
        seen[source] = true;
        atoms.push_back(atom);
      }
    }
    exact_complexity_observe_region(plan_, product);
    std::vector<semantic::Index> nodes;
    nodes.reserve(atoms.size());
    for (const auto &atom : atoms) {
      const auto kind = atom.kind == Atom::SourceExact ? Op::SourcePdf :
                        atom.kind == Atom::SourceUpper ? Op::SourceCdf : Op::SourceSurvival;
      nodes.push_back(compile_expr_source_node(plan_, kind, atom.lhs.id, atom.rhs.id));
    }
    return compiled_math_algebra_node(&plan_->compiled_math, Op::Product, std::move(nodes));
  }

  semantic::Index project(ExactOrderRegionExpr region) {
    region = exact_order_region_minimize_positive_union(
        exact_order_region_simplify(std::move(region)));
    ExactOrderRegionExpr projected;
    for (const auto &term : region.terms) {
      ExactProjectionPlanPtr projection;
      if (!exact_projection_plan_cell_memoized(
              *plan_, term, {}, {}, builder_, &projection)) {
        throw std::runtime_error("conditional region projection failed");
      }
      builder_ = projection->builder_after;
      exact_projection_collect_metric_cells(*projection, &projected);
    }
    projected = exact_order_region_minimize_positive_union(
        exact_order_region_simplify(std::move(projected)));
    exact_complexity_observe_region(plan_, projected);
    std::vector<semantic::Index> nodes;
    for (const auto &term : projected.terms) {
      semantic::Index root;
      if (!exact_order_region_lower_term_root(
              plan_, term, 0, &builder_, &root)) {
        throw std::runtime_error("conditional region lowering failed");
      }
      nodes.push_back(compiled_math_root_node_id(plan_->compiled_math, root));
    }
    return compiled_math_algebra_node(
        &plan_->compiled_math, CompiledMathNodeKind::CleanSignedSum,
        std::move(nodes));
  }

  ExactVariantBuildState *plan_;
  ExactOrderRegionBuilder builder_;
  std::vector<Factor> factors_;
};

struct ExactOutcomeRegionBranch {
  ExactOrderRegionExpr target;
  std::vector<ExactOrderRegionExpr> competitors;
};

inline std::vector<ExactOutcomeRegionBranch> exact_order_region_scenario_branches(
    ExactVariantBuildState *plan,
    const ExactOutcomeRegionCompileContext &outcome_context,
    const std::size_t scenario_index,
    ExactOrderRegionBuilder *shared_builder) {
  const auto &formula = outcome_context.scenarios[scenario_index];
  // Prove disjointness before introducing a latent readiness time. Sharing a
  // release source alone does not imply that both routes can actually occur.
  std::vector<std::size_t> overlapping_releases;
  for (std::size_t i = 0; i < outcome_context.scenarios.size(); ++i) {
    const auto &sibling = outcome_context.scenarios[i].transition;
    if (i != scenario_index &&
        sibling.release_source_id == formula.transition.release_source_id &&
        exact_order_region_transitions_overlap(
            *plan, formula.transition, sibling)) {
      overlapping_releases.push_back(i);
    }
  }
  auto &builder = *shared_builder;
  std::vector<ExactOrderRegionTargetBranch> target_branches;
  if (!exact_order_region_target_branches(
          *plan, formula.transition,
          exact_order_region_needs_target_readiness_time(
              outcome_context, formula.transition, !overlapping_releases.empty()),
          &builder, &target_branches)) {
    throw std::runtime_error("exact order-region target branch lowering failed");
  }
  std::vector<ExactOutcomeRegionBranch> branches;
  for (auto &branch : target_branches) {
    // Shared-release routes describe one event. Retain the route with earliest
    // readiness, using scenario order only when readiness itself is tied.
    for (const auto i : overlapping_releases) {
      const auto &sibling = outcome_context.scenarios[i].transition;
      if (formula.transition.readiness.empty() &&
          (!sibling.readiness.empty() || i > scenario_index)) {
        continue;
      }
      ExactOrderRegionExpr precedes;
      if (!exact_order_region_symbolic_transition_at_time(
              *plan, sibling,
              static_cast<semantic::Index>(CompiledMathTimeSlot::Observed),
              &builder, &precedes)) {
        throw std::runtime_error("same-outcome route lowering failed");
      }
      ExactOrderRegionExpr ready;
      if (!exact_order_region_truth_at_time(
              *plan, sibling.readiness, branch.readiness_time_id,
              &builder, &ready, i < scenario_index)) {
        throw std::runtime_error("same-outcome readiness lowering failed");
      }
      precedes = exact_order_region_conjoin(std::move(precedes), std::move(ready));
      branch.expr = exact_order_region_subtract_region(
          std::move(branch.expr), precedes);
    }
    // Build the complete geometry first so all generated latent times precede
    // the projection planner's fresh time ids.
    std::vector<ExactOrderRegionExpr> competitors;
    competitors.reserve(outcome_context.competitors.size());
    for (const auto &competitor : outcome_context.competitors) {
      if (expr_certainly_not_completed_by_active(*plan, formula, competitor.expr_root)) continue;
      ExactOrderRegionExpr non_win;
      if (!exact_order_region_competitor_plan_non_win(
              *plan, formula, competitor, branch.expr,
              branch.readiness_time_id, &builder, &non_win)) {
        throw std::runtime_error("exact order-region competitor lowering failed");
      }
      competitors.push_back(std::move(non_win));
    }
    branches.push_back({std::move(branch.expr), std::move(competitors)});
  }
  return branches;
}

inline semantic::Index exact_order_region_probability_root(
    ExactVariantBuildState *plan,
    const ExactOutcomeRegionCompileContext &context,
    const std::size_t scenario) {
  ExactOrderRegionBuilder builder;
  auto branches = exact_order_region_scenario_branches(plan, context, scenario, &builder);
  std::vector<semantic::Index> nodes;
  for (auto &branch : branches) {
    ExactRegionFactorCompiler compiler(plan, builder);
    compiler.append(std::move(branch.target));
    for (std::size_t i = 0; i < branch.competitors.size(); ++i) {
      compiler.append(std::move(branch.competitors[i]));
    }
    nodes.push_back(compiler.compile());
  }
  return compiled_math_make_root(&plan->compiled_math,
      compiled_math_algebra_node(&plan->compiled_math,
          CompiledMathNodeKind::CleanSignedSum, std::move(nodes)));
}

} // namespace detail
} // namespace accumulatr::eval

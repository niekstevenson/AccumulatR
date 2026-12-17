#pragma once

#include "exact_types.hpp"

namespace accumulatr::eval {
namespace detail {

inline const std::vector<semantic::Index> &planned_source_support_for_id(
    const ExactVariantBuildState &plan,
    const semantic::Index source_id) {
  const auto leaf_count = plan.program.layout.n_leaves;
  if (source_id < leaf_count) {
    return plan.leaf_supports[static_cast<std::size_t>(source_id)];
  }
  return plan.pool_supports[static_cast<std::size_t>(source_id - leaf_count)];
}

inline bool append_transition_guard(
    ExactTransitionGuardSet *guards,
    const ExactTransitionGuardKind kind,
    const semantic::Index subject_id) {
  if (subject_id == semantic::kInvalidIndex) {
    return false;
  }
  for (const auto &guard : guards->guards) {
    if (guard.kind == kind && guard.subject_id == subject_id) {
      return true;
    }
  }
  guards->guards.push_back(ExactTransitionGuard{kind, subject_id});
  return true;
}

inline bool transition_has_source_guard(
    const ExactTransitionGuardSet &guards,
    const ExactTransitionGuardKind kind,
    const semantic::Index source_id) {
  return std::find_if(
             guards.guards.begin(),
             guards.guards.end(),
             [&](const ExactTransitionGuard &guard) {
               return guard.kind == kind && guard.subject_id == source_id;
             }) != guards.guards.end();
}

inline bool expr_is_runtime_const(const runtime::ExactEvaluationProgram &program,
                                  const semantic::Index expr_idx) {
  const auto kind = static_cast<semantic::ExprKind>(
      program.expr_kind[static_cast<std::size_t>(expr_idx)]);
  return kind == semantic::ExprKind::Impossible ||
         kind == semantic::ExprKind::TrueExpr;
}

inline bool expr_is_simple_event(const runtime::ExactEvaluationProgram &program,
                                 const semantic::Index expr_idx) {
  return static_cast<semantic::ExprKind>(
             program.expr_kind[static_cast<std::size_t>(expr_idx)]) ==
         semantic::ExprKind::Event;
}

inline bool append_ready_requirement(ExactSymbolicTransitionScenario *scenario,
                                     const ExactVariantBuildState &plan,
                                     const semantic::Index expr_idx) {
  const auto &program = plan.program;
  if (expr_is_runtime_const(program, expr_idx)) {
    return true;
  }
  if (expr_is_simple_event(program, expr_idx)) {
    return append_transition_guard(
        &scenario->transition.readiness,
        ExactTransitionGuardKind::SourceBefore,
        program.expr_source_ids[static_cast<std::size_t>(expr_idx)]);
  }
  return append_transition_guard(
      &scenario->transition.readiness,
      ExactTransitionGuardKind::ExprBefore,
      expr_idx);
}

inline bool append_tail_requirement(ExactSymbolicTransitionScenario *scenario,
                                    const ExactVariantBuildState &plan,
                                    const semantic::Index expr_idx) {
  const auto &program = plan.program;
  if (expr_is_runtime_const(program, expr_idx)) {
    return true;
  }
  if (expr_is_simple_event(program, expr_idx)) {
    return append_transition_guard(
        &scenario->transition.guards,
        ExactTransitionGuardKind::SourceAfter,
        program.expr_source_ids[static_cast<std::size_t>(expr_idx)]);
  }
  return append_transition_guard(
      &scenario->transition.guards,
      ExactTransitionGuardKind::ExprAfter,
      expr_idx);
}

inline bool scenario_source_happens_by_transition(
    const ExactSymbolicTransitionScenario &scenario,
    const semantic::Index source_id) {
  if (scenario.transition.release_source_id ==
      source_id) {
    return true;
  }
  return transition_has_source_guard(
      scenario.transition.readiness,
      ExactTransitionGuardKind::SourceBefore,
      source_id);
}

inline bool scenario_source_known_before_active(
    const ExactSymbolicTransitionScenario &scenario,
    const semantic::Index source_id) {
  return transition_has_source_guard(
      scenario.transition.readiness,
      ExactTransitionGuardKind::SourceBefore,
      source_id);
}

inline void append_source_order_fact(
    std::vector<ExactSourceOrderFact> *facts,
    const semantic::Index before_source_id,
    const semantic::Index after_source_id) {
  if (before_source_id == semantic::kInvalidIndex ||
      after_source_id == semantic::kInvalidIndex ||
      before_source_id == after_source_id) {
    return;
  }
  for (const auto &fact : *facts) {
    if (fact.before_source_id == before_source_id &&
        fact.after_source_id == after_source_id) {
      return;
    }
  }
  facts->push_back(ExactSourceOrderFact{before_source_id, after_source_id});
}

inline void append_scenario_source_order_fact(
    ExactSymbolicTransitionScenario *scenario,
    const semantic::Index before_source_id,
    const semantic::Index after_source_id) {
  append_source_order_fact(
      &scenario->transition.source_order_facts,
      before_source_id,
      after_source_id);
}

inline bool append_tail_order_requirement(ExactSymbolicTransitionScenario *scenario,
                                          const ExactVariantBuildState &plan,
                                          const semantic::Index expr_idx,
                                          bool *handled) {
  *handled = false;
  const auto &program = plan.program;
  const auto pos = static_cast<std::size_t>(expr_idx);
  const auto kind = static_cast<semantic::ExprKind>(program.expr_kind[pos]);
  if (kind != semantic::ExprKind::Guard ||
      program.expr_arg_offsets[pos] != program.expr_arg_offsets[pos + 1U]) {
    return true;
  }
  const auto ref = program.expr_ref_child[pos];
  const auto blocker = program.expr_blocker_child[pos];
  if (!expr_is_simple_event(program, ref) ||
      !expr_is_simple_event(program, blocker)) {
    return true;
  }
  const auto ref_source_id =
      program.expr_source_ids[static_cast<std::size_t>(ref)];
  const auto blocker_source_id =
      program.expr_source_ids[static_cast<std::size_t>(blocker)];
  if (!scenario_source_happens_by_transition(*scenario, ref_source_id) ||
      !scenario_source_happens_by_transition(*scenario, blocker_source_id)) {
    return true;
  }
  if (scenario->transition.release_source_id ==
          blocker_source_id &&
      scenario_source_known_before_active(*scenario, ref_source_id)) {
    return false;
  }
  for (const auto &fact :
       scenario->transition.source_order_facts) {
    if (fact.before_source_id == blocker_source_id &&
        fact.after_source_id == ref_source_id) {
      *handled = true;
      return true;
    }
  }
  append_scenario_source_order_fact(scenario, blocker_source_id, ref_source_id);
  *handled = true;
  return true;
}

inline bool scenario_source_known_after_active(
    const ExactSymbolicTransitionScenario &scenario,
    const semantic::Index source_id) {
  return transition_has_source_guard(
      scenario.transition.guards,
      ExactTransitionGuardKind::SourceAfter,
      source_id);
}

inline bool scenario_source_known_before_source(
    const ExactSymbolicTransitionScenario &scenario,
    const semantic::Index before_source_id,
    const semantic::Index after_source_id) {
  if (before_source_id == after_source_id) {
    return false;
  }
  const auto active_source_id =
      scenario.transition.release_source_id;
  if (active_source_id == after_source_id &&
      scenario_source_known_before_active(scenario, before_source_id)) {
    return true;
  }
  if (active_source_id == before_source_id &&
      scenario_source_known_after_active(scenario, after_source_id)) {
    return true;
  }
  for (const auto &fact :
       scenario.transition.source_order_facts) {
    if (fact.before_source_id == before_source_id &&
        fact.after_source_id == after_source_id) {
      return true;
    }
  }
  return false;
}

inline bool expr_certainly_not_completed_by_active(
    const ExactVariantBuildState &plan,
    const ExactSymbolicTransitionScenario &scenario,
    const semantic::Index expr_idx);

inline bool expr_children_any_not_completed_by_active(
    const ExactVariantBuildState &plan,
    const ExactSymbolicTransitionScenario &scenario,
    const ExactIndexSpan children) {
  const auto &program = plan.program;
  for (semantic::Index i = 0; i < children.size; ++i) {
    const auto child = program.expr_args[
        static_cast<std::size_t>(children.offset + i)];
    if (expr_certainly_not_completed_by_active(plan, scenario, child)) {
      return true;
    }
  }
  return false;
}

inline bool expr_children_all_not_completed_by_active(
    const ExactVariantBuildState &plan,
    const ExactSymbolicTransitionScenario &scenario,
    const ExactIndexSpan children) {
  if (children.empty()) {
    return false;
  }
  const auto &program = plan.program;
  for (semantic::Index i = 0; i < children.size; ++i) {
    const auto child = program.expr_args[
        static_cast<std::size_t>(children.offset + i)];
    if (!expr_certainly_not_completed_by_active(plan, scenario, child)) {
      return false;
    }
  }
  return true;
}

inline bool expr_certainly_not_completed_by_active(
    const ExactVariantBuildState &plan,
    const ExactSymbolicTransitionScenario &scenario,
    const semantic::Index expr_idx) {
  const auto &program = plan.program;
  const auto pos = static_cast<std::size_t>(expr_idx);
  const auto kind = static_cast<semantic::ExprKind>(program.expr_kind[pos]);
  switch (kind) {
  case semantic::ExprKind::Impossible:
    return true;
  case semantic::ExprKind::TrueExpr:
    return false;
  case semantic::ExprKind::Event: {
    // A pending pool may still tie its releasing member.
    const auto id = program.expr_source_ids[pos];
    return id < program.layout.n_leaves && scenario_source_known_after_active(scenario, id);
  }
  case semantic::ExprKind::And:
    return expr_children_any_not_completed_by_active(
        plan,
        scenario,
        ExactIndexSpan{
            program.expr_arg_offsets[pos],
            static_cast<semantic::Index>(
                program.expr_arg_offsets[pos + 1U] -
                program.expr_arg_offsets[pos])});
  case semantic::ExprKind::Or:
    return expr_children_all_not_completed_by_active(
        plan,
        scenario,
        ExactIndexSpan{
            program.expr_arg_offsets[pos],
            static_cast<semantic::Index>(
                program.expr_arg_offsets[pos + 1U] -
                program.expr_arg_offsets[pos])});
  case semantic::ExprKind::Guard: {
    const auto ref = program.expr_ref_child[pos];
    if (expr_certainly_not_completed_by_active(plan, scenario, ref)) {
      return true;
    }
    const auto blocker = program.expr_blocker_child[pos];
    if (!expr_is_simple_event(program, ref) ||
        !expr_is_simple_event(program, blocker)) {
      return false;
    }
    const auto a = program.expr_source_ids[blocker], b = program.expr_source_ids[ref];
    return a < program.layout.n_leaves && b < program.layout.n_leaves &&
        scenario_source_known_before_source(scenario, a, b);
  }
  case semantic::ExprKind::Not:
    return false;
  }
  return false;
}

inline bool append_transition_relation(
    ExactSymbolicTransitionScenario *scenario,
    const semantic::Index source_id,
    const ExactRelation relation) {
  if (source_id == semantic::kInvalidIndex ||
      relation == ExactRelation::Unknown) {
    return false;
  }
  auto &relation_template = scenario->transition.relation_template;
  for (std::size_t i = 0; i < relation_template.source_ids.size(); ++i) {
    if (relation_template.source_ids[i] == source_id) {
      return relation_template.relations[i] == relation;
    }
  }
  relation_template.source_ids.push_back(source_id);
  relation_template.relations.push_back(relation);
  return true;
}

inline bool append_source_truth_constraints(
    const ExactVariantBuildState &plan,
    const semantic::Index source_id,
    const ExactRelation relation,
    ExactSymbolicTransitionScenario *scenario) {
  if (!append_transition_relation(scenario, source_id, relation)) {
    return false;
  }
  const auto leaf_count = plan.program.layout.n_leaves;
  if (source_id >= leaf_count) {
    return true;
  }
  if (relation == ExactRelation::After) {
    return true;
  }
  const auto pos = static_cast<std::size_t>(source_id);
  const auto &leaf = plan.program.leaf_descriptors[pos];
  const auto onset_kind = static_cast<semantic::OnsetKind>(
      leaf.onset_kind);
  if (onset_kind == semantic::OnsetKind::Absolute) {
    return true;
  }
  return append_source_truth_constraints(
      plan,
      leaf.onset_source_id,
      ExactRelation::Before,
      scenario);
}

inline bool expand_member_subsets(
    const std::vector<semantic::Index> &members,
    const int k,
    const int active_idx,
    const int member_idx,
    const int before_needed,
    std::vector<int> *before_indices,
    std::vector<std::vector<int>> *subsets) {
  if (before_needed < 0) {
    return false;
  }
  if (member_idx == static_cast<int>(members.size())) {
    if (before_needed == 0) {
      subsets->push_back(*before_indices);
      return true;
    }
    return false;
  }
  if (member_idx == active_idx) {
    return expand_member_subsets(
        members, k, active_idx, member_idx + 1, before_needed, before_indices, subsets);
  }
  if (before_needed > 0) {
    before_indices->push_back(member_idx);
    expand_member_subsets(
        members, k, active_idx, member_idx + 1, before_needed - 1, before_indices, subsets);
    before_indices->pop_back();
  }
  expand_member_subsets(
      members, k, active_idx, member_idx + 1, before_needed, before_indices, subsets);
  return true;
}

inline ExactSymbolicTransitionScenario make_source_release_transition_scenario(
    const semantic::Index source_id) {
  ExactSymbolicTransitionScenario scenario;
  scenario.transition.release_source_id = source_id;
  return scenario;
}

inline std::vector<ExactSymbolicTransitionScenario> build_source_transition_scenarios(
    const ExactVariantBuildState &plan,
    const semantic::Index source_id) {
  std::vector<ExactSymbolicTransitionScenario> out;
  const auto leaf_count = plan.program.layout.n_leaves;
  if (source_id < leaf_count) {
    auto scenario = make_source_release_transition_scenario(source_id);
    if (!append_source_truth_constraints(
            plan, source_id, ExactRelation::At, &scenario)) {
      return out;
    }
    out.push_back(std::move(scenario));
    return out;
  }

  const auto pool_idx = static_cast<std::size_t>(source_id - leaf_count);
  const auto begin = plan.program.pool_member_offsets[pool_idx];
  const auto end = plan.program.pool_member_offsets[pool_idx + 1U];
  const auto k = plan.program.pool_k[pool_idx];
  if (k < 1 || k > static_cast<int>(end - begin)) {
    return out;
  }
  if (plan.pool_transition_can_stay_aggregate[pool_idx] != 0U) {
    auto scenario = make_source_release_transition_scenario(source_id);
    if (append_source_truth_constraints(
            plan, source_id, ExactRelation::At, &scenario)) {
      out.push_back(std::move(scenario));
    }
    return out;
  }
  std::vector<semantic::Index> members;
  members.reserve(static_cast<std::size_t>(end - begin));
  for (semantic::Index i = begin; i < end; ++i) {
    members.push_back(
        plan.program.pool_member_source_ids[static_cast<std::size_t>(i)]);
  }

  for (int active_idx = 0; active_idx < static_cast<int>(members.size()); ++active_idx) {
    std::vector<std::vector<int>> before_subsets;
    std::vector<int> current;
    expand_member_subsets(
        members, k, active_idx, 0, k - 1, &current, &before_subsets);
    for (const auto &subset : before_subsets) {
      auto scenario = make_source_release_transition_scenario(
          members[static_cast<std::size_t>(active_idx)]);
      if (!append_source_truth_constraints(
              plan,
              members[static_cast<std::size_t>(active_idx)],
              ExactRelation::At,
              &scenario)) {
        continue;
      }
      bool ok = true;
      for (int member_idx = 0; member_idx < static_cast<int>(members.size()); ++member_idx) {
        if (member_idx == active_idx) {
          continue;
        }
        const bool is_before =
            std::find(subset.begin(), subset.end(), member_idx) != subset.end();
        const auto relation =
            is_before ? ExactRelation::Before : ExactRelation::After;
        const auto member_source_id = members[static_cast<std::size_t>(member_idx)];
        ok = append_transition_guard(
                 is_before
                     ? &scenario.transition.readiness
                     : &scenario.transition.guards,
                 is_before ? ExactTransitionGuardKind::SourceBefore
                           : ExactTransitionGuardKind::SourceAfter,
                 member_source_id) &&
             append_source_truth_constraints(
                 plan,
                 member_source_id,
                 relation,
                 &scenario);
        if (!ok) {
          ok = false;
          break;
        }
      }
      if (!ok) {
        continue;
      }
      out.push_back(std::move(scenario));
    }
  }
  return out;
}

inline std::vector<ExactSymbolicTransitionScenario> build_expr_transition_scenarios(
    const ExactVariantBuildState &plan,
    const semantic::Index expr_idx);

inline bool merge_coincident_transition_requirements(
    ExactSymbolicTransitionScenario *scenario,
    const ExactSymbolicTransitionScenario &other) {
  if (scenario->transition.release_source_id !=
      other.transition.release_source_id) {
    return false;
  }
  for (const auto &guard : other.transition.readiness.guards) {
    append_transition_guard(
        &scenario->transition.readiness, guard.kind, guard.subject_id);
  }
  for (const auto &guard : other.transition.guards.guards) {
    append_transition_guard(
        &scenario->transition.guards, guard.kind, guard.subject_id);
  }
  for (const auto &fact : other.transition.source_order_facts) {
    append_scenario_source_order_fact(
        scenario, fact.before_source_id, fact.after_source_id);
  }
  const auto &relations = other.transition.relation_template;
  for (std::size_t i = 0; i < relations.source_ids.size(); ++i) {
    if (!append_transition_relation(
            scenario, relations.source_ids[i], relations.relations[i])) {
      return false;
    }
  }
  return true;
}

inline std::vector<ExactSymbolicTransitionScenario> build_logical_transition_scenarios(
    const ExactVariantBuildState &plan,
    const std::vector<semantic::Index> &children,
    const semantic::ExprKind kind) {
  const auto &program = plan.program;
  std::vector<semantic::Index> normalized_children;
  normalized_children.reserve(children.size());
  for (const auto child : children) {
    const auto child_kind = static_cast<semantic::ExprKind>(
        program.expr_kind[static_cast<std::size_t>(child)]);
    if (child_kind == semantic::ExprKind::Impossible) {
      if (kind == semantic::ExprKind::Or) continue;
      return {};
    }
    if (child_kind == semantic::ExprKind::TrueExpr) {
      continue;
    }
    normalized_children.push_back(child);
  }
  std::vector<std::vector<ExactSymbolicTransitionScenario>> child_scenarios(
      normalized_children.size());
  for (std::size_t i = 0; i < normalized_children.size(); ++i) {
    child_scenarios[i] =
        build_expr_transition_scenarios(plan, normalized_children[i]);
    if (kind == semantic::ExprKind::Or && child_scenarios[i].empty() &&
        !plan.expr_kernels[normalized_children[i]].has_completion) {
      throw std::runtime_error(
          "exact kernel does not support logical-not branches inside first_of()/or outcomes");
    }
  }
  std::vector<ExactSymbolicTransitionScenario> out;
  for (std::size_t active = 0; active < normalized_children.size(); ++active) {
    if (child_scenarios[active].empty()) {
      continue;
    }
    for (const auto &child_scenario : child_scenarios[active]) {
      std::vector<ExactSymbolicTransitionScenario> branches{child_scenario};
      for (std::size_t other = 0; other < normalized_children.size(); ++other) {
        if (other == active) {
          continue;
        }
        const auto child = normalized_children[other];
        // A sibling that needs the releasing source cannot finish earlier.
        // In a minimum it adds no tail constraint. In a maximum only its
        // coincident transitions can contribute.
        const auto &siblings = child_scenarios[other];
        if (kind == semantic::ExprKind::Or && siblings.empty()) continue;
        const bool needs_release = !siblings.empty() &&
            std::all_of(siblings.begin(), siblings.end(), [&](const auto &candidate) {
              return scenario_source_happens_by_transition(
                  candidate, child_scenario.transition.release_source_id);
            });
        if (kind == semantic::ExprKind::Or && needs_release) continue;
        std::vector<ExactSymbolicTransitionScenario> next;
        for (const auto &branch : branches) {
          auto scenario = branch;
          bool ok = true;
          if (kind == semantic::ExprKind::And) {
            // A child sharing the releasing source contributes its own
            // prerequisites, not a requirement that the release happened earlier.
            for (const auto &tied : siblings) {
              auto coincident = branch;
              if (merge_coincident_transition_requirements(&coincident, tied)) {
                next.push_back(std::move(coincident));
              }
            }
            if (needs_release) continue;
            ok = append_ready_requirement(&scenario, plan, child);
            if (ok && expr_is_simple_event(plan.program, child)) {
              ok = append_source_truth_constraints(
                  plan,
                  plan.program.expr_source_ids[
                      static_cast<std::size_t>(child)],
                  ExactRelation::Before,
                  &scenario);
            }
          } else if (!expr_certainly_not_completed_by_active(
                         plan, scenario, child)) {
            bool tail_order_handled = false;
            ok = append_tail_order_requirement(
                &scenario, plan, child, &tail_order_handled);
            if (ok && !tail_order_handled) {
              ok = append_tail_requirement(&scenario, plan, child);
            }
            if (ok && expr_is_simple_event(plan.program, child)) {
              ok = append_source_truth_constraints(
                  plan,
                  plan.program.expr_source_ids[
                      static_cast<std::size_t>(child)],
                  ExactRelation::After,
                  &scenario);
            }
          }
          if (ok) {
            next.push_back(std::move(scenario));
          }
        }
        branches = std::move(next);
      }
      for (auto &branch : branches) {
        out.push_back(std::move(branch));
      }
    }
  }
  return out;
}

inline std::vector<ExactSymbolicTransitionScenario> build_expr_transition_scenarios(
    const ExactVariantBuildState &plan,
    const semantic::Index expr_idx) {
  const auto &program = plan.program;
  const auto kind = static_cast<semantic::ExprKind>(
      program.expr_kind[static_cast<std::size_t>(expr_idx)]);

  if (kind == semantic::ExprKind::Impossible || kind == semantic::ExprKind::TrueExpr) {
    return {};
  }

  if (kind == semantic::ExprKind::Event) {
    return build_source_transition_scenarios(
        plan,
        program.expr_source_ids[static_cast<std::size_t>(expr_idx)]);
  }

  if (kind == semantic::ExprKind::Not) {
    return {};
  }

  if (kind == semantic::ExprKind::And || kind == semantic::ExprKind::Or) {
    std::vector<semantic::Index> children;
    const auto begin = program.expr_arg_offsets[static_cast<std::size_t>(expr_idx)];
    const auto end = program.expr_arg_offsets[static_cast<std::size_t>(expr_idx + 1)];
    children.reserve(static_cast<std::size_t>(end - begin));
    std::function<void(semantic::Index)> collect_child =
        [&](const semantic::Index child) {
          const auto child_kind = static_cast<semantic::ExprKind>(
              program.expr_kind[static_cast<std::size_t>(child)]);
          if (child_kind == kind) {
            const auto child_begin =
                program.expr_arg_offsets[static_cast<std::size_t>(child)];
            const auto child_end =
                program.expr_arg_offsets[
                    static_cast<std::size_t>(child + 1)];
            for (semantic::Index i = child_begin; i < child_end; ++i) {
              collect_child(program.expr_args[static_cast<std::size_t>(i)]);
            }
            return;
          }
          children.push_back(child);
        };
    for (semantic::Index i = begin; i < end; ++i) {
      collect_child(program.expr_args[static_cast<std::size_t>(i)]);
    }
    return build_logical_transition_scenarios(plan, children, kind);
  }

  if (kind == semantic::ExprKind::Guard) {
    auto scenarios = build_expr_transition_scenarios(plan, program.expr_ref_child[expr_idx]);
    // A blocker must finish strictly earlier. A tied release cannot block
    // itself. For first_of(), every child must clear the same deadline.
    const auto allowed = [&](auto &&self, ExactSymbolicTransitionScenario &scenario,
                             semantic::Index blocker) -> bool {
      const auto &kernel = plan.expr_kernels[blocker];
      if (kernel.kind == semantic::ExprKind::Or) {
        for (semantic::Index i = 0; i < kernel.children.size; ++i) {
          if (!self(self, scenario, program.expr_args[kernel.children.offset + i])) return false;
        }
        return true;
      }
      if (kernel.kind == semantic::ExprKind::Event) {
        const auto source = kernel.event_source_id;
        if (source == scenario.transition.release_source_id) return true;
        if (!append_source_truth_constraints(plan, source, ExactRelation::After, &scenario)) return false;
      }
      return append_tail_requirement(&scenario, plan, blocker);
    };
    scenarios.erase(std::remove_if(scenarios.begin(), scenarios.end(), [&](auto &scenario) {
      return !allowed(allowed, scenario, program.expr_blocker_child[expr_idx]);
    }), scenarios.end());
    return scenarios;
  }

  throw std::runtime_error("unsupported exact outcome expression");
}

inline void canonicalize_transition_relation_template(
    ExactRelationTemplate *relation_template) {
  std::vector<std::pair<semantic::Index, ExactRelation>> relation_pairs;
  relation_pairs.reserve(relation_template->source_ids.size());
  for (std::size_t i = 0; i < relation_template->source_ids.size(); ++i) {
    const auto source_id = relation_template->source_ids[i];
    if (source_id == semantic::kInvalidIndex) {
      continue;
    }
    relation_pairs.emplace_back(source_id, relation_template->relations[i]);
  }
  std::sort(
      relation_pairs.begin(),
      relation_pairs.end(),
      [](const auto &lhs, const auto &rhs) { return lhs.first < rhs.first; });
  relation_template->source_ids.clear();
  relation_template->relations.clear();
  relation_template->source_ids.reserve(relation_pairs.size());
  relation_template->relations.reserve(relation_pairs.size());
  for (const auto &[source_id, relation] : relation_pairs) {
    if (!relation_template->source_ids.empty() &&
        relation_template->source_ids.back() == source_id) {
      if (relation_template->relations.back() != relation) {
        throw std::runtime_error(
            "symbolic transition relation template has conflicting source relation");
      }
      continue;
    }
    relation_template->source_ids.push_back(source_id);
    relation_template->relations.push_back(relation);
  }
}

// Projection emits one entry per competing outcome. Share its immutable
// scenarios across targets, even when a reduced expression has several uses.
inline std::vector<ExactCompetitorRegionPlan> compile_target_competitors(
    const ExactVariantBuildState &plan, const semantic::Index target,
    const std::vector<semantic::Index> &roots) {
  const auto &program = plan.program;
  const auto begin = program.outcome_competitor_offsets[target];
  const auto end = program.outcome_competitor_offsets[target + 1];
  std::vector<ExactCompetitorRegionPlan> competitors;
  competitors.reserve(end - begin);
  for (auto pos = begin; pos < end; ++pos) {
    const auto root = roots[pos];
    if (root == semantic::kInvalidIndex || plan.scenarios_by_expr[root].empty()) continue;
    const auto index = program.outcome_competitor_indices[pos];
    competitors.push_back({root, index, index < target, plan.scenarios_by_expr[root]});
  }
  return competitors;
}

inline void compile_exact_outcome_transition_scenarios(
    ExactVariantBuildState *plan, const std::size_t n_outcome_codes,
    const std::vector<semantic::Index> &competitor_roots) {
  plan->outcome_index_by_code.assign(n_outcome_codes + 1U, semantic::kInvalidIndex);
  const auto &program = plan->program;
  plan->scenarios_by_expr.resize(plan->expr_kernels.size());
  std::vector<bool> needed(plan->expr_kernels.size());
  for (const auto root : competitor_roots)
    if (root != semantic::kInvalidIndex) needed[root] = true;
  for (std::size_t i = 0; i < program.outcome_expr_root.size(); ++i) {
    needed[program.outcome_expr_root[i]] = true;
    const auto outcome_code = program.outcome_codes[i];
    if (outcome_code == semantic::kInvalidIndex ||
        static_cast<std::size_t>(outcome_code) >=
            plan->outcome_index_by_code.size()) {
      throw std::runtime_error("exact program contains invalid outcome code");
    }
    plan->outcome_index_by_code[static_cast<std::size_t>(outcome_code)] =
        static_cast<semantic::Index>(i);
  }
  for (semantic::Index id = 0; id < static_cast<semantic::Index>(needed.size()); ++id) {
    if (!needed[id]) continue;
    auto &scenarios = plan->scenarios_by_expr[id];
    scenarios = build_expr_transition_scenarios(*plan, id);
    for (auto &scenario : scenarios)
      canonicalize_transition_relation_template(&scenario.transition.relation_template);
  }
}

} // namespace detail
} // namespace accumulatr::eval

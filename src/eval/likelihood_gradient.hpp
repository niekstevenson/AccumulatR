#pragma once

#include "compiled_gradient.hpp"
#include "likelihood_context.hpp"

namespace accumulatr::eval::detail::gradient {

struct Trial : Evaluator {
  [[gnu::always_inline]] Value trigger_weight(const ExactCompiledTriggerState &state) {
    Value weight = 1;
    for (int j = 0; j < state.weight_terms.size; ++j) {
      const auto &term = plan.trigger_state_table.weight_terms[state.weight_terms.offset + j];
      const Value q = param(term.leaf_index, 0);
      weight = tape.mul(weight, term.shared_started ? tape.complement(q) : q);
    }
    return weight;
  }

  Value event(int id, Time time, int depth = 0) {
    times[0] = time;
    Value sum;
    for (const auto &state : plan.trigger_state_table.states) {
      started = exact_compiled_trigger_shared_started(plan, state);
      const auto weight = trigger_weight(state);
      sum = tape.add(sum, tape.mul(weight, root(id, depth)));
    }
    return sum;
  }

  Value no_response() {
    if (plan.no_response.guaranteed_completion) return 0;
    if (!plan.no_response.silent_states.empty()) {
      Value sum;
      for (const auto &state : plan.no_response.silent_states)
        sum = tape.add(sum, trigger_weight(state));
      return sum;
    }
    const auto &p = *plan.geometry;
    Value result = 1;
    for (int j = 0; j < p.layout.n_triggers; ++j)
      result = tape.mul(result, param(p.trigger_member_indices[p.trigger_member_offsets[j]], 0));
    return result;
  }

  Value observation(const ObservationProbabilityPlan &obs, double time, double floor) {
    using K = ObservationPlanOpKind;
    auto &values = work.observations;
    values.resize(obs.ops.size());
    for (size_t j = 0; j < obs.ops.size(); ++j) {
      const auto &op = obs.ops[j];
      auto &v = values[j];
      switch (op.kind) {
      case K::Constant:
        v = op.value_kind == ObservationPlanValueKind::Log ? std::exp(op.constant) : op.constant;
        break;
      case K::LogDensity:
      case K::FiniteOutcomeProbability:
      case K::FiniteOutcomeComplement: {
        const auto &out = plan.compiled_outcomes[plan.outcome_index_by_code[op.semantic_code]];
        if (op.kind == K::LogDensity) {
          v = tape.mul(event(out.total_probability_root_id, {time}), op.weight);
          if (!(v.x > 0) || !std::isfinite(v.x)) v = floor;
        } else {
          const auto id = op.kind == K::FiniteOutcomeComplement ?
              out.terminal_survival_root_id : out.terminal_probability_root_id;
          v = tape.mul(probability(event(id, {INFINITY})), op.weight);
        }
        break;
      }
      case K::NoResponseProbability: v = no_response(); break;
      case K::WeightedSum:
      case K::Complement:
      case K::Log:
        v = 0;
        for (int k = 0; k < op.children.size; ++k)
          v = tape.add(v, values[obs.child_ops[op.children.offset + k]]);
        if (op.kind == K::Complement) v = probability(tape.complement(v));
        break;
      }
    }
    return values[obs.root];
  }

  Value interval(const ExactResponseScheduleGroup &group, double lower, double upper) {
    if (group.terms.empty()) return 0;
    if (group.measure == ExactResponseMeasure::Survival)
      return event(plan.finite_response_survival_root_id, {lower});
    if (!(upper > lower)) return 0;
    if (group.complete_outcome_partition && plan.no_response.direct_leaf_race) {
      const auto id = plan.finite_response_survival_root_id;
      auto a = std::isinf(lower) ? Value(1) : event(id, {std::max(0., lower)});
      auto b = std::isinf(upper) ? no_response() : event(id, {upper});
      return probability(tape.sub(a, b));
    }
    auto &part = work.frame(0).partition;
    part.reset(std::max(0., lower), upper);
    const auto density = [&](int i) { return plan.compiled_outcomes[i].total_probability_root_id; };
    if (group.complete_outcome_partition) split(part, plan.finite_response_density_root_id, 0, 0);
    else for (const auto &term : group.terms) split(part, density(term.target), 0, 0);
    return part.integrate(tape, [&](Time t) {
      if (group.complete_outcome_partition) return event(plan.finite_response_density_root_id, t, 1);
      Value sum;
      for (const auto &term : group.terms)
        sum = tape.add(sum, tape.mul(event(density(term.target), t, 1), term.weight));
      return sum;
    });
  }

  Value component(const ComponentMixturePlan &mix, int index, int columns) {
    if (index < 0) return 1;
    const int code = mix.present_component_codes[index];
    auto weight = [&](int i) {
      const auto &c = mix.component_by_code[i];
      return c.weight_param_index < 0 ? Value(c.fixed_weight) :
          cell(0, columns - mix.weight_param_count + c.weight_param_index);
    };
    if (mix.mode == ComponentMixtureMode::Fixed || code != mix.reference_component_code)
      return weight(code);
    Value other;
    for (int i : mix.present_component_codes) if (i != code) other = tape.add(other, weight(i));
    return tape.complement(other);
  }

  void accumulate(Value v, int columns, double *out, bool direct = false) {
    if (direct && (!(v.x > 0) || !std::isfinite(v.x))) return;
    const int inputs = leaves * columns;
    tape.reverse(v, inputs);
    for (int i : tape.touched) {
      auto &d = tape.nodes[i].adjoint;
      out[row + i % leaves + (i / leaves) * matrix.nrow] += direct ? d / v.x : d;
      d = 0;
    }
    tape.touched.clear();
  }
};

inline void evaluate(const NativeLikelihoodContext &ctx, const ObservationLikelihoodSchedule &schedule,
                     const ParamMatrixView &matrix, int columns, const int *ok, double min_ll,
                     const double *loglik, double *out, Workspace &work) {
  const int leaves = ctx.global_leaf_count;
  const auto size = size_t(matrix.nrow) * columns;
  const bool direct = schedule.direct_trial_values;
  const bool truncated = !schedule.truncated_trials.empty();
  const double floor = direct ? std::exp(min_ll) : 0;
  if (!direct) work.numerator.assign(schedule.trial_count, 0);
  if (truncated) {
    work.denominator.assign(schedule.trial_count, 0);
    work.normalization.assign(size, 0);
  }
  auto &tape = work.tape;
  tape.relative_tolerance = ctx.gradient_rtol;
  auto trial = [&](int variant, const ExactVariantPlan &plan, const ParamMatrixView &p) {
    work.integrals.clear();
    work.times.assign(plan.compiled_math.time_slot_count, {});
    work.times[int(CompiledMathTimeSlot::Infinity)] = {INFINITY};
    return Trial{{work, plan, p, ctx.exact_leaf_row_offsets_by_variant[variant].data(), leaves}};
  };
  auto begin = [&](Trial &t, const ObservationScheduleEntry &e) {
    t.row = e.row_offset;
    work.times[0] = {e.observed_time};
    tape.reset(leaves * columns);
    return t.component(ctx.component_mixture, e.component_weight_index, columns);
  };
  auto add = [&](Trial &t, Value value, size_t i) {
    if (direct && loglik[i] == min_ll) return;
    if (!direct) work.numerator[i] += value.x;
    t.accumulate(value, columns, out, direct);
  };
  for (const auto &g : schedule.groups) {
    if (g.fused_score) continue;
    auto t = trial(g.variant_index, ctx.exact_plans[g.variant_index], matrix);
    for (const auto &e : g.entries) {
      if (!trial_is_selected(ok, e.trial_index)) continue;
      const auto w = begin(t, e);
      add(t, tape.mul(w, t.observation(*g.plan, e.observed_time, floor)), e.trial_index);
    }
  }
  const ParamMatrixView distribution(matrix.base, matrix.nrow, matrix.onset);
  for (const auto &g : schedule.ranked_groups) {
    auto t = trial(g.variant_index, *g.plan, distribution);
    for (const auto &e : g.entries) {
      if (!trial_is_selected(ok, e.trial_index)) continue;
      const auto w = begin(t, e);
      const auto &slots = g.plan->observation_time_slots;
      for (size_t k = 0; k + 1 < slots.size(); ++k)
        work.times[slots[k]] = {schedule.ranked_columns.times[k + 1][t.row]};
      const auto last = schedule.ranked_columns.times[slots.size()][t.row];
      add(t, tape.mul(w, t.event(g.plan->joint_probability_root_id, {last})), e.trial_index);
    }
  }
  if (direct) return;
  for (const auto &g : schedule.response_groups) {
    auto t = trial(g.variant_index, ctx.exact_plans[g.variant_index], distribution);
    for (const auto &e : g.entries) {
      const size_t i = e.observation.trial_index;
      if (!trial_is_selected(ok, i)) continue;
      auto w = begin(t, e.observation);
      auto none = g.nonresponse_plan ? t.observation(*g.nonresponse_plan, INFINITY, 0) : Value(0);
      if (e.nonresponse) {
        add(t, tape.mul(w, none), i);
        for (auto &node : tape.nodes) node.adjoint = 0;
      }
      auto p = tape.mul(w, tape.add(none, t.interval(g, e.lower, e.upper)));
      if (e.denominator) {
        work.denominator[i] += p.x;
        t.accumulate(p, columns, work.normalization.data());
      } else add(t, p, i);
    }
  }
  for (size_t i = 0; i < schedule.trial_count; ++i) {
    const double p = work.numerator[i];
    const bool active = p > 0 && loglik[i] > min_ll;
    const bool normalize = truncated && work.denominator[i] > 0;
    for (int j = 0; j < columns; ++j) {
      const size_t start = i * leaves + j * size_t(matrix.nrow);
      for (size_t k = start; k < start + leaves; ++k)
        out[k] = active ? out[k] / p - (normalize ? work.normalization[k] / work.denominator[i] : 0) : 0;
    }
  }
}

} // namespace accumulatr::eval::detail::gradient

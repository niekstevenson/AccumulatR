#pragma once

#include <limits>
#include <utility>

#include "eval_query.hpp"
#include "exact_step_distribution.hpp"
#include "exact_observation_compiler.hpp"
#include "trial_data.hpp"
#include "../compile/exact_evaluation_program_lowering.hpp"

namespace accumulatr::eval {
namespace detail {

struct ExactTrialColumns {
  std::vector<const int *> labels;
  std::vector<const double *> times;
};

struct ExactTrialView {
  R_xlen_t row{0};
  int rank_count{0};
  const ExactTrialColumns *columns{nullptr};
};

inline ExactTrialColumns make_exact_trial_columns(
    SEXP dataSEXP,
    const PreparedTrialLayout &layout) {
  ExactTrialColumns columns;
  const int max_rank = layout.max_rank;
  columns.labels.assign(static_cast<std::size_t>(max_rank + 1), nullptr);
  columns.times.assign(static_cast<std::size_t>(max_rank + 1), nullptr);
  for (int rank = 1; rank <= max_rank; ++rank) {
    columns.labels[static_cast<std::size_t>(rank)] =
        INTEGER(VECTOR_ELT(
            dataSEXP,
            layout.label_cols[static_cast<std::size_t>(rank)]));
    columns.times[static_cast<std::size_t>(rank)] =
        REAL(VECTOR_ELT(
            dataSEXP,
            layout.time_cols[static_cast<std::size_t>(rank)]));
  }
  return columns;
}

inline double exact_trial_view_rt(const ExactTrialView &view,
                                  const std::size_t rank_idx) {
  return view.columns->times[rank_idx + 1U][view.row];
}

inline void build_exact_plan_cache(
    const compile::CompiledModel &compiled,
    const std::unordered_map<std::string, semantic::Index> &component_code_by_id,
    const std::unordered_map<std::string, semantic::Index> &outcome_code_by_label,
    const std::size_t n_component_codes,
    const std::size_t n_outcome_codes,
    std::vector<semantic::Index> *variant_index_by_component_code,
    std::vector<ExactVariantPlan> *plans,
    std::vector<ExactComplexityMetrics> *complexity_metrics_by_variant = nullptr) {
  variant_index_by_component_code->assign(
      n_component_codes + 1U,
      semantic::kInvalidIndex);
  plans->clear();
  plans->reserve(compiled.variants.size());
  if (complexity_metrics_by_variant != nullptr) {
    complexity_metrics_by_variant->clear();
    complexity_metrics_by_variant->reserve(compiled.variants.size());
  }
  for (const auto &variant : compiled.variants) {
    const auto plan_index = static_cast<semantic::Index>(plans->size());
    const auto component_it = component_code_by_id.find(variant.component_id);
    if (component_it == component_code_by_id.end()) {
      throw std::runtime_error(
          "exact evaluator found no prepared component code for '" +
          variant.component_id + "'");
    }
    (*variant_index_by_component_code)[static_cast<std::size_t>(component_it->second)] =
        plan_index;
    auto evaluation_program =
        accumulatr::compile::lower_exact_evaluation_program(
            variant,
            outcome_code_by_label);
    ExactComplexityMetrics metrics;
    plans->push_back(
        make_exact_variant_plan(
            std::move(evaluation_program),
            n_outcome_codes,
            complexity_metrics_by_variant == nullptr ? nullptr : &metrics));
    if (complexity_metrics_by_variant != nullptr) {
      complexity_metrics_by_variant->push_back(metrics);
    }
  }
}

inline bool exact_has_single_unweighted_trigger_state(
    const ExactVariantPlan &plan) noexcept {
  const auto &states = plan.trigger_state_table.states;
  return states.size() == 1U && states.front().weight_terms.empty();
}

inline void exact_unranked_target_density_lanes(
    const ExactVariantPlan &plan,
    const ObservationLaneBatchView lanes,
    const semantic::Index target_idx,
    ExactStepLaneWorkspace *workspace,
    std::vector<double> *out) {
  const auto lane_count = lanes.size;
  const auto &trigger_states = plan.trigger_state_table.states;
  out->resize(lane_count);
  if (lane_count == 0U) {
    return;
  }
  auto &values = workspace->input_values;
  if (exact_has_single_unweighted_trigger_state(plan)) {
    const auto &compiled_state = trigger_states.front();
    const auto *shared_started =
        exact_compiled_trigger_shared_started(plan, compiled_state);
    auto &frame = workspace->prepare_initial(
        lanes,
        shared_started);
    evaluate_exact_outcome_density_lanes(
        plan,
        &frame,
        lane_count,
        target_idx,
        workspace,
        out);
    return;
  }

  for (std::size_t state_index = 0U;
       state_index < trigger_states.size();
       ++state_index) {
    const auto &compiled_state = trigger_states[state_index];
    const bool fixed_weight = compiled_state.weight_terms.empty();
    if (!fixed_weight) {
      exact_compiled_trigger_state_weights_lanes(
          plan,
          lanes,
          lane_count,
          compiled_state,
          &workspace->trigger_weights);
    }
    const auto *shared_started =
        exact_compiled_trigger_shared_started(plan, compiled_state);
    auto &frame = workspace->prepare_initial(
        lanes,
        shared_started);
    evaluate_exact_outcome_density_lanes(
        plan,
        &frame,
        lane_count,
        target_idx,
        workspace,
        &values);
    for (std::size_t lane = 0U; lane < lane_count; ++lane) {
      const double value = values[lane];
      const double weight = fixed_weight
                                ? 1.0
                                : workspace->trigger_weights[lane];
      double &total = (*out)[lane];
      if (state_index == 0U) {
        total = weight > 0.0 ? weight * value : 0.0;
      } else if (weight > 0.0) {
        total += weight * value;
      }
      if (state_index + 1U == trigger_states.size() &&
          (!std::isfinite(total) || !(total > 0.0))) {
        total = 0.0;
      }
    }
  }
}

inline void exact_finite_outcome_probability_lanes(
    const ExactVariantPlan &plan, const ObservationLaneBatchView lanes,
    const semantic::Index target, ExactStepLaneWorkspace *workspace,
    std::vector<double> *out, const bool complement = false) {
  out->assign(lanes.size, 0.0);
  workspace->terminal_times.assign(lanes.size, std::numeric_limits<double>::infinity());
  workspace->executor.terminal_relative_tolerance =
      plan.compiled_outcomes[target].terminal_relative_tolerance[complement];
  for (const auto &state : plan.trigger_state_table.states) {
    exact_compiled_trigger_state_weights_lanes(plan, lanes, lanes.size,
        state, &workspace->trigger_weights);
    auto &frame = workspace->prepare_initial(lanes,
        exact_compiled_trigger_shared_started(plan, state));
    frame.set_time_plane(static_cast<semantic::Index>(CompiledMathTimeSlot::Observed),
        workspace->terminal_times.data(), lanes.size);
    evaluate_compiled_lane_root(plan,
        complement ? plan.compiled_outcomes[target].terminal_survival_root_id
                   : plan.compiled_outcomes[target].terminal_probability_root_id,
        &workspace->executor, &frame, lanes.size, &workspace->input_values);
    for (std::size_t i = 0; i < lanes.size; ++i)
      (*out)[i] += workspace->trigger_weights[i] *
          workspace->input_values[i];
  }
  for (auto &value : *out) value = clamp_probability(value);
}

inline void exact_terminal_no_response_probability_lanes(
    const ExactVariantPlan &plan,
    const ObservationLaneBatchView lanes,
  ExactStepLaneWorkspace *workspace,
  std::vector<double> *out) {
  const auto lane_count = lanes.size;
  out->assign(lane_count, 0.0);
  auto &products = workspace->input_weights;
  for (const auto &compiled_state : plan.trigger_state_table.states) {
    exact_compiled_trigger_state_weights_lanes(
        plan, lanes, lane_count, compiled_state, &products);
    const auto *shared_started =
        exact_compiled_trigger_shared_started(plan, compiled_state);
    for (const auto leaf_index : plan.no_response.leaf_indices) {
      for (std::size_t lane_index = 0; lane_index < lane_count; ++lane_index) {
        if (products[lane_index] == 0.0) {
          continue;
        }
        products[lane_index] *= exact_leaf_q_for_trigger_state(
            plan.leaf_trigger_index,
            shared_started,
            leaf_index,
            lanes.q(leaf_index, lane_index));
      }
    }
    for (std::size_t lane_index = 0; lane_index < lane_count; ++lane_index) {
      (*out)[lane_index] += products[lane_index];
    }
  }
  for (auto &value : *out) {
    value = clamp_probability(value);
  }
}

struct ExactRankedLane {
  ExactRankedLane(const ParamMatrixView &parameter_matrix,
                  const int *row_map,
                  const int row_offset,
                  const ExactTrialView &observation_)
      : params(parameter_matrix, row_map, row_offset),
        observation(observation_) {}

  ParamView params;
  ExactTrialView observation;
};

constexpr std::size_t kExactRankedTrialTileSize = 256U;

struct ExactRankedLaneWorkspacePool {
  struct Entry {
    std::shared_ptr<const ExactVariantPlan> plan;
    std::unique_ptr<ExactStepLaneWorkspace> workspace;
  };
  ExactStepLaneWorkspace &get(std::size_t index, const std::shared_ptr<const ExactVariantPlan> &plan) {
    if (entries.size() <= index) entries.resize(index + 1U);
    auto &entry = entries[index];
    if (entry.plan != plan) {
      entry.workspace = std::make_unique<ExactStepLaneWorkspace>(*plan);
      entry.plan = plan;
    }
    return *entry.workspace;
  }
  std::vector<Entry> entries;
};

inline void exact_ranked_loglik_lanes(
    const ExactVariantPlan &plan, const ExactRankedLane *lanes,
    const std::size_t count, const double min_ll,
    ExactStepLaneWorkspace *workspace, std::vector<double> *out) {
  out->assign(count, 0.0);
  auto &inputs = workspace->step_inputs;
  inputs.resize(count);
  for (const auto &trigger : plan.trigger_state_table.states) {
    const auto *started = exact_compiled_trigger_shared_started(plan, trigger);
    if (!trigger.weight_terms.empty()) {
      exact_compiled_trigger_state_weights_lanes(plan, lanes, count, trigger, &workspace->trigger_weights);
    }
    for (std::size_t lane = 0; lane < count; ++lane) {
      inputs[lane] = ExactStepLaneInput{&lanes[lane].params, started,
          exact_trial_view_rt(lanes[lane].observation, plan.observation_time_slots.size() - 1U)};
    }
    auto &frame = workspace->prepare(inputs.data(), count);
    for (std::size_t rank = 0; rank + 1U < plan.observation_time_slots.size(); ++rank) {
      const auto slot = plan.observation_time_slots[rank];
      for (std::size_t lane = 0; lane < count; ++lane) {
        frame.time_values[slot * frame.stride + lane] = exact_trial_view_rt(lanes[lane].observation, rank);
      }
      frame.time_valid[slot] = 1U;
    }
    evaluate_compiled_lane_root(plan, plan.joint_probability_root_id,
        &workspace->executor, &frame, count, &workspace->root_values);
    for (std::size_t lane = 0; lane < count; ++lane) {
      (*out)[lane] += (trigger.weight_terms.empty() ? 1.0 : workspace->trigger_weights[lane]) * workspace->root_values[lane];
    }
  }
  for (auto &value : *out) value = value > 0.0 && std::isfinite(value) ? std::log(value) : min_ll;
}

} // namespace detail
} // namespace accumulatr::eval

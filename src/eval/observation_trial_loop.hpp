#pragma once

#include <Rcpp.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <map>
#include <memory>
#include <utility>
#include <vector>

#include "exact_interval.hpp"
#include "exact_sequence.hpp"
#include "observation_component_mixture.hpp"
#include "observation_plan_eval.hpp"
#include "trial_data.hpp"

namespace accumulatr::eval {
namespace detail {

struct ObservationScheduleEntry {
  std::size_t trial_index{0U};
  int row_offset{0};
  double observed_time{NA_REAL};
  semantic::Index component_weight_index{semantic::kInvalidIndex};
  int rank_count{0};
};

struct ObservationScheduleGroup {
  ObservationScheduleGroup(
      const semantic::Index variant_index_,
      const ObservationProbabilityPlan *plan_)
      : variant_index(variant_index_), plan(plan_) {}

  semantic::Index variant_index{semantic::kInvalidIndex};
  const ObservationProbabilityPlan *plan{nullptr};
  std::vector<ObservationScheduleEntry> entries;
  ObservationLaneBatch lanes;
  bool fused_score{false};
};

// A product at one observed time has no intermediate adjoints. Its
// log derivative can be accumulated while evaluating the factors.
inline bool can_accumulate_score(
    const ExactVariantPlan &plan, const ObservationProbabilityPlan &obs) {
  const auto &op = obs.ops[obs.root];
  if (op.kind != ObservationPlanOpKind::LogDensity ||
      !exact_has_single_unweighted_trigger_state(plan)) return false;
  const auto &outcome = plan.compiled_outcomes[plan.outcome_index_by_code[op.semantic_code]];
  const auto &program = plan.compiled_math;
  const auto &exec = program.roots[outcome.total_probability_root_id].execution;
  return exec.kind == CompiledMathExecutionKind::SourceProduct &&
         exec.source_product_ops.observed_leaves;
}

struct ExactResponseScheduleEntry {
  ObservationScheduleEntry observation;
  double lower{0.0};
  double upper{R_PosInf};
  bool denominator{false};
  bool nonresponse{false};
};

struct ExactResponseScheduleGroup {
  ExactResponseScheduleGroup(
      const semantic::Index variant_index_,
      const ExactResponseMeasure measure_,
      const ObservationProbabilityPlan *plan_,
      std::vector<ExactOutcomeTerm> terms_,
      const bool complete_outcome_partition_)
      : variant_index(variant_index_),
        measure(measure_),
        plan(plan_),
        terms(std::move(terms_)),
        complete_outcome_partition(complete_outcome_partition_) {}

  semantic::Index variant_index{semantic::kInvalidIndex};
  ExactResponseMeasure measure{ExactResponseMeasure::Interval};
  const ObservationProbabilityPlan *plan{nullptr};
  const ObservationProbabilityPlan *nonresponse_plan{nullptr};
  std::vector<ExactOutcomeTerm> terms;
  bool complete_outcome_partition{false};
  std::vector<ExactResponseScheduleEntry> entries;
  ObservationLaneBatch lanes;
  std::vector<double> lower;
  std::vector<double> upper;
};

struct ExactRankedScheduleGroup {
  semantic::Index variant_index;
  std::shared_ptr<const ExactVariantPlan> plan;
  std::vector<ObservationScheduleEntry> entries;
};

struct ObservationLikelihoodSchedule {
  std::size_t trial_count{0U};
  std::size_t component_count{0U};
  bool direct_trial_values{false};
  bool needs_reverse{false};
  const double *onset{nullptr};
  ExactTrialColumns ranked_columns;
  std::vector<ObservationScheduleGroup> groups;
  std::vector<ExactResponseScheduleGroup> response_groups;
  std::vector<std::uint8_t> truncated_trials;
  std::vector<ExactRankedScheduleGroup> ranked_groups;
  std::vector<std::size_t> latent_trials;
};

struct ObservationLikelihoodLaneWorkspace {
  explicit ObservationLikelihoodLaneWorkspace(const std::size_t plan_count)
      : observation(plan_count) {
    observation_lanes.reserve(kExactLaneTileSize);
    ranked_lanes.reserve(kExactRankedTrialTileSize);
    active_entries.reserve(kExactLaneTileSize);
    active_response_entries.reserve(kExactLaneTileSize);
    interval_lower.reserve(kExactLaneTileSize);
    interval_upper.reserve(kExactLaneTileSize);
  }

  ObservationLaneWorkspace observation;
  ExactIntervalLaneWorkspace response_interval;
  ExactRankedLaneWorkspacePool ranked;
  ObservationLaneBatch observation_lanes;
  std::vector<ExactRankedLane> ranked_lanes;
  std::vector<const ObservationScheduleEntry *> active_entries;
  std::vector<const ExactResponseScheduleEntry *> active_response_entries;
  std::vector<double> scaled_sums;
  std::vector<double> denominator_loglik;
  std::vector<double> denominator_scaled_sums;
  std::vector<double> latent_weights;
  std::vector<double> component_weights;
  std::vector<double> interval_lower;
  std::vector<double> interval_upper;
};

inline void append_exact_outcome_term(
    const ExactVariantPlan &exact_plan,
    const ObservationProbabilityPlan &observation,
    const semantic::Index op_index,
    std::vector<ExactOutcomeTerm> *terms) {
  const auto &op = observation.ops[static_cast<std::size_t>(op_index)];
  if (op.kind == ObservationPlanOpKind::FiniteOutcomeProbability) {
    const auto target = exact_plan.outcome_index_by_code[
        static_cast<std::size_t>(op.semantic_code)];
    for (auto &term : *terms) {
      if (term.target == target) {
        term.weight += op.weight;
        return;
      }
    }
    terms->push_back(ExactOutcomeTerm{target, op.weight});
    return;
  }
  if (op.kind != ObservationPlanOpKind::WeightedSum) {
    return;
  }
  for (semantic::Index child = 0; child < op.children.size; ++child) {
    append_exact_outcome_term(
        exact_plan,
        observation,
        observation.child_ops[
            static_cast<std::size_t>(op.children.offset + child)],
        terms);
  }
}

inline std::vector<ExactOutcomeTerm> exact_terms_from_observation_plan(
    const ExactVariantPlan &exact_plan,
    const ObservationProbabilityPlan &observation) {
  std::vector<ExactOutcomeTerm> terms;
  if (!observation.empty()) {
    append_exact_outcome_term(
        exact_plan, observation, observation.root, &terms);
  }
  return terms;
}

inline bool exact_terms_form_complete_outcome_partition(
    const ExactVariantPlan &exact_plan,
    const std::vector<ExactOutcomeTerm> &terms) {
  if (terms.size() != exact_plan.compiled_outcomes.size()) {
    return false;
  }
  std::vector<std::uint8_t> seen(terms.size(), 0U);
  for (const auto &term : terms) {
    if (term.target < 0 ||
        static_cast<std::size_t>(term.target) >= seen.size() ||
        term.weight != 1.0 ||
        seen[static_cast<std::size_t>(term.target)] != 0U) {
      return false;
    }
    seen[static_cast<std::size_t>(term.target)] = 1U;
  }
  return true;
}

inline ObservationScheduleGroup &observation_schedule_group(
    std::vector<ObservationScheduleGroup> *groups,
    const semantic::Index variant_index,
    const ObservationProbabilityPlan &plan) {
  for (auto &group : *groups) {
    if (group.variant_index == variant_index && group.plan == &plan) {
      return group;
    }
  }
  groups->emplace_back(variant_index, &plan);
  return groups->back();
}

inline ExactResponseScheduleGroup &exact_response_schedule_group(
    std::vector<ExactResponseScheduleGroup> *groups,
    const semantic::Index variant_index,
    const ExactResponseMeasure measure,
    const ObservationProbabilityPlan &plan,
    const ExactVariantPlan &exact_plan,
    const ObservationProbabilityPlan *nonresponse_plan = nullptr) {
  for (auto &group : *groups) {
    if (group.variant_index == variant_index &&
        group.measure == measure && group.plan == &plan &&
        group.nonresponse_plan == nonresponse_plan) {
      return group;
    }
  }
  auto terms = exact_terms_from_observation_plan(exact_plan, plan);
  const bool complete =
      exact_terms_form_complete_outcome_partition(exact_plan, terms);
  groups->emplace_back(
      variant_index, measure, &plan, std::move(terms), complete);
  groups->back().nonresponse_plan = nonresponse_plan;
  return groups->back();
}

inline Rcpp::NumericVector evaluate_response_probabilities_cached(
    const ComponentMixturePlan &component_mixture,
    const std::vector<ComponentObservationPlan> &component_plans_by_code,
    const std::vector<semantic::Index> &exact_variant_index_by_component_code,
    const std::vector<ExactVariantPlan> &exact_plans,
    const std::vector<std::vector<int>> &exact_leaf_row_offsets_by_variant,
    const std::size_t n_outcomes,
    const std::size_t global_leaf_count,
    SEXP paramsSEXP,
    ObservationLikelihoodLaneWorkspace &work) {
  const std::size_t n = Rf_nrows(paramsSEXP) / global_leaf_count;
  Rcpp::NumericVector probability(n_outcomes + 1);
  if (!n || !n_outcomes) return probability;

  const TrustedParamMatrix params(REAL(paramsSEXP), Rf_nrows(paramsSEXP), Rf_ncols(paramsSEXP),
                                  component_mixture.weight_param_count);
  const ParamMatrixView matrix(params.base, params.nrow);
  const auto &codes = component_mixture.present_component_codes;
  auto &weights = work.latent_weights;
  auto &lanes = work.observation_lanes;
  auto &values = work.observation.group_values;
  auto &visible = work.scaled_sums;
  auto &sums = work.denominator_scaled_sums;
  auto &lane_weights = work.component_weights;

  // All outcomes in a component share the same trial rows and mixture weights.
  for (std::size_t start = 0; start < n; start += kExactLaneTileSize) {
    const auto count = std::min(n - start, kExactLaneTileSize);
    weights.resize(count * codes.size());
    for (std::size_t i = 0; i < count; ++i) {
      resolve_component_weights(component_mixture, params, (start + i) * global_leaf_count,
                                &work.component_weights);
      std::copy_n(work.component_weights.begin(), codes.size(), weights.begin() + i * codes.size());
    }
    for (std::size_t j = 0; j < codes.size(); ++j) {
      const auto variant = exact_variant_index_by_component_code[codes[j]];
      const auto &component = component_plans_by_code[codes[j]];
      const auto &offsets = exact_leaf_row_offsets_by_variant[variant];
      lanes.clear();
      lane_weights.clear();
      for (std::size_t i = 0; i < count; ++i) {
        const double w = weights[i * codes.size() + j];
        if (w <= 0) continue;
        lane_weights.push_back(w);
        lanes.emplace_back(offsets.data(), (start + i) * global_leaf_count, NA_REAL);
      }
      const auto size = lanes.size();
      if (!size) continue;
      const auto evaluate = [&](const ObservationProbabilityPlan &plan) {
        evaluate_observation_lanes(exact_plans, R_NegInf, variant, plan, lanes.view(matrix),
                                   &work.observation, &values);
      };
      visible.resize(size * n_outcomes);
      sums.assign(size, 0.);
      for (std::size_t k = 0; k < n_outcomes; ++k) {
        const auto state = missing_rt_observation_state_code(component, k + 1);
        evaluate(observation_probability_plan_for_state(component, state));
        for (std::size_t i = 0; i < size; ++i) {
          visible[k * size + i] = values[i];
          sums[i] += values[i];
        }
      }

      // Reuse the visible sum when the likelihood takes its complement.
      const auto &none = observation_probability_plan_for_state(
          component, missing_all_observation_state_code());
      const auto &root = none.ops[none.root];
      if (root.kind == ObservationPlanOpKind::Complement) {
        for (std::size_t i = 0; i < size; ++i) values[i] = std::max(0., 1. - sums[i]);
      } else if (root.kind == ObservationPlanOpKind::Constant) {
        values.assign(size, root.constant);
      } else {
        evaluate(none);
      }

      // Keep the smaller mass to avoid cancellation. Normalize before
      // averaging so the result is independent of the batch boundaries.
      for (std::size_t i = 0; i < size; ++i) {
        if (sums[i] < values[i]) {
          probability[n_outcomes] += lane_weights[i] * (1. - sums[i]);
        } else {
          probability[n_outcomes] += lane_weights[i] * values[i];
          if (sums[i] > 0) lane_weights[i] *= (1. - values[i]) / sums[i];
        }
      }
      for (std::size_t k = 0; k < n_outcomes; ++k)
        for (std::size_t i = 0; i < size; ++i)
          probability[k] += lane_weights[i] * visible[k * size + i];
    }
  }
  for (auto &value : probability) value /= n;
  return probability;
}

inline void build_observation_likelihood_schedule(
    const std::vector<ComponentObservationPlan> &component_plans_by_code,
    const bool observation_is_identity,
    const ComponentMixturePlan &component_mixture,
    const std::vector<semantic::Index> &exact_variant_index_by_component_code,
    const std::vector<ExactVariantPlan> &exact_plans,
    const std::vector<std::vector<int>> &exact_leaf_row_offsets_by_variant,
    const std::size_t global_leaf_count,
    SEXP dataSEXP,
  ObservationLikelihoodSchedule *schedule) {
  const auto layout = read_prepared_trial_layout(dataSEXP);
  const SEXP component_column =
      VECTOR_ELT(dataSEXP, layout.component_col);
  const int *component = INTEGER(component_column);
  const bool has_observation_bounds = layout.observation.present();
  const auto observation_data =
      has_observation_bounds
          ? read_prepared_observation_data_view(dataSEXP, layout)
          : PreparedObservationDataView{};
  const int *label =
      INTEGER(VECTOR_ELT(dataSEXP, layout.label_cols[1]));
  const double *rt =
      REAL(VECTOR_ELT(dataSEXP, layout.time_cols[1]));

  schedule->trial_count =
      static_cast<std::size_t>(XLENGTH(component_column)) /
      global_leaf_count;
  schedule->component_count = component_mixture.present_component_codes.size();
  schedule->onset = layout.onset_col >= 0
                        ? REAL(VECTOR_ELT(
                              dataSEXP, layout.onset_col))
                        : nullptr;
  schedule->ranked_groups.clear();
  std::map<std::pair<semantic::Index, std::vector<semantic::Index>>, std::size_t> ranked_patterns;
  std::vector<std::size_t> contribution_count(
      schedule->trial_count, 0U);
  bool unit_contributions = true;

  const int *second_rank_labels = nullptr;
  if (observation_is_identity && layout.max_rank > 1) {
    schedule->ranked_columns = make_exact_trial_columns(dataSEXP, layout);
    second_rank_labels = schedule->ranked_columns.labels[2U];
  }

  for (std::size_t trial_index = 0U;
       trial_index < schedule->trial_count;
       ++trial_index) {
    const auto row = static_cast<R_xlen_t>(trial_index * global_leaf_count);
    const auto observed_label =
        label[row] == NA_INTEGER
            ? semantic::kInvalidIndex
            : static_cast<semantic::Index>(label[row]);
    const double observed_rt = rt[row];
    const auto bounds = has_observation_bounds
                            ? observation_bounds_for_row(observation_data, row)
                            : ObservationBounds{};
    const bool truncated = bounds.truncates();
    const bool known_response = observed_label != semantic::kInvalidIndex;
    const bool interval_numerator = bounds.censored() ||
        (known_response && Rcpp::NumericVector::is_na(observed_rt) &&
         (truncated || bounds.censor_lower > 0.0 || std::isfinite(bounds.censor_upper)));
    if (truncated) {
      if (schedule->truncated_trials.empty()) {
        schedule->truncated_trials.assign(schedule->trial_count, 0U);
      }
      schedule->truncated_trials[trial_index] = 1U;
    }
    const bool latent_trial = component[row] == NA_INTEGER;

    int rank_count = 0;
    if (second_rank_labels != nullptr &&
        second_rank_labels[row] != NA_INTEGER) {
      for (int rank = 1; rank <= layout.max_rank; ++rank) {
        const auto *rank_labels =
            schedule->ranked_columns.labels[static_cast<std::size_t>(rank)];
        if (rank_labels[row] == NA_INTEGER) {
          break;
        }
        ++rank_count;
      }
    }

    if (latent_trial && schedule->component_count > 1U) {
      schedule->latent_trials.push_back(trial_index);
    }
    const std::size_t choice_count =
        latent_trial ? component_mixture.present_component_codes.size() : 1U;
    for (std::size_t choice_index = 0U;
         choice_index < choice_count;
         ++choice_index) {
      const auto component_code =
          latent_trial
              ? component_mixture.present_component_codes[choice_index]
              : static_cast<semantic::Index>(component[row]);
      const auto &component_plan =
          component_plans_by_code[static_cast<std::size_t>(component_code)];
      const auto variant_index = exact_variant_index_by_component_code[
          static_cast<std::size_t>(component_code)];

      const auto parameter_row = static_cast<int>(
          trial_index * global_leaf_count);
      ObservationScheduleEntry entry{
          trial_index,
          parameter_row,
          observed_rt,
          latent_trial && schedule->component_count > 1U
              ? static_cast<semantic::Index>(choice_index)
              : semantic::kInvalidIndex,
          rank_count};

      if (rank_count > 1) {
        std::vector<semantic::Index> codes;
        for (int rank = 1; rank <= rank_count; ++rank) codes.push_back(schedule->ranked_columns.labels[rank][row]);
        auto pattern = ranked_patterns.emplace(std::make_pair(variant_index, codes), schedule->ranked_groups.size());
        if (pattern.second) {
          auto plan = std::make_shared<const ExactVariantPlan>(compile_exact_observation(exact_plans[variant_index], codes));
          schedule->ranked_groups.push_back({variant_index, std::move(plan), {}});
        }
        schedule->ranked_groups[pattern.first->second].entries.push_back(entry);
        ++contribution_count[trial_index];
        unit_contributions =
            unit_contributions &&
            entry.component_weight_index == semantic::kInvalidIndex;
        continue;
      }

      const auto &exact_plan = exact_plans[static_cast<std::size_t>(variant_index)];
      if (truncated) {
        // A direct survival endpoint includes trigger failures. Otherwise add
        // the missing mass to the window to avoid subtracting a CDF near one.
        const bool survival = !component_plan.has_hidden_outcomes &&
            !std::isfinite(bounds.trunc_upper) &&
            exact_plan.finite_response_survival_root_id != semantic::kInvalidIndex;
        const bool add_missing = !survival &&
            (component_plan.has_hidden_outcomes || !exact_plan.no_response.guaranteed_completion);
        const bool nonresponse = !known_response && !bounds.censored();
        const auto *none = add_missing ? &observation_probability_plan_for_state(
            component_plan, missing_all_observation_state_code()) : nullptr;
        auto &group = exact_response_schedule_group(
            &schedule->response_groups,
            variant_index,
            survival ? ExactResponseMeasure::Survival : ExactResponseMeasure::Interval,
            component_plan.finite_response_plan,
            exact_plan, none);
        group.entries.push_back(ExactResponseScheduleEntry{
            entry, bounds.trunc_lower, bounds.trunc_upper, true, nonresponse && add_missing});
        if (nonresponse && add_missing) continue;
      }
      if (interval_numerator) {
        const auto &response_plan = known_response
            ? observation_probability_plan_for_state(component_plan,
                  missing_rt_observation_state_code(component_plan, observed_label))
            : component_plan.finite_response_plan;
        auto &group = exact_response_schedule_group(
            &schedule->response_groups,
            variant_index,
            ExactResponseMeasure::Interval,
            response_plan,
            exact_plan);
        const auto append_interval = [&](const double lower,
                                         const double upper) {
          group.entries.push_back(ExactResponseScheduleEntry{
              entry, lower, upper});
        };
        if (!bounds.censored()) {
          append_interval(std::max(bounds.trunc_lower, bounds.censor_lower),
                          std::min(bounds.trunc_upper, bounds.censor_upper));
        }
        if (bounds.missingness == 1 || bounds.missingness == 3) {
          append_interval(bounds.trunc_lower, bounds.censor_lower);
        }
        if (bounds.missingness == 2 || bounds.missingness == 3) {
          append_interval(bounds.censor_upper, bounds.trunc_upper);
        }
      } else {
        const auto state_code = observation_state_code(
            component_plan, observed_label, observed_rt);
        const auto &plan =
            observation_log_plan_for_state(component_plan, state_code);
        entry.observed_time =
            observation_state_uses_rt(component_plan, state_code)
                ? observed_rt
                : NA_REAL;
        observation_schedule_group(
            &schedule->groups, variant_index, plan)
            .entries.push_back(entry);
        ++contribution_count[trial_index];
      }
      unit_contributions =
          unit_contributions &&
          entry.component_weight_index == semantic::kInvalidIndex;
    }
  }
  schedule->direct_trial_values =
      schedule->response_groups.empty() && unit_contributions &&
      std::all_of(
          contribution_count.begin(),
          contribution_count.end(),
          [](const std::size_t count) { return count == 1U; });

  schedule->needs_reverse = !schedule->direct_trial_values || !schedule->ranked_groups.empty();
  for (auto &group : schedule->groups) {
    group.fused_score = schedule->direct_trial_values &&
        can_accumulate_score(exact_plans[group.variant_index], *group.plan);
    if (!group.fused_score) schedule->needs_reverse = true;
    const bool unit_weights = std::all_of(
        group.entries.begin(),
        group.entries.end(),
        [](const ObservationScheduleEntry &entry) {
          return entry.component_weight_index == semantic::kInvalidIndex;
        });
    if (!unit_weights) {
      continue;
    }
    group.lanes.reserve(group.entries.size());
    for (const auto &entry : group.entries) {
      group.lanes.emplace_back(
          exact_leaf_row_offsets_by_variant[
              static_cast<std::size_t>(group.variant_index)].data(),
          entry.row_offset,
          entry.observed_time);
    }
    group.lanes.materialize_physical_rows(
        exact_plans[static_cast<std::size_t>(group.variant_index)]
            .leaf_descriptors.size());
  }
  for (auto &group : schedule->response_groups) {
    const bool unit_weights = std::all_of(
        group.entries.begin(),
        group.entries.end(),
        [](const ExactResponseScheduleEntry &entry) {
          return entry.observation.component_weight_index ==
                 semantic::kInvalidIndex;
        });
    if (!unit_weights) {
      continue;
    }
    group.lanes.reserve(group.entries.size());
    group.lower.reserve(group.entries.size());
    group.upper.reserve(group.entries.size());
    for (const auto &entry : group.entries) {
      group.lanes.emplace_back(
          exact_leaf_row_offsets_by_variant[
              static_cast<std::size_t>(group.variant_index)].data(),
          entry.observation.row_offset,
          NA_REAL);
      group.lower.push_back(entry.lower);
      group.upper.push_back(entry.upper);
    }
    group.lanes.materialize_physical_rows(
        exact_plans[static_cast<std::size_t>(group.variant_index)]
            .leaf_descriptors.size());
  }
}

inline void evaluate_observation_likelihood_trial_values_lanes(
    const ComponentMixturePlan &component_mixture,
    const std::vector<ExactVariantPlan> &exact_plans,
    const std::vector<std::vector<int>> &exact_leaf_row_offsets_by_variant,
    const std::size_t global_leaf_count,
    const ObservationLikelihoodSchedule &schedule,
    const ParamMatrixView &parameter_matrix,
    const TrustedParamMatrix &trusted_params,
    const double min_ll,
    const int *ok,
    ObservationLikelihoodLaneWorkspace *lane_workspace,
    double *trial_loglik, double *score = nullptr) {
  const auto trial_count = schedule.trial_count;
  auto &scaled_sums = lane_workspace->scaled_sums;
  auto &denominator_loglik = lane_workspace->denominator_loglik;
  auto &denominator_scaled_sums =
      lane_workspace->denominator_scaled_sums;
  auto &workspace = lane_workspace->observation;
  auto &response_interval = lane_workspace->response_interval;
  auto &ranked_workspaces = lane_workspace->ranked;
  auto &observation_lanes = lane_workspace->observation_lanes;
  auto &ranked_lanes = lane_workspace->ranked_lanes;
  auto &active_entries = lane_workspace->active_entries;
  auto &active_response_entries =
      lane_workspace->active_response_entries;
  auto &interval_lower = lane_workspace->interval_lower;
  auto &interval_upper = lane_workspace->interval_upper;
  auto &values = workspace.group_values;
  const bool direct_trial_values = schedule.direct_trial_values;
  const int columns = trusted_params.component_weight_start + component_mixture.weight_param_count;
  if (score) std::fill_n(score, size_t(parameter_matrix.nrow) * columns, 0.);
  const bool overwrite_unmasked = direct_trial_values && ok == nullptr;

  if (!direct_trial_values) {
    scaled_sums.assign(trial_count, 0.0);
    for (std::size_t trial = 0U; trial < trial_count; ++trial) {
      trial_loglik[trial] = !trial_is_selected(ok, trial)
                                 ? min_ll
                                 : R_NegInf;
    }
    if (!schedule.truncated_trials.empty()) {
      denominator_loglik.assign(trial_count, R_NegInf);
      denominator_scaled_sums.assign(trial_count, 0.0);
    }
  }

  auto &latent_weights = lane_workspace->latent_weights;
  auto &component_weights = lane_workspace->component_weights;
  if (!direct_trial_values) {
    latent_weights.assign(
        schedule.latent_trials.empty()
            ? 0U
            : trial_count * schedule.component_count,
        0.0);
    for (const auto trial_index : schedule.latent_trials) {
      if (!trial_is_selected(ok, trial_index)) {
        continue;
      }
      resolve_component_weights(
          component_mixture,
          trusted_params,
          static_cast<int>(trial_index * global_leaf_count),
          &component_weights);
      std::copy_n(
          component_weights.begin(),
          schedule.component_count,
          latent_weights.begin() +
              static_cast<std::ptrdiff_t>(
                  trial_index * schedule.component_count));
    }
  }

  const auto entry_weight = [&](const ObservationScheduleEntry &entry) {
    if (entry.component_weight_index == semantic::kInvalidIndex) {
      return 1.0;
    }
    return latent_weights[
        entry.trial_index * schedule.component_count +
        static_cast<std::size_t>(entry.component_weight_index)];
  };

  const auto accumulate = [&](double *anchors,
                              double *sums,
                              const std::size_t trial,
                              const double value) {
    if (!std::isfinite(value)) {
      return;
    }
    double &anchor = anchors[trial];
    double &sum = sums[trial];
    if (!std::isfinite(anchor)) {
      anchor = value;
      sum = 1.0;
    } else if (value > anchor) {
      sum = sum * std::exp(anchor - value) + 1.0;
      anchor = value;
    } else {
      sum += std::exp(value - anchor);
    }
  };
  const auto consume_values = [&](const std::size_t lane_count,
                                  const ObservationScheduleEntry *entries) {
    if (entries != nullptr && direct_trial_values) {
      for (std::size_t lane = 0U; lane < lane_count; ++lane) {
        const double value = values[lane];
        trial_loglik[entries[lane].trial_index] =
            std::isfinite(value) ? value : min_ll;
      }
      return;
    }
    if (direct_trial_values) {
      for (std::size_t lane = 0U; lane < lane_count; ++lane) {
        const double value = values[lane];
        trial_loglik[active_entries[lane]->trial_index] =
            std::isfinite(value) ? value : min_ll;
      }
      return;
    }
    for (std::size_t lane = 0U; lane < lane_count; ++lane) {
      const auto &entry = entries != nullptr
                              ? entries[lane]
                              : *active_entries[lane];
      const double value = values[lane];
      const double component_weight =
          entries != nullptr ? 1.0 : entry_weight(entry);
      accumulate(
          trial_loglik,
          scaled_sums.data(),
          entry.trial_index,
          component_weight == 1.0
              ? value
              : std::log(component_weight) + value);
    }
  };
  const auto flush_observation_group = [&]
      (const ObservationScheduleGroup &group,
       const ObservationLaneBatchView lanes,
       const ObservationScheduleEntry *entries) {
    const auto lane_count = lanes.size;
    if (lane_count == 0U) {
      return;
    }
    double *gradient = group.fused_score ? score : nullptr;
    evaluate_observation_lanes(exact_plans, direct_trial_values ? min_ll : R_NegInf,
        group.variant_index, *group.plan, lanes, &workspace, &values, gradient);
    if (gradient) {
      for (size_t i = 0; i < lane_count; ++i) {
        if (values[i] != min_ll && std::isfinite(values[i])) continue;
        for (int j = 0; j < columns; ++j)
          std::fill_n(gradient + lanes.row_offsets[i] + j * size_t(parameter_matrix.nrow), global_leaf_count, 0.);
      }
    }
    consume_values(lane_count, entries);
    active_entries.clear();
  };
  const auto flush_response_group = [&]
      (const ExactResponseScheduleGroup &group,
       const ObservationLaneBatchView lanes,
       const double *lower,
       const double *upper,
       const ExactResponseScheduleEntry *entries) {
    const auto lane_count = lanes.size;
    if (lane_count == 0U) {
      return;
    }
    const auto &exact_plan =
        exact_plans[static_cast<std::size_t>(group.variant_index)];
    exact_response_probability_between_lanes(
        exact_plan,
        group.measure,
        group.complete_outcome_partition,
        group.terms,
        lanes,
        lower,
        upper,
        &workspace.exact_workspaces.get(
            exact_plans, group.variant_index),
        &response_interval,
        &values);
    auto &none = response_interval.terminal_values;
    if (group.nonresponse_plan) {
      evaluate_observation_lanes(exact_plans, R_NegInf, group.variant_index,
                                 *group.nonresponse_plan, lanes, &workspace, &none);
    }
    for (std::size_t lane = 0U; lane < lane_count; ++lane) {
      const double probability = values[lane] + (group.nonresponse_plan ? none[lane] : 0.0);
      if (!(std::isfinite(probability) && probability > 0.0)) {
        continue;
      }
      const auto &entry = entries != nullptr
                              ? entries[lane]
                              : *active_response_entries[lane];
      const double component_weight =
          entries != nullptr ? 1.0 : entry_weight(entry.observation);
      const double log_weight = component_weight == 1.0 ? 0.0 : std::log(component_weight);
      const double value = std::log(probability) + log_weight;
      if (entry.denominator) {
        if (entry.nonresponse && none[lane] > 0.0) {
          accumulate(trial_loglik, scaled_sums.data(), entry.observation.trial_index,
                     std::log(none[lane]) + log_weight);
        }
        accumulate(
            denominator_loglik.data(),
            denominator_scaled_sums.data(),
            entry.observation.trial_index,
            value);
      } else {
        accumulate(
            trial_loglik,
            scaled_sums.data(),
            entry.observation.trial_index,
            value);
      }
    }
    active_response_entries.clear();
    interval_lower.clear();
    interval_upper.clear();
  };
  const auto flush_ranked_group = [&]
      (const std::size_t group_index,
       const ObservationScheduleEntry *entries) {
    const auto lane_count = ranked_lanes.size();
    if (lane_count == 0U) {
      return;
    }
    exact_ranked_loglik_lanes(
        *schedule.ranked_groups[group_index].plan,
        ranked_lanes.data(), lane_count, min_ll,
        &ranked_workspaces.get(group_index, schedule.ranked_groups[group_index].plan),
        &values);
    consume_values(lane_count, entries);
    ranked_lanes.clear();
    active_entries.clear();
  };

  for (const auto &group : schedule.groups) {
    if (ok == nullptr && group.lanes.size() == group.entries.size()) {
      for (std::size_t begin = 0U;
           begin < group.entries.size();
           begin += kExactLaneTileSize) {
        const auto lane_count = std::min(
            kExactLaneTileSize, group.entries.size() - begin);
        flush_observation_group(
            group,
            group.lanes.view(parameter_matrix, begin, lane_count),
            group.entries.data() + begin);
      }
      continue;
    }
    active_entries.clear();
    observation_lanes.clear();
    std::size_t lane_count = 0U;
    for (const auto &entry : group.entries) {
      if (!trial_is_selected(ok, entry.trial_index)) {
        if (direct_trial_values) {
          trial_loglik[entry.trial_index] = min_ll;
        }
        continue;
      }
      if (!direct_trial_values && !(entry_weight(entry) > 0.0)) {
        continue;
      }
      observation_lanes.emplace_back(
          exact_leaf_row_offsets_by_variant[
              static_cast<std::size_t>(group.variant_index)].data(),
          entry.row_offset,
          entry.observed_time);
      active_entries.push_back(&entry);
      ++lane_count;
      if (lane_count == kExactLaneTileSize) {
        flush_observation_group(
            group, observation_lanes.view(parameter_matrix), nullptr);
        observation_lanes.clear();
        lane_count = 0U;
      }
    }
    flush_observation_group(
        group, observation_lanes.view(parameter_matrix), nullptr);
  }

  // Integrals use the model's actual distribution, including truncation denominators.
  const ParamMatrixView distribution(parameter_matrix.base, parameter_matrix.nrow, parameter_matrix.onset);
  for (const auto &group : schedule.response_groups) {
    if (ok == nullptr && group.lanes.size() == group.entries.size()) {
      for (std::size_t begin = 0U;
           begin < group.entries.size();
           begin += kExactLaneTileSize) {
        const auto lane_count = std::min(
            kExactLaneTileSize, group.entries.size() - begin);
        flush_response_group(
            group,
            group.lanes.view(distribution, begin, lane_count),
            group.lower.data() + begin,
            group.upper.data() + begin,
            group.entries.data() + begin);
      }
      continue;
    }
    const auto leaf_count =
        exact_plans[static_cast<std::size_t>(group.variant_index)]
            .leaf_descriptors.size();
    active_response_entries.clear();
    observation_lanes.clear();
    interval_lower.clear();
    interval_upper.clear();
    for (const auto &entry : group.entries) {
      const auto &observation = entry.observation;
      if (!trial_is_selected(ok, observation.trial_index) ||
          !(entry_weight(observation) > 0.0)) {
        continue;
      }
      observation_lanes.emplace_back(
          exact_leaf_row_offsets_by_variant[
              static_cast<std::size_t>(group.variant_index)].data(),
          observation.row_offset,
          NA_REAL);
      active_response_entries.push_back(&entry);
      interval_lower.push_back(entry.lower);
      interval_upper.push_back(entry.upper);
      if (observation_lanes.size() == kExactLaneTileSize) {
        observation_lanes.materialize_physical_rows(leaf_count);
        flush_response_group(
            group,
            observation_lanes.view(distribution),
            interval_lower.data(),
            interval_upper.data(),
            nullptr);
        observation_lanes.clear();
      }
    }
    observation_lanes.materialize_physical_rows(leaf_count);
    flush_response_group(
        group,
        observation_lanes.view(distribution),
        interval_lower.data(),
        interval_upper.data(),
        nullptr);
  }

  for (std::size_t group_index = 0U; group_index < schedule.ranked_groups.size(); ++group_index) {
    const auto &group = schedule.ranked_groups[group_index];
    const auto variant = group.variant_index;
    active_entries.clear();
    ranked_lanes.clear();
    const ObservationScheduleEntry *entries = nullptr;
    for (const auto &entry : group.entries) {
      if (!overwrite_unmasked) {
        if (!trial_is_selected(ok, entry.trial_index)) {
          if (direct_trial_values) {
            trial_loglik[entry.trial_index] = min_ll;
          }
          continue;
        }
        if (!direct_trial_values && !(entry_weight(entry) > 0.0)) {
          continue;
        }
      } else if (ranked_lanes.empty()) {
        entries = &entry;
      }
      ranked_lanes.emplace_back(
          distribution,
          exact_leaf_row_offsets_by_variant[variant].data(),
          entry.row_offset,
          ExactTrialView{
              static_cast<R_xlen_t>(entry.row_offset),
              entry.rank_count,
              &schedule.ranked_columns});
      if (!overwrite_unmasked) {
        active_entries.push_back(&entry);
      }
      if (ranked_lanes.size() == kExactRankedTrialTileSize) {
        flush_ranked_group(group_index, entries);
        entries = nullptr;
      }
    }
    flush_ranked_group(group_index, entries);
  }

  if (!direct_trial_values) {
    for (std::size_t trial = 0; trial < trial_count; ++trial) {
      if (!trial_is_selected(ok, trial)) {
        continue;
      }
      const bool has_numerator =
          std::isfinite(trial_loglik[trial]) && scaled_sums[trial] > 0.0;
      double value =
          has_numerator
              ? (scaled_sums[trial] == 1.0
                     ? trial_loglik[trial]
                     : trial_loglik[trial] + std::log(scaled_sums[trial]))
              : min_ll;
      if (!schedule.truncated_trials.empty() &&
          schedule.truncated_trials[trial] != 0U) {
        const double denominator =
            std::isfinite(denominator_loglik[trial]) &&
                    denominator_scaled_sums[trial] > 0.0
                ? (denominator_scaled_sums[trial] == 1.0
                       ? denominator_loglik[trial]
                       : denominator_loglik[trial] +
                             std::log(denominator_scaled_sums[trial]))
                : R_NegInf;
        value = has_numerator && std::isfinite(denominator)
                    ? value - denominator
                    : min_ll;
      }
      trial_loglik[trial] =
          std::isfinite(value) ? std::max(value, min_ll) : min_ll;
    }
  }
}

} // namespace detail
} // namespace accumulatr::eval

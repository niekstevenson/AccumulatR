#pragma once

#include <Rcpp.h>

#include <cmath>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include "../compile/prep_to_semantic.hpp"
#include "../compile/project_semantic.hpp"
#include "../semantic/model.hpp"
#include "exact_sequence.hpp"
#include "observation_component_mixture.hpp"
#include "observation_model.hpp"
#include "observation_trial_loop.hpp"
#include "compiled_gradient.hpp"

namespace accumulatr::eval {
namespace detail {

// Scratch belongs to the compiled context, not whichever context ran last.
// Borrowers do not share mutable buffers; the lock covers ownership only.
struct LikelihoodWorkspacePool {
  explicit LikelihoodWorkspacePool(const std::size_t plans) : plan_count(plans) {}

  struct Slot {
    explicit Slot(const std::size_t plans) : workspace(plans) {}
    ObservationLikelihoodLaneWorkspace workspace;
    ObservationLikelihoodSchedule schedule;
    std::unique_ptr<gradient::Workspace> gradient;
    SEXP data{R_NilValue};
    SEXP data_anchor{R_NilValue};
    std::unique_ptr<Slot> next;
  };

  struct Lease {
    explicit Lease(LikelihoodWorkspacePool &owner) : pool(owner) {
      {
        std::lock_guard<std::mutex> lock(pool.mutex);
        slot = std::move(pool.available);
        if (slot) pool.available = std::move(slot->next);
      }
      if (!slot) {
        slot = std::make_unique<Slot>(pool.plan_count);
        Rcpp::Shield<SEXP> anchor(Rf_cons(R_NilValue, R_NilValue));
        SETCDR(anchor, R_ExternalPtrProtected(pool.owner));
        R_SetExternalPtrProtected(pool.owner, anchor);
        slot->data_anchor = anchor;
      }
    }
    Lease(const Lease &) = delete;
    Lease &operator=(const Lease &) = delete;
    ~Lease() {
      std::lock_guard<std::mutex> lock(pool.mutex);
      slot->next = std::move(pool.available);
      pool.available = std::move(slot);
    }
    ObservationLikelihoodLaneWorkspace &get() { return slot->workspace; }
    void retain_data(SEXP data) { SETCAR(slot->data_anchor, data); }

    LikelihoodWorkspacePool &pool;
    std::unique_ptr<Slot> slot;
  };

  std::size_t plan_count;
  SEXP owner{R_NilValue}; // Weak self-reference; its protected field traces data roots.
  std::mutex mutex;
  std::unique_ptr<Slot> available;
};

struct NativeLikelihoodContext {
  NativeLikelihoodContext() = default;
  NativeLikelihoodContext(const NativeLikelihoodContext &) = delete;
  NativeLikelihoodContext &operator=(const NativeLikelihoodContext &) = delete;
  NativeLikelihoodContext(NativeLikelihoodContext &&) = default;
  NativeLikelihoodContext &operator=(NativeLikelihoodContext &&) = delete;

  ComponentMixturePlan component_mixture;
  std::vector<ComponentObservationPlan> observation_plans_by_component_code;
  bool observation_is_identity{false};
  double gradient_rtol{1e-8};
  std::size_t global_leaf_count{0U};
  std::size_t outcome_count{0U};
  std::vector<semantic::Index> exact_variant_index_by_component_code;
  std::vector<ExactVariantPlan> exact_plans;
  std::vector<ExactComplexityMetrics> exact_complexity_metrics;
  std::vector<std::vector<int>> exact_leaf_row_offsets_by_variant;
  std::unique_ptr<LikelihoodWorkspacePool> workspace_pool;
};

inline ComponentMixturePlan build_component_mixture_plan(
    const semantic::SemanticModel &model,
    const std::unordered_map<std::string, semantic::Index> &component_code_by_id,
    const std::vector<ComponentObservationPlan> &observation_plans_by_component_code,
    const std::vector<semantic::Index> &exact_variant_index_by_component_code) {
  ComponentMixturePlan plan;
  plan.mode = model.component_mode == "sample"
                  ? ComponentMixtureMode::Sample
                  : ComponentMixtureMode::Fixed;
  plan.component_by_code.resize(observation_plans_by_component_code.size());

  std::unordered_map<std::string, int> index_by_name;
  auto weight_param_index = [&index_by_name](const std::string &name) {
    if (name.empty()) {
      return -1;
    }
    auto it = index_by_name.find(name);
    if (it == index_by_name.end()) {
      it = index_by_name.emplace(
          name,
          static_cast<int>(index_by_name.size())).first;
    }
    return it->second;
  };

  auto add_component = [&](const std::string &id,
                           const double fixed_weight,
                           const std::string &weight_name) {
    const auto code =
        component_code_by_id.at(id);
    auto &entry = plan.component_by_code[static_cast<std::size_t>(code)];
    entry.fixed_weight = fixed_weight;
    entry.weight_param_index = weight_param_index(weight_name);
    if (id == model.component_reference) {
      plan.reference_component_code = code;
    }
  };

  for (const auto &component : model.components) {
    add_component(component.id, component.weight, component.weight_name);
  }

  plan.weight_param_count = static_cast<int>(index_by_name.size());
  for (std::size_t component_code = 1;
       component_code < observation_plans_by_component_code.size() &&
       component_code < exact_variant_index_by_component_code.size();
       ++component_code) {
    if (!observation_plans_by_component_code[component_code].present ||
        exact_variant_index_by_component_code[component_code] ==
            semantic::kInvalidIndex) {
      continue;
    }
    plan.present_component_codes.push_back(
        static_cast<semantic::Index>(component_code));
  }
  if (plan.reference_component_code == semantic::kInvalidIndex &&
      !plan.present_component_codes.empty()) {
    plan.reference_component_code = plan.present_component_codes.front();
  }
  if (plan.mode == ComponentMixtureMode::Fixed) {
    double total = 0.0;
    for (const auto code : plan.present_component_codes) {
      total += plan.component_by_code[static_cast<std::size_t>(code)]
                   .fixed_weight;
    }
    for (const auto code : plan.present_component_codes) {
      plan.component_by_code[static_cast<std::size_t>(code)].fixed_weight /=
          total;
    }
  }
  return plan;
}

inline std::vector<std::vector<int>> make_exact_leaf_row_offsets_by_variant(
    const semantic::SemanticModel &model,
    const compile::CompiledModel &compiled) {
  std::vector<std::vector<int>> offsets_by_variant;
  offsets_by_variant.reserve(compiled.variants.size());
  std::unordered_map<std::string, int> global_leaf_index;
  global_leaf_index.reserve(model.leaves.size());
  for (std::size_t i = 0; i < model.leaves.size(); ++i) {
    global_leaf_index.emplace(model.leaves[i].id, static_cast<int>(i));
  }
  for (const auto &variant : compiled.variants) {
    auto &offsets = offsets_by_variant.emplace_back();
    offsets.reserve(variant.model.leaves.size());
    for (const auto &leaf : variant.model.leaves) {
      offsets.push_back(global_leaf_index.at(leaf.id));
    }
  }
  return offsets_by_variant;
}

inline bool observation_plans_are_identity(
    const std::vector<ComponentObservationPlan> &plans) {
  for (std::size_t component_code = 1; component_code < plans.size(); ++component_code) {
    const auto &plan = plans[component_code];
    if (!plan.present) {
      continue;
    }
    for (std::size_t outcome_code = 1; outcome_code < plan.missing_rt_by_code.size();
         ++outcome_code) {
      if (!plan.missing_rt_by_code[outcome_code].empty()) {
        return false;
      }
    }
    for (std::size_t outcome_code = 1; outcome_code < plan.keep_by_code.size();
         ++outcome_code) {
      const auto &branches = plan.keep_by_code[outcome_code];
      if (branches.empty()) {
        continue;
      }
      if (branches.size() != 1U) {
        return false;
      }
      const auto &branch = branches.front();
      if (branch.semantic_code != static_cast<semantic::Index>(outcome_code) ||
          branch.rt_kind != ObservedRtKind::Keep ||
          std::fabs(branch.weight - 1.0) > 1e-12) {
        return false;
      }
    }
  }
  return true;
}

inline std::vector<std::string> prepared_outcome_labels(const Rcpp::List &prep) {
  if (!prep.containsElementNamed("outcomes") || Rf_isNull(prep["outcomes"])) {
    throw std::runtime_error("prep must contain outcomes");
  }
  const Rcpp::List outcomes(prep["outcomes"]);
  const SEXP names_sexp = outcomes.names();
  if (Rf_isNull(names_sexp)) {
    throw std::runtime_error("prep outcomes must be named");
  }
  const Rcpp::CharacterVector outcome_names(names_sexp);
  std::vector<std::string> labels;
  std::unordered_set<std::string> seen;
  labels.reserve(outcome_names.size());
  seen.reserve(outcome_names.size());
  for (R_xlen_t i = 0; i < outcome_names.size(); ++i) {
    if (STRING_ELT(outcome_names, i) == NA_STRING) {
      throw std::runtime_error("prep outcomes must not have missing names");
    }
    auto label = Rcpp::as<std::string>(outcome_names[i]);
    if (seen.insert(label).second) {
      labels.push_back(std::move(label));
    }
  }
  return labels;
}

inline std::vector<std::string> prepared_component_ids(const Rcpp::List &prep) {
  const Rcpp::List components(prep["components"]);
  const Rcpp::CharacterVector ids(components["ids"]);
  std::vector<std::string> out;
  out.reserve(ids.size());
  for (R_xlen_t i = 0; i < ids.size(); ++i) {
    out.push_back(Rcpp::as<std::string>(ids[i]));
  }
  return out;
}

inline std::unordered_map<std::string, semantic::Index> make_code_map(
    const std::vector<std::string> &labels) {
  std::unordered_map<std::string, semantic::Index> out;
  out.reserve(labels.size());
  for (std::size_t i = 0; i < labels.size(); ++i) {
    out.emplace(labels[i], static_cast<semantic::Index>(i + 1U));
  }
  return out;
}

inline NativeLikelihoodContext build_native_likelihood_context(
    const Rcpp::List &prep,
    const bool collect_complexity_metrics = false) {
  NativeLikelihoodContext ctx;
  const auto model = compile::compile_prep(prep);
  const auto compiled = compile::project_semantic_model(model);

  const auto outcome_labels = prepared_outcome_labels(prep);
  const auto component_ids = prepared_component_ids(prep);
  ctx.global_leaf_count = model.leaves.size();
  ctx.outcome_count = outcome_labels.size();
  const auto outcome_code_by_label = make_code_map(outcome_labels);
  const auto component_code_by_id = make_code_map(component_ids);

  ctx.observation_plans_by_component_code = build_component_observation_plans(
      prep,
      compiled,
      component_code_by_id,
      outcome_code_by_label,
      component_ids.size(),
      outcome_labels.size());
  ctx.observation_is_identity = observation_plans_are_identity(
      ctx.observation_plans_by_component_code);
  build_exact_plan_cache(
      compiled,
      component_code_by_id,
      outcome_code_by_label,
      component_ids.size(),
      outcome_labels.size(),
      &ctx.exact_variant_index_by_component_code,
      &ctx.exact_plans,
      collect_complexity_metrics ? &ctx.exact_complexity_metrics : nullptr);
  ctx.component_mixture = build_component_mixture_plan(
      model,
      component_code_by_id,
      ctx.observation_plans_by_component_code,
      ctx.exact_variant_index_by_component_code);
  for (std::size_t component_code = 0;
       component_code < ctx.observation_plans_by_component_code.size() &&
       component_code < ctx.exact_variant_index_by_component_code.size();
       ++component_code) {
    const auto variant_index =
        ctx.exact_variant_index_by_component_code[component_code];
    if (variant_index == semantic::kInvalidIndex ||
        static_cast<std::size_t>(variant_index) >= ctx.exact_plans.size()) {
      continue;
    }
    compile_component_observation_probability_plans(
        &ctx.observation_plans_by_component_code[component_code],
        ctx.exact_plans[static_cast<std::size_t>(variant_index)].no_response);
  }
  ctx.exact_leaf_row_offsets_by_variant =
      make_exact_leaf_row_offsets_by_variant(model, compiled);
  ctx.workspace_pool = std::make_unique<LikelihoodWorkspacePool>(ctx.exact_plans.size());
  return ctx;
}

inline const NativeLikelihoodContext &likelihood_context_from_xptr(SEXP value) {
  return *static_cast<const NativeLikelihoodContext *>(R_ExternalPtrAddr(value));
}

} // namespace detail
} // namespace accumulatr::eval

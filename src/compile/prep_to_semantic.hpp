#pragma once

#include <Rcpp.h>

#include <cmath>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>

#include "../semantic/model.hpp"

namespace accumulatr::compile {
namespace detail {

inline std::string as_string(SEXP x) {
  return Rcpp::as<std::string>(x);
}

inline double as_double(SEXP x) {
  return Rcpp::as<double>(x);
}

inline int as_int(SEXP x) {
  return Rcpp::as<int>(x);
}

inline std::vector<std::string> as_string_vector(SEXP x) {
  if (Rf_isNull(x)) {
    return {};
  }
  Rcpp::CharacterVector chr(x);
  std::vector<std::string> out;
  out.reserve(chr.size());
  for (R_xlen_t i = 0; i < chr.size(); ++i) {
    if (chr[i] == NA_STRING) {
      throw std::runtime_error("model ids must not be missing");
    }
    out.push_back(Rcpp::as<std::string>(chr[i]));
  }
  return out;
}

inline semantic::SourceRef source_ref_from_name(
    std::string_view name,
    const std::unordered_map<std::string, semantic::Index> &leaf_index,
    const std::unordered_map<std::string, semantic::Index> &pool_index) {
  auto leaf_it = leaf_index.find(std::string(name));
  if (leaf_it != leaf_index.end()) {
    return semantic::SourceRef{
        semantic::SourceKind::Leaf, leaf_it->second};
  }
  auto pool_it = pool_index.find(std::string(name));
  if (pool_it != pool_index.end()) {
    return semantic::SourceRef{
        semantic::SourceKind::Pool, pool_it->second};
  }
  throw std::runtime_error("unknown event source '" + std::string(name) + "'");
}

inline semantic::OnsetSpec compile_onset(
    const Rcpp::List &acc,
    const std::unordered_map<std::string, semantic::Index> &leaf_index,
    const std::unordered_map<std::string, semantic::Index> &pool_index) {
  semantic::OnsetSpec out;
  Rcpp::List spec(acc["onset_spec"]);
  const std::string kind = as_string(spec["kind"]);
  if (kind == "absolute") {
    out.kind = semantic::OnsetKind::Absolute;
    out.absolute_value = as_double(spec["value"]);
    return out;
  }
  if (kind != "after") {
    throw std::runtime_error("unsupported onset kind '" + kind + "'");
  }

  const std::string source_name = as_string(spec["source"]);
  const std::string source_kind = as_string(spec["source_kind"]);
  out.lag = as_double(spec["lag"]);
  if (source_kind == "accumulator") {
    out.kind = semantic::OnsetKind::AfterLeaf;
  } else if (source_kind == "pool") {
    out.kind = semantic::OnsetKind::AfterPool;
  } else {
    throw std::runtime_error("unsupported onset source_kind '" + source_kind + "'");
  }
  out.source = source_ref_from_name(source_name, leaf_index, pool_index);
  return out;
}

inline semantic::ExprKind expr_kind_from_string(std::string_view kind) {
  if (kind == "event") return semantic::ExprKind::Event;
  if (kind == "and") return semantic::ExprKind::And;
  if (kind == "or") return semantic::ExprKind::Or;
  if (kind == "not") return semantic::ExprKind::Not;
  if (kind == "guard") return semantic::ExprKind::Guard;
  if (kind == "impossible") return semantic::ExprKind::Impossible;
  if (kind == "true") return semantic::ExprKind::TrueExpr;
  throw std::runtime_error("unsupported expr kind '" + std::string(kind) + "'");
}

inline semantic::Index compile_expr(
    const Rcpp::RObject &expr_obj, semantic::SemanticModel *model,
    const std::unordered_map<std::string, semantic::Index> &leaf_index,
    const std::unordered_map<std::string, semantic::Index> &pool_index) {
  if (expr_obj.isNULL()) {
    throw std::runtime_error("expression node must not be NULL");
  }

  Rcpp::List expr(expr_obj);
  semantic::ExprNode node;
  node.kind = expr_kind_from_string(as_string(expr["kind"]));

  switch (node.kind) {
  case semantic::ExprKind::Event: {
    const std::string source_name = as_string(expr["source"]);
    node.source = source_ref_from_name(source_name, leaf_index, pool_index);
    break;
  }
  case semantic::ExprKind::And:
  case semantic::ExprKind::Or: {
    using semantic::ExprKind;
    using semantic::Index;
    std::vector<Index> absent;
    // Flatten before lowering absence. A nested none_of() is tested at
    // completion of the whole conjunction, an explicit inhibit() at its own.
    const auto collect = [&](auto &&self, const Rcpp::List &args) -> void {
      for (R_xlen_t i = 0; i < args.size(); ++i) {
        const Rcpp::List child(args[i]);
        const auto kind = expr_kind_from_string(as_string(child["kind"]));
        if (kind == node.kind) {
          self(self, Rcpp::List(child["args"]));
        } else if (node.kind == ExprKind::And && kind == ExprKind::Not) {
          absent.push_back(compile_expr(child["arg"], model, leaf_index, pool_index));
        } else {
          node.children.push_back(compile_expr(child, model, leaf_index, pool_index));
        }
      }
    };
    collect(collect, Rcpp::List(expr["args"]));
    if (absent.empty()) {
      if (node.children.size() == 1U) return node.children.front();
      break;
    }
    const auto combine = [&](ExprKind kind, std::vector<Index> children) {
      if (children.size() == 1U) return children.front();
      auto &group = model->expr_nodes.emplace_back();
      group.kind = kind;
      group.children = std::move(children);
      return static_cast<Index>(model->expr_nodes.size() - 1);
    };
    if (node.children.empty()) {
      node.kind = ExprKind::Not;
      node.children.push_back(combine(ExprKind::Or, std::move(absent)));
      break;
    }
    node.kind = ExprKind::Guard;
    node.reference_child = combine(ExprKind::And, std::move(node.children));
    node.blocker_child = combine(ExprKind::Or, std::move(absent));
    break;
  }
  case semantic::ExprKind::Not: {
    node.children.push_back(
        compile_expr(expr["arg"], model, leaf_index, pool_index));
    break;
  }
  case semantic::ExprKind::Guard: {
    node.reference_child =
        compile_expr(expr["reference"], model, leaf_index, pool_index);
    node.blocker_child =
        compile_expr(expr["blocker"], model, leaf_index, pool_index);
    break;
  }
  case semantic::ExprKind::Impossible:
  case semantic::ExprKind::TrueExpr:
    break;
  }

  model->expr_nodes.push_back(std::move(node));
  const auto index = static_cast<semantic::Index>(model->expr_nodes.size() - 1);
  return index;
}

} // namespace detail

inline semantic::SemanticModel compile_prep(const Rcpp::List &prep) {
  semantic::SemanticModel model;

  if (!prep.containsElementNamed("accumulators") ||
      !prep.containsElementNamed("outcomes")) {
    throw std::runtime_error("prep must contain accumulators and outcomes");
  }

  Rcpp::List accs(prep["accumulators"]);
  Rcpp::CharacterVector acc_names(accs.names());
  model.leaves.reserve(accs.size());
  for (R_xlen_t i = 0; i < accs.size(); ++i) {
    Rcpp::List acc(accs[i]);
    const std::string leaf_id = Rcpp::as<std::string>(acc_names[i]);
    leaf::DistKind dist{};
    const std::string dist_name = detail::as_string(acc["dist"]);
    if (!leaf::try_parse_dist_kind(dist_name, &dist)) {
      throw std::runtime_error("unknown distribution '" + dist_name + "'");
    }

    semantic::LeafSpec leaf_spec;
    leaf_spec.id = leaf_id;
    leaf_spec.dist = dist;
    model.leaves.push_back(std::move(leaf_spec));
  }

  std::unordered_map<std::string, semantic::Index> leaf_index;
  leaf_index.reserve(model.leaves.size());
  for (semantic::Index i = 0; i < static_cast<semantic::Index>(model.leaves.size());
       ++i) {
    leaf_index.emplace(model.leaves[static_cast<std::size_t>(i)].id, i);
  }

  Rcpp::List pools(prep["pools"]);
  Rcpp::CharacterVector pool_names;
  if (pools.size() > 0) {
    pool_names = pools.names();
  }
  model.pools.reserve(pools.size());
  for (R_xlen_t i = 0; i < pools.size(); ++i) {
    Rcpp::List pool(pools[i]);
    semantic::PoolSpec pool_spec;
    pool_spec.id = Rcpp::as<std::string>(pool_names[i]);
    pool_spec.k = detail::as_int(pool["k"]);
    model.pools.push_back(std::move(pool_spec));
  }

  std::unordered_map<std::string, semantic::Index> pool_index;
  pool_index.reserve(model.pools.size());
  for (semantic::Index i = 0; i < static_cast<semantic::Index>(model.pools.size());
       ++i) {
    pool_index.emplace(model.pools[static_cast<std::size_t>(i)].id, i);
  }

  for (R_xlen_t i = 0; i < accs.size(); ++i) {
    Rcpp::List acc(accs[i]);
    model.leaves[static_cast<std::size_t>(i)].onset =
        detail::compile_onset(acc, leaf_index, pool_index);
  }

  for (R_xlen_t i = 0; i < pools.size(); ++i) {
    Rcpp::List pool(pools[i]);
    const auto member_names = detail::as_string_vector(pool["members"]);
    auto &members = model.pools[static_cast<std::size_t>(i)].members;
    members.reserve(member_names.size());
    for (const auto &name : member_names) {
      members.push_back(detail::source_ref_from_name(name, leaf_index, pool_index));
    }
  }

  Rcpp::List triggers(prep["shared_triggers"]);
  Rcpp::CharacterVector trigger_names;
  if (triggers.size() > 0) {
    trigger_names = triggers.names();
  }
  model.triggers.reserve(triggers.size());
  for (R_xlen_t i = 0; i < triggers.size(); ++i) {
    Rcpp::List trigger(triggers[i]);
    semantic::TriggerSpec trigger_spec;
    trigger_spec.id = Rcpp::as<std::string>(trigger_names[i]);
    const auto member_names = detail::as_string_vector(trigger["members"]);
    for (const auto &name : member_names) {
      auto it = leaf_index.find(name);
      if (it == leaf_index.end()) {
        throw std::runtime_error("shared trigger member '" + name +
                                 "' is not a known leaf");
      }
      trigger_spec.leaf_indices.push_back(it->second);
    }
    model.triggers.push_back(std::move(trigger_spec));
  }

  for (semantic::Index i = 0; i < static_cast<semantic::Index>(model.triggers.size());
       ++i) {
    for (const auto leaf_i :
         model.triggers[static_cast<std::size_t>(i)].leaf_indices) {
      model.leaves[static_cast<std::size_t>(leaf_i)].trigger_index = i;
    }
  }

  Rcpp::List outcomes(prep["outcomes"]);
  model.outcomes.reserve(outcomes.size());
  Rcpp::CharacterVector outcome_names(outcomes.names());
  for (R_xlen_t i = 0; i < outcomes.size(); ++i) {
    Rcpp::List outcome(outcomes[i]);
    semantic::OutcomeSpec outcome_spec;
    outcome_spec.label = Rcpp::as<std::string>(outcome_names[i]);
    outcome_spec.expr_root = detail::compile_expr(
        outcome["expr"], &model, leaf_index, pool_index);
    Rcpp::List options(outcome["options"]);
    if (options.containsElementNamed("component") &&
        !Rf_isNull(options["component"])) {
      outcome_spec.component_ids =
          detail::as_string_vector(options["component"]);
    }
    if (options.containsElementNamed("map_outcome_to") &&
        !Rf_isNull(options["map_outcome_to"])) {
      Rcpp::CharacterVector target(options["map_outcome_to"]);
      if (target[0] == NA_STRING) {
        outcome_spec.mapping.maps_to_missing = true;
      } else {
        outcome_spec.mapping.observed_label = Rcpp::as<std::string>(target[0]);
      }
    }
    model.outcomes.push_back(std::move(outcome_spec));
  }

  Rcpp::List components(prep["components"]);
  model.component_mode = detail::as_string(components["mode"]);
  model.component_reference = detail::as_string(components["reference"]);

  const auto component_ids = detail::as_string_vector(components["ids"]);
  Rcpp::NumericVector weights(components["weights"]);
  Rcpp::List attrs(components["attrs"]);

  std::unordered_map<std::string, std::vector<semantic::Index>> active_map;
  for (semantic::Index i = 0;
       i < static_cast<semantic::Index>(model.leaves.size()); ++i) {
    const Rcpp::List acc(accs[static_cast<R_xlen_t>(i)]);
    const auto active_ids = detail::as_string_vector(acc["components"]);
    for (const auto &component_id : active_ids) {
      active_map[component_id].push_back(i);
    }
  }

  model.components.reserve(component_ids.size());
  for (std::size_t i = 0; i < component_ids.size(); ++i) {
    semantic::ComponentSpec component;
    component.id = component_ids[i];
    component.weight = weights[static_cast<R_xlen_t>(i)];
    if (component.id == "__default__") {
      component.active_leaf_indices.resize(model.leaves.size());
      for (std::size_t j = 0; j < model.leaves.size(); ++j) {
        component.active_leaf_indices[j] = static_cast<semantic::Index>(j);
      }
    } else {
      component.active_leaf_indices = active_map[component.id];
    }
    Rcpp::List attr(attrs[component.id]);
    if (attr.containsElementNamed("weight_param")) {
      component.weight_name = detail::as_string(attr["weight_param"]);
    }
    model.components.push_back(std::move(component));
  }

  return model;
}

} // namespace accumulatr::compile

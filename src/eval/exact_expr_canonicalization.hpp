#pragma once

#include <algorithm>
#include <iterator>
#include <map>
#include <utility>
#include <vector>

#include "exact_types.hpp"

namespace accumulatr::eval {
namespace detail {

class ExactExprCanonicalizer {
public:
  explicit ExactExprCanonicalizer(const runtime::ExactEvaluationProgram &program)
      : input_(program),
        canonical_(program.expr_kind.size(), semantic::kInvalidIndex) {
    output_ = input_;
    output_.expr_kind.clear();
    output_.expr_arg_offsets.clear();
    output_.expr_args.clear();
    output_.expr_ref_child.clear();
    output_.expr_blocker_child.clear();
    output_.expr_source_index.clear();
    output_.expr_source_kind.clear();
    output_.expr_source_ids.clear();
    output_.expr_event_k.clear();
    output_.expr_arg_offsets.push_back(0);
  }

  runtime::ExactEvaluationProgram run(std::vector<semantic::Index> &first_competitors) {
    for (auto &root : output_.outcome_expr_root) {
      root = canonicalize(root);
    }
    for (auto &root : output_.outcome_competitor_expr_roots) {
      root = canonicalize(root);
    }
    simplify_competitors(first_competitors);
    return std::move(output_);
  }

private:
  const runtime::ExactEvaluationProgram &input_;
  runtime::ExactEvaluationProgram output_;
  std::vector<semantic::Index> canonical_;
  std::map<std::vector<semantic::Index>, semantic::Index> interned_;

  using Index = semantic::Index;
  using Kind = semantic::ExprKind;
  using Order = std::pair<Index, Index>;

  // Only distinct leaf clocks have zero probability of a finite tie.
  // A pool can share its release with either a member or another pool.
  bool leaf_event(Index id) const {
    return output_kind(id) == Kind::Event &&
        static_cast<semantic::SourceKind>(output_.expr_source_kind[id]) == semantic::SourceKind::Leaf;
  }

  std::vector<Index> alternatives(Index id) const {
    if (output_kind(id) != Kind::Or) return {id};
    return {output_.expr_args.begin() + output_.expr_arg_offsets[id],
            output_.expr_args.begin() + output_.expr_arg_offsets[id + 1]};
  }

  // Compute necessary orders once per canonical expression. A conjunction
  // requires all its children's orders, a disjunction only their intersection.
  std::vector<std::vector<Order>> required_orders() const {
    std::vector<std::vector<Order>> orders(output_.expr_kind.size());
    std::vector<bool> guarded(orders.size());
    for (auto ref : output_.expr_ref_child)
      if (ref != semantic::kInvalidIndex) guarded[ref] = true;
    bool competing = false;
    for (Index id = 0; id < static_cast<Index>(orders.size()); ++id) {
      auto &out = orders[id];
      const auto kind = output_kind(id);
      if (kind == Kind::Guard) {
        const auto ref = output_.expr_ref_child[id];
        out = orders[ref];
        if (!leaf_event(ref)) continue;
        for (auto blocker : alternatives(output_.expr_blocker_child[id])) {
          if (!leaf_event(blocker) || output_.expr_source_index[ref] == output_.expr_source_index[blocker])
            continue;
          out.emplace_back(ref, blocker);
          competing |= guarded[blocker];
        }
        std::sort(out.begin(), out.end());
      } else if (kind == Kind::And || kind == Kind::Or) {
        const auto start = output_.expr_arg_offsets[id];
        for (Index j = start; j < output_.expr_arg_offsets[id + 1]; ++j) {
          const auto &child = orders[output_.expr_args[j]];
          if (j == start) {
            out = child;
          } else if (kind == Kind::And) {
            out.insert(out.end(), child.begin(), child.end());
          } else {
            auto end = std::remove_if(out.begin(), out.end(), [&](auto edge) {
              return !std::binary_search(child.begin(), child.end(), edge);
            });
            out.erase(end, out.end());
            if (out.empty()) break;
          }
        }
        if (kind == Kind::And) {
          std::sort(out.begin(), out.end());
          out.erase(std::unique(out.begin(), out.end()), out.end());
        }
      }
    }
    // Opposite orders require a clock to act as both reference and blocker.
    if (!competing) return {};
    return orders;
  }

  void simplify_competitors(std::vector<Index> &roots) {
    const auto &program = output_;
    if (std::find(program.expr_kind.begin(), program.expr_kind.end(),
                  static_cast<std::uint8_t>(Kind::Guard)) == program.expr_kind.end()) return;
    const auto orders = required_orders();
    if (orders.empty()) return;
    roots = program.outcome_competitor_expr_roots;
    for (std::size_t i = 0; i < program.outcome_expr_root.size(); ++i) {
      const auto &target = orders[program.outcome_expr_root[i]];
      const auto incompatible = [&](Index id) {
        for (auto [a, b] : orders[id])
          if (std::binary_search(target.begin(), target.end(), Order{b, a})) return true;
        return false;
      };
      std::map<std::vector<Index>, std::vector<Index>> races;
      for (Index pos = program.outcome_competitor_offsets[i];
           pos < program.outcome_competitor_offsets[i + 1]; ++pos) {
        auto &root = roots[pos];
        if (root == semantic::kInvalidIndex) continue;
        if (!target.empty() && incompatible(root)) {
          root = semantic::kInvalidIndex;
          continue;
        }
        if (!target.empty() && output_kind(root) == Kind::Or) {
          auto routes = alternatives(root);
          const auto keep = std::remove_if(routes.begin(), routes.end(), incompatible);
          if (keep == routes.end()) continue;
          routes.erase(keep, routes.end());
          root = routes.empty() ? semantic::kInvalidIndex : make_disjunction(std::move(routes));
          if (root == semantic::kInvalidIndex) continue;
        }
        if (output_kind(root) != Kind::Guard) continue;
        const auto ref = program.expr_ref_child[root];
        if (!leaf_event(ref)) continue;
        auto race = alternatives(program.expr_blocker_child[root]);
        race.push_back(ref);
        normalize_child_set(&race);
        races[std::move(race)].push_back(pos);
      }
      // The earliest member of the same race already beats every other
      // member. Keep the external blockers and each outcome's tie priority.
      for (const auto &[race, positions] : races) {
        if (positions.size() < 2) continue;
        const auto reference = [&](Index pos) { return program.expr_ref_child[roots[pos]]; };
        std::vector<Index> refs, external;
        for (auto pos : positions) refs.push_back(reference(pos));
        normalize_child_set(&refs);
        std::set_difference(race.begin(), race.end(), refs.begin(), refs.end(),
                            std::back_inserter(external));
        const auto blocker = make_disjunction(std::move(external));
        for (auto pos : positions) {
          const auto ref = reference(pos);
          roots[pos] = output_kind(blocker) == Kind::Impossible ? ref : intern_guard(ref, blocker);
        }
      }
    }
  }

  semantic::Index canonicalize(const semantic::Index expr_id) {
    if (expr_id == semantic::kInvalidIndex ||
        static_cast<std::size_t>(expr_id) >= input_.expr_kind.size()) {
      return expr_id;
    }
    auto &cached = canonical_[static_cast<std::size_t>(expr_id)];
    if (cached != semantic::kInvalidIndex) {
      return cached;
    }

    const auto kind = input_kind(expr_id);
    switch (kind) {
    case semantic::ExprKind::Event:
      cached = canonical_event(expr_id);
      break;
    case semantic::ExprKind::Impossible:
    case semantic::ExprKind::TrueExpr:
      cached = intern_constant(kind);
      break;
    case semantic::ExprKind::And:
    case semantic::ExprKind::Or:
      cached = canonical_logical(expr_id, kind);
      break;
    case semantic::ExprKind::Not:
      cached = canonical_not(expr_id);
      break;
    case semantic::ExprKind::Guard:
      cached = canonical_guard(expr_id);
      break;
    }
    return cached;
  }

  semantic::ExprKind input_kind(const semantic::Index expr_id) const {
    return static_cast<semantic::ExprKind>(
        input_.expr_kind[static_cast<std::size_t>(expr_id)]);
  }

  semantic::ExprKind output_kind(const semantic::Index expr_id) const {
    return static_cast<semantic::ExprKind>(
        output_.expr_kind[static_cast<std::size_t>(expr_id)]);
  }

  static void normalize_child_set(std::vector<semantic::Index> *children) {
    std::sort(children->begin(), children->end());
    children->erase(std::unique(children->begin(), children->end()),
                    children->end());
  }

  semantic::Index canonical_event(const semantic::Index expr_id) {
    const auto pos = static_cast<std::size_t>(expr_id);
    return intern_event(
        static_cast<semantic::SourceKind>(input_.expr_source_kind[pos]),
        input_.expr_source_index[pos],
        input_.expr_event_k[pos]);
  }

  semantic::Index canonical_not(const semantic::Index expr_id) {
    const auto pos = static_cast<std::size_t>(expr_id);
    if (input_.expr_arg_offsets[pos] + 1 != input_.expr_arg_offsets[pos + 1U]) {
      return semantic::kInvalidIndex;
    }
    const auto child =
        canonicalize(input_.expr_args[
            static_cast<std::size_t>(input_.expr_arg_offsets[pos])]);
    return intern_not(child);
  }

  semantic::Index canonical_guard(const semantic::Index expr_id) {
    const auto pos = static_cast<std::size_t>(expr_id);
    auto ref = canonicalize(input_.expr_ref_child[pos]);
    auto blocker = canonicalize(input_.expr_blocker_child[pos]);
    if (output_kind(ref) == semantic::ExprKind::Guard) {
      blocker = make_disjunction({output_.expr_blocker_child[ref], blocker});
      ref = output_.expr_ref_child[ref];
    }
    return ref == blocker ? ref : intern_guard(ref, blocker);
  }

  std::vector<semantic::Index> canonical_children(
      const semantic::Index expr_id,
      const semantic::ExprKind flatten_kind) {
    std::vector<semantic::Index> out;
    const auto pos = static_cast<std::size_t>(expr_id);
    for (semantic::Index i = input_.expr_arg_offsets[pos];
         i < input_.expr_arg_offsets[pos + 1U];
         ++i) {
      const auto child =
          canonicalize(input_.expr_args[static_cast<std::size_t>(i)]);
      if (child == semantic::kInvalidIndex) {
        continue;
      }
      if (output_kind(child) == flatten_kind) {
        const auto child_pos = static_cast<std::size_t>(child);
        for (semantic::Index j = output_.expr_arg_offsets[child_pos];
             j < output_.expr_arg_offsets[child_pos + 1U];
             ++j) {
          out.push_back(output_.expr_args[static_cast<std::size_t>(j)]);
        }
      } else {
        out.push_back(child);
      }
    }
    return out;
  }

  semantic::Index canonical_logical(const semantic::Index expr_id,
                                    const semantic::ExprKind kind) {
    auto children = canonical_children(expr_id, kind);
    std::vector<semantic::Index> normalized;
    normalized.reserve(children.size());
    for (const auto child : children) {
      const auto child_kind = output_kind(child);
      if (kind == semantic::ExprKind::And) {
        if (child_kind == semantic::ExprKind::Impossible) {
          return intern_constant(semantic::ExprKind::Impossible);
        }
        if (child_kind != semantic::ExprKind::TrueExpr) {
          normalized.push_back(child);
        }
      } else {
        if (child_kind == semantic::ExprKind::TrueExpr) {
          return intern_constant(semantic::ExprKind::TrueExpr);
        }
        if (child_kind != semantic::ExprKind::Impossible) {
          normalized.push_back(child);
        }
      }
    }
    normalize_child_set(&normalized);
    if (normalized.empty()) {
      return intern_constant(kind == semantic::ExprKind::And
                                 ? semantic::ExprKind::TrueExpr
                                 : semantic::ExprKind::Impossible);
    }
    if (normalized.size() == 1U) {
      return normalized.front();
    }
    if (kind == semantic::ExprKind::Or) {
      const auto factored = factored_or(normalized);
      if (factored != semantic::kInvalidIndex) {
        return factored;
      }
    }
    return intern_logical(kind, normalized);
  }

  void collect_conjuncts(const semantic::Index expr_id,
                         std::vector<semantic::Index> *out) {
    if (output_kind(expr_id) != semantic::ExprKind::And) {
      out->push_back(expr_id);
      return;
    }
    const auto pos = static_cast<std::size_t>(expr_id);
    for (semantic::Index i = output_.expr_arg_offsets[pos];
         i < output_.expr_arg_offsets[pos + 1U];
         ++i) {
      collect_conjuncts(output_.expr_args[static_cast<std::size_t>(i)], out);
    }
  }

  semantic::Index make_conjunction(std::vector<semantic::Index> children) {
    normalize_child_set(&children);
    if (children.empty()) {
      return intern_constant(semantic::ExprKind::TrueExpr);
    }
    if (children.size() == 1U) {
      return children.front();
    }
    return intern_logical(semantic::ExprKind::And, children);
  }

  semantic::Index make_disjunction(std::vector<semantic::Index> children) {
    // Rewrites (in particular a guard on a guarded expression) can introduce
    // nested minima after the input expressions have already been flattened.
    for (std::size_t i = 0; i < children.size();) {
      const auto child = children[i];
      if (output_kind(child) != Kind::Or) {
        ++i;
        continue;
      }
      children[i] = children.back();
      children.pop_back();
      children.insert(children.end(), output_.expr_args.begin() + output_.expr_arg_offsets[child],
                      output_.expr_args.begin() + output_.expr_arg_offsets[child + 1]);
    }
    normalize_child_set(&children);
    if (children.empty()) {
      return intern_constant(semantic::ExprKind::Impossible);
    }
    if (children.size() == 1U) {
      return children.front();
    }
    const auto factored = factored_or(children);
    if (factored != semantic::kInvalidIndex) {
      return factored;
    }
    return intern_logical(semantic::ExprKind::Or, children);
  }

  semantic::Index factored_or(
      const std::vector<semantic::Index> &branches) {
    if (branches.size() < 2U) {
      return semantic::kInvalidIndex;
    }

    // Blocking every route by the same event preserves the earliest
    // unblocked completion and its readiness, including ties.
    const auto blocker = output_.expr_blocker_child[branches.front()];
    if (blocker != semantic::kInvalidIndex &&
        std::all_of(branches.begin(), branches.end(), [&](auto id) {
          return output_.expr_blocker_child[id] == blocker;
        })) {
      std::vector<semantic::Index> refs;
      refs.reserve(branches.size());
      for (const auto id : branches) refs.push_back(output_.expr_ref_child[id]);
      return intern_guard(make_disjunction(std::move(refs)), blocker);
    }

    std::vector<std::vector<semantic::Index>> branch_conjuncts;
    branch_conjuncts.reserve(branches.size());
    for (const auto branch : branches) {
      std::vector<semantic::Index> conjuncts;
      collect_conjuncts(branch, &conjuncts);
      normalize_child_set(&conjuncts);
      if (conjuncts.empty()) {
        return semantic::kInvalidIndex;
      }
      branch_conjuncts.push_back(std::move(conjuncts));
    }

    auto common = branch_conjuncts.front();
    for (std::size_t i = 1; i < branch_conjuncts.size(); ++i) {
      std::vector<semantic::Index> next_common;
      std::set_intersection(
          common.begin(),
          common.end(),
          branch_conjuncts[i].begin(),
          branch_conjuncts[i].end(),
          std::back_inserter(next_common));
      common = std::move(next_common);
      if (common.empty()) {
        return semantic::kInvalidIndex;
      }
    }

    std::vector<semantic::Index> residual_branches;
    residual_branches.reserve(branch_conjuncts.size());
    for (const auto &branch : branch_conjuncts) {
      std::vector<semantic::Index> residual;
      std::set_difference(
          branch.begin(),
          branch.end(),
          common.begin(),
          common.end(),
          std::back_inserter(residual));
      if (residual.empty()) {
        return make_conjunction(common);
      }
      residual_branches.push_back(make_conjunction(std::move(residual)));
    }

    auto factored_children = common;
    factored_children.push_back(make_disjunction(std::move(residual_branches)));
    return make_conjunction(std::move(factored_children));
  }

  static void append_key_header(std::vector<semantic::Index> *key,
                                const semantic::ExprKind kind) {
    key->push_back(static_cast<semantic::Index>(kind));
  }

  semantic::Index intern_constant(const semantic::ExprKind kind) {
    std::vector<semantic::Index> key;
    append_key_header(&key, kind);
    return intern_node(
        std::move(key),
        kind,
        {},
        semantic::kInvalidIndex,
        semantic::kInvalidIndex,
        semantic::SourceKind::Leaf,
        semantic::kInvalidIndex,
        0);
  }

  semantic::Index intern_event(const semantic::SourceKind source_kind,
                               const semantic::Index source_index,
                               const int event_k) {
    std::vector<semantic::Index> key;
    append_key_header(&key, semantic::ExprKind::Event);
    key.push_back(static_cast<semantic::Index>(source_kind));
    key.push_back(source_index);
    key.push_back(static_cast<semantic::Index>(event_k));
    return intern_node(
        std::move(key),
        semantic::ExprKind::Event,
        {},
        semantic::kInvalidIndex,
        semantic::kInvalidIndex,
        source_kind,
        source_index,
        event_k);
  }

  semantic::Index intern_logical(const semantic::ExprKind kind,
                                 const std::vector<semantic::Index> &children) {
    std::vector<semantic::Index> key;
    append_key_header(&key, kind);
    key.push_back(static_cast<semantic::Index>(children.size()));
    key.insert(key.end(), children.begin(), children.end());
    return intern_node(
        std::move(key),
        kind,
        children,
        semantic::kInvalidIndex,
        semantic::kInvalidIndex,
        semantic::SourceKind::Leaf,
        semantic::kInvalidIndex,
        0);
  }

  semantic::Index intern_not(const semantic::Index child) {
    std::vector<semantic::Index> key;
    append_key_header(&key, semantic::ExprKind::Not);
    key.push_back(child);
    return intern_node(
        std::move(key),
        semantic::ExprKind::Not,
        std::vector<semantic::Index>{child},
        semantic::kInvalidIndex,
        semantic::kInvalidIndex,
        semantic::SourceKind::Leaf,
        semantic::kInvalidIndex,
        0);
  }

  semantic::Index intern_guard(const semantic::Index ref,
                               const semantic::Index blocker) {
    std::vector<semantic::Index> key;
    append_key_header(&key, semantic::ExprKind::Guard);
    key.push_back(ref);
    key.push_back(blocker);
    return intern_node(
        std::move(key),
        semantic::ExprKind::Guard,
        {},
        ref,
        blocker,
        semantic::SourceKind::Leaf,
        semantic::kInvalidIndex,
        0);
  }

  semantic::Index intern_node(std::vector<semantic::Index> key,
                              const semantic::ExprKind kind,
                              const std::vector<semantic::Index> &children,
                              const semantic::Index ref,
                              const semantic::Index blocker,
                              const semantic::SourceKind source_kind,
                              const semantic::Index source_index,
                              const int event_k) {
    const auto found = interned_.find(key);
    if (found != interned_.end()) {
      return found->second;
    }

    const auto expr_id =
        static_cast<semantic::Index>(output_.expr_kind.size());
    output_.expr_kind.push_back(static_cast<std::uint8_t>(kind));
    output_.expr_args.insert(
        output_.expr_args.end(), children.begin(), children.end());
    output_.expr_arg_offsets.push_back(
        static_cast<semantic::Index>(output_.expr_args.size()));
    output_.expr_ref_child.push_back(ref);
    output_.expr_blocker_child.push_back(blocker);
    output_.expr_source_index.push_back(source_index);
    output_.expr_source_kind.push_back(
        static_cast<std::uint8_t>(source_kind));
    output_.expr_source_ids.push_back(semantic::kInvalidIndex);
    output_.expr_event_k.push_back(event_k);
    interned_.emplace(std::move(key), expr_id);
    return expr_id;
  }
};

} // namespace detail
} // namespace accumulatr::eval

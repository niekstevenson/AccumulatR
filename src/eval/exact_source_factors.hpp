#pragma once

#include <climits>
#include "exact_types.hpp"
#include "exact_region.hpp"
#include "exact_compiled_math_lowering.hpp"

namespace accumulatr::eval::detail {

inline void exact_order_region_reduce_bounds(
    const ExactOrderRegionTimeClosure &closure,
    std::vector<semantic::Index> *times,
    const bool keep_latest) {
  std::vector<semantic::Index> reduced;
  for (const auto time_id : *times) {
    bool dominated = false;
    for (const auto other_time_id : *times) {
      if (time_id == other_time_id) {
        continue;
      }
      if (keep_latest) {
        if (exact_order_region_canonical_relation(
                closure, time_id, other_time_id) != 0U) {
          dominated = true;
          break;
        }
      } else {
        if (exact_order_region_canonical_relation(
                closure, other_time_id, time_id) != 0U) {
          dominated = true;
          break;
        }
      }
    }
    if (!dominated &&
        std::find(reduced.begin(), reduced.end(), time_id) == reduced.end()) {
      reduced.push_back(time_id);
    }
  }
  *times = std::move(reduced);
}

inline void exact_order_region_reduce_bounds(
    const ExactRegionCell &term,
    std::vector<semantic::Index> *times,
    const bool keep_latest) {
  exact_order_region_reduce_bounds(
      exact_order_region_build_time_closure(term), times, keep_latest);
}

// Open bounds precede closed bounds so a tied limiting endpoint selects the
// stricter condition. This matters when conditioning gives a pool finite atoms.
inline semantic::Index exact_order_region_source_interval_partition_node(
    ExactVariantBuildState *plan,
    const semantic::Index source_id,
    const std::vector<semantic::Index> &lower_time_ids,
    const std::vector<semantic::Index> &upper_time_ids,
    const semantic::Index source_view_id,
    const ExactRegionCell *cell = nullptr) {
  using Index = semantic::Index;
  struct Endpoint { Index time; bool inclusive; };
  const bool atoms = source_view_id > 0 &&
      plan->source_kernels[source_id].kind == CompiledSourceChannelKernelKind::PoolKOfN;
  const auto endpoints = [&](const std::vector<Index> &times, ExactRegionAtomKind kind) {
    std::vector<Endpoint> out;
    for (const auto time : times) {
      bool inclusive = false;
      if (cell) {
        for (const auto &atom : cell->atoms) {
          if (atom.kind == kind && atom.lhs.id == source_id && atom.rhs.id == time) {
            inclusive = atom.inclusive;
            break;
          }
        }
      }
      out.push_back({time, inclusive});
    }
    if (atoms) std::stable_sort(out.begin(), out.end(),
        [](const Endpoint &a, const Endpoint &b) { return a.inclusive < b.inclusive; });
    if (out.empty()) out.push_back({semantic::kInvalidIndex, false});
    return out;
  };
  const auto lower = endpoints(lower_time_ids, ExactRegionAtomKind::SourceLower);
  const auto upper = endpoints(upper_time_ids, ExactRegionAtomKind::SourceUpper);
  auto &math = plan->compiled_math;
  const auto value = [&](Endpoint bound, CompiledMathNodeKind kind, bool strict) {
    return compiled_math_source_node(&math, kind, source_id, bound.time,
        source_view_id, semantic::kInvalidIndex, atoms && strict);
  };
  std::vector<Index> candidates;
  for (std::size_t l = 0; l < lower.size(); ++l) {
    for (std::size_t u = 0; u < upper.size(); ++u) {
      Index node;
      if (lower[l].time == semantic::kInvalidIndex) {
        node = upper[u].time == semantic::kInvalidIndex ? compiled_math_constant(&math, 1.0) :
            value(upper[u], CompiledMathNodeKind::SourceCdf, !upper[u].inclusive);
      } else if (upper[u].time == semantic::kInvalidIndex) {
        node = value(lower[l], CompiledMathNodeKind::SourceSurvival, lower[l].inclusive);
      } else if (lower[l].time == upper[u].time &&
                 (!atoms || !lower[l].inclusive || !upper[u].inclusive)) {
        node = compiled_math_constant(&math, 0.0);
      } else {
        node = compiled_math_algebra_node(&math, CompiledMathNodeKind::CleanSignedSum,
            {value(upper[u], CompiledMathNodeKind::SourceCdf, !upper[u].inclusive),
             compiled_math_unary_node(&math, CompiledMathNodeKind::Negate,
                 value(lower[l], CompiledMathNodeKind::SourceCdf, lower[l].inclusive))});
        node = compiled_math_time_gate_node(&math, node, upper[u].time, lower[l].time);
      }
      for (std::size_t j = 0; j < lower.size(); ++j) if (j != l) {
        node = (j < l ? compiled_math_strict_time_gate_node : compiled_math_time_gate_node)(
            &math, node, lower[l].time, lower[j].time, CompiledMathValueKind::Scalar);
      }
      for (std::size_t j = 0; j < upper.size(); ++j) if (j != u) {
        node = (j < u ? compiled_math_strict_time_gate_node : compiled_math_time_gate_node)(
            &math, node, upper[j].time, upper[u].time, CompiledMathValueKind::Scalar);
      }
      candidates.push_back(node);
    }
  }
  return compiled_math_algebra_node(&math, CompiledMathNodeKind::Sum, std::move(candidates));
}

// Compile a joint event region by conditioning at shared causal boundaries.
// Each remaining kernel has disjoint primitive support given those boundaries.
class ExactSourceFactorCompiler {
  using Index = semantic::Index;
  static constexpr Index invalid = semantic::kInvalidIndex;
  static constexpr Index observed = static_cast<Index>(CompiledMathTimeSlot::Observed);
  static constexpr Index infinity = static_cast<Index>(CompiledMathTimeSlot::Infinity);
  struct State {
    ExactRegionCell cell;
    std::vector<Index> times;
    std::vector<Index> integrated;
  };
  struct Boundary { Index time; bool strict; };

public:
  ExactSourceFactorCompiler(ExactVariantBuildState *plan, ExactOrderRegionBuilder builder)
      : plan_(*plan), math_(plan->compiled_math), builder_(builder) {}

  Index compile(const ExactRegionCell &cell, std::vector<Index> integrated = {}) {
    State state;
    state.times.assign(plan_.source_count, invalid);
    state.integrated = std::move(integrated);
    for (const auto &atom : cell.atoms) {
      if (atom.lhs.kind == ExactRegionVarKind::SourceTime ||
          atom.kind == ExactRegionAtomKind::TimeOrder) state.cell.atoms.push_back(atom);
      if (atom.lhs.kind == ExactRegionVarKind::Time) exact_order_region_reserve_time(&builder_, atom.lhs.id);
      if (atom.rhs.kind == ExactRegionVarKind::Time) exact_order_region_reserve_time(&builder_, atom.rhs.id);
    }
    state.cell.equalities = cell.equalities;
    return compile(std::move(state));
  }

private:
  template <typename Visit>
  void parents(const Index source, Visit visit) const {
    const auto &kernel = plan_.source_kernels[source];
    if (kernel.kind == CompiledSourceChannelKernelKind::LeafOnsetConvolution) {
      visit(kernel.onset_source_id);
    } else if (kernel.kind == CompiledSourceChannelKernelKind::PoolKOfN) {
      for (Index i = 0; i < kernel.pool_member_count; ++i) {
        visit(plan_.program.pool_member_source_ids[kernel.pool_member_offset + i]);
      }
    }
  }

  std::vector<Index> sources(const State &state) const {
    std::vector<Index> out;
    for (const auto &atom : state.cell.atoms) {
      if (atom.lhs.kind == ExactRegionVarKind::SourceTime) out.push_back(atom.lhs.id);
    }
    std::sort(out.begin(), out.end());
    out.erase(std::unique(out.begin(), out.end()), out.end());
    return out;
  }

  void canonicalize(State *state) {
    const auto closure = exact_order_region_build_time_closure(state->cell);
    for (auto &time : state->times) {
      if (time != invalid && time != infinity) time = exact_order_region_canonical_time(closure, time);
    }
    auto &integrated = state->integrated;
    integrated.erase(std::remove_if(integrated.begin(), integrated.end(), [&](Index time) {
      return exact_order_region_canonical_time(closure, time) != time;
    }), integrated.end());
    exact_order_region_canonicalize_term(&state->cell);
  }

  void exact(State *state, Index source, Index time) {
    const auto existing = exact_order_region_exact_time_for_source(state->cell, source);
    if (existing != invalid) {
      exact_region_append_equality(&state->cell, existing, time,
          ExactRegionEqualityMass::PositiveMass, ExactRegionEqualityOrigin::SharedLatentIdentity);
    } else {
      exact_order_region_append_exact(&state->cell, source, time);
    }
  }

  Index view(const State &state, Index source) {
    std::vector<std::pair<Index, Index>> bindings;
    const auto visit = [&](auto &&self, Index parent) -> void {
      if (state.times[parent] != invalid) bindings.emplace_back(parent, state.times[parent]);
      else parents(parent, [&](Index next) { self(self, next); });
    };
    parents(source, [&](Index parent) { visit(visit, parent); });
    return compiled_math_source_view(&math_, std::move(bindings));
  }

  // A kth completion equals t when at least k members are <= t and at least
  // n-k+1 are >= t. Apply identities implied by the region before counting
  // shared ancestors, so a known loser does not remain a downstream parent.
  bool bind_pool_releases(State *state) {
    const auto closure = exact_order_region_build_time_closure(state->cell);
    const auto time_of = [&](Index source) {
      return state->times[source] != invalid ? state->times[source]
          : exact_order_region_exact_time_for_source(state->cell, source);
    };
    const auto before = [&](Index a, Index b) {
      return a != invalid && b != invalid && a != infinity && b != infinity &&
          exact_order_region_canonical_relation(closure, a, b) != 0U;
    };
    for (Index source = 0; source < plan_.source_count; ++source) {
      const auto &kernel = plan_.source_kernels[source];
      if (kernel.kind != CompiledSourceChannelKernelKind::PoolKOfN) continue;
      for (Index i = 0; i < kernel.pool_member_count; ++i) {
        const auto release = plan_.program.pool_member_source_ids[kernel.pool_member_offset + i];
        const auto time = time_of(release);
        if (time == invalid || time == infinity || state->times[source] == time) continue;
        int preceding = 0, following = 0;
        parents(source, [&](Index member) {
          const auto fixed = time_of(member);
          bool le = before(fixed, time), ge = before(time, fixed);
          for (const auto &atom : state->cell.atoms) {
            if (atom.lhs.kind != ExactRegionVarKind::SourceTime || atom.lhs.id != member) continue;
            if (atom.kind == ExactRegionAtomKind::SourceUpper) le = le || before(atom.rhs.id, time);
            if (atom.kind == ExactRegionAtomKind::SourceLower) ge = ge || before(time, atom.rhs.id);
          }
          preceding += le;
          following += ge;
        });
        if (preceding < kernel.pool_k || following <= kernel.pool_member_count - kernel.pool_k) continue;
        const auto existing = time_of(source);
        if (existing != invalid && existing != time) {
          if (existing == infinity) {
            state->cell.impossible = true;
            return true;
          }
          exact_region_append_equality(&state->cell, existing, time,
              ExactRegionEqualityMass::PositiveMass, ExactRegionEqualityOrigin::SharedLatentIdentity);
        }
        state->times[source] = time;
        std::vector<ExactRegionAtom> constraints;
        auto &atoms = state->cell.atoms;
        atoms.erase(std::remove_if(atoms.begin(), atoms.end(), [&](const ExactRegionAtom &atom) {
          if (atom.lhs.kind != ExactRegionVarKind::SourceTime || atom.lhs.id != source) return false;
          constraints.push_back(atom);
          return true;
        }), atoms.end());
        // Reinsert through the region algebra: a bound on an already fixed
        // release becomes a time order, not an unused source bound.
        for (const auto &atom : constraints) {
          if (atom.kind == ExactRegionAtomKind::SourceExact) exact(state, release, atom.rhs.id);
          else if (atom.kind == ExactRegionAtomKind::SourceLower)
            exact_order_region_append_lower(&state->cell, release, atom.rhs.id, atom.inclusive);
          else if (atom.kind == ExactRegionAtomKind::SourceUpper)
            exact_order_region_append_upper(&state->cell, release, atom.rhs.id, atom.inclusive);
        }
        return true;
      }
    }
    return false;
  }

  // A pool containing a fixed member has a conditional atom at that member's
  // time. Expand its release identity before integrating, retaining that atom.
  Index fixed_member_pool(const State &state, Index source, bool density) const {
    const auto &kernel = plan_.source_kernels[source];
    if (density && kernel.kind == CompiledSourceChannelKernelKind::PoolKOfN) {
      for (Index i = 0; i < kernel.pool_member_count; ++i) {
        const auto member = plan_.program.pool_member_source_ids[kernel.pool_member_offset + i];
        if (state.times[member] != invalid && state.times[member] != infinity) return source;
      }
    }
    Index found = invalid;
    parents(source, [&](Index parent) {
      if (found == invalid && state.times[parent] == invalid) {
        found = fixed_member_pool(state, parent,
            density || kernel.kind == CompiledSourceChannelKernelKind::LeafOnsetConvolution);
      }
    });
    return found;
  }

  Index expand_pool(State state, Index source) {
    Index time = exact_order_region_exact_time_for_source(state.cell, source);
    Index tail_node = invalid;
    if (time == invalid) {
      auto tail = state;
      tail.times[source] = infinity;
      exact_order_region_append_lower(&tail.cell, source, observed);
      tail_node = compile(std::move(tail));
      time = exact_order_region_new_time(&builder_);
      state.integrated.push_back(time);
      exact(&state, source, time);
      exact_order_region_append_time_order(&state.cell, time, observed, false);
    }
    state.times[source] = time;
    // The density of a pool is carried by its releasing member, once only.
    state.cell.atoms.erase(std::remove_if(state.cell.atoms.begin(), state.cell.atoms.end(),
        [&](const ExactRegionAtom &atom) { return atom.lhs.kind == ExactRegionVarKind::SourceTime && atom.lhs.id == source; }),
        state.cell.atoms.end());
    const auto &kernel = plan_.source_kernels[source];
    std::vector<Index> members;
    parents(source, [&](Index member) { members.push_back(member); });
    std::vector<Index> branches;
    if (tail_node != invalid) branches.push_back(tail_node);
    for (std::size_t release = 0; release < members.size(); ++release) {
      const auto subsets = [&](auto &&self, std::size_t i, int needed, State branch) -> void {
        if (needed < 0 || needed > static_cast<int>(members.size() - i)) return;
        if (i == members.size()) {
          if (needed != 0) return;
          const auto member = members[release];
          if (state.times[member] != invalid &&
              exact_order_region_exact_time_for_source(branch.cell, member) == invalid) {
            exact_region_append_equality(&branch.cell, time, state.times[member],
                ExactRegionEqualityMass::PositiveMass, ExactRegionEqualityOrigin::SharedLatentIdentity);
          } else exact(&branch, member, time);
          branches.push_back(compile(std::move(branch)));
          return;
        }
        if (i == release) { self(self, i + 1U, needed, std::move(branch)); return; }
        const auto member = members[i];
        const auto bound = state.times[member];
        auto before = branch;
        if (bound == infinity) {
          before.cell.impossible = true;
        } else if (bound != invalid) {
          exact_order_region_append_time_order(&before.cell, bound, time, i > release);
          exact_order_region_append_time_order(&branch.cell, time, bound, i < release);
        } else {
          exact_order_region_append_upper(&before.cell, member, time, i < release);
          exact_order_region_append_lower(&branch.cell, member, time, i > release);
        }
        self(self, i + 1U, needed - 1, std::move(before));
        self(self, i + 1U, needed, std::move(branch));
      };
      subsets(subsets, 0U, kernel.pool_k - 1, state);
    }
    return compiled_math_algebra_node(&math_, CompiledMathNodeKind::Sum, std::move(branches));
  }

  // Propagate a region's lower bounds through the causal graph. A kth release
  // cannot precede a bound shared by n-k+1 members. This prunes impossible
  // release orders before conditioning creates more integration variables.
  bool causal_bounds_consistent(const State &state, const ExactOrderRegionTimeClosure &closure) const {
    for (const auto &bound : state.cell.atoms) {
      if (bound.kind != ExactRegionAtomKind::SourceExact &&
          bound.kind != ExactRegionAtomKind::SourceUpper) continue;
      const auto source = bound.lhs.id, time = bound.rhs.id;
      std::vector<std::int8_t> memo(2 * plan_.source_count, -1);
      const auto after = [&](auto &&self, Index ancestor, bool strict) -> bool {
        auto &cached = memo[2 * ancestor + strict];
        if (cached >= 0) return cached;
        const auto bound_after = [&](Index bound, bool open) {
          if (bound == infinity) return time != infinity;
          const auto relation = exact_order_region_canonical_relation(closure, time, bound);
          return relation == 2U || (relation != 0U && (!strict || open));
        };
        bool result = state.times[ancestor] != invalid && bound_after(state.times[ancestor], false);
        for (const auto &atom : state.cell.atoms) {
          if (atom.lhs.kind != ExactRegionVarKind::SourceTime || atom.lhs.id != ancestor) continue;
          if (atom.kind == ExactRegionAtomKind::SourceExact || atom.kind == ExactRegionAtomKind::SourceLower)
            result = result || bound_after(atom.rhs.id, atom.kind == ExactRegionAtomKind::SourceLower && !atom.inclusive);
        }
        const auto &kernel = plan_.source_kernels[ancestor];
        if (!result && kernel.kind == CompiledSourceChannelKernelKind::LeafOnsetConvolution) {
          result = self(self, kernel.onset_source_id, false);
        } else if (!result && kernel.kind == CompiledSourceChannelKernelKind::PoolKOfN) {
          int count = 0;
          parents(ancestor, [&](Index member) { count += self(self, member, strict); });
          result = count > kernel.pool_member_count - kernel.pool_k;
        }
        cached = result;
        return result;
      };
      const auto &kernel = plan_.source_kernels[source];
      if (kernel.kind == CompiledSourceChannelKernelKind::LeafOnsetConvolution &&
          after(after, kernel.onset_source_id, false)) return false;
      if (kernel.kind == CompiledSourceChannelKernelKind::PoolKOfN) {
        int count = 0;
        parents(source, [&](Index member) { count += after(after, member, true); });
        if (count > kernel.pool_member_count - kernel.pool_k) return false;
      }
    }
    return true;
  }

  Index compile(State state) {
    do {
      canonicalize(&state);
      if (state.cell.impossible) return compiled_math_constant(&math_, 0.0);
    } while (bind_pool_releases(&state));
    const auto closure = exact_order_region_build_time_closure(state.cell);
    if (!causal_bounds_consistent(state, closure)) return compiled_math_constant(&math_, 0.0);
    const auto roots = sources(state);
    for (const auto source : roots) {
      const auto pool = fixed_member_pool(state, source,
          exact_order_region_exact_time_for_source(state.cell, source) != invalid);
      if (pool != invalid) return expand_pool(std::move(state), pool);
    }
    std::vector<int> uses(plan_.source_count, 0), depth(plan_.source_count, INT_MAX);
    const auto count = [&](auto &&self, Index source, int level) -> void {
      if (uses[source] == 2 && depth[source] <= level) return;
      uses[source] = std::min(2, uses[source] + 1);
      depth[source] = std::min(depth[source], level);
      parents(source, [&](Index parent) {
        if (state.times[parent] == invalid) self(self, parent, level + 1);
      });
    };
    for (const auto source : roots) count(count, source, 0);
    Index shared = invalid;
    for (Index source = 0; source < plan_.source_count; ++source) {
      if (uses[source] > 1 && state.times[source] == invalid &&
          (shared == invalid || depth[source] < depth[shared])) shared = source;
    }
    if (shared != invalid) {
      const auto known = exact_order_region_exact_time_for_source(state.cell, shared);
      if (known != invalid) {
        state.times[shared] = known;
        return compile(std::move(state));
      }
      auto tail = state;
      tail.times[shared] = infinity;
      exact_order_region_append_lower(&tail.cell, shared, observed);
      const auto time = exact_order_region_new_time(&builder_);
      state.times[shared] = time;
      state.integrated.push_back(time);
      exact(&state, shared, time);
      exact_order_region_append_time_order(&state.cell, time, observed, false);
      return compiled_math_algebra_node(&math_, CompiledMathNodeKind::Sum,
          {compile(std::move(state)), compile(std::move(tail))});
    }
    return emit(std::move(state), closure);
  }

  void mandatory_boundaries(const State &state, Index source,
      const ExactOrderRegionTimeClosure &closure, std::vector<Boundary> *times) const {
    const auto &kernel = plan_.source_kernels[source];
    std::vector<std::vector<Boundary>> members;
    std::vector<Index> candidates;
    parents(source, [&](Index parent) {
      auto &member = members.emplace_back();
      if (state.times[parent] != invalid) member.push_back({state.times[parent], false});
      else mandatory_boundaries(state, parent, closure, &member);
      if (kernel.kind == CompiledSourceChannelKernelKind::LeafOnsetConvolution)
        for (auto &bound : member) bound.strict = true;
      for (const auto &bound : member) candidates.push_back(bound.time);
    });
    // A kth completion is after a bound shared by at least n-k+1 members.
    const auto required = kernel.kind == CompiledSourceChannelKernelKind::PoolKOfN
        ? kernel.pool_member_count - kernel.pool_k + 1 : 1;
    std::sort(candidates.begin(), candidates.end());
    candidates.erase(std::unique(candidates.begin(), candidates.end()), candidates.end());
    for (const auto candidate : candidates) {
      int count = 0, strict = 0;
      for (const auto &member : members) {
        bool ge = false, gt = false;
        for (const auto &bound : member) {
          const auto relation = bound.time == candidate ? 1U
              : bound.time == infinity ? 2U
              : exact_order_region_canonical_relation(closure, candidate, bound.time);
          ge = ge || relation != 0U;
          gt = gt || relation == 2U || (relation != 0U && bound.strict);
        }
        count += ge;
        strict += gt;
      }
      if (count >= required) times->push_back({candidate, strict >= required});
    }
  }

  // Eliminate a local time before it couples otherwise independent factors.
  // The graph includes ordering bounds as well as PDF/CDF dependencies.
  std::vector<Index> integration_order(const State &state, const std::vector<Index> &factors) const {
    const auto &times = state.integrated;
    const auto n = times.size();
    if (n < 2U) return times;
    std::vector<std::uint8_t> edges(n * n, 0), active(n, 1);
    const auto connect = [&](std::size_t a, std::size_t b) {
      if (a != b) edges[a * n + b] = edges[b * n + a] = 1;
    };
    std::vector<std::size_t> scope;
    for (const auto factor : factors) {
      scope.clear();
      for (std::size_t i = 0; i < n; ++i)
        if (compiled_math_depends_on_integral_scope(math_, factor, times[i])) scope.push_back(i);
      for (std::size_t i = 0; i < scope.size(); ++i)
        for (std::size_t j = 0; j < i; ++j) connect(scope[i], scope[j]);
    }
    const auto order_edge = [&](Index a, Index b) {
      const auto i = std::find(times.begin(), times.end(), a), j = std::find(times.begin(), times.end(), b);
      if (i != times.end() && j != times.end()) connect(i - times.begin(), j - times.begin());
    };
    for (const auto &order : exact_region_time_order_atoms(state.cell)) order_edge(order.before_time_id, order.after_time_id);
    for (const auto &equality : state.cell.equalities) order_edge(equality.lhs_time_id, equality.rhs_time_id);
    std::vector<Index> result;
    result.reserve(n);
    while (result.size() < n) {
      std::size_t selected = n, degree = n;
      for (std::size_t i = n; i-- > 0;) {
        if (!active[i]) continue;
        std::size_t count = 0;
        for (std::size_t j = 0; j < n; ++j) count += active[j] && edges[i * n + j];
        if (selected == n || count < degree) { selected = i; degree = count; }
      }
      active[selected] = 0;
      result.push_back(times[selected]);
      for (std::size_t i = 0; i < n; ++i) if (active[i] && edges[selected * n + i])
        for (std::size_t j = 0; j < i; ++j) if (active[j] && edges[selected * n + j]) connect(i, j);
    }
    return result;
  }

  Index emit(State state, const ExactOrderRegionTimeClosure &source_closure) {
    std::vector<Index> factors;
    for (const auto source : sources(state)) {
      const auto source_view = view(state, source);
      const auto time = exact_order_region_exact_time_for_source(state.cell, source);
      std::vector<Boundary> origins;
      mandatory_boundaries(state, source, source_closure, &origins);
      std::vector<Index> lower, upper;
      for (const auto &bound : exact_region_lower_source_atoms(state.cell)) if (bound.source_id == source) lower.push_back(bound.time_id);
      const auto upper_bounds = exact_region_upper_source_atoms(state.cell);
      for (const auto &bound : upper_bounds) if (bound.source_id == source) upper.push_back(bound.time_id);
      const bool never = std::any_of(origins.begin(), origins.end(),
          [](const Boundary &bound) { return bound.time == infinity; });
      if (never) {
        if (time != invalid || !upper.empty()) return compiled_math_constant(&math_, 0.0);
        continue;
      }
      for (const auto origin : origins) {
        if (time != invalid) exact_order_region_append_time_order(&state.cell, origin.time, time, origin.strict);
        for (const auto &bound : upper_bounds) if (bound.source_id == source)
          exact_order_region_append_time_order(&state.cell, origin.time, bound.time_id, origin.strict || !bound.inclusive);
      }
      if (time != invalid) {
        factors.push_back(compiled_math_source_node(&math_, CompiledMathNodeKind::SourcePdf, source, time, source_view));
      } else {
        factors.push_back(exact_order_region_source_interval_partition_node(
            &plan_, source, lower, upper, source_view, &state.cell));
      }
    }
    const auto integration = integration_order(state, factors);
    auto node = compiled_math_algebra_node(&math_, CompiledMathNodeKind::Product, std::move(factors));
    for (const auto &equality : state.cell.equalities) {
      if (equality.lhs_time_id == equality.rhs_time_id) continue;
      node = compiled_math_time_gate_node(&math_, node, equality.lhs_time_id, equality.rhs_time_id);
      node = compiled_math_time_gate_node(&math_, node, equality.rhs_time_id, equality.lhs_time_id);
    }
    for (const auto &order : exact_region_time_order_atoms(state.cell)) {
      node = (order.strict ? compiled_math_strict_time_gate_node : compiled_math_time_gate_node)(
          &math_, node, order.after_time_id, order.before_time_id, CompiledMathValueKind::Scalar);
    }
    const auto closure = exact_order_region_build_time_closure(state.cell);
    if (closure.impossible) return compiled_math_constant(&math_, 0.0);
    for (std::size_t i = 0; i < integration.size(); ++i) {
      const auto time = integration[i];
      std::vector<Index> lower, upper;
      const auto available = [&](Index limit) {
        return std::find(integration.begin(), integration.begin() + i + 1U, limit) == integration.begin() + i + 1U;
      };
      for (const auto &order : exact_region_time_order_atoms(state.cell)) {
        if (order.after_time_id == time && available(order.before_time_id)) lower.push_back(order.before_time_id);
        if (order.before_time_id == time && available(order.after_time_id)) upper.push_back(order.after_time_id);
      }
      exact_order_region_reduce_bounds(closure, &lower, true);
      exact_order_region_reduce_bounds(closure, &upper, false);
      if (lower.empty()) lower.push_back(invalid);
      if (upper.empty()) upper.push_back(observed);
      std::vector<Index> pieces;
      const auto root = compiled_math_make_root(&math_, node);
      for (std::size_t l = 0; l < lower.size(); ++l) for (std::size_t u = 0; u < upper.size(); ++u) {
        auto piece = compiled_math_integral_node(&math_, CompiledMathNodeKind::Integral, root, upper[u], 0, time, lower[l]);
        for (std::size_t j = 0; j < lower.size(); ++j) if (j != l) {
          piece = (j < l ? compiled_math_strict_time_gate_node : compiled_math_time_gate_node)(
              &math_, piece, lower[l], lower[j], CompiledMathValueKind::Scalar);
        }
        for (std::size_t j = 0; j < upper.size(); ++j) if (j != u) {
          piece = (j < u ? compiled_math_strict_time_gate_node : compiled_math_time_gate_node)(
              &math_, piece, upper[j], upper[u], CompiledMathValueKind::Scalar);
        }
        pieces.push_back(piece);
      }
      node = compiled_math_algebra_node(&math_, CompiledMathNodeKind::Sum, std::move(pieces));
    }
    return node;
  }

  ExactVariantBuildState &plan_;
  CompiledMathProgram &math_;
  ExactOrderRegionBuilder builder_;
};

inline semantic::Index compile_joint_source_node(
    ExactVariantBuildState *plan, CompiledMathNodeKind kind,
    semantic::Index source, semantic::Index time) {
  ExactRegionCell cell;
  if (kind == CompiledMathNodeKind::SourcePdf) exact_order_region_append_exact(&cell, source, time);
  else if (kind == CompiledMathNodeKind::SourceCdf) exact_order_region_append_upper(&cell, source, time);
  else exact_order_region_append_lower(&cell, source, time);
  return ExactSourceFactorCompiler(plan, {}).compile(cell);
}

} // namespace accumulatr::eval::detail

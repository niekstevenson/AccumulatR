#pragma once

#include <deque>
#include <map>
#include <optional>
#include "gradient_tape.hpp"
#include "leaf_gradient.hpp"

namespace accumulatr::eval::detail::gradient {

using Source = CompiledMathSourceProductProgram;
using Kind = CompiledMathSourceProductProgramKind;
using Op = CompiledMathNodeKind;

struct Factor {
  int index, parameters;
  leaf::DistKind kind;
  Op channel;
  Value start, q;
  const double *base;
  double prefix;
  Partial p, sum;
  std::optional<Exgauss> exgauss;
};

struct Frame {
  std::vector<Factor> factors;
  std::vector<Value> values, mass, density;
  Partition partition;
};

struct Workspace {
  Tape tape;
  std::deque<Frame> frames;
  std::vector<Time> times;
  std::vector<Value> observations;
  std::vector<double> numerator, denominator, normalization;

  // Per evaluation, an integral can recur across observations,
  // trigger states and outcomes. Its partials use within-trial cell indices.
  struct Result { double value; std::vector<Tape::Edge> partials; };
  std::map<std::vector<double>, Result> integrals;
  std::vector<double> key;

  Frame &frame(int depth) {
    if (depth >= int(frames.size())) frames.resize(depth + 1);
    return frames[depth];
  }
};

inline Value probability(Value v) {
  return v.x < 0 || v.x > 1 ? Value(clamp_probability(v.x)) : v;
}

struct Evaluator {
  Workspace &work;
  const ExactVariantPlan &plan;
  const ParamMatrixView &matrix;
  const int *offsets;
  int leaves;
  const CompiledMathProgram &program = plan.compiled_math;
  Tape &tape = work.tape;
  std::vector<Time> &times = work.times;
  int row = 0;
  const std::uint8_t *started = nullptr;

  Value cell(int offset, int column) const {
    return {matrix.base[row + offset + column * matrix.nrow], offset + column * leaves};
  }
  Value param(int leaf, int column) const { return cell(offsets[leaf], column); }

  Value delay(const Source &s) const {
    const auto &desc = plan.leaf_descriptors[s.leaf_index];
    const double onset = matrix.onset ? matrix.onset[row + offsets[s.leaf_index]] : desc.onset_abs_value;
    return param(s.leaf_index, 1).shift(onset + s.leaf_onset_lag);
  }
  Value failure(int leaf) const {
    const int trigger = plan.leaf_descriptors[leaf].trigger_index;
    if (trigger < 0) return 0;
    if (started[trigger] <= 1) return 1 - started[trigger];
    return param(leaf, 0);
  }
  Value at(int slot) const {
    const auto t = times[slot];
    return tape.add(t.origin, t.offset);
  }
  int member(const Source &s, int i) const {
    return program.source_program_members[s.member_programs.offset + i];
  }
  Value support(int id, int depth) {
    const auto &s = program.source_programs[id];
    switch (s.kind) {
    case Kind::ConstantZero: return INFINITY;
    case Kind::FixedTime: return at(s.fixed_time_id);
    case Kind::LeafAbsolute: return delay(s);
    case Kind::OnsetConvolution: return tape.add(support(s.onset_source_program_id, depth), delay(s));
    case Kind::PoolKOfN: {
      auto &v = work.frame(depth).mass;
      v.resize(s.member_programs.size);
      for (int i = 0; i < s.member_programs.size; ++i) v[i] = support(member(s, i), depth + 1);
      const auto kth = v.begin() + s.pool_k - 1;
      std::nth_element(v.begin(), kth, v.end(), [](Value a, Value b) { return a.x < b.x; });
      return *kth;
    }
    }
    return INFINITY;
  }

  // The shift of every support boundary is active, including an onset bound
  // to a latent completion. Interior cuts only help the integration accuracy.
  void clock(Partition &part, const Source &s, Value start, bool backwards = false, bool residual = false) {
    const int pos = row + offsets[s.leaf_index];
    const ExactLaneLeafBatchView view{matrix.base, matrix.onset, nullptr, nullptr,
                                      -1, matrix.nrow, 0};
    const auto win = leaf_time_window(s, view, pos, 0);
    // A convolution adds the powers at zero. Smooth the density and
    // its shape derivative (which also contains a log elapsed time).
    double power = 1;
    const Source *stage = &s;
    double shape = 0;
    while (leaf::DistKind(stage->leaf_dist_kind) == leaf::DistKind::Gamma) {
      shape += view.param(0, row + offsets[stage->leaf_index]);
      if (backwards || stage->kind != Kind::OnsetConvolution) break;
      stage = &program.source_programs[stage->onset_source_program_id];
      if (stage->leaf_index < 0) break;
    }
    if (residual && shape > 0) shape += 1;
    if (shape > 0 && shape < 6)
      power = shape < 1 ? 3 / shape : std::ceil(6 / shape);
    part.cut(start, backwards ? power : 1, backwards ? 1 : power);
    for (double t : {win.lower, win.shoulder, win.upper})
      if (t > 0) part.cut(start.shift(backwards ? -t : t));
  }
  void cuts(Partition &part, int id, int slot, Value end, int depth) {
    const auto &s = program.source_programs[id];
    if (s.kind == Kind::PoolKOfN) {
      for (int i = 0; i < s.member_programs.size; ++i)
        cuts(part, member(s, i), slot, end, depth);
    } else if (s.kind == Kind::FixedTime) {
      if (s.fixed_time_id != slot) part.cut(at(s.fixed_time_id));
    } else if (s.kind == Kind::OnsetConvolution && slot >= 0 &&
               program.source_programs[s.onset_source_program_id].fixed_time_id == slot) {
      clock(part, s, tape.sub(end, delay(s)), true);
    } else if (s.leaf_index >= 0) {
      clock(part, s, support(id, depth));
    }
  }

  [[gnu::always_inline]] Factor factor(const Source &s, Op channel) const {
    const auto kind = leaf::DistKind(s.leaf_dist_kind);
    const int offset = offsets[s.leaf_index];
    return {offset, leaf::dist_param_count(kind), kind, channel, delay(s), failure(s.leaf_index),
            matrix.base + row + offset + 2 * matrix.nrow, 0, {}, {}};
  }

  [[gnu::always_inline]] Partial channel(const Factor &f, double x) const {
    const bool pdf = f.channel == Op::SourcePdf;
    const bool survival = f.channel == Op::SourceSurvival;
    if (!(x > 0) || (f.q.id < 0 && f.q.x == 1)) return {double(survival), 0, {}};
    if (std::isinf(x)) return {pdf ? 0 : survival ? f.q.x : 1 - f.q.x, 0, {}, pdf ? 0. : survival ? 1. : -1.};
    auto p = f.exgauss ? f.exgauss->evaluate(x, f.base[matrix.nrow], f.base[2 * matrix.nrow], pdf)
                       : partials(f.kind, x, f.base, matrix.nrow, pdf, survival);
    if (f.exgauss && !survival && !pdf) p = complement(p);
    if (pdf && (!(p.value >= 0) || !std::isfinite(p.value))) return {};
    p.dq = double(survival) - p.value;
    p.value = (1 - f.q.x) * p.value + (survival ? f.q.x : 0);
    if (!pdf) p.value = clamp_probability(p.value);
    return p;
  }

  [[gnu::always_inline]] double propagate(const Factor &f, const Partial &p, double weight = 1) {
    const double scale = weight * (1 - f.q.x);
    for (int j = 0; j < f.parameters; ++j)
      tape.edge(f.index + (j + 2) * leaves, scale * p.p[j]);
    tape.edge(f.q.id, weight * p.dq);
    return scale * p.elapsed;
  }

  [[gnu::always_inline]] Value primitive(const Source &s, Value x, Op op) {
    const auto f = factor(s, op);
    auto p = channel(f, x.x);
    tape.edge(x.id, propagate(f, p));
    return tape.finish(p.value);
  }

  // Prefix and suffix products keep derivatives at zero factors.
  bool multiply(std::vector<Factor> &factors, Value origin, double offset, double &value) {
    value = 1;
    for (auto &f : factors) {
      f.prefix = value;
      f.p = channel(f, (origin.x - f.start.x) + offset);
      if (f.p.value == 0 && f.q.id < 0 && f.p.elapsed == 0 &&
          std::all_of(f.p.p, f.p.p + f.parameters, [](double d) { return d == 0; })) return false;
      value *= f.p.value;
    }
    return true;
  }

  // Accumulate the weighted derivatives of a product over a whole panel.
  // Only the panel's inputs need edges on the reverse tape.
  struct Product {
    Evaluator &eval;
    std::vector<Factor> &factors;
    double da, db, dw;

    void reset() {
      da = db = dw = 0;
      for (auto &f : factors) f.sum = {};
    }

    double point(Value origin, double offset, double weight, bool left, double width_scale) {
      double value;
      if (!eval.multiply(factors, origin, offset, value)) return 0;
      double suffix = weight, dt = 0, shift = 0;
      for (auto i = factors.rbegin(); i != factors.rend(); ++i) {
        const double w = i->prefix * suffix;
        for (int j = 0; j < i->parameters; ++j) i->sum.p[j] += w * i->p.p[j];
        i->sum.dq += w * i->p.dq;
        const double d = w * i->p.elapsed;
        // A change in the shared origin cancels from elapsed time.
        if (i->start.id != origin.id) {
          i->sum.elapsed += d;
          shift += d * (1 - i->q.x);
        }
        dt += d * (1 - i->q.x);
        suffix *= i->p.value;
      }
      (left ? da : db) += shift;
      dw += dt * width_scale;
      return value;
    }

    Value finish(double sum, Value a, Value b, Value width) {
      for (auto &f : factors)
        eval.tape.edge(f.start.id, -eval.propagate(f, f.sum));
      eval.tape.edge(a.id, da);
      eval.tape.edge(b.id, db);
      eval.tape.edge(width.id, dw);
      return eval.tape.finish(sum);
    }
  };

  // Recurse on elapsed times for a chain of clocks. This keeps tiny spans
  // and their derivatives intact even if start + span rounds to start.
  Value elapsed(const Source &s, Value span, Op channel, int depth) {
    if (s.kind == Kind::LeafAbsolute || !(span.x > 0)) return primitive(s, span, channel);
    const int parent = s.onset_source_program_id;
    const auto &previous = program.source_programs[parent];
    if (previous.kind == Kind::FixedTime) return primitive(s, span, channel);
    const bool pdf = channel == Op::SourcePdf;
    Value out;
    if (std::isinf(span.x)) {
      if (pdf) return 0;
      out = tape.mul(source(parent, {INFINITY}, Op::SourceCdf, depth + 1),
                     tape.complement(failure(s.leaf_index)));
    } else {
      auto &part = work.frame(depth).partition;
      const bool pooled = previous.kind == Kind::PoolKOfN;
      const Value start = pooled ? support(parent, depth) : Value(0);
      const auto end = tape.add(start, span);
      const auto op = pdf ? channel : Op::SourceCdf;
      const auto first = [&](Time t, Op kind) {
        return pooled ? source(parent, t, kind, depth + 1) :
            elapsed(previous, tape.add(t.origin, t.offset), kind, depth + 1);
      };
      auto singular = [&](const Source &stage) {
        return stage.leaf_index >= 0 && leaf::DistKind(stage.leaf_dist_kind) == leaf::DistKind::Gamma &&
               param(stage.leaf_index, 2).x < 1;
      };
      // At a singular endpoint subtract the opposite clock's constant
      // value and integrate it exactly by CDF. The remaining product tends
      // to zero even for a shape close to zero or a tied pool onset.
      const bool left = pooled || singular(previous), right = pdf && singular(s);
      const auto mid = tape.add(start, tape.mul(span, 0.5));
      const auto lower = left ? primitive(s, span, op) : Value(0);
      const auto upper = right ? first({end}, Op::SourcePdf) : Value(0);
      part.reset(start, end);
      if (left || right) part.cut(mid);
      if (pooled) cuts(part, parent, -1, end, depth + 1);
      else clock(part, previous, 0, false, left);
      clock(part, s, end, true, right);
      out = part.integrate(tape, [&](Time t) {
        auto a = first(t, Op::SourcePdf);
        auto remaining = tape.sub(tape.sub(end, t.origin), t.offset);
        auto b = primitive(s, remaining, op);
        if (left && t.value() < mid.x) {
          b = tape.sub(b, lower);
          const double dt = (t.origin.x - start.x) + t.offset.x;
          if (dt < std::sqrt(std::numeric_limits<double>::epsilon()) * span.x) {
            const auto f = factor(s, op);
            b.x = -dt * (1 - f.q.x) * this->channel(f, span.x).elapsed;
          }
        }
        if (right && t.value() >= mid.x) a = tape.sub(a, upper);
        return tape.mul(a, b);
      });
      if (left) out = tape.add(out, tape.mul(lower, first({mid}, Op::SourceCdf)));
      if (right) out = tape.add(out, tape.mul(upper, primitive(s, tape.mul(span, 0.5), Op::SourceCdf)));
    }
    return channel == Op::SourceSurvival ? tape.complement(out) : out;
  }

  Value source(int id, Time time, Op channel, int depth) {
    const auto &s = program.source_programs[id];
    const bool pdf = channel == Op::SourcePdf;
    const bool survival = channel == Op::SourceSurvival;
    switch (s.kind) {
    case Kind::ConstantZero: return survival ? 1 : 0;
    case Kind::FixedTime: {
      const double t = times[s.fixed_time_id].value();
      const bool complete = std::isfinite(t) && (s.cdf_strict ? time.value() > t : time.value() >= t);
      return pdf ? 0 : survival != complete;
    }
    case Kind::LeafAbsolute: {
      auto out = primitive(s, time.since(tape, delay(s)), channel);
      return (pdf || survival) && out.x < matrix.factor_floor ? Value(matrix.factor_floor) : out;
    }
    case Kind::OnsetConvolution: {
      const auto start = support(id, depth);
      if (!std::isfinite(start.x)) return survival ? 1 : 0;
      return elapsed(s, time.since(tape, start), channel, depth);
    }
    case Kind::PoolKOfN: {
      auto &frame = work.frame(depth);
      auto &m = frame.mass, &d = frame.density;
      m.assign(s.pool_k, {});
      m[0] = 1;
      if (pdf) d.assign(s.pool_k, {});
      for (int i = 0; i < s.member_programs.size; ++i) {
        const int child = member(s, i);
        const auto surv = source(child, time, Op::SourceSurvival, depth + 1);
        const auto cdf = tape.complement(surv);
        const auto density = pdf ? source(child, time, Op::SourcePdf, depth + 1) : Value(0);
        for (int k = std::min(i + 1, s.pool_k - 1); k >= 0; --k) {
          if (pdf) {
            d[k] = tape.add(tape.mul(surv, d[k]), tape.mul(density, m[k]));
            if (k) d[k] = tape.add(d[k], tape.mul(cdf, d[k - 1]));
          }
          m[k] = tape.mul(surv, m[k]);
          if (k) m[k] = tape.add(m[k], tape.mul(cdf, m[k - 1]));
        }
      }
      if (pdf) return d.back();
      Value sum;
      for (auto v : m) sum = tape.add(sum, v);
      return probability(survival ? sum : tape.complement(sum));
    }
    }
    return 0;
  }

  void split(Partition &part, int root, int slot, int depth) {
    const auto schedule = program.roots[root].schedule;
    for (int i = 0; i < schedule.size; ++i) {
      const auto &n = program.nodes[program.root_schedule_nodes[schedule.offset + i]];
      if (n.source_program_id < 0) continue;
      if (n.time_id == slot || n.aux_id == slot || n.source_view_id)
        cuts(part, n.source_program_id, slot, n.time_id == slot ? Value(0) : at(n.time_id), depth + 1);
    }
  }

  Value integral(const CompiledMathNode &node, int depth) {
    const auto &kernel = program.integral_kernels[node.integral_kernel_slot];
    const auto reduction = integral_reduction(plan, kernel, started);
    if (reduction == IntegralReduction::Zero) return 0;
    if (reduction == IntegralReduction::Cdf) {
      const auto cdf = [&](int slot, Op op) {
        return source(kernel.density_measure, times[slot], op, depth);
      };
      if (node.aux_id < 0) return cdf(node.time_id, Op::SourceCdf);
      auto lo = cdf(node.aux_id, Op::SourceSurvival);
      const auto mass = lo.x < 0.5 ? tape.sub(lo, cdf(node.time_id, Op::SourceSurvival)) :
          tape.sub(cdf(node.time_id, Op::SourceCdf), tape.complement(lo));
      return mass.x > 0 ? mass : Value(0);
    }
    const double upper = times[node.time_id].value();
    if (depth == 1 && kernel.translation_invariant && kernel.cumulative_times.empty() &&
        (std::isinf(upper) || plan.trigger_state_table.states.size() > 1) &&
        (node.aux_id < 0 || node.aux_id == int(CompiledMathTimeSlot::Zero))) {
      auto &key = work.key;
      key.clear();
      key.push_back(node.integral_kernel_slot);
      key.push_back(node.aux_id);
      key.push_back(upper);
      key.push_back(double(node.kind));
      const auto &density = program.source_programs[kernel.density_measure];
      const double anchor = node.aux_id < 0 && std::isinf(upper) ? delay(density).x : 0;
      for (int i : kernel.cumulative_leaves) {
        const Value q = failure(i);
        key.push_back(q.x);
        key.push_back(q.id);
        key.push_back(delay(program.source_programs[program.time_sources[i]]).x - anchor);
        const int n = leaf::dist_param_count(leaf::DistKind(plan.leaf_descriptors[i].dist_kind));
        for (int j = 0; j < n; ++j) key.push_back(param(i, j + 2).x);
      }
      auto found = work.integrals.try_emplace(key);
      auto &result = found.first->second;
      if (found.second) {
        const int mark = tape.nodes.size();
        auto v = tape.collapse(integrate(node, kernel, depth), mark);
        result.value = v.x;
        result.partials.assign(tape.edges.begin() + tape.nodes[mark - 1].end, tape.edges.end());
        return v;
      }
      tape.edges.insert(tape.edges.end(), result.partials.begin(), result.partials.end());
      return tape.finish(result.value);
    }
    return integrate(node, kernel, depth);
  }

  Value integrate(const CompiledMathNode &node, const CompiledMathIntegralKernel &kernel, int depth) {
    Value lo = node.aux_id < 0 ? Value(-INFINITY) : at(node.aux_id);
    const Value hi = at(node.time_id);
    for (int id : kernel.support_programs) {
      const auto start = support(id, depth);
      if (start.x >= lo.x) lo = start;
    }
    if (!std::isfinite(lo.x)) {
      if (lo.x > 0) return 0;
      lo = 0;
    }
    if (!(hi.x > lo.x)) return 0;
    auto &part = work.frame(depth).partition;
    part.reset(lo, hi);
    const int slot = kernel.bind_time_id;
    for (int id : kernel.cumulative_times) part.cut(at(id));
    split(part, kernel.root_id, slot, depth);
    if (kernel.translation_invariant && matrix.factor_floor == 0) {
      auto &factors = work.frame(depth).factors;
      factors.clear();
      factors.push_back(factor(program.source_programs[kernel.density_measure], Op::SourcePdf));
      for (int i = 0; i < kernel.density_factors.size; ++i) {
        const auto &op = program.source_product_ops[kernel.density_factors.offset + i];
        const auto &s = program.source_programs[op.source_product_program_id];
        if (op.value_channel_mask & kLeafChannelCdf) factors.push_back(factor(s, Op::SourceCdf));
        if (op.value_channel_mask & kLeafChannelSurvival) factors.push_back(factor(s, Op::SourceSurvival));
      }
      for (auto &f : factors) {
        if (f.kind == leaf::DistKind::Exgauss)
          f.exgauss.emplace(f.base[0], f.base[matrix.nrow], f.base[2 * matrix.nrow]);
      }
      auto v = part.integrate(tape, Product{*this, factors});
      return node.kind == Op::ProbabilityIntegral ? probability(v) : v;
    }
    const auto saved = times[slot];
    auto value = part.integrate(tape, [&](Time t) {
      times[slot] = t;
      return root(kernel.root_id, depth + 1);
    });
    times[slot] = saved;
    return node.kind == Op::ProbabilityIntegral ? probability(value) : value;
  }

  // Record one operation per product inside sums and mixtures.
  Value product(CompiledMathSourceProductOps ops, Time time, int depth) {
    auto &factors = work.frame(depth).factors;
    factors.clear();
    for (int i = 0; i < ops.size; ++i) {
      const auto &a = program.source_product_ops[ops.offset + i];
      const auto &s = program.source_programs[a.source_product_program_id];
      const auto op = a.value_channel_mask == kLeafChannelPdf ? Op::SourcePdf :
          a.value_channel_mask == kLeafChannelSurvival ? Op::SourceSurvival : Op::SourceCdf;
      factors.push_back(factor(s, op));
    }
    double value;
    if (!multiply(factors, time.origin, time.offset.x, value)) return 0;
    double suffix = 1, dt = 0, shift = 0;
    for (auto f = factors.rbegin(); f != factors.rend(); ++f) {
      const double d = propagate(*f, f->p, f->prefix * suffix);
      // Cancel a moving onset before multiplying by singular densities.
      if (f->start.id != time.origin.id) {
        tape.edge(f->start.id, -d);
        shift += d;
      }
      dt += d;
      suffix *= f->p.value;
    }
    tape.edge(time.origin.id, shift);
    tape.edge(time.offset.id, dt);
    return tape.finish(value);
  }

  Value root(int id, int depth = 0) {
    const auto &r = program.roots[id];
    const auto &exec = r.execution;
    if (exec.kind == CompiledMathExecutionKind::SourceProduct &&
        exec.source_product_ops.observed_leaves && matrix.factor_floor == 0)
      return product(exec.source_product_ops, times[0], depth);
    auto &values = work.frame(depth).values;
    values.resize(program.nodes.size());
    for (int j = 0; j < r.schedule.size; ++j) {
      const int k = program.root_schedule_nodes[r.schedule.offset + j];
      const auto &n = program.nodes[k];
      auto &v = values[k];
      auto child = [&](int i) { return values[program.child_nodes[n.children.offset + i]]; };
      switch (n.kind) {
      case Op::Constant: v = n.constant; break;
      case Op::SourcePdf:
      case Op::SourceSurvival:
      case Op::SourceCdf: {
        const auto t = times[n.time_id];
        const auto capped = n.aux_id >= 0 && times[n.aux_id].value() < t.value();
        v = source(n.source_program_id, capped ? times[n.aux_id] : t, n.kind, depth + 1);
        break;
      }
      case Op::TimeGate:
      case Op::StrictTimeGate: {
        const double a = times[n.time_id].value(), b = times[n.aux_id].value();
        v = (n.kind == Op::TimeGate ? a >= b : a > b) ? child(0) : Value(0);
        break;
      }
      case Op::Integral:
      case Op::ProbabilityIntegral: v = integral(n, depth + 1); break;
      case Op::Product:
      case Op::Sum:
      case Op::CleanSignedSum:
        v = n.kind == Op::Product ? 1 : 0;
        for (int i = 0; i < n.children.size; ++i)
          v = n.kind == Op::Product ? tape.mul(v, child(i)) : tape.add(v, child(i));
        break;
      case Op::ClampProbability: v = probability(child(0)); break;
      case Op::Complement: v = probability(tape.complement(child(0))); break;
      case Op::Negate: v = tape.sub(0, child(0)); break;
      }
    }
    return values[r.node_id];
  }
};

} // namespace accumulatr::eval::detail::gradient

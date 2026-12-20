#pragma once

#include <algorithm>
#include <cmath>
#include <vector>
#include "exact_adaptive.hpp"

namespace accumulatr::eval::detail::gradient {

struct Value {
  double x;
  int id;
  Value(double x = 0, int id = -1) : x(x), id(id) {}
  Value shift(double offset) const { return {x + offset, id}; }
};

// Inputs are the cells of one trial's parameter matrix. Each operation stores
// only its nonconstant inputs and local partials. A panel is reduced to one
// operation before evaluating the next panel, including for nested integrals.
struct Tape {
  struct Edge { int input; double partial; };
  struct Node { int end; double adjoint; };
  std::vector<Edge> edges;
  std::vector<Node> nodes;
  std::vector<int> touched;

  void reset(int inputs) {
    edges.clear();
    nodes.assign(inputs, {});
  }
  [[gnu::always_inline]] void edge(int id, double d) {
    if (id >= 0 && d != 0) edges.push_back({id, d});
  }
  [[gnu::always_inline]] Value finish(double x) {
    if (nodes.back().end == int(edges.size())) return x;
    const int id = nodes.size();
    nodes.push_back({int(edges.size()), 0});
    return {x, id};
  }
  Value linear(Value a, double da, Value b, double db) {
    edge(a.id, da);
    edge(b.id, db);
    return finish(da * a.x + db * b.x);
  }
  [[gnu::always_inline]] Value add(Value a, Value b) {
    if (a.id < 0) return b.shift(a.x);
    if (b.id < 0) return a.shift(b.x);
    return linear(a, 1, b, 1);
  }
  [[gnu::always_inline]] Value sub(Value a, Value b) {
    if (a.id == b.id) return a.x - b.x;
    if (b.id < 0) return a.shift(-b.x);
    return linear(a, 1, b, -1);
  }
  [[gnu::always_inline]] Value mul(Value a, Value b) {
    if (a.id < 0 && a.x == 1) return b;
    if (b.id < 0 && b.x == 1) return a;
    edge(a.id, b.x);
    edge(b.id, a.x);
    return finish(a.x * b.x);
  }
  Value complement(Value a) { return sub(1, a); }

  void reverse(Value output, int mark) {
    if (output.id < 0) return;
    if (output.id < mark) touched.push_back(output.id);
    nodes[output.id].adjoint = 1;
    for (int i = output.id; i >= mark; --i) {
      const auto &n = nodes[i];
      if (!n.adjoint) continue;
      for (int j = nodes[i - 1].end; j < n.end; ++j) {
        const auto &e = edges[j];
        auto &d = nodes[e.input].adjoint;
        if (e.input < mark && d == 0) touched.push_back(e.input);
        d += n.adjoint * e.partial;
      }
    }
  }
  void rewind(int mark) {
    nodes.resize(mark);
    edges.resize(nodes.back().end);
  }
  Value collapse(Value value, int mark) {
    if (value.id < mark) {
      rewind(mark);
      return value;
    }
    reverse(value, mark);
    rewind(mark);
    for (int id : touched) {
      edge(id, nodes[id].adjoint);
      nodes[id].adjoint = 0;
    }
    touched.clear();
    return finish(value.x);
  }
};

// Keep the distance to the nearer endpoint separate. A short elapsed time
// can disappear completely if added to a large onset before subtraction.
struct Time {
  Value origin, offset;
  double value() const { return origin.x + offset.x; }
  Value since(Tape &t, Value start) const {
    return t.add(t.sub(origin, start), offset);
  }
};

struct Knot {
  Value position;
  double left = 1, right = 1;
};

struct Partition {
  std::vector<Knot> knots;
  Value lo, hi;
  void reset(Value a, Value b) {
    lo = a;
    hi = b;
    knots.clear();
    knots.push_back({a});
    knots.push_back({b});
  }
  void cut(Value x, double left = 1, double right = 1) {
    if (x.x >= lo.x && x.x <= hi.x && std::isfinite(x.x))
      knots.push_back({x, left, right});
  }

  template<class Function>
  Value panel(Tape &tape, Knot a, Knot b, Function &f, int depth = 0, double lower = 0, double upper = 1) {
    using Rule = boost::math::quadrature::gauss_kronrod<double, 21>;
    const auto &x = Rule::abscissa(), &w = Rule::weights();
    const auto &g = boost::math::quadrature::gauss<double, 10>::weights();
    const bool infinite = std::isinf(b.position.x);
    const int mark = tape.nodes.size();
    const Value width = infinite ? Value(1) : tape.sub(b.position, a.position);
    if (a.right != 1 && b.left != 1) {
      const Knot mid{tape.linear(a.position, 0.5, b.position, 0.5)};
      const auto first = panel(tape, a, mid, f, depth);
      return tape.collapse(tape.add(first, panel(tape, mid, b, f, depth)), mark);
    }
    const double span = upper - lower;
    auto point = [&](double u) {
      double left = lower + span * u, right = (1 - upper) + span * (1 - u), jac = 1;
      if (a.right != 1 || b.left != 1) {
        const bool forward = a.right != 1;
        const double p = forward ? a.right : b.left;
        double &z = forward ? left : right;
        const double scale = std::pow(z, p - 1);
        if (scale < 1e-90 && p > 6) {
          // With an endpoint shape h and p = 3/h, the transformed
          // integrand tends to c*p*z^2. Its shape derivative also has a
          // log term. Extrapolate both from two representable distances.
          const auto limit = [&](double distance) {
            const auto delta = tape.mul(width, forward ? distance : -distance);
            return tape.mul(f({forward ? a.position : b.position, delta}),
                            std::pow(distance, 1 - 3 / p));
          };
          const double alpha = (p * std::log(z) - std::log(1e-80)) / std::log(1e-20);
          const auto v = tape.linear(limit(1e-80), 1 - alpha, limit(1e-100), alpha);
          return tape.mul(v, p * z * z);
        }
        z *= scale;
        (forward ? right : left) = 1 - z;
        jac = p * scale;
      }
      Time time;
      if (infinite) {
        time = {a.position, left / right};
        jac /= right * right;
      } else {
        const bool lower = left <= right;
        time = {lower ? a.position : b.position, tape.mul(width, lower ? left : -right)};
      }
      return tape.mul(f(time), jac);
    };
    Value sum = tape.mul(point(0.5), w[0]);
    double gauss = 0;
    for (int i = 1; i <= 10; ++i) {
      auto pair = tape.add(point(0.5 - 0.5 * x[i]), point(0.5 + 0.5 * x[i]));
      sum = tape.add(sum, tape.mul(pair, w[i]));
      if (i % 2) gauss += pair.x * g[i / 2];
    }
    const double error = 0.5 * span * width.x * std::abs(sum.x - gauss);
    const double tolerance = a.right > 1 || b.left > 1 ? 1e-80 : 1e-13;
    if (depth < 14 && !adaptive_integral_converged(0.5 * span * width.x * sum.x, error, tolerance, 1e-8)) {
      tape.rewind(mark);
      const double mid = (lower + upper) * 0.5;
      const auto first = panel(tape, a, b, f, depth + 1, lower, mid);
      sum = tape.add(first, panel(tape, a, b, f, depth + 1, mid, upper));
    } else {
      sum = tape.mul(width, tape.mul(sum, 0.5 * span));
    }
    return tape.collapse(sum, mark);
  }

  template<class Function>
  Value integrate(Tape &tape, Function f) {
    std::sort(knots.begin(), knots.end(), [](const Knot &a, const Knot &b) {
      return a.position.x < b.position.x;
    });
    int n = 0;
    for (const auto &k : knots) {
      if (!n || knots[n - 1].position.x != k.position.x) knots[n++] = k;
      else {
        auto &tie = knots[n - 1];
        // At a tied onset, move the nodes with the most singular clock.
        // Otherwise its time and delay derivatives can diverge separately.
        if (tie.position.id < 0 || k.left > tie.left || k.right > tie.right)
          tie.position = k.position;
        tie.left = std::max(tie.left, k.left);
        tie.right = std::max(tie.right, k.right);
      }
    }
    Value sum;
    for (int i = 1; i < n; ++i)
      sum = tape.add(sum, panel(tape, knots[i - 1], knots[i], f));
    return sum;
  }
};

} // namespace accumulatr::eval::detail::gradient

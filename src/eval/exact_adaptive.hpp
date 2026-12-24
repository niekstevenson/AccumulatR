#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <type_traits>
#include <vector>
#include <boost/math/quadrature/gauss_kronrod.hpp>

namespace accumulatr::eval {
namespace detail {

inline constexpr std::size_t kAdaptiveNodeBatchSize = 512U;
inline constexpr double kAdaptiveAbsoluteTolerance = 1e-12;
inline constexpr double kAdaptiveRelativeTolerance = 3e-4;
inline constexpr std::size_t kAdaptiveMaximumEvaluations = 6000U;

// The two coordinates u = x/(1+x) and -v = -1/(1+x) differ by one.
// Use -v in the tail so an interior node cannot round to the pole at u=1.
inline double integration_coordinate(double t, double origin, bool tail) {
  if (!std::isfinite(origin)) return t;
  const double x = t - origin;
  if (x <= 0.0) return tail ? -1.0 : 0.0;
  if (tail) return -1.0 / (1.0 + x);
  return std::isinf(x) ? 1.0 : x / (1.0 + x);
}

// Nodes at or below this distance from the pole map to infinite time.
inline constexpr double kReciprocalLimit = 1.0 / std::numeric_limits<double>::max();

inline double integration_denominator(double u) {
  return std::signbit(u) ? -u : 1.0 - u;
}

inline double transformed_density(double value, double u) {
  const double d = integration_denominator(u);
  if (d <= kReciprocalLimit) return 0.0;
  const double inverse = 1.0 / d;
  return (value * inverse) * inverse;
}

inline double elapsed_time(double u) {
  const double d = integration_denominator(u);
  if (d <= kReciprocalLimit) return std::numeric_limits<double>::infinity();
  return (std::signbit(u) ? 1.0 + u : u) / d;
}

// Beyond this ratio the first nodes of a 21-point embedded pair can
// miss the whole transition at the smaller endpoint.
inline constexpr double kWidePanelRatio = 128.0;
inline bool wide_panel(double lo, double hi) {
  return (lo > 0 && hi > kWidePanelRatio * lo) ||
         (hi < 0 && lo < kWidePanelRatio * hi);
}

struct IntegrationKnot {
  double time;
  double power;
  IntegrationKnot(double t, double p = 1.0) : time(t), power(p) {}
  bool operator<(const IntegrationKnot &other) const {
    return time < other.time;
  }
};

struct DensityWindow {
  double lower = 0.0, upper = std::numeric_limits<double>::infinity();
  double shoulder = std::numeric_limits<double>::quiet_NaN();
  // A power below one indicates density growth of order (t - lower)^(power - 1).
  double power = 1.0;

  void shift(double delta) {
    lower += delta;
    upper += delta;
    shoulder += delta;
  }

  void convolve(const DensityWindow &delay) {
    lower += delay.lower;
    upper += delay.upper;
    shoulder = std::numeric_limits<double>::quiet_NaN();
    power = std::min(1.0, power + delay.power);
  }

  void add_knots(double lo, double hi, std::vector<IntegrationKnot> &knots,
                 double origin = -std::numeric_limits<double>::infinity()) const {
    const double left = integration_coordinate(lower, origin, lo < 0.0);
    const double right = integration_coordinate(upper, origin, lo < 0.0);
    // Always split at a singular support boundary, even for a broad density.
    if (power < 1 && lower >= origin && left >= lo && left < hi) knots.emplace_back(left, power);
    const bool remote = lo < 0 && wide_panel(lo, right);
    if (!remote && right - left >= hi - lo && !std::isfinite(shoulder)) return;
    if (power == 1 && left > lo && left < hi) knots.push_back(left);
    if (right > lo && right < hi) knots.push_back(right);
    const double turn = integration_coordinate(shoulder, origin, lo < 0.0);
    if (turn > lo && turn < hi) knots.push_back(turn);
  }
};

struct AdaptiveLanePanel {
  std::size_t lane{0U};
  double lower{0.0};
  double upper{0.0};
  double value{0.0};
  double error{0.0};
  double power{1.0};
  int log_sign{0};
};

struct AdaptiveLaneState {
  std::vector<AdaptiveLanePanel> heap;
  double value{0.0};
  double error{0.0};
  std::size_t evaluations{0U};
};

struct AdaptiveLaneWorkspace {
  std::vector<AdaptiveLaneState> lanes;
  std::vector<std::size_t> active;
  std::vector<std::size_t> next_active;
  std::vector<AdaptiveLanePanel> parents;
  std::vector<AdaptiveLanePanel> panels;
  std::vector<IntegrationKnot> knots;
  std::vector<double> mapped_times;
  std::vector<std::size_t> mapped_lanes;
  std::vector<double> values;
};

inline bool adaptive_panel_less(
    const AdaptiveLanePanel &lhs,
    const AdaptiveLanePanel &rhs) noexcept {
  return lhs.error < rhs.error;
}

inline void adaptive_heap_push(
    AdaptiveLaneState *state,
    const AdaptiveLanePanel &panel) {
  state->heap.push_back(panel);
  std::push_heap(
      state->heap.begin(), state->heap.end(), adaptive_panel_less);
}

inline AdaptiveLanePanel adaptive_heap_pop(AdaptiveLaneState *state) {
  std::pop_heap(
      state->heap.begin(), state->heap.end(), adaptive_panel_less);
  const auto panel = state->heap.back();
  state->heap.pop_back();
  return panel;
}

inline bool adaptive_integral_converged(
    const double value,
    const double error,
    const double absolute_tolerance,
    const double relative_tolerance) noexcept {
  return error <= std::max(relative_tolerance * std::fabs(value), absolute_tolerance);
}

template <std::size_t Order, bool Infinite>
inline void adaptive_map_panel(
    const AdaptiveLanePanel &panel,
    const std::size_t panel_index,
    AdaptiveLaneWorkspace *workspace) noexcept {
  constexpr auto half = (Order - 1U) / 2U;
  const auto &nodes = boost::math::quadrature::gauss_kronrod<double, Order>::abscissa();
  const double center = 0.5 * (panel.lower + panel.upper);
  const double delta = 0.5 * (panel.upper - panel.lower);
  const auto offset = panel_index * Order;
  for (std::size_t node = 0U; node < half; ++node) {
    const double distance = delta * nodes[half - node];
    workspace->mapped_times[offset + 2U * node] = center - distance;
    workspace->mapped_times[offset + 2U * node + 1U] = center + distance;
    workspace->mapped_lanes[offset + 2U * node] = panel.lane;
    workspace->mapped_lanes[offset + 2U * node + 1U] = panel.lane;
  }
  workspace->mapped_times[offset + Order - 1U] = center;
  workspace->mapped_lanes[offset + Order - 1U] = panel.lane;
  if constexpr (Infinite) {
    if (!panel.log_sign) return;
    auto *times = workspace->mapped_times.data() + offset;
    for (std::size_t i = 0; i < Order; ++i)
      times[i] = panel.log_sign * std::exp(panel.log_sign * times[i]);
  }
}

template <std::size_t Order>
inline void adaptive_finish_panel(AdaptiveLanePanel *panel, const double *values) noexcept {
  constexpr auto half = (Order - 1U) / 2U;
  const auto &kronrod_weights = boost::math::quadrature::gauss_kronrod<double, Order>::weights();
  const auto &gauss_weights = boost::math::quadrature::gauss<double, half>::weights();
  double kronrod = values[Order - 1U] * kronrod_weights[0];
  double gauss = half % 2U ? values[Order - 1U] * gauss_weights[0] : 0.0;
  for (std::size_t node = 0U; node < half; ++node) {
    const double pair = values[2U * node] + values[2U * node + 1U];
    kronrod += pair * kronrod_weights[half - node];
    if ((node & 1U) != 0U) gauss += pair * gauss_weights[(half - node) / 2U];
  }
  if (panel->power < 1.0) {
    // Fit c + d*x^(power-1) at each rule's first two nodes and integrate
    // the power exactly. Smooth terms retain their constant weight.
    const auto &nodes = boost::math::quadrature::gauss_kronrod<double, Order>::abscissa();
    const double exponent = panel->power - 1.0;
    double k = 0.0, g = 0.0;
    for (std::size_t j = 1; j <= half; ++j) {
      const double pair = std::expm1(exponent * std::log1p(-nodes[j])) +
                          std::expm1(exponent * std::log1p(nodes[j]));
      k += pair * kronrod_weights[j];
      if ((half - j) % 2 == 1) g += pair * gauss_weights[j / 2];
    }
    const double exact = 2 * (std::expm1(exponent * std::log(2.0)) - exponent) / panel->power;
    const auto adjust = [&](std::size_t start, std::size_t step, double sum) {
      const double x = 1 - nodes[half - start], y = 1 - nodes[half - start - step];
      const double delta = std::pow(y, exponent) * std::expm1(exponent * std::log(x / y));
      return (exact - sum) * (values[2 * start] - values[2 * (start + step)]) / delta;
    };
    kronrod += adjust(0, 1, k);
    gauss += adjust(1, 2, g);
  }
  const double scale = std::fabs(0.5 * (panel->upper - panel->lower));
  kronrod *= scale;
  panel->value = kronrod;
  panel->error = std::fabs(kronrod - gauss * scale);
}

template <std::size_t Order, bool Infinite, typename Evaluate, typename Refine>
inline void adaptive_evaluate_panels(
    Evaluate &evaluate, Refine &refine,
    AdaptiveLaneWorkspace *workspace) {
  const auto node_count =
      workspace->panels.size() * Order;
  workspace->mapped_times.resize(node_count);
  workspace->mapped_lanes.resize(node_count);
  workspace->values.resize(node_count);
  for (std::size_t panel = 0U;
       panel < workspace->panels.size();
       ++panel) {
    adaptive_map_panel<Order, Infinite>(
        workspace->panels[panel], panel, workspace);
  }
  for (std::size_t begin = 0U;
       begin < node_count;
       begin += kAdaptiveNodeBatchSize) {
    const auto count =
        std::min(kAdaptiveNodeBatchSize, node_count - begin);
    evaluate(
        workspace->mapped_times.data() + begin,
        workspace->mapped_lanes.data() + begin,
        count,
        workspace->values.data() + begin);
  }
  for (std::size_t panel = 0U;
       panel < workspace->panels.size();
       ++panel) {
    auto *values = workspace->values.data() + panel * Order;
    if constexpr (Infinite) {
      if (workspace->panels[panel].log_sign) {
        const auto *times = workspace->mapped_times.data() + panel * Order;
        for (std::size_t i = 0; i < Order; ++i) values[i] *= std::fabs(times[i]);
      }
    }
    adaptive_finish_panel<Order>(&workspace->panels[panel], values);
  }
  refine(workspace, std::integral_constant<std::size_t, Order>{});
}

struct AdaptiveNoRefinement {
  template <typename... Args>
  void operator()(AdaptiveLaneWorkspace *, Args...) const noexcept {}
};

// Split only the initial panels. Keep both tails and let the embedded rule
// control subsequent refinement on each side of a concentrated density.
template <typename Knots>
inline void split_adaptive_panels(AdaptiveLaneWorkspace *work, Knots knots) {
  auto &points = work->knots;
  const auto count = work->panels.size();
  for (std::size_t i = 0; i < count; ++i) {
    const auto panel = work->panels[i];
    points.clear();
    knots(panel, points);
    if (points.empty()) continue;
    std::sort(points.begin(), points.end());
    double lo = panel.lower;
    double power = 1.0;
    for (const auto &point : points) {
      if (point.time < lo || point.time >= panel.upper) continue;
      if (point.time > lo) {
        work->panels.push_back({panel.lane, lo, point.time, 0, 0, power});
        lo = point.time;
        power = 1.0;
      }
      power = std::min(power, point.power);
    }
    work->panels[i].lower = lo;
    work->panels[i].power = power;
  }
}

// Without a CDF to check the mass, sample widely separated scales in
// log coordinates. The sign preserves time order on either chart.
inline void resolve_wide_panels(AdaptiveLaneWorkspace *work) {
  for (auto &panel : work->panels) {
    if (!wide_panel(panel.lower, panel.upper)) continue;
    const int sign = panel.lower > 0 ? 1 : -1;
    panel.log_sign = sign;
    panel.lower = sign * std::log(std::fabs(panel.lower));
    panel.upper = sign * std::log(std::fabs(panel.upper));
  }
}

// Finite latent times often share short intervals. Wider response intervals,
// infinite tails and convolutions select a higher order at their call sites.
template <std::size_t Order = 15U, bool Infinite = false,
          typename Evaluate, typename Refine = AdaptiveNoRefinement,
          typename Seed = AdaptiveNoRefinement>
inline void adaptive_integrate_lane_batch(
    const std::size_t lane_count,
    const double *lower,
    const double *upper,
    Evaluate &&evaluate,
    AdaptiveLaneWorkspace *workspace,
    std::vector<double> *out,
    const double absolute_tolerance = kAdaptiveAbsoluteTolerance,
    const double relative_tolerance = kAdaptiveRelativeTolerance,
    const double *absolute_scales = nullptr,
    const double *absolute_divisors = nullptr,
    Refine refine = {}, Seed seed = {}, const std::uint8_t *compact_lanes = nullptr) {
  const auto converged = [&](std::size_t lane) {
    const auto &state = workspace->lanes[lane];
    const double absolute = absolute_scales == nullptr ? absolute_tolerance
        : absolute_tolerance / absolute_scales[lane];
    const double divisor = absolute_divisors == nullptr ? 1.0 : absolute_divisors[lane];
    return adaptive_integral_converged(state.value, state.error,
        absolute / divisor, relative_tolerance);
  };
  if (workspace->lanes.size() < lane_count) {
    workspace->lanes.resize(lane_count);
  }
  workspace->active.clear();
  workspace->panels.clear();
  out->assign(lane_count, 0.0);

  for (std::size_t lane = 0U; lane < lane_count; ++lane) {
    auto &state = workspace->lanes[lane];
    state.heap.clear();
    state.value = 0.0;
    state.error = 0.0;
    state.evaluations = 0U;
    if (!std::isfinite(lower[lane]) || !(upper[lane] > lower[lane])) continue;
    if constexpr (Infinite) {
      if (compact_lanes && compact_lanes[lane]) {
        workspace->panels.push_back({lane, 0.0, 0.5});
        workspace->panels.push_back({lane, -0.5, 0.0});
        continue;
      }
    } else if (!std::isfinite(upper[lane])) {
      continue;
    }
    workspace->panels.push_back({lane, lower[lane], upper[lane]});
  }

  seed(workspace);
  adaptive_evaluate_panels<Order, Infinite>(evaluate, refine, workspace);
  for (const auto &panel : workspace->panels) {
    auto &state = workspace->lanes[panel.lane];
    state.value += panel.value;
    state.error += panel.error;
    state.evaluations += Order;
    adaptive_heap_push(&state, panel);
  }
  for (std::size_t lane = 0; lane < lane_count; ++lane)
    if (!converged(lane)) workspace->active.push_back(lane);

  while (!workspace->active.empty()) {
    const auto active_count = workspace->active.size();
    workspace->parents.resize(active_count);
    workspace->panels.resize(2U * active_count);
    for (std::size_t position = 0U;
         position < active_count;
         ++position) {
      const auto lane = workspace->active[position];
      const auto parent = adaptive_heap_pop(&workspace->lanes[lane]);
      workspace->parents[position] = parent;
      double middle = parent.lower + 0.5 * (parent.upper - parent.lower);
      if constexpr (Infinite) {
        // When the CDF detects missing mass, search by scale.
        if (!parent.log_sign && wide_panel(parent.lower, parent.upper))
          middle = std::copysign(std::sqrt(std::fabs(parent.lower)) *
              std::sqrt(std::fabs(parent.upper)), parent.lower);
      }
      workspace->panels[2U * position] = {
          lane, middle, parent.upper, 0, 0, 1.0, parent.log_sign};
      workspace->panels[2U * position + 1U] = {
          lane, parent.lower, middle, 0, 0, parent.power, parent.log_sign};
    }

    adaptive_evaluate_panels<Order, Infinite>(evaluate, refine, workspace);
    workspace->next_active.clear();
    for (std::size_t position = 0U;
         position < active_count;
         ++position) {
      const auto lane = workspace->active[position];
      auto &state = workspace->lanes[lane];
      const auto &parent = workspace->parents[position];
      const auto &right = workspace->panels[2U * position];
      const auto &left = workspace->panels[2U * position + 1U];
      adaptive_heap_push(&state, right);
      adaptive_heap_push(&state, left);
      state.value += right.value + left.value - parent.value;
      state.error += right.error + left.error - parent.error;
      state.evaluations += 2U * Order;
      const bool at_limit =
          state.evaluations >= kAdaptiveMaximumEvaluations;
      if (!converged(lane) &&
          !at_limit &&
          std::isfinite(state.value)) {
        workspace->next_active.push_back(lane);
      }
    }
    workspace->active.swap(workspace->next_active);
  }

  for (std::size_t lane = 0U; lane < lane_count; ++lane) {
    for (const auto &panel : workspace->lanes[lane].heap) (*out)[lane] += panel.value;
    if (!std::isfinite((*out)[lane]))
      throw std::runtime_error("Non-finite adaptive integral");
  }
}

} // namespace detail
} // namespace accumulatr::eval

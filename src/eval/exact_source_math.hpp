#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>

#include "exact_adaptive.hpp"
#include "exact_lane_source_state.hpp"
#include "leaf_kernel.hpp"

namespace accumulatr::eval {
namespace detail {

// Suggested split points for quadrature only. Both tails are still integrated.
inline DensityWindow leaf_time_window(const CompiledMathSourceProductProgram &source,
    const ExactLaneLeafBatchView &leaf, int row, double origin) {
  constexpr double log_tail = 28.324168296488494; // -log(1e-12 / 2)
  const double z = std::sqrt(2.0 * log_tail);
  const double a = leaf.param(0, row), b = leaf.param(1, row);
  switch (static_cast<leaf::DistKind>(source.leaf_dist_kind)) {
  case leaf::DistKind::Exgauss: {
    // Separate the Gaussian rise from the exponential tail. For negative
    // locations the positive Gaussian excess has scale sigma^2 / |mu|.
    const double right = a < 0.0 ? std::min(z * b, log_tail * b * (b / -a)) : a + z * b;
    const double left = std::max(0.0, a - z * b);
    const double tail = log_tail * leaf.param(2, row);
    DensityWindow window{origin + left, origin + right + tail};
    if (tail > right - left) window.shoulder = origin + right;
    return window;
  }
  case leaf::DistKind::Normal:
    return {origin + std::max(0.0, a - z * b),
            origin + (a < 0.0 ? std::min(z * b, log_tail * b * (b / -a)) : a + z * b)};
  case leaf::DistKind::Lognormal:
    return {origin + std::exp(a - z * b), origin + std::exp(a + z * b)};
  case leaf::DistKind::Gamma: {
    // The density starts as x^(a-1). Only a < 1 is singular.
    const double d = z * std::sqrt(a);
    return {origin + std::max(a - d, 0.0) / b, origin + (a + d + log_tail) / b,
            std::numeric_limits<double>::quiet_NaN(), a > 0.0 && a < 1.0 ? a : 1.0};
  }
  case leaf::DistKind::LBA: {
    const double d = z * leaf.param(3, row);
    // With no finite upper window, still anchor the typical crossing time.
    if (a <= d) {
      const double scale = (b + 0.5 * leaf.param(2, row)) / std::max(a, leaf.param(3, row));
      return {origin, std::numeric_limits<double>::infinity(), origin + scale};
    }
    return {origin + b / (a + d), origin + (b + leaf.param(2, row)) / (a - d)};
  }
  case leaf::DistKind::RDM: {
    // Solve v*t - distance = +/- z*s*sqrt(t) at the two start points.
    const double v = std::max(std::fabs(a), kRdmLEpsilon * leaf.param(3, row));
    const double d = z * leaf.param(3, row);
    const double lo = 2 * b / (d + std::sqrt(d * d + 4 * v * b));
    const double hi = (d + std::sqrt(d * d + 4 * v * (b + leaf.param(2, row)))) / (2 * v);
    return {origin + lo * lo, origin + hi * hi};
  }
  }
  return {};
}

struct ExactSourceFill {
  double pdf{0.0};
  double cdf{0.0};
  double survival{1.0};
};

inline std::uint8_t exact_source_node_fill_mask(
    const CompiledMathNodeKind kind) noexcept {
  const auto value_mask = compiled_math_source_factor_channel_mask(kind);
  return (value_mask & (kLeafChannelCdf | kLeafChannelSurvival)) != 0U
             ? kLeafChannelCdf | kLeafChannelSurvival
             : value_mask;
}

template <std::uint8_t Mask>
[[gnu::always_inline]] inline ExactSourceFill exact_source_finish_base_fill(
    const double base_pdf,
    const double base_cdf,
    const double q) {
  const double start_probability = 1.0 - q;
  ExactSourceFill fill;
  if constexpr ((Mask & kLeafChannelPdf) != 0U) {
    fill.pdf = safe_density(start_probability * base_pdf);
  }
  if constexpr ((Mask &
                 (kLeafChannelCdf | kLeafChannelSurvival)) != 0U) {
    const double cdf = clamp_probability(start_probability * base_cdf);
    if constexpr ((Mask & kLeafChannelCdf) != 0U) {
      fill.cdf = cdf;
    }
    if constexpr ((Mask & kLeafChannelSurvival) != 0U) {
      fill.survival = 1.0 - cdf;
    }
  }
  return fill;
}

inline ExactSourceFill exact_source_impossible_fill() {
  return {};
}

inline ExactSourceFill exact_source_certain_fill(const std::uint8_t mask) {
  ExactSourceFill fill;
  if ((mask & kLeafChannelCdf) != 0U) {
    fill.cdf = 1.0;
  }
  if ((mask & kLeafChannelSurvival) != 0U) {
    fill.survival = 0.0;
  }
  return fill;
}

} // namespace detail
} // namespace accumulatr::eval

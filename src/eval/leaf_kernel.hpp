#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

namespace accumulatr::eval {
namespace detail {

constexpr double kInverseSqrtTwoPi = 0.39894228040143267794;
constexpr double kSqrtTwoPi = 2.5066282746310005024;

inline double clamp_probability(double x) noexcept {
  if (!std::isfinite(x)) {
    return 0.0;
  }
  if (x <= 0.0) {
    return 0.0;
  }
  if (x >= 1.0) {
    return 1.0;
  }
  return x;
}

inline double safe_density(double value) noexcept {
  return std::isfinite(value) && value > 0.0 ? value : 0.0;
}

constexpr double kNormalHartSplit = 7.07106781186547;

inline double normal_hart_ratio(const double z) noexcept {
  const double numerator =
      (((((3.52624965998911e-02 * z + 0.700383064443688) * z +
          6.37396220353165) * z + 33.912866078383) * z +
        112.079291497871) * z + 221.213596169931) * z +
      220.206867912376;
  const double denominator =
      ((((((8.83883476483184e-02 * z + 1.75566716318264) * z +
           16.064177579207) * z + 86.7807322029461) * z +
         296.564248779674) * z + 637.333633378831) * z +
       793.826512519948) * z + 440.413735824752;
  return numerator / denominator;
}

inline double normal_hart_fraction(const double z) noexcept {
  return z +
         1.0 / (z + 2.0 / (z + 3.0 / (z + 4.0 / (z + 13.0 / 20.0))));
}

inline double normal_tail_factor(const double z) noexcept {
  return z < kNormalHartSplit
             ? normal_hart_ratio(z)
             : 1.0 / (kSqrtTwoPi * normal_hart_fraction(z));
}

inline double prepare_normal_cdf(const double value) noexcept {
  const double z = std::fabs(value);
  const double factor = z > 37.0 ? 0.0 : normal_tail_factor(z);
  return std::copysign(factor, value <= 0.0 ? 1.0 : -1.0);
}

inline double finish_normal_cdf(const double prepared,
                                const double exponential) noexcept {
  const double tail = std::fabs(prepared) * exponential;
  return std::signbit(prepared) ? 1.0 - tail : tail;
}

// Both parts of P(N + Exp > t), with their common tail exponential divided out.
// z is nonnegative here. The factors remain representable after S(0) underflows.
struct ExgaussTail {
  double normal, exponential;
  double total() const { return normal + exponential; }
};

inline ExgaussTail scaled_exgauss_tail(double z, double ratio) {
  const double w = z - ratio;
  const double tail = normal_tail_factor(std::fabs(w));
  if (w <= 0) return {normal_tail_factor(z), tail};
  const double gaussian = std::exp(-0.5 * w * w);
  return {normal_tail_factor(z) * gaussian, 1.0 - tail * gaussian};
}

// Cache the reciprocal of S(0). A negative value uses the scaled tail above.
inline double exgauss_normalizer(
    const double mu, const double sigma, const double tau) noexcept {
  const double ratio = sigma / tau;
  const double z = -mu / sigma;
  const double w = z - ratio;
  const double gaussian = std::exp(-0.5 * z * z);
  double tail = std::copysign(normal_tail_factor(std::fabs(w)), w > 0.0 ? -1.0 : 1.0) * gaussian;
  if (w > 0.0) tail += std::exp(ratio * (0.5 * ratio - z));
  const double survival = finish_normal_cdf(prepare_normal_cdf(-z), gaussian) + tail;
  if (survival >= std::sqrt(std::numeric_limits<double>::min())) return 1.0 / survival;
  return -1.0 / scaled_exgauss_tail(z, ratio).total();
}

// Bracket the concentrated part of N(mu,sigma) + Exp(tau) conditional on
// positivity. Above zero the Gaussian excess has an exponential tail bound
// with scale sigma^2/|mu| for negative mu. No probability is discarded.
struct DensityWindow {
  double lower = 0.0, upper = std::numeric_limits<double>::infinity();

  double shoulder = std::numeric_limits<double>::quiet_NaN();

  void add_knots(double lo, double hi, std::vector<double> &knots) const {
    if (lower > lo && lower < hi) knots.push_back(lower);
    if (upper > lo && upper < hi) knots.push_back(upper);
    if (shoulder > lo && shoulder < hi) knots.push_back(shoulder);
  }
};

inline DensityWindow exgauss_time_window(double onset, double mu,
                                             double sigma, double tau) {
  constexpr double log_tail = 28.324168296488494; // -log(1e-12 / 2)
  const double normal_width = std::sqrt(2.0 * log_tail);
  const double right = mu < 0.0
      ? std::min(normal_width * sigma, log_tail * sigma * (sigma / -mu))
      : mu + normal_width * sigma;
  const double left = std::max(0.0, mu - normal_width * sigma);
  DensityWindow window{onset + left, onset + right + log_tail * tau};
  // A sharp Gaussian rise can precede a much broader exponential tail.
  if (right - left < tau) window.shoulder = onset + right;
  return window;
}

constexpr double kRdmAEpsilon = 1e-4;
constexpr double kRdmLEpsilon = 1e-4;

inline double rdm_clamp_drift(const double value) noexcept {
  return value > -kRdmLEpsilon && value < kRdmLEpsilon
             ? (value >= 0.0 ? kRdmLEpsilon : -kRdmLEpsilon)
             : value;
}

constexpr std::uint8_t kLeafChannelPdf = 1U;
constexpr std::uint8_t kLeafChannelCdf = 2U;
constexpr std::uint8_t kLeafChannelSurvival = 4U;
constexpr std::uint8_t kLeafChannelAll =
    kLeafChannelPdf | kLeafChannelCdf | kLeafChannelSurvival;

} // namespace detail
} // namespace accumulatr::eval

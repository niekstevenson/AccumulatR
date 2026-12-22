#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

#include "leaf_gradient.hpp"
#include "lane_math.hpp"

namespace accumulatr::eval {
namespace detail {

struct SourceLaneFill {
  void resize(const std::size_t count, const std::uint8_t requested_mask) {
    mask = requested_mask;
    if ((mask & kLeafChannelPdf) != 0U) {
      pdf.resize(count);
    }
    if ((mask & kLeafChannelCdf) != 0U) {
      cdf.resize(count);
    }
    if ((mask & kLeafChannelSurvival) != 0U) {
      survival.resize(count);
    }
  }

  void assign(const std::size_t count, const std::uint8_t requested_mask) {
    resize(count, requested_mask);
    if ((mask & kLeafChannelPdf) != 0U) {
      std::fill(pdf.begin(), pdf.end(), 0.0);
    }
    if ((mask & kLeafChannelCdf) != 0U) {
      std::fill(cdf.begin(), cdf.end(), 0.0);
    }
    if ((mask & kLeafChannelSurvival) != 0U) {
      std::fill(survival.begin(), survival.end(), 1.0);
    }
  }

  std::uint8_t mask{0U};
  std::vector<double> pdf;
  std::vector<double> cdf;
  std::vector<double> survival;
};

// In a product, each factor contributes its own log derivative. Write
// directly to the original matrix rows, including repeated factors.
struct LeafScore {
  const int *rows;
  double *out;
  int stride;
  bool free_q;
  double floor;

  template<int N, std::uint8_t Mask>
  void add(std::size_t lane, double q, const ExactSourceFill &fill, const gradient::Partial &p) const {
    constexpr bool survival = Mask == kLeafChannelSurvival;
    // Test the floor on the forward value. Use the stable tail for division.
    if constexpr (Mask != kLeafChannelCdf)
      if ((survival ? fill.survival : fill.pdf) < floor) return;
    const double value = (1 - q) * p.value + (survival ? q : 0);
    if (!(value > 0) || !std::isfinite(value)) return;
    auto *g = out + rows[lane];
    if (free_q) *g += (double(survival) - p.value) / value;
    g[stride] -= (1 - q) * p.elapsed / value;
    for (int j = 0; j < N; ++j)
      g[(j + 2) * stride] += (1 - q) * p.p[j] / value;
  }
};

struct PreparedSourceLeafBatch {
  void ensure_lanes(const std::size_t lane_count) {
    count = lane_count;
    const auto value_count =
        (static_cast<std::size_t>(leaf::kMaxDistParamCount) + 2U) * lane_count;
    if (values.size() < value_count) {
      values.resize(value_count);
    }
    if (positions.size() < lane_count) {
      positions.resize(lane_count);
    }
  }

  double *elapsed() noexcept {
    return values.data();
  }

  double *q() noexcept {
    return values.data() + count;
  }

  double *parameter(const std::size_t slot) noexcept {
    return values.data() + (slot + 2U) * count;
  }

  double *normalizer() noexcept { return normalizers.data(); }

  void ensure_work(const std::size_t lane_count,
                   const std::size_t plane_count) {
    work_stride = lane_count;
    const auto value_count = plane_count * lane_count;
    if (work.size() < value_count) {
      work.resize(value_count);
    }
  }

  double *work_plane(const std::size_t plane) noexcept {
    return work.data() + plane * work_stride;
  }

  LeafScore score{};
  std::size_t count{0U};
  std::size_t work_stride{0U};
  std::vector<double> values;
  std::vector<double> normalizers;
  std::vector<double> work;
  std::vector<std::size_t> positions;
};

inline void source_lane_store_fill(
    SourceLaneFill *out,
    const std::size_t position,
    const ExactSourceFill &fill) {
  if ((out->mask & kLeafChannelPdf) != 0U) {
    out->pdf[position] = fill.pdf;
  }
  if ((out->mask & kLeafChannelCdf) != 0U) {
    out->cdf[position] = fill.cdf;
  }
  if ((out->mask & kLeafChannelSurvival) != 0U) {
    out->survival[position] = fill.survival;
  }
}

template <std::uint8_t Mask>
inline void source_lane_store_fill_masked(
    SourceLaneFill *out,
    const std::size_t position,
    const ExactSourceFill &fill) {
  if constexpr ((Mask & kLeafChannelPdf) != 0U) {
    out->pdf[position] = fill.pdf;
  }
  if constexpr ((Mask & kLeafChannelCdf) != 0U) {
    out->cdf[position] = fill.cdf;
  }
  if constexpr ((Mask & kLeafChannelSurvival) != 0U) {
    out->survival[position] = fill.survival;
  }
}

template <bool NeedCdf>
inline void prepare_normal_lanes(
    const double *z,
    const std::size_t count,
    double *factors,
    double *exponent_arguments) {
  for (std::size_t i = 0U; i < count; ++i) {
    const double value = z[i];
    const double abs_z = std::fabs(value);
    if constexpr (NeedCdf) {
      factors[i] = prepare_normal_cdf(value);
    }
    exponent_arguments[i] = -0.5 * abs_z * abs_z;
  }
}

inline void finish_normal_cdf_lanes(
    const std::size_t count,
    const double *factors,
    const double *exponentials,
    double *cdf) {
  for (std::size_t i = 0U; i < count; ++i) {
    cdf[i] = finish_normal_cdf(factors[i], exponentials[i]);
  }
}

template <std::uint8_t Mask, bool Score = false>
inline void evaluate_lognormal_leaf_batch(
    PreparedSourceLeafBatch *input,
    SourceLaneFill *out) {
  constexpr bool need_pdf = (Mask & kLeafChannelPdf) != 0U;
  constexpr bool need_cdf =
      (Mask & (kLeafChannelCdf | kLeafChannelSurvival)) != 0U;
  input->ensure_work(input->count, 5U);
  auto *z = input->work_plane(0U);
  auto *factors = input->work_plane(1U);
  auto *exponent_arguments = input->work_plane(2U);
  auto *exponentials = input->work_plane(3U);
  auto *cdf = input->work_plane(4U);
  log_lanes(input->elapsed(), z, input->count);
  const auto *meanlog = input->parameter(0U);
  const auto *sdlog = input->parameter(1U);
  for (std::size_t i = 0U; i < input->count; ++i) {
    z[i] = input->elapsed()[i] > 0.0 ? (z[i] - meanlog[i]) / sdlog[i] : 0.0;
  }
  prepare_normal_lanes<need_cdf>(
      z, input->count, factors, exponent_arguments);
  exp_lanes(exponent_arguments, exponentials, input->count);
  if constexpr (need_cdf) {
    finish_normal_cdf_lanes(
        input->count, factors, exponentials, cdf);
  }
  const auto *q = input->q();
  for (std::size_t i = 0U; i < input->count; ++i) {
    auto fill = exact_source_impossible_fill();
    const double x = input->elapsed()[i];
    if (x > 0.0) {
      fill = exact_source_finish_base_fill<Mask>(
          need_pdf ? kInverseSqrtTwoPi * exponentials[i] /
                         (x * sdlog[i])
                   : 0.0,
          need_cdf ? cdf[i] : 0.0,
          q[i]);
      if constexpr (Score) {
        constexpr bool survival = Mask == kLeafChannelSurvival;
        const double prob = need_pdf ? 0 : survival ?
            finish_normal_cdf(-factors[i], exponentials[i]) : cdf[i];
        input->score.add<2, Mask>(i, q[i], fill, gradient::lognormal_partials(
            x, sdlog[i], z[i], exponentials[i], prob, need_pdf, survival));
      }
    }
    source_lane_store_fill_masked<Mask>(out, i, fill);
  }
}

template <std::uint8_t Mask, bool WideStart, bool Score = false>
inline void evaluate_lba_leaf_group(
    PreparedSourceLeafBatch *input,
    const std::size_t *positions,
    const std::size_t count,
    SourceLaneFill *out) {
  constexpr bool need_pdf = (Mask & kLeafChannelPdf) != 0U;
  constexpr bool need_cdf =
      (Mask & (kLeafChannelCdf | kLeafChannelSurvival)) != 0U;
  constexpr std::size_t normal_count = WideStart ? 3U : 2U;
  input->ensure_work(count, 4U * normal_count);
  auto *z = input->work_plane(0U);
  auto *factors = input->work_plane(normal_count);
  auto *exponentials = input->work_plane(2U * normal_count);
  auto *cdf = input->work_plane(3U * normal_count);
  const auto *x = input->elapsed();
  const auto *v = input->parameter(0U);
  const auto *B = input->parameter(1U);
  const auto *A = input->parameter(2U);
  const auto *sv = input->parameter(3U);
  for (std::size_t lane = 0U; lane < count; ++lane) {
    const auto i = positions[lane];
    z[lane] = v[i] / sv[i];
    if constexpr (WideStart) {
      const double zs = x[i] * sv[i];
      const double lower = B[i] - x[i] * v[i];
      z[count + lane] = (lower + A[i]) / zs;
      z[2U * count + lane] = lower / zs;
    } else {
      z[count + lane] = (B[i] / x[i] - v[i]) / sv[i];
    }
  }
  prepare_normal_lanes<true>(z, count, factors, z);
  if constexpr (WideStart) {
    prepare_normal_lanes<true>(
        z + count, 2U * count, factors + count, z + count);
  } else {
    prepare_normal_lanes<need_cdf>(
        z + count, count, factors + count, z + count);
  }
  exp_lanes(z, exponentials, normal_count * count);
  finish_normal_cdf_lanes(count, factors, exponentials, cdf);
  if constexpr (WideStart) {
    finish_normal_cdf_lanes(
        2U * count, factors + count, exponentials + count,
        cdf + count);
  } else if constexpr (need_cdf) {
    finish_normal_cdf_lanes(
        count, factors + count, exponentials + count,
        cdf + count);
  }
  const auto *q = input->q();
  for (std::size_t lane = 0U; lane < count; ++lane) {
    const auto i = positions[lane];
    double denom = cdf[lane];
    if (!std::isfinite(denom) || denom < 1e-10) {
      denom = 1e-10;
    }
    double base_pdf = 0.0;
    double base_cdf = 0.0;
    gradient::Endpoint lo, hi;
    double diff;
    if constexpr (WideStart) {
      const double zs = x[i] * sv[i];
      const double xx = B[i] - x[i] * v[i];
      const double cmz = xx + A[i];
      const double cdf_z = cdf[count + lane];
      const double cdf_z_max = cdf[2U * count + lane];
      const double pdf_z =
          kInverseSqrtTwoPi * exponentials[count + lane];
      const double pdf_z_max =
          kInverseSqrtTwoPi * exponentials[2U * count + lane];
      // Use upper tails when both normal CDFs are near one.
      const bool right_tail = xx > 0.0;
      const double low = right_tail ? -factors[2U * count + lane] * exponentials[2U * count + lane] : cdf_z_max;
      const double high = right_tail ? -factors[count + lane] * exponentials[count + lane] : cdf_z;
      const double mass = right_tail ? low - high : high - low;
      if constexpr (Score) {
        lo = {pdf_z_max, finish_normal_cdf(-factors[2U * count + lane], exponentials[2U * count + lane])};
        hi = {pdf_z, finish_normal_cdf(-factors[count + lane], exponentials[count + lane])};
        diff = mass;
      }
      if constexpr (need_pdf) {
        base_pdf = (v[i] * mass + sv[i] * (pdf_z_max - pdf_z)) / (A[i] * denom);
      }
      if constexpr (need_cdf) {
        const double normal_terms = right_tail ? cmz * high - xx * low
                                               : A[i] + xx * low - cmz * high;
        base_cdf = clamp_probability(
            (zs * (pdf_z_max - pdf_z) + normal_terms) / (A[i] * denom));
      }
    } else {
      if constexpr (Score) {
        lo = {kInverseSqrtTwoPi * exponentials[count + lane],
              need_cdf ? finish_normal_cdf(-factors[count + lane], exponentials[count + lane]) : 0};
        hi = {};
        diff = 0;
      }
      if constexpr (need_pdf) {
        const double normal_pdf =
            kInverseSqrtTwoPi * exponentials[count + lane];
        base_pdf = normal_pdf * B[i] /
                   (sv[i] * x[i] * x[i] * denom);
      }
      if constexpr (need_cdf) {
        base_cdf = clamp_probability(
            (1.0 - cdf[count + lane]) / denom);
      }
    }
    const auto fill = exact_source_finish_base_fill<Mask>(base_pdf, base_cdf, q[i]);
    if constexpr (Score) {
      auto d = gradient::lba_partials(x[i], v[i], B[i], A[i], sv[i], need_pdf,
                                      cdf[lane], exponentials[lane], lo, hi, diff);
      if constexpr (Mask == kLeafChannelSurvival) d = gradient::complement(d);
      input->score.add<4, Mask>(i, q[i], fill, d);
    }
    source_lane_store_fill_masked<Mask>(out, i, fill);
  }
}

template <std::uint8_t Mask, bool Score = false>
inline void evaluate_lba_leaf_batch(
    PreparedSourceLeafBatch *input,
    SourceLaneFill *out) {
  const auto impossible = exact_source_impossible_fill();
  const auto *x = input->elapsed();
  const auto *A = input->parameter(2U);
  std::size_t wide_count = 0U;
  std::size_t point_begin = input->count;
  for (std::size_t i = 0U; i < input->count; ++i) {
    if (!std::isfinite(x[i]) || x[i] <= 0.0) {
      source_lane_store_fill_masked<Mask>(out, i, x[i] == std::numeric_limits<double>::infinity()
          ? exact_source_finish_base_fill<Mask>(0.0, 1.0, input->q()[i]) : impossible);
      continue;
    }
    if (A[i] > 1e-10) {
      input->positions[wide_count++] = i;
    } else {
      input->positions[--point_begin] = i;
    }
  }
  if (wide_count != 0U) {
    evaluate_lba_leaf_group<Mask, true, Score>(
        input, input->positions.data(), wide_count, out);
  }
  const std::size_t point_count = input->count - point_begin;
  if (point_count != 0U) {
    evaluate_lba_leaf_group<Mask, false, Score>(
        input, input->positions.data() + point_begin, point_count, out);
  }
}

template <std::uint8_t Mask, bool Score = false>
inline void evaluate_exgauss_leaf_batch(
    PreparedSourceLeafBatch *input,
    SourceLaneFill *out) {
  constexpr bool need_pdf = (Mask & kLeafChannelPdf) != 0U;
  constexpr bool need_cdf =
      (Mask & (kLeafChannelCdf | kLeafChannelSurvival)) != 0U;
  const auto impossible = exact_source_impossible_fill();
  const auto *x = input->elapsed();
  const auto *mu = input->parameter(0U);
  const auto *sigma = input->parameter(1U);
  const auto *tau = input->parameter(2U);
  std::size_t count = 0U;
  for (std::size_t i = 0U; i < input->count; ++i) {
    if (!(x[i] > 0.0) || !std::isfinite(x[i])) {
      source_lane_store_fill_masked<Mask>(out, i, x[i] == std::numeric_limits<double>::infinity()
          ? exact_source_finish_base_fill<Mask>(0.0, 1.0, input->q()[i]) : impossible);
    } else if (input->normalizer()[i] < 0.0) {
      const double z0 = -mu[i] / sigma[i];
      const double delta = x[i] / sigma[i];
      const double ratio = sigma[i] / tau[i];
      const auto end = scaled_exgauss_tail(z0 + delta, ratio);
      const double inverse_mass = -input->normalizer()[i];
      // Difference of log scales is -integral min(z, ratio) dz from z0 to z.
      const double width = std::min(delta, std::max(0.0, ratio - z0));
      const double log_scale = -width * (z0 + 0.5 * width) - (delta - width) * ratio;
      const double pdf = need_pdf ? std::exp(log_scale + std::log(end.exponential * inverse_mass)
                                             - std::log(tau[i])) : 0.0;
      const double log_survival = need_cdf ? log_scale + std::log(end.total() * inverse_mass) : 0.0;
      const double q = input->q()[i];
      auto fill = exact_source_finish_base_fill<Mask>(pdf, -std::expm1(log_survival), q);
      if constexpr ((Mask & kLeafChannelSurvival) != 0U)
        fill.survival = clamp_probability(q + (1.0 - q) * std::exp(log_survival));
      if constexpr (Score) {
        auto p = gradient::Exgauss(mu[i], sigma[i], tau[i]).evaluate(x[i], sigma[i], tau[i], need_pdf);
        if constexpr (Mask == kLeafChannelCdf) p = gradient::complement(p);
        input->score.add<3, Mask>(i, q, fill, p);
      }
      source_lane_store_fill_masked<Mask>(out, i, fill);
    } else {
      input->positions[count++] = i;
    }
  }
  if (count == 0U) {
    return;
  }

  input->ensure_work(count, 6U);
  auto *exponent_arguments = input->work_plane(0U);
  auto *factors = input->work_plane(2U);
  auto *tail_factors = input->work_plane(3U);
  auto *exponentials = input->work_plane(4U);
  std::size_t exponent_count = count;
  for (std::size_t lane = 0U; lane < count; ++lane) {
    const auto i = input->positions[lane];
    const double ratio = sigma[i] / tau[i];
    const double z = (x[i] - mu[i]) / sigma[i];
    const double w = z - ratio;
    exponent_arguments[lane] = -0.5 * z * z;
    if constexpr (need_cdf) factors[lane] = prepare_normal_cdf(-z);
    tail_factors[lane] = std::copysign(normal_tail_factor(std::fabs(w)), w > 0.0 ? -1.0 : 1.0);
    if (w > 0.0) exponent_arguments[exponent_count++] = ratio * (0.5 * ratio - z);
  }
  exp_lanes(exponent_arguments, exponentials, exponent_count);
  const auto *q = input->q();
  std::size_t extra_exponential = count;
  for (std::size_t lane = 0U; lane < count; ++lane) {
    const auto i = input->positions[lane];
    double x_tail = tail_factors[lane] * exponentials[lane];
    if (std::signbit(tail_factors[lane])) x_tail += exponentials[extra_exponential++];
    const double inverse_mass = input->normalizer()[i];
    const double pdf = need_pdf ? (x_tail * inverse_mass) / tau[i] : 0.0;
    const double mass = need_cdf ? finish_normal_cdf(factors[lane], exponentials[lane]) + x_tail : 0;
    const double survival = mass * inverse_mass;
    auto fill = exact_source_finish_base_fill<Mask>(pdf, 1.0 - survival, q[i]);
    if constexpr ((Mask & kLeafChannelSurvival) != 0U)
      fill.survival = clamp_probability(q[i] + (1.0 - q[i]) * survival);
    if constexpr (Score) {
      const gradient::Exgauss clock(mu[i], sigma[i], tau[i]);
      const double z = (x[i] - mu[i]) / sigma[i];
      auto p = clock.derivatives(sigma[i], tau[i], z, need_pdf, inverse_mass,
          {mass, x_tail, kInverseSqrtTwoPi * exponentials[lane]});
      if constexpr (Mask == kLeafChannelCdf) p = gradient::complement(p);
      input->score.add<3, Mask>(i, q[i], fill, p);
    }
    source_lane_store_fill_masked<Mask>(out, i, fill);
  }
}

template <std::uint8_t Mask, bool Score = false>
inline void evaluate_rdm_degenerate_group(
    PreparedSourceLeafBatch *input,
    const std::size_t *positions,
    const std::size_t count,
    SourceLaneFill *out) {
  constexpr bool need_pdf = (Mask & kLeafChannelPdf) != 0U;
  constexpr bool need_cdf =
      (Mask & (kLeafChannelCdf | kLeafChannelSurvival)) != 0U;
  input->ensure_work(count, 2U + (need_pdf ? 1U : 0U) + (need_cdf ? 2U : 0U));
  auto *exponent_arguments = input->work_plane(0U);
  auto *exponentials = input->work_plane(1U);
  auto *pdf_factors = need_pdf ? input->work_plane(2U) : nullptr;
  auto *normal_factors = need_cdf
      ? input->work_plane(2U + (need_pdf ? 1U : 0U)) : nullptr;
  auto *tail_factors = need_cdf ? normal_factors + count : nullptr;
  const auto *x = input->elapsed();
  const auto *v = input->parameter(0U);
  const auto *B = input->parameter(1U);
  const auto *s = input->parameter(3U);
  for (std::size_t lane = 0U; lane < count; ++lane) {
    const auto i = positions[lane];
    const double inv_s = 1.0 / s[i];
    const double l = rdm_clamp_drift(v[i] * inv_s);
    const double k = B[i] * inv_s;
    const double sqt = std::sqrt(x[i]);
    const double z = (x[i] * l - k) / sqt;
    exponent_arguments[lane] = -0.5 * z * z;
    if constexpr (need_pdf) {
      pdf_factors[lane] = k * kInverseSqrtTwoPi / (x[i] * sqt);
    }
    if constexpr (need_cdf) {
      normal_factors[lane] = prepare_normal_cdf(z);
      // exp(2*k*l) * Phi(-w) shares the PDF's Gaussian because
      // 2*k*l - w*w/2 = -z*z/2. Combining them avoids overflow.
      const double w = (x[i] * l + k) / sqt;
      tail_factors[lane] =
          std::copysign(normal_tail_factor(std::fabs(w)), w);
    }
  }
  exp_lanes(exponent_arguments, exponentials, count);

  const auto *q = input->q();
  for (std::size_t lane = 0U; lane < count; ++lane) {
    const auto i = positions[lane];
    double base_pdf = 0.0;
    double base_cdf = 0.0;
    if constexpr (need_pdf) {
      base_pdf = safe_density(pdf_factors[lane] * exponentials[lane]);
    }
    double tail = 0;
    if constexpr (need_cdf) {
      tail = tail_factors[lane] * exponentials[lane];
      if (std::signbit(tail_factors[lane])) {
        const double inv_s = 1.0 / s[i];
        tail += std::exp(2.0 * B[i] * inv_s * rdm_clamp_drift(v[i] * inv_s));
      }
      base_cdf = clamp_probability(
          finish_normal_cdf(normal_factors[lane], exponentials[lane]) + tail);
    }
    const auto fill = exact_source_finish_base_fill<Mask>(base_pdf, base_cdf, q[i]);
    if constexpr (Score) {
      constexpr bool survival = Mask == kLeafChannelSurvival;
      const double inv = 1 / s[i];
      const double normal = need_cdf ? finish_normal_cdf(
          survival ? -normal_factors[lane] : normal_factors[lane], exponentials[lane]) : 0;
      input->score.add<4, Mask>(i, q[i], fill, gradient::rdm_partials(
          x[i], v[i], B[i] * inv, 0, s[i], rdm_clamp_drift(v[i] * inv), std::sqrt(x[i]),
          need_pdf, survival, {kInverseSqrtTwoPi * exponentials[lane], normal, tail}, {}, 0));
    }
    source_lane_store_fill_masked<Mask>(out, i, fill);
  }
}

template <std::uint8_t Mask, bool Score = false>
inline void evaluate_rdm_regular_group(
    PreparedSourceLeafBatch *input,
    const std::size_t *positions,
    const std::size_t count,
    SourceLaneFill *out) {
  constexpr bool need_pdf = (Mask & kLeafChannelPdf) != 0U;
  constexpr bool need_cdf =
      (Mask & (kLeafChannelCdf | kLeafChannelSurvival)) != 0U;
  input->ensure_work(count, need_cdf ? 12U : 9U);
  auto *exponent_arguments = input->work_plane(0U);
  auto *factors = input->work_plane(2U);
  auto *exponentials = input->work_plane(4U);
  auto *l_values = input->work_plane(6U);
  auto *a_values = input->work_plane(7U);
  auto *sqrt_x = input->work_plane(8U);
  auto *k_values = need_cdf ? input->work_plane(9U) : nullptr;
  auto *tail_factors = need_cdf ? input->work_plane(10U) : nullptr;
  const auto *x = input->elapsed();
  const auto *v = input->parameter(0U);
  const auto *B = input->parameter(1U);
  const auto *A = input->parameter(2U);
  const auto *s = input->parameter(3U);
  for (std::size_t lane = 0U; lane < count; ++lane) {
    const auto i = positions[lane];
    const double inv_s = 1.0 / s[i];
    const double l = rdm_clamp_drift(v[i] * inv_s);
    const double a = 0.5 * A[i] * inv_s;
    const double k = B[i] * inv_s + a;
    const double sqt = std::sqrt(x[i]);
    const double inv_sqt = 1.0 / sqt;
    const double drift_time = sqt * l;
    const double z_a = (k - a) * inv_sqt - drift_time;
    const double z_b = (k + a) * inv_sqt - drift_time;
    exponent_arguments[lane] = -0.5 * z_a * z_a;
    exponent_arguments[count + lane] = -0.5 * z_b * z_b;
    factors[lane] = prepare_normal_cdf(z_a);
    factors[count + lane] = prepare_normal_cdf(z_b);
    l_values[lane] = l;
    a_values[lane] = a;
    sqrt_x[lane] = sqt;
    if constexpr (need_cdf) {
      k_values[lane] = k;
      // For w = (d + x*l)/sqrt(x) >= 0, with d = k +/- a:
      // exp(2*l*d) * Phi(-w) = tail_factor(w) * exp(-z*z/2),
      // where z = (d - x*l)/sqrt(x). Reuse the two Gaussians;
      // the weighted tails need neither logarithms nor extra exponentials.
      const double w_a = (k - a) * inv_sqt + drift_time;
      const double w_b = (k + a) * inv_sqt + drift_time;
      tail_factors[lane] =
          std::copysign(normal_tail_factor(std::fabs(w_a)), w_a);
      tail_factors[count + lane] =
          std::copysign(normal_tail_factor(std::fabs(w_b)), w_b);
    }
  }
  exp_lanes(exponent_arguments, exponentials, 2U * count);

  const auto *q = input->q();
  for (std::size_t lane = 0U; lane < count; ++lane) {
    const auto i = positions[lane];
    const double l = l_values[lane];
    const double a = a_values[lane];
    const double normal_a = finish_normal_cdf(factors[lane], exponentials[lane]);
    const double normal_b = finish_normal_cdf(
        factors[count + lane], exponentials[count + lane]);
    const double normal_difference = std::signbit(factors[lane])
        ? factors[count + lane] * exponentials[count + lane] - factors[lane] * exponentials[lane]
        : normal_b - normal_a;
    const double gaussian_difference = kInverseSqrtTwoPi *
        (exponentials[lane] - exponentials[count + lane]);
    double base_pdf = 0.0;
    double base_cdf = 0.0;
    if constexpr (need_pdf) {
      base_pdf = safe_density(
          (gaussian_difference / sqrt_x[lane] + l * normal_difference) /
          (2.0 * a));
    }
    double tail_a = 0, tail_b = 0;
    if constexpr (need_cdf) {
      const double k = k_values[lane];
      tail_a = tail_factors[lane] * exponentials[lane];
      tail_b = tail_factors[count + lane] * exponentials[count + lane];
      // Normal symmetry covers negative w without taking a logarithm.
      if (std::signbit(tail_factors[lane])) {
        tail_a += std::exp(2.0 * l * (k - a));
      }
      if (std::signbit(tail_factors[count + lane])) {
        tail_b += std::exp(2.0 * l * (k + a));
      }
      const double t1 = sqrt_x[lane] * gaussian_difference;
      const double t2 = (tail_b - tail_a) / (2.0 * l);
      // Combine the normal terms before multiplying by time, so the far
      // tail does not subtract two large, nearly equal time coefficients.
      const double t4 = (x[i] * l - k + 0.5 / l) * normal_difference;
      base_cdf = clamp_probability(
          1.0 - 0.5 * (normal_a + normal_b) + (t1 + t2 + t4) / (2.0 * a));
    }
    const auto fill = exact_source_finish_base_fill<Mask>(base_pdf, base_cdf, q[i]);
    if constexpr (Score) {
      constexpr bool survival = Mask == kLeafChannelSurvival;
      input->score.add<4, Mask>(i, q[i], fill, gradient::rdm_partials(
          x[i], v[i], B[i] / s[i], 2 * a, s[i], l, sqrt_x[lane], need_pdf, survival,
          {kInverseSqrtTwoPi * exponentials[lane],
           survival ? normal_a : finish_normal_cdf(-factors[lane], exponentials[lane]), tail_a},
          {kInverseSqrtTwoPi * exponentials[count + lane],
           survival ? normal_b : finish_normal_cdf(-factors[count + lane], exponentials[count + lane]), tail_b},
          normal_difference));
    }
    source_lane_store_fill_masked<Mask>(out, i, fill);
  }
}

template <std::uint8_t Mask, bool Score = false>
inline void evaluate_rdm_leaf_batch(
    PreparedSourceLeafBatch *input,
    SourceLaneFill *out) {
  const auto impossible = exact_source_impossible_fill();
  const auto *x = input->elapsed();
  const auto *A = input->parameter(2U);
  std::size_t regular_count = 0U;
  std::size_t degenerate_begin = input->count;
  for (std::size_t i = 0U; i < input->count; ++i) {
    if (!std::isfinite(x[i]) || x[i] <= 0.0) {
      source_lane_store_fill_masked<Mask>(out, i, x[i] == std::numeric_limits<double>::infinity()
          ? exact_source_finish_base_fill<Mask>(0.0, 1.0, input->q()[i]) : impossible);
      continue;
    }
    if (A[i] < kRdmAEpsilon) {
      input->positions[--degenerate_begin] = i;
    } else {
      input->positions[regular_count++] = i;
    }
  }
  if (regular_count != 0U) {
    evaluate_rdm_regular_group<Mask, Score>(
        input, input->positions.data(), regular_count, out);
  }
  const std::size_t degenerate_count = input->count - degenerate_begin;
  if (degenerate_count != 0U) {
    evaluate_rdm_degenerate_group<Mask, Score>(
        input, input->positions.data() + degenerate_begin,
        degenerate_count, out);
  }
}

template <leaf::DistKind Kind, std::uint8_t Mask, bool Score = false>
// Keep one numerical kernel per distribution/mask rather than cloning it into
// each lane-mapping and elapsed-time caller.
[[gnu::noinline]] inline void evaluate_prepared_source_leaf_batch(
    PreparedSourceLeafBatch &input,
    SourceLaneFill *out) {
  if constexpr (Kind == leaf::DistKind::Lognormal) {
    evaluate_lognormal_leaf_batch<Mask, Score>(&input, out);
    return;
  } else if constexpr (Kind == leaf::DistKind::Exgauss) {
    evaluate_exgauss_leaf_batch<Mask, Score>(&input, out);
    return;
  } else if constexpr (Kind == leaf::DistKind::LBA) {
    evaluate_lba_leaf_batch<Mask, Score>(&input, out);
    return;
  } else if constexpr (Kind == leaf::DistKind::RDM) {
    evaluate_rdm_leaf_batch<Mask, Score>(&input, out);
    return;
  }
  const auto *elapsed = input.elapsed();
  const auto *q = input.q();
  const auto *p0 = input.parameter(0U);
  const auto *p1 = input.parameter(1U);
  if constexpr (Kind == leaf::DistKind::Normal) {
    for (std::size_t i = 0; i < input.count; ++i) {
      auto fill = exact_source_impossible_fill();
      if (elapsed[i] > 0) {
        const double lower = -p0[i] / p1[i], width = elapsed[i] / p1[i];
        const double z = lower > 0 ? lower + width : (elapsed[i] - p0[i]) / p1[i];
        // Cancel the common exponential when the truncation is in the upper tail.
        const double mass = lower > 0 ? normal_tail_factor(lower) : 0.5 * std::erfc(lower * M_SQRT1_2);
        const double e = std::exp(-0.5 * (lower > 0 ? width * (lower + z) : z * z)) / mass;
        const double survival = z > 0 ? e * normal_tail_factor(z) : 0.0;
        const double cdf = z > 0 ? 1 - survival
                                 : 0.5 * (std::erfc(-z * M_SQRT1_2) - std::erfc(-lower * M_SQRT1_2)) / mass;
        fill = exact_source_finish_base_fill<Mask>(kInverseSqrtTwoPi * e / p1[i], cdf, q[i]);
        if constexpr ((Mask & kLeafChannelSurvival) != 0U)
          if (z > 0) fill.survival = clamp_probability(q[i] + (1.0 - q[i]) * survival);
        if constexpr (Score) {
          constexpr bool pdf = Mask == kLeafChannelPdf;
          const double f = pdf ? kInverseSqrtTwoPi * e / p1[i] : z > 0 ? survival : 1 - cdf;
          const double g0 = lower > 0 ? 1 : std::exp(-0.5 * lower * lower);
          auto p = gradient::normal_partials(p1[i], lower, z, mass, g0, e, f, pdf,
                                             Mask == kLeafChannelSurvival);
          if constexpr (Mask == kLeafChannelCdf) p.value = cdf;
          input.score.add<2, Mask>(i, q[i], fill, p);
        }
      }
      source_lane_store_fill_masked<Mask>(out, i, fill);
    }
  } else if constexpr (Kind == leaf::DistKind::Gamma) {
    for (std::size_t i = 0U; i < input.count; ++i) {
      auto fill = exact_source_impossible_fill();
      const double x = elapsed[i];
      if (x > 0.0) {
        const double scale = 1.0 / p1[i];
        const double scaled = x / scale;
        constexpr bool pdf = (Mask & kLeafChannelPdf) != 0;
        constexpr bool prob = (Mask & (kLeafChannelCdf | kLeafChannelSurvival)) != 0;
        const double density = pdf || (Score && p0[i] != 0) ?
            boost::math::gamma_p_derivative(p0[i], scaled, GammaPolicy{}) : 0;
        const double cdf = prob && scale > 0 ?
            (p0[i] == 0 ? double(scaled > 0) : boost::math::gamma_p(p0[i], scaled, GammaPolicy{})) : 0;
        fill = exact_source_finish_base_fill<Mask>(pdf ? density / scale : 0, cdf, q[i]);
        if constexpr (Score) {
          constexpr bool survival = Mask == kLeafChannelSurvival;
          const double f = pdf ? density / scale : !survival ? cdf : cdf < 0.5 ? 1 - cdf :
              boost::math::gamma_q(p0[i], scaled, GammaPolicy{});
          auto p = p0[i] == 0 ? gradient::Partial{} :
              gradient::gamma_partials(x, p0[i], p1[i], scaled, density, f, pdf, survival);
          input.score.add<2, Mask>(i, q[i], fill, p);
        }
      }
      source_lane_store_fill_masked<Mask>(out, i, fill);
    }
  }
}

template <leaf::DistKind Kind>
inline void evaluate_prepared_source_leaf_batch(
    PreparedSourceLeafBatch &input,
    SourceLaneFill *out) {
  switch (out->mask) {
  case kLeafChannelPdf:
    evaluate_prepared_source_leaf_batch<Kind, kLeafChannelPdf>(input, out);
    break;
  case kLeafChannelCdf:
    evaluate_prepared_source_leaf_batch<Kind, kLeafChannelCdf>(input, out);
    break;
  case kLeafChannelSurvival:
    evaluate_prepared_source_leaf_batch<Kind, kLeafChannelSurvival>(
        input, out);
    break;
  case kLeafChannelPdf | kLeafChannelCdf:
    evaluate_prepared_source_leaf_batch<
        Kind, kLeafChannelPdf | kLeafChannelCdf>(input, out);
    break;
  case kLeafChannelPdf | kLeafChannelSurvival:
    evaluate_prepared_source_leaf_batch<
        Kind, kLeafChannelPdf | kLeafChannelSurvival>(input, out);
    break;
  case kLeafChannelCdf | kLeafChannelSurvival:
    evaluate_prepared_source_leaf_batch<
        Kind, kLeafChannelCdf | kLeafChannelSurvival>(input, out);
    break;
  case kLeafChannelAll:
    evaluate_prepared_source_leaf_batch<Kind, kLeafChannelAll>(input, out);
    break;
  default:
    break;
  }
}

} // namespace detail
} // namespace accumulatr::eval

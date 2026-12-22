#pragma once

#include <boost/math/special_functions/digamma.hpp>
#include <boost/math/special_functions/gamma.hpp>
#include "exact_source_math.hpp"

namespace accumulatr::eval::detail {

using GammaPolicy = boost::math::policies::policy<
    boost::math::policies::domain_error<boost::math::policies::ignore_error>,
    boost::math::policies::overflow_error<boost::math::policies::ignore_error>,
    boost::math::policies::underflow_error<boost::math::policies::ignore_error>,
    boost::math::policies::evaluation_error<boost::math::policies::ignore_error>,
    boost::math::policies::promote_double<false>>;

namespace gradient {

// Partials of one channel in native units. The integration time and t0
// receive opposite contributions from the elapsed-time derivative.
struct Partial {
  double value, elapsed, p[4], dq = 0;
};

inline double normal_cdf(double z, double gaussian) {
  return finish_normal_cdf(prepare_normal_cdf(z), gaussian);
}

// Differentiate the lower incomplete gamma series or the upper continued
// fraction. At integer shapes the fraction terminates before its derivative.
inline double gamma_shape(double a, double z, double psi, double density) {
  if (density == 0) return 0;
  constexpr double tol = 2e-15;
  if (z < a + 1) {
    double term = 1 / a, sum = term, harmonic = term, grad = -term * term;
    for (int i = 1; i < 100000; ++i) {
      term *= z / (a + i);
      harmonic += 1 / (a + i);
      sum += term;
      grad -= term * harmonic;
      if (term <= tol * sum) break;
    }
    return z * density * (grad + sum * (std::log(z) - psi));
  }
  double b = z + 1 - a, c = 1e100, d = 1 / b, h = d;
  double dc = 0, dd = d * d, dh = dd;
  for (int i = 1; i < 100000; ++i) {
    const double n = i * (a - i);
    b += 2;
    dd = 1 - i * d - n * dd;
    d = 1 / (b + n * d);
    dd *= d * d;
    dc = -1 + (i - n * dc / c) / c;
    c = b + n / c;
    const double step = d * c, ds = dd * c + d * dc;
    dh = dh * step + h * ds;
    h *= step;
    if (std::abs(step - 1) < tol && std::abs(ds) < tol) break;
  }
  return -z * density * (dh + h * (std::log(z) - psi));
}

// Normalize at zero once per clock. Divide out the common exponential
// in the right tail, where both survival probabilities can underflow.
struct Exgauss {
  struct Tail {
    double survival, exponential, gaussian;
  };
  double r, z0;
  Tail start;

  Tail tail(double z) const {
    const double d = z < 0 ? z : std::max(0., z - r);
    const double g = d == 0 ? 1 : std::exp(-0.5 * d * d);
    const double w = z - r;
    const double h = normal_tail_factor(std::abs(w)) * g;
    const double e = w > 0 ? 1 - h : h;
    const double n = z < 0 ? normal_cdf(-z, g) : normal_tail_factor(z) * g;
    return {n + e, e, kInverseSqrtTwoPi * g};
  }
  Exgauss(double mu, double s, double tau)
      : r(s / tau), z0(-mu / s), start(tail(z0)) {}

  Partial evaluate(double x, double s, double tau, bool pdf) const {
    const double dx = x / s, z = z0 + dx;
    const auto end = tail(z);
    const double width = std::min(dx, std::max(0., r - z0));
    const double scale = z0 > 0 ? -width * (z0 + 0.5 * width) - (dx - width) * r
        : z < 0 ? 0 : (z <= r ? -0.5 * z * z : r * (0.5 * r - z));
    const double ratio = std::exp(scale) / start.survival;
    return derivatives(s, tau, z, pdf, ratio, end);
  }

  Partial derivatives(double s, double tau, double z, bool pdf, double ratio, Tail end) const {
    const double f = pdf ? ratio * end.exponential / tau : ratio * end.survival;
    const double k = pdf ? ratio / tau : ratio;
    const double dz = k * ((pdf ? end.gaussian : 0) - r * end.exponential);
    const double dz0 = f * r * start.exponential / start.survival;
    const double dr = k * ((r - z) * end.exponential - end.gaussian)
        - f * ((r - z0) * start.exponential - start.gaussian) / start.survival;
    return {f, dz / s, {-(dz + dz0) / s, (r * dr - z * dz - z0 * dz0) / s,
                        -(r * dr + (pdf ? f : 0)) / tau}};
  }
};

struct Endpoint {
  double density, probability, tail = 0;
};

// Average over the uniform starting point. Differentiating the endpoints
// avoids differentiating nearly cancelling normal probability terms.
inline Partial lba_partials(double x, double v, double b, double a, double s, bool pdf,
                            double mass, double g, Endpoint low, Endpoint high, double diff) {
  const double p = low.density, ph = high.density;
  const double f = low.probability, fh = high.probability;
  const double norm = std::max(1e-10, mass), w = x * s;
  const double lower = pdf ? p * b / (x * w) : f;
  double value, dv, db, da;
  if (a <= 1e-10) {
    const double z = b / w - v / s;
    value = lower;
    dv = (pdf ? z * lower : p) / s;
    db = (pdf ? p * (1 - z * b / w) / x : -p) / w;
    da = 0;
  } else {
    const double upper = pdf ? ph * (b + a) / (x * w) : fh;
    value = pdf ? (v * diff + s * (p - ph)) / a
                : (w * (p - ph) + (b + a - x * v) * fh - (b - x * v) * f) / a;
    dv = pdf ? (diff + (b * p - (b + a) * ph) / w) / a : x * diff / a;
    db = (upper - lower) / a;
    da = (upper - value) / a;
  }
  if (mass > 1e-10) dv -= value * kInverseSqrtTwoPi * g / (s * norm);
  const double distance = b * db + a * da;
  return {value / norm, -(distance + (pdf ? value : 0)) / (x * norm),
          {dv / norm, db / norm, da / norm, -(v * dv + distance) / (s * norm)}};
}

inline Partial lba(double x, double v, double b, double a, double s, bool pdf) {
  const double r = v / s, g = std::exp(-0.5 * r * r);
  const double w = x * s, z = b / w - r, e = std::exp(-0.5 * z * z);
  const double l = prepare_normal_cdf(z), f = finish_normal_cdf(-l, e);
  double ph = 0, fh = 0, diff = 0;
  if (a > 1e-10) {
    const double h = z + a / w, eh = std::exp(-0.5 * h * h);
    const double u = prepare_normal_cdf(h);
    ph = kInverseSqrtTwoPi * eh;
    fh = finish_normal_cdf(-u, eh);
    diff = z > 0 ? f - fh : finish_normal_cdf(u, eh) - finish_normal_cdf(l, e);
  }
  return lba_partials(x, v, b, a, s, pdf, normal_cdf(r, g), g,
                      {kInverseSqrtTwoPi * e, f}, {ph, fh}, diff);
}

inline Partial rdm_partials(double x, double v, double a, double w, double s,
                            double l, double u, bool pdf, bool survival,
                            Endpoint low, Endpoint high, double diff) {
  const auto [p, na, ta] = low;
  const auto [ph, nb, tb] = high;
  const double b = a + w;
  const double lower = pdf ? a * p / (x * u) : survival ? na - ta : na + ta;
  double value, dl, da, dw, density;
  if (w == 0) {
    const double z = (a - l * x) / u;
    value = lower;
    density = a * p / (x * u);
    dl = pdf ? (a - l * x) * lower : (survival ? -2 : 2) * a * ta;
    da = pdf ? (1 - z * a / u) * p / (x * u) : (survival ? -2 : 2) * (l * ta - p / u);
    dw = 0;
  } else {
    const double d = (p - ph) / u + l * diff;
    density = d / w;
    if (pdf) {
      value = density;
      dl = (diff + (a * p - b * ph) / u) / w;
      da = (b * ph / (x * u) - lower) / w;
    } else {
      const double upper = survival ? nb - tb : nb + tb;
      const double integrated_tail = (tb - ta + diff) / (2 * l);
      value = survival ? (b * nb - a * na - x * d - integrated_tail) / w
                       : (x * d + b * nb - a * na + integrated_tail) / w;
      dl = (b * tb - a * ta + x * d - integrated_tail) / (w * l);
      if (survival) dl = -dl;
      da = (upper - lower) / w;
    }
    dw = (lower - value) / w + da;
  }
  const double distance = a * da + w * dw;
  // A survival close to one loses precision in the scaling identity at x = 0.
  const double dx = pdf ? (l * dl - distance - 2 * value) / (2 * x) :
      survival ? -density : density;
  if (std::abs(v / s) < kRdmLEpsilon) dl = 0;
  return {value, dx, {dl / s, da / s, dw / s, -(l * dl + distance) / s}};
}

inline Partial rdm(double x, double v, double B, double A, double s, bool pdf, bool survival) {
  const double l = rdm_clamp_drift(v / s), a = B / s, w = A / s, b = a + w;
  const double u = std::sqrt(x), z = (a - l * x) / u;
  const double e = std::exp(-0.5 * z * z), p = kInverseSqrtTwoPi * e;
  auto tail = [&](double d, double gaussian) {
    const double t = (d + l * x) / u, h = normal_tail_factor(std::abs(t)) * gaussian;
    return t < 0 ? std::exp(2 * l * d) - h : h;
  };
  const double left = prepare_normal_cdf(z);
  const double na = finish_normal_cdf(survival ? left : -left, e);
  const double ta = pdf ? 0 : tail(a, e);
  double ph = 0, nb = 0, tb = 0, diff = 0;
  if (A >= kRdmAEpsilon) {
    const double h = (b - l * x) / u, eh = std::exp(-0.5 * h * h);
    ph = kInverseSqrtTwoPi * eh;
    const double right = prepare_normal_cdf(h);
    nb = finish_normal_cdf(survival ? right : -right, eh);
    if (!pdf) tb = tail(b, eh);
    diff = z > 0 ? finish_normal_cdf(-left, e) - finish_normal_cdf(-right, eh)
                 : finish_normal_cdf(right, eh) - finish_normal_cdf(left, e);
  }
  return rdm_partials(x, v, a, A < kRdmAEpsilon ? 0 : w, s, l, u, pdf, survival,
                      {p, na, ta}, {ph, nb, tb}, diff);
}

inline Partial complement(Partial p) {
  p.value = 1 - p.value;
  p.elapsed = -p.elapsed;
  for (auto &d : p.p) d = -d;
  return p;
}

inline Partial lognormal_partials(double x, double b, double z, double g,
                                  double probability, bool pdf, bool survival) {
  const double p = g * kInverseSqrtTwoPi;
  if (!pdf) {
    const double d = (survival ? p : -p) / b;
    return {probability, -d / x, {d, z * d}};
  }
  const double f = p / (x * b);
  return {f, -(1 + z / b) * f / x, {z * f / b, (z * z - 1) * f / b}};
}

inline Partial normal_partials(double s, double l, double z, double mass, double g0,
                               double g, double f, bool pdf, bool survival) {
  const double dz = (pdf ? -z * f : -kInverseSqrtTwoPi * g) / s;
  const double dl = f * kInverseSqrtTwoPi * (l > 0 ? 1 : g0) / (mass * s);
  Partial p{f, dz, {-dz - dl, -z * dz - l * dl - (pdf ? f / s : 0)}};
  return pdf || survival ? p : complement(p);
}

inline Partial gamma_partials(double x, double shape, double rate, double z, double density,
                              double value, bool pdf, bool survival) {
  const double psi = boost::math::digamma(shape, GammaPolicy{});
  if (pdf) return {value, value * ((shape - 1) / x - rate),
                   {value * (std::log(z) - psi), density * (shape - z)}};
  const double da = gamma_shape(shape, z, psi, density);
  const double d = survival ? -density : density;
  return {value, rate * d, {survival ? -da : da, x * d}};
}

inline Partial partials(leaf::DistKind kind, double x, const double *params, int stride, bool pdf, bool survival) {
  const double a = params[0], b = params[stride];
  using D = leaf::DistKind;
  switch (kind) {
  case D::Lognormal: {
    const double z = (std::log(x) - a) / b, g = std::exp(-0.5 * z * z);
    return lognormal_partials(x, b, z, g, pdf ? 0 : normal_cdf(survival ? -z : z, g), pdf, survival);
  }
  case D::Normal: {
    const double l = -a / b, z = (x - a) / b;
    const double g0 = std::exp(-0.5 * l * l);
    const double mass = l > 0 ? normal_tail_factor(l) : normal_cdf(-l, g0);
    const double g = std::exp(-0.5 * (l > 0 ? (x / b) * (z + l) : z * z)) / mass;
    const double f = pdf ? kInverseSqrtTwoPi * g / b : z > 0 ?
        g * normal_tail_factor(z) : normal_cdf(-z, g * mass) / mass;
    auto result = normal_partials(b, l, z, mass, g0, g, f, pdf, survival);
    if (!pdf && !survival && z < 0)
      result.value = (normal_cdf(z, g * mass) - normal_cdf(l, g0)) / mass;
    return result;
  }
  case D::Gamma: {
    const double z = x * b;
    if (a == 0) return {};
    const double p = boost::math::gamma_p_derivative(a, z, GammaPolicy{});
    const double f = pdf ? b * p : survival ? boost::math::gamma_q(a, z, GammaPolicy{})
                                            : boost::math::gamma_p(a, z, GammaPolicy{});
    return gamma_partials(x, a, b, z, p, f, pdf, survival);
  }
  case D::Exgauss: {
    const double tau = params[2 * stride];
    auto out = Exgauss(a, b, tau).evaluate(x, b, tau, pdf);
    return pdf || survival ? out : complement(out);
  }
  case D::LBA: {
    auto out = lba(x, a, b, params[2 * stride], params[3 * stride], pdf);
    return survival ? complement(out) : out;
  }
  case D::RDM: return rdm(x, a, b, params[2 * stride], params[3 * stride], pdf, survival);
  }
  return {};
}

} // namespace gradient
} // namespace accumulatr::eval::detail

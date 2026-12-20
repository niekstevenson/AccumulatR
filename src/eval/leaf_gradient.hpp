#pragma once

#include <boost/math/special_functions/digamma.hpp>
#include "exact_source_leaf_batch.hpp"

namespace accumulatr::eval::detail::gradient {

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

inline Partial exgauss(double x, double mu, double s, double tau, bool pdf) {
  const double r = s / tau, z0 = -mu / s, dx = x / s, z = z0 + dx;
  // Divide both the survival and its derivatives by S(0). For positive z0
  // cancel the common exponential scale before forming the ratios.
  auto tail = [r](double u) {
    if (u >= 0) return scaled_exgauss_tail(u, r);
    const double g = std::exp(-0.5 * u * u);
    return ExgaussTail{normal_cdf(-u, g), g * normal_tail_factor(r - u)};
  };
  const auto start = tail(z0), end = tail(z);
  const double width = std::min(dx, std::max(0., r - z0));
  const double scale = z0 > 0 ? -width * (z0 + 0.5 * width) - (dx - width) * r
      : z < 0 ? 0 : (z <= r ? -0.5 * z * z : r * (0.5 * r - z));
  const double ratio = std::exp(scale) / start.total();
  const double f = pdf ? ratio * end.exponential / tau : ratio * end.total();
  auto phi = [r](double u) {
    const double d = u < 0 ? u : std::max(0., u - r);
    return kInverseSqrtTwoPi * std::exp(-0.5 * d * d);
  };
  const double g = phi(z), g0 = phi(z0);
  const double k = pdf ? ratio / tau : ratio;
  const double dz = k * ((pdf ? g : 0) - r * end.exponential);
  const double dz0 = f * r * start.exponential / start.total();
  const double dr = k * ((r - z) * end.exponential - g)
      - f * ((r - z0) * start.exponential - g0) / start.total();
  return {f, dz / s, {-(dz + dz0) / s, (r * dr - z * dz - z0 * dz0) / s,
                      -(r * dr + (pdf ? f : 0)) / tau}};
}

// Average over the uniform starting point. Differentiating the endpoints
// avoids differentiating nearly cancelling normal probability terms.
inline Partial lba(double x, double v, double b, double a, double s, bool pdf) {
  const double r = v / s, g = std::exp(-0.5 * r * r);
  const double mass = normal_cdf(r, g), norm = std::max(1e-10, mass);
  const double w = x * s, z = b / w - r, e = std::exp(-0.5 * z * z);
  const double p = kInverseSqrtTwoPi * e, f = normal_cdf(-z, e);
  const double lower = pdf ? p * b / (x * w) : f;
  double value, dv, db, da;
  if (a <= 1e-10) {
    value = lower;
    dv = (pdf ? z * lower : p) / s;
    db = (pdf ? p * (1 - z * b / w) / x : -p) / w;
    da = 0;
  } else {
    const double h = z + a / w, eh = std::exp(-0.5 * h * h);
    const double ph = kInverseSqrtTwoPi * eh, fh = normal_cdf(-h, eh);
    const double diff = z > 0 ? f - fh : normal_cdf(h, eh) - normal_cdf(z, e);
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

inline Partial rdm(double x, double v, double B, double A, double s, bool pdf, bool survival) {
  const double l = rdm_clamp_drift(v / s), a = B / s, w = A / s, b = a + w;
  const double u = std::sqrt(x), z = (a - l * x) / u;
  const double e = std::exp(-0.5 * z * z), p = kInverseSqrtTwoPi * e;
  auto tail = [&](double d, double gaussian) {
    const double t = (d + l * x) / u, h = normal_tail_factor(std::abs(t)) * gaussian;
    return t < 0 ? std::exp(2 * l * d) - h : h;
  };
  const double ta = pdf ? 0 : tail(a, e);
  const double lower = pdf ? a * p / (x * u) : survival ? normal_cdf(z, e) - ta : normal_cdf(-z, e) + ta;
  double value, dl, da, dw, density;
  if (A < kRdmAEpsilon) {
    value = lower;
    density = a * p / (x * u);
    dl = pdf ? (a - l * x) * lower : (survival ? -2 : 2) * a * ta;
    da = pdf ? (1 - z * a / u) * p / (x * u) : (survival ? -2 : 2) * (l * ta - p / u);
    dw = 0;
  } else {
    const double h = (b - l * x) / u, eh = std::exp(-0.5 * h * h);
    const double ph = kInverseSqrtTwoPi * eh;
    const double diff = z > 0 ? normal_cdf(-z, e) - normal_cdf(-h, eh)
                              : normal_cdf(h, eh) - normal_cdf(z, e);
    const double d = (p - ph) / u + l * diff;
    density = d / w;
    if (pdf) {
      value = density;
      dl = (diff + (a * p - b * ph) / u) / w;
      da = (b * ph / (x * u) - lower) / w;
    } else {
      const double tb = tail(b, eh), upper = survival ? normal_cdf(h, eh) - tb : normal_cdf(-h, eh) + tb;
      const double integrated_tail = (tb - ta + diff) / (2 * l);
      value = survival ? (b * normal_cdf(h, eh) - a * normal_cdf(z, e) - x * d - integrated_tail) / w
                       : (x * d + b * normal_cdf(-h, eh) - a * normal_cdf(-z, e) + integrated_tail) / w;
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
  if (l != v / s) dl = 0;
  return {value, dx, {dl / s, da / s, dw / s, -(l * dl + distance) / s}};
}

inline Partial complement(Partial p) {
  p.value = 1 - p.value;
  p.elapsed = -p.elapsed;
  for (auto &d : p.p) d = -d;
  return p;
}

inline Partial partials(leaf::DistKind kind, double x, const double *params, int stride, bool pdf, bool survival) {
  const double a = params[0], b = params[stride];
  using D = leaf::DistKind;
  switch (kind) {
  case D::Lognormal: {
    const double z = (std::log(x) - a) / b, g = std::exp(-0.5 * z * z);
    const double p = g * kInverseSqrtTwoPi;
    if (!pdf) {
      const double d = (survival ? p : -p) / b;
      return {normal_cdf(survival ? -z : z, g), -d / x, {d, z * d}};
    }
    const double f = p / (x * b);
    return {f, -(1 + z / b) * f / x, {z * f / b, (z * z - 1) * f / b}};
  }
  case D::Normal: {
    const double l = -a / b, z = (x - a) / b;
    const double g0 = std::exp(-0.5 * l * l);
    const double mass = l > 0 ? normal_tail_factor(l) : normal_cdf(-l, g0);
    const double g = std::exp(-0.5 * (l > 0 ? (x / b) * (z + l) : z * z)) / mass;
    const double f = pdf ? kInverseSqrtTwoPi * g / b : z > 0 ?
        g * normal_tail_factor(z) : normal_cdf(-z, g * mass) / mass;
    const double dz = (pdf ? -z * f : -kInverseSqrtTwoPi * g) / b;
    const double dl = f * kInverseSqrtTwoPi * (l > 0 ? 1 : g0) / (mass * b);
    Partial result{f, dz, {-dz - dl, -z * dz - l * dl - (pdf ? f / b : 0)}};
    if (pdf || survival) return result;
    result = complement(result);
    if (z < 0) result.value = (normal_cdf(z, g * mass) - normal_cdf(l, g0)) / mass;
    return result;
  }
  case D::Gamma: {
    const double z = x * b;
    if (a == 0) return {};
    const double p = boost::math::gamma_p_derivative(a, z, GammaPolicy{});
    const double psi = boost::math::digamma(a, GammaPolicy{});
    if (pdf) return {b * p, b * p * ((a - 1) / x - b),
                     {b * p * (std::log(z) - psi), p * (a - z)}};
    const auto da = gamma_shape(a, z, psi, p);
    if (survival) return {boost::math::gamma_q(a, z, GammaPolicy{}), -b * p, {-da, -x * p}};
    return {boost::math::gamma_p(a, z, GammaPolicy{}), b * p, {da, x * p}};
  }
  case D::Exgauss: {
    auto out = exgauss(x, a, b, params[2 * stride], pdf);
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

} // namespace accumulatr::eval::detail::gradient

//  Copyright 2026 Nick Thompson
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)
//
// Kullback-Leibler divergences KL(P || Q) written as sums of non-negative terms, so that the
// result is accurate, and never negative, when P is close to Q. The textbook closed forms
// subtract terms of first order in the difference of the parameters to get a result of second order.
//
// Most of the identities are from Z. Yang et al., "The KL Divergence Is Never Negative, Except in
// PyTorch", arXiv:2611.30835. The beta divergence is the integral of the Hessian of the log-partition
// function along the segment from P to Q, arranged so that the integrand is a sum of squares.

#ifndef BOOST_MATH_DISTRIBUTIONS_KULLBACK_LEIBLER_DIVERGENCE_HPP
#define BOOST_MATH_DISTRIBUTIONS_KULLBACK_LEIBLER_DIVERGENCE_HPP

#include <boost/math/tools/config.hpp>
#include <boost/math/tools/compensated_arithmetic.hpp>
#include <boost/math/tools/precision.hpp>
#include <boost/math/tools/promotion.hpp>
#include <boost/math/constants/constants.hpp>
#include <boost/math/policies/error_handling.hpp>
#include <boost/math/quadrature/gauss.hpp>
#include <boost/math/quadrature/tanh_sinh.hpp>
#include <boost/math/special_functions/bernoulli.hpp>
#include <boost/math/special_functions/expm1.hpp>
#include <boost/math/special_functions/factorials.hpp>
#include <boost/math/special_functions/fpclassify.hpp>
#include <boost/math/special_functions/gamma.hpp>
#include <boost/math/special_functions/log1p.hpp>
#include <boost/math/special_functions/zeta.hpp>
#include <boost/math/distributions/bernoulli.hpp>
#include <boost/math/distributions/beta.hpp>
#include <boost/math/distributions/binomial.hpp>
#include <boost/math/distributions/categorical.hpp>
#include <boost/math/distributions/cauchy.hpp>
#include <boost/math/distributions/chi_squared.hpp>
#include <boost/math/distributions/continuous_bernoulli.hpp>
#include <boost/math/distributions/dirichlet.hpp>
#include <boost/math/distributions/exponential.hpp>
#include <boost/math/distributions/extreme_value.hpp>
#include <boost/math/distributions/gamma.hpp>
#include <boost/math/distributions/geometric.hpp>
#include <boost/math/distributions/inverse_gamma.hpp>
#include <boost/math/distributions/laplace.hpp>
#include <boost/math/distributions/lognormal.hpp>
#include <boost/math/distributions/multivariate_normal.hpp>
#include <boost/math/distributions/normal.hpp>
#include <boost/math/distributions/pareto.hpp>
#include <boost/math/distributions/poisson.hpp>
#include <boost/math/distributions/rayleigh.hpp>
#include <boost/math/distributions/uniform.hpp>
#ifndef BOOST_MATH_BUILD_MODULE
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <type_traits>
#include <vector>
#endif

BOOST_MATH_NAMESPACE_BEGIN
namespace detail {

template <class T, class Policy>
inline T kl_infinite(const char* function, const Policy& pol)
{
   return policies::raise_overflow_error<T>(function, "The divergence is infinite: P is not absolutely continuous with respect to Q.", pol);
}

// phi(x) = x - log(1 + x) >= 0, for x > -1, where ratio = 1 + x has been computed without the addition.
template <class T, class Policy>
inline T kl_phi(T x, T ratio, const Policy& pol)
{
   BOOST_MATH_STD_USING
   return x < -0.75 ? T(x - log(ratio)) : T(-BOOST_MATH_NAMESPACE::log1pmx(x, pol));
}

// phi(to / from - 1).
template <class T, class Policy>
inline T kl_phi_of_ratio(T from, T to, const Policy& pol)
{
   return kl_phi(T((to - from) / from), T(to / from), pol);
}

// log(1 + x), where ratio = 1 + x has been computed without the addition.
template <class T, class Policy>
inline T kl_log(T x, T ratio, const Policy& pol)
{
   BOOST_MATH_STD_USING
   return x < -0.5 ? T(log(ratio)) : BOOST_MATH_NAMESPACE::log1p(x, pol);
}

// log(to / from).
template <class T, class Policy>
inline T kl_log_ratio(T from, T to, const Policy& pol)
{
   return kl_log(T((to - from) / from), T(to / from), pol);
}

// exp(y) - 1 - y >= 0.
template <class T, class Policy>
inline T kl_xi(T y, const Policy& pol)
{
   BOOST_MATH_STD_USING
   if (fabs(y) > 1)
      return BOOST_MATH_NAMESPACE::expm1(y, pol) - y;
   T term = y * y / 2, sum = term;
   for (int k = 3; fabs(term) > tools::epsilon<T>() * sum; ++k)
   {
      term *= y / k;
      sum += term;
   }
   return sum;
}

// Derivatives of the Stirling remainders, for t > 0, as sums of terms of one sign each:
//   order 0: w''(t) = trigamma(t) - 1/t - 1/(2 t^2),  w(t) = lgamma(t) - (t - 1/2) log(t) + t
//   order 1: v''(t) = trigamma(t) - 1/t,              v(t) = lgamma(t) - t log(t) + t
//   order 2: d/dt (t v''(t)) = v''(t) + t v'''(t)
// The argument is shifted up by the recurrence until the asymptotic series converges.
template <class T, class Policy>
inline T kl_stirling(T t, int order, const Policy& pol)
{
   BOOST_MATH_STD_USING
   if (!(t > 0) || !(BOOST_MATH_NAMESPACE::isfinite)(t))
      return std::numeric_limits<T>::quiet_NaN();  // the parameter of a distribution that is not valid
   const T threshold = (std::max)(T(10), T(T(policies::digits<T, Policy>()) / 5));
   T sum = 0, y = t;
   for (; y < threshold; y += 1)
   {
      const T y1 = y + 1;
      if (order == 0)
         sum += 1 / (2 * y * y * y1 * y1);
      else if (order == 1)
         sum += 1 / (y * y * y1);
      else
         sum += (y * y1 - t * (3 * y + 2)) / (y * y * y * y1 * y1);
   }
   // trigamma(y) - 1/y ~ 1/(2 y^2) + sum_j B_2j / y^(2j+1):
   const T y2 = 1 / (y * y);
   T power = 1 / y, tail = 0;
   if (order == 1)
      tail = y2 / 2;
   else if (order == 2)
      tail = y2 / 2 - t * y2 / y;
   for (unsigned j = 1; j <= max_bernoulli_b2n<T>::value; ++j)
   {
      power *= y2;
      const T b = bernoulli_b2n<T>(static_cast<int>(j), pol) * power;
      const T term = order == 2 ? T(b * (1 - t * (2 * j + 1) / y)) : b;
      tail += term;
      if (fabs(b) * (2 * j + 2) <= tools::epsilon<T>() * fabs(tail))  // also when the terms underflow
         break;
   }
   return sum + tail;
}

// The order of the Gauss-Legendre rule grows with the precision, so that the panels need not narrow much.
template <class T>
struct kl_gauss_points : public std::integral_constant<unsigned, (std::numeric_limits<T>::is_specialized && std::numeric_limits<T>::digits <= 64 ? 15 : 30)> {};

// The integral over u in [0, 1] of f(u, v), v = 1 - u, where f has singularities where one of the positive
// quantities from[i] v + to[i] u vanishes: Gauss-Legendre panels on which none of them changes by more
// than a ratio fixed by the precision. Each half is measured from its own end, so that u and v are both accurate.
template <class T, class F>
inline T kl_segment_integral(F f, const T* from, const T* to, std::size_t n)
{
   BOOST_MATH_STD_USING
   constexpr unsigned points = kl_gauss_points<T>::value;
   for (std::size_t i = 0; i < n; ++i)
      if (!(from[i] > 0 && to[i] > 0) || !(BOOST_MATH_NAMESPACE::isfinite)(from[i]) || !(BOOST_MATH_NAMESPACE::isfinite)(to[i]))
         return std::numeric_limits<T>::quiet_NaN();  // the parameters of a distribution that is not valid
   const T d = (std::max)(T(3), T(pow(T(2), T(tools::digits<T>()) / (2 * points))));
   const T ratio = (d + 1) / (d - 1), half = T(1) / 2;
   T result = 0;
   for (int end = 0; end < 2; ++end)
   {
      std::vector<T> breaks = { T(0), half };
      for (std::size_t i = 0; i < n; ++i)
      {
         const T here = end ? to[i] : from[i], there = end ? from[i] : to[i];
         for (T x = (std::min)(here, there) * ratio; x < (std::max)(here, there); x *= ratio)
         {
            const T at = (x - here) / (there - here);
            if (at < half)
               breaks.push_back(at);
         }
      }
      std::sort(breaks.begin(), breaks.end());
      auto g = [&f, end](T t) { return end ? f(T(1 - t), t) : f(t, T(1 - t)); };
      for (std::size_t i = 1; i < breaks.size(); ++i)
         if (breaks[i] > breaks[i - 1])
            result += quadrature::gauss<T, points>::integrate(g, breaks[i - 1], breaks[i]);
   }
   return result;
}

// The Bregman divergence w(x) - w(y) - w'(y) (x - y) >= 0 of w(t) = lgamma(t) - (t - 1/2) log(t) + t.
template <class T, class Policy>
inline T kl_bregman_stirling(T x, T y, const Policy& pol)
{
   if (x == y)
      return 0;
   const T delta = x - y;
   return delta * delta * kl_segment_integral([&](T u, T v) { return T(v * kl_stirling(T(y * v + x * u), 0, pol)); }, &y, &x, 1);
}

// omega(x) - omega(x + h) >= 0 for omega(t) = t (trigamma(t) - 1/t), which decreases; x, h > 0.
template <class T, class Policy>
inline T kl_omega_difference(T x, T h, const Policy& pol)
{
   const T top = x + h;
   if (h > x)
      return x * kl_stirling(x, 1, pol) - top * kl_stirling(top, 1, pol);
   return -h * kl_segment_integral([&](T u, T v) { return kl_stirling(T(x * v + top * u), 2, pol); }, &x, &top, 1);
}

// digamma(to) - digamma(from) - log(to / from): the integral of trigamma(t) - 1/t, which is positive.
template <class T, class Policy>
inline T kl_digamma_difference(T from, T to, const Policy& pol)
{
   if (from == to)
      return 0;
   return (to - from) * kl_segment_integral([&](T u, T v) { return kl_stirling(T(from * v + to * u), 1, pol); }, &from, &to, 1);
}

// KL(Bernoulli(p) || Bernoulli(q)).
template <class T, class Policy>
inline T kl_bernoulli(T p, T q, const char* function, const Policy& pol)
{
   if (p == q)
      return 0;
   if (q <= 0 || q >= 1)
      return kl_infinite<T>(function, pol);
   const T d = q - p;
   T result = 0;
   if (p > 0 && (BOOST_MATH_NAMESPACE::isfinite)(T(d / p)))
      result += p * kl_phi(T(d / p), T(q / p), pol);
   else
      result += q;  // the limit as p -> 0, also for a p so small that q / p overflows
   if (p < 1)
      result += (1 - p) * kl_phi(T(-d / (1 - p)), T((1 - q) / (1 - p)), pol);
   else
      result += 1 - q;
   return result;
}

template <class T, class Policy>
inline T kl_normal(T mean_p, T sd_p, T mean_q, T sd_q, const Policy& pol)
{
   const T e = (sd_p - sd_q) / sd_q, w = (mean_p - mean_q) / sd_q;
   return kl_phi(e, T(sd_p / sd_q), pol) + e * e / 2 + w * w / 2;
}

// Gamma distributions with shapes a and scales s.
template <class T, class Policy>
inline T kl_gamma(T a_p, T s_p, T a_q, T s_q, const Policy& pol)
{
   // z = (mean of P) / (mean of Q) - 1:
   const T z = difference_of_products(a_p, s_p, a_q, s_q) / (a_q * s_q);
   return a_q * kl_phi(z, T((a_p / a_q) * (s_p / s_q)), pol) + kl_phi_of_ratio(a_p, a_q, pol) / 2 + kl_bregman_stirling(a_q, a_p, pol);
}

// Its derivatives with respect to a_p, s_p, a_q and s_q, in that order: each a sum of terms that vanish with P - Q.
template <class T, class Policy>
inline void kl_gamma_gradient(T a_p, T s_p, T a_q, T s_q, T* g, const Policy& pol)
{
   const T excess = difference_of_products(a_p, s_p, a_q, s_q);  // of the mean of P over that of Q
   g[0] = excess / (a_p * s_q) + (a_p - a_q) * kl_stirling(a_p, 1, pol);  // (a_p - a_q) trigamma(a_p) + (s_p - s_q) / s_q
   g[1] = excess / (s_p * s_q);
   g[2] = kl_log(T(-excess / (a_p * s_p)), T((a_q / a_p) * (s_q / s_p)), pol) + kl_digamma_difference(a_p, a_q, pol);
   g[3] = -excess / (s_q * s_q);
}

// Dirichlet distributions with concentrations a and c. The divergence is the integral, along the segment from a to c,
// of the second derivative of the log-partition function sum_j lgamma(x_j) - lgamma(sum_j x_j) in that direction.
// With trigamma(x) = (1 + omega(x)) / x that quadratic form in d = c - a is, at x with sum s,
//    (1 + omega(s)) sum_j N_j^2 / (x_j s^2) + sum_j d_j^2 (omega(x_j) - omega(s)) / x_j,
// where N_j = c_j sum(a) - a_j sum(c) is constant along the segment. Every term is non-negative.
// The gradients are arranged likewise: that with respect to a is minus the form's matrix at a applied to d, and that
// with respect to c_j is digamma(c_j) - digamma(a_j) - digamma(sum(c)) + digamma(sum(a)),
//    log(1 + N_j / (a_j sum(c))) + integral of d_j (omega(x_j) - omega(s)) / x_j + omega(s) N_j / (x_j s).
template <class T, class Policy>
inline T kl_dirichlet(const std::vector<T>& a, const std::vector<T>& c, const Policy& pol, T* gradient_a = nullptr, T* gradient_c = nullptr)
{
   const std::size_t n = a.size();
   compensated_sum<T> sum_a, sum_c;
   for (std::size_t j = 0; j < n; ++j)
   {
      sum_a.add(a[j]);
      sum_c.add(c[j]);
   }
   // The sums as double words:
   const T sa = sum_a.value(), sc = sum_c.value(), sa_lo = (sum_a.sum - sa) + sum_a.comp, sc_lo = (sum_c.sum - sc) + sum_c.comp;
   std::vector<T> cross(n), x(n);
   bool equal = true;
   for (std::size_t j = 0; j < n; ++j)
   {
      cross[j] = difference_of_products(c[j], sa, a[j], sc) + difference_of_products(c[j], sa_lo, a[j], sc_lo);
      equal = equal && a[j] == c[j];
   }
   for (std::size_t j = 0; j < n && (gradient_a || gradient_c); ++j)
   {
      const T d = c[j] - a[j], rest_a = (sa - a[j]) + sa_lo, rest_c = (sc - c[j]) + sc_lo;
      if (gradient_a)
         gradient_a[j] = equal ? T(0) : T(-(cross[j] / a[j]) * (1 / sa + kl_stirling(sa, 1, pol)) - (d / a[j]) * kl_omega_difference(a[j], rest_a, pol));
      if (gradient_c)
      {
         const T from[] = { a[j], sa }, to[] = { c[j], sc };
         gradient_c[j] = equal ? T(0) : T(kl_log(T(cross[j] / (a[j] * sc)), T((c[j] / a[j]) * (sa / sc)), pol) + kl_segment_integral([&](T u, T v) {
            const T xj = a[j] * v + c[j] * u;
            return T((d / xj) * kl_omega_difference(xj, T(rest_a * v + rest_c * u), pol) + kl_stirling(T(sa * v + sc * u), 1, pol) * (cross[j] / xj));
         }, from, to, 2));
      }
   }
   if (equal)
      return 0;
   return kl_segment_integral([&](T u, T v) {
      compensated_sum<T> sum_x;
      for (std::size_t j = 0; j < n; ++j)
      {
         x[j] = a[j] * v + c[j] * u;
         sum_x.add(x[j]);
      }
      const T s = sum_x.value(), s_lo = (sum_x.sum - s) + sum_x.comp, scale = (1 + s * kl_stirling(s, 1, pol)) / s;
      T form = 0;
      for (std::size_t j = 0; j < n; ++j)
      {
         const T d = c[j] - a[j];
         form += scale * (cross[j] / x[j]) * (cross[j] / s);
         if (d != 0)
            form += d * (d / x[j]) * kl_omega_difference(x[j], T((s - x[j]) + s_lo), pol);
      }
      return T(v * form);
   }, a.data(), c.data(), n);
}

} // namespace detail

// Gradients are written through pointers, either of which may be null: gradient_p receives the derivatives with
// respect to the parameters of P, in the order of its constructor's arguments, and gradient_q those of Q.
template <class RealType, class Policy>
inline RealType kullback_leibler_divergence(const exponential_distribution<RealType, Policy>& p, const exponential_distribution<RealType, Policy>& q,
      typename exponential_distribution<RealType, Policy>::value_type* gradient_p = nullptr, typename exponential_distribution<RealType, Policy>::value_type* gradient_q = nullptr)
{
   const RealType d = q.lambda() - p.lambda();
   if (gradient_p)
      *gradient_p = -d / (p.lambda() * p.lambda());
   if (gradient_q)
      *gradient_q = d / (p.lambda() * q.lambda());
   return detail::kl_phi_of_ratio(p.lambda(), q.lambda(), Policy());
}

template <class RealType, class Policy>
inline RealType kullback_leibler_divergence(const poisson_distribution<RealType, Policy>& p, const poisson_distribution<RealType, Policy>& q,
      typename poisson_distribution<RealType, Policy>::value_type* gradient_p = nullptr, typename poisson_distribution<RealType, Policy>::value_type* gradient_q = nullptr)
{
   if (gradient_p)
      *gradient_p = detail::kl_log_ratio(q.mean(), p.mean(), Policy());
   if (gradient_q)
      *gradient_q = (q.mean() - p.mean()) / q.mean();
   return p.mean() * detail::kl_phi_of_ratio(p.mean(), q.mean(), Policy());
}

// (mean, standard deviation).
template <class RealType, class Policy>
inline RealType kullback_leibler_divergence(const normal_distribution<RealType, Policy>& p, const normal_distribution<RealType, Policy>& q,
      typename normal_distribution<RealType, Policy>::value_type* gradient_p = nullptr, typename normal_distribution<RealType, Policy>::value_type* gradient_q = nullptr)
{
   const RealType sp = p.standard_deviation(), sq = q.standard_deviation(), e = (sp - sq) / sq, w = (p.mean() - q.mean()) / sq;
   if (gradient_p)
   {
      gradient_p[0] = w / sq;
      gradient_p[1] = e * (sp + sq) / (sp * sq);  // (r - 1 / r) / sq, r = sp / sq
   }
   if (gradient_q)
   {
      gradient_q[0] = -w / sq;
      gradient_q[1] = -(e * (2 + e) + w * w) / sq;
   }
   return detail::kl_normal(p.mean(), sp, q.mean(), sq, Policy());
}

template <class RealType, class Policy>
inline RealType kullback_leibler_divergence(const lognormal_distribution<RealType, Policy>& p, const lognormal_distribution<RealType, Policy>& q)
{
   return detail::kl_normal(p.location(), p.scale(), q.location(), q.scale(), Policy());
}

// (location, scale).
template <class RealType, class Policy>
inline RealType kullback_leibler_divergence(const laplace_distribution<RealType, Policy>& p, const laplace_distribution<RealType, Policy>& q,
      typename laplace_distribution<RealType, Policy>::value_type* gradient_p = nullptr, typename laplace_distribution<RealType, Policy>::value_type* gradient_q = nullptr)
{
   BOOST_MATH_STD_USING
   const RealType a = p.scale(), b = q.scale(), t = fabs(p.location() - q.location()) / a;
   if (gradient_p || gradient_q)
   {
      // 1 - exp(-t), with the sign of the difference of the locations, over b:
      const RealType slope = (p.location() < q.location() ? 1 : -1) * BOOST_MATH_NAMESPACE::expm1(RealType(-t), Policy()) / b;
      if (gradient_p)
      {
         gradient_p[0] = slope;
         // 1 - (1 + t) exp(-t) = exp(-t) (exp(t) - 1 - t) >= 0:
         gradient_p[1] = (a - b) / (a * b) - (t > 1 ? RealType(1 - (1 + t) * exp(-t)) : RealType(exp(-t) * detail::kl_xi(t, Policy()))) / b;
      }
      if (gradient_q)
      {
         gradient_q[0] = -slope;
         gradient_q[1] = ((b - a) - a * detail::kl_xi(RealType(-t), Policy())) / (b * b);
      }
   }
   return detail::kl_phi_of_ratio(b, a, Policy()) + (a / b) * detail::kl_xi(RealType(-t), Policy());
}

// (location, scale).
template <class RealType, class Policy>
inline RealType kullback_leibler_divergence(const cauchy_distribution<RealType, Policy>& p, const cauchy_distribution<RealType, Policy>& q,
      typename cauchy_distribution<RealType, Policy>::value_type* gradient_p = nullptr, typename cauchy_distribution<RealType, Policy>::value_type* gradient_q = nullptr)
{
   const RealType ds = p.scale() - q.scale(), dx = p.location() - q.location();
   // The divergence is log(norm / (4 scale_p scale_q)):
   const RealType sum = p.scale() + q.scale(), norm = sum * sum + dx * dx;
   if (gradient_p)
   {
      gradient_p[0] = 2 * dx / norm;
      gradient_p[1] = (ds * sum - dx * dx) / (p.scale() * norm);
   }
   if (gradient_q)
   {
      gradient_q[0] = -2 * dx / norm;
      gradient_q[1] = -(ds * sum + dx * dx) / (q.scale() * norm);
   }
   return BOOST_MATH_NAMESPACE::log1p(RealType((ds * ds + dx * dx) / (4 * p.scale() * q.scale())), Policy());
}

template <class RealType, class Policy>
inline RealType kullback_leibler_divergence(const uniform_distribution<RealType, Policy>& p, const uniform_distribution<RealType, Policy>& q)
{
   const RealType above = q.upper() - p.upper(), below = p.lower() - q.lower();
   if (above < 0 || below < 0)
      return detail::kl_infinite<RealType>("boost::math::kullback_leibler_divergence(const uniform_distribution<%1%>&, const uniform_distribution<%1%>&)", Policy());
   return BOOST_MATH_NAMESPACE::log1p(RealType((above + below) / (p.upper() - p.lower())), Policy());
}

template <class RealType, class Policy>
inline RealType kullback_leibler_divergence(const pareto_distribution<RealType, Policy>& p, const pareto_distribution<RealType, Policy>& q)
{
   const RealType x = (p.scale() - q.scale()) / q.scale();
   if (x < 0)
      return detail::kl_infinite<RealType>("boost::math::kullback_leibler_divergence(const pareto_distribution<%1%>&, const pareto_distribution<%1%>&)", Policy());
   return q.shape() * BOOST_MATH_NAMESPACE::log1p(x, Policy()) + detail::kl_phi_of_ratio(p.shape(), q.shape(), Policy());
}

template <class RealType, class Policy>
inline RealType kullback_leibler_divergence(const rayleigh_distribution<RealType, Policy>& p, const rayleigh_distribution<RealType, Policy>& q)
{
   // The squares are exponentially distributed, with rates 1 / (2 sigma^2):
   const RealType s = p.sigma(), t = q.sigma();
   return detail::kl_phi(RealType((s - t) * (s + t) / (t * t)), RealType((s / t) * (s / t)), Policy());
}

template <class RealType, class Policy>
inline RealType kullback_leibler_divergence(const bernoulli_distribution<RealType, Policy>& p, const bernoulli_distribution<RealType, Policy>& q,
      typename bernoulli_distribution<RealType, Policy>::value_type* gradient_p = nullptr, typename bernoulli_distribution<RealType, Policy>::value_type* gradient_q = nullptr)
{
   const RealType a = p.success_fraction(), b = q.success_fraction();
   if (gradient_p)  // log(a / b) - log((1 - a) / (1 - b)), infinite at a = 0 and 1
      *gradient_p = detail::kl_log_ratio(b, a, Policy()) + detail::kl_log(RealType((a - b) / (1 - a)), RealType((1 - b) / (1 - a)), Policy());
   if (gradient_q)
      *gradient_q = a == 0 ? RealType(1 / (1 - b)) : a == 1 ? RealType(-1 / b) : RealType((b - a) / (b * (1 - b)));  // the limits where b == a
   return detail::kl_bernoulli(p.success_fraction(), q.success_fraction(), "boost::math::kullback_leibler_divergence(const bernoulli_distribution<%1%>&, const bernoulli_distribution<%1%>&)", Policy());
}

// The numbers of trials must be equal.
template <class RealType, class Policy>
inline RealType kullback_leibler_divergence(const binomial_distribution<RealType, Policy>& p, const binomial_distribution<RealType, Policy>& q)
{
   constexpr auto function = "boost::math::kullback_leibler_divergence(const binomial_distribution<%1%>&, const binomial_distribution<%1%>&)";
   if (p.trials() != q.trials())
      return policies::raise_domain_error<RealType>(function, "The numbers of trials must be equal, but P has %1%.", p.trials(), Policy());
   if (p.trials() == 0)
      return 0;
   return p.trials() * detail::kl_bernoulli(p.success_fraction(), q.success_fraction(), function, Policy());
}

template <class RealType, class Policy>
inline RealType kullback_leibler_divergence(const geometric_distribution<RealType, Policy>& p, const geometric_distribution<RealType, Policy>& q)
{
   return detail::kl_bernoulli(p.success_fraction(), q.success_fraction(), "boost::math::kullback_leibler_divergence(const geometric_distribution<%1%>&, const geometric_distribution<%1%>&)", Policy()) / p.success_fraction();
}

template <class RealType, class Policy>
inline RealType kullback_leibler_divergence(const extreme_value_distribution<RealType, Policy>& p, const extreme_value_distribution<RealType, Policy>& q)
{
   BOOST_MATH_STD_USING
   const RealType t = (p.location() - q.location()) / q.scale(), r = p.scale() / q.scale(), e = (p.scale() - q.scale()) / q.scale();
   // With r = 1 + e the ratio of the scales: y = lgamma(1 + r) - t and h(r) = lgamma(r) + gamma e >= 0,
   // which has a double zero at r = 1. Near it both come from lgamma(1 + e) = -gamma e + sum_k zeta(k) (-e)^k / k.
   RealType h = 0, y;
   if (fabs(e) > 0.5)
   {
      h = BOOST_MATH_NAMESPACE::lgamma(r, Policy()) + constants::euler<RealType>() * e;
      y = BOOST_MATH_NAMESPACE::lgamma(RealType(1 + r), Policy()) - t;
      // exp(y) - 1 - y, with the exponential free of the rounding error of a large y:
      if (fabs(y) > 1 && r + 1 < max_factorial<RealType>::value && fabs(t) < tools::log_max_value<RealType>() / 2)
         return BOOST_MATH_NAMESPACE::tgamma(RealType(1 + r), Policy()) * exp(-t) - 1 - y + h;
   }
   else
   {
      RealType power = -e;
      for (int k = 2; k < 1000; ++k)
      {
         power *= -e;
         const RealType term = BOOST_MATH_NAMESPACE::zeta(RealType(k), Policy()) * power / k;
         h += term;
         if (fabs(term) <= tools::epsilon<RealType>() * fabs(h))
            break;
      }
      y = BOOST_MATH_NAMESPACE::log1p(e, Policy()) - constants::euler<RealType>() * e + h - t;
   }
   // phi(expm1(y)) = exp(y) - 1 - y:
   return detail::kl_xi(y, Policy()) + h;
}

// (shape, scale).
template <class RealType, class Policy>
inline RealType kullback_leibler_divergence(const gamma_distribution<RealType, Policy>& p, const gamma_distribution<RealType, Policy>& q,
      typename gamma_distribution<RealType, Policy>::value_type* gradient_p = nullptr, typename gamma_distribution<RealType, Policy>::value_type* gradient_q = nullptr)
{
   if (gradient_p || gradient_q)
   {
      RealType g[4];
      detail::kl_gamma_gradient(p.shape(), p.scale(), q.shape(), q.scale(), g, Policy());
      if (gradient_p)
         std::copy(g, g + 2, gradient_p);
      if (gradient_q)
         std::copy(g + 2, g + 4, gradient_q);
   }
   return detail::kl_gamma(p.shape(), p.scale(), q.shape(), q.scale(), Policy());
}

template <class RealType, class Policy>
inline RealType kullback_leibler_divergence(const chi_squared_distribution<RealType, Policy>& p, const chi_squared_distribution<RealType, Policy>& q,
      typename chi_squared_distribution<RealType, Policy>::value_type* gradient_p = nullptr, typename chi_squared_distribution<RealType, Policy>::value_type* gradient_q = nullptr)
{
   const RealType a_p = p.degrees_of_freedom() / 2, a_q = q.degrees_of_freedom() / 2;
   if (gradient_p || gradient_q)
   {
      RealType g[4];
      detail::kl_gamma_gradient(a_p, RealType(2), a_q, RealType(2), g, Policy());
      if (gradient_p)
         *gradient_p = g[0] / 2;
      if (gradient_q)
         *gradient_q = g[2] / 2;
   }
   return detail::kl_gamma(a_p, RealType(2), a_q, RealType(2), Policy());
}

// (shape, scale).
template <class RealType, class Policy>
inline RealType kullback_leibler_divergence(const inverse_gamma_distribution<RealType, Policy>& p, const inverse_gamma_distribution<RealType, Policy>& q,
      typename inverse_gamma_distribution<RealType, Policy>::value_type* gradient_p = nullptr, typename inverse_gamma_distribution<RealType, Policy>::value_type* gradient_q = nullptr)
{
   // The reciprocals are gamma distributed, with these rates; only the ratio of the scales matters:
   if (gradient_p || gradient_q)
   {
      RealType g[4];
      detail::kl_gamma_gradient(p.shape(), q.scale(), q.shape(), p.scale(), g, Policy());
      if (gradient_p)
      {
         gradient_p[0] = g[0];
         gradient_p[1] = g[3];
      }
      if (gradient_q)
      {
         gradient_q[0] = g[2];
         gradient_q[1] = g[1];
      }
   }
   return detail::kl_gamma(p.shape(), q.scale(), q.shape(), p.scale(), Policy());
}

// (alpha, beta).
template <class RealType, class Policy>
inline RealType kullback_leibler_divergence(const beta_distribution<RealType, Policy>& p, const beta_distribution<RealType, Policy>& q,
      typename beta_distribution<RealType, Policy>::value_type* gradient_p = nullptr, typename beta_distribution<RealType, Policy>::value_type* gradient_q = nullptr)
{
   return detail::kl_dirichlet(std::vector<RealType>{ p.alpha(), p.beta() }, std::vector<RealType>{ q.alpha(), q.beta() }, Policy(), gradient_p, gradient_q);
}

#ifdef __cpp_lib_span
// KL(P || Q) of categorical distributions. gradient_p and gradient_q, either of which may be null, receive the
// derivatives with respect to each weight; that with respect to a weight of P that is zero is infinite.
template <class RealType, class Policy>
inline RealType kullback_leibler_divergence(const categorical_distribution<RealType, Policy>& p_dist, const categorical_distribution<RealType, Policy>& q_dist,
      typename categorical_distribution<RealType, Policy>::value_type* gradient_p = nullptr, typename categorical_distribution<RealType, Policy>::value_type* gradient_q = nullptr)
{
   BOOST_MATH_STD_USING
   using T = RealType;
   using detail::compensated_sum;
   const Policy pol;
   constexpr auto function = "boost::math::kullback_leibler_divergence<%1%>(categorical_distribution, categorical_distribution)";
   if (p_dist.size() == 0 || q_dist.size() == 0)
      return std::numeric_limits<RealType>::quiet_NaN();  // not valid
   if (p_dist.size() != q_dist.size())
      return policies::raise_domain_error<RealType>(function, "The distributions must have equally many outcomes, but P has %1%.", RealType(p_dist.size()), pol);
   const auto p = p_dist.weights(), q = q_dist.weights();
   auto first = p.begin(), last = p.end(), other = q.begin();
   const compensated_sum<T>& sum_p = p_dist.normaliser(), & sum_q = q_dist.normaliser();
   // Each set is scaled by a power of two that brings its sum into [1, 2), against overflow and underflow of the
   // products below. The sums are double words, sp + sp_lo and sq + sq_lo: a small difference between P and Q
   // must survive them.
   const int ep = -ilogb(sum_p.value()), eq = -ilogb(sum_q.value());
   const T sp = ldexp(sum_p.value(), ep), sq = ldexp(sum_q.value(), eq);
   const T sp_lo = ldexp(T((sum_p.sum - sum_p.value()) + sum_p.comp), ep), sq_lo = ldexp(T((sum_q.sum - sum_q.value()) + sum_q.comp), eq);
   detail::compensated_sum<T> result;
   std::size_t k = 0;
   for (auto i = first, j = other; i != last; ++i, ++j, ++k)
   {
      const T pi = ldexp(*i, ep), qj = ldexp(*j, eq);
      // x = Q_j / P_j - 1; the derivatives are (log(P_j / Q_j) - KL) / sum(p) and (1 - P_j / Q_j) / sum(q).
      T log_ratio = std::numeric_limits<T>::infinity(), slope = 1;
      if (pi == 0)
      {
         result.add(qj / sq);
         if (qj != 0)
            log_ratio = -log_ratio;
      }
      else if (qj == 0)
      {
         // Under a policy that does not throw, no gradient is left half written.
         for (k = 0; k < p.size(); ++k)
         {
            if (gradient_p)
               gradient_p[k] = std::numeric_limits<T>::quiet_NaN();
            if (gradient_q)
               gradient_q[k] = std::numeric_limits<T>::quiet_NaN();
         }
         return detail::kl_infinite<T>(function, pol);
      }
      else
      {
         const T x = (detail::difference_of_products(qj, sp, pi, sq) + detail::difference_of_products(qj, sp_lo, pi, sq_lo)) / (pi * sq), ratio = (qj / pi) * (sp / sq);
         // A subnormal pi can overflow the ratio; the term then has the limit it has at pi == 0.
         result.add((BOOST_MATH_NAMESPACE::isfinite)(x) ? T((pi / sp) * detail::kl_phi(x, ratio, pol)) : T(qj / sq));
         if (gradient_p || gradient_q)
         {
            log_ratio = -detail::kl_log(x, ratio, pol);
            slope = (BOOST_MATH_NAMESPACE::isfinite)(x) ? T(x / ratio) : T(1);
         }
      }
      if (gradient_p)
         gradient_p[k] = log_ratio;
      if (gradient_q)
         gradient_q[k] = ldexp(T(slope / sq), eq);
   }
   for (k = 0; gradient_p && first != last; ++first, ++k)
      gradient_p[k] = ldexp(T((gradient_p[k] - result.value()) / sp), ep);
   return result.value();
}
#endif // __cpp_lib_span

// One derivative for each concentration.
template <class RealType, class Policy>
inline RealType kullback_leibler_divergence(const dirichlet_distribution<RealType, Policy>& p, const dirichlet_distribution<RealType, Policy>& q,
      typename dirichlet_distribution<RealType, Policy>::value_type* gradient_p = nullptr, typename dirichlet_distribution<RealType, Policy>::value_type* gradient_q = nullptr)
{
   if (p.concentration().empty() || p.concentration().size() != q.concentration().size())
      return policies::raise_domain_error<RealType>("boost::math::kullback_leibler_divergence(const dirichlet_distribution<%1%>&, const dirichlet_distribution<%1%>&)",
         "The distributions must be valid and have equally many concentrations, but P has %1%.", RealType(p.concentration().size()), Policy());
   return detail::kl_dirichlet(p.concentration(), q.concentration(), Policy(), gradient_p, gradient_q);
}

template <class RealType, class Policy>
inline RealType kullback_leibler_divergence(const continuous_bernoulli_distribution<RealType, Policy>& p, const continuous_bernoulli_distribution<RealType, Policy>& q)
{
   BOOST_MATH_STD_USING
   const Policy pol;
   // d is the difference of the natural parameters, a sum of two terms of one sign:
   const RealType lambda_p = p.lambda(), lambda_q = q.lambda(), dl = lambda_q - lambda_p, from = p.logit();
   if ((BOOST_MATH_NAMESPACE::isnan)(from) || (BOOST_MATH_NAMESPACE::isnan)(q.logit()))
      return policies::raise_domain_error<RealType>("boost::math::kullback_leibler_divergence(const continuous_bernoulli_distribution<%1%>&, const continuous_bernoulli_distribution<%1%>&)",
         "The parameters must be in (0, 1), but that of P is %1%.", lambda_p, pol);
   const RealType d = detail::kl_log(RealType(dl / lambda_p), RealType(lambda_q / lambda_p), pol) + detail::kl_log(RealType(dl / (1 - lambda_q)), RealType((1 - lambda_p) / (1 - lambda_q)), pol), to = from + d;
   // The Bregman divergence of g (see continuous_bernoulli.hpp) is d^2 times the integral of (1 - s) g''(from + s d).
   // g'' is analytic within 2 pi of the real axis, which fixes the width of the Gauss-Legendre panels.
   const RealType rho = pow(RealType(2), RealType(tools::digits<RealType>()) / 30) * RealType(1.2), width = 8 * constants::pi<RealType>() / (rho - 1 / rho);
   const RealType panels = ceil(fabs(d) / width);
   RealType result = 0;
   auto f = [&](RealType s) { return RealType((1 - s) * detail::continuous_bernoulli_g(RealType(from * (1 - s) + to * s), 2, pol)); };
   for (RealType k = 0; k < panels; k += 1)
      result += quadrature::gauss<RealType, 15>::integrate(f, RealType(k / panels), RealType((k + 1) / panels));
   return d * d * result;
}

#ifdef __cpp_lib_mdspan
// gradient_p and gradient_q, either of which may be null, each receive n + n^2 values: the derivatives with respect to
// the mean, then the symmetric matrix D of those with respect to the covariance, by rows: for a symmetric change dS
// of the covariance the divergence changes by sum_ij D_ij dS_ij.
template <class RealType, class Policy>
inline RealType kullback_leibler_divergence(const multivariate_normal_distribution<RealType, Policy>& p, const multivariate_normal_distribution<RealType, Policy>& q,
      typename multivariate_normal_distribution<RealType, Policy>::value_type* gradient_p = nullptr, typename multivariate_normal_distribution<RealType, Policy>::value_type* gradient_q = nullptr)
{
   BOOST_MATH_STD_USING
   const Policy pol;
   const std::size_t n = p.dimension();
   const RealType* l = q.cholesky().data_handle();
   if (n != q.dimension() || q.cholesky().empty() || p.cholesky().empty())
      return policies::raise_domain_error<RealType>("boost::math::kullback_leibler_divergence(const multivariate_normal_distribution<%1%>&, const multivariate_normal_distribution<%1%>&)",
         "The distributions must be valid and of one dimension, but that of P is %1%.", RealType(n), pol);
   // x = E = covariance_p - covariance_q, formed before anything is rounded; v = mean_p - mean_q.
   std::vector<RealType> v = p.mean(), x(n * n), g(n * n);
   for (std::size_t i = 0; i < n; ++i)
   {
      v[i] -= q.mean()[i];
      for (std::size_t j = 0; j < n; ++j)
         x[i * n + j] = p.covariance()[std::array<std::size_t, 2>{ i, j }] - q.covariance()[std::array<std::size_t, 2>{ i, j }];
   }
   // X = L^-1 E L^-T is symmetric, so solve by columns twice. Then covariance_p = L (I + X) L^T, and I + X = G G^T.
   auto transpose = [n](std::vector<RealType>& m) {
      for (std::size_t i = 0; i < n; ++i)
         for (std::size_t j = 0; j < i; ++j)
            std::swap(m[i * n + j], m[j * n + i]);
   };
   tools::detail::forward_solve(l, n, x.data(), n);
   transpose(x);
   tools::detail::forward_solve(l, n, x.data(), n);
   tools::detail::forward_solve(l, n, v.data());
   // g = N = G - I, the Cholesky factor of I + X less the identity, computed as such so that a small X is not lost
   // beside the identity.
   bool close = true;
   for (std::size_t j = 0; j < n && close; ++j)
   {
      RealType s = x[j * n + j];
      for (std::size_t t = 0; t < j; ++t)
         s -= g[j * n + t] * g[j * n + t];
      close = s >= -0.75;
      g[j * n + j] = s / (1 + sqrt(1 + s));
      for (std::size_t i = j + 1; i < n && close; ++i)
      {
         RealType e = x[i * n + j];
         for (std::size_t t = 0; t < j; ++t)
            e -= g[i * n + t] * g[j * n + t];
         g[i * n + j] = e / (1 + g[j * n + j]);
      }
   }
   if (close)
   {
      for (std::size_t i = 0; i < n; ++i)
         g[i * n + i] += 1;
   }
   else
   {
      // Far apart: the difference of the covariances has lost the smaller one. G = L^-1 (the factor of covariance_p):
      g.assign(p.cholesky().data_handle(), p.cholesky().data_handle() + n * n);
      tools::detail::forward_solve(l, n, g.data(), n);
      for (std::size_t i = 0; i < n; ++i)
         for (std::size_t j = 0; j < n; ++j)
            x[i * n + j] = tools::detail::dot(&g[i * n], &g[j * n], (std::min)(i, j) + 1) - (i == j ? 1 : 0);
   }
   // The divergence is sum_i phi(N_ii) + (the squares of the elements of N and of L^-1 v) / 2.
   RealType result = 0;
   for (std::size_t i = 0; i < n; ++i)
   {
      const RealType diagonal = close ? RealType(x[i * n + i] - tools::detail::dot(&g[i * n], &g[i * n], i)) / (1 + g[i * n + i]) : RealType(g[i * n + i] - 1);
      result += detail::kl_phi(diagonal, g[i * n + i], pol) + diagonal * diagonal / 2 + v[i] * v[i] / 2;
      for (std::size_t j = 0; j < i; ++j)
         result += g[i * n + j] * g[i * n + j] / 2;
   }
   if (!gradient_p && !gradient_q)
      return result;

   // With S the covariances: d/d(mean_p) = S_q^-1 (mean_p - mean_q) = L^-T v, and
   //    d/dS_p = (S_q^-1 - S_p^-1) / 2 = L^-T X (I + X)^-1 L^-1 / 2,   d/dS_q = -L^-T (X + v v^T) L^-1 / 2.
   auto sandwich = [&](std::vector<RealType>& m, RealType scale, RealType* out) {  // out = scale L^-T m L^-1
      for (int pass = 0; pass < 2; ++pass)
      {
         for (std::size_t i = 0; i < n; ++i)
            tools::detail::backward_solve(l, n, &m[i * n]);
         transpose(m);
      }
      for (std::size_t i = 0; i < n * n; ++i)
         out[i] = scale * m[i];
   };
   std::vector<RealType> m = v;
   tools::detail::backward_solve(l, n, m.data());
   if (gradient_q)
   {
      std::vector<RealType> y = x;
      for (std::size_t i = 0; i < n; ++i)
      {
         gradient_q[i] = -m[i];
         for (std::size_t j = 0; j < n; ++j)
            y[i * n + j] += v[i] * v[j];
      }
      sandwich(y, RealType(-0.5), gradient_q + n);
   }
   if (gradient_p)
   {
      for (std::size_t i = 0; i < n; ++i)
      {
         gradient_p[i] = m[i];
         tools::detail::forward_solve(g.data(), n, &x[i * n]);   // X (G G^T)^-1, by rows
         tools::detail::backward_solve(g.data(), n, &x[i * n]);
      }
      sandwich(x, RealType(0.5), gradient_p + n);
   }
   return result;
}
#endif // __cpp_lib_mdspan

// KL(P || Q) of the distributions with densities p and q on (a, b), by tanh-sinh quadrature; a and b may be infinite.
// The densities are assumed to be normalised (of p this is checked, to catch a p the nodes miss), which makes p log(p / q) integrate to the same as the non-negative
// p phi(q / p - 1) = q - p - p log(q / p): the result is never negative, and zero if p and q agree at every node.
// A negative density is a domain error. The divergence is infinite if P has more than epsilon of its mass where
// q = 0; less than that is a tail in which q has underflowed before p, and adds nothing.
// The limits are numbers: pointers there are the gradients of the overloads above.
template <class F, class G, class A, class B, class Policy = policies::policy<>, typename std::enable_if<std::is_arithmetic<A>::value || std::is_class<A>::value, bool>::type = true>
inline auto kullback_leibler_divergence(F p, G q, A a, B b, const Policy& pol = Policy()) -> typename tools::promote_args<A, B>::type
{
   using T = typename tools::promote_args<A, B>::type;
   constexpr auto function = "boost::math::kullback_leibler_divergence<%1%>(p, q, a, b)";
   // Errors are raised after the quadrature, so that it does not integrate the NaN of a policy that does not throw.
   bool negative = false, infinite = false;
   T offender = 0;
   quadrature::tanh_sinh<T, Policy> integrator;
   const T result = integrator.integrate([&](T x) -> T {
      const T px = p(x), qx = q(x);
      if (!(px >= 0) || !(qx >= 0))
      {
         negative = true;
         offender = px >= 0 ? qx : px;
         return 0;
      }
      if (px == 0)
         return qx;
      if (qx == 0)
      {
         infinite = true;
         return 0;
      }
      const T excess = (qx - px) / px;
      return (BOOST_MATH_NAMESPACE::isfinite)(excess) ? T(px * detail::kl_phi(excess, T(qx / px), pol)) : qx;  // as at px == 0
   }, T(a), T(b));
   if (negative)
      return policies::raise_domain_error<T>(function, "The densities must not be negative, but one was %1%.", offender, pol);
   // A P too narrow for the nodes to see would pass for one with no mass at all, and give the integral of q.
   BOOST_MATH_STD_USING
   const T mass = integrator.integrate([&](T x) -> T { return p(x); }, T(a), T(b));
   if (!(fabs(mass - 1) <= sqrt(tools::epsilon<T>())))
      return policies::raise_evaluation_error<T>(function, "The quadrature found %1% for the integral of the density of P, not 1: it is not normalised, or too narrow to integrate.", mass, pol);
   if (infinite && integrator.integrate([&](T x) -> T { return q(x) == 0 ? T(p(x)) : T(0); }, T(a), T(b)) > tools::epsilon<T>())
      return detail::kl_infinite<T>(function, pol);
   return result;
}

BOOST_MATH_NAMESPACE_END

#endif

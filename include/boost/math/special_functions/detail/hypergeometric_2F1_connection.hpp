// Copyright Nick Thompson 2026.
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE_1_0.txt or copy at
// https://www.boost.org/LICENSE_1_0.txt)

#ifndef BOOST_MATH_DETAIL_HYPERGEOMETRIC_2F1_CONNECTION_HPP
#define BOOST_MATH_DETAIL_HYPERGEOMETRIC_2F1_CONNECTION_HPP

#include <boost/math/special_functions/digamma.hpp>
#include <boost/math/special_functions/factorials.hpp>
#include <boost/math/special_functions/fpclassify.hpp>
#include <boost/math/special_functions/gamma.hpp>
#include <boost/math/tools/compensated_arithmetic.hpp>
#ifndef BOOST_MATH_BUILD_MODULE
#include <algorithm>
#include <cstdint>
#include <limits>
#include <utility>
#endif

BOOST_MATH_NAMESPACE_BEGIN
namespace detail {

template <class Real>
inline bool hypergeometric_2F1_is_pole(const Real& x)
{
   BOOST_MATH_STD_USING
   return x <= 0 && floor(x) == x;
}

// Gamma(c) Gamma(s) / (Gamma(p) Gamma(q)), which vanishes at the poles of the
// denominator. If the ratio goes through logarithms, `norm` is multiplied by
// the factor that their rounding errors gain.
template <class Real, class Policy>
Real hypergeometric_2F1_gamma_ratio(const Real& c, const Real& s, const Real& p, const Real& q, const Policy& pol, Real* norm = nullptr)
{
   BOOST_MATH_STD_USING
   if (hypergeometric_2F1_is_pole(p) || hypergeometric_2F1_is_pole(q))
      return 0;
   const Real largest = (std::max)((std::max)(Real(abs(c)), Real(abs(s))), (std::max)(Real(abs(p)), Real(abs(q))));
   if (largest < max_factorial<Real>::value / 4)
      return (BOOST_MATH_NAMESPACE::tgamma(c, pol) / BOOST_MATH_NAMESPACE::tgamma(p, pol))
         * (BOOST_MATH_NAMESPACE::tgamma(s, pol) / BOOST_MATH_NAMESPACE::tgamma(q, pol));
   int sc, ss, sp, sq;
   const Real lc = BOOST_MATH_NAMESPACE::lgamma(c, &sc, pol);
   const Real ls = BOOST_MATH_NAMESPACE::lgamma(s, &ss, pol);
   const Real lp = BOOST_MATH_NAMESPACE::lgamma(p, &sp, pol);
   const Real lq = BOOST_MATH_NAMESPACE::lgamma(q, &sq, pol);
   if (norm)
      *norm *= 1 + abs(lc) + abs(ls) + abs(lp) + abs(lq);
   return sc * ss * sp * sq * exp(lc + ls - lp - lq);
}

// The Gauss series for |x| < 1 and its sum of absolute terms, summed past
// the last sign change of a + n, b + n and c + n: when c is just above a
// negative integer the largest term is the one after c + n passes zero,
// however small the terms before it. No rescaling: not finite on overflow.
//
// The arguments of a transformed series are rounded: the low word of each
// parameter is the rounding error of its high word, and the argument is
// x (1 + x_error). The sum is corrected for these to first order, with the
// derivatives of each term. Near a zero of the function the corrections are
// as large as the sum.
template <class Real, class Policy>
std::pair<Real, Real> hypergeometric_2F1_plain_series(const double_word<Real>& a, const double_word<Real>& b,
   const double_word<Real>& c, const Real& x, const Real& x_error, const Policy&)
{
   BOOST_MATH_STD_USING
   const Real epsilon = policies::get_epsilon<Real, Policy>();
   const Real crossing = (std::max)(Real(-c.hi), (std::max)(Real(-a.hi), Real(-b.hi)));
   const bool rounded = a.lo != 0 || b.lo != 0 || c.lo != 0 || x_error != 0;
   Real term = 1, sum = 1, abs_sum = 1, n = 0;
   Real derivative = 0, correction = 0;
   for (std::uintmax_t iterations = policies::get_max_series_iterations<Policy>(); iterations; --iterations, n += 1)
   {
      // Where c + n nearly vanishes the low word is no small correction, but there the sum is exact and it can be added.
      const Real an = a.hi + n, bn = b.hi + n, c_sum = c.hi + n, cn = c_sum + c.lo, c_error = c.lo - (cn - c_sum);
      const Real ratio = an * bn * x / (cn * (n + 1));
      if (ratio == 0)
         return {Real(sum + correction), abs_sum};
      term *= ratio;
      sum += term;
      abs_sum += fabs(term);
      if (rounded)
      {
         // The relative change of this term.
         derivative += a.lo / an + b.lo / bn - c_error / cn + x_error;
         correction += term * derivative;
      }
      // Past the crossing the ratios tend to x monotonically.
      const Real bound = (std::max)(Real(fabs(ratio)), Real(fabs(x)));
      if (n > crossing && bound < 1 && fabs(term) * bound <= (1 - bound) * epsilon * fabs(sum) / 8)
         return {Real(sum + correction), abs_sum};
   }
   return {sum, std::numeric_limits<Real>::infinity()};
}

// F(a,b;c;1-x) from series in x for 0 < x < 1/2. If a or b is a
// non-positive integer then c-a-b must not be an integer.
// `ca`, `cb` and `s` are c - a, c - b and c - a - b. Each double word is a
// rounded value and its rounding error, as for the series above; at small x
// the errors of s and x are multiplied by log(x) in x^s.
// `series(a, b, c, x)` sums the Gauss series with rescaling and returns the
// sum and the sum of the absolute values of its terms.
template <class Real, class Policy, class Series>
std::pair<Real, Real> hypergeometric_2F1_connection(const double_word<Real>& a_word, const double_word<Real>& b_word,
   const double_word<Real>& ca, const double_word<Real>& cb, const Real& c, const double_word<Real>& s_word,
   const double_word<Real>& x_word, const Policy& pol, const Series& series)
{
   BOOST_MATH_STD_USING
   using word = double_word<Real>;
   const Real x = x_word.hi, x_error = x_word.lo / x_word.hi;
   Real a = a_word.hi, b = b_word.hi, s = s_word.hi, s_error = s_word.lo;
   const auto power = [&]() -> Real { return pow(x, s) * (1 + s_error * log(x) + s * x_error); };
   if (floor(s) != s)
   {
      const auto sum = [&](const word& p, const word& q, const word& r) {
         const std::pair<Real, Real> f = hypergeometric_2F1_plain_series(p, q, r, x, x_error, pol);
         return (BOOST_MATH_NAMESPACE::isfinite)(f.first) && (BOOST_MATH_NAMESPACE::isfinite)(f.second) ? f : series(p.hi, q.hi, r.hi, x);
      };
      // DLMF 15.8.4.
      Real norm1 = 1;
      Real norm2 = 1;
      Real g1 = hypergeometric_2F1_gamma_ratio(c, s, ca.hi, cb.hi, pol, &norm1);
      Real g2 = hypergeometric_2F1_gamma_ratio(c, Real(-s), a, b, pol, &norm2) * power();
      // The same corrections for the gamma functions: Gamma(t + error) / Gamma(t), to first order
      // apart from the factor of the nearest pole, which is exact.
      const auto change = [&](const Real& t, const Real& error) -> Real {
         if (error == 0)
            return 1;
         Real factor = 1, psi = BOOST_MATH_NAMESPACE::digamma(t, pol);
         const Real distance = t - floor(t + Real(0.5));
         if (t < Real(0.5) && distance != 0)
         {
            factor = distance / (distance + error);
            psi += 1 / distance;
         }
         return factor * (1 + psi * error);
      };
      if (g1 != 0)
         g1 *= change(s, s_error) / (change(ca.hi, ca.lo) * change(cb.hi, cb.lo));
      if (g2 != 0)
         g2 *= change(Real(-s), Real(-s_error)) / (change(a, a_word.lo) * change(b, b_word.lo));
      Real value = 0;
      Real norm = 0;
      if (g2 != 0)
      {
         const Real above = 1 + s;
         const std::pair<Real, Real> f2 = sum(ca, cb, word{ above, Real(two_sum_error(Real(1), s, above) + s_error) });
         value += g2 * f2.first;
         norm += abs(g2) * norm2 * f2.second;
      }
      if (g1 != 0)
      {
         const Real below = 1 - s;
         const std::pair<Real, Real> f1 = sum(a_word, b_word, word{ below, Real(two_sum_error(Real(1), Real(-s), below) - s_error) });
         value += g1 * f1.first;
         norm += abs(g1) * norm1 * f1.second;
      }
      return {value, norm};
   }

   Real scale = 1;
   if (s < 0)
   {
      // Euler's transformation, DLMF 15.8.1.
      scale = power();
      a = ca.hi;
      b = cb.hi;
      s = -s;
      s_error = -s_error;
      if (hypergeometric_2F1_is_pole(a) || hypergeometric_2F1_is_pole(b))
      {
         const std::pair<Real, Real> polynomial = series(a, b, c, Real(1 - x));
         return {scale * polynomial.first, scale * polynomial.second};
      }
   }

   // DLMF 15.8.10 with c = a + b + s.
   Real value = 0;
   Real norm = 0;
   if (s > 0)
   {
      Real gain = 1;
      Real term = hypergeometric_2F1_gamma_ratio(c, s, Real(a + s), Real(b + s), pol, &gain);
      for (Real n = 0;;)
      {
         value += term;
         norm += abs(term) * gain;
         if ((n += 1) >= s)
            break;
         term *= (a + n - 1) * (b + n - 1) * x / (n * (n - s));
      }
   }
   Real gain = 1;
   Real prefactor = hypergeometric_2F1_gamma_ratio(c, Real(1), a, b, pol, &gain) * power() * (fmod(s, Real(2)) == 0 ? -1 : 1);
   Real term = s < max_factorial<Real>::value
      ? Real(1 / unchecked_factorial<Real>(itrunc(s, pol)))
      : Real(exp(-BOOST_MATH_NAMESPACE::lgamma(Real(s + 1), pol)));
   if (prefactor != 0 && !((BOOST_MATH_NAMESPACE::isfinite)(prefactor) && term != 0))
   {
      // Gamma(c) overflows against x^s / s!: one exponential for all of them.
      int sa, sb;
      const Real la = BOOST_MATH_NAMESPACE::lgamma(a, &sa, pol), lb = BOOST_MATH_NAMESPACE::lgamma(b, &sb, pol);
      const Real lc = BOOST_MATH_NAMESPACE::lgamma(c, pol), ls = BOOST_MATH_NAMESPACE::lgamma(Real(s + 1), pol);
      prefactor = sa * sb * (fmod(s, Real(2)) == 0 ? -1 : 1) * exp(lc - la - lb + s * log(x) - ls) * (1 + s_error * log(x) + s * x_error);
      gain = 1 + abs(la) + abs(lb) + abs(lc) + abs(ls) + abs(s * log(x));
      term = 1;
   }
   const Real euler_psi = BOOST_MATH_NAMESPACE::digamma(Real(1), pol);
   const Real psi_s = BOOST_MATH_NAMESPACE::digamma(Real(s + 1), pol);
   const Real psi_a = BOOST_MATH_NAMESPACE::digamma(Real(a + s), pol);
   const Real psi_b = BOOST_MATH_NAMESPACE::digamma(Real(b + s), pol);
   const Real log_x = log(x);
   Real h = log_x - euler_psi - psi_s + psi_a + psi_b;
   const Real h_scale = abs(log_x) + abs(euler_psi) + abs(psi_s) + abs(psi_a) + abs(psi_b);
   const Real epsilon = policies::get_epsilon<Real, Policy>();
   std::uintmax_t iterations = policies::get_max_series_iterations<Policy>();
   Real sum = 0;
   Real sum_abs = 0;
   for (Real n = 0;; n += 1)
   {
      sum += term * h;
      sum_abs += abs(term) * (abs(h) + h_scale);
      const Real ratio = (a + s + n) * (b + s + n) * x / ((n + 1) * (n + 1 + s));
      if (abs(term) * (abs(h) + h_scale) <= epsilon * abs(sum) && abs(ratio) < 1)
         break;
      if (--iterations == 0)
      {
         const Real failure = policies::raise_evaluation_error("boost::math::hypergeometric_pFq<%1%>",
            "The series did not converge within the iteration limit, last result was %1%.", Real(prefactor * sum), pol);
         return {failure, Real(abs(failure))};
      }
      h += 1 / (a + s + n) + 1 / (b + s + n) - 1 / (n + 1) - 1 / (n + 1 + s);
      term *= ratio;
   }
   value += prefactor * sum;
   norm += abs(prefactor) * gain * sum_abs;
   return {scale * value, scale * norm};
}

} // namespace detail
BOOST_MATH_NAMESPACE_END

#endif

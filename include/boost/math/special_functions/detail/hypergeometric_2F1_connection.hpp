// Copyright Nick Thompson 2026.
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE_1_0.txt or copy at
// https://www.boost.org/LICENSE_1_0.txt)

#ifndef BOOST_MATH_DETAIL_HYPERGEOMETRIC_2F1_CONNECTION_HPP
#define BOOST_MATH_DETAIL_HYPERGEOMETRIC_2F1_CONNECTION_HPP

#include <boost/math/special_functions/digamma.hpp>
#include <boost/math/special_functions/factorials.hpp>
#include <boost/math/special_functions/gamma.hpp>
#include <boost/math/tools/compensated_arithmetic.hpp>
#ifndef BOOST_MATH_BUILD_MODULE
#include <algorithm>
#include <cstdint>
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

// The Gauss series in double-word arithmetic, for where it cancels: the sum
// and, as for the other series, a bound on its error in units of epsilon.
// The parameters are double words so that differences such as c - b, and
// Pfaff's z / (z - 1), are not rounded: near a zero of the function that
// rounding alone would cost as many digits as the cancellation.
template <class Real, class Policy>
std::pair<Real, Real> hypergeometric_2F1_double_word_series(const double_word<Real>& a, const double_word<Real>& b,
   const double_word<Real>& c, const double_word<Real>& z, const Policy&)
{
   BOOST_MATH_STD_USING
   const double_word_arithmetic<Real> arithmetic;
   const Real epsilon = policies::get_epsilon<Real, Policy>();
   const Real crossing = (std::max)(Real(-c.hi), (std::max)(Real(-a.hi), Real(-b.hi)));
   double_word<Real> term{ Real(1), Real(0) }, sum = term;
   Real abs_sum = 1;
   Real n = 0;
   for (std::uintmax_t iterations = policies::get_max_series_iterations<Policy>(); iterations; --iterations, ++n)
   {
      const double_word<Real> numerator = arithmetic.multiply(arithmetic.multiply(arithmetic.add(a, n), arithmetic.add(b, n)), z);
      if (numerator.hi == 0)
         return {sum.hi, Real(fabs(sum.hi) + 16 * (n + 1) * epsilon * abs_sum)};
      const double_word<Real> denominator = arithmetic.multiply(arithmetic.add(c, n), Real(n + 1));
      term = arithmetic.divide(arithmetic.multiply(term, numerator), denominator);
      sum = arithmetic.add(sum, term);
      abs_sum += fabs(term.hi);
      // Past the last sign change of the parameters the ratios of the terms tend to z monotonically.
      const Real ratio = (std::max)(Real(fabs(numerator.hi / denominator.hi)), Real(fabs(z.hi)));
      if (n > crossing && ratio < 1 && fabs(term.hi) * ratio <= (1 - ratio) * epsilon * fabs(sum.hi) / 8)
         return {sum.hi, Real(fabs(sum.hi) + 16 * (n + 1) * epsilon * abs_sum)};
   }
   return {sum.hi, tools::max_value<Real>()};
}

// F(a,b;c;1-x) from series in x for 0 < x < 1/2. If a or b is a
// non-positive integer then c-a-b must not be an integer. `series(a, b, c, x)` sums the Gauss series and
// returns the sum and the sum of the absolute values of its terms.
template <class Real, class Policy, class Series>
std::pair<Real, Real> hypergeometric_2F1_connection(Real a, Real b, const Real& c, const Real& x, const Policy& pol, const Series& series)
{
   BOOST_MATH_STD_USING
   Real s = c - a - b;
   if (floor(s) != s)
   {
      // DLMF 15.8.4.
      Real norm1 = 1;
      Real norm2 = 1;
      const Real g1 = hypergeometric_2F1_gamma_ratio(c, s, Real(c - a), Real(c - b), pol, &norm1);
      const Real g2 = hypergeometric_2F1_gamma_ratio(c, Real(-s), a, b, pol, &norm2) * pow(x, s);
      Real value = 0;
      Real norm = 0;
      if (g2 != 0)
      {
         const std::pair<Real, Real> f2 = series(Real(c - a), Real(c - b), Real(1 + s), x);
         value += g2 * f2.first;
         norm += abs(g2) * norm2 * f2.second;
      }
      if (g1 != 0)
      {
         const std::pair<Real, Real> f1 = series(a, b, Real(1 - s), x);
         value += g1 * f1.first;
         norm += abs(g1) * norm1 * f1.second;
      }
      return {value, norm};
   }

   Real scale = 1;
   if (s < 0)
   {
      // Euler's transformation, DLMF 15.8.1.
      scale = pow(x, s);
      a = c - a;
      b = c - b;
      s = -s;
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
         if (++n >= s)
            break;
         term *= (a + n - 1) * (b + n - 1) * x / (n * (n - s));
      }
   }
   Real gain = 1;
   const Real prefactor = hypergeometric_2F1_gamma_ratio(c, Real(1), a, b, pol, &gain) * pow(x, s) * (fmod(s, Real(2)) == 0 ? -1 : 1);
   Real term = s < max_factorial<Real>::value
      ? Real(1 / unchecked_factorial<Real>(itrunc(s, pol)))
      : Real(exp(-BOOST_MATH_NAMESPACE::lgamma(Real(s + 1), pol)));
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
   for (Real n = 0;; ++n)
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

// Copyright Nick Thompson 2026.
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE_1_0.txt or copy at
// https://www.boost.org/LICENSE_1_0.txt)

#ifndef BOOST_MATH_DETAIL_HYPERGEOMETRIC_2F1_DOUBLE_WORD_HPP
#define BOOST_MATH_DETAIL_HYPERGEOMETRIC_2F1_DOUBLE_WORD_HPP

#include <boost/math/constants/constants.hpp>
#include <boost/math/special_functions/gamma.hpp>
#include <boost/math/special_functions/trunc.hpp>
#include <boost/math/tools/compensated_arithmetic.hpp>
#include <boost/math/tools/precision.hpp>
#ifndef BOOST_MATH_BUILD_MODULE
#include <cstdint>
#include <limits>
#include <utility>
#endif

BOOST_MATH_NAMESPACE_BEGIN
namespace detail {

//
// The Gauss function in double-word arithmetic, for where every transformation
// in working precision cancels: near a zero of the function, and where
// c - a - b is close to an integer. The arguments are double words so that
// differences such as c - b, and Pfaff's z / (z - 1), are not rounded: that
// rounding alone would cost as many digits as the cancellation.
//
template <class Real>
class hypergeometric_2F1_double_word
{
public:
   using word = double_word<Real>;
   using arithmetic = double_word_arithmetic<Real>;
   using value_and_norm = std::pair<Real, Real>;

   // The exponential, logarithm and reciprocal gamma function below are good to twice the precision of double.
   static bool has_functions()
   {
      return std::numeric_limits<Real>::is_specialized && std::numeric_limits<Real>::radix == 2 && std::numeric_limits<Real>::digits <= 53;
   }

   // The Gauss series, truncated at `tolerance` relative to its sum, and a bound on its rounding error in units of epsilon.
   template <class Policy>
   bool series(const word& a, const word& b, const word& c, const word& z, const Policy&, word& sum, Real& slack, const Real& tolerance) const
   {
      BOOST_MATH_STD_USING
      const Real epsilon = policies::get_epsilon<Real, Policy>();
      const Real crossing = (std::max)(Real(-c.hi), (std::max)(Real(-a.hi), Real(-b.hi)));
      word term{ Real(1), Real(0) };
      sum = term;
      Real abs_sum = 1;
      Real n = 0;
      for (std::uintmax_t iterations = policies::get_max_series_iterations<Policy>(); iterations; --iterations, n += 1)
      {
         const word numerator = w.multiply(w.multiply(w.add(a, n), w.add(b, n)), z);
         slack = 16 * (n + 1) * epsilon * abs_sum;
         if (numerator.hi == 0)
            return true;
         const word denominator = w.multiply(w.add(c, n), Real(n + 1));
         term = w.divide(w.multiply(term, numerator), denominator);
         sum = w.add(sum, term);
         abs_sum += fabs(term.hi);
         // Past the last sign change of the parameters the ratios of the terms tend to z monotonically.
         const Real ratio = (std::max)(Real(fabs(numerator.hi / denominator.hi)), Real(fabs(z.hi)));
         if (n > crossing && ratio < 1 && fabs(term.hi) * ratio <= (1 - ratio) * tolerance * fabs(sum.hi) / 8)
         {
            slack = 16 * (n + 2) * epsilon * abs_sum;
            return true;
         }
      }
      return false;
   }
   template <class Policy>
   value_and_norm series(const word& a, const word& b, const word& c, const word& z, const Policy& pol) const
   {
      BOOST_MATH_STD_USING
      word sum;
      Real slack;
      if (!series(a, b, c, z, pol, sum, slack, policies::get_epsilon<Real, Policy>()))
         return {sum.hi, tools::max_value<Real>()};
      return {sum.hi, Real(fabs(sum.hi) + slack)};
   }

   // F(a,b;c;1-x) for 0 < x <= 1/2 and non-integer s = c - a - b, DLMF 15.8.4:
   // sin(pi s) / pi F / Gamma(c) = F(a,b;1-s;x) / (Gamma(1-s) Gamma(c-a) Gamma(c-b)) - x^s F(c-a,c-b;1+s;x) / (Gamma(1+s) Gamma(a) Gamma(b)).
   // The two terms cancel as s approaches an integer, and wherever F is small.
   template <class Policy>
   value_and_norm connection(const word& a, const word& b, const Real& c, const word& x, const Policy& pol) const
   {
      BOOST_MATH_STD_USING
      const value_and_norm failure{ Real(0), tools::max_value<Real>() };
      const word ca = w.add(arithmetic::negate(a), c), cb = w.add(arithmetic::negate(b), c);
      const word s = w.add(ca, arithmetic::negate(b));
      const Real nearest = floor(s.hi + Real(0.5));
      const Real delta = (s.hi - nearest) + s.lo;
      if (delta == 0 || !(fabs(c) < 150))
         return failure;
      const word below = w.add(arithmetic::negate(s), Real(1)), above = w.add(s, Real(1));
      word terms[2] = { { Real(0), Real(0) }, { Real(0), Real(0) } };
      Real slack = 0;
      for (int second = 0; second < 2; ++second)
      {
         word gammas = second ? w.multiply(w.multiply(reciprocal_gamma(above), reciprocal_gamma(a)), reciprocal_gamma(b))
            : w.multiply(w.multiply(reciprocal_gamma(below), reciprocal_gamma(ca)), reciprocal_gamma(cb));
         if (gammas.hi == 0)
            continue;
         if (second)
            gammas = w.multiply(gammas, exponential(w.multiply(s, logarithm(x))));
         word sum;
         Real series_slack;
         // The two series cancel, so each is summed to the precision of a double word.
         const Real tolerance = policies::get_epsilon<Real, Policy>() * policies::get_epsilon<Real, Policy>();
         if (!(second ? series(ca, cb, above, x, pol, sum, series_slack, tolerance) : series(a, b, below, x, pol, sum, series_slack, tolerance)))
            return failure;
         terms[second] = w.multiply(gammas, sum);
         slack += fabs(gammas.hi) * series_slack + 256 * policies::get_epsilon<Real, Policy>() * fabs(terms[second].hi);
      }
      const Real pi = constants::pi<Real>();
      const Real prefactor = BOOST_MATH_NAMESPACE::tgamma(c, pol) * pi / (sin(pi * delta) * (fmod(nearest, Real(2)) == 0 ? 1 : -1));
      const Real value = prefactor * w.add(terms[0], arithmetic::negate(terms[1])).hi;
      return {value, Real(fabs(value) + fabs(prefactor) * slack)};
   }

   word exponential(const word& y) const
   {
      BOOST_MATH_STD_USING
      if (!(fabs(y.hi) < 700))
         return word{ Real(exp(y.hi)), Real(0) };
      // log(2) in three parts, the first short enough that its multiples are exact.
      const Real k = floor(y.hi / Real(0.6931471805599453) + Real(0.5));
      word r = w.add(w.add(y, Real(-k * Real(0.693147180559663))), w.multiply(word{ Real(-2.8235290563031577e-13), Real(-1.94704509238075e-31) }, k));
      r = word{ ldexp(r.hi, -8), ldexp(r.lo, -8) };
      // expm1(r) = r (1 + r/2 (1 + r/3 (...))), then expm1(2r) = 2 expm1(r) + expm1(r)^2 eight times.
      word q{ Real(1), Real(0) };
      for (int j = 11; j >= 2; --j)
         q = w.add(w.multiply(w.divide(r, Real(j)), q), Real(1));
      word e = w.multiply(r, q);
      for (int j = 0; j < 8; ++j)
         e = w.add(word{ 2 * e.hi, 2 * e.lo }, w.multiply(e, e));
      e = w.add(e, Real(1));
      const int shift = BOOST_MATH_NAMESPACE::itrunc(k);
      return word{ ldexp(e.hi, shift), ldexp(e.lo, shift) };
   }

   // For v > 0: one Newton step from the logarithm in working precision.
   word logarithm(const word& v) const
   {
      BOOST_MATH_STD_USING
      const Real y = log(v.hi);
      const word t = w.add(w.multiply(v, exponential(word{ Real(-y), Real(0) })), Real(-1));
      return w.add(w.add(t, Real(-t.hi * t.hi / 2)), y);
   }

   // 1 / Gamma(t) from its Taylor series at one, |t - 1| <= 1/2, and the recurrence.
   word reciprocal_gamma(const word& t) const
   {
      BOOST_MATH_STD_USING
      static const double coefficients[][2] = {
         { 1.0, 0.0 },
         { 0.5772156649015329, -4.942915152430645e-18 },
         { -0.6558780715202539, 2.137185197068536e-17 },
         { -0.04200263503409524, 1.4920306285650505e-18 },
         { 0.16653861138229148, 1.0189144546842026e-17 },
         { -0.04219773455554433, -3.3579992682480134e-18 },
         { -0.009621971527876973, -5.300031368830263e-19 },
         { 0.0072189432466631, -3.6006537063394283e-19 },
         { -0.0011651675918590652, 5.659947853880981e-20 },
         { -0.00021524167411495098, 2.3758686180729364e-21 },
         { 0.0001280502823881162, -9.359124499198967e-21 },
         { -2.013485478078824e-05, 3.0488773972037385e-23 },
         { -1.2504934821426706e-06, -2.66214092271898e-23 },
         { 1.133027231981696e-06, -4.622235212104869e-23 },
         { -2.056338416977607e-07, -3.0061601618645134e-24 },
         { 6.116095104481416e-09, -2.693458298171306e-25 },
         { 5.002007644469223e-09, -1.538123614056751e-26 },
         { -1.18127457048702e-09, -1.0052356155716208e-25 },
         { 1.0434267116911005e-10, -2.9298419956825035e-27 },
         { 7.782263439905071e-12, 4.397255556595848e-28 },
         { -3.696805618642206e-12, 2.7050034921703885e-28 },
         { 5.100370287454476e-13, 2.253001461085878e-29 },
         { -2.0583260535665066e-14, -1.4747481491954336e-30 },
         { -5.348122539423018e-15, -1.6208384686356568e-31 },
         { 1.2267786282382608e-15, -5.072915146023867e-32 },
         { -1.1812593016974588e-16, 6.422257838149681e-33 },
         { 1.1866922547516004e-18, -4.2037265494226014e-35 },
         { 1.4123806553180319e-18, -7.576946701116294e-35 },
         { -2.29874568443537e-19, 1.3335481917069145e-36 },
         { 1.7144063219273374e-20, 5.230715150426935e-38 },
         { 1.337351730493693e-22, 2.6434059649079228e-39 },
         { -2.0542335517666728e-22, 3.6856892424568953e-39 },
         { 2.736030048608e-23, -2.8599315416397774e-39 },
         { -1.7323564459105165e-24, -1.7540883508197598e-40 },
      };
      if (!(fabs(t.hi) < 150))
         return word{ std::numeric_limits<Real>::quiet_NaN(), Real(0) };
      const Real n = floor(t.hi + Real(0.5));
      const word u = w.add(t, Real(-n));
      int k = static_cast<int>(sizeof(coefficients) / sizeof(coefficients[0])) - 1;
      word r{ static_cast<Real>(coefficients[k][0]), static_cast<Real>(coefficients[k][1]) };
      while (k-- > 0)
         r = w.add(w.multiply(r, u), word{ static_cast<Real>(coefficients[k][0]), static_cast<Real>(coefficients[k][1]) });
      if (n > 1)
      {
         word product{ Real(1), Real(0) };
         for (Real j = 1; j < n; j += 1)
            product = w.multiply(product, w.add(u, j));
         return w.divide(r, product);
      }
      for (Real j = n; j <= 0; j += 1)
         r = w.multiply(r, w.add(u, j));
      return r;
   }

private:
   arithmetic w;
};

} // namespace detail
BOOST_MATH_NAMESPACE_END

#endif

//  Copyright Nick Thompson 2026.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#ifndef BOOST_MATH_DISTRIBUTIONS_CONTINUOUS_BERNOULLI_HPP
#define BOOST_MATH_DISTRIBUTIONS_CONTINUOUS_BERNOULLI_HPP

// The continuous Bernoulli distribution of Loaiza-Ganem and Cunningham (arXiv:1907.06845):
// the density on [0, 1] proportional to lambda^x (1 - lambda)^(1 - x).

#include <boost/math/tools/config.hpp>
#include <boost/math/tools/precision.hpp>
#include <boost/math/distributions/fwd.hpp>
#include <boost/math/distributions/complement.hpp>
#include <boost/math/distributions/detail/common_error_handling.hpp>
#include <boost/math/special_functions/bernoulli.hpp>
#include <boost/math/special_functions/expm1.hpp>
#include <boost/math/special_functions/fpclassify.hpp>
#include <boost/math/special_functions/log1p.hpp>
#ifndef BOOST_MATH_BUILD_MODULE
#include <cmath>
#include <utility>
#endif

BOOST_MATH_NAMESPACE_BEGIN

namespace detail {

// The n-th derivative, n = 0 to 4, of g(x) = log(sinh(x / 2) / (x / 2)). With x = logit(lambda) the density is
// exp(x (t - 1/2) - g(x)), so the derivatives of g are the cumulants (the mean is 1/2 + g').
template <class T, class Policy>
inline T continuous_bernoulli_g(T x, int n, const Policy& pol)
{
   BOOST_MATH_STD_USING
   const T a = fabs(x);
   if ((BOOST_MATH_NAMESPACE::isnan)(x))  // the logit of a distribution that is not valid
      return x;
   if (a > (n < 3 ? 2 : 4))
   {
      const T e = exp(-a), d = 1 - e, sign = x < 0 ? -1 : 1;
      switch (n)
      {
      case 0: return a / 2 + BOOST_MATH_NAMESPACE::log1p(T(-e), pol) - log(a);
      case 1: return sign * (T(1) / 2 + e / d - 1 / a);
      case 2: return 1 / (a * a) - e / (d * d);
      case 3: return sign * (e * (1 + e) / (d * d * d) - 2 / (a * a * a));
      default: return 6 / (a * a * a * a) - e * (1 + e * (4 + e)) / (d * d * d * d);
      }
   }
   // sum_k B_2k x^(2k - n) / (2k (2k - n)!), which converges for |x| < 2 pi:
   int k = n < 2 ? 1 : (n + 1) / 2, m = 2 * k - n;
   T power = m == 0 ? T(1) : m == 1 ? x : T(x * x / 2), sum = 0;
   for (; k < 200; ++k, m += 2)
   {
      const T term = bernoulli_b2n<T>(k, pol) * power / (2 * k);
      sum += term;
      if (fabs(term) <= tools::epsilon<T>() * fabs(sum))
         break;
      power *= x * x / ((m + 1) * (m + 2));
   }
   return sum;
}

template <class RealType, class Policy>
inline bool check_continuous_bernoulli(const char* function, RealType lambda, RealType* result, const Policy& pol)
{
   if (lambda > 0 && lambda < 1)
      return true;
   *result = policies::raise_domain_error<RealType>(function, "The parameter lambda must be in (0, 1), but was: %1%.", lambda, pol);
   return false;
}

template <class RealType, class Policy>
inline bool check_continuous_bernoulli_x(const char* function, RealType x, RealType* result, const Policy& pol)
{
   if (x >= 0 && x <= 1)
      return true;
   *result = policies::raise_domain_error<RealType>(function, "The random variable must be in [0, 1], but was: %1%.", x, pol);
   return false;
}

} // namespace detail

BOOST_MATH_EXPORT template <class RealType = double, class Policy = policies::policy<> >
class continuous_bernoulli_distribution
{
public:
   using value_type = RealType;
   using policy_type = Policy;

   explicit continuous_bernoulli_distribution(RealType l_lambda = RealType(1) / 2) : m_lambda(l_lambda), m_logit(0)
   {
      BOOST_MATH_STD_USING
      RealType result;
      if (!detail::check_continuous_bernoulli("boost::math::continuous_bernoulli_distribution<%1%>::continuous_bernoulli_distribution", l_lambda, &result, Policy()))
      {
         m_logit = result;  // NaN, and so is every property of the distribution
         return;
      }
      // 2 lambda - 1 is exact near 1/2, where the two logarithms would cancel:
      m_logit = l_lambda > 0.25 && l_lambda < 0.75 ? BOOST_MATH_NAMESPACE::log1p(RealType((2 * l_lambda - 1) / (1 - l_lambda)), Policy())
                                                   : RealType(log(l_lambda) - BOOST_MATH_NAMESPACE::log1p(RealType(-l_lambda), Policy()));
   }

   RealType lambda() const { return m_lambda; }
   // The natural parameter log(lambda / (1 - lambda)); NaN if lambda is not valid.
   RealType logit() const { return m_logit; }

private:
   RealType m_lambda, m_logit;
};

BOOST_MATH_EXPORT using continuous_bernoulli = continuous_bernoulli_distribution<double>;

#ifdef __cpp_deduction_guides
BOOST_MATH_EXPORT template <class RealType>
continuous_bernoulli_distribution(RealType)->continuous_bernoulli_distribution<typename BOOST_MATH_NAMESPACE::tools::promote_args<RealType>::type>;
#endif

BOOST_MATH_EXPORT template <class RealType, class Policy>
inline std::pair<RealType, RealType> range(const continuous_bernoulli_distribution<RealType, Policy>&)
{
   return std::pair<RealType, RealType>(RealType(0), RealType(1));
}

BOOST_MATH_EXPORT template <class RealType, class Policy>
inline std::pair<RealType, RealType> support(const continuous_bernoulli_distribution<RealType, Policy>&)
{
   return std::pair<RealType, RealType>(RealType(0), RealType(1));
}

BOOST_MATH_EXPORT template <class RealType, class Policy>
inline RealType logpdf(const continuous_bernoulli_distribution<RealType, Policy>& dist, const RealType& x)
{
   constexpr auto function = "boost::math::logpdf(const continuous_bernoulli_distribution<%1%>&, %1%)";
   RealType result = 0;
   if (!detail::check_continuous_bernoulli(function, dist.lambda(), &result, Policy()) || !detail::check_continuous_bernoulli_x(function, x, &result, Policy()))
      return result;
   return dist.logit() * (x - RealType(1) / 2) - detail::continuous_bernoulli_g(dist.logit(), 0, Policy());
}

BOOST_MATH_EXPORT template <class RealType, class Policy>
inline RealType pdf(const continuous_bernoulli_distribution<RealType, Policy>& dist, const RealType& x)
{
   BOOST_MATH_STD_USING
   return exp(logpdf(dist, x));
}

namespace detail {

// The CDF at x of the distribution with natural parameter eta; its complement is that of 1 - x with -eta.
template <class RealType, class Policy>
inline RealType continuous_bernoulli_cdf(RealType eta, RealType x, const Policy& pol)
{
   return eta == 0 ? x : RealType(BOOST_MATH_NAMESPACE::expm1(RealType(eta * x), pol) / BOOST_MATH_NAMESPACE::expm1(eta, pol));
}

template <class RealType, class Policy>
inline RealType continuous_bernoulli_quantile(RealType eta, RealType p, const Policy& pol)
{
   BOOST_MATH_STD_USING
   if (eta == 0)
      return p;
   if (eta < -1 && p > 0.5)  // 1 + p expm1(eta) = (1 - p) + p exp(eta), a sum of positive terms
      return log((1 - p) + p * exp(eta)) / eta;
   const RealType x = BOOST_MATH_NAMESPACE::log1p(RealType(p * BOOST_MATH_NAMESPACE::expm1(eta, pol)), pol) / eta;
   return x > 1 ? RealType(1) : x;
}

} // namespace detail

BOOST_MATH_EXPORT template <class RealType, class Policy>
inline RealType cdf(const continuous_bernoulli_distribution<RealType, Policy>& dist, const RealType& x)
{
   constexpr auto function = "boost::math::cdf(const continuous_bernoulli_distribution<%1%>&, %1%)";
   RealType result = 0;
   if (!detail::check_continuous_bernoulli(function, dist.lambda(), &result, Policy()) || !detail::check_continuous_bernoulli_x(function, x, &result, Policy()))
      return result;
   return detail::continuous_bernoulli_cdf(dist.logit(), x, Policy());
}

BOOST_MATH_EXPORT template <class RealType, class Policy>
inline RealType cdf(const complemented2_type<continuous_bernoulli_distribution<RealType, Policy>, RealType>& c)
{
   constexpr auto function = "boost::math::cdf(const complement(continuous_bernoulli_distribution<%1%>&), %1%)";
   RealType result = 0;
   if (!detail::check_continuous_bernoulli(function, c.dist.lambda(), &result, Policy()) || !detail::check_continuous_bernoulli_x(function, c.param, &result, Policy()))
      return result;
   return detail::continuous_bernoulli_cdf(RealType(-c.dist.logit()), RealType(1 - c.param), Policy());
}

BOOST_MATH_EXPORT template <class RealType, class Policy>
inline RealType quantile(const continuous_bernoulli_distribution<RealType, Policy>& dist, const RealType& p)
{
   constexpr auto function = "boost::math::quantile(const continuous_bernoulli_distribution<%1%>&, %1%)";
   RealType result = 0;
   if (!detail::check_continuous_bernoulli(function, dist.lambda(), &result, Policy()) || !detail::check_probability(function, p, &result, Policy()))
      return result;
   return detail::continuous_bernoulli_quantile(dist.logit(), p, Policy());
}

BOOST_MATH_EXPORT template <class RealType, class Policy>
inline RealType quantile(const complemented2_type<continuous_bernoulli_distribution<RealType, Policy>, RealType>& c)
{
   constexpr auto function = "boost::math::quantile(const complement(continuous_bernoulli_distribution<%1%>&), %1%)";
   RealType result = 0;
   if (!detail::check_continuous_bernoulli(function, c.dist.lambda(), &result, Policy()) || !detail::check_probability(function, c.param, &result, Policy()))
      return result;
   return 1 - detail::continuous_bernoulli_quantile(RealType(-c.dist.logit()), c.param, Policy());
}

BOOST_MATH_EXPORT template <class RealType, class Policy>
inline RealType mean(const continuous_bernoulli_distribution<RealType, Policy>& dist)
{
   return RealType(1) / 2 + detail::continuous_bernoulli_g(dist.logit(), 1, Policy());
}

BOOST_MATH_EXPORT template <class RealType, class Policy>
inline RealType variance(const continuous_bernoulli_distribution<RealType, Policy>& dist)
{
   return detail::continuous_bernoulli_g(dist.logit(), 2, Policy());
}

// The density is monotone; when it is uniform (lambda = 1/2) every point is a mode, and this returns the middle.
BOOST_MATH_EXPORT template <class RealType, class Policy>
inline RealType mode(const continuous_bernoulli_distribution<RealType, Policy>& dist)
{
   return dist.logit() > 0 ? RealType(1) : dist.logit() < 0 ? RealType(0) : RealType(dist.logit() + RealType(1) / 2);
}

BOOST_MATH_EXPORT template <class RealType, class Policy>
inline RealType skewness(const continuous_bernoulli_distribution<RealType, Policy>& dist)
{
   BOOST_MATH_STD_USING
   const RealType v = variance(dist);
   return detail::continuous_bernoulli_g(dist.logit(), 3, Policy()) / (v * sqrt(v));
}

BOOST_MATH_EXPORT template <class RealType, class Policy>
inline RealType kurtosis_excess(const continuous_bernoulli_distribution<RealType, Policy>& dist)
{
   const RealType v = variance(dist);
   return detail::continuous_bernoulli_g(dist.logit(), 4, Policy()) / (v * v);
}

BOOST_MATH_EXPORT template <class RealType, class Policy>
inline RealType kurtosis(const continuous_bernoulli_distribution<RealType, Policy>& dist)
{
   return 3 + kurtosis_excess(dist);
}

BOOST_MATH_EXPORT template <class RealType, class Policy>
inline RealType entropy(const continuous_bernoulli_distribution<RealType, Policy>& dist)
{
   return detail::continuous_bernoulli_g(dist.logit(), 0, Policy()) - dist.logit() * detail::continuous_bernoulli_g(dist.logit(), 1, Policy());
}

BOOST_MATH_NAMESPACE_END

// This include must be at the end, after the distribution's own accessors:
#include <boost/math/distributions/detail/derived_accessors.hpp>

#endif

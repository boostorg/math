//  Copyright John Maddock 2006.
//  Copyright Matt Borland 2024.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#ifndef BOOST_STATS_GAMMA_HPP
#define BOOST_STATS_GAMMA_HPP

// http://www.itl.nist.gov/div898/handbook/eda/section3/eda366b.htm
// http://mathworld.wolfram.com/GammaDistribution.html
// http://en.wikipedia.org/wiki/Gamma_distribution

#include <boost/math/tools/config.hpp>
#include <boost/math/tools/tuple.hpp>
#include <boost/math/tools/numeric_limits.hpp>
#include <boost/math/distributions/fwd.hpp>
#include <boost/math/special_functions/gamma.hpp>
#include <boost/math/special_functions/digamma.hpp>
#include <boost/math/distributions/detail/common_error_handling.hpp>
#include <boost/math/distributions/complement.hpp>
#ifndef BOOST_MATH_HAS_GPU_SUPPORT
#include <boost/math/distributions/detail/entropy.hpp>
#endif

BOOST_MATH_NAMESPACE_BEGIN
namespace detail
{

template <class RealType, class Policy>
BOOST_MATH_GPU_ENABLED inline bool check_gamma_shape(
      const char* function,
      RealType shape,
      RealType* result, const Policy& pol)
{
   if((shape <= 0) || !(BOOST_MATH_NAMESPACE::isfinite)(shape))
   {
      *result = policies::raise_domain_error<RealType>(
         function,
         "Shape parameter is %1%, but must be > 0 !", shape, pol);
      return false;
   }
   return true;
}

template <class RealType, class Policy>
BOOST_MATH_GPU_ENABLED inline bool check_gamma_x(
      const char* function,
      RealType const& x,
      RealType* result, const Policy& pol)
{
   if((x < 0) || !(BOOST_MATH_NAMESPACE::isfinite)(x))
   {
      *result = policies::raise_domain_error<RealType>(
         function,
         "Random variate is %1% but must be >= 0 !", x, pol);
      return false;
   }
   return true;
}

template <class RealType, class Policy>
BOOST_MATH_GPU_ENABLED inline bool check_gamma(
      const char* function,
      RealType scale,
      RealType shape,
      RealType* result, const Policy& pol)
{
   return check_scale(function, scale, result, pol) && check_gamma_shape(function, shape, result, pol);
}

} // namespace detail

BOOST_MATH_EXPORT template <class RealType = double, class Policy = policies::policy<> >
class gamma_distribution
{
public:
   using value_type = RealType;
   using policy_type = Policy;

   BOOST_MATH_GPU_ENABLED explicit gamma_distribution(RealType l_shape, RealType l_scale = 1)
      : m_shape(l_shape), m_scale(l_scale)
   {
      RealType result;
      detail::check_gamma("boost::math::gamma_distribution<%1%>::gamma_distribution", l_scale, l_shape, &result, Policy());
   }

   BOOST_MATH_GPU_ENABLED RealType shape()const
   {
      return m_shape;
   }

   BOOST_MATH_GPU_ENABLED RealType scale()const
   {
      return m_scale;
   }
private:
   //
   // Data members:
   //
   RealType m_shape;     // distribution shape
   RealType m_scale;     // distribution scale
};

// NO typedef because of clash with name of gamma function.

#ifdef __cpp_deduction_guides
BOOST_MATH_EXPORT template <class RealType>
gamma_distribution(RealType)->gamma_distribution<typename BOOST_MATH_NAMESPACE::tools::promote_args<RealType>::type>;
BOOST_MATH_EXPORT template <class RealType>
gamma_distribution(RealType,RealType)->gamma_distribution<typename BOOST_MATH_NAMESPACE::tools::promote_args<RealType>::type>;
#endif

BOOST_MATH_EXPORT template <class RealType, class Policy>
BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::pair<RealType, RealType> range(const gamma_distribution<RealType, Policy>& /* dist */)
{ // Range of permissible values for random variable x.
   using BOOST_MATH_NAMESPACE::tools::max_value;
   return BOOST_MATH_NAMESPACE::pair<RealType, RealType>(static_cast<RealType>(0), max_value<RealType>());
}

BOOST_MATH_EXPORT template <class RealType, class Policy>
BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::pair<RealType, RealType> support(const gamma_distribution<RealType, Policy>& /* dist */)
{ // Range of supported values for random variable x.
   // This is range where cdf rises from 0 to 1, and outside it, the pdf is zero.
   using BOOST_MATH_NAMESPACE::tools::max_value;
   using BOOST_MATH_NAMESPACE::tools::min_value;
   return BOOST_MATH_NAMESPACE::pair<RealType, RealType>(min_value<RealType>(),  max_value<RealType>());
}

BOOST_MATH_EXPORT template <class RealType, class Policy>
BOOST_MATH_GPU_ENABLED inline RealType pdf(const gamma_distribution<RealType, Policy>& dist, const RealType& x)
{
   BOOST_MATH_STD_USING  // for ADL of std functions

   constexpr auto function = "boost::math::pdf(const gamma_distribution<%1%>&, %1%)";

   RealType shape = dist.shape();
   RealType scale = dist.scale();

   RealType result = 0;
   if(false == detail::check_gamma(function, scale, shape, &result, Policy()))
      return result;
   if(false == detail::check_gamma_x(function, x, &result, Policy()))
      return result;

   if(x == 0)
   {
      if(shape < 1)
         return policies::raise_overflow_error<RealType>(function, 0, Policy());  // The density is infinite at 0
      return shape == 1 ? RealType(1 / scale) : RealType(0);
   }
   result = gamma_p_derivative(shape, x / scale, Policy()) / scale;
   return result;
} // pdf

BOOST_MATH_EXPORT template <class RealType, class Policy>
BOOST_MATH_GPU_ENABLED inline RealType logpdf(const gamma_distribution<RealType, Policy>& dist, const RealType& x)
{
   BOOST_MATH_STD_USING  // for ADL of std functions
   using BOOST_MATH_NAMESPACE::lgamma;

   constexpr auto function = "boost::math::logpdf(const gamma_distribution<%1%>&, %1%)";

   RealType k = dist.shape();
   RealType theta = dist.scale();

   RealType result = -BOOST_MATH_NAMESPACE::numeric_limits<RealType>::infinity();
   if(false == detail::check_gamma(function, theta, k, &result, Policy()))
      return result;
   if(false == detail::check_gamma_x(function, x, &result, Policy()))
      return result;

   if(x == 0)
   {
      if(k < 1)
         return policies::raise_overflow_error<RealType>(function, 0, Policy());  // The density is infinite at 0
      return k == 1 ? -log(theta) : result;
   }

   result = -k*log(theta) + (k-1)*log(x) - lgamma(k) - (x/theta);
   
   return result;
} // logpdf

BOOST_MATH_EXPORT template <class RealType, class Policy>
BOOST_MATH_GPU_ENABLED inline RealType stein_score(const gamma_distribution<RealType, Policy>& dist, const RealType& x)
{
   constexpr auto function = "boost::math::stein_score(const gamma_distribution<%1%>&, %1%)";

   RealType shape = dist.shape();
   RealType scale = dist.scale();

   RealType result = 0;
   if(false == detail::check_gamma(function, scale, shape, &result, Policy()))
      return result;
   if(false == detail::check_gamma_x(function, x, &result, Policy()))
      return result;

   if((x == 0) && (shape != 1))
   {
      result = policies::raise_overflow_error<RealType>(function, nullptr, Policy());
      return shape < 1 ? RealType(-result) : result;
   }
   return shape == 1 ? RealType(-1 / scale) : RealType((shape - 1) / x - 1 / scale);
} // stein_score

BOOST_MATH_EXPORT template <class RealType, class Policy>
BOOST_MATH_GPU_ENABLED inline RealType cdf(const gamma_distribution<RealType, Policy>& dist, const RealType& x)
{
   BOOST_MATH_STD_USING  // for ADL of std functions

   constexpr auto function = "boost::math::cdf(const gamma_distribution<%1%>&, %1%)";

   RealType shape = dist.shape();
   RealType scale = dist.scale();

   RealType result = 0;
   if(false == detail::check_gamma(function, scale, shape, &result, Policy()))
      return result;
   if(false == detail::check_gamma_x(function, x, &result, Policy()))
      return result;

   result = BOOST_MATH_NAMESPACE::gamma_p(shape, x / scale, Policy());
   return result;
} // cdf

BOOST_MATH_EXPORT template <class RealType, class Policy>
BOOST_MATH_GPU_ENABLED inline RealType quantile(const gamma_distribution<RealType, Policy>& dist, const RealType& p)
{
   BOOST_MATH_STD_USING  // for ADL of std functions

   constexpr auto function = "boost::math::quantile(const gamma_distribution<%1%>&, %1%)";

   RealType shape = dist.shape();
   RealType scale = dist.scale();

   RealType result = 0;
   if(false == detail::check_gamma(function, scale, shape, &result, Policy()))
      return result;
   if(false == detail::check_probability(function, p, &result, Policy()))
      return result;

   if(p == 1)
      return policies::raise_overflow_error<RealType>(function, 0, Policy());

   result = gamma_p_inv(shape, p, Policy()) * scale;

   return result;
}

BOOST_MATH_EXPORT template <class RealType, class Policy>
BOOST_MATH_GPU_ENABLED inline RealType cdf(const complemented2_type<gamma_distribution<RealType, Policy>, RealType>& c)
{
   BOOST_MATH_STD_USING  // for ADL of std functions

   constexpr auto function = "boost::math::quantile(const gamma_distribution<%1%>&, %1%)";

   RealType shape = c.dist.shape();
   RealType scale = c.dist.scale();

   RealType result = 0;
   if(false == detail::check_gamma(function, scale, shape, &result, Policy()))
      return result;
   if(false == detail::check_gamma_x(function, c.param, &result, Policy()))
      return result;

   result = gamma_q(shape, c.param / scale, Policy());

   return result;
}

BOOST_MATH_EXPORT template <class RealType, class Policy>
BOOST_MATH_GPU_ENABLED inline RealType logcdf(const gamma_distribution<RealType, Policy>& dist, const RealType& x)
{
   constexpr auto function = "boost::math::logcdf(const gamma_distribution<%1%>&, %1%)";
   RealType shape = dist.shape();
   RealType scale = dist.scale();
   RealType result = 0;
   if(false == detail::check_gamma(function, scale, shape, &result, Policy()))
      return result;
   if(false == detail::check_gamma_x(function, x, &result, Policy()))
      return result;
   return BOOST_MATH_NAMESPACE::lgamma_p(shape, x / scale, Policy());
}

BOOST_MATH_EXPORT template <class RealType, class Policy>
BOOST_MATH_GPU_ENABLED inline RealType logcdf(const complemented2_type<gamma_distribution<RealType, Policy>, RealType>& c)
{
   constexpr auto function = "boost::math::logcdf(const gamma_distribution<%1%>&, %1%)";
   RealType shape = c.dist.shape();
   RealType scale = c.dist.scale();
   RealType result = 0;
   if(false == detail::check_gamma(function, scale, shape, &result, Policy()))
      return result;
   if(false == detail::check_gamma_x(function, c.param, &result, Policy()))
      return result;
   return BOOST_MATH_NAMESPACE::lgamma_q(shape, c.param / scale, Policy());
}

BOOST_MATH_EXPORT template <class RealType, class Policy>
BOOST_MATH_GPU_ENABLED inline RealType quantile(const complemented2_type<gamma_distribution<RealType, Policy>, RealType>& c)
{
   BOOST_MATH_STD_USING  // for ADL of std functions

   constexpr auto function = "boost::math::quantile(const gamma_distribution<%1%>&, %1%)";

   RealType shape = c.dist.shape();
   RealType scale = c.dist.scale();
   RealType q = c.param;

   RealType result = 0;
   if(false == detail::check_gamma(function, scale, shape, &result, Policy()))
      return result;
   if(false == detail::check_probability(function, q, &result, Policy()))
      return result;

   if(q == 0)
      return policies::raise_overflow_error<RealType>(function, 0, Policy());

   result = gamma_q_inv(shape, q, Policy()) * scale;

   return result;
}

BOOST_MATH_EXPORT template <class RealType, class Policy>
BOOST_MATH_GPU_ENABLED inline RealType mean(const gamma_distribution<RealType, Policy>& dist)
{
   BOOST_MATH_STD_USING  // for ADL of std functions

   constexpr auto function = "boost::math::mean(const gamma_distribution<%1%>&)";

   RealType shape = dist.shape();
   RealType scale = dist.scale();

   RealType result = 0;
   if(false == detail::check_gamma(function, scale, shape, &result, Policy()))
      return result;

   result = shape * scale;
   return result;
}

BOOST_MATH_EXPORT template <class RealType, class Policy>
BOOST_MATH_GPU_ENABLED inline RealType variance(const gamma_distribution<RealType, Policy>& dist)
{
   BOOST_MATH_STD_USING  // for ADL of std functions

   constexpr auto function = "boost::math::variance(const gamma_distribution<%1%>&)";

   RealType shape = dist.shape();
   RealType scale = dist.scale();

   RealType result = 0;
   if(false == detail::check_gamma(function, scale, shape, &result, Policy()))
      return result;

   result = shape * scale * scale;
   return result;
}

BOOST_MATH_EXPORT template <class RealType, class Policy>
BOOST_MATH_GPU_ENABLED inline RealType mode(const gamma_distribution<RealType, Policy>& dist)
{
   BOOST_MATH_STD_USING  // for ADL of std functions

   constexpr auto function = "boost::math::mode(const gamma_distribution<%1%>&)";

   RealType shape = dist.shape();
   RealType scale = dist.scale();

   RealType result = 0;
   if(false == detail::check_gamma(function, scale, shape, &result, Policy()))
      return result;

   if(shape < 1)
      return policies::raise_domain_error<RealType>(
         function,
         "The mode of the gamma distribution is only defined for values of the shape parameter >= 1, but got %1%.",
         shape, Policy());

   result = (shape - 1) * scale;
   return result;
}

//template <class RealType, class Policy>
//inline RealType median(const gamma_distribution<RealType, Policy>& dist)
//{  // Rely on default definition in derived accessors.
//}

BOOST_MATH_EXPORT template <class RealType, class Policy>
BOOST_MATH_GPU_ENABLED inline RealType skewness(const gamma_distribution<RealType, Policy>& dist)
{
   BOOST_MATH_STD_USING  // for ADL of std functions

   constexpr auto function = "boost::math::skewness(const gamma_distribution<%1%>&)";

   RealType shape = dist.shape();
   RealType scale = dist.scale();

   RealType result = 0;
   if(false == detail::check_gamma(function, scale, shape, &result, Policy()))
      return result;

   result = 2 / sqrt(shape);
   return result;
}

BOOST_MATH_EXPORT template <class RealType, class Policy>
BOOST_MATH_GPU_ENABLED inline RealType kurtosis_excess(const gamma_distribution<RealType, Policy>& dist)
{
   BOOST_MATH_STD_USING  // for ADL of std functions

   constexpr auto function = "boost::math::kurtosis_excess(const gamma_distribution<%1%>&)";

   RealType shape = dist.shape();
   RealType scale = dist.scale();

   RealType result = 0;
   if(false == detail::check_gamma(function, scale, shape, &result, Policy()))
      return result;

   result = 6 / shape;
   return result;
}

BOOST_MATH_EXPORT template <class RealType, class Policy>
BOOST_MATH_GPU_ENABLED inline RealType kurtosis(const gamma_distribution<RealType, Policy>& dist)
{
   return kurtosis_excess(dist) + 3;
}

#ifndef BOOST_MATH_HAS_GPU_SUPPORT
BOOST_MATH_EXPORT template <class RealType, class Policy>
inline RealType entropy(const gamma_distribution<RealType, Policy>& dist)
{
   BOOST_MATH_STD_USING
   // k + log(theta) + lgamma(k) + (1 - k) digamma(k), whose terms cancel to ~log(k)/2 for large k:
   return log(dist.scale()) + detail::gamma_entropy_unit_scale(dist.shape(), Policy());
}
#else
BOOST_MATH_EXPORT template <class RealType, class Policy>
BOOST_MATH_GPU_ENABLED inline RealType entropy(const gamma_distribution<RealType, Policy>& dist)
{
   BOOST_MATH_STD_USING

   RealType k = dist.shape();
   RealType theta = dist.scale();
   if (k < 10)
   {
      return k + log(theta) + BOOST_MATH_NAMESPACE::lgamma(k) + (1-k)*digamma(k);
   }
   // The same Stirling form as the host path, with the first ten Bernoulli numbers written out (Bernoulli
   // numbers are not available on the device): r(k) = sum B_2j (1/((2j-1) k^(2j-1)) - 1/(2j k^2j)), whose
   // tenth term is below 2e-16 of the sum for k >= 10.
   constexpr double b2j[10] = {1.0 / 6, -1.0 / 30, 1.0 / 42, -1.0 / 30, 5.0 / 66, -691.0 / 2730, 7.0 / 6,
                               -3617.0 / 510, 43867.0 / 798, -174611.0 / 330};
   RealType r = 0;
   RealType k_power = k; // k^(2j - 1)
   for (int j = 1; j <= 10; ++j)
   {
      RealType b = static_cast<RealType>(b2j[j - 1]);
      r += b / ((2 * j - 1) * k_power) - b / (2 * j * k_power * k);
      k_power *= k * k;
   }
   return log(theta) + log(k) / 2 + constants::log_root_two_pi<RealType>() + constants::half<RealType>() - 1 / (2 * k) + r;
}
#endif

BOOST_MATH_NAMESPACE_END

// This include must be at the end, *after* the accessors
// for this distribution have been defined, in order to
// keep compilers that support two-phase lookup happy.
#include <boost/math/distributions/detail/derived_accessors.hpp>

#endif // BOOST_STATS_GAMMA_HPP



//  Copyright John Maddock 2006.
//  Copyright Matt Borland 2024.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#ifndef BOOST_STATS_WEIBULL_HPP
#define BOOST_STATS_WEIBULL_HPP

// http://www.itl.nist.gov/div898/handbook/eda/section3/eda3668.htm
// http://mathworld.wolfram.com/WeibullDistribution.html

#include <boost/math/tools/config.hpp>
#include <boost/math/tools/numeric_limits.hpp>
#include <boost/math/tools/type_traits.hpp>
#include <boost/math/tools/cstdint.hpp>
#include <boost/math/distributions/fwd.hpp>
#include <boost/math/special_functions/gamma.hpp>
#include <boost/math/special_functions/log1p.hpp>
#include <boost/math/special_functions/expm1.hpp>
#include <boost/math/tools/rational.hpp>
#include <boost/math/tools/big_constant.hpp>
#include <boost/math/distributions/detail/common_error_handling.hpp>
#include <boost/math/distributions/complement.hpp>

BOOST_MATH_NAMESPACE_BEGIN
namespace detail{

template <class RealType, class Policy>
BOOST_MATH_GPU_ENABLED inline bool check_weibull_shape(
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
BOOST_MATH_GPU_ENABLED inline bool check_weibull_x(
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
BOOST_MATH_GPU_ENABLED inline bool check_weibull(
      const char* function,
      RealType scale,
      RealType shape,
      RealType* result, const Policy& pol)
{
   return check_scale(function, scale, result, pol) && check_weibull_shape(function, shape, result, pol);
}

} // namespace detail

BOOST_MATH_EXPORT template <class RealType = double, class Policy = policies::policy<> >
class weibull_distribution
{
public:
   using value_type = RealType;
   using policy_type = Policy;

   BOOST_MATH_GPU_ENABLED explicit weibull_distribution(RealType l_shape, RealType l_scale = 1)
      : m_shape(l_shape), m_scale(l_scale)
   {
      RealType result;
      detail::check_weibull("boost::math::weibull_distribution<%1%>::weibull_distribution", l_scale, l_shape, &result, Policy());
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

BOOST_MATH_EXPORT using weibull = weibull_distribution<double>;

#ifdef __cpp_deduction_guides
BOOST_MATH_EXPORT template <class RealType>
weibull_distribution(RealType)->weibull_distribution<typename BOOST_MATH_NAMESPACE::tools::promote_args<RealType>::type>;
BOOST_MATH_EXPORT template <class RealType>
weibull_distribution(RealType,RealType)->weibull_distribution<typename BOOST_MATH_NAMESPACE::tools::promote_args<RealType>::type>;
#endif

BOOST_MATH_EXPORT template <class RealType, class Policy>
BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::pair<RealType, RealType> range(const weibull_distribution<RealType, Policy>& /*dist*/)
{ // Range of permissible values for random variable x.
   using BOOST_MATH_NAMESPACE::tools::max_value;
   return BOOST_MATH_NAMESPACE::pair<RealType, RealType>(static_cast<RealType>(0), max_value<RealType>());
}

BOOST_MATH_EXPORT template <class RealType, class Policy>
BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::pair<RealType, RealType> support(const weibull_distribution<RealType, Policy>& /*dist*/)
{ // Range of supported values for random variable x.
   // This is range where cdf rises from 0 to 1, and outside it, the pdf is zero.
   using BOOST_MATH_NAMESPACE::tools::max_value;
   using BOOST_MATH_NAMESPACE::tools::min_value;
   return BOOST_MATH_NAMESPACE::pair<RealType, RealType>(min_value<RealType>(),  max_value<RealType>());
   // A discontinuity at x == 0, so only support down to min_value.
}

BOOST_MATH_EXPORT template <class RealType, class Policy>
BOOST_MATH_GPU_ENABLED inline RealType pdf(const weibull_distribution<RealType, Policy>& dist, const RealType& x)
{
   BOOST_MATH_STD_USING  // for ADL of std functions

   constexpr auto function = "boost::math::pdf(const weibull_distribution<%1%>, %1%)";

   RealType shape = dist.shape();
   RealType scale = dist.scale();

   RealType result = 0;
   if(false == detail::check_weibull(function, scale, shape, &result, Policy()))
      return result;
   if(false == detail::check_weibull_x(function, x, &result, Policy()))
      return result;

   if(x == 0)
   {
      if(shape == 1)
      {
         return 1 / scale;
      }
      if(shape > 1)
      {
         return 0;
      }
      return policies::raise_overflow_error<RealType>(function, 0, Policy());
   }
   result = exp(-pow(x / scale, shape));
   result *= pow(x / scale, shape - 1) * shape / scale;

   return result;
}

BOOST_MATH_EXPORT template <class RealType, class Policy>
BOOST_MATH_GPU_ENABLED inline RealType logpdf(const weibull_distribution<RealType, Policy>& dist, const RealType& x)
{
   BOOST_MATH_STD_USING  // for ADL of std functions

   constexpr auto function = "boost::math::logpdf(const weibull_distribution<%1%>, %1%)";

   RealType shape = dist.shape();
   RealType scale = dist.scale();

   RealType result = 0;
   if(false == detail::check_weibull(function, scale, shape, &result, Policy()))
      return result;
   if(false == detail::check_weibull_x(function, x, &result, Policy()))
      return result;

   if(x == 0)
   {
      if(shape == 1)
      {
         return log(1 / scale);
      }
      // pdf(0) is zero, so its log is an exact -infinity, which goes to the overflow policy:
      if(shape > 1)
      {
         return -policies::raise_overflow_error<RealType>(function, nullptr, Policy());
      }
      return policies::raise_overflow_error<RealType>(function, 0, Policy());
   }
   
   result = log(shape) - shape * log(scale) + log(x) * (shape - 1) - pow(x / scale, shape);

   return result;
}

BOOST_MATH_EXPORT template <class RealType, class Policy>
BOOST_MATH_GPU_ENABLED inline RealType stein_score(const weibull_distribution<RealType, Policy>& dist, const RealType& x)
{
   BOOST_MATH_STD_USING  // for ADL of std functions

   constexpr auto function = "boost::math::stein_score(const weibull_distribution<%1%>, %1%)";

   RealType shape = dist.shape();
   RealType scale = dist.scale();

   RealType result = 0;
   if(false == detail::check_weibull(function, scale, shape, &result, Policy()))
      return result;
   if(false == detail::check_weibull_x(function, x, &result, Policy()))
      return result;

   if(shape == 1)
   {
      return -1 / scale;
   }
   if(x == 0)
   {
      result = policies::raise_overflow_error<RealType>(function, nullptr, Policy());
      return shape < 1 ? RealType(-result) : result;
   }
   return (shape - 1) / x - pow(x / scale, shape - 1) * shape / scale;
}

BOOST_MATH_EXPORT template <class RealType, class Policy>
BOOST_MATH_GPU_ENABLED inline RealType cdf(const weibull_distribution<RealType, Policy>& dist, const RealType& x)
{
   BOOST_MATH_STD_USING  // for ADL of std functions

   constexpr auto function = "boost::math::cdf(const weibull_distribution<%1%>, %1%)";

   RealType shape = dist.shape();
   RealType scale = dist.scale();

   RealType result = 0;
   if(false == detail::check_weibull(function, scale, shape, &result, Policy()))
      return result;
   if(false == detail::check_weibull_x(function, x, &result, Policy()))
      return result;

   result = -BOOST_MATH_NAMESPACE::expm1(-pow(x / scale, shape), Policy());

   return result;
}

BOOST_MATH_EXPORT template <class RealType, class Policy>
BOOST_MATH_GPU_ENABLED inline RealType logcdf(const weibull_distribution<RealType, Policy>& dist, const RealType& x)
{
   BOOST_MATH_STD_USING  // for ADL of std functions

   constexpr auto function = "boost::math::logcdf(const weibull_distribution<%1%>, %1%)";

   RealType shape = dist.shape();
   RealType scale = dist.scale();

   RealType result = 0;
   if(false == detail::check_weibull(function, scale, shape, &result, Policy()))
      return result;
   if(false == detail::check_weibull_x(function, x, &result, Policy()))
      return result;

   RealType t = pow(x / scale, shape);
   result = (t > 0) && (t < 0.5f) ? log(-BOOST_MATH_NAMESPACE::expm1(-t, Policy())) : log1p(-exp(-t), Policy());

   return result;
}

BOOST_MATH_EXPORT template <class RealType, class Policy>
BOOST_MATH_GPU_ENABLED inline RealType quantile(const weibull_distribution<RealType, Policy>& dist, const RealType& p)
{
   BOOST_MATH_STD_USING  // for ADL of std functions

   constexpr auto function = "boost::math::quantile(const weibull_distribution<%1%>, %1%)";

   RealType shape = dist.shape();
   RealType scale = dist.scale();

   RealType result = 0;
   if(false == detail::check_weibull(function, scale, shape, &result, Policy()))
      return result;
   if(false == detail::check_probability(function, p, &result, Policy()))
      return result;

   if(p == 1)
      return policies::raise_overflow_error<RealType>(function, 0, Policy());

   result = scale * pow(-BOOST_MATH_NAMESPACE::log1p(-p, Policy()), 1 / shape);

   return result;
}

BOOST_MATH_EXPORT template <class RealType, class Policy>
BOOST_MATH_GPU_ENABLED inline RealType cdf(const complemented2_type<weibull_distribution<RealType, Policy>, RealType>& c)
{
   BOOST_MATH_STD_USING  // for ADL of std functions

   constexpr auto function = "boost::math::cdf(const weibull_distribution<%1%>, %1%)";

   RealType shape = c.dist.shape();
   RealType scale = c.dist.scale();

   RealType result = 0;
   if(false == detail::check_weibull(function, scale, shape, &result, Policy()))
      return result;
   if(false == detail::check_weibull_x(function, c.param, &result, Policy()))
      return result;

   result = exp(-pow(c.param / scale, shape));

   return result;
}

BOOST_MATH_EXPORT template <class RealType, class Policy>
BOOST_MATH_GPU_ENABLED inline RealType logcdf(const complemented2_type<weibull_distribution<RealType, Policy>, RealType>& c)
{
   BOOST_MATH_STD_USING  // for ADL of std functions

   constexpr auto function = "boost::math::logcdf(const weibull_distribution<%1%>, %1%)";

   RealType shape = c.dist.shape();
   RealType scale = c.dist.scale();

   RealType result = 0;
   if(false == detail::check_weibull(function, scale, shape, &result, Policy()))
      return result;
   if(false == detail::check_weibull_x(function, c.param, &result, Policy()))
      return result;

   result = -pow(c.param / scale, shape);

   return result;
}

BOOST_MATH_EXPORT template <class RealType, class Policy>
BOOST_MATH_GPU_ENABLED inline RealType quantile(const complemented2_type<weibull_distribution<RealType, Policy>, RealType>& c)
{
   BOOST_MATH_STD_USING  // for ADL of std functions

   constexpr auto function = "boost::math::quantile(const weibull_distribution<%1%>, %1%)";

   RealType shape = c.dist.shape();
   RealType scale = c.dist.scale();
   RealType q = c.param;

   RealType result = 0;
   if(false == detail::check_weibull(function, scale, shape, &result, Policy()))
      return result;
   if(false == detail::check_probability(function, q, &result, Policy()))
      return result;

   if(q == 0)
      return policies::raise_overflow_error<RealType>(function, 0, Policy());

   result = scale * pow(-log(q), 1 / shape);

   return result;
}

BOOST_MATH_EXPORT template <class RealType, class Policy>
BOOST_MATH_GPU_ENABLED inline RealType mean(const weibull_distribution<RealType, Policy>& dist)
{
   BOOST_MATH_STD_USING  // for ADL of std functions

   constexpr auto function = "boost::math::mean(const weibull_distribution<%1%>)";

   RealType shape = dist.shape();
   RealType scale = dist.scale();

   RealType result = 0;
   if(false == detail::check_weibull(function, scale, shape, &result, Policy()))
      return result;

   result = scale * BOOST_MATH_NAMESPACE::tgamma(1 + 1 / shape, Policy());
   return result;
}

BOOST_MATH_EXPORT template <class RealType, class Policy>
BOOST_MATH_GPU_ENABLED inline RealType variance(const weibull_distribution<RealType, Policy>& dist)
{
   RealType shape = dist.shape();
   RealType scale = dist.scale();

   constexpr auto function = "boost::math::variance(const weibull_distribution<%1%>)";

   RealType result = 0;
   if(false == detail::check_weibull(function, scale, shape, &result, Policy()))
   {
      return result;
   }
   if((shape >= 8) && (policies::digits<RealType, Policy>() <= 64))
   {
      // The gamma functions below cancel like shape^-2 (shape^-3 and shape^-4 for the skewness and kurtosis),
      // so use Chebyshev interpolants in 1 / shape on [0, 1/8], accurate to 2^-64, here of variance * (shape / scale)^2:
      BOOST_MATH_STATIC const RealType a[17] = {
         BOOST_MATH_BIG_CONSTANT(RealType, 64, 1.644934066848226436469e0),
         BOOST_MATH_BIG_CONSTANT(RealType, 64, -4.303077228549151602046e0),
         BOOST_MATH_BIG_CONSTANT(RealType, 64, 1.171833917721886740978e1),
         BOOST_MATH_BIG_CONSTANT(RealType, 64, -2.653141916463592804942e1),
         BOOST_MATH_BIG_CONSTANT(RealType, 64, 5.767611285893503903617e1),
         BOOST_MATH_BIG_CONSTANT(RealType, 64, -1.206254076816656095766e2),
         BOOST_MATH_BIG_CONSTANT(RealType, 64, 2.476583961483774971332e2),
         BOOST_MATH_BIG_CONSTANT(RealType, 64, -5.026496179392162466644e2),
         BOOST_MATH_BIG_CONSTANT(RealType, 64, 1.013649031351556221274e3),
         BOOST_MATH_BIG_CONSTANT(RealType, 64, -2.036503083688958287517e3),
         BOOST_MATH_BIG_CONSTANT(RealType, 64, 4.080924097860977139288e3),
         BOOST_MATH_BIG_CONSTANT(RealType, 64, -8.141402605535523904943e3),
         BOOST_MATH_BIG_CONSTANT(RealType, 64, 1.598553784292929606380e4),
         BOOST_MATH_BIG_CONSTANT(RealType, 64, -2.977425487938720522339e4),
         BOOST_MATH_BIG_CONSTANT(RealType, 64, 4.833654622289745509720e4),
         BOOST_MATH_BIG_CONSTANT(RealType, 64, -5.828628628964753022908e4),
         BOOST_MATH_BIG_CONSTANT(RealType, 64, 3.730500443263936055636e4),
      };
      result = scale / shape;
      return result * result * tools::evaluate_polynomial(a, RealType(1 / shape));
   }
   result = BOOST_MATH_NAMESPACE::tgamma(1 + 1 / shape, Policy());
   result *= -result;
   result += BOOST_MATH_NAMESPACE::tgamma(1 + 2 / shape, Policy());
   result *= scale * scale;
   return result;
}

BOOST_MATH_EXPORT template <class RealType, class Policy>
BOOST_MATH_GPU_ENABLED inline RealType mode(const weibull_distribution<RealType, Policy>& dist)
{
   BOOST_MATH_STD_USING  // for ADL of std function pow.

   constexpr auto function = "boost::math::mode(const weibull_distribution<%1%>)";

   RealType shape = dist.shape();
   RealType scale = dist.scale();

   RealType result = 0;
   if(false == detail::check_weibull(function, scale, shape, &result, Policy()))
   {
      return result;
   }
   if(shape <= 1)
      return 0;
   result = scale * pow((shape - 1) / shape, 1 / shape);
   return result;
}

BOOST_MATH_EXPORT template <class RealType, class Policy>
BOOST_MATH_GPU_ENABLED inline RealType median(const weibull_distribution<RealType, Policy>& dist)
{
   BOOST_MATH_STD_USING  // for ADL of std function pow.

   constexpr auto function = "boost::math::median(const weibull_distribution<%1%>)";

   RealType shape = dist.shape(); // Wikipedia k
   RealType scale = dist.scale(); // Wikipedia lambda

   RealType result = 0;
   if(false == detail::check_weibull(function, scale, shape, &result, Policy()))
   {
      return result;
   }
   using BOOST_MATH_NAMESPACE::constants::ln_two;
   result = scale * pow(ln_two<RealType>(), 1 / shape);
   return result;
}

BOOST_MATH_EXPORT template <class RealType, class Policy>
BOOST_MATH_GPU_ENABLED inline RealType skewness(const weibull_distribution<RealType, Policy>& dist)
{
   BOOST_MATH_STD_USING  // for ADL of std functions

   constexpr auto function = "boost::math::skewness(const weibull_distribution<%1%>)";

   RealType shape = dist.shape();
   RealType scale = dist.scale();

   RealType result = 0;
   if(false == detail::check_weibull(function, scale, shape, &result, Policy()))
   {
      return result;
   }
   if((shape >= 8) && (policies::digits<RealType, Policy>() <= 64))
   {
      BOOST_MATH_STATIC const RealType a[19] = {
         BOOST_MATH_BIG_CONSTANT(RealType, 64, -1.139547099404648657490e0),
         BOOST_MATH_BIG_CONSTANT(RealType, 64, 5.966612412667091225319e0),
         BOOST_MATH_BIG_CONSTANT(RealType, 64, -1.227978665898369272426e1),
         BOOST_MATH_BIG_CONSTANT(RealType, 64, 3.622426785110092719403e1),
         BOOST_MATH_BIG_CONSTANT(RealType, 64, -1.060770959225471524335e2),
         BOOST_MATH_BIG_CONSTANT(RealType, 64, 3.155488264400893609693e2),
         BOOST_MATH_BIG_CONSTANT(RealType, 64, -9.425587636665680574183e2),
         BOOST_MATH_BIG_CONSTANT(RealType, 64, 2.821493589438588940915e3),
         BOOST_MATH_BIG_CONSTANT(RealType, 64, -8.454611353085449556024e3),
         BOOST_MATH_BIG_CONSTANT(RealType, 64, 2.534669825567988513168e4),
         BOOST_MATH_BIG_CONSTANT(RealType, 64, -7.598904222925291007873e4),
         BOOST_MATH_BIG_CONSTANT(RealType, 64, 2.274868693332358397065e5),
         BOOST_MATH_BIG_CONSTANT(RealType, 64, -6.763418427662435121249e5),
         BOOST_MATH_BIG_CONSTANT(RealType, 64, 1.964374844609232184551e6),
         BOOST_MATH_BIG_CONSTANT(RealType, 64, -5.368606244857251125426e6),
         BOOST_MATH_BIG_CONSTANT(RealType, 64, 1.292361170025747179703e7),
         BOOST_MATH_BIG_CONSTANT(RealType, 64, -2.481137348464130617269e7),
         BOOST_MATH_BIG_CONSTANT(RealType, 64, 3.263150806938194279142e7),
         BOOST_MATH_BIG_CONSTANT(RealType, 64, -2.145625441487328225924e7),
      };
      return tools::evaluate_polynomial(a, RealType(1 / shape));
   }

   RealType g1 = BOOST_MATH_NAMESPACE::tgamma(1 + 1 / shape, Policy());
   RealType g2 = BOOST_MATH_NAMESPACE::tgamma(1 + 2 / shape, Policy());
   RealType g3 = BOOST_MATH_NAMESPACE::tgamma(1 + 3 / shape, Policy());
   RealType d = pow(g2 - g1 * g1, RealType(1.5));

   result = (2 * g1 * g1 * g1 - 3 * g1 * g2 + g3) / d;
   return result;
}

BOOST_MATH_EXPORT template <class RealType, class Policy>
BOOST_MATH_GPU_ENABLED inline RealType kurtosis_excess(const weibull_distribution<RealType, Policy>& dist)
{
   BOOST_MATH_STD_USING  // for ADL of std functions

   constexpr auto function = "boost::math::kurtosis_excess(const weibull_distribution<%1%>)";

   RealType shape = dist.shape();
   RealType scale = dist.scale();

   RealType result = 0;
   if(false == detail::check_weibull(function, scale, shape, &result, Policy()))
      return result;
   if((shape >= 8) && (policies::digits<RealType, Policy>() <= 64))
   {
      BOOST_MATH_STATIC const RealType a[22] = {
         BOOST_MATH_BIG_CONSTANT(RealType, 64, 2.399999999999999999997e0),
         BOOST_MATH_BIG_CONSTANT(RealType, 64, -2.891768834079962469804e1),
         BOOST_MATH_BIG_CONSTANT(RealType, 64, 1.526160330055421995248e2),
         BOOST_MATH_BIG_CONSTANT(RealType, 64, -6.664483298159435027805e2),
         BOOST_MATH_BIG_CONSTANT(RealType, 64, 2.877876767654476901822e3),
         BOOST_MATH_BIG_CONSTANT(RealType, 64, -1.212083074855005207599e4),
         BOOST_MATH_BIG_CONSTANT(RealType, 64, 5.032642871167906227690e4),
         BOOST_MATH_BIG_CONSTANT(RealType, 64, -2.068298455129836505527e5),
         BOOST_MATH_BIG_CONSTANT(RealType, 64, 8.438957353502269938416e5),
         BOOST_MATH_BIG_CONSTANT(RealType, 64, -3.425297546690017637761e6),
         BOOST_MATH_BIG_CONSTANT(RealType, 64, 1.384979660493318948479e7),
         BOOST_MATH_BIG_CONSTANT(RealType, 64, -5.583098707071129941252e7),
         BOOST_MATH_BIG_CONSTANT(RealType, 64, 2.243341236305659476065e8),
         BOOST_MATH_BIG_CONSTANT(RealType, 64, -8.957965654616225139436e8),
         BOOST_MATH_BIG_CONSTANT(RealType, 64, 3.521021436396860034818e9),
         BOOST_MATH_BIG_CONSTANT(RealType, 64, -1.333373496611931520028e10),
         BOOST_MATH_BIG_CONSTANT(RealType, 64, 4.687093836067070087196e10),
         BOOST_MATH_BIG_CONSTANT(RealType, 64, -1.450615019401447529648e11),
         BOOST_MATH_BIG_CONSTANT(RealType, 64, 3.694510585982005935251e11),
         BOOST_MATH_BIG_CONSTANT(RealType, 64, -7.090919306022661860210e11),
         BOOST_MATH_BIG_CONSTANT(RealType, 64, 8.954968522811007224979e11),
         BOOST_MATH_BIG_CONSTANT(RealType, 64, -5.511814930481035298948e11),
      };
      return tools::evaluate_polynomial(a, RealType(1 / shape));
   }

   RealType g1 = BOOST_MATH_NAMESPACE::tgamma(1 + 1 / shape, Policy());
   RealType g2 = BOOST_MATH_NAMESPACE::tgamma(1 + 2 / shape, Policy());
   RealType g3 = BOOST_MATH_NAMESPACE::tgamma(1 + 3 / shape, Policy());
   RealType g4 = BOOST_MATH_NAMESPACE::tgamma(1 + 4 / shape, Policy());
   RealType g1_2 = g1 * g1;
   RealType g1_4 = g1_2 * g1_2;
   RealType d = g2 - g1_2;
   d *= d;

   result = -6 * g1_4 + 12 * g1_2 * g2 - 3 * g2 * g2 - 4 * g1 * g3 + g4;
   result /= d;
   return result;
}

BOOST_MATH_EXPORT template <class RealType, class Policy>
BOOST_MATH_GPU_ENABLED inline RealType kurtosis(const weibull_distribution<RealType, Policy>& dist)
{
   return kurtosis_excess(dist) + 3;
}

BOOST_MATH_EXPORT template <class RealType, class Policy>
BOOST_MATH_GPU_ENABLED inline RealType entropy(const weibull_distribution<RealType, Policy>& dist)
{
   BOOST_MATH_STD_USING
   RealType k = dist.shape();
   RealType lambda = dist.scale();
   return constants::euler<RealType>()*(1-1/k) + log(lambda/k) + 1;
}

BOOST_MATH_NAMESPACE_END

// This include must be at the end, *after* the accessors
// for this distribution have been defined, in order to
// keep compilers that support two-phase lookup happy.
#include <boost/math/distributions/detail/derived_accessors.hpp>

#endif // BOOST_STATS_WEIBULL_HPP



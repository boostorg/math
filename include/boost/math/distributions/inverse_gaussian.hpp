//  Copyright John Maddock 2010.
//  Copyright Paul A. Bristow 2010.
//  Copyright Matt Borland 2024.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#ifndef BOOST_STATS_INVERSE_GAUSSIAN_HPP
#define BOOST_STATS_INVERSE_GAUSSIAN_HPP

#ifdef _MSC_VER
#pragma warning(disable: 4512) // assignment operator could not be generated
#endif

// http://en.wikipedia.org/wiki/Normal-inverse_Gaussian_distribution
// http://mathworld.wolfram.com/InverseGaussianDistribution.html

// The normal-inverse Gaussian distribution
// also called the Wald distribution (some sources limit this to when mean = 1).

// It is the continuous probability distribution
// that is defined as the normal variance-mean mixture where the mixing density is the 
// inverse Gaussian distribution. The tails of the distribution decrease more slowly
// than the normal distribution. It is therefore suitable to model phenomena
// where numerically large values are more probable than is the case for the normal distribution.

// The Inverse Gaussian distribution was first studied in relationship to Brownian motion.
// In 1956 M.C.K. Tweedie used the name 'Inverse Gaussian' because there is an inverse 
// relationship between the time to cover a unit distance and distance covered in unit time.

// Examples are returns from financial assets and turbulent wind speeds. 
// The normal-inverse Gaussian distributions form
// a subclass of the generalised hyperbolic distributions.

// See also

// http://en.wikipedia.org/wiki/Normal_distribution
// http://www.itl.nist.gov/div898/handbook/eda/section3/eda3661.htm
// Also:
// Weisstein, Eric W. "Normal Distribution."
// From MathWorld--A Wolfram Web Resource.
// http://mathworld.wolfram.com/NormalDistribution.html

// http://www.jstatsoft.org/v26/i04/paper General class of inverse Gaussian distributions.
// ig package - withdrawn but at http://cran.r-project.org/src/contrib/Archive/ig/

// http://www.stat.ucl.ac.be/ISdidactique/Rhelp/library/SuppDists/html/inverse_gaussian.html
// R package for dinverse_gaussian, ...

// http://www.statsci.org/s/inverse_gaussian.s  and http://www.statsci.org/s/inverse_gaussian.html

#include <boost/math/tools/config.hpp>
#include <boost/math/tools/cstdint.hpp>
#include <boost/math/special_functions/erf.hpp> // for erf/erfc.
#include <boost/math/special_functions/pow.hpp> // for erf/erfc.
#include <boost/math/distributions/complement.hpp>
#include <boost/math/distributions/detail/common_error_handling.hpp>
#include <boost/math/distributions/normal.hpp>
#include <boost/math/distributions/gamma.hpp> // for gamma function
#include <boost/math/tools/tuple.hpp>
#include <boost/math/tools/roots.hpp>
#include <boost/math/policies/policy.hpp>
#include <boost/math/policies/error_handling.hpp>

#ifndef BOOST_MATH_HAS_NVRTC
#include <boost/math/distributions/detail/entropy.hpp>
#endif

#ifndef BOOST_MATH_HAS_NVRTC
#include <boost/math/special_functions/expint.hpp>
#include <boost/math/special_functions/expm1.hpp>
#endif

BOOST_MATH_NAMESPACE_BEGIN

BOOST_MATH_EXPORT template <class RealType = double, class Policy = policies::policy<> >
class inverse_gaussian_distribution
{
public:
   using value_type = RealType;
   using policy_type = Policy;

   BOOST_MATH_GPU_ENABLED explicit inverse_gaussian_distribution(RealType l_mean = 1, RealType l_scale = 1)
      : m_mean(l_mean), m_scale(l_scale)
   { // Default is a 1,1 inverse_gaussian distribution.
     constexpr auto function = "boost::math::inverse_gaussian_distribution<%1%>::inverse_gaussian_distribution";

     RealType result;
     detail::check_scale(function, l_scale, &result, Policy());
     detail::check_location(function, l_mean, &result, Policy());
     detail::check_x_gt0(function, l_mean, &result, Policy());
   }

   BOOST_MATH_GPU_ENABLED RealType mean()const
   { // alias for location.
      return m_mean; // aka mu
   }

   // Synonyms, provided to allow generic use of find_location and find_scale.
   BOOST_MATH_GPU_ENABLED RealType location()const
   { // location, aka mu.
      return m_mean;
   }
   BOOST_MATH_GPU_ENABLED RealType scale()const
   { // scale, aka lambda.
      return m_scale;
   }

   BOOST_MATH_GPU_ENABLED RealType shape()const
   { // shape, aka phi = lambda/mu.
      return m_scale / m_mean;
   }

private:
   //
   // Data members:
   //
   RealType m_mean;  // distribution mean or location, aka mu.
   RealType m_scale;    // distribution standard deviation or scale, aka lambda.
}; // class normal_distribution

BOOST_MATH_EXPORT using inverse_gaussian = inverse_gaussian_distribution<double>;

#ifdef __cpp_deduction_guides
BOOST_MATH_EXPORT template <class RealType>
inverse_gaussian_distribution(RealType)->inverse_gaussian_distribution<typename BOOST_MATH_NAMESPACE::tools::promote_args<RealType>::type>;
BOOST_MATH_EXPORT template <class RealType>
inverse_gaussian_distribution(RealType,RealType)->inverse_gaussian_distribution<typename BOOST_MATH_NAMESPACE::tools::promote_args<RealType>::type>;
#endif

BOOST_MATH_EXPORT template <class RealType, class Policy>
BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::pair<RealType, RealType> range(const inverse_gaussian_distribution<RealType, Policy>& /*dist*/)
{ // Range of permissible values for random variable x, zero to max.
   using BOOST_MATH_NAMESPACE::tools::max_value;
   return BOOST_MATH_NAMESPACE::pair<RealType, RealType>(static_cast<RealType>(0.), max_value<RealType>()); // - to + max value.
}

BOOST_MATH_EXPORT template <class RealType, class Policy>
BOOST_MATH_GPU_ENABLED inline BOOST_MATH_NAMESPACE::pair<RealType, RealType> support(const inverse_gaussian_distribution<RealType, Policy>& /*dist*/)
{ // Range of supported values for random variable x, zero to max.
  // This is range where cdf rises from 0 to 1, and outside it, the pdf is zero.
   using BOOST_MATH_NAMESPACE::tools::max_value;
   return BOOST_MATH_NAMESPACE::pair<RealType, RealType>(static_cast<RealType>(0.),  max_value<RealType>()); // - to + max value.
}

namespace detail {

// z^2 / 2, where z^2 = lambda * (x - mu)^2 / (mu^2 * x) and the pdf is sqrt(lambda / (2 pi x^3)) * exp(-z^2 / 2).
// Scales by powers of two when the numerator, denominator or z^2 itself over or underflows.
template <class RealType>
BOOST_MATH_GPU_ENABLED inline RealType inverse_gaussian_half_z2(RealType scale, RealType mean, RealType x)
{
   BOOST_MATH_STD_USING
   if (x == mean)
   {
      return 0;
   }
   const RealType num {scale * (x - mean) * (x - mean)};
   const RealType den {x * mean * mean};
   if ((BOOST_MATH_NAMESPACE::isnormal)(num) && (BOOST_MATH_NAMESPACE::isnormal)(den))
   {
      const RealType z2 {num / den};
      if ((BOOST_MATH_NAMESPACE::isfinite)(z2))
      {
         return z2 / 2;
      }
   }
   // x - mu itself is always finite and non-zero here.
   int es {};
   int ex {};
   int ed {};
   int em {};
   const RealType ms {frexp(scale, &es)};
   const RealType mx {frexp(x, &ex)};
   const RealType md {frexp(RealType(fabs(x - mean)), &ed)};
   const RealType mm {frexp(mean, &em)};
   const RealType r {md / mm};
   return ldexp(ms / mx * r * r, es - ex + 2 * (ed - em) - 1);
}

// sqrt(lambda / x^3) as m * 2^e with m in (1/sqrt(2), 4), for when lambda / x^3 over or underflows.
template <class RealType>
BOOST_MATH_GPU_ENABLED inline RealType inverse_gaussian_prefix(RealType scale, RealType x, int& e)
{
   BOOST_MATH_STD_USING
   int es {};
   int ex {};
   const RealType ms {frexp(scale, &es)};
   const RealType mx {frexp(x, &ex)};
   RealType m {ms / (mx * mx * mx)};
   int k {es - 3 * ex};
   if (k % 2 != 0)
   {
      m *= 2;
      --k;
   }
   e = k / 2;
   return sqrt(m);
}

} // namespace detail

BOOST_MATH_EXPORT template <class RealType, class Policy>
BOOST_MATH_GPU_ENABLED inline RealType pdf(const inverse_gaussian_distribution<RealType, Policy>& dist, const RealType& x)
{ // Probability Density Function
   BOOST_MATH_STD_USING  // for ADL of std functions

   RealType scale = dist.scale();
   RealType mean = dist.mean();
   RealType result = 0;
   constexpr auto function = "boost::math::pdf(const inverse_gaussian_distribution<%1%>&, %1%)";
   if(false == detail::check_scale(function, scale, &result, Policy()))
   {
      return result;
   }
   if(false == detail::check_location(function, mean, &result, Policy()))
   {
      return result;
   }
   if(false == detail::check_x_gt0(function, mean, &result, Policy()))
   {
      return result;
   }
   if(false == detail::check_positive_x(function, x, &result, Policy()))
   {
      return result;
   }

   if (x == 0)
   {
     return 0; // Convenient, even if not defined mathematically.
   }

   const RealType half_z2 {detail::inverse_gaussian_half_z2(scale, mean, x)};
   const bool exp_is_normal {half_z2 < -tools::log_min_value<RealType>()};
   const RealType cube {constants::two_pi<RealType>() * x * x * x};
   const RealType ratio {scale / cube};
   if (exp_is_normal && (BOOST_MATH_NAMESPACE::isnormal)(cube) && (BOOST_MATH_NAMESPACE::isnormal)(ratio))
   {
      result = sqrt(ratio) * exp(-half_z2);
      return result;
   }
   // lambda / (2 pi x^3) or exp(-z^2 / 2) over or underflows: carry the binary exponent of the square root separately.
   int e {};
   const RealType m {detail::inverse_gaussian_prefix(scale, x, e)};
   if (exp_is_normal)
   {
      result = ldexp(m * exp(-half_z2) / constants::root_two_pi<RealType>(), e);
   }
   else
   {
      // exp(-z^2 / 2) alone underflows, so fold the binary exponent into it.
      result = m * exp(static_cast<RealType>(e) * constants::ln_two<RealType>() - half_z2) / constants::root_two_pi<RealType>();
   }
   return result;
} // pdf

BOOST_MATH_EXPORT template <class RealType, class Policy>
BOOST_MATH_GPU_ENABLED inline RealType logpdf(const inverse_gaussian_distribution<RealType, Policy>& dist, const RealType& x)
{ // Probability Density Function
   BOOST_MATH_STD_USING  // for ADL of std functions

   RealType scale = dist.scale();
   RealType mean = dist.mean();
   RealType result = -BOOST_MATH_NAMESPACE::numeric_limits<RealType>::infinity();
   constexpr auto function = "boost::math::logpdf(const inverse_gaussian_distribution<%1%>&, %1%)";
   if(false == detail::check_scale(function, scale, &result, Policy()))
   {
      return result;
   }
   if(false == detail::check_location(function, mean, &result, Policy()))
   {
      return result;
   }
   if(false == detail::check_x_gt0(function, mean, &result, Policy()))
   {
      return result;
   }
   if(false == detail::check_positive_x(function, x, &result, Policy()))
   {
      return result;
   }

   if (x == 0)
   {
     return result; // log(0)
   }

   const RealType half_z2 {detail::inverse_gaussian_half_z2(scale, mean, x)};
   const RealType cube {constants::two_pi<RealType>() * x * x * x};
   const RealType ratio {scale / cube};
   RealType log_prefix {};
   if ((BOOST_MATH_NAMESPACE::isnormal)(cube) && (BOOST_MATH_NAMESPACE::isnormal)(ratio))
   {
      // One logarithm of lambda / (2 pi x^3) avoids cancellation between log(lambda) and 3 * log(x).
      log_prefix = log(ratio) / 2;
   }
   else
   {
      int e {};
      const RealType m {detail::inverse_gaussian_prefix(scale, x, e)};
      log_prefix = log(m) + static_cast<RealType>(e) * constants::ln_two<RealType>() - constants::log_root_two_pi<RealType>();
   }
   result = log_prefix - half_z2;
   return result;
} // pdf

namespace detail {

template <class RealType, class Policy>
BOOST_MATH_GPU_ENABLED inline RealType inverse_gaussian_cdf_second_term(RealType a, RealType b, RealType shape)
{
   BOOST_MATH_STD_USING
   // Phi(-b) underflows, and loses its digits as a subnormal first, long before the result does:
   if ((shape < tools::log_max_value<RealType>() / 4) && (b * b < -tools::log_min_value<RealType>()))
      return exp(2 * shape) * cdf(complement(normal_distribution<RealType>(), b));

   // exp(2 * shape) * Phi(-b) = exp(-a*a/2) * erfcx(b/sqrt(2)) / 2.
   RealType e = exp(-a * a / 2);
   if (e == 0)
      return 0;
   // z*z >= 2*shape, so the continued fraction is only used for large z.
   RealType z = b / constants::root_two<RealType>();
   RealType z_squared = z * z;
   return e * z * upper_gamma_fraction(RealType(0.5f), z_squared, policies::get_epsilon<RealType, Policy>())
      / (2 * constants::root_pi<RealType>());
}

} // namespace detail

BOOST_MATH_EXPORT template <class RealType, class Policy>
BOOST_MATH_GPU_ENABLED inline RealType cdf(const inverse_gaussian_distribution<RealType, Policy>& dist, const RealType& x)
{ // Cumulative Density Function.
   BOOST_MATH_STD_USING  // for ADL of std functions.

   RealType scale = dist.scale();
   RealType mean = dist.mean();
   constexpr auto function = "boost::math::cdf(const inverse_gaussian_distribution<%1%>&, %1%)";
   RealType result = 0;
   if(false == detail::check_scale(function, scale, &result, Policy()))
   {
      return result;
   }
   if(false == detail::check_location(function, mean, &result, Policy()))
   {
      return result;
   }
   if (false == detail::check_x_gt0(function, mean, &result, Policy()))
   {
      return result;
   }
   if(false == detail::check_positive_x(function, x, &result, Policy()))
   {
     return result;
   }
   if (x == 0)
   {
     return 0; // Convenient, even if not defined mathematically.
   }
   // Problem with this formula for large scale > 1000 or small x
   // so use normal distribution version:
   // Wikipedia CDF equation http://en.wikipedia.org/wiki/Inverse_Gaussian_distribution.

   normal_distribution<RealType> n01;

   RealType n0 = sqrt(scale / x);
   n0 *= ((x / mean) -1);
   RealType n1 = cdf(n01, n0);
   RealType n3 = sqrt(scale / x);
   n3 *= (x / mean) + 1;
   result = n1 + detail::inverse_gaussian_cdf_second_term<RealType, Policy>(n0, n3, scale / mean);
   return result;
} // cdf

template <class RealType, class Policy>
struct inverse_gaussian_quantile_functor
{ 

  BOOST_MATH_GPU_ENABLED inverse_gaussian_quantile_functor(const BOOST_MATH_NAMESPACE::inverse_gaussian_distribution<RealType, Policy> dist, RealType const& p)
    : distribution(dist), prob(p)
  {
  }
  BOOST_MATH_GPU_ENABLED BOOST_MATH_NAMESPACE::tuple<RealType, RealType> operator()(RealType const& x)
  {
    RealType c = cdf(distribution, x);
    RealType fx = c - prob;  // Difference cdf - value - to minimize.
    RealType dx = pdf(distribution, x); // pdf is 1st derivative.
    // return both function evaluation difference f(x) and 1st derivative f'(x).
    return BOOST_MATH_NAMESPACE::make_tuple(fx, dx);
  }
  private:
  const BOOST_MATH_NAMESPACE::inverse_gaussian_distribution<RealType, Policy> distribution;
  RealType prob; 
};

template <class RealType, class Policy>
struct inverse_gaussian_quantile_complement_functor
{ 
  BOOST_MATH_GPU_ENABLED inverse_gaussian_quantile_complement_functor(const BOOST_MATH_NAMESPACE::inverse_gaussian_distribution<RealType, Policy> dist, RealType const& p)
    : distribution(dist), prob(p)
  {
  }
  BOOST_MATH_GPU_ENABLED BOOST_MATH_NAMESPACE::tuple<RealType, RealType> operator()(RealType const& x)
  {
    RealType c = cdf(complement(distribution, x));
    RealType fx = c - prob;  // Difference cdf - value - to minimize.
    RealType dx = -pdf(distribution, x); // pdf is 1st derivative.
    // return both function evaluation difference f(x) and 1st derivative f'(x).
    //return std::tr1::make_tuple(fx, dx); if available.
    return BOOST_MATH_NAMESPACE::make_tuple(fx, dx);
  }
  private:
  const BOOST_MATH_NAMESPACE::inverse_gaussian_distribution<RealType, Policy> distribution;
  RealType prob; 
};

namespace detail
{
  template <class RealType, class Policy>
  BOOST_MATH_GPU_ENABLED inline RealType guess_ig(RealType p, RealType q, RealType mu, RealType lambda, const Policy&)
  { // guess at random variate value x for inverse gaussian quantile.
    BOOST_MATH_STD_USING
    using BOOST_MATH_NAMESPACE::policies::overflow_error;
    using BOOST_MATH_NAMESPACE::policies::underflow_error;
    using BOOST_MATH_NAMESPACE::policies::ignore_error;

    // The guess is speculative, so only its over and underflow errors are silenced; the caller's other settings apply.
    using guess_policy = typename policies::normalise<Policy, overflow_error<ignore_error>, underflow_error<ignore_error>>::type;

    RealType x; // result is guess at random variate value x.
    RealType phi = lambda / mu;
    if (phi > 2.)
    { // Big phi, so starting to look like normal Gaussian distribution.
      //
      // Whitmore, G.A. and Yalovsky, M.
      // A normalising logarithmic transformation for inverse Gaussian random variables,
      // Technometrics 20-2, 207-208 (1978), but using expression from
      // V Seshadri, Inverse Gaussian distribution (1998) ISBN 0387 98618 9, page 6.
 
      normal_distribution<RealType, guess_policy> n01;
      x = mu * exp((p < q ? quantile(n01, p) : quantile(complement(n01, q))) / sqrt(phi) - 1/(2 * phi));
     }
    else
    {
       // Gamma with the same mean and variance (shape phi, scale mu^2 / lambda) to get in the right ballpark.
       // The scale is mu / phi since mu^2 and mu^3 overflow or underflow at extreme mu.
       RealType theta {mu / phi};
       x = 0;
       if ((phi > 0) && (BOOST_MATH_NAMESPACE::isfinite)(theta))
       {
          // The guess underflowing to 0 is routine and handled below.
          gamma_distribution<RealType, guess_policy> g {phi, theta};
          x = p < q ? quantile(g, p) : quantile(complement(g, q));
       }
       if (!(x > 0) || !(BOOST_MATH_NAMESPACE::isfinite)(x))
       {
          // No usable gamma guess, and bracketing can not move away from 0 or infinity.
          x = lambda;
       }
    }
    return x;
  }  // guess_ig
} // namespace detail

BOOST_MATH_EXPORT template <class RealType, class Policy>
BOOST_MATH_GPU_ENABLED inline RealType quantile(const inverse_gaussian_distribution<RealType, Policy>& dist, const RealType& p)
{
   BOOST_MATH_STD_USING  // for ADL of std functions.
   // No closed form exists so guess and use Newton Raphson iteration.

   RealType mean = dist.mean();
   RealType scale = dist.scale();
   constexpr auto function = "boost::math::quantile(const inverse_gaussian_distribution<%1%>&, %1%)";

   RealType result = 0;
   if(false == detail::check_scale(function, scale, &result, Policy()))
      return result;
   if(false == detail::check_location(function, mean, &result, Policy()))
      return result;
   if (false == detail::check_x_gt0(function, mean, &result, Policy()))
      return result;
   if(false == detail::check_probability(function, p, &result, Policy()))
      return result;
   if (p == 0)
   {
     return 0; // Convenient, even if not defined mathematically?
   }
   if (p == 1)
   { // overflow 
      result = policies::raise_overflow_error<RealType>(function,
        "probability parameter is 1, but must be < 1!", Policy());
      return result; // infinity;
   }

  RealType guess = detail::guess_ig(p, RealType(1 - p), dist.mean(), dist.scale(), Policy());
  using BOOST_MATH_NAMESPACE::tools::max_value;

  RealType min = static_cast<RealType>(0); // Minimum possible value is bottom of range of distribution.
  RealType max = max_value<RealType>();// Maximum possible value is top of range. 
  // int digits = std::numeric_limits<RealType>::digits; // Maximum possible binary digits accuracy for type T.
  // digits used to control how accurate to try to make the result.
  // To allow user to control accuracy versus speed,
  int get_digits = policies::digits<RealType, Policy>();// get digits from policy, 
  BOOST_MATH_NAMESPACE::uintmax_t max_iter = policies::get_max_root_iterations<Policy>(); // and max iterations.
  using BOOST_MATH_NAMESPACE::tools::newton_raphson_iterate;
  inverse_gaussian_quantile_functor<RealType, Policy> func(dist, p);
  //
  // Our guess is often not very good, so lets bracket the root just in case:
  //
  RealType f0 = BOOST_MATH_NAMESPACE::get<0>(func(guess));
  if (f0 < 0)
     tools::detail::bracket_root_towards_max(func, guess, f0, min, max, max_iter);
  else
     tools::detail::bracket_root_towards_min(func, guess, f0, min, max, max_iter);
  if((guess < min) || (guess > max))
     guess = (min + max) / 2;
  result =
    newton_raphson_iterate(func, guess, min, max, get_digits, max_iter);
  if (max_iter >= policies::get_max_root_iterations<Policy>())
  {
     return policies::raise_evaluation_error<RealType>(function, "Unable to locate solution in a reasonable time:" // LCOV_EXCL_LINE
        " either there is no answer to quantile or the answer is infinite.  Current best guess is %1%", result, Policy()); // LCOV_EXCL_LINE
  }
  return result;
} // quantile

BOOST_MATH_EXPORT template <class RealType, class Policy>
BOOST_MATH_GPU_ENABLED inline RealType cdf(const complemented2_type<inverse_gaussian_distribution<RealType, Policy>, RealType>& c)
{
   BOOST_MATH_STD_USING  // for ADL of std functions.

   RealType scale = c.dist.scale();
   RealType mean = c.dist.mean();
   RealType x = c.param;
   constexpr auto function = "boost::math::cdf(const complement(inverse_gaussian_distribution<%1%>&), %1%)";

   RealType result = 0;
   if(false == detail::check_scale(function, scale, &result, Policy()))
      return result;
   if(false == detail::check_location(function, mean, &result, Policy()))
      return result;
   if (false == detail::check_x_gt0(function, mean, &result, Policy()))
      return result;
   if(false == detail::check_positive_x(function, x, &result, Policy()))
      return result;

   normal_distribution<RealType> n01;
   RealType n0 = sqrt(scale / x);
   n0 *= ((x / mean) -1);
   RealType cdf_1 = cdf(complement(n01, n0));

   RealType n3 = sqrt(scale / x);
   n3 *= (x / mean) + 1;
   result = cdf_1 - detail::inverse_gaussian_cdf_second_term<RealType, Policy>(n0, n3, scale / mean);
   return result;
} // cdf complement

BOOST_MATH_EXPORT template <class RealType, class Policy>
BOOST_MATH_GPU_ENABLED inline RealType quantile(const complemented2_type<inverse_gaussian_distribution<RealType, Policy>, RealType>& c)
{
   BOOST_MATH_STD_USING  // for ADL of std functions

   RealType scale = c.dist.scale();
   RealType mean = c.dist.mean();
   constexpr auto function = "boost::math::quantile(const complement(inverse_gaussian_distribution<%1%>&), %1%)";
   RealType result = 0;
   if(false == detail::check_scale(function, scale, &result, Policy()))
      return result;
   if(false == detail::check_location(function, mean, &result, Policy()))
      return result;
   if (false == detail::check_x_gt0(function, mean, &result, Policy()))
      return result;
   RealType q = c.param;
   if(false == detail::check_probability(function, q, &result, Policy()))
      return result;
   if (q == 1)
   {
      return 0;
   }
   if (q == 0)
   {
      return policies::raise_overflow_error<RealType>(function,
        "probability parameter is 0, but must be > 0!", Policy());
   }

   RealType guess = detail::guess_ig(RealType(1 - q), q, mean, scale, Policy());
   // Complement.
   using BOOST_MATH_NAMESPACE::tools::max_value;

  RealType min = static_cast<RealType>(0); // Minimum possible value is bottom of range of distribution.
  RealType max = max_value<RealType>();// Maximum possible value is top of range. 
  // int digits = std::numeric_limits<RealType>::digits; // Maximum possible binary digits accuracy for type T.
  // digits used to control how accurate to try to make the result.
  int get_digits = policies::digits<RealType, Policy>();
  BOOST_MATH_NAMESPACE::uintmax_t max_iter = policies::get_max_root_iterations<Policy>();
  using BOOST_MATH_NAMESPACE::tools::newton_raphson_iterate;
  inverse_gaussian_quantile_complement_functor<RealType, Policy> func(c.dist, q);
  RealType f0 = BOOST_MATH_NAMESPACE::get<0>(func(guess));
  if (f0 > 0)
     tools::detail::bracket_root_towards_max(func, guess, f0, min, max, max_iter);
  else
     tools::detail::bracket_root_towards_min(func, guess, f0, min, max, max_iter);
  if ((guess < min) || (guess > max))
     guess = (min + max) / 2;
  result =
     newton_raphson_iterate(func, guess, min, max, get_digits, max_iter);
  result = newton_raphson_iterate(func, guess, min, max, get_digits, max_iter);
  if (max_iter >= policies::get_max_root_iterations<Policy>())
  {
     return policies::raise_evaluation_error<RealType>(function, "Unable to locate solution in a reasonable time:" // LCOV_EXCL_LINE
        " either there is no answer to quantile or the answer is infinite.  Current best guess is %1%", result, Policy()); // LCOV_EXCL_LINE
  }
  return result;
} // quantile

BOOST_MATH_EXPORT template <class RealType, class Policy>
BOOST_MATH_GPU_ENABLED inline RealType mean(const inverse_gaussian_distribution<RealType, Policy>& dist)
{ // aka mu
   return dist.mean();
}

template <class RealType, class Policy>
BOOST_MATH_GPU_ENABLED inline RealType scale(const inverse_gaussian_distribution<RealType, Policy>& dist)
{ // aka lambda
   return dist.scale();
}

template <class RealType, class Policy>
BOOST_MATH_GPU_ENABLED inline RealType shape(const inverse_gaussian_distribution<RealType, Policy>& dist)
{ // aka phi
   return dist.shape();
}

BOOST_MATH_EXPORT template <class RealType, class Policy>
BOOST_MATH_GPU_ENABLED inline RealType standard_deviation(const inverse_gaussian_distribution<RealType, Policy>& dist)
{
  BOOST_MATH_STD_USING
  RealType scale = dist.scale();
  RealType mean = dist.mean();
  RealType result = sqrt(mean * mean * mean / scale);
  return result;
}

BOOST_MATH_EXPORT template <class RealType, class Policy>
BOOST_MATH_GPU_ENABLED inline RealType mode(const inverse_gaussian_distribution<RealType, Policy>& dist)
{
  BOOST_MATH_STD_USING
  RealType scale = dist.scale();
  RealType  mean = dist.mean();
  RealType result = mean * (sqrt(1 + (9 * mean * mean)/(4 * scale * scale)) 
      - 3 * mean / (2 * scale));
  return result;
}

BOOST_MATH_EXPORT template <class RealType, class Policy>
BOOST_MATH_GPU_ENABLED inline RealType skewness(const inverse_gaussian_distribution<RealType, Policy>& dist)
{
  BOOST_MATH_STD_USING
  RealType scale = dist.scale();
  RealType  mean = dist.mean();
  RealType result = 3 * sqrt(mean/scale);
  return result;
}

BOOST_MATH_EXPORT template <class RealType, class Policy>
BOOST_MATH_GPU_ENABLED inline RealType kurtosis(const inverse_gaussian_distribution<RealType, Policy>& dist)
{
  RealType scale = dist.scale();
  RealType  mean = dist.mean();
  RealType result = 15 * mean / scale + 3;
  return result;
}

BOOST_MATH_EXPORT template <class RealType, class Policy>
BOOST_MATH_GPU_ENABLED inline RealType kurtosis_excess(const inverse_gaussian_distribution<RealType, Policy>& dist)
{
  RealType scale = dist.scale();
  RealType  mean = dist.mean();
  RealType result = 15 * mean / scale;
  return result;
}

#ifndef BOOST_MATH_HAS_NVRTC
namespace detail {
// exp(x) E1(x) for x >= 1.
template <class RealType, class Policy>
inline RealType inverse_gaussian_scaled_e1(RealType x, const Policy& pol)
{
   BOOST_MATH_STD_USING
   if (x < 50)
      return exp(x) * BOOST_MATH_NAMESPACE::expint(1, x, pol);
   // Continued fraction 1/(x + 1 - 1/(x + 3 - 4/(x + 5 - ...))), by the modified Lentz method:
   const RealType eps = policies::get_epsilon<RealType, Policy>();
   const RealType tiny = tools::min_value<RealType>() * 16;
   RealType f = x + 1;
   RealType c = f;
   RealType d = 0;
   for (int n = 1; n < 1000; ++n)
   {
      RealType an = -RealType(n) * n;
      RealType bn = x + 2 * n + 1;
      d = bn + an * d;
      if (d == 0) d = tiny;
      c = bn + an / c;
      if (c == 0) c = tiny;
      d = 1 / d;
      RealType delta = c * d;
      f *= delta;
      if (fabs(delta - 1) <= eps)
         break;
   }
   return 1 / f;
}
} // namespace detail

// Not GPU enabled: uses expint.
BOOST_MATH_EXPORT template <class RealType, class Policy>
inline RealType entropy(const inverse_gaussian_distribution<RealType, Policy>& dist)
{
   BOOST_MATH_STD_USING
   // With phi = lambda/mu, E[log X] = log(mu) - exp(2 phi) E1(2 phi), so
   //   H = log(mu) + log(2 pi e / phi)/2 - (3/2) exp(2 phi) E1(2 phi).
   RealType mu = dist.mean();
   RealType lambda = dist.scale();
   RealType phi = lambda / mu;
   RealType x = 2 * phi;
   if (x < 1)
   {
      // log(mu) = log(lambda) - log(phi), and log(phi) + exp(x) E1(x) cancels for small x; with
      // E1(x) = -euler - log(x) + Ein(x), Ein(x) = sum_{k >= 1} (-1)^(k+1) x^k / (k k!), it is
      //   -expm1(x) log(x) + exp(x) (Ein(x) - euler) - log(2).
      const RealType eps = policies::get_epsilon<RealType, Policy>();
      RealType ein = 0;
      RealType term = 1;
      for (int k = 1; k < 1000; ++k)
      {
         term *= -x / k;
         ein -= term / k;
         if (fabs(term) <= eps * fabs(ein) * k)
            break;
      }
      RealType bracket = -BOOST_MATH_NAMESPACE::expm1(x, Policy()) * log(x) + exp(x) * (ein - constants::euler<RealType>()) - constants::ln_two<RealType>();
      return log(lambda) + constants::log_root_two_pi<RealType>() + constants::half<RealType>() - 3 * bracket / 2;
   }
   return log(mu) + constants::log_root_two_pi<RealType>() + constants::half<RealType>() - log(phi) / 2
      - 3 * detail::inverse_gaussian_scaled_e1(x, Policy()) / 2;
}
#endif

BOOST_MATH_NAMESPACE_END

// This include must be at the end, *after* the accessors
// for this distribution have been defined, in order to
// keep compilers that support two-phase lookup happy.
#include <boost/math/distributions/detail/derived_accessors.hpp>

#endif // BOOST_STATS_INVERSE_GAUSSIAN_HPP

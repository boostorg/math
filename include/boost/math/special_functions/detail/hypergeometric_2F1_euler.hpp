// Copyright Pablo Brubeck 2026.
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE_1_0.txt or copy at
// https://www.boost.org/LICENSE_1_0.txt)

#ifndef BOOST_MATH_DETAIL_HYPERGEOMETRIC_2F1_EULER_HPP
#define BOOST_MATH_DETAIL_HYPERGEOMETRIC_2F1_EULER_HPP

#include <boost/math/quadrature/exp_sinh.hpp>
#include <boost/math/quadrature/gauss_kronrod.hpp>
#include <boost/math/special_functions/beta.hpp>
#include <boost/math/special_functions/fpclassify.hpp>
#include <boost/math/special_functions/log1p.hpp>
#ifndef BOOST_MATH_BUILD_MODULE
#include <algorithm>
#include <array>
#include <cmath>
#include <type_traits>
#include <utility>
#endif

BOOST_MATH_NAMESPACE_BEGIN
namespace detail {

template <class Real, class Policy>
const quadrature::exp_sinh<Real, Policy>& hypergeometric_2F1_euler_tails(const std::true_type&)
{
   static const quadrature::exp_sinh<Real, Policy> tails;
   return tails;
}
template <class Real, class Policy>
quadrature::exp_sinh<Real, Policy> hypergeometric_2F1_euler_tails(const std::false_type&)
{
   return quadrature::exp_sinh<Real, Policy>();
}

template <class Real, class Policy>
std::pair<Real, Real> hypergeometric_2F1_euler(Real a, Real b, Real c, Real z, const Policy& pol)
{
   BOOST_MATH_STD_USING
   const char* function = "boost::math::hypergeometric_pFq<%1%>";
   const Real d = c - b;
   const Real normalization = BOOST_MATH_NAMESPACE::lbeta(b, d, pol);
   if (z == 1)
   {
      if (d <= a)
      {
         Real error = policies::raise_domain_error(function, "The Gauss hypergeometric function diverges at %1%.", z, pol);
         return {error, error};
      }
      Real result = exp(BOOST_MATH_NAMESPACE::lbeta(b, Real(d - a), pol) - normalization);
      return {result, result};
   }

   // Use t = exp(u) / (1 + exp(u)) in the Euler integral (DLMF 15.6.1),
   // normalized by 1/B(b,c-b) for the ordinary Gauss function. The
   // transitions of t and (1-z)t / (1-zt) occur at 0 and -log(1-z).
   const Real shift = BOOST_MATH_NAMESPACE::log1p(Real(-z), pol);
   const auto log1p_exp_neg_abs = [&](const Real& u) -> Real {
      return BOOST_MATH_NAMESPACE::log1p(Real(exp(-abs(u))), pol);
   };
   const auto softplus = [&](const Real& u) -> Real {
      return (std::max)(u, Real(0)) + log1p_exp_neg_abs(u);
   };
   const auto log_weight = [&](Real u) -> Real {
      const Real shifted = u + shift;
      const Real correction = log1p_exp_neg_abs(u);
      const Real log_factor = (u >= 0 && shifted >= 0)
         ? Real(shift + log1p_exp_neg_abs(shifted) - correction)
         : Real(softplus(shifted) - softplus(u));
      const Real log_density = u < 0 ? Real(b * u) : Real(-d * u);
      return log_density - c * correction - a * log_factor;
   };

   // The derivative of the log weight has one zero. In t, its numerator
   // is quadratic and has opposite signs at 0 and 1.
   const Real center = log(b) - log(d);
   const Real transition = -shift;
   const Real margin = 8 + log1p(abs(a)) - log((std::min)(Real(1), (std::min)(b, d)));
   Real lo = (std::min)(center, (std::min)(Real(0), transition)) - margin;
   Real hi = (std::max)(center, (std::max)(Real(0), transition)) + margin;
   const Real derivative_scale = (std::max)(Real(abs(a)), (std::max)(b, d));
   for (int i = 0; i < 32; ++i)
   {
      const Real u = (lo + hi) / 2;
      const Real t = exp(-softplus(-u));
      const Real complement = exp(-softplus(u));
      const Real difference = u >= 0
         ? Real(complement - exp(-softplus(u + shift)))
         : Real(exp(-softplus(-u - shift)) - t);
      const Real derivative = (b / derivative_scale) * complement
         - (d / derivative_scale) * t - (a / derivative_scale) * difference;
      if (derivative > 0)
         lo = u;
      else
         hi = u;
   }
   const Real mode = (lo + hi) / 2;
   const Real scale = log_weight(mode);
   const auto integrand = [&](Real u) -> Real { return exp(log_weight(u) - scale); };

   std::array<Real, 3> points = {{Real(0), transition, mode}};
   std::sort(points.begin(), points.end());
   // The nodes are fixed at construction, so only a type of fixed precision can share them between calls.
   decltype(auto) tails = hypergeometric_2F1_euler_tails<Real, Policy>(std::is_floating_point<Real>());
   const Real epsilon = policies::get_epsilon<Real, Policy>();
   // Allow for rounding in the logarithmic weight and the quadrature error estimate.
   const Real tolerance = 256 * epsilon;
   const auto magnitude = [](Real x) -> Real { return abs(x); };
   Real error = 0;
   Real part_error = 0;
   Real integral = tails.integrate([&](Real v) { return integrand(points.front() - v / b); }, tolerance, &part_error) / b;
   error += part_error / b;
   integral += tails.integrate([&](Real v) { return integrand(points.back() + v / d); }, tolerance, &part_error) / d;
   error += part_error / d;
   for (std::size_t i = 1; i < points.size(); ++i)
   {
      if (points[i - 1] < points[i])
      {
         integral += quadrature::gauss_kronrod<Real, 31, Policy>::integrate(
            integrand, points[i - 1], points[i], Real(0), magnitude, 12, tolerance, &part_error);
         error += part_error;
      }
   }

   // A quadrature that misses its tolerance is left for the caller to reject by its error estimate.
   if (!(integral > 0) || !(error <= tolerance * integral))
      return {integral, tools::max_value<Real>()};
   const Real result = exp(log(integral) + (scale - normalization));
   return {result, result * (1 + error / (epsilon * integral))};
}

template <class Real, class Policy>
std::pair<Real, Real> hypergeometric_2F1_euler_shifted(Real a, Real b, Real c, Real z, unsigned shift, const Policy& pol)
{
   // Expand (c+j)_shift/(c)_shift in falling factorials of j in the
   // Gauss series. Each resulting function has denominator c+shift+k
   // and numerator b+k, so the same shift makes every Euler integral valid.
   Real result = 0;
   Real norm = 0;
   Real coefficient = 1;
   const Real shifted_c = c + shift;
   for (unsigned k = 0; k <= shift; ++k)
   {
      auto term = hypergeometric_2F1_euler(Real(a + k), Real(b + k), Real(shifted_c + k), z, pol);
      result += coefficient * term.first;
      norm += coefficient * term.second;
      if (k < shift)
         coefficient *= (Real(shift - k) / (k + 1)) * ((a + k) / (c + k)) * ((b + k) / (shifted_c + k)) * z;
   }
   return {result, norm};
}

} // namespace detail
BOOST_MATH_NAMESPACE_END

#endif

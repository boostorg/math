//  (C) Copyright Nick Thompson 2026.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)
//
// lgamma, tgamma and digamma of a complex argument: std::complex, or a complex type of Boost.Multiprecision.
// Including this header makes boost::math::lgamma(z), tgamma(z) and digamma(z) accept them.
//
// lgamma(z) is the analytic continuation of log(Gamma(z)) from the positive real axis to the plane cut along the
// negative real axis. It is not log(tgamma(z)): the imaginary parts differ by a multiple of 2 pi.

#ifndef BOOST_MATH_SPECIAL_FUNCTIONS_COMPLEX_GAMMA_HPP
#define BOOST_MATH_SPECIAL_FUNCTIONS_COMPLEX_GAMMA_HPP

#include <boost/math/tools/config.hpp>
#ifndef BOOST_MATH_BUILD_MODULE
#include <cmath>
#include <complex>
#include <limits>
#include <vector>
#endif
#include <boost/math/constants/constants.hpp>
#include <boost/math/policies/error_handling.hpp>
#include <boost/math/special_functions/bernoulli.hpp>
#include <boost/math/special_functions/cos_pi.hpp>
#include <boost/math/special_functions/digamma.hpp>
#include <boost/math/special_functions/factorials.hpp>
#include <boost/math/special_functions/gamma.hpp>
#include <boost/math/special_functions/polygamma.hpp>
#include <boost/math/special_functions/sign.hpp>
#include <boost/math/special_functions/sin_pi.hpp>
#include <boost/math/special_functions/zeta.hpp>
#include <boost/math/tools/detail/complex_from_real.hpp>
#include <boost/math/tools/precision.hpp>

BOOST_MATH_NAMESPACE_BEGIN namespace detail {

// Stirling's series is used for Re z or abs(Im z) above this: its terms neglected are of the order of
// exp(-2 pi abs(Im z)) on the left and smaller on the right.
template <class Real>
inline Real complex_gamma_stirling_radius()
{
   return Real(0.12f) * tools::digits<Real>() + 1;
}

template <class Real>
inline Real complex_gamma_abs(const Real& x, const Real& y)
{
   BOOST_MATH_STD_USING
   return sqrt(x * x + y * y);
}

// log(Gamma(z)) - (z - 1/2) log(z) + z - log(2 pi) / 2 = sum B_2k / (2k (2k - 1) z^(2k - 1))
template <class Complex>
Complex complex_lgamma_stirling_sum(const Complex& z)
{
   using Real = tools::detail::real_from_complex_t<Complex>;
   const Complex r = Complex(Real(1)) / z, r2 = r * r;
   const Real eps = tools::epsilon<Real>();
   Complex power = r, sum(Real(0));
   const int max_terms = tools::digits<Real>();
   for (int k = 1; k <= max_terms; ++k)
   {
      const Complex term = power * (bernoulli_b2n<Real>(k) / (2 * k * (2 * k - 1)));
      sum += term;
      if (complex_gamma_abs<Real>(term.real(), term.imag()) <= eps * complex_gamma_abs<Real>(sum.real(), sum.imag()))
      {
         break;
      }
      power *= r2;
   }
   return sum;
}

template <class Complex>
Complex complex_lgamma_stirling(const Complex& z)
{
   using Real = tools::detail::real_from_complex_t<Complex>;
   BOOST_MATH_STD_USING
   return (z - Real(0.5f)) * log(z) - z + constants::log_root_two_pi<Real>() + complex_lgamma_stirling_sum(z);
}

// zeta(k) / k
template <class Real>
const std::vector<Real>& complex_lgamma_taylor_coefficients()
{
   static const std::vector<Real> table = [] {
      // abs(w)^k < epsilon at the radius 0.62 of the discs
      const int n = static_cast<int>(1.46 * tools::digits<Real>()) + 8;
      std::vector<Real> t(static_cast<std::size_t>(n));
      for (int k = 2; k < n; ++k)
      {
         t[static_cast<std::size_t>(k)] = (k > tools::digits<Real>() + 2 ? Real(1) : BOOST_MATH_NAMESPACE::zeta(Real(k))) / k;
      }
      return t;
   }();
   return table;
}

// log(Gamma(1 + w)) = -gamma w + sum_{k >= 2} zeta(k) (-w)^k / k, abs(w) < 1
template <class Complex>
Complex complex_lgamma_taylor(const Complex& w)
{
   using Real = tools::detail::real_from_complex_t<Complex>;
   const std::vector<Real>& c = complex_lgamma_taylor_coefficients<Real>();
   const Real eps = tools::epsilon<Real>();
   Complex power = w * w, sum(Real(0));
   for (std::size_t k = 2; k < c.size(); ++k)
   {
      const Complex term = power * ((k & 1) ? Real(-c[k]) : c[k]);
      sum += term;
      if (complex_gamma_abs<Real>(term.real(), term.imag()) <= eps * complex_gamma_abs<Real>(sum.real(), sum.imag()))
      {
         break;
      }
      power *= w;
   }
   return sum - w * constants::euler<Real>();
}

// (zeta(k) - 1) / k, without the cancellation of the subtraction
template <class Real>
const std::vector<Real>& complex_lgamma_taylor_2_coefficients()
{
   static const std::vector<Real> table = [] {
      BOOST_MATH_STD_USING
      // (abs(u) / 2)^k < epsilon at the radius 1.6 of the disc
      const int n = static_cast<int>(3.11 * tools::digits<Real>()) + 8;
      std::vector<Real> t(static_cast<std::size_t>(n));
      for (int k = 2; k < n; ++k)
      {
         Real c = 0;
         if (k < tools::digits<Real>())
         {
            c = fabs(BOOST_MATH_NAMESPACE::polygamma(k - 1, Real(2))) / BOOST_MATH_NAMESPACE::factorial<Real>(static_cast<unsigned>(k - 1));
         }
         else
         {
            for (int m = 5; m >= 2; --m)
            {
               c += pow(Real(m), Real(-k));
            }
         }
         t[static_cast<std::size_t>(k)] = c / k;
      }
      return t;
   }();
   return table;
}

// log(Gamma(2 + u)) = (1 - gamma) u + sum_{k >= 2} (zeta(k) - 1) (-u)^k / k, abs(u) < 2
template <class Complex>
Complex complex_lgamma_taylor_2(const Complex& u)
{
   using Real = tools::detail::real_from_complex_t<Complex>;
   const std::vector<Real>& c = complex_lgamma_taylor_2_coefficients<Real>();
   const Real eps = tools::epsilon<Real>();
   Complex power = u * u, sum(Real(0));
   for (std::size_t k = 2; k < c.size(); ++k)
   {
      const Complex term = power * ((k & 1) ? Real(-c[k]) : c[k]);
      sum += term;
      if (complex_gamma_abs<Real>(term.real(), term.imag()) <= eps * complex_gamma_abs<Real>(sum.real(), sum.imag()))
      {
         break;
      }
      power *= u;
   }
   return sum + u * (1 - constants::euler<Real>());
}

// Im z >= 0 and Re z below the radius of Stirling's series: log(Gamma(z)) = log(Gamma(z + n)) - log(z (z + 1) ... (z + n - 1)).
// The logarithm of the product is that of its principal value less 2 pi i for each time the product has crossed the
// negative real axis, which it does anticlockwise, as every factor has a nonnegative imaginary part.
template <class Complex>
Complex complex_lgamma_recurrence(Complex z)
{
   using Real = tools::detail::real_from_complex_t<Complex>;
   BOOST_MATH_STD_USING
   const Real radius = complex_gamma_stirling_radius<Real>();
   int crossings = 0;
   Complex product = z;
   bool below = product.imag() < 0;
   for (z += Real(1); z.real() <= radius; z += Real(1))
   {
      product *= z;
      // keep the product in range: its logarithm is taken at the end
      const bool now_below = product.imag() < 0;
      if (now_below && !below && product.real() < 0)
      {
         ++crossings;
      }
      below = now_below;
   }
   return complex_lgamma_stirling(z) - log(product) - Complex(Real(0), 2 * crossings * constants::pi<Real>());
}

template <class Complex, class Policy>
Complex complex_lgamma_imp(const Complex& z, const Policy& pol)
{
   BOOST_MATH_STD_USING
   using Real = tools::detail::real_from_complex_t<Complex>;
   static const char* function = "boost::math::lgamma<%1%>(%1%)";
   const Real x = z.real(), y = z.imag();
   if ((x <= 0) && (y == 0) && (floor(x) == x))
   {
      return Complex(policies::raise_pole_error<Real>(function, "Evaluation of lgamma at a negative integer %1%.", x, pol));
   }
   const Real radius = complex_gamma_stirling_radius<Real>();
   if ((x > radius) || (fabs(y) > radius))
   {
      return complex_lgamma_stirling(z);
   }
   // discs about the zeros at 1 and 2, where the other branches lose relative accuracy
   const Real disc = Real(0.62f) * Real(0.62f);
   if ((x - 1) * (x - 1) + y * y < disc)
   {
      return complex_lgamma_taylor(Complex(x - 1, y));
   }
   if (x < Real(0.1f))
   {
      // reflection: log(Gamma(z)) = log(pi) - log(sin(pi z)) - log(Gamma(1 - z)), on the branch that is continuous off the cut
      const Real pi = constants::pi<Real>();
      const Complex s(sin_pi(x, pol) * cosh(pi * y), cos_pi(x, pol) * sinh(pi * y));
      const Real turns = floor(x / 2 + Real(0.25f));
      return Complex(log(pi), ((BOOST_MATH_NAMESPACE::signbit)(y) ? -2 : 2) * pi * turns) - log(s) - complex_lgamma_imp(Complex(1 - x, -y), pol);
   }
   // near the origin Stirling's series would be reached by a recurrence that loses a digit: use the series about 2,
   // log(Gamma(z)) = log(Gamma(z + n)) - log(z) - ... - log(z + n - 1)
   const int n = x < Real(0.5f) ? 2 : x < Real(1.5f) ? 1 : 0;
   const Real u = x + n - 2;
   if (u * u + y * y < Real(1.6f) * Real(1.6f))
   {
      Complex r = complex_lgamma_taylor_2(Complex(u, y));
      for (int j = 0; j < n; ++j)
      {
         r -= log(Complex(x + j, y));
      }
      return r;
   }
   if (y >= 0)
   {
      return complex_lgamma_recurrence(z);
   }
   const Complex r = complex_lgamma_recurrence(Complex(x, -y));
   return Complex(r.real(), -r.imag());
}

template <class Complex, class Policy>
Complex complex_tgamma_imp(const Complex& z, const Policy& pol)
{
   BOOST_MATH_STD_USING
   using Real = tools::detail::real_from_complex_t<Complex>;
   if (z.imag() == 0)
   {
      return Complex(BOOST_MATH_NAMESPACE::tgamma(Real(z.real()), pol));
   }
   const Complex r = exp(complex_lgamma_imp(z, pol));
   if ((BOOST_MATH_NAMESPACE::isfinite)(r.real()) && (BOOST_MATH_NAMESPACE::isfinite)(r.imag()))
   {
      return r;
   }
   const Real inf = policies::raise_overflow_error<Real>("boost::math::tgamma<%1%>(%1%)", nullptr, pol);
   return Complex((BOOST_MATH_NAMESPACE::copysign)(inf, r.real()), (BOOST_MATH_NAMESPACE::copysign)(inf, r.imag()));
}

// psi(z) = log(z) - 1 / (2 z) - sum B_2k / (2k z^(2k)) where Stirling's series holds, reached by
// psi(z) = psi(z + 1) - 1 / z and psi(z) = psi(1 - z) - pi cot(pi z)
template <class Complex, class Policy>
Complex complex_digamma_imp(const Complex& z, const Policy& pol)
{
   BOOST_MATH_STD_USING
   using Real = tools::detail::real_from_complex_t<Complex>;
   const Real x = z.real(), y = z.imag();
   if (y == 0)
   {
      return Complex(BOOST_MATH_NAMESPACE::digamma(x, pol));
   }
   const Real radius = complex_gamma_stirling_radius<Real>();
   if ((x < 0) && (fabs(y) <= radius))
   {
      // pi cot(pi z) = pi (sin(pi x) cos(pi x) - i sinh(pi y) cosh(pi y)) / (sin(pi x)^2 + sinh(pi y)^2),
      // with sin and sinh scaled by the larger, m, so that the squares do not underflow next to a pole
      const Real pi = constants::pi<Real>();
      const Real s0 = sin_pi(x, pol), sh0 = sinh(pi * y), m = (std::max)(Real(fabs(s0)), Real(fabs(sh0)));
      const Real s = s0 / m, sh = sh0 / m, d = m * (s * s + sh * sh);
      return complex_digamma_imp(Complex(1 - x, -y), pol) - Complex(pi * s * cos_pi(x, pol) / d, -pi * sh * cosh(pi * y) / d);
   }
   Complex w = z, shift(Real(0));
   while ((w.real() <= radius) && (fabs(y) <= radius))
   {
      shift += Complex(Real(1)) / w;
      w += Real(1);
   }
   const Complex r = Complex(Real(1)) / w, r2 = r * r;
   const Real eps = tools::epsilon<Real>();
   Complex power = r2, sum = log(w) - r / Real(2) - shift;
   const int max_terms = tools::digits<Real>();
   for (int k = 1; k <= max_terms; ++k)
   {
      const Complex term = power * (bernoulli_b2n<Real>(k) / (2 * k));
      sum -= term;
      if (complex_gamma_abs<Real>(term.real(), term.imag()) <= eps * complex_gamma_abs<Real>(sum.real(), sum.imag()))
      {
         break;
      }
      power *= r2;
   }
   return sum;
}

} BOOST_MATH_NAMESPACE_END

#endif

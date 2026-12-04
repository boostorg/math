// Copyright John Maddock 2006.
// Copyright Paul A. Bristow 2007, 2009
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <boost/math/concepts/real_concept.hpp>
#define BOOST_TEST_MAIN
#include <boost/test/unit_test.hpp>
#include <boost/test/tools/floating_point_comparison.hpp>
#include <boost/math/special_functions/beta.hpp>
#include <boost/math/tools/stats.hpp>
#include <boost/math/tools/test.hpp>
#include <boost/math/constants/constants.hpp>
#include <type_traits>
#include <array>
#include "functor.hpp"

#include "handle_test_result.hpp"
#include "table_type.hpp"

#ifndef SC_
#define SC_(x) static_cast<typename table_type<T>::type>(BOOST_JOIN(x, L))
#endif

template <class T>
T ibeta_forwarder(T a, T b, T x)
{
   T derivative;
   boost::math::detail::ibeta_imp(a, b, x, boost::math::policies::policy<>(), false, true, &derivative);
   return derivative;
}

template <class Real, class T>
void do_test_beta(const T& data, const char* type_name, const char* test_name)
{
   typedef Real                   value_type;

   typedef value_type (*pg)(value_type, value_type, value_type);
#if defined(BOOST_MATH_NO_DEDUCED_FUNCTION_POINTERS)
   pg funcp = boost::math::ibeta_derivative<value_type, value_type, value_type>;
#else
   pg funcp = boost::math::ibeta_derivative;
#endif

   boost::math::tools::test_result<value_type> result;

#if !(defined(ERROR_REPORTING_MODE) && !defined(BETA_INC_FUNCTION_TO_TEST))
   std::cout << "Testing " << test_name << " with type " << type_name
      << "\n~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~\n";

   //
   // test ibeta_derivative against data:
   //
   result = boost::math::tools::test_hetero<Real>(
      data,
      bind_func<Real>(funcp, 0, 1, 2),
      extract_result<Real>(3));
   handle_test_result(result, data[result.worst()], result.worst(), type_name, "beta (incomplete)", test_name);
#endif

#if defined(BOOST_MATH_NO_DEDUCED_FUNCTION_POINTERS)
   funcp = ibeta_forwarder<value_type>;
#else
   funcp = ibeta_forwarder;
#endif

   if(boost::math::tools::digits<value_type>() > 40)
   {
      //
      // test ibeta_derivative against data:
      //
      result = boost::math::tools::test_hetero<Real>(
         data,
         bind_func<Real>(funcp, 0, 1, 2),
         extract_result<Real>(3));
      handle_test_result(result, data[result.worst()], result.worst(), type_name, "beta (incomplete, internal call test)", test_name);
   }
}

template <class T>
void test_beta(T, const char* name)
{
   //
   // The actual test data is rather verbose, so it's in a separate file
   //
   // The contents are as follows, each row of data contains
   // five items, input value a, input value b, integration limits x, beta(a, b, x) and ibeta(a, b, x):
   //
#if !defined(TEST_DATA) || (TEST_DATA == 1)
#  include "ibeta_derivative_small_data.ipp"

   do_test_beta<T>(ibeta_derivative_small_data, name, "Incomplete Beta Function Derivative: Small Values");
#endif

#if !defined(TEST_DATA) || (TEST_DATA == 2)
#  include "ibeta_derivative_data.ipp"

   do_test_beta<T>(ibeta_derivative_data, name, "Incomplete Beta Function Derivative: Medium Values");

#endif
#ifndef __SUNPRO_CC
#if !defined(TEST_DATA) || (TEST_DATA == 3)
#  include "ibeta_derivative_large_data.ipp"

   do_test_beta<T>(ibeta_derivative_large_data, name, "Incomplete Beta Function Derivative: Large and Diverse Values");
#endif
#endif
#if !defined(TEST_DATA) || (TEST_DATA == 4)
#  include "ibeta_derivative_int_data.ipp"

   do_test_beta<T>(ibeta_derivative_int_data, name, "Incomplete Beta Function Derivative: Small Integer Values");
#endif
}

template <class T>
void test_spots(T)
{
   using std::ldexp;
   T tolerance = boost::math::tools::epsilon<T>() * 40000;
      BOOST_CHECK_CLOSE(
         ::boost::math::ibeta_derivative(
            static_cast<T>(2),
            static_cast<T>(4),
            ldexp(static_cast<T>(1), -557)),
         static_cast<T>(4.23957586190238472641508753637420672781472122471791800210e-167L), tolerance * 4);
      BOOST_CHECK_CLOSE(
         ::boost::math::ibeta_derivative(
            static_cast<T>(2),
            static_cast<T>(4.5),
            ldexp(static_cast<T>(1), -557)),
         static_cast<T>(5.24647512910420109893867082626308082567071751558842352760e-167L), tolerance * 4);

      BOOST_IF_CONSTEXPR(std::numeric_limits<T>::has_quiet_NaN)
      {
         T n = std::numeric_limits<T>::quiet_NaN();
         BOOST_MATH_CHECK_THROW(::boost::math::ibeta_derivative(n, static_cast<T>(2.125), static_cast<T>(0.125)), std::domain_error);
         BOOST_MATH_CHECK_THROW(::boost::math::ibeta_derivative(static_cast<T>(2.125), n, static_cast<T>(0.125)), std::domain_error);
         BOOST_MATH_CHECK_THROW(::boost::math::ibeta_derivative(static_cast<T>(2.125), static_cast<T>(1.125), n), std::domain_error);
      }
      BOOST_IF_CONSTEXPR(std::numeric_limits<T>::has_infinity)
      {
         T n = std::numeric_limits<T>::infinity();
         BOOST_MATH_CHECK_THROW(::boost::math::ibeta_derivative(n, static_cast<T>(2.125), static_cast<T>(0.125)), std::domain_error);
         BOOST_MATH_CHECK_THROW(::boost::math::ibeta_derivative(static_cast<T>(2.125), n, static_cast<T>(0.125)), std::domain_error);
         BOOST_MATH_CHECK_THROW(::boost::math::ibeta_derivative(static_cast<T>(2.125), static_cast<T>(1.125), n), std::domain_error);
         BOOST_MATH_CHECK_THROW(::boost::math::ibeta_derivative(-n, static_cast<T>(2.125), static_cast<T>(0.125)), std::domain_error);
         BOOST_MATH_CHECK_THROW(::boost::math::ibeta_derivative(static_cast<T>(2.125), -n, static_cast<T>(0.125)), std::domain_error);
         BOOST_MATH_CHECK_THROW(::boost::math::ibeta_derivative(static_cast<T>(2.125), static_cast<T>(1.125), -n), std::domain_error);
      }
      //
      // Some additional tests: some of our internal root finding code uses a "back door" into
      // ibeta in order to compute ibeta and it's derivative at the same time, we need to 
      // exercise the special case handling in there as well as in the public interface
      // tested above.
      //
      T derivative = 0;
      boost::math::detail::ibeta_imp(T(1), T(2), T(0), boost::math::policies::policy<>(), false, true, &derivative);
      BOOST_CHECK_EQUAL(derivative, T(1));
      boost::math::detail::ibeta_imp(T(0.5), T(2), T(0), boost::math::policies::policy<>(), false, true, &derivative);
      BOOST_CHECK_GT(derivative, boost::math::tools::max_value<T>() / 3); // any large value will do
      BOOST_CHECK_LT(derivative, boost::math::tools::max_value<T>()); // But not so large that arithmetic overflows.
      boost::math::detail::ibeta_imp(T(2.5), T(2), T(0), boost::math::policies::policy<>(), false, true, &derivative);
      BOOST_CHECK_LT(derivative, boost::math::tools::min_value<T>() * 3); // any small value will do
      BOOST_CHECK_GT(derivative, T(0)); // But not zero.
      T val = boost::math::detail::ibeta_imp(T(0.5f), T(0.5f), T(0.25), boost::math::policies::policy<>(), false, true, &derivative);
      BOOST_CHECK_CLOSE(derivative, static_cast<T>(0.7351051938957227326817686644172925885298486404888542037324880270L), tolerance);
      BOOST_CHECK_CLOSE(val, static_cast<T>(0.3333333333333333333333333333333333333333333333333333333333333333L), tolerance);
      BOOST_CHECK_CLOSE(boost::math::beta(T(0.5f), T(0.5f), T(0.25)), static_cast<T>(1.0471975511965977461542144610931676280657231331250352736583148641L), tolerance);
      //
      // Error handling:
      //
      BOOST_CHECK_THROW(boost::math::ibeta_derivative(T(0), T(2), T(0.5)), std::domain_error);
      BOOST_CHECK_THROW(boost::math::ibeta_derivative(T(-1), T(2), T(0.5)), std::domain_error);
      BOOST_CHECK_THROW(boost::math::ibeta_derivative(T(1), T(0), T(0.5)), std::domain_error);
      BOOST_CHECK_THROW(boost::math::ibeta_derivative(T(1), T(-1), T(0.5)), std::domain_error);
      //
      // The leading terms x^a y^b / beta(a, b) lost up to 9 eps near the mean to the rounding of the first term of
      // the exponent, which is about -g.  Reference values from Arb, doubles only:
      //
      BOOST_IF_CONSTEXPR (std::is_same<T, double>::value)
      {
         typedef boost::math::policies::policy<boost::math::policies::promote_double<false> > no_promote;
         // Measured: at most 2.2 eps with contraction (-ffp-contract=on or fast), 3.004 eps without (x86 CI):
         T tolerance = boost::math::tools::epsilon<T>() * 4;
         BOOST_CHECK_CLOSE_FRACTION(::boost::math::ibeta_derivative(T(13.75), T(132.2), T(0.09503), no_promote()), static_cast<T>(16.2620218649512813145L), tolerance);
         BOOST_CHECK_CLOSE_FRACTION(::boost::math::ibeta_derivative(T(10.09), T(26.7), T(0.2817), no_promote()), static_cast<T>(5.26015522153723928254L), tolerance);
         BOOST_CHECK_CLOSE_FRACTION(::boost::math::ibeta_derivative(T(21.98), T(41.93), T(0.3487), no_promote()), static_cast<T>(6.61952926053123374081L), tolerance);
         BOOST_CHECK_CLOSE_FRACTION(::boost::math::ibeta_derivative(T(15.21), T(30.7), T(0.3279), no_promote()), static_cast<T>(5.72958483402182718067L), tolerance);
         BOOST_CHECK_CLOSE_FRACTION(::boost::math::ibeta_derivative(T(56.2), T(52.75), T(0.5072), no_promote()), static_cast<T>(8.17282632294558333472L), tolerance);
         BOOST_CHECK_CLOSE_FRACTION(::boost::math::ibeta_derivative(T(782), T(13.67), T(0.9832), no_promote()), static_cast<T>(87.6857498074179632276L), tolerance);
         BOOST_CHECK_CLOSE_FRACTION(::boost::math::ibeta_derivative(T(23.37), T(12.38), T(0.6454), no_promote()), static_cast<T>(4.89312563681850804428L), tolerance);
         BOOST_CHECK_CLOSE_FRACTION(::boost::math::ibeta_derivative(T(27.93), T(12.74), T(0.6779), no_promote()), static_cast<T>(5.32487717695550616177L), tolerance);
      }
      //
      // Issue #1681: for tiny x the prefix 1 / (x (1 - x)) overflowed before the power terms could bring it back
      // down, and for subnormal x the result was taken to be zero or infinite. Without promotion, so that each
      // type's own Lanczos approximation is used:
      //
      {
         typedef boost::math::policies::policy<boost::math::policies::promote_float<false>, boost::math::policies::promote_double<false> > no_promote;
         using std::log;
         using std::pow;
         const T tiny {boost::math::tools::min_value<T>()};
         BOOST_CHECK_EQUAL(::boost::math::ibeta_derivative(T(6), T(2), tiny, no_promote()), T(0));
         const T denorm {std::numeric_limits<T>::denorm_min()};
         // The rows below need an IEEE-like format, where min * max is about 4, so 1 / x overflows for subnormal x.
         // Tested as a product: MSVC rejects a constant-folded 1 / (min / 4) that overflows (C2124):
         if (std::numeric_limits<T>::is_specialized && (denorm > 0) && (tiny * boost::math::tools::max_value<T>() < 4))
         {
            // The prefix overflows. Recovered in logs, so the error grows with |log(x)|:
            T x {tiny / 2};
            T log_tolerance {-2 * boost::math::tools::epsilon<T>() * log(x)};
            BOOST_CHECK_CLOSE_FRACTION(::boost::math::ibeta_derivative(T(1), T(100), x, no_promote()), T(100), log_tolerance);
            BOOST_CHECK_CLOSE_FRACTION(::boost::math::ibeta_derivative(T(0.999), T(100), x, no_promote()), T(pow(x, T(0.999) - 1) / boost::math::beta(T(0.999), T(100))), log_tolerance);
            BOOST_CHECK_CLOSE_FRACTION(::boost::math::ibeta_derivative(T(1.5), T(100), x, no_promote()), T(pow(x, T(0.5)) / boost::math::beta(T(1.5), T(100))), log_tolerance);
            // MinGW's long double exp returns zero for any result below min_value, so a subnormal derivative is lost:
#if defined(__MINGW32__)
            const bool check_subnormal_result {std::numeric_limits<T>::digits <= 53};
#else
            const bool check_subnormal_result {true};
#endif
            // x is subnormal, so 1 / x overflows. With b = 1 the derivative is a x^(a - 1):
            for (const T sub : {T(ldexp(tiny, -std::numeric_limits<T>::digits / 2)), denorm})
            {
               log_tolerance = -2 * boost::math::tools::epsilon<T>() * log(sub);
               BOOST_CHECK_CLOSE_FRACTION(::boost::math::ibeta_derivative(T(1), T(2), sub, no_promote()), T(2), boost::math::tools::epsilon<T>() * 4);
               BOOST_CHECK_CLOSE_FRACTION(::boost::math::ibeta_derivative(T(0.999), T(1), sub, no_promote()), T(T(0.999) * pow(sub, T(0.999) - 1)), boost::math::tools::epsilon<T>() * 32);
               BOOST_CHECK_CLOSE_FRACTION(::boost::math::ibeta_derivative(T(1.001), T(1), sub, no_promote()), T(T(1.001) * pow(sub, T(1.001) - 1)), boost::math::tools::epsilon<T>() * 32);
               BOOST_CHECK_CLOSE_FRACTION(::boost::math::ibeta_derivative(T(0.5), T(1), sub, no_promote()), T(T(0.5) * pow(sub, T(-0.5))), log_tolerance);
               BOOST_CHECK_CLOSE_FRACTION(::boost::math::ibeta_derivative(T(1.5), T(1), sub, no_promote()), T(T(1.5) * pow(sub, T(0.5))), log_tolerance);
               if (check_subnormal_result)
               {
                  BOOST_CHECK_CLOSE_FRACTION(::boost::math::ibeta_derivative(T(2), T(1), sub, no_promote()), T(2 * sub), log_tolerance);
               }
               BOOST_CHECK_CLOSE_FRACTION(::boost::math::ibeta_derivative(T(1), T(100), sub, no_promote()), T(100), boost::math::tools::epsilon<T>() * 32);
            }
            BOOST_CHECK_EQUAL(::boost::math::ibeta_derivative(T(6), T(2), denorm, no_promote()), T(0));
            // x^2 underflows to zero, but the derivative 2 x is a normal number:
            x = ldexp(T(1), std::numeric_limits<T>::min_exponent * 3 / 4);
            log_tolerance = -2 * boost::math::tools::epsilon<T>() * log(x);
            BOOST_CHECK_CLOSE_FRACTION(::boost::math::ibeta_derivative(T(2), T(1), x, no_promote()), T(2 * x), log_tolerance);
            // With a just above 1 and b < 1, x^a went deep subnormal (or to zero) before the prefix could bring
            // it back, leaving few or no correct digits. These must not raise a spurious underflow either:
            typedef boost::math::policies::policy<boost::math::policies::promote_float<false>, boost::math::policies::promote_double<false>, boost::math::policies::underflow_error<boost::math::policies::throw_on_error> > no_promote_underflow_throw;
            for (const T target : {T(ldexp(tiny, -std::numeric_limits<T>::digits / 2)), denorm})
            {
               x = pow(target, 1 / T(1.1)) / 4;
               log_tolerance = -2 * boost::math::tools::epsilon<T>() * log(x);
               for (const T b : {T(0.5), T(0.9)})
               {
                  for (const T a : {T(1.1), T(1.2)})
                  {
                     BOOST_CHECK_CLOSE_FRACTION(::boost::math::ibeta_derivative(a, b, x, no_promote_underflow_throw()), T(pow(x, a - 1) / boost::math::beta(a, b)), log_tolerance);
                  }
               }
            }
            BOOST_CHECK_THROW(::boost::math::ibeta_derivative(T(6), T(2), denorm, no_promote_underflow_throw()), std::underflow_error);
            // A power deep in the subnormals was also used unchecked to sidestep an underflow (float shows it here):
            log_tolerance = -2 * boost::math::tools::epsilon<T>() * log(tiny);
            BOOST_CHECK_CLOSE_FRACTION(::boost::math::ibeta_derivative(T(1.001), T(0.84), tiny, no_promote()), T(pow(tiny, T(1.001) - 1) / boost::math::beta(T(1.001), T(0.84))), log_tolerance);
            // A genuine overflow, about 0.001 x^-0.999. The policy is explicit since pch_light.hpp ignores overflow:
            typedef boost::math::policies::policy<boost::math::policies::promote_float<false>, boost::math::policies::promote_double<false>, boost::math::policies::overflow_error<boost::math::policies::throw_on_error> > no_promote_throw;
            BOOST_CHECK_THROW(::boost::math::ibeta_derivative(T(0.001), T(2), denorm, no_promote_throw()), std::overflow_error);
         }
      }
}


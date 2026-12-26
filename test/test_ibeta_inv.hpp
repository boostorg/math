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
#include <boost/math/special_functions/next.hpp>  // for has_denorm_now
#include <boost/math/special_functions/math_fwd.hpp>
#include <boost/math/tools/stats.hpp>
#include "../include_private/boost/math/tools/test.hpp"
#include <boost/math/constants/constants.hpp>
#include <type_traits>
#include <array>
#include "functor.hpp"

#include "handle_test_result.hpp"
#include "table_type.hpp"

#ifndef SC_
#define SC_(x) static_cast<typename table_type<T>::type>(BOOST_JOIN(x, L))
#endif

template <class Real, class T>
void test_inverses(const T& data)
{
   using namespace std;
   //typedef typename T::value_type row_type;
   typedef Real                   value_type;

   value_type precision = static_cast<value_type>(ldexp(1.0, 1-boost::math::policies::digits<value_type, boost::math::policies::policy<> >()/2)) * 100;
   if(boost::math::policies::digits<value_type, boost::math::policies::policy<> >() < 50)
      precision = 1;   // 1% or two decimal digits, all we can hope for when the input is truncated

   for(unsigned i = 0; i < data.size(); ++i)
   {
      //
      // These inverse tests are thrown off if the output of the
      // incomplete beta is too close to 1: basically there is insuffient
      // information left in the value we're using as input to the inverse
      // to be able to get back to the original value.
      //
      if(Real(data[i][5]) == 0)
         BOOST_CHECK_EQUAL(boost::math::ibeta_inv(Real(data[i][0]), Real(data[i][1]), Real(data[i][5])), value_type(0));
      else if((1 - Real(data[i][5]) > 0.001) 
         && (fabs(Real(data[i][5])) > 2 * boost::math::tools::min_value<value_type>()) 
         && (fabs(Real(data[i][5])) > 2 * boost::math::tools::min_value<double>()))
      {
         value_type inv = boost::math::ibeta_inv(Real(data[i][0]), Real(data[i][1]), Real(data[i][5]));
         BOOST_CHECK_CLOSE(Real(data[i][2]), inv, precision);
      }
      else if(1 == Real(data[i][5]))
         BOOST_CHECK_EQUAL(boost::math::ibeta_inv(Real(data[i][0]), Real(data[i][1]), Real(data[i][5])), value_type(1));

      if(Real(data[i][6]) == 0)
         BOOST_CHECK_EQUAL(boost::math::ibetac_inv(Real(data[i][0]), Real(data[i][1]), Real(data[i][6])), value_type(1));
      else if((1 - Real(data[i][6]) > 0.001) 
         && (fabs(Real(data[i][6])) > 2 * boost::math::tools::min_value<value_type>()) 
         && (fabs(Real(data[i][6])) > 2 * boost::math::tools::min_value<double>()))
      {
         value_type inv = boost::math::ibetac_inv(Real(data[i][0]), Real(data[i][1]), Real(data[i][6]));
         BOOST_CHECK_CLOSE(Real(data[i][2]), inv, precision);
      }
      else if(Real(data[i][6]) == 1)
         BOOST_CHECK_EQUAL(boost::math::ibetac_inv(Real(data[i][0]), Real(data[i][1]), Real(data[i][6])), value_type(0));
   }
}

template <class Real, class T>
void test_inverses2(const T& data, const char* type_name, const char* test_name)
{
#if !(defined(ERROR_REPORTING_MODE) && !defined(IBETA_INV_FUNCTION_TO_TEST))
   //typedef typename T::value_type row_type;
   typedef Real                   value_type;

   typedef value_type (*pg)(value_type, value_type, value_type);
#ifdef IBETA_INV_FUNCTION_TO_TEST
   pg funcp = IBETA_INV_FUNCTION_TO_TEST;
#elif defined(BOOST_MATH_NO_DEDUCED_FUNCTION_POINTERS)
   pg funcp = boost::math::ibeta_inv<value_type, value_type, value_type>;
#else
   pg funcp = boost::math::ibeta_inv;
#endif

   boost::math::tools::test_result<value_type> result;

   std::cout << "Testing " << test_name << " with type " << type_name
      << "\n~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~\n";

   //
   // test ibeta_inv(T, T, T) against data:
   //
   result = boost::math::tools::test_hetero<Real>(
      data,
      bind_func<Real>(funcp, 0, 1, 2),
      extract_result<Real>(3));
   handle_test_result(result, data[result.worst()], result.worst(), type_name, "ibeta_inv", test_name);
   //
   // test ibetac_inv(T, T, T) against data:
   //
#ifdef IBETAC_INV_FUNCTION_TO_TEST
   funcp = IBETAC_INV_FUNCTION_TO_TEST;
#elif defined(BOOST_MATH_NO_DEDUCED_FUNCTION_POINTERS)
   funcp = boost::math::ibetac_inv<value_type, value_type, value_type>;
#else
   funcp = boost::math::ibetac_inv;
#endif
   result = boost::math::tools::test_hetero<Real>(
      data,
      bind_func<Real>(funcp, 0, 1, 2),
      extract_result<Real>(4));
   handle_test_result(result, data[result.worst()], result.worst(), type_name, "ibetac_inv", test_name);
#endif
}


template <class T>
void test_beta(T, const char* name)
{
#if !defined(ERROR_REPORTING_MODE)
   (void)name;
   //
   // The actual test data is rather verbose, so it's in a separate file
   //
   // The contents are as follows, each row of data contains
   // five items, input value a, input value b, integration limits x, beta(a, b, x) and ibeta(a, b, x):
   //
#if !defined(TEST_DATA) || (TEST_DATA == 1)
#  include "ibeta_small_data.ipp"

   test_inverses<T>(ibeta_small_data);
#endif

#if !defined(TEST_DATA) || (TEST_DATA == 2)
#  include "ibeta_data.ipp"

   test_inverses<T>(ibeta_data);
#endif

#if !defined(TEST_DATA) || (TEST_DATA == 3)
#  include "ibeta_large_data.ipp"

   test_inverses<T>(ibeta_large_data);
#endif

#endif

#if !defined(TEST_DATA) || (TEST_DATA == 4)
#  include "ibeta_inv_data.ipp"

   test_inverses2<T>(ibeta_inv_data, name, "Inverse incomplete beta");
#endif
}

template <class T>
void test_spots(T)
{
   BOOST_MATH_STD_USING
   //
   // basic sanity checks, tolerance is 100 epsilon expressed as a percentage:
   //
   T tolerance = boost::math::tools::epsilon<T>() * 10000;
   BOOST_CHECK_CLOSE(
      ::boost::math::ibeta_inv(
         static_cast<T>(1),
         static_cast<T>(2),
         static_cast<T>(0.5)),
      static_cast<T>(0.29289321881345247559915563789515096071516406231153L), tolerance);
   BOOST_CHECK_CLOSE(
      ::boost::math::ibeta_inv(
         static_cast<T>(3),
         static_cast<T>(0.5),
         static_cast<T>(0.5)),
      static_cast<T>(0.92096723292382700385142816696980724853063433975470L), tolerance);
   BOOST_CHECK_CLOSE(
      ::boost::math::ibeta_inv(
         static_cast<T>(20.125),
         static_cast<T>(0.5),
         static_cast<T>(0.5)),
      static_cast<T>(0.98862133312917003480022776106012775747685870929920L), tolerance);
   BOOST_CHECK_CLOSE(
      ::boost::math::ibeta_inv(
         static_cast<T>(40),
         static_cast<T>(80),
         static_cast<T>(0.5)),
      static_cast<T>(0.33240456430025026300937492802591128972548660643778L), tolerance);
   BOOST_CHECK_CLOSE(
      ::boost::math::ibeta_inv(
         static_cast<T>(40),
         static_cast<T>(0.5),
         ldexp(T(1), -30)),
      static_cast<T>(0.624305407878048788716096298053941618358257550305573588792717L), tolerance);
   BOOST_CHECK_CLOSE(
      ::boost::math::ibeta_inv(
         static_cast<T>(40),
         static_cast<T>(0.5),
         static_cast<T>(1 - ldexp(T(1), -30))),
      static_cast<T>(0.99999999999999999998286262026583217516676792408012252456039L), tolerance);
   BOOST_CHECK_CLOSE(
      ::boost::math::ibeta_inv(
         static_cast<T>(0.5),
         static_cast<T>(40),
         static_cast<T>(ldexp(T(1), -30))),
      static_cast<T>(1.713737973416782483323207591987747543960774485649459249e-20L), tolerance);
   BOOST_CHECK_CLOSE(
      ::boost::math::ibeta_inv(
         static_cast<T>(0.5),
         static_cast<T>(0.75),
         static_cast<T>(ldexp(T(1), -30))),
      static_cast<T>(1.245132488513853853809715434621955746959615015005382639e-18L), tolerance);
   BOOST_CHECK_CLOSE(
      ::boost::math::ibeta_inv(
         static_cast<T>(0.5),
         static_cast<T>(0.5),
         static_cast<T>(0.25)),
      static_cast<T>(0.1464466094067262377995778189475754803575820311557629L), tolerance);
   BOOST_CHECK_CLOSE(
      ::boost::math::ibeta_inv(
         static_cast<T>(0.5),
         static_cast<T>(0.5),
         static_cast<T>(0.75)),
      static_cast<T>(0.853553390593273762200422181052424519642417968844237018294169L), tolerance);
   BOOST_CHECK_CLOSE(
      ::boost::math::ibeta_inv(
         static_cast<T>(1),
         static_cast<T>(5),
         static_cast<T>(0.125)),
      static_cast<T>(0.026352819384831863473794894078665766580641189002729204514544L), tolerance);
   BOOST_CHECK_CLOSE(
      ::boost::math::ibeta_inv(
         static_cast<T>(5),
         static_cast<T>(1),
         static_cast<T>(0.125)),
      static_cast<T>(0.659753955386447129687000985614820066516734506596709340752903L), tolerance);
   BOOST_CHECK_CLOSE(
      ::boost::math::ibeta_inv(
         static_cast<T>(1),
         static_cast<T>(0.125),
         static_cast<T>(0.125)),
      static_cast<T>(0.656391084194183349609374999999999999999999999999999999999999L), tolerance);
   BOOST_CHECK_CLOSE(
      ::boost::math::ibeta_inv(
         static_cast<T>(0.125),
         static_cast<T>(1),
         static_cast<T>(0.125)),
      static_cast<T>(5.960464477539062500000e-8), tolerance);
   BOOST_CHECK_CLOSE(
      ::boost::math::ibetac_inv(
         static_cast<T>(5),
         static_cast<T>(1),
         static_cast<T>(0.125)),
      static_cast<T>(0.973647180615168136526205105921334233419358810997270795485455L), tolerance);
   BOOST_CHECK_CLOSE(
      ::boost::math::ibetac_inv(
         static_cast<T>(1),
         static_cast<T>(5),
         static_cast<T>(0.125)),
      static_cast<T>(0.340246044613552870312999014385179933483265493403290659247096L), tolerance);
   BOOST_CHECK_CLOSE(
      ::boost::math::ibetac_inv(
         static_cast<T>(0.125),
         static_cast<T>(1),
         static_cast<T>(0.125)),
      static_cast<T>(0.343608915805816650390625000000000000000000000000000000000000L), tolerance);
   BOOST_CHECK_CLOSE(
      ::boost::math::ibetac_inv(
         static_cast<T>(1),
         static_cast<T>(0.125),
         static_cast<T>(0.125)),
      static_cast<T>(0.99999994039535522460937500000000000000000000000L), tolerance);
   //
   // Bug cases, issue 873:
   //
   if ((std::numeric_limits<T>::max)() > static_cast<T>(1e50))
   {
      BOOST_CHECK_CLOSE(
         ::boost::math::ibeta_inv(
            static_cast<T>(1e50L),
            static_cast<T>(10),
            static_cast<T>(1) / static_cast<T>(10)),
         static_cast<T>(1), tolerance);
      BOOST_CHECK_CLOSE(
         ::boost::math::ibetac_inv(
            static_cast<T>(1e50L),
            static_cast<T>(10),
            static_cast<T>(1) / static_cast<T>(10)),
         static_cast<T>(1), tolerance);
   }
   if (std::numeric_limits<T>::has_quiet_NaN)
   {
      T n = std::numeric_limits<T>::quiet_NaN();
      BOOST_MATH_CHECK_THROW(::boost::math::ibeta_inv(n, static_cast<T>(2.125), static_cast<T>(0.125)), std::domain_error);
      BOOST_MATH_CHECK_THROW(::boost::math::ibeta_inv(static_cast<T>(2.125), n, static_cast<T>(0.125)), std::domain_error);
      BOOST_MATH_CHECK_THROW(::boost::math::ibeta_inv(static_cast<T>(2.125), static_cast<T>(1.125), n), std::domain_error);
   }
   if (std::numeric_limits<T>::has_infinity)
   {
      T n = std::numeric_limits<T>::infinity();
      BOOST_MATH_CHECK_THROW(::boost::math::ibeta_inv(n, static_cast<T>(2.125), static_cast<T>(0.125)), std::domain_error);
      BOOST_MATH_CHECK_THROW(::boost::math::ibeta_inv(static_cast<T>(2.125), n, static_cast<T>(0.125)), std::domain_error);
      BOOST_MATH_CHECK_THROW(::boost::math::ibeta_inv(static_cast<T>(2.125), static_cast<T>(1.125), n), std::domain_error);
      BOOST_MATH_CHECK_THROW(::boost::math::ibeta_inv(-n, static_cast<T>(2.125), static_cast<T>(0.125)), std::domain_error);
      BOOST_MATH_CHECK_THROW(::boost::math::ibeta_inv(static_cast<T>(2.125), -n, static_cast<T>(0.125)), std::domain_error);
      BOOST_MATH_CHECK_THROW(::boost::math::ibeta_inv(static_cast<T>(2.125), static_cast<T>(1.125), -n), std::domain_error);
   }
   #ifndef BOOST_MATH_ENABLE_SYCL
   if (boost::math::detail::has_denorm_now<T>())
   {
      T m = std::numeric_limits<T>::denorm_min();
      T small = 2 * (std::numeric_limits<T>::min)();
      BOOST_CHECK((boost::math::isfinite)(boost::math::ibeta_inv(m, static_cast<T>(2.125), static_cast<T>(0.125))));
      BOOST_CHECK((boost::math::isfinite)(boost::math::ibeta_inv(m, m, static_cast<T>(0.125))));
      BOOST_CHECK_LT(boost::math::ibeta_inv(m, static_cast<T>(12.125), static_cast<T>(0.125)), small);
      BOOST_CHECK((boost::math::isfinite)(boost::math::ibeta_inv(static_cast<T>(2.125), m, static_cast<T>(0.125))));
      BOOST_CHECK((boost::math::isfinite)(boost::math::ibeta_inv(static_cast<T>(12.125), m, static_cast<T>(0.125))));
      BOOST_CHECK((boost::math::isfinite)(boost::math::ibeta_inv(m, m, static_cast<T>(0.125))));
   }
   #endif
   //
   // scipy: https://github.com/scipy/scipy/issues/21725
   //
   BOOST_CHECK_CLOSE(
      ::boost::math::ibeta_inv(
         static_cast<T>(1.0e11L),
         static_cast<T>(1.0e13L),
         static_cast<T>(0.995L)),
      static_cast<T>(0.0099010703473402885173268397418009652L), 5e-10);
   //
   // min(a, b) == 1000 exactly used to fall between two strict comparisons
   // when selecting the initial guess, so that no guess was set at all:
   // https://github.com/boostorg/math/issues/1511
   //
   // The generic (non-Lanczos) code used by real_concept is far less
   // accurate for arguments this large, whatever the value of min(a, b),
   // so only the built-in floating point types get the usual tolerance:
   //
   T tolerance_1511 = tolerance * (std::is_floating_point<T>::value ? 1 : 100000000);
   BOOST_CHECK_CLOSE(
      ::boost::math::ibeta_inv(
         static_cast<T>(1000),
         static_cast<T>(1.0e9L),
         static_cast<T>(0.025L)),
      static_cast<T>(9.389721085563963404180136990833102726849528911e-7L), tolerance_1511);
   BOOST_CHECK_CLOSE(
      ::boost::math::ibeta_inv(
         static_cast<T>(1.0e9L),
         static_cast<T>(1000),
         static_cast<T>(0.975L)),
      static_cast<T>(0.999999061027891443603659581986300916689727315L), tolerance_1511);
   BOOST_CHECK_CLOSE(
      ::boost::math::ibetac_inv(
         static_cast<T>(1000),
         static_cast<T>(1.0e9L),
         static_cast<T>(0.975L)),
      static_cast<T>(9.389721085563963404180136990833102726849528911e-7L), tolerance_1511);
   BOOST_CHECK_CLOSE(
      ::boost::math::ibeta_inv(
         static_cast<T>(1000),
         static_cast<T>(1.0e9L),
         static_cast<T>(0.5L)),
      static_cast<T>(9.996656874277116690802174656563429711990058656e-7L), tolerance_1511);
   BOOST_CHECK_CLOSE(
      ::boost::math::ibeta_inv(
         static_cast<T>(1000),
         static_cast<T>(2.0e7L),
         static_cast<T>(0.025L)),
      static_cast<T>(4.694637640096960118983038721439854358366856456e-5L), tolerance_1511);
   BOOST_CHECK_CLOSE(
      ::boost::math::ibeta_inv(
         static_cast<T>(1000),
         static_cast<T>(1.0e12L),
         static_cast<T>(0.025L)),
      static_cast<T>(9.389730174978430291685459639013695242587542550e-10L), tolerance_1511);
   //
   // The same case with promotion to a wider type switched off, so that it is
   // exercised in the working precision on every platform: with promotion to
   // an 80-bit long double the iteration could recover from the missing guess.
   //
   {
      boost::math::policies::policy<boost::math::policies::promote_float<false>, boost::math::policies::promote_double<false> > no_promotion;
      BOOST_CHECK_CLOSE(
         ::boost::math::ibeta_inv(static_cast<T>(1000), static_cast<T>(1.0e9L), static_cast<T>(0.025L), no_promotion),
         static_cast<T>(9.389721085563963404180136990833102726849528911e-7L), tolerance_1511);
      BOOST_CHECK_CLOSE(
         ::boost::math::ibeta_inv(static_cast<T>(1.0e9L), static_cast<T>(1000), static_cast<T>(0.975L), no_promotion),
         static_cast<T>(0.999999061027891443603659581986300916689727315L), tolerance_1511);
      BOOST_CHECK_CLOSE(
         ::boost::math::ibeta_inv(static_cast<T>(1000), static_cast<T>(2.0e7L), static_cast<T>(0.025L), no_promotion),
         static_cast<T>(4.694637640096960118983038721439854358366856456e-5L), tolerance_1511);
   }
   //
   // For large a and b, the power terms (x^a)(y^b)/B(a, b) in ibeta lost about
   // eps max(a, b) min(x, y) in the bases of the exponents. Where the compiler
   // contracts x b - y a into an fma, that was a relative error of 1e-11 here,
   // and the inverse converged to the root of the inaccurate function:
   //
   BOOST_CHECK_CLOSE(
      ::boost::math::ibeta_inv(static_cast<T>(1.0e5L), static_cast<T>(1.0e7L), static_cast<T>(0.5L)),
      static_cast<T>(0.009900957749257592174244117422247546495548854468L), tolerance_1511);
   {
      boost::math::policies::policy<boost::math::policies::promote_float<false>, boost::math::policies::promote_double<false> > no_promotion;
      BOOST_CHECK_CLOSE(
         ::boost::math::ibeta_inv(static_cast<T>(1.0e5L), static_cast<T>(1.0e7L), static_cast<T>(0.5L), no_promotion),
         static_cast<T>(0.009900957749257592174244117422247546495548854468L), tolerance_1511);
   }
   //
   // The second derivative handed to the root finder had the wrong sign
   // whenever the target was p rather than q.  Check it against cases with
   // simple closed forms: I_x(2, 1) = x^2 and I_x(2, 3) = 6x^2 - 8x^3 + 3x^4.
   //
   {
      typedef boost::math::policies::policy<> pol_type;
      boost::math::detail::ibeta_roots<T, pol_type> r1(static_cast<T>(2), static_cast<T>(1), static_cast<T>(0.5), false);
      boost::math::detail::ibeta_roots<T, pol_type> r1c(static_cast<T>(2), static_cast<T>(1), static_cast<T>(0.5), true);
      BOOST_CHECK_CLOSE(boost::math::get<1>(r1(static_cast<T>(0.25))), static_cast<T>(0.5), tolerance);
      BOOST_CHECK_CLOSE(boost::math::get<2>(r1(static_cast<T>(0.25))), static_cast<T>(2), tolerance);
      BOOST_CHECK_CLOSE(boost::math::get<1>(r1c(static_cast<T>(0.25))), static_cast<T>(-0.5), tolerance);
      BOOST_CHECK_CLOSE(boost::math::get<2>(r1c(static_cast<T>(0.25))), static_cast<T>(-2), tolerance);
      boost::math::detail::ibeta_roots<T, pol_type> r2(static_cast<T>(2), static_cast<T>(3), static_cast<T>(0.5), false);
      boost::math::detail::ibeta_roots<T, pol_type> r2c(static_cast<T>(2), static_cast<T>(3), static_cast<T>(0.5), true);
      BOOST_CHECK_CLOSE(boost::math::get<1>(r2(static_cast<T>(0.25))), static_cast<T>(1.6875), tolerance);
      BOOST_CHECK_CLOSE(boost::math::get<2>(r2(static_cast<T>(0.25))), static_cast<T>(2.25), tolerance);
      BOOST_CHECK_CLOSE(boost::math::get<1>(r2c(static_cast<T>(0.25))), static_cast<T>(-1.6875), tolerance);
      BOOST_CHECK_CLOSE(boost::math::get<2>(r2c(static_cast<T>(0.25))), static_cast<T>(-2.25), tolerance);
   }
   //
   // With that sign wrong, Halley iteration was only second order, which left
   // errors of tens to hundreds of ulps for large a and b whenever the evaluation
   // was not promoted to a wider type.  These points were among the worst:
   //
   if (std::numeric_limits<T>::is_specialized && (std::numeric_limits<T>::digits == std::numeric_limits<double>::digits))
   {
      boost::math::policies::policy<boost::math::policies::promote_double<false> > no_promotion;
      T tol = boost::math::tools::epsilon<T>() * 2000;   // 20 eps as a percentage
      BOOST_CHECK_CLOSE(
         ::boost::math::ibeta_inv(static_cast<T>(2000), static_cast<T>(1.0e9), static_cast<T>(0.006940925861941986), no_promotion),
         static_cast<T>(1.891653812057568512817838421240351406e-06L), tol);
      BOOST_CHECK_CLOSE(
         ::boost::math::ibeta_inv(static_cast<T>(1000), static_cast<T>(1.0e9), static_cast<T>(0.006940925861941986), no_promotion),
         static_cast<T>(9.238836420371353708007156030941301367e-07L), tol);
      BOOST_CHECK_CLOSE(
         ::boost::math::ibeta_inv(static_cast<T>(40), static_cast<T>(80), static_cast<T>(0.05189222238401044), no_promotion),
         static_cast<T>(2.651352194946371952577010439645915240e-01L), tol);
   }
   //
   // Far out in the lower tail the asymptotic starting guesses are poor, and
   // the iteration could run out of steps before reaching the root.  The start
   // now comes from the power series there.  Reference values are from the
   // finite sum for integer a in exact decimal arithmetic.
   //
   if (std::numeric_limits<T>::is_specialized && (std::numeric_limits<T>::min_exponent10 < -260))
   {
      BOOST_CHECK_CLOSE(
         ::boost::math::ibeta_inv(static_cast<T>(2), static_cast<T>(4), static_cast<T>(1e-100L)),
         static_cast<T>(3.1622776601683793319988935444327185337196e-51L), tolerance);
      BOOST_CHECK_CLOSE(
         ::boost::math::ibeta_inv(static_cast<T>(3), static_cast<T>(3), static_cast<T>(1e-200L)),
         static_cast<T>(1.0e-67L), tolerance);
      BOOST_CHECK_CLOSE(
         ::boost::math::ibeta_inv(static_cast<T>(10), static_cast<T>(10000), static_cast<T>(1e-250L)),
         static_cast<T>(4.5266918634202858901451019656158915843844e-29L), tolerance);
      BOOST_CHECK_CLOSE(
         ::boost::math::ibeta_inv(static_cast<T>(5), static_cast<T>(1.0e6L), static_cast<T>(1e-150L)),
         static_cast<T>(2.6051658743682083165731837839652844149311e-36L), tolerance);
      BOOST_CHECK_EQUAL(
         ::boost::math::ibetac_inv(static_cast<T>(4), static_cast<T>(2), static_cast<T>(1e-100L)),
         static_cast<T>(1));
   }
   //
   // a == b and p == 1/2: the root is exactly the inflection point, which was also the upper
   // bound of the search, and the root finder only crept up on it, to ~sqrt(eps).  For real_concept ibeta itself
   // is ~7 eps out at x = 1/2, which the inverse divides by the density there; with a 113-bit long double
   // (aarch64 Linux) real_concept's inverse at a = b = 1.0002 was measured 109 eps out:
   //
   T inflection_tolerance = (std::is_same<T, boost::math::concepts::real_concept>::value ? (boost::math::tools::digits<T>() > 64 ? 160 : 64) : (boost::math::tools::digits<T>() > 64 ? 16 : 8)) * boost::math::tools::epsilon<T>();
   BOOST_CHECK_CLOSE_FRACTION(::boost::math::ibeta_inv(T(1.0002383038393605L), T(1.0002383038393605L), T(0.5)), T(0.5), inflection_tolerance);
   BOOST_CHECK_CLOSE_FRACTION(::boost::math::ibeta_inv(T(0.36209832717702123L), T(0.36209832717702123L), T(0.5)), T(0.5), inflection_tolerance);
   BOOST_CHECK_CLOSE_FRACTION(::boost::math::ibeta_inv(T(2.495355969835936L), T(2.495355969835936L), T(0.5)), T(0.5), inflection_tolerance);
   //
   // Near the mean ibeta used to sidestep to a series that lost up to 250 eps, which the inverses inherited.
   // Reference values from a 100-digit evaluation, doubles only:
   //
   BOOST_IF_CONSTEXPR (std::is_same<T, double>::value)
   {
      typedef boost::math::policies::policy<boost::math::policies::promote_double<false> > no_promote;
      T fine_tolerance = boost::math::tools::epsilon<T>() * 4;
      BOOST_CHECK_CLOSE_FRACTION(::boost::math::ibeta_inv(T(26.915348039269173), T(31.260793671239576), T(0.5), no_promote()), static_cast<T>(0.462221785758236606742689160666476137835L), fine_tolerance);
      BOOST_CHECK_CLOSE_FRACTION(::boost::math::ibetac_inv(T(30.902954325135934), T(305.49211132155142), T(0.025), no_promote()), static_cast<T>(0.1248965682964306624656343882252054888054L), fine_tolerance);
   }
   //
   // a == b == 1 is the uniform distribution, so x == p and y == q.  ibetac_inv used to return
   // y = 1 - (1 - q), which lost every digit of a small q, see https://github.com/boostorg/math/pull/1676:
   //
   const T unit_tolerance {boost::math::tools::epsilon<T>() * 4};
   const T one {1};
   for (T v {one / 3}; v > boost::math::tools::min_value<T>() * 4096; v /= 1024)
   {
      const T complement {one - v};
      T y {};
      T x {::boost::math::ibetac_inv(one, one, v, &y)};
      BOOST_CHECK_CLOSE_FRACTION(x, complement, unit_tolerance);
      BOOST_CHECK_CLOSE_FRACTION(y, v, unit_tolerance);
      x = ::boost::math::ibeta_inv(one, one, v, &y);
      BOOST_CHECK_CLOSE_FRACTION(x, v, unit_tolerance);
      BOOST_CHECK_CLOSE_FRACTION(y, complement, unit_tolerance);
   }
   //
   // The same again with the probability in a narrower type than the result:
   // the complement must still be accurate to the precision of the result type.
   //
   for (const float narrow : {0.75F, 0.1F, 1e-3F, 1e-7F, 1e-10F})
   {
      const T v {static_cast<T>(narrow)};
      const T complement {one - v};
      T y {};
      const T x {::boost::math::ibeta_inv(one, one, narrow, &y)};
      BOOST_CHECK_CLOSE_FRACTION(x, v, unit_tolerance);
      BOOST_CHECK_CLOSE_FRACTION(y, complement, unit_tolerance);
      ::boost::math::ibetac_inv(one, one, narrow, &y);
      BOOST_CHECK_CLOSE_FRACTION(y, v, unit_tolerance);
   }
}


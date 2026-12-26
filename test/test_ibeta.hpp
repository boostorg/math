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
void do_test_beta(const T& data, const char* type_name, const char* test_name)
{
   typedef Real                   value_type;

   typedef value_type (*pg)(value_type, value_type, value_type);
#ifdef BETA_INC_FUNCTION_TO_TEST
   pg funcp = BETA_INC_FUNCTION_TO_TEST;
#elif defined(BOOST_MATH_NO_DEDUCED_FUNCTION_POINTERS)
   pg funcp = boost::math::beta<value_type, value_type, value_type>;
#else
   pg funcp = boost::math::beta;
#endif

   boost::math::tools::test_result<value_type> result;

#if !(defined(ERROR_REPORTING_MODE) && !defined(BETA_INC_FUNCTION_TO_TEST))
   std::cout << "Testing " << test_name << " with type " << type_name
      << "\n~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~\n";

   //
   // test beta against data:
   //
   result = boost::math::tools::test_hetero<Real>(
      data,
      bind_func<Real>(funcp, 0, 1, 2),
      extract_result<Real>(3));
   handle_test_result(result, data[result.worst()], result.worst(), type_name, "beta (incomplete)", test_name);
#endif

#ifdef BETAC_INC_FUNCTION_TO_TEST
   funcp = BETAC_INC_FUNCTION_TO_TEST;
#elif defined(BOOST_MATH_NO_DEDUCED_FUNCTION_POINTERS)
   funcp = boost::math::betac<value_type, value_type, value_type>;
#else
   funcp = boost::math::betac;
#endif
#if !(defined(ERROR_REPORTING_MODE) && !defined(BETAC_INC_FUNCTION_TO_TEST))
   result = boost::math::tools::test_hetero<Real>(
      data,
      bind_func<Real>(funcp, 0, 1, 2),
      extract_result<Real>(4));
   handle_test_result(result, data[result.worst()], result.worst(), type_name, "betac", test_name);
#endif
#ifdef IBETA_FUNCTION_TO_TEST
   funcp = IBETA_FUNCTION_TO_TEST;
#elif defined(BOOST_MATH_NO_DEDUCED_FUNCTION_POINTERS)
   funcp = boost::math::ibeta<value_type, value_type, value_type>;
#else
   funcp = boost::math::ibeta;
#endif
#if !(defined(ERROR_REPORTING_MODE) && !defined(IBETA_FUNCTION_TO_TEST))
   result = boost::math::tools::test_hetero<Real>(
      data,
      bind_func<Real>(funcp, 0, 1, 2),
      extract_result<Real>(5));
   handle_test_result(result, data[result.worst()], result.worst(), type_name, "ibeta", test_name);
#endif
#ifdef IBETAC_FUNCTION_TO_TEST
   funcp = IBETAC_FUNCTION_TO_TEST;
#elif defined(BOOST_MATH_NO_DEDUCED_FUNCTION_POINTERS)
   funcp = boost::math::ibetac<value_type, value_type, value_type>;
#else
   funcp = boost::math::ibetac;
#endif
#if !(defined(ERROR_REPORTING_MODE) && !defined(IBETAC_FUNCTION_TO_TEST))
   result = boost::math::tools::test_hetero<Real>(
      data,
      bind_func<Real>(funcp, 0, 1, 2),
      extract_result<Real>(6));
   handle_test_result(result, data[result.worst()], result.worst(), type_name, "ibetac", test_name);
   std::cout << std::endl;
#endif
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
#  include "ibeta_small_data.ipp"

   do_test_beta<T>(ibeta_small_data, name, "Incomplete Beta Function: Small Values");
#endif

#if !defined(TEST_DATA) || (TEST_DATA == 2)
#  include "ibeta_data.ipp"

   do_test_beta<T>(ibeta_data, name, "Incomplete Beta Function: Medium Values");

#endif
#if !defined(TEST_DATA) || (TEST_DATA == 3)
#  include "ibeta_large_data.ipp"

   do_test_beta<T>(ibeta_large_data, name, "Incomplete Beta Function: Large and Diverse Values");
#endif

#if !defined(TEST_DATA) || (TEST_DATA == 4)
#  include "ibeta_int_data.ipp"

   do_test_beta<T>(ibeta_int_data, name, "Incomplete Beta Function: Small Integer Values");
#endif

#if !defined(TEST_DATA) || (TEST_DATA == 5)
   //
   // We restrict these tests to types of limited precision, otherwise we exhaust our iteration limit
   // and throw exceptions.  This includes types (ie double) which may be promoted internally to
   // a 128-bit long double for evaluation.
   //
   if (std::numeric_limits<T>::is_specialized && (std::numeric_limits<T>::digits <= 64) && ((std::numeric_limits<long double>::digits <= 64) || (sizeof(T) == sizeof(float))))
   {
#  include "ibeta_large_asym_data.ipp"

      do_test_beta<T>(ibeta_large_asym_data, name, "Incomplete Beta Function: Very Large a,b Values");

#  include "ibeta_asym.ipp"

      do_test_beta<T>(ibeta_asym, name, "Incomplete Beta Function: Asymptotically Large a,b Values");
   }
#endif
}

template <class T>
void test_spots(T, const char* name)
{
   //
   // basic sanity checks, tolerance is 30 epsilon expressed as a percentage:
   // Spot values are from http://functions.wolfram.com/webMathematica/FunctionEvaluation.jsp?name=BetaRegularized
   // using precision of 50 decimal digits.
   std::cout << "Testing spot values with type " << name << std::endl;
   T tolerance = boost::math::tools::epsilon<T>() * 3000;
   if (boost::math::tools::digits<T>() > 100)
      tolerance *= 2;
   BOOST_CHECK_CLOSE(
      ::boost::math::ibeta(
         static_cast<T>(159) / 10000, //(0.015964560210704803L),
         static_cast<T>(1184) / 1000000000L,//(1.1846856068586931e-005L),
         static_cast<T>(6917) / 10000),//(0.69176378846168518L)),
      static_cast<T>(0.000075393541456247525676062058821484095548666733251733L), tolerance);
   BOOST_CHECK_CLOSE(
      ::boost::math::ibeta(
         static_cast<T>(4243) / 100,//(42.434902191162109L),
         static_cast<T>(3001) / 10000, //(0.30012050271034241L),
         static_cast<T>(9157) / 10000), //(0.91574394702911377L)),
      static_cast<T>(0.0028387319012616013434124297160711532419664289474798L), tolerance);
   BOOST_CHECK_CLOSE(
      ::boost::math::ibeta(
         static_cast<T>(9713) / 1000, //(9.7131776809692383L),
         static_cast<T>(9940) / 100, //(99.406852722167969L),
         static_cast<T>(8391) / 100000), //(0.083912998437881470L)),
      static_cast<T>(0.46116895440368248909937863372410093344466819447476L), tolerance * 2);
   BOOST_CHECK_CLOSE(
      ::boost::math::ibeta(
         static_cast<T>(72.5),
         static_cast<T>(1.125),
         static_cast<T>(0.75)),
      static_cast<T>(1.3423066982487051710597194786268004978931316494920e-9L), tolerance*3); // extra tolerance needed on linux X86EM64
   BOOST_CHECK_CLOSE(
      ::boost::math::ibeta(
         static_cast<T>(4985)/1000, //(4.9854421615600586L),
         static_cast<T>(1066)/1000, //(1.0665277242660522L),
         static_cast<T>(7599)/10000), //(0.75997146964073181L)),
      static_cast<T>(0.27533431334486812211032939156910472371928659321347L), tolerance);
   BOOST_CHECK_CLOSE(
      ::boost::math::ibeta(
         static_cast<T>(6813)/1000, //(6.8127136230468750L),
         static_cast<T>(1056)/1000, //(1.0562920570373535L),
         static_cast<T>(1741)/10000), //(0.17416560649871826L)),
      static_cast<T>(7.6736128722762245852815040810349072461658078840945e-6L), tolerance);
   BOOST_CHECK_CLOSE(
      ::boost::math::ibeta(
         static_cast<T>(4898)/10000, //(0.48983201384544373L),
         static_cast<T>(2251)/10000, //(0.22512593865394592L),
         static_cast<T>(2003)/10000), //(0.20032680034637451L)),
      static_cast<T>(0.17089223868046209692215231702890838878342349377008L), tolerance);
   BOOST_CHECK_CLOSE(
      ::boost::math::ibeta(
         static_cast<T>(4049)/1000, //(4.0498137474060059L),
         static_cast<T>(1540)/10000, //(0.15403440594673157L),
         static_cast<T>(6537)/10000), //(0.65370121598243713L)),
      static_cast<T>(0.017273988301528087878279199511703371301647583919670L), tolerance);
   BOOST_CHECK_CLOSE(
      ::boost::math::ibeta(
         static_cast<T>(7269)/1000, //(7.2695474624633789L),
         static_cast<T>(1190)/10000, //(0.11902070045471191L),
         static_cast<T>(8003)/10000), //(0.80036874115467072L)),
      static_cast<T>(0.013334694467796052900138431733772122625376753696347L), tolerance);
   BOOST_CHECK_CLOSE(
      ::boost::math::ibeta(
         static_cast<T>(2726)/1000, //(2.7266697883605957L),
         static_cast<T>(1151)/100000, //(0.011510574258863926L),
         static_cast<T>(8665)/100000), //(0.086654007434844971L)),
      static_cast<T>(5.8218877068298586420691288375690562915515260230173e-6L), tolerance);
   BOOST_CHECK_CLOSE(
      ::boost::math::ibeta(
         static_cast<T>(3431)/10000, //(0.34317314624786377L),
         static_cast<T>(4634)/100000, //0.046342257410287857L),
         static_cast<T>(7582)/10000), //(0.75823287665843964L)),
      static_cast<T>(0.15132819929418661038699397753916091907278005695387L), tolerance);

   BOOST_CHECK_CLOSE(
      ::boost::math::ibeta(
         static_cast<T>(0.34317314624786377L),
         static_cast<T>(0.046342257410287857L),
         static_cast<T>(0)),
      static_cast<T>(0), tolerance);
   BOOST_CHECK_CLOSE(
      ::boost::math::ibetac(
         static_cast<T>(0.34317314624786377L),
         static_cast<T>(0.046342257410287857L),
         static_cast<T>(0)),
      static_cast<T>(1), tolerance);
   BOOST_CHECK_CLOSE(
      ::boost::math::ibeta(
         static_cast<T>(0.34317314624786377L),
         static_cast<T>(0.046342257410287857L),
         static_cast<T>(1)),
      static_cast<T>(1), tolerance);
   BOOST_CHECK_CLOSE(
      ::boost::math::ibetac(
         static_cast<T>(0.34317314624786377L),
         static_cast<T>(0.046342257410287857L),
         static_cast<T>(1)),
      static_cast<T>(0), tolerance);
   BOOST_CHECK_CLOSE(
      ::boost::math::ibeta(
         static_cast<T>(1),
         static_cast<T>(4634)/100000, //(0.046342257410287857L),
         static_cast<T>(32)/100),
      static_cast<T>(0.017712849440718489999419956301675684844663359595318L), tolerance);
   BOOST_CHECK_CLOSE(
      ::boost::math::ibeta(
         static_cast<T>(4634)/100000, //(0.046342257410287857L),
         static_cast<T>(1),
         static_cast<T>(32)/100),
      static_cast<T>(0.94856839398626914764591440181367780660208493234722L), tolerance);

   // try with some integer arguments:
   BOOST_CHECK_CLOSE(
      ::boost::math::ibeta(
         static_cast<T>(3),
         static_cast<T>(8),
         static_cast<T>(0.25)),
      static_cast<T>(0.474407196044921875000000000000000000000000000000000000000000L), tolerance);
   BOOST_CHECK_CLOSE(
      ::boost::math::ibeta(
         static_cast<T>(6),
         static_cast<T>(8),
         static_cast<T>(0.25)),
      static_cast<T>(0.0802125930786132812500000000000000000000000000000000000000000L), tolerance);
   BOOST_CHECK_CLOSE(
      ::boost::math::ibeta(
         static_cast<T>(12),
         static_cast<T>(1),
         static_cast<T>(0.25)),
      static_cast<T>(5.96046447753906250000000000000000000000000000000000000000000e-8L), tolerance);
   BOOST_CHECK_CLOSE(
      ::boost::math::ibeta(
         static_cast<T>(1),
         static_cast<T>(8),
         static_cast<T>(0.25)),
      static_cast<T>(0.899887084960937500000000000000000000000000000000000000000000L), tolerance);

   // very naive check on derivative:
   using namespace std;  // For ADL of std functions
   tolerance = boost::math::tools::epsilon<T>() * 10000; // 100 eps
   BOOST_CHECK_CLOSE(
      ::boost::math::ibeta_derivative(
         static_cast<T>(2),
         static_cast<T>(3),
         static_cast<T>(0.5)),
         pow(static_cast<T>(0.5), static_cast<T>(2)) * pow(static_cast<T>(0.5), static_cast<T>(1)) / boost::math::beta(static_cast<T>(2), static_cast<T>(3)), tolerance);

   //
   // Special cases and error handling:
   //
   BOOST_CHECK_EQUAL(::boost::math::ibeta(static_cast<T>(0), static_cast<T>(2), static_cast<T>(0.5)), static_cast<T>(1));
   BOOST_CHECK_EQUAL(::boost::math::ibeta(static_cast<T>(3), static_cast<T>(0), static_cast<T>(0.5)), static_cast<T>(0));
   BOOST_CHECK_EQUAL(::boost::math::ibetac(static_cast<T>(0), static_cast<T>(2), static_cast<T>(0.5)), static_cast<T>(0));
   BOOST_CHECK_EQUAL(::boost::math::ibetac(static_cast<T>(4), static_cast<T>(0), static_cast<T>(0.5)), static_cast<T>(1));

   BOOST_MATH_CHECK_THROW(::boost::math::beta(static_cast<T>(0), static_cast<T>(2), static_cast<T>(0.5)), std::domain_error);
   BOOST_MATH_CHECK_THROW(::boost::math::beta(static_cast<T>(3), static_cast<T>(0), static_cast<T>(0.5)), std::domain_error);
   BOOST_MATH_CHECK_THROW(::boost::math::betac(static_cast<T>(0), static_cast<T>(2), static_cast<T>(0.5)), std::domain_error);
   BOOST_MATH_CHECK_THROW(::boost::math::betac(static_cast<T>(4), static_cast<T>(0), static_cast<T>(0.5)), std::domain_error);

   BOOST_MATH_CHECK_THROW(::boost::math::ibetac(static_cast<T>(0), static_cast<T>(0), static_cast<T>(0.5)), std::domain_error);
   BOOST_MATH_CHECK_THROW(::boost::math::ibetac(static_cast<T>(-1), static_cast<T>(2), static_cast<T>(0.5)), std::domain_error);
   BOOST_MATH_CHECK_THROW(::boost::math::ibetac(static_cast<T>(2), static_cast<T>(-2), static_cast<T>(0.5)), std::domain_error);
   BOOST_MATH_CHECK_THROW(::boost::math::ibetac(static_cast<T>(2), static_cast<T>(2), static_cast<T>(-0.5)), std::domain_error);
   BOOST_MATH_CHECK_THROW(::boost::math::ibetac(static_cast<T>(2), static_cast<T>(2), static_cast<T>(1.5)), std::domain_error);

   if (std::numeric_limits<T>::has_quiet_NaN)
   {
      T n = std::numeric_limits<T>::quiet_NaN();
      BOOST_MATH_CHECK_THROW(::boost::math::ibeta(n, static_cast<T>(2.125), static_cast<T>(0.125)), std::domain_error);
      BOOST_MATH_CHECK_THROW(::boost::math::ibeta(static_cast<T>(2.125), n, static_cast<T>(0.125)), std::domain_error);
      BOOST_MATH_CHECK_THROW(::boost::math::ibeta(static_cast<T>(2.125), static_cast<T>(1.125), n), std::domain_error);
   }
   if (std::numeric_limits<T>::has_infinity)
   {
      T n = std::numeric_limits<T>::infinity();
      BOOST_MATH_CHECK_THROW(::boost::math::ibeta(n, static_cast<T>(2.125), static_cast<T>(0.125)), std::domain_error);
      BOOST_MATH_CHECK_THROW(::boost::math::ibeta(static_cast<T>(2.125), n, static_cast<T>(0.125)), std::domain_error);
      BOOST_MATH_CHECK_THROW(::boost::math::ibeta(static_cast<T>(2.125), static_cast<T>(1.125), n), std::domain_error);
      BOOST_MATH_CHECK_THROW(::boost::math::ibeta(-n, static_cast<T>(2.125), static_cast<T>(0.125)), std::domain_error);
      BOOST_MATH_CHECK_THROW(::boost::math::ibeta(static_cast<T>(2.125), -n, static_cast<T>(0.125)), std::domain_error);
      BOOST_MATH_CHECK_THROW(::boost::math::ibeta(static_cast<T>(2.125), static_cast<T>(1.125), -n), std::domain_error);
   }

   //
   // a = b = 0.5 is a special case:
   //
   BOOST_CHECK_CLOSE(
      ::boost::math::ibeta(
         static_cast<T>(0.5f),
         static_cast<T>(0.5f),
         static_cast<T>(0.25)),
      static_cast<T>(1) / 3, tolerance);
   BOOST_CHECK_CLOSE(
      ::boost::math::ibetac(
         static_cast<T>(0.5f),
         static_cast<T>(0.5f),
         static_cast<T>(0.25)),
      static_cast<T>(2) / 3, tolerance);
   BOOST_CHECK_CLOSE(
      ::boost::math::ibeta(
         static_cast<T>(0.5f),
         static_cast<T>(0.5f),
         static_cast<T>(0.125)),
      static_cast<T>(0.230053456162615885213780567705142893009911395270714102055874L), tolerance);
   BOOST_CHECK_CLOSE(
      ::boost::math::ibetac(
         static_cast<T>(0.5f),
         static_cast<T>(0.5f),
         static_cast<T>(0.125)),
      static_cast<T>(0.769946543837384114786219432294857106990088604729285897944125L), tolerance);
   BOOST_CHECK_CLOSE(
      ::boost::math::ibeta(
         static_cast<T>(0.5f),
         static_cast<T>(0.5f),
         static_cast<T>(0.825L)),
      static_cast<T>(0.725231121519469565327291851560156562956885802608457839260161L), tolerance);
   BOOST_CHECK_CLOSE(
      ::boost::math::ibetac(
         static_cast<T>(0.5f),
         static_cast<T>(0.5f),
         static_cast<T>(0.825L)),
      static_cast<T>(0.274768878480530434672708148439843437043114197391542160739838L), tolerance);
   //
   // Second argument is 1 is a special case, see http://functions.wolfram.com/GammaBetaErf/BetaRegularized/03/01/01/
   //
   BOOST_CHECK_CLOSE(
      ::boost::math::ibeta(
         static_cast<T>(0.5f),
         static_cast<T>(1),
         static_cast<T>(0.825L)),
      static_cast<T>(0.908295106229247499626759842915458109758420750043003849691665L), tolerance);
   BOOST_CHECK_CLOSE(
      ::boost::math::ibetac(
         static_cast<T>(0.5f),
         static_cast<T>(1),
         static_cast<T>(0.825L)),
      static_cast<T>(0.091704893770752500373240157084541890241579249956996150308334L), tolerance);
   BOOST_CHECK_CLOSE(
      ::boost::math::ibeta(
         static_cast<T>(30),
         static_cast<T>(1),
         static_cast<T>(0.825L)),
      static_cast<T>(0.003116150729395132012981654047222541793435357905008020740211L), tolerance);
   BOOST_CHECK_CLOSE(
      ::boost::math::ibetac(
         static_cast<T>(30),
         static_cast<T>(1),
         static_cast<T>(0.825L)),
      static_cast<T>(0.996883849270604867987018345952777458206564642094991979259788L), tolerance);

   //
   // https://github.com/boostorg/math/issues/1523
   // Integer a and b < 40 use a finite sum of binomial terms, the first of which underflowed (or was
   // denormal and had lost most of its digits) when the result is still a normal number.
   // Reference values calculated with Arb.
   //
   if((std::numeric_limits<T>::digits == 53) && (std::numeric_limits<T>::max_exponent == 1024))
   {
      BOOST_CHECK_CLOSE(
         ::boost::math::ibeta(static_cast<T>(355), static_cast<T>(30), static_cast<T>(0.125)),
         static_cast<T>(1.796632735766621150661223125033790309249801096395e-279L), tolerance * 2);
      BOOST_CHECK_CLOSE(
         ::boost::math::ibeta(static_cast<T>(360), static_cast<T>(30), static_cast<T>(0.125)),
         static_cast<T>(8.092463621017578599073247171071767737149917413962e-284L), tolerance * 2);
      BOOST_CHECK_CLOSE(
         ::boost::math::ibeta(static_cast<T>(365), static_cast<T>(30), static_cast<T>(0.125)),
         static_cast<T>(3.626281949877933614152039221277820028263770136555e-288L), tolerance * 2);
      BOOST_CHECK_CLOSE(
         ::boost::math::ibeta(static_cast<T>(350), static_cast<T>(20), static_cast<T>(0.125)),
         static_cast<T>(2.012450499868551870681489937548499305656442752329e-286L), tolerance * 2);
   }

   // Small x and large b, where the rounding error of 1 - x matters. Reference values from mpmath:
   const T large_b = ldexp(static_cast<T>(1), 40);
   const T small_x = ldexp(static_cast<T>(1) + ldexp(static_cast<T>(1), -23), -40);
   BOOST_CHECK_CLOSE(::boost::math::beta(static_cast<T>(2), large_b, small_x), static_cast<T>(2.185751658411009285664132465157802334893e-25L), tolerance);

   //
   // Bug cases from Rocco Romeo:
   //
   BOOST_CHECK_CLOSE(
      ::boost::math::beta(
      static_cast<T>(2),
      static_cast<T>(24),
      ldexp(static_cast<T>(1), -52)),
      static_cast<T>(2.46519032881565349871772482100516780410072110983579277754743e-32L), tolerance);
   BOOST_CHECK_CLOSE(
      ::boost::math::ibeta(
      static_cast<T>(2),
      static_cast<T>(24),
      ldexp(static_cast<T>(1), -52)),
      static_cast<T>(1.47911419728939209923063489260310068246043266590147566652846e-29L), tolerance);
   BOOST_CHECK_CLOSE(
      ::boost::math::beta(
      static_cast<T>(3),
      static_cast<T>(2),
      ldexp(static_cast<T>(1), -270)),
      static_cast<T>(4.88182556606650701438035298707052523938789614661168065734809e-245L), tolerance);
   BOOST_CHECK_CLOSE(
      ::boost::math::beta(
      static_cast<T>(2),
      static_cast<T>(31),
      ldexp(static_cast<T>(1), -373)),
      static_cast<T>(1.35080680244581673116149460571129957689952846520037541640260e-225L), tolerance);
   BOOST_CHECK_CLOSE(
      ::boost::math::ibeta(
      static_cast<T>(3),
      static_cast<T>(2),
      ldexp(static_cast<T>(1), -270)),
      static_cast<T>(5.85819067927980841725642358448463028726547537593401678881771e-244L), tolerance);
   BOOST_CHECK_CLOSE(
      ::boost::math::ibeta(
      static_cast<T>(2),
      static_cast<T>(31),
      ldexp(static_cast<T>(1), -373)),
      static_cast<T>(1.34000034802625019731220264886560918028433223747877241307138e-222L), tolerance);
   //
   // Bug cases from Rocco Romeo:
   //
   BOOST_CHECK_CLOSE(
      ::boost::math::beta(
         static_cast<T>(2),
         static_cast<T>(4),
         ldexp(static_cast<T>(1 + static_cast<T>(1.0) / 1024), -351)),
      static_cast<T>(2.381008060978474962211278613067275529112106932635520021e-212L), tolerance);
      BOOST_CHECK_CLOSE(
         ::boost::math::beta(
            static_cast<T>(2),
            static_cast<T>(4),
            ldexp(static_cast<T>(1 + static_cast<T>(1.0) / 2048), -351)),
         static_cast<T>(2.378685692854274898232669682422430136513931911501225435e-212L), tolerance);
      BOOST_CHECK_CLOSE(
         ::boost::math::ibeta(
            static_cast<T>(3),
            static_cast<T>(5),
            ldexp(static_cast<T>(1 + static_cast<T>(15) / 16), -268)),
            static_cast<T>(2.386034198603463687323052353589201848077110231388968865e-240L), tolerance);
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
         static_cast<T>(5.24647512910420109893867082626308082567071751558842352760e-167L), tolerance * 20);


      T tiny = boost::math::tools::min_value<T>() / 2;
      T small = boost::math::tools::epsilon<T>();
      if (tiny != 0)
      {
         BOOST_CHECK_EQUAL(boost::math::ibeta(tiny, small, small), 1);
      }
      BOOST_CHECK_EQUAL(boost::math::ibeta(static_cast<T>(2), static_cast<T>(1), static_cast<T>(0)), 0);
      BOOST_CHECK_EQUAL(boost::math::ibeta(static_cast<T>(1), static_cast<T>(2), static_cast<T>(0)), 0);

      // Bug testing for large a,b and x close to a / (a+b). See PR 1363.
      // The values for a,b are just too large for floats to handle. The tests here only
      // check if ibeta is monotonically increasing for a,b fixed and x increasing. Both
      // Mathematica and mpmath (in Python) are not able to evaluate ibeta for such large
      // values of a,b so spot testing wasn't possible. The accuracy of the fix for 
      // these large values is very sensitive to the computer architecture. 
      // Macos with arm64 does the worst but linux and windows pass a larger range of tests. 
      if (!std::is_same<T, float>::value)
      {
         // Larger values of a,b become more numerically unstable. Larger/smaller values
         // of delta also become unstable.
         T a_values[1] = {10000000272564224};
         T b_values[1] = {9965820922822656};
         T delta[7] = {0, 1e-15, 1e-14, 1e-13, 1e-12, 1e-11, 1e-10};
         T a, b, x;
         for (unsigned int i=0; i<1; i++){
            a = a_values[i];
            b = b_values[i];
            x = a / (a+b); // roughly the median of ibeta

            for (unsigned int j=0; j < 6; j++)
            {
               BOOST_CHECK_MESSAGE(boost::math::ibeta(a, b, x + delta[j+1]) > boost::math::ibeta(a, b, x + delta[j]), 
                  "ibeta not monotonically increasing above a/(a+b) for ibeta(" << a << ", " << b << ", " << x << ") and delta=" << delta[j] << ": [" << boost::math::ibeta(a, b, x + delta[j+1]) << " >= " << boost::math::ibeta(a, b, x + delta[j]) << "]");
               BOOST_CHECK_MESSAGE(boost::math::ibeta(a, b, x - delta[j]) > boost::math::ibeta(a, b, x - delta[j+1]), 
                  "ibeta not monotonically increasing below a/(a+b) for ibeta(" << a << ", " << b << ", " << x << ") and delta=" << delta[j] << ": [" << boost::math::ibeta(a, b, x - delta[j]) << " >= " << boost::math::ibeta(a, b, x - delta[j+1]) << "]");  
            }
            // Without a Lanczos approximation, the power terms here once came out 12x too small. The density is ~1e8,
            // so the rounding of x and the continued fraction leave ~1e-8 of error. Arb, with x = a / (a + b) + 1e-11 in double:
            BOOST_CHECK_CLOSE_FRACTION(boost::math::ibeta(a, b, T(x + delta[5])), static_cast<T>(0.50112741311964152717889063178639807L), T(1e-7));
         }
      }
      //
      // Integer a and b, one of them large, x beyond a/(a+b).  The finite binomial
      // sum used here started from pow(x, n) with x = 1 - y close to 1, which
      // multiplied the rounding error in x by n.  The low bit in x makes 1 - x
      // inexact for double and long double (for float it is simply lost, which
      // changes the result by far less than the tolerance).
      // Reference values are from the finite sum in exact decimal arithmetic.
      //
      T x_int = ldexp(static_cast<T>(1), -28) + ldexp(static_cast<T>(1), -68);
      BOOST_CHECK_CLOSE(
         ::boost::math::ibeta(static_cast<T>(2), static_cast<T>(1.0e9L), x_int),
         static_cast<T>(0.886091673490414896866866835148507163568245289L), tolerance);
      BOOST_CHECK_CLOSE(
         ::boost::math::ibetac(static_cast<T>(2), static_cast<T>(1.0e9L), x_int),
         static_cast<T>(0.113908326509585103133133164851492836431754711L), tolerance);
      BOOST_CHECK_CLOSE(
         ::boost::math::ibeta(static_cast<T>(3), static_cast<T>(1.0e9L), x_int),
         static_cast<T>(0.718821994107927404618541727411257158457373858L), tolerance);
      BOOST_CHECK_CLOSE(
         ::boost::math::ibetac(static_cast<T>(3), static_cast<T>(1.0e9L), x_int),
         static_cast<T>(0.281178005892072595381458272588742841542626142L), tolerance);
      //
      // Large a and b near the mode. The bases of the exponents in the power terms
      // (x^a)(y^b)/B(a, b) were formed from x b - y a, with y = 1 - x rounded, which
      // lost about eps max(a, b) min(x, y): these were off by 300 and 140 epsilon,
      // and by up to 1e-11 where the compiler contracts x b - y a into an fma.
      // The generic (non-Lanczos) code used by real_concept is far less accurate here.
      //
      T tolerance_large = tolerance * (std::is_floating_point<T>::value ? 1 : 100000000);
      BOOST_CHECK_CLOSE(
         ::boost::math::ibeta(static_cast<T>(1.0e5L), static_cast<T>(2.5e7L), static_cast<T>(4158) / 1048576),
         static_cast<T>(0.06845490339638190702573107740432918859230714009L), tolerance_large);
      BOOST_CHECK_CLOSE(
         ::boost::math::ibeta(static_cast<T>(3.0e4L), static_cast<T>(1.0e7L), static_cast<T>(3119) / 1048576),
         static_cast<T>(0.1690982393949004438961071516113973441276481773L), tolerance_large);
   //
   // Near the mean with b < 40, where sidestepping to the series lost up to 250 eps.
   // Reference value from a 100-digit evaluation, doubles only:
   //
   BOOST_IF_CONSTEXPR (std::is_same<T, double>::value)
   {
      typedef boost::math::policies::policy<boost::math::policies::promote_double<false> > no_promote;
      BOOST_CHECK_CLOSE_FRACTION(::boost::math::ibeta(T(124.93519797258834), T(35.625649490623374), T(0.74635077170289033), no_promote()), static_cast<T>(0.1654537324451929478298745553715453707115L), boost::math::tools::epsilon<T>() * 8);
   }
   //
   // The series for the complement started from -1 and rounded each term onto the coarse grid of that running
   // sum, which lost 5-10 eps for a, b < 1; and for a <= 15 near the mean the sidestep to a series (b < 40), and the
   // forward evaluation of the continued fraction (b >= 40), lost as much.  The prefix error of that series is
   // multiplied by S / (1 - S) in 1 - S, 5-15 eps for S > 1/2.  Reference values from Arb, doubles only:
   //
   BOOST_IF_CONSTEXPR (std::is_same<T, double>::value)
   {
      typedef boost::math::policies::policy<boost::math::policies::promote_double<false> > no_promote;
      // Measured: at most 2.8 eps with contraction (-ffp-contract=on or fast), 3.03 eps without (x86 CI):
      T tolerance = boost::math::tools::epsilon<T>() * 4;
      BOOST_CHECK_CLOSE_FRACTION(::boost::math::ibeta(T(0.06487), T(0.1276), T(0.3528), no_promote()), static_cast<T>(0.641466056762343904103825L), tolerance);
      BOOST_CHECK_CLOSE_FRACTION(::boost::math::ibeta(T(0.3301), T(0.16), T(0.3677), no_promote()), static_cast<T>(0.27439745512337435015174L), tolerance);
      BOOST_CHECK_CLOSE_FRACTION(::boost::math::ibetac(T(2.207), T(13.56), T(0.1469), no_promote()), static_cast<T>(0.400192942359675404658327L), tolerance);
      BOOST_CHECK_CLOSE_FRACTION(::boost::math::ibeta(T(1.974), T(32.96), T(0.05104), no_promote()), static_cast<T>(0.530751012427838743979204L), tolerance);
      BOOST_CHECK_CLOSE_FRACTION(::boost::math::ibetac(T(1.974), T(32.96), T(0.05104), no_promote()), static_cast<T>(0.469248987572161256020796L), tolerance);
      BOOST_CHECK_CLOSE_FRACTION(::boost::math::ibetac(T(1.728), T(10.6), T(0.1423), no_promote()), static_cast<T>(0.412692486775009981483788L), tolerance);
      BOOST_CHECK_CLOSE_FRACTION(::boost::math::ibetac(T(1.221), T(296.3), T(0.004113), no_promote()), static_cast<T>(0.379883178660505860442496L), tolerance);
      BOOST_CHECK_CLOSE_FRACTION(::boost::math::ibeta(T(1.221), T(296.3), T(0.004113), no_promote()), static_cast<T>(0.620116821339494139557504L), tolerance);
      BOOST_CHECK_CLOSE_FRACTION(::boost::math::ibetac(T(1.081), T(225.2), T(0.004949), no_promote()), static_cast<T>(0.360005149325214614768655L), tolerance);
      BOOST_CHECK_CLOSE_FRACTION(::boost::math::ibetac(T(1.241), T(116.3), T(0.0108), no_promote()), static_cast<T>(0.373352830867477269482944L), tolerance);
      BOOST_CHECK_CLOSE_FRACTION(::boost::math::ibetac(T(1.435), T(377.2), T(0.003875), no_promote()), static_cast<T>(0.379795123779314547118388L), tolerance);
      BOOST_CHECK_CLOSE_FRACTION(::boost::math::ibetac(T(1.249), T(248.3), T(0.005199), no_promote()), static_cast<T>(0.366349117098876110163662L), tolerance);
      BOOST_CHECK_CLOSE_FRACTION(::boost::math::ibetac(T(0.02942), T(0.2289), T(0.0253), no_promote()), static_cast<T>(0.196810945256536317102582L), tolerance);
      BOOST_CHECK_CLOSE_FRACTION(::boost::math::ibetac(T(0.08087), T(0.06533), T(0.6775), no_promote()), static_cast<T>(0.529113561442567211501508L), tolerance);
      BOOST_CHECK_CLOSE_FRACTION(::boost::math::ibeta(T(0.7857), T(0.0817), T(0.7627), no_promote()), static_cast<T>(0.13545630774913902473231L), tolerance);
      BOOST_CHECK_CLOSE_FRACTION(::boost::math::ibeta(T(0.9848), T(0.1066), T(0.6446), no_promote()), static_cast<T>(0.106135652852894343731671L), tolerance);
      BOOST_CHECK_CLOSE_FRACTION(::boost::math::ibetac(T(0.06833), T(0.7126), T(0.2048), no_promote()), static_cast<T>(0.133607615095624763603441L), tolerance);
      BOOST_CHECK_CLOSE_FRACTION(::boost::math::ibetac(T(0.05328), T(0.5656), T(0.08573), no_promote()), static_cast<T>(0.168174045733948386362056L), tolerance);
   }
}

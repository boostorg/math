// test_nc_beta.cpp

// Copyright John Maddock 2008.

// Use, modification and distribution are subject to the
// Boost Software License, Version 1.0.
// (See accompanying file LICENSE_1_0.txt
// or copy at http://www.boost.org/LICENSE_1_0.txt)

#ifndef BOOST_MATH_ENABLE_SYCL
#include <pch.hpp>
#else
#include "sycl/sycl.hpp"
#endif

#ifdef _MSC_VER
#pragma warning (disable:4127 4512)
#endif

#if !defined(TEST_FLOAT) && !defined(TEST_DOUBLE) && !defined(TEST_LDOUBLE) && !defined(TEST_REAL_CONCEPT)
#  define TEST_FLOAT
#  define TEST_DOUBLE
#  define TEST_LDOUBLE
#  define TEST_REAL_CONCEPT
#endif

#include "../include_private/boost/math/tools/test.hpp"

#ifndef BOOST_MATH_NO_REAL_CONCEPT_TESTS
#include <boost/math/concepts/real_concept.hpp> // for real_concept
#endif

#include <boost/math/distributions/non_central_f.hpp> // for chi_squared_distribution
#define BOOST_TEST_MAIN
#include <boost/test/unit_test.hpp> // for test_main
#include <boost/test/results_collector.hpp>
#include <boost/test/unit_test.hpp>
#include <boost/test/tools/floating_point_comparison.hpp> // for BOOST_CHECK_CLOSE
#include "test_out_of_range.hpp"

#include "functor.hpp"
#include "handle_test_result.hpp"

#include <iostream>
#include <iomanip>
using std::cout;
using std::endl;
#include <limits>
using std::numeric_limits;

#define BOOST_CHECK_CLOSE_EX(a, b, prec, i) \
   {\
      unsigned int failures = boost::unit_test::results_collector.results( boost::unit_test::framework::current_test_case().p_id ).p_assertions_failed;\
      BOOST_CHECK_CLOSE(a, b, prec); \
      if(failures != boost::unit_test::results_collector.results( boost::unit_test::framework::current_test_case().p_id ).p_assertions_failed)\
      {\
         std::cerr << "Failure was at row " << i << std::endl;\
         std::cerr << std::setprecision(35); \
         std::cerr << "{ " << data[i][0] << " , " << data[i][1] << " , " << data[i][2];\
         std::cerr << " , " << data[i][3] << " , " << data[i][4] << " } " << std::endl;\
      }\
   }

#define BOOST_CHECK_EX(a, i) \
   {\
      unsigned int failures = boost::unit_test::results_collector.results( boost::unit_test::framework::current_test_case().p_id ).p_assertions_failed;\
      BOOST_CHECK(a); \
      if(failures != boost::unit_test::results_collector.results( boost::unit_test::framework::current_test_case().p_id ).p_assertions_failed)\
      {\
         std::cerr << "Failure was at row " << i << std::endl;\
         std::cerr << std::setprecision(35); \
         std::cerr << "{ " << data[i][0] << " , " << data[i][1] << " , " << data[i][2];\
         std::cerr << " , " << data[i][3] << " , " << data[i][4] << " } " << std::endl;\
      }\
   }

void expected_results()
{
   //
   // Printing out the compiler/stdlib/platform names,
   // we do this to make it easier to mark up expected error rates.
   //
   std::cout << "Tests run with " << BOOST_COMPILER << ", "
      << BOOST_STDLIB << ", " << BOOST_PLATFORM << std::endl;
}

template <class RealType>
RealType naive_pdf(RealType v1, RealType v2, RealType l, RealType f)
{
   BOOST_MATH_STD_USING
   RealType sum = 0;
   for(int i = 0; ; ++i)
   {
      RealType term = -l/2 + log(l/2) * i;
      term += boost::math::lgamma(v2/2 + v1/2+i) - (boost::math::lgamma(v2/2) + boost::math::lgamma(v1/2+i));
      term -= boost::math::lgamma(RealType(i+1));
      term += log(v1/v2) * (v1/2+i) + log(v2 / (v2 + v1 * f)) * ((v1 + v2) / 2 + i);
      term += log(f) * (v1/2 - 1 + i);
      term = exp(term);
      sum += term;
      if((term/sum < boost::math::tools::epsilon<RealType>()) || (term == 0))
         break;
   }
   return sum;
}

template <class RealType>
void test_spot(
     RealType a,     // df1
     RealType b,     // df2
     RealType ncp,   // non-centrality param
     RealType x,     // F statistic
     RealType P,     // CDF
     RealType Q,     // Complement of CDF
     RealType D,     // PDF
     RealType tol)   // Test tolerance
{
   boost::math::non_central_f_distribution<RealType> dist(a, b, ncp);
   BOOST_CHECK_CLOSE(
      cdf(dist, x), P, tol);
   BOOST_CHECK_CLOSE(
      pdf(dist, x), D, tol);
   if(boost::math::tools::digits<RealType>() > 50)
   {
      //
      // The "naive" pdf calculation fails at float precision.
      //
      BOOST_CHECK_CLOSE(
         pdf(dist, x), naive_pdf(a, b, ncp, x), tol);
   }

   if((P < 0.99) && (Q < 0.99))
   {
      //
      // We can only check this if P is not too close to 1,
      // so that we can guarantee Q is reasonably free of error:
      //
      BOOST_CHECK_CLOSE(
         cdf(complement(dist, x)), Q, tol);
      BOOST_CHECK_CLOSE(
         quantile(dist, P), x, tol * 10);
      BOOST_CHECK_CLOSE(
         quantile(complement(dist, Q)), x, tol * 10);
      BOOST_CHECK_CLOSE(
         dist.find_non_centrality(x, a, b, P), ncp, tol * 10);
      BOOST_CHECK_CLOSE(
         dist.find_non_centrality(boost::math::complement(x, a, b, Q)), ncp, tol * 10);
   }
   if(boost::math::tools::digits<RealType>() > 50)
   {
      //
      // Sanity check mode:
      //
      RealType m = mode(dist);
      RealType p = pdf(dist, m);
      BOOST_CHECK(pdf(dist, m * (1 + sqrt(tol) * 10)) <= p);
      BOOST_CHECK(pdf(dist, m * (1 - sqrt(tol)) * 10) <= p);
   }
}

template <class RealType> // Any floating-point type RealType.
void test_spots(RealType, const char* name = nullptr)
{
   RealType tolerance = boost::math::tools::epsilon<RealType>() * 10000;
   std::cout << "Testing spot values with type " << name << " (Tolerance = " << (tolerance / 100) << "%)." << std::endl;
   //
   // Spot tests from Mathematica computed values:
   //
   test_spot(
      RealType(5),                   // alpha
      RealType(2),                   // beta
      RealType(1),                   // non-centrality param
      RealType(1.5),                   // F statistic
      RealType(0.49845842011686358665786775091245664L),           // CDF
      RealType(1 - 0.49845842011686358665786775091245664L),         // Complement of CDF
      RealType(0.20251311620629730205859816288225385L),           // PDF
      RealType(tolerance));

   test_spot(
     RealType(2),                   // alpha
     RealType(5),                   // beta
     RealType(1),                   // non-centrality param
     RealType(2),                   // F statistic
     RealType(0.64938711196845800322066756609406894L),           // CDF
     RealType(1 - 0.64938711196845800322066756609406894L),         // Complement of CDF
     RealType(0.15512617916132011524583796078456003L),           // PDF
     RealType(tolerance));
   test_spot(
     RealType(100),                 // alpha
     RealType(5),                   // beta
     RealType(15),                  // non-centrality param
     RealType(105),                 // F statistic
     RealType(0.99996207325249555786258005958906310L),            // CDF
     RealType(0.000037926747504442137419940410936905407L),          // Complement of CDF
     RealType(8.9562292619539161551049126260104435e-7L),         // PDF
     RealType(tolerance * 10));
   test_spot(
     RealType(100),                 // alpha
     RealType(5),                   // beta
     RealType(15),                  // non-centrality param
     RealType(1.5),                 // F statistic
     RealType(0.57592315596686179870591317303126895L),           // CDF
     RealType(1 - 0.57592315596686179870591317303126895L),         // Complement of CDF
     RealType(0.36743745541686900593212039288061162L),           // PDF
     RealType(tolerance * 5));
   test_spot(
     RealType(5),                   // alpha
     RealType(100),                 // beta
     RealType(102),                 // non-centrality param
     RealType(25),                  // F statistic
     RealType(0.74993383259829917593356265102363267L),           // CDF
     RealType(1 - 0.74993383259829917593356265102363267L),         // Complement of CDF
     RealType(0.054467600423154020554785779421659007L),           // PDF
     RealType(tolerance * 5));
   test_spot(
     RealType(85),                  // alpha
     RealType(100),                 // beta
     RealType(0.5),                 // non-centrality param
     RealType(1.25),                // F statistic
     RealType(0.85228624977948142884820398473385455L),           // CDF
     RealType(0.14771375022051857115179601526614545L),         // Complement of CDF
     RealType(0.88510283331631848299643323511414868L),           // PDF
     RealType(tolerance * 5));

   //
   // Spot tests use values computed by the R statistical
   // package and the pbeta and dbeta functions:
   //
   tolerance = (std::max)(
      boost::math::tools::epsilon<RealType>() * 100,
      (RealType)1e-6) * 100;

   test_spot(
      RealType(85),                  // alpha
      RealType(100),                 // beta
      RealType(245),                 // non-centrality param
      RealType(3.5),                 // F statistic
      RealType(0.2697244),           // CDF
      RealType(1 - 0.2697244),         // Complement of CDF
      RealType(0.54352369104452836465948073900030320L),           // PDF
      RealType(tolerance));

   BOOST_MATH_STD_USING

   //
   // 5 eps expressed as a percentage, otherwise the limit of the test data:
   //
   RealType tol2 = (std::max)(boost::math::tools::epsilon<RealType>() * 500, RealType(1e-25));
   RealType x = 2;

   boost::math::non_central_f_distribution<RealType> dist(20, 15, 30);
   // mean:
   BOOST_CHECK_CLOSE(
      mean(dist)
      , static_cast<RealType>(2.8846153846153846153846153846154L), tol2);
   // variance:
   BOOST_CHECK_CLOSE(
      variance(dist)
      , static_cast<RealType>(2.1422807961269499731038192576654L), tol2);
   // std deviation:
   BOOST_CHECK_CLOSE(
      standard_deviation(dist)
      , sqrt(variance(dist)), tol2);
   // hazard:
   BOOST_CHECK_CLOSE(
      hazard(dist, x)
      , pdf(dist, x) / cdf(complement(dist, x)), tol2);
   // cumulative hazard:
   BOOST_CHECK_CLOSE(
      chf(dist, x)
      , -log(cdf(complement(dist, x))), tol2);
   // coefficient_of_variation:
   BOOST_CHECK_CLOSE(
      coefficient_of_variation(dist)
      , standard_deviation(dist) / mean(dist), tol2);
   BOOST_CHECK_CLOSE(
      median(dist),
      quantile(
      dist,
      static_cast<RealType>(0.5)), static_cast<RealType>(tol2));
   // mode:
   BOOST_CHECK_CLOSE(
      mode(dist)
      , static_cast<RealType>(2.070019130232759428074835788815387743293972985542L), sqrt(tolerance));
   // skewness:
   BOOST_CHECK_CLOSE(
      skewness(dist)
      , static_cast<RealType>(2.1011821125804540669752380228510691320707051692719L), tol2);
   // kurtosis:
   BOOST_CHECK_CLOSE(
      kurtosis(dist)
      , 3 + kurtosis_excess(dist), tol2);
   // kurtosis excess:
   BOOST_CHECK_CLOSE(
      kurtosis_excess(dist)
      , static_cast<RealType>(10.225781681053154767604638331440974359675882226873L), tol2);
   // The pdf at 0 is finite and nonzero for df1 = 2:
   BOOST_CHECK_CLOSE(pdf(boost::math::non_central_f_distribution<RealType>(2, 5, 1), RealType(0)), exp(RealType(-0.5f)), tolerance);
   // Upper tail quantiles near 2 / q; y / (1 - y) on the non-central beta quantile lost the relative accuracy (values from mpmath):
   BOOST_CHECK_CLOSE(quantile(complement(boost::math::non_central_f_distribution<RealType>(1, 2, 1), ldexp(RealType(1), -40))), static_cast<RealType>(2199023255549.500000000000037895612573941L), tolerance);
   BOOST_CHECK_CLOSE(quantile(complement(boost::math::non_central_f_distribution<RealType>(1, 2, 1), ldexp(RealType(1), -56))), static_cast<RealType>(144115188075855869.5000000000000000005782L), tolerance);
   BOOST_CHECK_CLOSE(quantile(boost::math::non_central_f_distribution<RealType>(1, 2, 1), 1 - ldexp(RealType(1), -20)), static_cast<RealType>(2097149.5000000397365056415613080455L), tolerance);

   // Error handling checks:
   check_out_of_range<boost::math::non_central_f_distribution<RealType> >(1, 1, 1);
   BOOST_MATH_CHECK_THROW(pdf(boost::math::non_central_f_distribution<RealType>(0, 1, 1), 0), std::domain_error);
   BOOST_MATH_CHECK_THROW(pdf(boost::math::non_central_f_distribution<RealType>(-1, 1, 1), 0), std::domain_error);
   BOOST_MATH_CHECK_THROW(pdf(boost::math::non_central_f_distribution<RealType>(1, 0, 1), 0), std::domain_error);
   BOOST_MATH_CHECK_THROW(pdf(boost::math::non_central_f_distribution<RealType>(1, -1, 1), 0), std::domain_error);
   BOOST_MATH_CHECK_THROW(quantile(boost::math::non_central_f_distribution<RealType>(1, 1, 1), -1), std::domain_error);
   BOOST_MATH_CHECK_THROW(quantile(boost::math::non_central_f_distribution<RealType>(1, 1, 1), 2), std::domain_error);
   //
   // Some special error handling tests, if the non-centrality param is too large
   // then we have no evaluation method and should get a domain_error:
   //
   using std::ldexp;
   using distro1 = boost::math::non_central_f_distribution<RealType>;
   using distro2 = boost::math::non_central_f_distribution<RealType, boost::math::policies::policy<boost::math::policies::domain_error<boost::math::policies::ignore_error>>>;
   using de = std::domain_error;
   BOOST_MATH_CHECK_THROW(distro1(2, 3, ldexp(RealType(1), 100)), de);
   if (std::numeric_limits<RealType>::has_quiet_NaN)
   {
      distro2 d2(2, 3, ldexp(RealType(1), 100));
      BOOST_CHECK(boost::math::isnan(pdf(d2, 0.5)));
      BOOST_CHECK(boost::math::isnan(cdf(d2, 0.5)));
   }
   //
   // See https://github.com/boostorg/math/issues/1198
   //
   if (std::numeric_limits<RealType>::max_exponent10 >= 100)
   {
      BOOST_CHECK_CLOSE(cdf(boost::math::non_central_f_distribution<RealType>(static_cast<RealType>(1e-100L), 3.f, 1.5f), static_cast<RealType>(1e100L)), static_cast<RealType>(0.6118152873453990639132215575213809716459L), tolerance);
   }
   
   // Check find_non_centrality_f edge case handling 
   // Case when nc=0
   RealType a = 5;
   RealType b = 2;
   RealType nc = 0;
   RealType x_vals[] = { 0.25, 1.25, 10, 100};
   boost::math::non_central_f_distribution<RealType> dist_no_centrality(a, b, nc);
   for (RealType x : x_vals)
   {
      RealType P = cdf(dist_no_centrality, x);
      RealType Q = cdf(complement(dist_no_centrality, x));
      // Regression test for #1463: CDF and CCDF must remain complementary for nc=0.
      BOOST_CHECK_CLOSE(P + Q, RealType(1), tolerance);
      BOOST_CHECK_LE(dist.find_non_centrality(x, a, b, P), tolerance);
   }
   // Case when P=1 or P=0 
   BOOST_MATH_CHECK_THROW(dist.find_non_centrality(x, a, b, 1), std::domain_error);
   BOOST_MATH_CHECK_THROW(dist.find_non_centrality(x, a, b, 0), std::domain_error);
   // Case when Q=1 or Q=0
   BOOST_MATH_CHECK_THROW(dist.find_non_centrality(boost::math::complement(x, a, b, 1)), std::domain_error);
   BOOST_MATH_CHECK_THROW(dist.find_non_centrality(boost::math::complement(x, a, b, 0)), std::domain_error);
   //
   // Test non centrality finder over a grid of values:
   //
   RealType values[] = { 1.25, 3.5, 6.75, 8.25 };
   for (RealType v1 : values)
   {
      for (RealType v2 : values)
      {
         for (RealType nc : values)
         {
            for (RealType x : values)
            {
               boost::math::non_central_f_distribution<RealType> ref(v1, v2, nc);
               RealType P = cdf(ref, x);
               RealType Q = cdf(complement(ref, x));

               RealType nc1 = ref.find_non_centrality(x, v1, v2, P);
               RealType nc2 = ref.find_non_centrality(boost::math::complement(x, v1, v2, Q));

               BOOST_CHECK_CLOSE(nc1, nc, 2 * tolerance);
               BOOST_CHECK_CLOSE(nc2, nc, tolerance);
            }
         }
      }
   }
   
   // Quick spot check for finding degrees of freedom.
   {
      RealType v1 = 10;
      RealType v2 = 5; 
      nc = 1;
      x = 6;
      boost::math::non_central_f_distribution<RealType> ref(v1, v2, nc);
      RealType P = cdf(ref, x); 
      BOOST_CHECK_CLOSE(ref.find_v2(x, v1, nc, P), v2, tolerance);
      BOOST_CHECK_CLOSE(ref.find_v2(boost::math::complement(x, v1, nc, 1-P)), v2, tolerance);
      BOOST_CHECK_CLOSE(ref.find_v1(x, v2, nc, P), v1, tolerance);
      BOOST_CHECK_CLOSE(ref.find_v1(boost::math::complement(x, v2, nc, 1-P)), v1, tolerance);
   }

   // gh-1669 reported failures for the degrees of freedom finders for small values of v1 and v2.
   {
      RealType v1 = RealType(0.1);
      RealType v2 = 2;
      nc = RealType(0.25);
      x = 15;
      boost::math::non_central_f_distribution<RealType> ref(v1, v2, nc);
      RealType P = cdf(ref, x);
      RealType Q = cdf(complement(ref, x));
      BOOST_CHECK_CLOSE(ref.find_v1(x, v2, nc, P), v1, tolerance);
      BOOST_CHECK_CLOSE(ref.find_v1(boost::math::complement(x, v2, nc, Q)), v1, tolerance);
   }
   {
      RealType v1 = 2;
      RealType v2 = 1;
      nc = RealType(0.25);
      x = 15;
      boost::math::non_central_f_distribution<RealType> ref(v1, v2, nc);
      RealType P = cdf(ref, x);
      RealType Q = cdf(complement(ref, x));
      BOOST_CHECK_CLOSE(ref.find_v2(x, v1, nc, P), v2, tolerance);
      BOOST_CHECK_CLOSE(ref.find_v2(boost::math::complement(x, v1, nc, Q)), v2, tolerance);
   }

   // https://github.com/boostorg/math/issues/1491: the cdf is monotonic in v2 here, but at huge v2
   // it used to come out negative, so find_v2 reported two roots.
   {
      RealType v1 = 2;
      RealType v2 = 2;
      nc = RealType(1.5);
      x = RealType(1.25);
      boost::math::non_central_f_distribution<RealType> ref(v1, v2, nc);
      RealType P = cdf(ref, x);
      BOOST_CHECK_CLOSE(ref.find_v2(x, v1, nc, P), v2, tolerance);
      BOOST_CHECK_CLOSE(ref.find_v2(boost::math::complement(x, v1, nc, 1 - P)), v2, tolerance);
      // As v2 -> infinity the distribution of v1 F tends to the non-central chi-squared.
      // (Not for real_concept, whose generic incomplete beta is not accurate at such enormous b.)
      boost::math::non_central_chi_squared_distribution<RealType> limit(v1, nc);
      for (RealType big : {RealType(1e20), RealType(1e100)})
      {
         if (std::is_same<RealType, boost::math::concepts::real_concept>::value)
            break;
         if (big >= boost::math::tools::max_value<RealType>())
            continue;
         boost::math::non_central_f_distribution<RealType> far(v1, big, nc);
         for (RealType xx : {RealType(0.5), RealType(2), RealType(20)})
         {
            BOOST_CHECK_CLOSE(cdf(far, xx), cdf(limit, xx * v1), tolerance);
            BOOST_CHECK_CLOSE(cdf(complement(far, xx)), cdf(complement(limit, xx * v1)), tolerance);
         }
      }
   }

   // As v1 -> infinity, F tends to v2 / chi-squared(v2): find_v1's check for a second root must use
   // that limit, not the v2 -> infinity one, or it reports two roots where there is one.
   {
      for (RealType xv : {RealType(1.2), RealType(0.8)})
      {
         RealType v1 = 50;
         RealType v2 = xv > 1 ? RealType(3) : RealType(10);
         nc = xv > 1 ? RealType(5) : RealType(3);
         boost::math::non_central_f_distribution<RealType> ref(v1, v2, nc);
         RealType P = cdf(ref, xv);
         BOOST_CHECK_CLOSE(ref.find_v1(xv, v2, nc, P), v1, tolerance);
      }
   }

   // https://github.com/boostorg/math/issues/1495: here the cdf tends to 0 both as v2 -> 0 and
   // v2 -> infinity, so every P has two roots. Probing v2 = 1/sqrt(max_value) instead of using
   // the limit missed the small root once P fell below the cdf there (v2 = 150 for double).
   {
      RealType v1 = 10000;
      nc = 1;
      x = RealType(0.1);
      for (RealType v2 : {RealType(1), RealType(10), RealType(50), RealType(150)})
      {
         RealType P = cdf(boost::math::non_central_f_distribution<RealType>(v1, v2, nc), x);
         if (P < boost::math::tools::min_value<RealType>())
            continue;
         BOOST_MATH_CHECK_THROW(dist.find_v2(x, v1, nc, P), boost::math::evaluation_error);
      }
   }

   // Check case where two degrees of freedom solve the inversion problem
   BOOST_MATH_CHECK_THROW(dist.find_v1(RealType(1.5), RealType(2.0), RealType(1.0), RealType(0.49845842011686358665786775091245664L)), boost::math::evaluation_error);
   BOOST_MATH_CHECK_THROW(dist.find_v1(RealType(3.51), RealType(5), RealType(0), RealType(0.85802971653663762108266155337333L)), boost::math::evaluation_error);

   // Check find_v1/v2 edge cases
   // Case when P=1 or P=0
   nc = 2;
   BOOST_MATH_CHECK_THROW(dist.find_v1(x, b, nc, 1), std::domain_error);
   BOOST_MATH_CHECK_THROW(dist.find_v1(x, b, nc, 0), std::domain_error);
   // Case when Q=1 or Q=0
   BOOST_MATH_CHECK_THROW(dist.find_v1(boost::math::complement(x, b, nc, 1)), std::domain_error);
   BOOST_MATH_CHECK_THROW(dist.find_v1(boost::math::complement(x, b, nc, 0)), std::domain_error);
   // Check very small values of x an evaluation error is thrown
   x = boost::math::tools::epsilon<RealType>() / 10;
   BOOST_MATH_CHECK_THROW(dist.find_v1(boost::math::complement(x, b, nc, 0.5)), boost::math::evaluation_error);
   BOOST_MATH_CHECK_THROW(dist.find_v1(x, b, nc, 0.5), boost::math::evaluation_error);

   BOOST_MATH_CHECK_THROW(dist.find_v2(x, b, nc, 1), std::domain_error);
   BOOST_MATH_CHECK_THROW(dist.find_v2(x, b, nc, 0), std::domain_error);
   // Case when Q=1 or Q=0
   BOOST_MATH_CHECK_THROW(dist.find_v2(boost::math::complement(x, b, nc, 1)), std::domain_error);
   BOOST_MATH_CHECK_THROW(dist.find_v2(boost::math::complement(x, b, nc, 0)), std::domain_error);
   // Check very small values of x an evaluation error is thrown
   BOOST_MATH_CHECK_THROW(dist.find_v2(boost::math::complement(x, b, nc, 0.5)), boost::math::evaluation_error);
   BOOST_MATH_CHECK_THROW(dist.find_v2(x, b, nc, 0.5), boost::math::evaluation_error);
} // template <class RealType>void test_spots(RealType)

BOOST_AUTO_TEST_CASE( test_main )
{
   BOOST_MATH_CONTROL_FP;
   // Basic sanity-check spot values.
   expected_results();
   // (Parameter value, arbitrarily zero, only communicates the floating point type).
   test_spots(0.0F, "float"); // Test float.
   test_spots(0.0, "double"); // Test double.
#ifndef BOOST_MATH_NO_LONG_DOUBLE_MATH_FUNCTIONS
   test_spots(0.0L, "long double"); // Test long double.
#if !BOOST_WORKAROUND(BOOST_BORLANDC, BOOST_TESTED_AT(0x582)) && !defined(BOOST_MATH_NO_REAL_CONCEPT_TESTS)
   test_spots(boost::math::concepts::real_concept(0.), "real_concept"); // Test real concept.
#endif
#endif


} // BOOST_AUTO_TEST_CASE( test_main )

BOOST_AUTO_TEST_CASE(cdf_with_tiny_noncentrality)
{
   BOOST_MATH_CONTROL_FP;
   using namespace boost::math;
   using policy_type = policies::policy<policies::promote_double<false>>;
   using distribution_type = non_central_f_distribution<double, policy_type>;

   const distribution_type central(1, 1, 0);
   const double x = 2.0;
   const double tolerance = 16 * tools::epsilon<double>();
   for (double nc : {1e-16, (std::numeric_limits<double>::min)() / 4})
   {
      const distribution_type noncentral(1, 1, nc);
      BOOST_CHECK_CLOSE_FRACTION(cdf(noncentral, x), cdf(central, x), tolerance);
      BOOST_CHECK_CLOSE_FRACTION(cdf(complement(noncentral, x)), cdf(complement(central, x)), tolerance);
   }
}

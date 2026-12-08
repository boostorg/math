//  (C) Copyright John Maddock 2006.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#include "test_pFq.hpp"

#include <boost/multiprecision/cpp_bin_float.hpp>
#include <boost/multiprecision/cpp_dec_float.hpp>

#if defined(_MSC_FULL_VER) && (_MSC_FULL_VER < 190023026)
//
// Early msvc versions have <initializer_list> but can't handle
// argument deduction of actual initializer_lists :(
//
#define DISABLE_TESTS
#endif

BOOST_AUTO_TEST_CASE( test_main )
{
#ifndef DISABLE_TESTS
#if !defined(TEST) || (TEST == 2)
   test_spots(0.0F, "float");
#endif
#if !defined(TEST) || (TEST == 3)
   test_spots(0.0, "double");
#endif
#ifndef BOOST_MATH_NO_LONG_DOUBLE_MATH_FUNCTIONS
#if (!defined(TEST) || (TEST == 4)) && (DBL_MAX_EXP != LDBL_MAX_EXP)
   test_spots(0.0L, "long double");
#endif
#ifndef BOOST_MATH_NO_REAL_CONCEPT_TESTS
#if !defined(TEST) || (TEST == 5)
   test_spots(boost::math::concepts::real_concept(0.1), "real_concept");
#endif
#endif
#endif
#if (!defined(TEST) || (TEST == 6)) && !defined(__clang__)
   #if defined(BOOST_MATH_RUN_MP_TESTS)
   test_spots(boost::multiprecision::cpp_bin_float_quad(), "cpp_bin_float_quad");
   #endif
#endif
#if (!defined(TEST) || (TEST == 7)) && !defined(__clang__)
   #if defined(BOOST_MATH_RUN_MP_TESTS)
   typedef boost::multiprecision::number<boost::multiprecision::cpp_bin_float<40> > dec_40;
   test_spots(dec_40(), "dec_40");
   #endif
#endif
#endif
}

#if !defined(DISABLE_TESTS) && (!defined(TEST) || TEST == 3)
BOOST_AUTO_TEST_CASE(test_gauss_continuation)
{
   using boost::math::hypergeometric_pFq;
   constexpr double tolerance = 128 * std::numeric_limits<double>::epsilon();

   // F(1,1;2;z) = -log(1-z)/z, including the two slow series limits.
   for (double z : {-1e300, -1e50, -1e8, -2.0, -1.0, 0.99, std::nextafter(1.0, 0.0)})
      BOOST_CHECK_CLOSE_FRACTION(hypergeometric_pFq({1., 1.}, {2.}, z), -std::log1p(-z) / z, tolerance);

   // Euler's transformation reduces this case to (1+4z)/(1-z)^(7/2).
   BOOST_CHECK_CLOSE_FRACTION(hypergeometric_pFq({1.5, 2.5}, {0.5}, -3.), -11. / 128., tolerance);
   BOOST_CHECK_CLOSE_FRACTION(hypergeometric_pFq({-2., 3.}, {4.}, -4.), 1. + 6. + 3. * 16. / 5., tolerance);
   BOOST_CHECK_CLOSE_FRACTION(hypergeometric_pFq({-2., 3.}, {4.}, 2.), 0.4, tolerance);
   BOOST_CHECK_CLOSE_FRACTION(hypergeometric_pFq({-2., 3.}, {-3.}, -4.), 25., tolerance);

   // High-precision mpmath references for exact and almost integer parameter differences.
   const double offset = std::ldexp(1., -44);
   BOOST_CHECK_CLOSE_FRACTION(hypergeometric_pFq({2.25, 1.25}, {4.75}, -1e50), 1.3929635875138252e-62, tolerance);
   BOOST_CHECK_CLOSE_FRACTION(hypergeometric_pFq({2.25, 1.25 - offset}, {4.75}, -1e50), 1.3929635875228083e-62, tolerance);
   const double near_one = 1 - std::ldexp(1., -40);
   BOOST_CHECK_CLOSE_FRACTION(hypergeometric_pFq({1.25, 1.5}, {0.75}, near_one), 1.8442399445203515e24, tolerance);
   BOOST_CHECK_CLOSE_FRACTION(hypergeometric_pFq({1.25, 1.5}, {0.75 - offset}, near_one), 1.8442399445234162e24, tolerance);

   BOOST_CHECK_CLOSE_FRACTION(hypergeometric_pFq({1., 1.}, {3.}, 1.), 2., tolerance);
   BOOST_CHECK_THROW(hypergeometric_pFq({1., 1.}, {2.}, 1.), std::domain_error);
   BOOST_CHECK_THROW(hypergeometric_pFq({1., 1.}, {2.}, 2.), std::domain_error);
   BOOST_CHECK_THROW(hypergeometric_pFq({1., 2.}, {-3.}, -4.), std::domain_error);

   using Real = boost::multiprecision::cpp_bin_float_50;
   BOOST_CHECK_CLOSE_FRACTION(hypergeometric_pFq({Real(-2), Real(3)}, {Real(4)}, Real(2)), Real(2) / 5, Real("1e-47"));
   BOOST_CHECK_CLOSE_FRACTION(hypergeometric_pFq({Real(2), Real(3)}, {Real(3)}, Real(-3)), Real(1) / 16, Real("1e-47"));

   using Decimal = boost::multiprecision::cpp_dec_float_50;
   BOOST_CHECK_CLOSE_FRACTION(hypergeometric_pFq({Decimal(1), Decimal(1)}, {Decimal(2)}, Decimal(-1)),
      Decimal(log(Decimal(2))), Decimal("1e-47"));
}

BOOST_AUTO_TEST_CASE(test_pFq_iteration_limit)
{
   using boost::math::hypergeometric_pFq;
   using short_series = boost::math::policies::policy<boost::math::policies::max_series_iterations<10>>;
   BOOST_CHECK_THROW(hypergeometric_pFq({2.}, {3.}, 100., static_cast<double*>(nullptr), short_series{}),
      boost::math::evaluation_error);
   BOOST_CHECK_THROW(hypergeometric_pFq({2., 3.}, {-0.5}, 0.8, static_cast<double*>(nullptr), short_series{}),
      boost::math::evaluation_error);
   BOOST_CHECK_THROW(hypergeometric_pFq({1., 2., 3.}, {4., 5.}, 0.8, static_cast<double*>(nullptr), short_series{}),
      boost::math::evaluation_error);
}
#endif


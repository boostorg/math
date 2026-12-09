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

   // Parameters outside the Euler integral, against mpmath. The differences
   // a - b or c - a - b are integers in the rows marked "log".
   const double connection[][5] = {
      {2.5, 3.25, 1.5, -50., -3.1712752911363387454e-6},
      {2.5, 4.5, 1.25, -10., 0.000056349109125235209211},      // log
      {3.5, 3.5, 1.25, -2.5, -0.00034783668264907227565},      // log
      {1.5, 2.25, -0.5, -7., -0.1256056465156377445},
      {1.5, 2.25, -0.5, -1e30, -6.0873844958241299417e-67},
      {1.5, 0.25, -2.5, 0.99, -745019537.67385029156},
      {-0.5, -1.5, 1., 0.95, 1.6656304729352478719},            // log
      {-0.5, 1.5, 1., 0.99, -1.0591126580579621702},            // log
      {2.5, 1.25, -0.25, 0.95, -3639793.2250658558487},         // log
      {-0.5, -1.5, 1., 1., 1.6976527263135502482},              // Gauss summation
      {9.75, 7.75, 2.125, -0.375, 0.0039001490663634865985},   // the series at z cancels
      {8.5, -7., 3.75, 0.9995, -0.000045058794445257152924},   // polynomial
   };
   for (const auto& row : connection)
      BOOST_CHECK_CLOSE_FRACTION(hypergeometric_pFq({row[0], row[1]}, {row[2]}, row[3]), row[4], tolerance);
   // Differences within 2^-30 or 2^-44 of an integer, where the two series in 1 - z cancel,
   // then inputs 2^-22 from a zero in z: both need the connection formula in double-word arithmetic.
   const double close = std::ldexp(1., -30), closer = std::ldexp(1., -44);
   const double double_word[][5] = {
      {2.5, 4.5 + close, 1.25, -10., 0.000056349109115499781806},
      {-0.5, 1.5, 1 + close, 0.95, -0.50126790834721806867},
      {-0.5, 1.5 + closer, 1., 1 - close, -6.2283708553671551644},
      {2.5, 1.25, -0.25 - closer, 0.95, -3639793.225066122445},
      {4.8125, -4.5625, -0.3125, 0.9609415699321281, 0.00025190725704221193093},
      {-2.3125, -1.5625, -3.9375, 0.96361782660818, -1.3292619097150563138e-6},
      {-1.0625, -3.8125, 4.4375, -16.31622490427579, 6.4030919493792580674e-6},
      {4.0625, 2.4375, -0.6875, -22.859039039355896, -9.6292525745764218599e-11},
   };
   for (const auto& row : double_word)
      BOOST_CHECK_CLOSE_FRACTION(hypergeometric_pFq({row[0], row[1]}, {row[2]}, row[3]), row[4], tolerance);

   // The series at z has no correct digits here and Pfaff's transformation loses three: double-word series.
   BOOST_CHECK_CLOSE_FRACTION(hypergeometric_pFq({5.5, 5.25}, {-5.5}, -0.8125), -4.5225419468685424323, tolerance);
   // A polynomial at its zero, and Gamma(c) beyond the largest factorial.
   BOOST_CHECK_EQUAL(hypergeometric_pFq({-1.0, 3.0}, {1.5}, 0.5), 0.0);
   BOOST_CHECK_CLOSE_FRACTION(hypergeometric_pFq({-0.5, -0.5}, {200.0}, 0.995), 1.0012445224741972847, 1e-12);
   BOOST_CHECK_CLOSE_FRACTION(hypergeometric_pFq({-0.5, -0.5}, {172.0}, 0.95), 1.0013817656810293, tolerance);

   BOOST_CHECK_CLOSE_FRACTION(hypergeometric_pFq({1., 1.}, {3.}, 1.), 2., tolerance);
   BOOST_CHECK_THROW(hypergeometric_pFq({1., 1.}, {2.}, 1.), std::domain_error);
   BOOST_CHECK_THROW(hypergeometric_pFq({1., 1.}, {2.}, 2.), std::domain_error);
   BOOST_CHECK_THROW(hypergeometric_pFq({1., 2.}, {-3.}, -4.), std::domain_error);

   using Real = boost::multiprecision::cpp_bin_float_50;
   BOOST_CHECK_CLOSE_FRACTION(hypergeometric_pFq({Real(-2), Real(3)}, {Real(4)}, Real(2)), Real(2) / 5, Real("1e-47"));
   BOOST_CHECK_CLOSE_FRACTION(hypergeometric_pFq({Real(2), Real(3)}, {Real(3)}, Real(-3)), Real(1) / 16, Real("1e-47"));

   // The logarithmic series needs digamma(-1/2) = 2 - euler - 2 log(2).
   BOOST_CHECK_CLOSE_FRACTION(boost::math::digamma(Real(-0.5)),
      2 - boost::math::constants::euler<Real>() - 2 * boost::math::constants::ln_two<Real>(), Real("1e-47"));
   BOOST_CHECK_CLOSE_FRACTION(hypergeometric_pFq({Real(2.5), Real(4.5)}, {Real(1.25)}, Real(-10)),
      Real("0.00005634910912523520921076414529359281407753646825869502541"), Real("1e-45"));
   BOOST_CHECK_CLOSE_FRACTION(hypergeometric_pFq({Real(-0.5), Real(1.5)}, {Real(1)}, Real(0.9375)),
      Real("-0.4180049505308842749496625343495742993451828814799945031"), Real("1e-45"));
   BOOST_CHECK_CLOSE_FRACTION(hypergeometric_pFq({Real(1.5), Real(0.75)}, {Real(-2.5)}, Real(0.9375)),
      Real("-6051443.5"), Real("1e-45"));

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


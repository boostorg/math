// Copyright Paul A. Bristow 2010.
// Copyright John Maddock 2010.

// Use, modification and distribution are subject to the
// Boost Software License, Version 1.0.
// (See accompanying file LICENSE_1_0.txt
// or copy at http://www.boost.org/LICENSE_1_0.txt)

#ifdef _MSC_VER
#  pragma warning (disable : 4224) // nonstandard extension used : formal parameter 'type' was previously defined as a type
// in Boost.test and lexical_cast
#  pragma warning (disable : 4310) // cast truncates constant value
#  pragma warning (disable : 4512) // assignment operator could not be generated

#endif

//#include <pch.hpp> // include directory libs/math/src/tr1/ is needed.

#include <boost/math/tools/config.hpp>
#include "../include_private/boost/math/tools/test.hpp"

#ifndef BOOST_MATH_NO_REAL_CONCEPT_TESTS
#include <boost/math/concepts/real_concept.hpp> // for real_concept
#endif

#define BOOST_TEST_MAIN
#include <boost/test/unit_test.hpp> // Boost.Test
#include <boost/test/tools/floating_point_comparison.hpp>

#include <boost/math/distributions/inverse_gaussian.hpp>
using boost::math::inverse_gaussian_distribution;
using boost::math::inverse_gaussian;

#include "test_out_of_range.hpp"

#include <iostream>
#include <iomanip>
using std::cout;
using std::endl;
using std::setprecision;
#include <limits>
using std::numeric_limits;
#include <cmath>
using std::log;

template <class RealType>
void check_inverse_gaussian(RealType mean, RealType scale, RealType x, RealType p, RealType q, RealType tol)
{
 using boost::math::inverse_gaussian_distribution;

  BOOST_CHECK_CLOSE_FRACTION(
    ::boost::math::cdf(   // Check cdf
    inverse_gaussian_distribution<RealType>(mean, scale),      // distribution.
    x),    // random variable.
    p,     // probability.
    tol);   // tolerance.
  BOOST_CHECK_CLOSE_FRACTION(
    ::boost::math::cdf( // Check cdf complement
    complement( 
    inverse_gaussian_distribution<RealType>(mean, scale),   // distribution.
    x)),   // random variable.
    q,      // probability complement.
    tol);    // %tolerance.
  BOOST_CHECK_CLOSE_FRACTION(
    ::boost::math::quantile( // Check quantile
    inverse_gaussian_distribution<RealType>(mean, scale),    // distribution.
    p),   // probability.
    x,   // random variable.
    tol);   // tolerance.
  BOOST_CHECK_CLOSE_FRACTION(
    ::boost::math::quantile( // Check quantile complement
    complement(
    inverse_gaussian_distribution<RealType>(mean, scale),   // distribution.
    q)),   // probability complement.
    x,     // random variable.
    tol);  // tolerance.

   inverse_gaussian_distribution<RealType> dist (mean, scale);

   if((p < 0.999) && (q < 0.999))
   {  // We can only check this if P is not too close to 1,
      // so that we can guarantee Q is accurate:
      BOOST_CHECK_CLOSE_FRACTION(
        cdf(complement(dist, x)), q, tol); // 1 - cdf
      BOOST_CHECK_CLOSE_FRACTION(
        quantile(dist, p), x, tol); // quantile(cdf) = x
      BOOST_CHECK_CLOSE_FRACTION(
        quantile(complement(dist, q)), x, tol); // quantile(complement(1 - cdf)) = x
   }
}

template <class RealType>
void test_spots(RealType)
{
  // Basic sanity checks
  RealType tolerance = static_cast<RealType>(1e-4L); // 
  cout << "Tolerance for type " << typeid(RealType).name()  << " is " << tolerance << endl;

  // Check some bad parameters to the distribution,
#ifndef BOOST_NO_EXCEPTIONS
  BOOST_MATH_CHECK_THROW(boost::math::inverse_gaussian_distribution<RealType> nbad1(0, 0), std::domain_error); // zero scale
  BOOST_MATH_CHECK_THROW(boost::math::inverse_gaussian_distribution<RealType> nbad1(0, -1), std::domain_error); // negative scale
#else
  BOOST_MATH_CHECK_THROW(boost::math::inverse_gaussian_distribution<RealType>(0, 0), std::domain_error); // zero scale
  BOOST_MATH_CHECK_THROW(boost::math::inverse_gaussian_distribution<RealType>(0, -1), std::domain_error); // negative scale
#endif

  inverse_gaussian_distribution<RealType> w11;

  // Error tests:
  check_out_of_range<inverse_gaussian_distribution<RealType> >(0.25, 1);

  // The ends of the complement quantile mirror quantile(0) and quantile(1) (#1683).
  BOOST_CHECK_EQUAL(quantile(complement(w11, static_cast<RealType>(1))), static_cast<RealType>(0));
  BOOST_MATH_CHECK_THROW(quantile(complement(w11, static_cast<RealType>(0))), std::overflow_error);
  BOOST_CHECK_EQUAL(quantile(w11, static_cast<RealType>(0)), static_cast<RealType>(0));
  BOOST_MATH_CHECK_THROW(quantile(w11, static_cast<RealType>(1)), std::overflow_error);

  // Check complements.

    BOOST_CHECK_CLOSE_FRACTION(
     cdf(complement(w11, 1.)), static_cast<RealType>(1) - cdf(w11, 1.), tolerance); // cdf complement
    // cdf(complement = 1 - cdf  - but if cdf near unity, then loss of accuracy in cdf,
    // but cdf complement is near zero but more accurate.

     BOOST_CHECK_CLOSE_FRACTION( // quantile(complement p) == quantile(1 - p)
     quantile(complement(w11, static_cast<RealType>(0.5))), 
     quantile(w11, 1 - static_cast<RealType>(0.5)),
     tolerance); // cdf complement

  check_inverse_gaussian(
     static_cast<RealType>(2),
     static_cast<RealType>(3),
     static_cast<RealType>(1),
     static_cast<RealType>(0.28738674440477374),
     static_cast<RealType>(1 - 0.28738674440477374),
     tolerance);

  RealType tolfeweps = boost::math::tools::epsilon<RealType>() * 5;

  inverse_gaussian_distribution<RealType> dist(2, 3);

  using namespace std; // ADL of std names.
  // mean:
  BOOST_CHECK_CLOSE_FRACTION(mean(dist),
    static_cast<RealType>(2), tolfeweps);
  BOOST_CHECK_CLOSE_FRACTION(scale(dist),
    static_cast<RealType>(3), tolfeweps);

  // variance:
  BOOST_CHECK_CLOSE_FRACTION(variance(dist),
    static_cast<RealType>(2.6666666666666666666666666666666666666666666666666666666667L), 1000*tolfeweps);
  // std deviation:
  BOOST_CHECK_CLOSE_FRACTION(standard_deviation(dist), 
    static_cast<RealType>(1.632993L), 1000 * tolerance);
  //// hazard:
  //BOOST_CHECK_CLOSE_FRACTION(hazard(dist, x),
  //  pdf(dist, x) / cdf(complement(dist, x)), tolerance);
  //// cumulative hazard:
  //BOOST_CHECK_CLOSE_FRACTION(chf(dist, x),
  //  -log(cdf(complement(dist, x))), tolerance);
  // coefficient_of_variation:
  BOOST_CHECK_CLOSE_FRACTION(coefficient_of_variation(dist),
    standard_deviation(dist) / mean(dist), tolerance);
  // mode:
  BOOST_CHECK_CLOSE_FRACTION(mode(dist),
    static_cast<RealType>(0.8284271L), tolerance);

  // median
  BOOST_CHECK_CLOSE_FRACTION(median(dist),
    static_cast<RealType>(1.5122506636053668L), tolerance);
  // Fails for real_concept - because std::numeric_limits<RealType>::digits = 0

  // skewness:
  BOOST_CHECK_CLOSE_FRACTION(skewness(dist),
    static_cast<RealType>(2.449490L), tolerance);
  // kurtosis:
  BOOST_CHECK_CLOSE_FRACTION(kurtosis(dist),
    static_cast<RealType>(10-3), tolerance);
  BOOST_CHECK_CLOSE_FRACTION(kurtosis_excess(dist),
    static_cast<RealType>(10), tolerance);
  BOOST_CHECK_EQUAL(logpdf(dist, RealType(0)), -std::numeric_limits<RealType>::infinity());
  // Quantiles whose starting guess was 0 (small lambda / mean) or infinite (q = 1 - p rounding to 1); values from mpmath:
  BOOST_CHECK_CLOSE_FRACTION(quantile(inverse_gaussian_distribution<RealType>(static_cast<RealType>(0.01L), static_cast<RealType>(0.001L)), static_cast<RealType>(0.01L)),
    static_cast<RealType>(0.000146795836387365384165140453016L), tolerance);
  BOOST_CHECK_CLOSE_FRACTION(median(inverse_gaussian_distribution<RealType>(static_cast<RealType>(0.0001L), static_cast<RealType>(0.00001L))),
    static_cast<RealType>(0.0000178501011853206805818283972317L), tolerance);
  BOOST_CHECK_CLOSE_FRACTION(quantile(complement(inverse_gaussian_distribution<RealType>(static_cast<RealType>(0.1L), static_cast<RealType>(0.3L)), static_cast<RealType>(1e-30L))),
    static_cast<RealType>(4.37197676271920987027907830009L), tolerance);
  //
  // Far left tail, where Phi(-b) in the second term underflowed to a subnormal and lost most of its digits.
  // The cdf is conditioned to ~lambda / 2x = 600 eps here.  Value from Arb, doubles only:
  //
  BOOST_IF_CONSTEXPR (std::is_same<RealType, double>::value)
  {
     typedef boost::math::policies::policy<boost::math::policies::promote_double<false> > no_promote;
     BOOST_CHECK_CLOSE_FRACTION(cdf(inverse_gaussian_distribution<RealType, no_promote>(1, 128.331518555765), RealType(0.10592537251772893)), RealType(1.166199182184273491e-212), 1000 * std::numeric_limits<RealType>::epsilon());
  }
} // template <class RealType>void test_spots(RealType)

template <class RealType>
void test_entropy(RealType)
{
   // Reference values from mpmath at 60 digits: closed forms, or -sum p log(p) for the discrete
   // distributions, which have none. Parameters are exact in every type.
   RealType tol = 16 * boost::math::tools::epsilon<RealType>();
   auto check = [&](RealType a, RealType b, RealType h)
   {
      BOOST_CHECK_CLOSE_FRACTION(entropy(inverse_gaussian_distribution<RealType>(a, b)), h, tol);
   };
   check(static_cast<RealType>(1.0L), static_cast<RealType>(1.0L), static_cast<RealType>(0.876945607872338864734587249887507731429511511L));
   check(static_cast<RealType>(2.0L), static_cast<RealType>(0.25L), static_cast<RealType>(1.14047831735744598636464486736437321653394965L));
   check(static_cast<RealType>(0.5L), static_cast<RealType>(8.0L), static_cast<RealType>(-0.705997065541163057743050284110759942046857868L));
   check(static_cast<RealType>(1.0L), static_cast<RealType>(0.00000095367431640625L), static_cast<RealType>(-10.5384996985259774833274273221877458085646934L));
   check(static_cast<RealType>(1.0L), static_cast<RealType>(1000000.0L), static_cast<RealType>(-5.48881749577708931064864406514859998012941543L));
   check(static_cast<RealType>(1000.0L), static_cast<RealType>(1000000000.0L), static_cast<RealType>(1.41893778320504774140533029890449264267388904L));
}

BOOST_AUTO_TEST_CASE( test_main )
{
  using boost::math::inverse_gaussian;
  using boost::math::inverse_gaussian_distribution;

  //int precision = 17; // std::numeric_limits<double::max_digits10;
  double tolfeweps = numeric_limits<double>::epsilon() * 5;
  //double tol6decdigits = numeric_limits<float>::epsilon() * 2;
  // Check that can generate inverse_gaussian distribution using the two convenience methods:
  boost::math::inverse_gaussian w12(1., 2); // Using typedef
  inverse_gaussian_distribution<> w23(2., 3); // Using default RealType double.
  boost::math::inverse_gaussian w11; // Use default unity values for mean and scale.
  // Note NOT myn01() as the compiler will interpret as a function!
  BOOST_CHECK_EQUAL(w11.mean(), 1);
  BOOST_CHECK_EQUAL(w11.scale(), 1);
  BOOST_CHECK_EQUAL(w23.mean(), 2);
  BOOST_CHECK_EQUAL(w23.scale(), 3);
  BOOST_CHECK_EQUAL(w23.shape(), 1.5L);

  // Check the synonyms, provided to allow generic use of find_location and find_scale.
  BOOST_CHECK_EQUAL(w11.mean(), w11.location());
  BOOST_CHECK_EQUAL(w11.scale(), w11.scale());

  BOOST_CHECK_CLOSE_FRACTION(mean(w11), static_cast<double>(1), tolfeweps); // Default mean == unity
  BOOST_CHECK_CLOSE_FRACTION(scale(w11), static_cast<double>(1), tolfeweps); // Default mean == unity

  // median
  // (test double because fails for real_concept because numeric_limits<real_concept>::digits = 0)
  BOOST_CHECK_CLOSE_FRACTION(median(w11),
    static_cast<double>(0.67584130569523893), tolfeweps);
  BOOST_CHECK_CLOSE_FRACTION(median(w23),
    static_cast<double>(1.5122506636053668), tolfeweps);
  
  // Initial spot tests using double values from R.
  // library(SuppDists)
  // formatC(SuppDists::dinverse_gaussian(1, 1, 1), digits=17) ...
  BOOST_CHECK_CLOSE_FRACTION( //  x = 1
    pdf(w11, 1.), static_cast<double>(0.3989422804014327), tolfeweps); // pdf
  BOOST_CHECK_CLOSE_FRACTION( //  x = 1
    logpdf(w11, 1.), static_cast<double>(log(0.3989422804014327)), tolfeweps); // logpdf
  BOOST_CHECK_CLOSE_FRACTION(
    cdf(w11, 1.), static_cast<double>(0.66810200122317065), 10 * tolfeweps); // cdf

  BOOST_CHECK_CLOSE_FRACTION(
    pdf(w11, 0.1), static_cast<double>(0.21979480031862672), tolfeweps); // pdf
  BOOST_CHECK_CLOSE_FRACTION(
    logpdf(w11, 0.1), static_cast<double>(log(0.21979480031862672)), tolfeweps); // logpdf
  BOOST_CHECK_CLOSE_FRACTION(
    cdf(w11, 0.1), static_cast<double>(0.0040761113207110162), 10 * tolfeweps); // cdf

  BOOST_CHECK_CLOSE_FRACTION( // small x
    pdf(w11, 0.01), static_cast<double>(2.0811768202028392e-19), tolfeweps); // pdf
  BOOST_CHECK_CLOSE_FRACTION( // small x
    logpdf(w11, 0.01), static_cast<double>(log(2.0811768202028392e-19)), tolfeweps); // logpdf
  BOOST_CHECK_CLOSE_FRACTION(
    cdf(w11, 0.01), static_cast<double>(4.122313403318778e-23), 10 * tolfeweps); // cdf

  BOOST_CHECK_CLOSE_FRACTION( // smaller x
    pdf(w11, 0.001), static_cast<double>(2.4420044378793562e-213),  tolfeweps); // pdf
  BOOST_CHECK_CLOSE_FRACTION( // smaller x
    logpdf(w11, 0.001), static_cast<double>(log(2.4420044378793562e-213)),  tolfeweps); // pdf
  BOOST_CHECK_CLOSE_FRACTION(
    cdf(w11, 0.001), static_cast<double>(4.8791443010851493e-219), 1000 * tolfeweps); // cdf
  // 4.8791443010859224e-219 versus 4.8791443010851493e-219 so still 14 decimal digits.

  BOOST_CHECK_CLOSE_FRACTION(
    quantile(w11, 0.66810200122317065), static_cast<double>(1.), 1 * tolfeweps); // cdf
  BOOST_CHECK_CLOSE_FRACTION(
    quantile(w11, 0.0040761113207110162), static_cast<double>(0.1), 1 * tolfeweps); // cdf
  BOOST_CHECK_CLOSE_FRACTION(
    quantile(w11, 4.122313403318778e-23), 0.01, 1 * tolfeweps); // quantile
  BOOST_CHECK_CLOSE_FRACTION(
    quantile(w11, 2.4420044378793562e-213), 0.001, 0.03); // quantile
  // quantile 0.001026926242348481 compared to expected 0.001, so much less accurate,
  // but better than R that gives up completely!
  // R Error in SuppDists::qinverse_gaussian(4.87914430108515e-219, 1, 1) : Infinite value in NewtonRoot()

  inverse_gaussian w_big(66.99652081);
  BOOST_CHECK_CLOSE_FRACTION(
     quantile(w_big, 0.97969), 591.567880739988823, 15 * tolfeweps);
  BOOST_CHECK_CLOSE_FRACTION(
     quantile(complement(w_big, 1 - 0.97969)), 591.567880739988823, 10 * tolfeweps);


  BOOST_CHECK_CLOSE_FRACTION(
    pdf(w11, 0.5), static_cast<double>(0.87878257893544476), tolfeweps); // pdf
  BOOST_CHECK_CLOSE_FRACTION(
    logpdf(w11, 0.5), static_cast<double>(log(0.87878257893544476)), tolfeweps); // logpdf
  BOOST_CHECK_CLOSE_FRACTION(
    cdf(w11, 0.5), static_cast<double>(0.3649755481729598), tolfeweps); // cdf

  BOOST_CHECK_CLOSE_FRACTION(
    pdf(w11, 2), static_cast<double>(0.10984782236693059), tolfeweps); // pdf
  BOOST_CHECK_CLOSE_FRACTION(
    logpdf(w11, 2), static_cast<double>(log(0.10984782236693059)), tolfeweps); // logpdf
  BOOST_CHECK_CLOSE_FRACTION(
    cdf(w11, 2), static_cast<double>(.88547542598600637), tolfeweps); // cdf

  BOOST_CHECK_CLOSE_FRACTION(
    pdf(w11, 10), static_cast<double>(0.00021979480031862676), tolfeweps); // pdf
  BOOST_CHECK_CLOSE_FRACTION(
    logpdf(w11, 10), static_cast<double>(log(0.00021979480031862676)), tolfeweps); // logpdf
  BOOST_CHECK_CLOSE_FRACTION(
    cdf(w11, 10), static_cast<double>(0.99964958546279115), tolfeweps); // cdf

  BOOST_CHECK_CLOSE_FRACTION(
    pdf(w11, 100), static_cast<double>(2.0811768202028246e-25), tolfeweps); // pdf
  BOOST_CHECK_CLOSE_FRACTION(
    logpdf(w11, 100), static_cast<double>(log(2.0811768202028246e-25)), tolfeweps); // logpdf
  BOOST_CHECK_CLOSE_FRACTION(
    cdf(w11, 100), static_cast<double>(1), tolfeweps); // cdf
  BOOST_CHECK_CLOSE_FRACTION(
    pdf(w11, 1000), static_cast<double>(2.4420044378793564e-222), 10 * tolfeweps); // pdf
  BOOST_CHECK_CLOSE_FRACTION(
    logpdf(w11, 1000), static_cast<double>(log(2.4420044378793564e-222)), 10 * tolfeweps); // pdf
  BOOST_CHECK_CLOSE_FRACTION(
    cdf(w11, 1000), static_cast<double>(1.), tolfeweps); // cdf

  // A few more misc tests, probably not very useful.  
  BOOST_CHECK_CLOSE_FRACTION(
    cdf(w11, 1.), static_cast<double>(0.66810200122317065), tolfeweps); // cdf
  BOOST_CHECK_CLOSE_FRACTION(
    cdf(w11, 0.1), static_cast<double>(0.0040761113207110162), tolfeweps * 5); // cdf
  // 0.0040761113207110162   0.0040761113207110362
  BOOST_CHECK_CLOSE_FRACTION(
    cdf(w11, 0.2), static_cast<double>(0.063753567519976254), tolfeweps * 5); // cdf
  BOOST_CHECK_CLOSE_FRACTION(
    cdf(w11, 0.5), static_cast<double>(0.3649755481729598), tolfeweps); // cdf

  BOOST_CHECK_CLOSE_FRACTION(
    cdf(w11, 0.9), static_cast<double>(0.62502320258649202), tolfeweps); // cdf
  BOOST_CHECK_CLOSE_FRACTION(
    cdf(w11, 0.99), static_cast<double>(0.66408247396139031), tolfeweps); // cdf
  BOOST_CHECK_CLOSE_FRACTION(
    cdf(w11, 0.999), static_cast<double>(0.66770275955311675), tolfeweps); // cdf
  BOOST_CHECK_CLOSE_FRACTION(
    cdf(w11, 10.), static_cast<double>(0.99964958546279115), tolfeweps); // cdf
  BOOST_CHECK_CLOSE_FRACTION(
    cdf(w11, 50.), static_cast<double>(0.99999999999992029), tolfeweps); // cdf

  BOOST_CHECK_CLOSE_FRACTION(
    quantile(w11, 0.3649755481729598), static_cast<double>(0.5), tolfeweps); // quantile
  BOOST_CHECK_CLOSE_FRACTION(
    quantile(w11, 0.62502320258649202), static_cast<double>(0.9), tolfeweps); // quantile
  BOOST_CHECK_CLOSE_FRACTION(
    quantile(w11, 0.0040761113207110162), static_cast<double>(0.1), tolfeweps); // quantile

  // Wald(2,3) tests
  // ===================
  BOOST_CHECK_CLOSE_FRACTION( // formatC(SuppDists::dinvGauss(1, 2, 3), digits=17) "0.47490884963330904"
    pdf(w23, 1.), static_cast<double>(0.47490884963330904), tolfeweps ); // pdf
  BOOST_CHECK_CLOSE_FRACTION(
    logpdf(w23, 1.), static_cast<double>(log(0.47490884963330904)), tolfeweps ); // logpdf
  BOOST_CHECK_CLOSE_FRACTION(
    pdf(w23, 0.1), static_cast<double>(2.8854207087665401e-05), tolfeweps * 2); // pdf
  BOOST_CHECK_CLOSE_FRACTION(
    logpdf(w23, 0.1), static_cast<double>(log(2.8854207087665401e-05)), tolfeweps * 2); // logpdf
  //2.8854207087665452e-005 2.8854207087665401e-005
  BOOST_CHECK_CLOSE_FRACTION(
    pdf(w23, 10.), static_cast<double>(0.0019822751498574636), tolfeweps); // pdf
  BOOST_CHECK_CLOSE_FRACTION(
    logpdf(w23, 10.), static_cast<double>(log(0.0019822751498574636)), tolfeweps); // logpdf
  BOOST_CHECK_CLOSE_FRACTION(
    pdf(w23, 10.), static_cast<double>(0.0019822751498574636), tolfeweps); // pdf
  BOOST_CHECK_CLOSE_FRACTION(
    logpdf(w23, 10.), static_cast<double>(log(0.0019822751498574636)), tolfeweps); // logpdf

  // Bigger changes in mean and scale.

  inverse_gaussian w012(0.1, 2);
  BOOST_CHECK_CLOSE_FRACTION(
    pdf(w012, 1.), static_cast<double>(3.7460367141230404e-36), tolfeweps ); // pdf
  BOOST_CHECK_CLOSE_FRACTION(
    logpdf(w012, 1.), static_cast<double>(log(3.7460367141230404e-36)), tolfeweps ); // logpdf
  BOOST_CHECK_CLOSE_FRACTION(
    cdf(w012, 1.), static_cast<double>(1), tolfeweps ); // pdf

  inverse_gaussian w0110(0.1, 10);
  BOOST_CHECK_CLOSE_FRACTION(
    pdf(w0110, 1.), static_cast<double>(1.6279643678071011e-176), 100 * tolfeweps ); // pdf
  BOOST_CHECK_CLOSE_FRACTION(
    logpdf(w0110, 1.), static_cast<double>(log(1.6279643678071011e-176)), 100 * tolfeweps ); // logpdf
  BOOST_CHECK_CLOSE_FRACTION(
    cdf(w0110, 1.), static_cast<double>(1), tolfeweps ); // cdf
  BOOST_CHECK_CLOSE_FRACTION(
     cdf(complement(w0110, 1.)), static_cast<double>(3.2787685715328683e-179), 1e6 * tolfeweps ); // cdf complement
  // Differs because of loss of accuracy.

  BOOST_CHECK_CLOSE_FRACTION(
    pdf(w0110, 0.1), static_cast<double>(39.894228040143268), tolfeweps ); // pdf
  BOOST_CHECK_CLOSE_FRACTION(
    logpdf(w0110, 0.1), static_cast<double>(log(39.894228040143268)), tolfeweps ); // logpdf
  BOOST_CHECK_CLOSE_FRACTION(
    cdf(w0110, 0.1), static_cast<double>(0.51989761564832704), 10 * tolfeweps ); // cdf

    // Basic sanity-check spot values for all floating-point types..
  // (Parameter value, arbitrarily zero, only communicates the floating point type).
  test_spots(0.0F); // Test float. OK at decdigits = 0 tolerance = 0.0001 %
  test_entropy(0.0F);
  test_spots(0.0); // Test double. OK at decdigits 7, tolerance = 1e07 %
  test_entropy(0.0);
#ifndef BOOST_MATH_NO_LONG_DOUBLE_MATH_FUNCTIONS
  test_spots(0.0L); // Test long double.
  test_entropy(0.0L);
#ifndef BOOST_MATH_NO_REAL_CONCEPT_TESTS
  test_spots(boost::math::concepts::real_concept(0.)); // Test real concept.
  test_entropy(boost::math::concepts::real_concept(0.));
#endif
#else
  std::cout << "<note>The long double tests have been disabled on this platform "
    "either because the long double overloads of the usual math functions are "
    "not available at all, or because they are too inaccurate for these tests "
    "to pass.</note>" << std::endl;
#endif
  /*      */
  
  // Large shape: independent high-precision values from the defining CDF.
  check_inverse_gaussian(1., 1000., 1.,
    0.506306255528466690646614735956978724498991, 0.493693744471533309353385264043021275501009, tolfeweps);
  check_inverse_gaussian(1., 1000., 0.96875,
    0.161492549505796665675678816590357590761845, 0.838507450494203334324321183409642409238155, tolfeweps);
  check_inverse_gaussian(1., 1000., 1.03125,
    0.838681329955945237527053545092684829137562, 0.161318670044054762472946454907315170862438, tolfeweps);
  // The CDF rounds to one here, but its complement is still representable.
  BOOST_CHECK_CLOSE_FRACTION(cdf(complement(inverse_gaussian_distribution<double>(1, 1000), 1.5)),
    1.580094156944363444323823384185312e-38, 100 * tolfeweps);

  // Issue #1683: the quantile's gamma starting guess was built from mu^3 and ignored the caller's policy, and the pdf
  // overflowed at large mu. Here the quantile is the Levy limit lambda / (2 * erfcinv(p)^2), from mpmath.
  {
    using ignore_domain = boost::math::policies::policy<boost::math::policies::domain_error<boost::math::policies::ignore_error>>;
    const double levy[][2] {{0.1, 0.369611509468194879652035415747238067}, {0.5, 2.19810933831773240399967795307967722}, {0.9, 63.3281176770167438810568664942345189}};
    for (const double mu : {1e103, 1e150, 1e200, 1e300})
    {
      const inverse_gaussian_distribution<double> d {mu, 1.0};
      const inverse_gaussian_distribution<double, ignore_domain> di {mu, 1.0};
      for (const auto& pq : levy)
      {
        BOOST_CHECK_CLOSE_FRACTION(quantile(d, pq[0]), pq[1], 2 * tolfeweps);
        BOOST_CHECK_CLOSE_FRACTION(quantile(complement(d, 1 - pq[0])), pq[1], 2 * tolfeweps);
        BOOST_CHECK_CLOSE_FRACTION(quantile(di, pq[0]), pq[1], 2 * tolfeweps);
        BOOST_CHECK_CLOSE_FRACTION(quantile(complement(di, 1 - pq[0])), pq[1], 2 * tolfeweps);
      }
    }
    // The gamma guess underflows to 0 at small shape, which must not raise through the caller's underflow policy.
    using throw_underflow = boost::math::policies::policy<boost::math::policies::underflow_error<boost::math::policies::throw_on_error>>;
    for (const double mu : {1.0, 1e150})
    {
      const double lambda {mu == 1 ? 1e-10 : 1.0};
      const inverse_gaussian_distribution<double> d {mu, lambda};
      const inverse_gaussian_distribution<double, throw_underflow> du {mu, lambda};
      BOOST_CHECK_EQUAL(quantile(du, 0.5), quantile(d, 0.5));
      BOOST_CHECK_EQUAL(quantile(complement(du, 0.5)), quantile(complement(d, 0.5)));
    }
  }
  // pdf and logpdf where mu^2 * x, lambda * (x - mu)^2 or x^3 over or underflow, and quantiles that depend on them.
  // Values from mpmath at 50 digits; the last pdf case also needs the power-of-two scaled prefix.
  {
    const double pdfs[][5] {
      {1e200, 1, 2.2, 0.0974030941851253451404195297151785834, -2.32889730102380537146382408534669823},
      {1e154, 1, 2.2, 0.0974030941851253451404195297151785834, -2.32889730102380537146382408534669823},
      {1e-150, 4e-150, 1e-150, 7.97884560802865350856922981694735518e+149, 345.161972596462125164040262355534226},
      {1e100, 1e300, 1e100, 0.398942280401432678896626987550323382, -0.918938533204672739382286273443285085},
      {1e-300, 2e-282, 1.00000001e-300, 2.09883053517596714526117835436513899e+265, 610.926429945020318500266100009874318}};
    for (const auto& c : pdfs)
    {
      const inverse_gaussian_distribution<double> d {c[0], c[1]};
      BOOST_CHECK_CLOSE_FRACTION(pdf(d, c[2]), c[3], 2 * tolfeweps);
      BOOST_CHECK_CLOSE_FRACTION(logpdf(d, c[2]), c[4], 2 * tolfeweps);
    }
    // lambda / (2 pi x^3) is normal but exp(-z^2 / 2) = exp(-800) underflows on its own. exp amplifies the rounding
    // of z^2 / 2 about 800-fold, hence the wider pdf tolerance.
    {
      const inverse_gaussian_distribution<double> d {5e-101, 1.6e-97};
      BOOST_CHECK_CLOSE_FRACTION(pdf(d, 1e-100), 5.85308100335359264260409692235274108e-247, 500 * tolfeweps);
      BOOST_CHECK_CLOSE_FRACTION(logpdf(d, 1e-100), -566.971549779686103126416662489402934, 2 * tolfeweps);
    }
    // z^2 overflows but z^2 / 2, and so logpdf, does not.
    {
      const inverse_gaussian_distribution<double> d {0.45, 1.5e308};
      BOOST_CHECK_EQUAL(pdf(d, 1.0), 0.0);
      BOOST_CHECK_CLOSE_FRACTION(logpdf(d, 1.0), -1.1203703703703702821569692648630493e+308, 2 * tolfeweps);
    }
    // phi = 4 takes the normal starting guess, which must honour the caller's policy as the gamma guess does.
    using throw_underflow = boost::math::policies::policy<boost::math::policies::underflow_error<boost::math::policies::throw_on_error>>;
    using ignore_domain = boost::math::policies::policy<boost::math::policies::domain_error<boost::math::policies::ignore_error>>;
    const double quantiles[][4] {
      {1e150, 4e150, 0.5, 8.90496726700292399280886928249983371e+149},
      {1e150, 4e150, 0.1, 4.85744850154880468137113819599986895e+149},
      {1e-300, 4e-300, 0.5, 8.90496726700292438661765059192480522e-301},
      {1e-300, 4e-300, 0.9, 1.65333849597096490453389232249084316e-300}};
    for (const auto& c : quantiles)
    {
      const inverse_gaussian_distribution<double> d {c[0], c[1]};
      BOOST_CHECK_CLOSE_FRACTION(quantile(d, c[2]), c[3], 2 * tolfeweps);
      BOOST_CHECK_CLOSE_FRACTION(quantile(complement(d, 1 - c[2])), c[3], 2 * tolfeweps);
      const inverse_gaussian_distribution<double, throw_underflow> du {c[0], c[1]};
      const inverse_gaussian_distribution<double, ignore_domain> di {c[0], c[1]};
      BOOST_CHECK_CLOSE_FRACTION(quantile(du, c[2]), c[3], 2 * tolfeweps);
      BOOST_CHECK_CLOSE_FRACTION(quantile(complement(du, 1 - c[2])), c[3], 2 * tolfeweps);
      BOOST_CHECK_CLOSE_FRACTION(quantile(di, c[2]), c[3], 2 * tolfeweps);
      BOOST_CHECK_CLOSE_FRACTION(quantile(complement(di, 1 - c[2])), c[3], 2 * tolfeweps);
    }
    // With overflow ignored, q = 0 gives infinity like p = 1 rather than a root-finder artifact.
    using ignore_overflow = boost::math::policies::policy<boost::math::policies::overflow_error<boost::math::policies::ignore_error>>;
    const inverse_gaussian_distribution<double, ignore_overflow> dov {1, 1};
    BOOST_CHECK_EQUAL(quantile(complement(dov, 0.0)), std::numeric_limits<double>::infinity());
    BOOST_CHECK_EQUAL(quantile(dov, 1.0), std::numeric_limits<double>::infinity());
  }
} // BOOST_AUTO_TEST_CASE( test_main )

/*

Output:


*/

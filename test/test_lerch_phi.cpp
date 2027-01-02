//  Copyright Salvatore Pennacchio 2026.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

// The Lerch transcendent and the polylogarithm for float, double, long double and Multiprecision: a table of arb, identities and the errors of the policy.

#include "math_unit_test.hpp"
#include <cfloat>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <boost/math/constants/constants.hpp>
#include <boost/math/policies/error_handling.hpp>
#include <boost/math/policies/policy.hpp>
#include <boost/math/special_functions/lerch_phi.hpp>
#include <boost/multiprecision/cpp_bin_float.hpp>
#include <boost/multiprecision/cpp_complex.hpp>

#include "lerch_phi_data.ipp"
#include "lerch_phi_complex_a_data.ipp"

using boost::math::lerch_phi;
using boost::math::lerch_polylog;

using ignore_all = boost::math::policies::policy<boost::math::policies::promote_float<false>,
                                                 boost::math::policies::domain_error<boost::math::policies::ignore_error>,
                                                 boost::math::policies::evaluation_error<boost::math::policies::ignore_error>,
                                                 boost::math::policies::overflow_error<boost::math::policies::ignore_error>,
                                                 boost::math::policies::underflow_error<boost::math::policies::ignore_error>>;

// The relative tolerance of the function for T
template <class T>
double tolerance()
{
   return 1.01 * static_cast<double>(boost::math::detail::lerch_default_tol<T>());
}

// every value that is returned is within the tolerance
template <class T>
void test_table(const char* name, int min_answered)
{
   int answered = 0;
   double worst = 0;
   for (const auto& row : lerch_data)
   {
      const std::complex<T> z(row.z_re, row.z_im), s(row.s_re, row.s_im);
      const std::complex<T> ref(static_cast<T>(std::strtold(row.v_re, nullptr)), static_cast<T>(std::strtold(row.v_im, nullptr)));
      const std::complex<T> v = lerch_phi(z, s, static_cast<T>(row.a), ignore_all());
      if (std::isnan(v.real()))
      {
         continue;
      }
      ++answered;
      const double err = static_cast<double>(std::abs(v - ref) / std::abs(ref));
      worst = (std::max)(worst, err);
      CHECK_LE(err, tolerance<T>());
   }
   CHECK_GE(answered, min_answered);
   std::cout << name << ": answered " << answered << " of " << sizeof(lerch_data) / sizeof(lerch_data[0]) << ", worst " << worst << "\n";
}

// every value that is returned for a complex a is within the tolerance
template <class T>
void test_complex_a_table(const char* name, int min_answered)
{
   int answered = 0;
   double worst = 0;
   for (const auto& row : lerch_complex_a_data)
   {
      const std::complex<T> z(row.z_re, row.z_im), s(row.s_re, row.s_im), a(row.a_re, row.a_im);
      const std::complex<T> ref(static_cast<T>(std::strtold(row.v_re, nullptr)), static_cast<T>(std::strtold(row.v_im, nullptr)));
      const std::complex<T> v = lerch_phi(z, s, a, ignore_all());
      if (std::isnan(v.real()))
      {
         continue;
      }
      ++answered;
      const double err = static_cast<double>(std::abs(v - ref) / std::abs(ref));
      worst = (std::max)(worst, err);
      CHECK_LE(err, tolerance<T>());
   }
   CHECK_GE(answered, min_answered);
   std::cout << name << ": answered " << answered << " of " << sizeof(lerch_complex_a_data) / sizeof(lerch_complex_a_data[0]) << ", worst " << worst << "\n";
}

// the overloads with a complex a: a real a is Im(a) = 0, the recurrence in a, the policy and the domain
template <class T>
void test_complex_a_interface()
{
   using C = std::complex<T>;
   const C z(T(0.5), T(0.25)), s(T(2.5), T(-1));
   CHECK_EQUAL(lerch_phi(z, s, T(1.25)), lerch_phi(z, s, C(T(1.25), T(0))));
   // Phi(z, s, a) = a^(-s) + z Phi(z, s, a + 1)
   for (const C& b : {C(T(0.75), T(0.5)), C(T(2.5), T(-1.5)), C(T(1.5), T(3))})
   {
      const C lhs = lerch_phi(z, s, b);
      const C rhs = std::exp(-s * std::log(b)) + z * lerch_phi(z, s, b + T(1));
      CHECK_LE(static_cast<double>(std::abs(lhs - rhs) / std::abs(lhs)), 4 * tolerance<T>());
   }
   CHECK_EQUAL(lerch_phi(z, s, C(T(0.75), T(0.5))), lerch_phi(z, s, C(T(0.75), T(0.5)), ignore_all()));
   CHECK_THROW(lerch_phi(z, s, C(T(0), T(1))), std::domain_error);
   CHECK_THROW(lerch_phi(z, s, C(T(-0.5), T(2))), std::domain_error);
   CHECK_THROW(lerch_phi(z, s, C(T(1), std::numeric_limits<T>::infinity())), std::domain_error);
   CHECK_THROW(lerch_phi(z, s, C(std::numeric_limits<T>::quiet_NaN(), T(1))), std::domain_error);
   CHECK_THROW(lerch_phi(C(T(2), T(0)), s, C(T(1), T(1))), std::domain_error);
   CHECK_NAN(lerch_phi(z, s, C(T(-1), T(1)), ignore_all()).real());
}

// with a policy that promotes float, a float result is the rounded double one
void test_promoted_float()
{
   using promote = boost::math::policies::policy<boost::math::policies::promote_float<true>>;
   const std::complex<float> z(0.5f, 0.25f), s(2.0f, 1.0f);
   const std::complex<double> d = lerch_phi(std::complex<double>(z), std::complex<double>(s), 1.5);
   CHECK_EQUAL(lerch_phi(z, s, 1.5f, promote()), std::complex<float>(d));
}

// Points where an evaluation in float was wrong: a value of 1e-21 cut off by the exponent limit of the contour integral, a large a
// where p_k and a^k overflowed in the expansion, and a small a next to the contour. Each is either refused or within the tolerance.
void test_float_regressions()
{
   struct row { double z_re, z_im, s_re, s_im, a; long double v_re, v_im; };
   const row data[] = {
      {-0x1.6fea880000000p-3, -0x1.c103d60000000p-1, 0x1.a5cef20000000p+3, -0x1.37a3d00000000p+3, 0x1.309ee60000000p+5, -1.20129053033162976451980608339e-21L, -3.85211677829118155589788643819e-22L},
      {0x1.098f7c0000000p+0, -0x1.02b25c0000000p-6, 0x1.6cdb560000000p+2, -0x1.aec00c0000000p+2, 0x1.4a7fc20000000p+8, -2.3855228511289322131617796850e-13L, -4.3867484241223658355672038765e-13L},
      {0x1.21b1420000000p-1, 0x1.6d58060000000p+0, 0x1.27d7e60000000p+3, -0x1.cfea500000000p+1, 0x1.d4c8540000000p-2, -1306.05278552127011952841746101L, -418.007337568443502006679608034L},
   };
   for (const auto& r : data)
   {
      const std::complex<float> v = lerch_phi(std::complex<float>(static_cast<float>(r.z_re), static_cast<float>(r.z_im)),
                                              std::complex<float>(static_cast<float>(r.s_re), static_cast<float>(r.s_im)), static_cast<float>(r.a), ignore_all());
      if (!std::isnan(v.real()))
      {
         const std::complex<float> ref(static_cast<float>(r.v_re), static_cast<float>(r.v_im));
         CHECK_LE(static_cast<double>(std::abs(v - ref) / std::abs(ref)), 2 * tolerance<float>());
      }
   }
}

// Points that no other branch answers: they go to the Euler-Maclaurin formula. At the first three the continued fraction of the
// incomplete gamma function, used near the negative real axis, gives a value wrong by up to 100 %. References of Arb at 600 bits.
template <class T>
void test_euler_maclaurin()
{
   struct row { double z_re, z_im, s_re, s_im, a; long double v_re, v_im; };
   const row data[] = {
      {0x1.258b0c0000000p+2, -0x1.e2e7760000000p-4, 0x1.3174060000000p+2, -0x1.1437d20000000p+4, 0x1.0ee9d40000000p-3, -13364876.8792692435363726341705L, -17830750.5205348892431461610555L},
      {0x1.4204680000000p+2, 0x1.89befc0000000p-1, 0x1.3071b20000000p+3, 0x1.5974b40000000p+4, 0x1.b838f20000000p-2, 6732.69663462300230931760373242L, -2597.36037862829645021768085464L},
      {0x1.4751820000000p+2, -0x1.399a2c0000000p-1, 0x1.134b4a0000000p+3, -0x1.6091da0000000p+4, 0x1.1d57b20000000p-3, 19877390.2939875291635901663726L, 12183769.6894394808857779889541L},
      {0x1.7d8a480000000p+0, 0x1.d217120000000p-7, -0x1.645cd20000000p-1, 0x1.6f8d5c0000000p+1, 0x1.a916c40000000p-3, 2247.77434645511189235243548605L, 2519.80532083641759300540833981L},
      {-0x1.b1155c0000000p-1, -0x1.54e6280000000p-3, -0x1.4881340000000p+3, -0x1.261d7c0000000p+4, 0x1.0e2a260000000p-1, 204096300.414671747393809121130L, 333523069.359766938158537434915L},
      {-0x1.e982320000000p+0, -0x1.0f45960000000p+0, 0x1.cafbfe0000000p+3, -0x1.2ffc480000000p+3, 0x1.1c16720000000p-1, 3608.48314434648804158179089115L, 2963.42115292318125995828058254L},
   };
   for (const auto& r : data)
   {
      const std::complex<T> v = lerch_phi(std::complex<T>(static_cast<T>(r.z_re), static_cast<T>(r.z_im)),
                                          std::complex<T>(static_cast<T>(r.s_re), static_cast<T>(r.s_im)), static_cast<T>(r.a), ignore_all());
      const std::complex<T> ref(static_cast<T>(r.v_re), static_cast<T>(r.v_im));
      CHECK_LE(static_cast<double>(std::abs(v - ref) / std::abs(ref)), tolerance<T>());
   }
}

// Large abs(s): the series stopped where its remainder is bounded (Re s > 0) and Lerch's transformation formula (Re s < 0, not
// in float). References of Arb at 900 bits.
template <class T>
void test_large_s()
{
   struct row { double z_re, z_im, s_re, s_im, a; long double v_re, v_im; };
   const row data[] = {
      {0x1.ecc75e0000000p+1, -0x1.6fac0a0000000p-10, 0x1.2d8f280000000p+5, -0x1.22ed940000000p+6, 0x1.e8a7ca0000000p-3, -245117862374608344195376.851550L, 150149789148134796058576.347077L},
      {0x1.8e4dc20000000p+0, -0x1.9409a00000000p-14, 0x1.0eee6a0000000p+5, 0x1.0d7aac0000000p+6, 0x1.c285cc0000000p+0, 4.51210678296921331694815914520e-9L, -1.80417277322759262040700270738e-9L},
      {-0x1.40cdc80000000p+3, -0x1.b844660000000p+1, 0x1.2b284c0000000p+6, -0x1.c466400000000p+3, 0x1.3f469c0000000p-1, 2018641861099629.35381378239428L, -838073802448508.828390166594285L},
      {-0x1.f215980000000p-5, -0x1.875efa0000000p+1, 0x1.4a44200000000p+5, -0x1.77b0c40000000p+5, 0x1.d403900000000p-3, 285938250225869488075312333.613L, -59612836803578607235814622.6772L},
      {0x1.51e7bc0000000p+2, -0x1.139f5c0000000p+3, -0x1.8a164e0000000p+4, 0x1.fc94680000000p+4, 0x1.e803280000000p-3, -13285216946001506336931297.6843L, 2591474895439234803698263.70530L},
      {0x1.ff68160000000p+0, 0x1.0d543a0000000p-9, -0x1.3694e60000000p+4, -0x1.ad16e80000000p+5, 0x1.9ddf4a0000000p+1, 145491483397577316500.132884853L, -113206024720097659183.490119187L},
      {-0x1.3b6e9a0000000p+0, -0x1.1aae820000000p+0, -0x1.ce7d320000000p+4, 0x1.eff8c00000000p+4, 0x1.fc70820000000p-1, 1.57475677837769139708900099087e+29L, -3.95869509816520785240497817284e+29L},
      {0x1.c182620000000p+0, -0x1.ba7ff60000000p-8, -0x1.29dad60000000p+5, 0x1.35dbea0000000p+4, 0x1.b6b2e40000000p-3, 1997914410821158943693483.27741L, 2872264520164184437334549.74917L},
   };
   for (const auto& r : data)
   {
      const std::complex<T> v = lerch_phi(std::complex<T>(static_cast<T>(r.z_re), static_cast<T>(r.z_im)),
                                          std::complex<T>(static_cast<T>(r.s_re), static_cast<T>(r.s_im)), static_cast<T>(r.a), ignore_all());
      const std::complex<T> ref(static_cast<T>(r.v_re), static_cast<T>(r.v_im));
      // the tolerance of quadruple precision is out of reach of the bound at some of these points: a refusal is accepted there
      if (std::numeric_limits<T>::digits > 64 && std::isnan(v.real()))
      {
         continue;
      }
      CHECK_LE(static_cast<double>(std::abs(v - ref) / std::abs(ref)), tolerance<T>());
   }
}

// In float the shifted contour returned values outside the tolerance for large a: a value is either refused or within it.
void test_float_large_a()
{
   struct row { double z_re, z_im, s_re, s_im, a; long double v_re, v_im; };
   const row data[] = {
      {-0x1.650aa00000000p-2, -0x1.d455840000000p-1, 0x1.520c0e0000000p+4, -0x1.1c697e0000000p+2, 0x1.3190300000000p+5, -2.97096158696859542155158962895e-34L, -1.00151721580402018359228230392e-35L},
      {-0x1.af20e40000000p-5, 0x1.eeac920000000p-1, 0x1.4d4ea20000000p+4, 0x1.30dcfc0000000p+4, 0x1.55d07a0000000p+5, -2.70505463942820990605423069921e-35L, -1.08915375529168150217644190673e-34L},
   };
   for (const auto& r : data)
   {
      const std::complex<float> v = lerch_phi(std::complex<float>(static_cast<float>(r.z_re), static_cast<float>(r.z_im)),
                                              std::complex<float>(static_cast<float>(r.s_re), static_cast<float>(r.s_im)), static_cast<float>(r.a), ignore_all());
      const std::complex<float> ref(static_cast<float>(r.v_re), static_cast<float>(r.v_im));
      if (!std::isnan(v.real()))
      {
         CHECK_LE(static_cast<double>(std::abs(v - ref) / std::abs(ref)), tolerance<float>());
      }
   }
}

// The Multiprecision types: points of the disc, near z = 1, of the polylogarithm and of large abs(s). References of Arb.
// For abs(z) > 1 and a != 1 the inversion formula reduces Re(a) to (0, 1] with one step per unit of a, and the sum of the steps is stopped
// when what is left is below the rounding error of the sum. The points are in the range where uniform_ml refuses (abs(s) > a / 4) and the
// reduction does stop early; the references are Arb at 800 bits, at the inputs given here.
template <class T>
void test_large_a_reduction()
{
   struct row { double z_re, z_im, s_re, s_im, a; long double v_re, v_im; };
   const row data[] = {
      {0x1.29563f72f6705p+2, 0x1.0914a6b1c5bd2p+1, -0x1.a913dd4169d24p+4, 0x1.5723ba9c0ddc0p+2, 0x1.a09deace1109cp+6, -6.96051721040485859546610307506e+52L, 1.46366966354157330631877970434e+52L},
      {0x1.1e28fd4e10c8ep+1, 0x1.cdd06152ad62ep+1, -0x1.d924b5de32fe0p+3, -0x1.0abf25890463fp+5, 0x1.145481fa9b768p+7, -8.60774267900607528388561922412e+30L, 4.72558678022983601787902927322e+30L},
      {0x1.8fe8c26ae5ebdp-2, -0x1.841a1922d026ep+0, -0x1.a1460443eb3a8p+4, 0x1.1b58d3138a340p+0, 0x1.94cb72c68fc78p+6, 9.57821736290355747663710882431e+51L, -1.37737346678842540613183274825e+51L},
      {0x1.a96c059a3873cp+0, 0x1.3da27172a6438p+1, -0x1.2bc851e4e96ecp+5, 0x1.d26b2cfa356d8p+2, 0x1.f7e01edbb0f87p+6, -3.77871232680595344546863419317e+77L, -1.38477973333041997271943137293e+78L},
      {0x1.3241a60000000p+1, -0x1.285fa00000000p-15, -0x1.cb6e700000000p+2, -0x1.24e70e0000000p+5, 0x1.3c3bca0000000p+6, 13876659081612.07188834698300950L, -18948267955692.18557234746145781L},
      {0x1.75adaa0000000p+2, -0x1.9b78220000000p-11, -0x1.4074540000000p+2, -0x1.13ba740000000p+5, 0x1.5a63c80000000p+6, 756816813.7702055630395609944521L, -575974199.1691223006806581754117L},
   };
   for (const auto& r : data)
   {
      const std::complex<T> v = lerch_phi(std::complex<T>(static_cast<T>(r.z_re), static_cast<T>(r.z_im)),
                                          std::complex<T>(static_cast<T>(r.s_re), static_cast<T>(r.s_im)), static_cast<T>(r.a), ignore_all());
      const std::complex<T> ref(static_cast<T>(r.v_re), static_cast<T>(r.v_im));
      // the tolerance of quadruple precision is out of reach of the bound at some of these points: a refusal is accepted there
      if (std::numeric_limits<T>::digits > 64 && std::isnan(v.real()))
      {
         continue;
      }
      CHECK_LE(static_cast<double>(std::abs(v - ref) / std::abs(ref)), tolerance<T>());
   }
}

// For a real a the rounding of the exponentials in the contour integral was larger than its estimate, and these points were returned
// outside the tolerance (1.0e-10 to 3.5e-10). The references are from arb.
template <class T>
void test_contour_rounding_real_a()
{
   struct row { double z_re, z_im; long double v_re, v_im; };
   const row data[] = {
      {1.406680452001491, -0.36706831216209074, -44639751.1879215584089L, -129282976.419624179211L},
      {2.5315403898529087, 0.7679343816799186, 964659988990.124947887L, 2426183676923.08037481L},
      {4.72280705528645, -7.377753211833429, 0.759659048180229481224L, -1.01835645581225312300L},
   };
   for (const auto& r : data)
   {
      const std::complex<T> v = lerch_phi(std::complex<T>(static_cast<T>(r.z_re), static_cast<T>(r.z_im)), std::complex<T>(T(-12), T(4)), T(2), ignore_all());
      const std::complex<T> ref(static_cast<T>(r.v_re), static_cast<T>(r.v_im));
      CHECK_LE(static_cast<double>(std::abs(v - ref) / std::abs(ref)), tolerance<T>());
   }
}

// The same reduction took about 0.3 microseconds per unit of a: minutes for a = 1e9, and it never ended in float, where a - 1 == a above 2^24.
// The call must return (the value is a refusal here, and is not checked).
template <class T>
void test_large_a_returns()
{
   using C = std::complex<T>;
   const auto start = std::chrono::steady_clock::now();
   const C v = lerch_phi(C(static_cast<T>(14.861043418807817), static_cast<T>(-3.8886729081727012)),
                         C(static_cast<T>(0.24367115739341469), static_cast<T>(910022754.83634555)), static_cast<T>(923279823.43194163), ignore_all());
   const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
   CHECK_LE(seconds, 10.0);
   (void)v;
}

template <class C>
void test_multiprecision()
{
   using T = typename C::value_type;
   struct row { double z_re, z_im, s_re, s_im, a; const char *v_re, *v_im; };
   const row data[] = {
      {-0x1.4d76920000000p-8, 0x1.2181260000000p-7, -0x1.19e7760000000p-1, -0x1.6bf56c0000000p-1, 0x1.515e1c0000000p+3, "-0.40803915764706966521394217573990408735008658512536092089649892085811723328567524", "3.6132078022353993371093032549602643080803274716392518593436087456026611334014021"},
      {0x1.00018e0000000p+0, -0x1.6702280000000p-12, 0x1.3aeca60000000p-4, -0x1.4d1a500000000p-2, 0x1.30df580000000p+0, "1666.0601353748607822545211685570376199341652379061450200661699231424178976278374", "1960.1283561043905975608879638829035088748364553187975110747817201237167928202492"},
      {-0x1.2b4dd00000000p+0, 0x1.e19ac80000000p-2, 0x1.dc70b60000000p+3, -0x1.cfd0a80000000p+1, 0x1.5636840000000p+1, "-3.9754741712680270174212377875875433666660574293591884281428864632172916496515970e-7", "-1.7486136848302745985137322251829086382535704703467841546325356519747845007691138e-7"},
      {-0x1.22a6120000000p+3, -0x1.7634280000000p+0, 0x1.3b41520000000p-5, -0x1.277be20000000p+1, 0x1.0000000000000p+0, "-0.16931619675041239498804152423704758384471633632201724236321911187222605240148666", "-0.41183307546822204108350305779755594862272274271127259413209535679697045018670878"},
      {-0x1.24e0860000000p+0, 0x1.060c520000000p+0, -0x1.2ada420000000p+5, -0x1.1dfc1a0000000p+2, 0x1.f741100000000p-2, "-14143620599329241951001237.717222389056015769364208307869309512606709292952650104", "5982370121795404182649051.7143529670702231054122977879297934940386609134715599033"},
      {0x1.a632dc0000000p+1, 0x1.02d2640000000p-1, -0x1.05d96c0000000p+5, -0x1.3851160000000p+3, 0x1.ac02880000000p+0, "-9884315916209277338.3736612573776650942668950864789863269863152724386048172090494", "23605416911814072119.527587780223853985991585649272032777608593702193848994572545"},
   };
   const T tol = boost::math::detail::lerch_default_tol<T>();
   for (const auto& r : data)
   {
      const C v = lerch_phi(C(T(r.z_re), T(r.z_im)), C(T(r.s_re), T(r.s_im)), T(r.a));
      const C ref(T(r.v_re), T(r.v_im));
      CHECK_LE(static_cast<double>(T(abs(v - ref) / abs(ref)) / tol), 1.01);
   }
   // Li_2(-1) = -pi^2 / 12
   const T pi = boost::math::constants::pi<T>();
   const C li = lerch_polylog(C(T(2), T(0)), C(T(-1), T(0)));
   CHECK_LE(static_cast<double>(T(abs(li - C(-pi * pi / 12, T(0))) / abs(li)) / tol), 4.0);
}

// a complex a with Multiprecision: every stride-th row of the table, the values that are returned are within the tolerance
template <class C>
void test_complex_a_multiprecision(int stride, int min_answered)
{
   using T = typename C::value_type;
   const T tol = boost::math::detail::lerch_default_tol<T>();
   int answered = 0, index = 0;
   for (const auto& r : lerch_complex_a_data)
   {
      if (index++ % stride != 0)
      {
         continue;
      }
      const C v = lerch_phi(C(T(r.z_re), T(r.z_im)), C(T(r.s_re), T(r.s_im)), C(T(r.a_re), T(r.a_im)), ignore_all());
      if (isnan(v.real()))
      {
         continue;
      }
      ++answered;
      const C ref(T(r.v_re), T(r.v_im));
      CHECK_LE(static_cast<double>(T(abs(v - ref) / abs(ref)) / tol), 1.01);
   }
   CHECK_GE(answered, min_answered);
}

template <class T>
void test_identities()
{
   using C = std::complex<T>;
   const double tol = 4 * tolerance<T>();
   const auto check = [&](const C& value, const C& expected) { CHECK_LE(static_cast<double>(std::abs(value - expected) / std::abs(expected)), tol); };
   // Phi(z, s, a) = a^(-s) + z Phi(z, s, a + 1)
   for (const C& z : {C(T(0.5), T(0.25)), C(T(-0.75), T(0.5)), C(T(0.875), T(0.125))})
   {
      const C s(T(1.5), T(-2));
      const T a = T(1.25);
      check(lerch_phi(z, s, a), std::exp(-s * std::log(C(a))) + z * lerch_phi(z, s, a + T(1)));
   }
   // Li_1(z) = -log(1 - z), Li_0(z) = z / (1 - z), Li_2(-1) = -pi^2 / 12
   for (const C& z : {C(T(0.5), T(0)), C(T(-0.5), T(0.75)), C(T(0.25), T(-0.5))})
   {
      check(lerch_polylog(C(T(1), T(0)), z), -std::log(T(1) - z));
      check(lerch_polylog(C(T(0), T(0)), z), z / (T(1) - z));
   }
   const T pi = boost::math::constants::pi<T>();
   check(lerch_polylog(C(T(2), T(0)), C(T(-1), T(0))), C(-pi * pi / 12, T(0)));
}

template <class T>
void test_errors()
{
   using C = std::complex<T>;
   const C s(T(2), T(0)), z(T(0.5), T(0.5));
   CHECK_THROW(lerch_phi(C(T(2), T(0)), s, T(1)), std::domain_error);
   CHECK_THROW(lerch_phi(z, s, T(0)), std::domain_error);
   CHECK_THROW(lerch_phi(z, s, T(-1.5)), std::domain_error);
   CHECK_THROW(lerch_phi(C(std::numeric_limits<T>::infinity(), T(0)), s, T(1)), std::domain_error);
   CHECK_THROW(lerch_polylog(s, C(T(1), T(0))), std::domain_error);
   CHECK_NAN(lerch_phi(z, s, T(-1), ignore_all()).real());
}

int main()
{
   test_table<float>("float", 105);
   test_complex_a_table<float>("float, complex a", 100);
   test_complex_a_interface<float>();
   test_table<double>("double", 110);
   test_complex_a_table<double>("double, complex a", 118);
   test_complex_a_interface<double>();
   test_promoted_float();
   test_float_regressions();
   test_euler_maclaurin<double>();
   test_large_s<double>();
   test_large_a_reduction<double>();
   test_contour_rounding_real_a<double>();
   test_large_a_returns<float>();
   test_large_a_returns<double>();
   test_float_large_a();
   test_identities<float>();
   test_identities<double>();
   test_errors<float>();
   test_errors<double>();
#if LDBL_MANT_DIG <= 64 || LDBL_MANT_DIG == 113
   test_table<long double>("long double", 110);
   test_complex_a_table<long double>("long double, complex a", 118);
   test_complex_a_interface<long double>();
   test_identities<long double>();
   test_errors<long double>();
   test_large_s<long double>();
   test_large_a_reduction<long double>();
   test_large_a_returns<long double>();
#endif
   test_multiprecision<boost::multiprecision::cpp_complex_quad>();
   test_complex_a_multiprecision<boost::multiprecision::cpp_complex_quad>(5, 20);
   test_multiprecision<boost::multiprecision::cpp_complex_50>();
   test_complex_a_multiprecision<boost::multiprecision::cpp_complex_50>(10, 10);
   test_multiprecision<boost::multiprecision::cpp_complex_100>();
   return boost::math::test::report_errors();
}

//  Copyright Salvatore Pennacchio 2026.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

// The Lerch transcendent and the polylogarithm for float, double and long double: a table of arb, identities and the errors of the policy.

#include "math_unit_test.hpp"
#include <cfloat>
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

#include "lerch_phi_data.ipp"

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
   test_table<double>("double", 105);
   test_promoted_float();
   test_float_regressions();
   test_euler_maclaurin<double>();
   test_large_s<double>();
   test_float_large_a();
   test_identities<float>();
   test_identities<double>();
   test_errors<float>();
   test_errors<double>();
#if LDBL_MANT_DIG <= 64 || LDBL_MANT_DIG == 113
   test_table<long double>("long double", 105);
   test_identities<long double>();
   test_errors<long double>();
   test_large_s<long double>();
#endif
   return boost::math::test::report_errors();
}

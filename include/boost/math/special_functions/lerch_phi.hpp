//  Copyright Salvatore Pennacchio 2026.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

// The Lerch transcendent Phi(z, s, a) = sum_{k >= 0} z^k (a + k)^(-s), for complex z and s and Re(a) > 0 (complex
// a, 17 December 2026: the selector tries direct, erdelyi, uniform_ml, mellin_barnes and inversion_general for it,
// checked against Arb - lerch_phi_native_complex_a_arb_result.txt and lerch_phi_native_complex_a_large_result.txt;
// only inversion (a = 1) is real-a by nature), and the polylogarithm Li_s(z) = z Phi(z, s, 1), in C++17, with no
// double-word arithmetic anywhere, following Boost.Math PR #1722 removing it from hurwitz_zeta.
//
// The engine (lerch_impl<C>, with lerch_mellin_barnes.hpp) is generic on the complex type C, with T = C::value_type: every
// tuned constant is the one found for double or is scaled with the epsilon of T (the default tolerance is 0.25 eps^0.6,
// 1.03e-10 for double), the nodes of the quadrature come from boost::math::quadrature::gauss<T, 64>, and the mathematical
// functions are called unqualified (found by argument-dependent lookup, so that cpp_complex_N works). Measured against Arb
// (lerch_phi_native_typed_result.txt): double, an x87 long double, and float (evaluated in double and rounded by lerch_phi<float>)
// on 360 points each, none above the tolerance; cpp_complex_50 on 36 points, none above, and cpp_complex_100 on 18, none above
// but mellin_barnes is not calibrated for it and refuses. The comments below describe the double version, where the
// numbers quoted were measured. A selector chooses between:
//
//   direct             the defining series, abs(z) < 1 (17 December 2026: raised from 0.72, an engineering       (plain double)
//                      limit, not this series's true convergence radius - see lp_direct below; complex a
//                      needed no change beyond the signature, (a+k)^(-s) was already std::complex)
//   erdelyi            an expansion in ln z, abs(z - 1) <= 0.45 and abs(a ln z) <= 2, with the        (plain double,
//                      native complex hurwitz_zeta, lgamma and digamma of #1722 for its coefficients   #1722's native
//                      (replacing this file's own double-word complex gamma and the old hz_zeta);      hurwitz_zeta)
//                      complex a needed no change beyond the signature either, for the same reason
//   uniform_ml         a uniform expansion for large a, abs(a) >= 250, abs(s) <= 0.25 abs(a) (from        (plain double)
//                      lerch_phi.hpp - this branch was already plain double, with its tail closed by
//                      an Euler-Maclaurin correction instead of a cruder truncated sum)
//   mellin_barnes      a Mellin-Barnes contour integral (lerch_mellin_barnes.hpp), replacing hasse_dd  (plain double)
//                      - complex a is supported, also for abs(z) > 1.05 (a guard there rested on a wrong
//                      mpmath reference and was removed after a C++ run against Arb)
//   inversion          the polylogarithm (a = 1) for abs(z) > 1, Li_s(z) from Li_s(1/z) and the        (plain double,
//                      native complex hurwitz_zeta and tgamma of a complex second argument              #1722's native
//                                                                                                       hurwitz_zeta
//                                                                                                       + complex_gamma)
//   inversion_general  Phi(z, s, a) for a != 1, abs(z) > 1 (lerch_inversion_general.py): reduces a to   (plain double,
//                      (0, 1] by the recurrence, then two mellin_barnes evaluations on abs(z) = 1 with  mellin_barnes +
//                      a complex second argument, times Gamma(1-s) (boost::math::lgamma of the complex   boost::math::lgamma)
//                      gamma functions of Boost) - mellin_barnes answers exactly this case (abs(z) = 1)
//
// What this file still lacks against lerch_phi.hpp: the polylogarithm branches vepstas and euler_maclaurin, both
// double-word (not yet rewritten in plain double here); erdelyi and the two inversion branches needed their own
// Re(s) < 0 corner too, not checked here beyond what the blind benchmark happens to sample.
//
// The Hurwitz zeta function, tgamma, lgamma and digamma of complex arguments are those of Boost.Math
// (hurwitz_zeta.hpp and complex_gamma.hpp, boostorg/math#1722), called through lp_hzeta, lp_tgamma, lp_lgamma and lp_digamma
// with a policy that returns NaN instead of throwing; there is no copy of them in this file. The constants pi and Euler's
// constant are those of boost::math::constants, and the nodes of the quadrature of lerch_mellin_barnes.hpp those of
// boost::math::quadrature::gauss<T, 64>. The header does not compile without Boost.Math.

#ifndef BOOST_MATH_SPECIAL_FUNCTIONS_LERCH_PHI_HPP
#define BOOST_MATH_SPECIAL_FUNCTIONS_LERCH_PHI_HPP

#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <type_traits>
#include <vector>

#include <boost/math/special_functions/detail/lerch_mellin_barnes.hpp>

#include <boost/math/constants/constants.hpp>
#include <boost/math/policies/error_handling.hpp>
#include <boost/math/policies/policy.hpp>
#include <boost/math/special_functions/complex_gamma.hpp>
#include <boost/math/special_functions/fpclassify.hpp>
#include <boost/math/special_functions/hurwitz_zeta.hpp>
#include <boost/math/tools/config.hpp>

BOOST_MATH_NAMESPACE_BEGIN namespace detail {

template <class C>
struct lp_result_t
{
   C value;
   typename C::value_type est;
   typename C::value_type kappa;
   int terms;
   int branch; // 0 none, 1 direct, 2 erdelyi, 3 mellin_barnes, 4 uniform_ml, 5 inversion, 6 inversion_general
   bool ok;
};

// The engine, for a real type T (float, double, or an x87 long double: see lerch_phi<T> below). Every tuned constant is
// either the one found for double, or scaled with the epsilon of T so that it is the same for double.
template <class C>
struct lerch_impl
{
   using cd = C;
   using T = typename C::value_type;
   using lp_result = lp_result_t<C>;
   // pi and Euler's constant to the precision of T (Boost.Math constants when Boost is there)
   static T lp_pi_f()
   {
      using std::abs; using std::ceil; using std::exp; using std::fabs; using std::floor; using std::isfinite; using std::lround; using std::log; using std::log1p; using std::pow; using std::round; using std::sin; using std::sqrt;
      return constants::pi<T>();
   }
   static T lp_euler_f()
   {
      using std::abs; using std::ceil; using std::exp; using std::fabs; using std::floor; using std::isfinite; using std::lround; using std::log; using std::log1p; using std::pow; using std::round; using std::sin; using std::sqrt;
      return constants::euler<T>();
   }
   static T lp_eps_f() { return std::numeric_limits<T>::epsilon(); }
   static T lp_stop_f() { return T(0.05) * std::numeric_limits<T>::epsilon(); } // stops a series: 1.1e-17 for double

   static lp_result lp_fail()
   {
      using std::abs; using std::ceil; using std::exp; using std::fabs; using std::floor; using std::isfinite; using std::lround; using std::log; using std::log1p; using std::pow; using std::round; using std::sin; using std::sqrt;
      return {cd(std::numeric_limits<T>::quiet_NaN(), std::numeric_limits<T>::quiet_NaN()), std::numeric_limits<T>::infinity(), std::numeric_limits<T>::infinity(), 0, 0, false};
   }

   // Boost's default policy throws (evaluation_error) when a function cannot converge, a pole is hit,
   // or a domain check fails, instead of returning NaN - this crashed test_lerch_phi_native_near_one.cpp partway
   // through its 18,648 points (17 December 2026: boost::math::hurwitz_zeta<T> threw "did not converge" on one
   // of them, killing the whole run after only 5,435 lines). All four calls below use an ignore_error policy
   // instead, as Nick Thompson's own reporting/accuracy tools do, plus a try/catch as a second line of defence (a
   // stray throw from anywhere else in these should become a failed branch here, not a crashed benchmark).
   using lp_policy = policies::policy<
       policies::evaluation_error<policies::ignore_error>,
       policies::domain_error<policies::ignore_error>,
       policies::pole_error<policies::ignore_error>,
       policies::overflow_error<policies::ignore_error>,
       policies::underflow_error<policies::ignore_error>>;

   static cd lp_nan() { return cd(std::numeric_limits<T>::quiet_NaN(), std::numeric_limits<T>::quiet_NaN()); }

   static cd lp_tgamma(cd z)
   {
      using std::abs; using std::ceil; using std::exp; using std::fabs; using std::floor; using std::isfinite; using std::lround; using std::log; using std::log1p; using std::pow; using std::round; using std::sin; using std::sqrt;
      try
      {
         return BOOST_MATH_NAMESPACE::tgamma(z, lp_policy());
      }
      catch (...)
      {
         return lp_nan();
      }
   }
   static cd lp_lgamma(cd z)
   {
      using std::abs; using std::ceil; using std::exp; using std::fabs; using std::floor; using std::isfinite; using std::lround; using std::log; using std::log1p; using std::pow; using std::round; using std::sin; using std::sqrt;
      try
      {
         return BOOST_MATH_NAMESPACE::lgamma(z, lp_policy());
      }
      catch (...)
      {
         return lp_nan();
      }
   }
   static cd lp_digamma(cd z)
   {
      using std::abs; using std::ceil; using std::exp; using std::fabs; using std::floor; using std::isfinite; using std::lround; using std::log; using std::log1p; using std::pow; using std::round; using std::sin; using std::sqrt;
      try
      {
         return BOOST_MATH_NAMESPACE::digamma(z, lp_policy());
      }
      catch (...)
      {
         return lp_nan();
      }
   }
   static cd lp_hzeta(cd s, cd a)
   {
      using std::abs; using std::ceil; using std::exp; using std::fabs; using std::floor; using std::isfinite; using std::lround; using std::log; using std::log1p; using std::pow; using std::round; using std::sin; using std::sqrt;
      try
      {
         return BOOST_MATH_NAMESPACE::hurwitz_zeta(s, a, lp_policy());
      }
      catch (...)
      {
         return lp_nan();
      }
   }

   // ---------------------------------------------------------------------------
   // direct: the defining series. lerch_phi.hpp tried this only for abs(z) <= 0.72 and 600 terms; the series itself
   // converges for any abs(z) < 1 (any s, a), just more slowly as abs(z) -> 1, so the limit was an engineering
   // choice, not a convergence radius. Checked (17 December 2026) on the near-|z|=1 map's hardest points, real z
   // close to 1 (where mellin_barnes refuses outright: arg(-z) = pi exactly there, margin = 0, for any real z > 0,
   // not just the true branch cut z >= 1): all converge, at machine precision, in at most ~1,650 terms (a
   // millisecond or less). The real branch cut (z real, z >= 1) is excluded earlier in lp_phi, unconditionally -
   // this does not change the convergence domain, only how many terms it costs to reach it.
   // ---------------------------------------------------------------------------
   static lp_result lp_direct(cd z, cd s, cd a)
   {
      using std::abs; using std::ceil; using std::exp; using std::fabs; using std::floor; using std::isfinite; using std::lround; using std::log; using std::log1p; using std::pow; using std::round; using std::sin; using std::sqrt;
      constexpr int max_k = 5000;
      cd total(T(0.0), T(0.0)), zk(T(1.0), T(0.0)), big(T(0.0), T(0.0));
      T abs_sum = 0;
      int streak = 0, k = 0;
      bool done = false;
      for (; k < max_k; ++k)
      {
         big = log(a + static_cast<T>(k));
         const cd term = zk * exp(-s * big);
         total += term;
         abs_sum += abs(term);
         if (k > static_cast<int>(abs(s)) + 5 && abs(term) <= lp_stop_f() * abs(total))
         {
            if (++streak >= 5)
            {
               done = true;
               break;
            }
         }
         else
         {
            streak = 0;
         }
         zk *= z;
      }
      if (!done || total == cd(T(0.0), T(0.0)))
      {
         return lp_fail();
      }
      const T kappa = abs_sum / abs(total);
      return {total, lp_eps_f() * kappa * (T(4.0) + abs(s) * abs(big) + (k + 1)), kappa, k + 1, 1, true};
   }

   // ---------------------------------------------------------------------------
   // erdelyi: an expansion in ln z, abs(z - 1) <= 0.45 and abs(a ln z) <= 2. Ported from lerch_phi.hpp's lp_erdelyi,
   // replacing its own T-word hz_zeta/hz_cgamma with lp_hzeta/lp_tgamma/lp_digamma above.
   // ---------------------------------------------------------------------------
   static lp_result lp_erdelyi(cd z, cd s, cd a)
   {
      using std::abs; using std::ceil; using std::exp; using std::fabs; using std::floor; using std::isfinite; using std::lround; using std::log; using std::log1p; using std::pow; using std::round; using std::sin; using std::sqrt;
      constexpr int max_k = 120;
      const cd ln_z = log(z);
      if (abs(a * ln_z) > T(2.0) || abs(z - T(1.0)) > T(0.45))
      {
         return lp_fail();
      }
      const cd neg_ln_z = -ln_z;
      const bool is_pos_int = abs(s.imag()) < T(64) * lp_eps_f() && s.real() >= T(1.0) && abs(s.real() - round(s.real())) < T(512) * lp_eps_f();
      const int m = is_pos_int ? static_cast<int>(lround(s.real())) : -1;
      cd total(T(0.0), T(0.0)), lnk(T(1.0), T(0.0));
      T abs_sum = 0;
      int k = 0;
      bool done = false;
      for (; k < max_k; ++k)
      {
         cd term;
         if (is_pos_int && k == m - 1)
         {
            T harmonic = 0;
            for (int j = 1; j < m; ++j)
            {
               harmonic += T(1.0) / j;
            }
            const cd psi = lp_digamma(a);
            term = lnk * (harmonic - lp_euler_f() - psi - log(neg_ln_z));
         }
         else
         {
            const cd zt = lp_hzeta(s - static_cast<T>(k), a);
            if (!isfinite(zt.real()) || !isfinite(zt.imag()))
            {
               return lp_fail();
            }
            term = zt * lnk;
         }
         total += term;
         abs_sum += abs(term);
         if (k > (std::max)(m + 8, 15) && abs(term) <= lp_stop_f() * abs(total))
         {
            done = true;
            break;
         }
         lnk *= ln_z / static_cast<T>(k + 1);
      }
      if (!done)
      {
         return lp_fail();
      }
      if (!is_pos_int)
      {
         const cd g = lp_tgamma(T(1.0) - s);
         if (!isfinite(g.real()) || !isfinite(g.imag()))
         {
            return lp_fail();
         }
         const cd gt = g * exp((s - T(1.0)) * log(neg_ln_z));
         total += gt;
         abs_sum += abs(gt);
      }
      if (total == cd(T(0.0), T(0.0)) || !isfinite(total.real()) || !isfinite(total.imag()))
      {
         return lp_fail();
      }
      const T kappa = abs_sum / abs(total);
      return {exp(-a * ln_z) * total, lp_eps_f() * kappa * (T(4.0) + (k + 1)), kappa, k + 1, 2, true};
   }

   // ---------------------------------------------------------------------------
   // uniform_ml: a uniform expansion for large a (abs(a) >= 250, abs(s) <= 0.25 abs(a)), with its tail closed by an
   // Euler-Maclaurin correction. From lerch_phi.hpp's lp_eulerian_scaled_ml and lp_uniform_ml - already plain T.
   // a is complex (Re a > 0) since 17 December 2026: the expansion is in powers of 1/a with mu = s/a, and every use of a
   // below is an analytic function of a. The domain is abs(a) >= 250, abs(s) <= 0.25 abs(a) (it was a >= 250 for real a).
   // ---------------------------------------------------------------------------
   static cd lp_eulerian_scaled_ml(int k, cd w, int jmax)
   {
      using std::abs; using std::ceil; using std::exp; using std::fabs; using std::floor; using std::isfinite; using std::lround; using std::log; using std::log1p; using std::pow; using std::round; using std::sin; using std::sqrt;
      const cd log_w = log(w), wm1 = w - T(1.0);
      const int n = k + 1;
      cd total = pow(wm1 / log_w, static_cast<T>(n));
      for (int j = 1; j <= jmax; ++j)
      {
         total += pow(wm1 / (log_w + cd(0, 2 * lp_pi_f() * j)), static_cast<T>(n));
         total += pow(wm1 / (log_w - cd(0, 2 * lp_pi_f() * j)), static_cast<T>(n));
      }
      const cd cn = pow(wm1, static_cast<T>(n));
      const T b2m[3] = {T(1) / 6 / 2, T(-1) / 30 / 24, T(1) / 42 / 720};
      for (int sg = 1; sg >= -1; sg -= 2)
      {
         const cd ti(0, sg * 2 * lp_pi_f());
         const cd u = log_w + ti * static_cast<T>(jmax);
         const cd upn = pow(u, static_cast<T>(-n));
         cd t = cn * pow(u, static_cast<T>(1 - n)) / (ti * static_cast<T>(n - 1)) - T(0.5) * cn * upn;
         T rising = n;
         cd tm = ti, um = upn / u;
         for (int m = 1; m <= 3; ++m)
         {
            t += b2m[m - 1] * cn * rising * tm * um;
            for (int q = 0; q < 2; ++q)
            {
               rising *= (n + 2 * m - 1 + q);
               tm *= ti;
               um /= u;
            }
         }
         total += t;
      }
      return total / w;
   }

   static lp_result lp_uniform_ml(cd z, cd s, cd a)
   {
      using std::abs; using std::ceil; using std::exp; using std::fabs; using std::floor; using std::isfinite; using std::lround; using std::log; using std::log1p; using std::pow; using std::round; using std::sin; using std::sqrt;
      constexpr int k_max = 40;
      if (!(a.real() > T(0.0)) || abs(a) < T(250.0) || abs(s) > T(0.25) * abs(a))
      {
         return lp_fail();
      }
      const cd mu = s / a, emu = exp(mu), w = emu / z, r = z / (emu - z);
      const cd pref = (emu / (emu - z)) * exp(-s * log(a));
      std::vector<cd> p = {T(1.0), T(0.0)};
      for (int k = 1; k < k_max; ++k)
      {
         p.push_back(static_cast<T>(k) * (p[k] + s * p[k - 1]));
      }
      cd total(T(1.0), T(0.0)), rk = r;
      int streak = 0, k = 2;
      bool done = false;
      for (; k < k_max; ++k)
      {
         rk *= r;
         const T sign = (k % 2 == 1) ? -T(1.0) : T(1.0);
         const cd term = sign * p[k] * (rk / pow(a, static_cast<T>(k))) * lp_eulerian_scaled_ml(k, w, 20);
         total += term;
         if (abs(term) <= lp_stop_f() * abs(total))
         {
            if (++streak >= 4)
            {
               done = true;
               break;
            }
         }
         else
         {
            streak = 0;
         }
      }
      if (!done)
      {
         return lp_fail();
      }
      return {pref * total, T(3e-11), T(1.0), k, 4, true};
   }

   // ---------------------------------------------------------------------------
   // mellin_barnes wrapper: branch 3, replacing hasse_dd. Complex a is supported by lerch_mellin_barnes itself (with
   // its own abs(z) <= 1.05 guard for complex a - see lerch_mellin_barnes.hpp).
   // ---------------------------------------------------------------------------
   static lp_result lp_mellin_barnes(cd z, cd s, cd a)
   {
      using std::abs; using std::ceil; using std::exp; using std::fabs; using std::floor; using std::isfinite; using std::lround; using std::log; using std::log1p; using std::pow; using std::round; using std::sin; using std::sqrt;
      const mb_result_t<C> r = lerch_mellin_barnes(z, s, a);
      if (!r.ok)
      {
         return lp_fail();
      }
      return {r.value, r.trunc_est + lp_eps_f() * r.kappa, r.kappa, 0, 3, true};
   }

   // ---------------------------------------------------------------------------
   // inversion: the polylogarithm (a = 1), abs(z) > 1, from Li_s(1/z) and the native Hurwitz zeta of a complex
   // second argument. Ported from lerch_phi.hpp's lp_inversion, replacing hz_zeta/hz_cgamma with lp_hzeta/lp_tgamma.
   // ---------------------------------------------------------------------------
   static lp_result lp_inversion(cd s, cd z, T tol)
   {
      using std::abs; using std::ceil; using std::exp; using std::fabs; using std::floor; using std::isfinite; using std::lround; using std::log; using std::log1p; using std::pow; using std::round; using std::sin; using std::sqrt;
      if (abs(z) <= T(1.0) || (z.imag() == T(0.0) && z.real() >= T(1.0)))
      {
         return lp_fail();
      }
      const cd zi = T(1.0) / z;
      const lp_result sub = lp_phi(zi, s, cd(T(1.0), T(0.0)), tol);
      if (!sub.ok)
      {
         return lp_fail();
      }
      const cd li_inv = zi * sub.value;
      const cd lz = log(-z);
      const cd ac = T(0.5) + lz / cd(T(0.0), 2 * lp_pi_f());
      const cd zt = lp_hzeta(T(1.0) - s, ac);
      if (!isfinite(zt.real()) || !isfinite(zt.imag()))
      {
         return lp_fail();
      }
      const cd g = lp_tgamma(s);
      if (g == cd(T(0.0), T(0.0)) || !isfinite(g.real()) || !isfinite(g.imag()))
      {
         return lp_fail();
      }
      const cd big_a = -exp(cd(0, lp_pi_f()) * s) * li_inv;
      const cd big_b = exp(s * log(cd(0, 2 * lp_pi_f()))) / g * zt;
      const cd total = big_a + big_b;
      if (total == cd(T(0.0), T(0.0)) || !isfinite(total.real()) || !isfinite(total.imag()))
      {
         return lp_fail();
      }
      const T kappa = (abs(big_a) + abs(big_b)) / abs(total);
      // the old hz_zeta returned its own error estimate (zt.error, used here before); boost::math::hurwitz_zeta does
      // not - it refuses (NaN) once its own estimate is above its internal 1e-10 tolerance, already checked above,
      // so 1e-10 here stands in for that bound rather than a tighter, point-specific estimate.
      const T est = lp_eps_f() * kappa * (T(6.0) + T(3.0) * abs(s)) + sub.est * abs(big_a) / abs(total) + tol * abs(big_b) / abs(total);
      return {total, est, kappa, sub.terms, 5, true};
   }

   // ---------------------------------------------------------------------------
   // inversion_general: Phi(z, s, a) for a != 1 (Re a > 0, complex since 17 December 2026), abs(z) > 1. Ported from lerch_inversion_general.py
   // (itself a port of lerch_inversion_check.py, verified against Arb there), using lp_mellin_barnes in place of
   // Arb/scipy for the two abs(z) = 1, complex-a-argument evaluations and lp_tgamma for Gamma(1 - s).
   // ---------------------------------------------------------------------------
   static lp_result lp_inversion_general(cd z, cd s, cd a, T tol)
   {
      using std::abs; using std::ceil; using std::exp; using std::fabs; using std::floor; using std::isfinite; using std::lround; using std::log; using std::log1p; using std::pow; using std::round; using std::sin; using std::sqrt;
      if (!(a.real() > T(0.0)) || !isfinite(a.imag()) || abs(z) <= T(1.0) || (z.imag() == T(0.0) && z.real() >= T(1.0)))
      {
         return lp_fail();
      }
      const cd inv_z = T(1.0) / z;
      cd shift_sub(T(0.0), T(0.0));
      T shift_abs = T(0.0);
      cd inv_z_pow(T(1.0), T(0.0));
      cd a_red = a;
      while (a_red.real() > T(1.0))
      {
         a_red -= T(1.0);
         inv_z_pow *= inv_z;
         const cd term = inv_z_pow * exp(-s * log(a_red));
         shift_sub += term;
         shift_abs += abs(term);
      }
      const cd ln_z = log(z);
      const cd one_minus_s = T(1.0) - s;
      if (abs(one_minus_s.imag()) < T(4096) * lp_eps_f() && one_minus_s.real() <= T(0.0) && abs(one_minus_s.real() - round(one_minus_s.real())) < T(4096) * lp_eps_f())
      {
         return lp_fail();
      }
      // pref = Gamma(1-s) / (2 pi)^(1-s) * z^(-a_red), combined in log space: computing Gamma(1-s) and (2 pi)^(1-s)
      // separately (as this did before 17 December 2026) can overflow or underflow either one on its own even when
      // their ratio is a perfectly ordinary number - found on 3 of the blind benchmark's large_a points (Re(s) up
      // to 99, a up to 330), where Gamma(1-s) and (2 pi)^(1-s) are both far outside T's range individually
      // (Re(1-s) down to -98), giving a confidently wrong answer (kappa and est both looked fine) instead of the
      // ~1e-211 to 1e-250 true value. lp_lgamma is exp(lgamma(z)) = tgamma(z) exactly (same magnitude and a
      // consistent phase - a multiple of 2 pi i in the log does not survive the exponential).
      const cd log_pref = lp_lgamma(one_minus_s) - one_minus_s * log(T(2.0) * lp_pi_f()) - a_red * ln_z;
      if (!isfinite(log_pref.real()) || !isfinite(log_pref.imag()))
      {
         return lp_fail();
      }
      const cd pref = exp(log_pref);
      const cd e_plus = exp(cd(0, 1) * lp_pi_f() * one_minus_s * T(0.5));
      const cd e_minus = exp(-cd(0, 1) * lp_pi_f() * one_minus_s * T(0.5));
      const cd z_m = exp(cd(0, -2) * lp_pi_f() * a_red);
      const cd z_p = exp(cd(0, 2) * lp_pi_f() * a_red);
      cd w1, w2, l1, l2, t1, t2;
      T sub_kappa = T(0.0), sub_est_a = T(0.0), sub_est_b = T(0.0);
      if (z.imag() >= 0)
      {
         w1 = ln_z / cd(0, 2 * lp_pi_f());
         w2 = T(1.0) - w1;
         const lp_result R1 = lp_mellin_barnes(z_m, one_minus_s, w1);
         const lp_result R2 = lp_mellin_barnes(z_p, one_minus_s, w2);
         if (!R1.ok || !R2.ok)
         {
            return lp_fail();
         }
         l1 = R1.value;
         l2 = R2.value;
         sub_kappa = std::max(R1.kappa, R2.kappa);
         sub_est_a = R1.est;
         sub_est_b = R2.est;
         t1 = pref * e_plus * l1;
         t2 = pref * e_minus * z_p * l2;
      }
      else
      {
         w1 = T(1.0) + ln_z / cd(0, 2 * lp_pi_f());
         w2 = T(1.0) - w1;
         const lp_result R1 = lp_mellin_barnes(z_m, one_minus_s, w1);
         const lp_result R2 = lp_mellin_barnes(z_p, one_minus_s, w2);
         if (!R1.ok || !R2.ok)
         {
            return lp_fail();
         }
         l1 = R1.value;
         l2 = R2.value;
         sub_kappa = std::max(R1.kappa, R2.kappa);
         sub_est_a = R1.est;
         sub_est_b = R2.est;
         t1 = pref * e_plus * z_m * l1;
         t2 = pref * e_minus * l2;
      }
      const cd phi_red = t1 + t2;
      const cd value = inv_z_pow * phi_red - shift_sub;
      // value itself must be checked before kappa: if an intermediate overflowed (seen 17 December 2026 on 3 of the
      // blind benchmark's large_a points, where a needs hundreds of reduction steps), abs(value) can be inf, making
      // tot_abs / abs(value) look like a small, finite (wrong) kappa instead of flagging the real problem.
      if (!isfinite(value.real()) || !isfinite(value.imag()))
      {
         return lp_fail();
      }
      const T tot_abs = abs(inv_z_pow) * (abs(t1) + abs(t2)) + shift_abs;
      const T kappa = abs(value) > T(0.0) ? tot_abs / abs(value) : std::numeric_limits<T>::infinity();
      if (!isfinite(kappa) || kappa > T(1e6))
      {
         return lp_fail();
      }
      // Complex a (17 December 2026): the formula holds (40 of 40 against Arb with Arb for the two sub-evaluations, worst
      // 1.5e-12), but there the two sub-evaluations are at abs(z_m) = exp(2 pi Im a) and its inverse, not on abs(z) = 1,
      // and the answer inherits their error times kappa. On two seeds of 300 points (a: Re in [0.15, 12], Im in [-3, 3],
      // Arb at 300 bits) every answer above 1e-10 had kappa > 30 or a sub-evaluation whose own kappa was above 7.7e4;
      // these two limits (30 and 1e4) were chosen on the first seed and gave 0 above 1e-10 on the second as well (158
      // answered, worst 1.9e-11). Real a keeps its own limit above, unchanged.
      const bool complex_a = a.imag() != T(0.0);
      if (complex_a && (kappa > T(30.0) || sub_kappa > T(1e4)))
      {
         return lp_fail();
      }
      // est: a flat lp_eps_f() * kappa * 8 (8 has no derivation - a round safety factor, not fit to data), and it does not
      // separately account for the error of the two lp_mellin_barnes evaluations above (R1.est, R2.est, dropped here)
      // the way lp_inversion's est does for its own sub-call. lerch_inversion_general.py itself returns no est at
      // all (just value and kappa); this is only what the lp_result struct needs for the selector's own tol
      // comparison, not yet checked against the blind benchmark for whether it is a safe bound - a gap to close.
      T est = lp_eps_f() * kappa * T(8.0);
      if (complex_a)
      {
         est += (abs(inv_z_pow) * (abs(t1) * sub_est_a + abs(t2) * sub_est_b)) / abs(value);
      }
      if (est > tol)
      {
         return lp_fail();
      }
      return {value, est, kappa, 0, 6, true};
   }

   // ---------------------------------------------------------------------------
   // the selector: Phi(z, s, a), Re(a) > 0. a complex (17 December 2026): direct and erdelyi generalize with no
   // change beyond their own signature (see their own comments above), and mellin_barnes already did; uniform_ml and
   // inversion_general were rewritten for a complex a (their own comments above) and are tried after them. inversion
   // (a = 1) is real by nature and is not tried for a complex a.
   // ---------------------------------------------------------------------------
   static lp_result lp_phi(cd z, cd s, cd a, T tol)
   {
      using std::abs; using std::ceil; using std::exp; using std::fabs; using std::floor; using std::isfinite; using std::lround; using std::log; using std::log1p; using std::pow; using std::round; using std::sin; using std::sqrt;
      if (!(a.real() > T(0.0)) || !isfinite(a.imag()) || !isfinite(z.real()) || !isfinite(z.imag()) || !isfinite(s.real()) || !isfinite(s.imag()))
      {
         return lp_fail();
      }
      if (z.imag() == T(0.0) && z.real() >= T(1.0))
      {
         return lp_fail();
      }
      if (z == cd(T(0.0), T(0.0)))
      {
         return {exp(-s * log(a)), lp_eps_f(), T(1.0), 1, 1, true};
      }
      lp_result best = lp_fail();
      const auto consider = [&](const lp_result& r) {
         if (r.ok && r.est < best.est)
         {
            best = r;
         }
         return r.ok && r.est <= tol;
      };
      if (a.imag() != T(0.0))
      {
         // uniform_ml (abs(a) >= 250) is tried before mellin_barnes, as for real a below: lp_uniform_ml takes a complex a since
         // 17 December 2026 (Python prototype against Arb at 800 bits: 235 of 235 answered, worst 6.2e-13).
         // direct generalizes to complex a with no change beyond its own signature (17 December 2026) - checked
         // clean against mpmath, 60/60, worst 7.3e-13.
         //
         // lp_erdelyi was extended the same way (signature only; it already used the PR's native complex
         // hurwitz_zeta, lgamma and digamma). It was held back for a few hours on 17 December 2026 because 4 of 60
         // points disagreed with mpmath.lerchphi - a reference error, mpmath is wrong for abs(z) > 1 with complex a;
         // checked against Arb in Python and in C++, see lerch_phi_native_complex_a_arb_result.txt.
         if (abs(z) < T(1.0) && consider(lp_direct(z, s, a)))
         {
            return best;
         }
         if (abs(z - T(1.0)) <= T(0.45) && abs(a * log(z)) <= T(2.0) && consider(lp_erdelyi(z, s, a)))
         {
            return best;
         }
         if (abs(a) >= T(250.0) && abs(s) <= T(0.25) * abs(a) && consider(lp_uniform_ml(z, s, a)))
         {
            return best;
         }
         if (consider(lp_mellin_barnes(z, s, a)))
         {
            return best;
         }
         if (abs(z) > T(1.0))
         {
            const lp_result invg = lp_inversion_general(z, s, a, tol);
            if (invg.ok && consider(invg))
            {
               return best;
            }
         }
         lp_result none = lp_fail();
         none.est = best.est;
         none.kappa = best.kappa;
         none.terms = best.terms;
         return none;
      }
      if (abs(z) < T(1.0) && consider(lp_direct(z, s, a.real())))
      {
         return best;
      }
      if (abs(z - T(1.0)) <= T(0.45) && abs(a.real() * log(z)) <= T(2.0) && consider(lp_erdelyi(z, s, a.real())))
      {
         return best;
      }
      // uniform_ml first when a >= 250: it is this branch's own tested ground (clean on the blind benchmark's
      // large_a domain, worst 6.66e-14), whereas mellin_barnes was never tested past a = 20 and was found wrong
      // there (17 December 2026: 9 of 388 large_a points above tol, worst 7.74e-8) - not just imprecise, outside
      // where its own kappa/nested-grid check can be trusted.
      if (a.real() >= T(250.0) && abs(s) <= T(0.25) * a.real() && consider(lp_uniform_ml(z, s, a)))
      {
         return best;
      }
      // no pre-filter here otherwise: lerch_mellin_barnes already refuses (NaN) outside the ranges it is checked
      // for, including its own abs(z) > 1.05 + a.imag() != 0 guard - letting it try for any abs(z) is what gives it
      // the abs(z) in [1.01, 3.0], real-a coverage already measured (58/60), not just abs(z) <= 1.05.
      if (consider(lp_mellin_barnes(z, s, a)))
      {
         return best;
      }
      if (abs(z) > T(1.0))
      {
         if (a.real() == T(1.0))
         {
            const lp_result inv = lp_inversion(s, z, tol);
            if (inv.ok && consider({inv.value / z, inv.est + lp_eps_f(), inv.kappa, inv.terms, inv.branch, true}))
            {
               return best;
            }
         }
         else
         {
            const lp_result invg = lp_inversion_general(z, s, a, tol);
            if (invg.ok && consider(invg))
            {
               return best;
            }
         }
      }
      lp_result none = lp_fail();
      none.est = best.est;
      none.kappa = best.kappa;
      none.terms = best.terms;
      return none;
   }

   static lp_result lp_polylog(cd s, cd z, T tol)
   {
      using std::abs; using std::ceil; using std::exp; using std::fabs; using std::floor; using std::isfinite; using std::lround; using std::log; using std::log1p; using std::pow; using std::round; using std::sin; using std::sqrt;
      lp_result r = lp_phi(z, s, cd(T(1.0), T(0.0)), tol);
      if (r.ok)
      {
         r.value *= z;
         return r;
      }
      const lp_result inv = lp_inversion(s, z, tol);
      if (inv.ok && inv.est <= tol)
      {
         return inv;
      }
      return r;
   }


};

inline const char* lp_branch_name(int b)
{
   using std::abs; using std::ceil; using std::exp; using std::fabs; using std::floor; using std::isfinite; using std::lround; using std::log; using std::log1p; using std::pow; using std::round; using std::sin; using std::sqrt;
   static const char* names[] = {"none", "direct", "erdelyi", "mellin_barnes", "uniform_ml", "inversion", "inversion_general"};
   return (b >= 0 && b <= 6) ? names[b] : "?";
}

// ---------------------------------------------------------------------------
// The working type: T itself, except that float is evaluated in double and the result is rounded to float: the branches estimate
// their error from epsilon times a cancellation index, which for float does not bound the error at large abs(s) (6 of 314
// answers were above the tolerance when float was computed in float, measured on 360 points).
// ---------------------------------------------------------------------------
template <class T>
struct lerch_working_type
{
   using type = typename std::conditional<(std::numeric_limits<T>::digits < 53), double, T>::type;
};

// The evaluation errors of the policy, for a point where no branch answers (3), or whose value is beyond the range of T (4, 5). The
// value that comes back with a policy that ignores the error is a NaN, or an infinity for an overflow.
template <class T, class Policy>
std::complex<T> lerch_raise(int status, const char* function, const Policy& pol)
{
   T bad = std::numeric_limits<T>::quiet_NaN();
   if (status == 4)
   {
      bad = policies::raise_overflow_error<T>(function, nullptr, pol);
   }
   else if (status == 5)
   {
      bad = policies::raise_underflow_error<T>(function, nullptr, pol);
   }
   else
   {
      // with a policy that ignores the error, raise_evaluation_error returns the value it is given: give it a NaN
      bad = policies::raise_evaluation_error<T>(function, "No branch of the evaluation reaches the tolerance, got %1%.", std::numeric_limits<T>::quiet_NaN(), pol);
   }
   return std::complex<T>(bad, bad);
}

// The domain of the function: finite arguments, Re(a) > 0, and z not a real number >= 1 (the branch cut). A domain error is raised and
// its value returned through *bad where the arguments are outside it; the function returns true when they are inside.
template <class T, class Policy>
bool lerch_domain(const std::complex<T>& z, const std::complex<T>& s, const T& a_re, const T& a_im, const char* function, const Policy& pol, std::complex<T>* bad)
{
   const auto domain = [&](const char* message, const T& value) {
      const T v = policies::raise_domain_error<T>(function, message, value, pol);
      *bad = std::complex<T>(v, v);
      return false;
   };
   if (!(BOOST_MATH_NAMESPACE::isfinite)(z.real()) || !(BOOST_MATH_NAMESPACE::isfinite)(z.imag()))
   {
      return domain("z must be finite, but got Re(z) = %1%.", z.real());
   }
   if (!(BOOST_MATH_NAMESPACE::isfinite)(s.real()) || !(BOOST_MATH_NAMESPACE::isfinite)(s.imag()))
   {
      return domain("s must be finite, but got Re(s) = %1%.", s.real());
   }
   if (!(BOOST_MATH_NAMESPACE::isfinite)(a_re) || !(BOOST_MATH_NAMESPACE::isfinite)(a_im) || !(a_re > T(0)))
   {
      return domain("Requires Re(a) > 0, but got Re(a) = %1%.", a_re);
   }
   if (z.imag() == T(0) && z.real() >= T(1))
   {
      return domain("z must not be a real number >= 1 (the branch cut of the function), but got z = %1%.", z.real());
   }
   return true;
}

// Phi(z, s, a) for a complex type with Re(a) > 0: the function of the pull request that takes a real a calls it with a zero imaginary
// part, and a later one will take a complex a through it. T is float, double or an x87 long double (more digits than that, and the
// Boost.Multiprecision types, are not measured: see the comments above); float is evaluated in double.
template <class T, class Policy>
std::complex<T> lerch_phi_c(const std::complex<T>& z, const std::complex<T>& s, const std::complex<T>& a, const Policy& pol)
{
   using E = typename lerch_working_type<T>::type;
   using CE = std::complex<E>;
   static_assert(std::is_floating_point<T>::value && std::numeric_limits<T>::digits <= 64, "boost::math::lerch_phi supports float, double and an x87 long double");
   constexpr const char* function = "boost::math::lerch_phi<%1%>(%1%, %1%, %1%)";
   std::complex<T> bad;
   if (!lerch_domain<T>(z, s, a.real(), a.imag(), function, pol, &bad))
   {
      return bad;
   }
   const lp_result_t<CE> r = lerch_impl<CE>::lp_phi(CE(static_cast<E>(z.real()), static_cast<E>(z.imag())), CE(static_cast<E>(s.real()), static_cast<E>(s.imag())),
                                                    CE(static_cast<E>(a.real()), static_cast<E>(a.imag())), lerch_default_tol<E>());
   if (!r.ok)
   {
      return lerch_raise<T>(3, function, pol);
   }
   const E m = abs(r.value);
   if (!(BOOST_MATH_NAMESPACE::isfinite)(m) || m > static_cast<E>((std::numeric_limits<T>::max)()))
   {
      return lerch_raise<T>(4, function, pol);
   }
   if (m != E(0) && m < static_cast<E>((std::numeric_limits<T>::min)()))
   {
      // not zero but below the smallest normal number of T (for float, 1e-38): a result of 1e-68 must not come back as 0
      return lerch_raise<T>(5, function, pol);
   }
   return std::complex<T>(static_cast<T>(r.value.real()), static_cast<T>(r.value.imag()));
}

// Li_s(z) = z Phi(z, s, 1)
template <class T, class Policy>
std::complex<T> lerch_polylog_c(const std::complex<T>& s, const std::complex<T>& z, const Policy& pol)
{
   using E = typename lerch_working_type<T>::type;
   using CE = std::complex<E>;
   static_assert(std::is_floating_point<T>::value && std::numeric_limits<T>::digits <= 64, "boost::math::lerch_polylog supports float, double and an x87 long double");
   constexpr const char* function = "boost::math::lerch_polylog<%1%>(%1%, %1%)";
   std::complex<T> bad;
   if (!lerch_domain<T>(z, s, T(1), T(0), function, pol, &bad))
   {
      return bad;
   }
   const lp_result_t<CE> r = lerch_impl<CE>::lp_polylog(CE(static_cast<E>(s.real()), static_cast<E>(s.imag())), CE(static_cast<E>(z.real()), static_cast<E>(z.imag())), lerch_default_tol<E>());
   if (!r.ok)
   {
      return lerch_raise<T>(3, function, pol);
   }
   const E m = abs(r.value);
   if (!(BOOST_MATH_NAMESPACE::isfinite)(m) || m > static_cast<E>((std::numeric_limits<T>::max)()))
   {
      return lerch_raise<T>(4, function, pol);
   }
   if (m != E(0) && m < static_cast<E>((std::numeric_limits<T>::min)()))
   {
      return lerch_raise<T>(5, function, pol);
   }
   return std::complex<T>(static_cast<T>(r.value.real()), static_cast<T>(r.value.imag()));
}

} // namespace detail

// ---------------------------------------------------------------------------
// The Lerch transcendent Phi(z, s, a) = sum_{k >= 0} z^k (a + k)^(-s) for complex z and s and a real a > 0 (the function continued
// analytically off the unit disc, with the branch cut on the real z >= 1), and the polylogarithm Li_s(z) = z Phi(z, s, 1). T is float,
// double or long double. The errors are those of the policy: a domain error for z or s that are not finite, a <= 0 and z a real number
// >= 1; an evaluation error where no method of the function reaches its tolerance (0.25 eps^0.6, 1.0e-10 for double; the points that
// are refused are listed in the documentation of the project); an overflow or underflow error where the value is beyond the range of T.
// ---------------------------------------------------------------------------
BOOST_MATH_EXPORT template <class T, class Policy>
std::complex<T> lerch_phi(const std::complex<T>& z, const std::complex<T>& s, const T& a, const Policy& pol)
{
   return detail::lerch_phi_c(z, s, std::complex<T>(a, T(0)), pol);
}

BOOST_MATH_EXPORT template <class T>
std::complex<T> lerch_phi(const std::complex<T>& z, const std::complex<T>& s, const T& a)
{
   return lerch_phi(z, s, a, policies::policy<>());
}

BOOST_MATH_EXPORT template <class T, class Policy>
std::complex<T> lerch_polylog(const std::complex<T>& s, const std::complex<T>& z, const Policy& pol)
{
   return detail::lerch_polylog_c(s, z, pol);
}

BOOST_MATH_EXPORT template <class T>
std::complex<T> lerch_polylog(const std::complex<T>& s, const std::complex<T>& z)
{
   return lerch_polylog(s, z, policies::policy<>());
}

BOOST_MATH_NAMESPACE_END

#endif

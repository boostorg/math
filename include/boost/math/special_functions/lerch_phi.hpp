//  Copyright Salvatore Pennacchio 2026.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

// The Lerch transcendent Phi(z, s, a) = sum_{k >= 0} z^k (a + k)^(-s), continued analytically off the unit disc, and the
// polylogarithm Li_s(z) = z Phi(z, s, 1), in C++17, in the arithmetic of the type itself (NIST DLMF 25.14.1 and 25.14.3,
// https://dlmf.nist.gov/25.14). A selector chooses between:
//
//    direct              the defining series, abs(z) < 1
//    erdelyi             the expansion in ln z with Hurwitz zeta coefficients, abs(z - 1) <= 0.45 and abs(a ln z) <= 2
//                        (Erdelyi et al., Higher Transcendental Functions, vol. 1, 1953, section 1.11)
//    uniform_ml          a uniform expansion for large a, abs(a) >= 250 and abs(s) <= 0.25 abs(a), with an
//                        Euler-Maclaurin correction of its tail
//    mellin_barnes       a contour integral (DLMF 25.14.8, detail/lerch_mellin_barnes.hpp)
//    inversion           the polylogarithm for abs(z) > 1, from Li_s(1/z) and the Hurwitz zeta function
//    inversion_general   Phi for a != 1 and abs(z) > 1: a is reduced to 0 < Re(a) <= 1 by the recurrence (DLMF 25.14.4), then
//                        two contour integrals with arguments on the unit circle (for real a) are multiplied by Gamma(1 - s),
//                        Lerch's transformation formula (DLMF 25.14.7)
//    euler_maclaurin     after the above, for abs(z) <= 6, abs(s) <= 60 and 0.1 <= a <= 30 (Navas-Palencia, arXiv:2302.05928,
//                        Proposition 2.1)
//    truncated           tried last for Re s > 1: the series up to where the integral representation (DLMF 25.14.5) bounds its remainder
//                        below the tolerance
//    reflection          tried last for Re s < -0.5, not in float: Lerch's transformation formula (Erdelyi et al., section 1.11,
//                        equation (7); DLMF 25.14.7), with Phi at 1 - s summed by its series
//
// Each branch returns a value with an estimate of its relative error, or refuses. A value is returned only when the estimate is
// within the tolerance, 0.25 eps^0.6 (1.0e-10 for double).

#ifndef BOOST_MATH_SPECIAL_FUNCTIONS_LERCH_PHI_HPP
#define BOOST_MATH_SPECIAL_FUNCTIONS_LERCH_PHI_HPP

#ifndef BOOST_MATH_BUILD_MODULE
#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <type_traits>
#include <vector>
#endif

#include <boost/math/special_functions/detail/lerch_mellin_barnes.hpp>

#include <boost/math/constants/constants.hpp>
#include <boost/math/policies/error_handling.hpp>
#include <boost/math/policies/policy.hpp>
#include <boost/math/special_functions/bernoulli.hpp>
#include <boost/math/special_functions/complex_gamma.hpp>
#include <boost/math/special_functions/factorials.hpp>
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
   int branch; // 0 none, 1 direct, 2 erdelyi, 3 mellin_barnes, 4 uniform_ml, 5 inversion, 6 inversion_general,
               // 7 euler_maclaurin, 8 truncated, 9 reflection
   bool ok;
};

// The engine, for a real type T (float, double, or an x87 or quadruple long double: see lerch_phi<T> below). Every tuned constant is
// either the one found for double, or scaled with the epsilon of T so that it is the same for double.
template <class C, class Policy = policies::policy<>>
struct lerch_impl
{
   using cd = C;
   using T = typename C::value_type;
   using lp_result = lp_result_t<C>;
   // pi and Euler's constant to the precision of T
   static T lp_pi_f()
   {
      BOOST_MATH_STD_USING using std::log1p; using std::lround; using std::round;
      return constants::pi<T>();
   }
   static T lp_euler_f()
   {
      BOOST_MATH_STD_USING using std::log1p; using std::lround; using std::round;
      return constants::euler<T>();
   }
   static T lp_eps_f() { return std::numeric_limits<T>::epsilon(); }
   static T lp_stop_f() { return T(0.05) * std::numeric_limits<T>::epsilon(); } // stops a series: 1.1e-17 for double

   static lp_result lp_fail()
   {
      BOOST_MATH_STD_USING using std::log1p; using std::lround; using std::round;
      return {cd(std::numeric_limits<T>::quiet_NaN(), std::numeric_limits<T>::quiet_NaN()), std::numeric_limits<T>::infinity(), std::numeric_limits<T>::infinity(), 0, 0, false};
   }

   // The functions of Boost.Math are called with the policy of the caller, with the errors ignored (a failure gives a NaN and the
   // branch refuses) and no promotion: the type of the evaluation was already chosen.
   using lp_policy = typename policies::normalise<
       Policy,
       policies::evaluation_error<policies::ignore_error>,
       policies::domain_error<policies::ignore_error>,
       policies::pole_error<policies::ignore_error>,
       policies::overflow_error<policies::ignore_error>,
       policies::underflow_error<policies::ignore_error>,
       policies::rounding_error<policies::ignore_error>,
       policies::indeterminate_result_error<policies::ignore_error>,
       policies::promote_float<false>,
       policies::promote_double<false>>::type;

   // ln z with a relatively accurate real part near abs(z) = 1, where log(abs(z)) is not: ln z is raised to the power s - 1 and
   // is small near z = 1.
   static cd lp_log(cd z)
   {
      BOOST_MATH_STD_USING using std::log1p;
      const T x = z.real(), y = z.imag();
      return abs(z) < T(2) ? cd(T(0.5) * log1p((x - T(1)) * (x + T(1)) + y * y), atan2(y, x)) : log(z);
   }

   static cd lp_nan() { return cd(std::numeric_limits<T>::quiet_NaN(), std::numeric_limits<T>::quiet_NaN()); }

   static cd lp_tgamma(cd z)
   {
      BOOST_MATH_STD_USING using std::log1p; using std::lround; using std::round;
      return BOOST_MATH_NAMESPACE::tgamma(z, lp_policy());
   }
   static cd lp_lgamma(cd z)
   {
      BOOST_MATH_STD_USING using std::log1p; using std::lround; using std::round;
      return BOOST_MATH_NAMESPACE::lgamma(z, lp_policy());
   }
   static cd lp_digamma(cd z)
   {
      BOOST_MATH_STD_USING using std::log1p; using std::lround; using std::round;
      return BOOST_MATH_NAMESPACE::digamma(z, lp_policy());
   }
   static cd lp_hzeta(cd s, cd a)
   {
      BOOST_MATH_STD_USING using std::log1p; using std::lround; using std::round;
      return BOOST_MATH_NAMESPACE::hurwitz_zeta(s, a, lp_policy());
   }

   // ---------------------------------------------------------------------------
   // direct: the defining series. It converges for every abs(z) < 1, more slowly as abs(z) -> 1.
   // ---------------------------------------------------------------------------
   static lp_result lp_direct(cd z, cd s, cd a)
   {
      BOOST_MATH_STD_USING using std::log1p; using std::lround; using std::round;
      const int max_k = 5000 * lerch_limit_scale<T>();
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
   // erdelyi: the expansion in ln z, for abs(z - 1) <= 0.45 and abs(a ln z) <= 2.
   // ---------------------------------------------------------------------------
   static lp_result lp_erdelyi(cd z, cd s, cd a)
   {
      BOOST_MATH_STD_USING using std::log1p; using std::lround; using std::round;
      const int max_k = 120 * lerch_limit_scale<T>();
      const cd ln_z = lp_log(z);
      if (!(abs(ln_z) < T(6.2)))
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
            if (!(BOOST_MATH_NAMESPACE::isfinite)(zt.real()) || !(BOOST_MATH_NAMESPACE::isfinite)(zt.imag()))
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
         if (!(BOOST_MATH_NAMESPACE::isfinite)(g.real()) || !(BOOST_MATH_NAMESPACE::isfinite)(g.imag()))
         {
            return lp_fail();
         }
         const cd gt = g * exp((s - T(1.0)) * log(neg_ln_z));
         total += gt;
         abs_sum += abs(gt);
      }
      if (total == cd(T(0.0), T(0.0)) || !(BOOST_MATH_NAMESPACE::isfinite)(total.real()) || !(BOOST_MATH_NAMESPACE::isfinite)(total.imag()))
      {
         return lp_fail();
      }
      const T kappa = abs_sum / abs(total);
      return {exp(-a * ln_z) * total, lp_eps_f() * kappa * (T(4.0) + (k + 1)), kappa, k + 1, 2, true};
   }

   // ---------------------------------------------------------------------------
   // uniform_ml: a uniform expansion in powers of 1/a with mu = s/a, its tail closed by an Euler-Maclaurin correction, for
   // abs(a) >= 250 and abs(s) <= 0.25 abs(a).
   // ---------------------------------------------------------------------------
   static cd lp_eulerian_scaled_ml(int k, cd w, int jmax)
   {
      BOOST_MATH_STD_USING using std::log1p; using std::lround; using std::round;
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
      BOOST_MATH_STD_USING using std::log1p; using std::lround; using std::round;
      constexpr int k_max = 40;
      // its error is limited to about 3e-11: below that tolerance its value would be computed and then discarded
      if (!(a.real() > T(0.0)) || abs(a) < T(250.0) || abs(s) > T(0.25) * abs(a) || lerch_default_tol<T>() < T(3e-11))
      {
         return lp_fail();
      }
      const cd mu = s / a, emu = exp(mu), w = emu / z, r = z / (emu - z);
      const cd pref = (emu / (emu - z)) * exp(-s * log(a));
      // q_k = p_k / a^k, with p_(k+1) = k (p_k + s p_(k-1)): p_k and a^k alone overflow in single precision, and the terms
      // then vanish, which looks like convergence
      std::vector<cd> q = {T(1.0), T(0.0)};
      for (int k = 1; k < k_max; ++k)
      {
         q.push_back(static_cast<T>(k) * (q[k] + s * q[k - 1] / a) / a);
      }
      cd total(T(1.0), T(0.0)), rk = r;
      int streak = 0, k = 2;
      bool done = false;
      for (; k < k_max; ++k)
      {
         rk *= r;
         const T sign = (k % 2 == 1) ? -T(1.0) : T(1.0);
         const cd term = sign * q[k] * rk * lp_eulerian_scaled_ml(k, w, 20);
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
      if (!done || !(BOOST_MATH_NAMESPACE::isfinite)(total.real()) || !(BOOST_MATH_NAMESPACE::isfinite)(total.imag()))
      {
         return lp_fail();
      }
      return {pref * total, T(3e-11), T(1.0), k, 4, true};
   }

   // ---------------------------------------------------------------------------
   // mellin_barnes: the contour integral of detail/lerch_mellin_barnes.hpp.
   // ---------------------------------------------------------------------------
   static lp_result lp_mellin_barnes(cd z, cd s, cd a, bool shift_small_a = false)
   {
      BOOST_MATH_STD_USING using std::log1p; using std::lround; using std::round;
      const mb_result_t<C> r = lerch_mellin_barnes(z, s, a, shift_small_a);
      if (!r.ok)
      {
         return lp_fail();
      }
      // in single precision the error of the integral reaches 33 times this estimate (measured on 4 samples, 39 answers above the tolerance); 16 leaves none above it
      // for a complex a (shift_small_a), in the other precisions, up to 2.9 times the tolerance was measured on 15000 answers, with or without the
      // shift of a small Re a; 16 leaves none on 8 samples
      // for a real a the rounding of the exponentials of the integrand gives up to a few times eps * kappa (12 answers above the tolerance
      // on a grid of 51200 points, s = -12 + 4i); 4 leaves none
      const bool wide = std::numeric_limits<T>::digits <= 24 || shift_small_a;
      const T margin = wide ? T(16.0) : T(1.0);
      return {r.value, margin * r.trunc_est + (wide ? T(16.0) : T(4.0)) * lp_eps_f() * r.kappa, r.kappa, 0, 3, true};
   }

   // ---------------------------------------------------------------------------
   // inversion: the polylogarithm (a = 1) for abs(z) > 1, from Li_s(1/z) and the Hurwitz zeta of a complex second argument.
   // ---------------------------------------------------------------------------
   static lp_result lp_inversion(cd s, cd z, T tol)
   {
      BOOST_MATH_STD_USING using std::log1p; using std::lround; using std::round;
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
      if (!(BOOST_MATH_NAMESPACE::isfinite)(zt.real()) || !(BOOST_MATH_NAMESPACE::isfinite)(zt.imag()))
      {
         return lp_fail();
      }
      const cd g = lp_tgamma(s);
      if (g == cd(T(0.0), T(0.0)) || !(BOOST_MATH_NAMESPACE::isfinite)(g.real()) || !(BOOST_MATH_NAMESPACE::isfinite)(g.imag()))
      {
         return lp_fail();
      }
      const cd big_a = -exp(cd(0, lp_pi_f()) * s) * li_inv;
      const cd big_b = exp(s * log(cd(0, 2 * lp_pi_f()))) / g * zt;
      const cd total = big_a + big_b;
      if (total == cd(T(0.0), T(0.0)) || !(BOOST_MATH_NAMESPACE::isfinite)(total.real()) || !(BOOST_MATH_NAMESPACE::isfinite)(total.imag()))
      {
         return lp_fail();
      }
      const T kappa = (abs(big_a) + abs(big_b)) / abs(total);
      // hurwitz_zeta returns a value only when its own estimate is within 1e-10, so that 1e-10 is used here as the bound.
      const T est = lp_eps_f() * kappa * (T(6.0) + T(3.0) * abs(s)) + sub.est * abs(big_a) / abs(total) + tol * abs(big_b) / abs(total);
      return {total, est, kappa, sub.terms, 5, true};
   }

   // ---------------------------------------------------------------------------
   // inversion_general: Phi(z, s, a) for abs(z) > 1, from two contour integrals and Gamma(1 - s).
   // ---------------------------------------------------------------------------
   static lp_result lp_inversion_general(cd z, cd s, cd a, T tol)
   {
      BOOST_MATH_STD_USING using std::log1p; using std::lround; using std::round;
      if (!(a.real() > T(0.0)) || !(BOOST_MATH_NAMESPACE::isfinite)(a.imag()) || abs(z) <= T(1.0) || (z.imag() == T(0.0) && z.real() >= T(1.0)))
      {
         return lp_fail();
      }
      const cd inv_z = T(1.0) / z;
      cd shift_sub(T(0.0), T(0.0));
      T shift_abs = T(0.0);
      cd inv_z_pow(T(1.0), T(0.0));
      cd a_red = a;
      {
         // The recurrence Phi(z, s, a) = a^(-s) + z Phi(z, s, a + 1) brings Re(a) into (0, 1] in n steps, each with a term z^(-k) (a - k)^(-s),
         // and n is about Re(a). For a real a the factor (a - k)^(-Re s) is monotone in k, so its largest value is at one of the two ends of
         // the range: the steps are stopped when what is left of the sum is below 2^-30 of the rounding error of the sum. For a complex a
         // the steps are not stopped early. More than max_reduction steps are refused.
         constexpr long long max_reduction = 1LL << 20;
         const T n_steps = a.real() > T(1.0) ? ceil(a.real() - T(1.0)) : T(0.0);
         const T rho = abs(inv_z);
         T tail_scale = T(0.0);
         if (a.imag() == T(0.0) && n_steps > T(0.0))
         {
            const T a_end = a.real() - n_steps;
            tail_scale = rho / (T(1.0) - rho) * (std::max)(exp(-s.real() * log(a_end)), exp(-s.real() * log(a.real())));
            if (!(BOOST_MATH_NAMESPACE::isfinite)(tail_scale))
            {
               tail_scale = T(0.0);
            }
         }
         const T small = std::numeric_limits<T>::epsilon() / T(1073741824.0);
         for (long long k = 0; static_cast<T>(k) < n_steps; ++k)
         {
            if (k >= max_reduction)
            {
               return lp_fail();
            }
            a_red -= T(1.0);
            inv_z_pow *= inv_z;
            const cd term = inv_z_pow * exp(-s * log(a_red));
            shift_sub += term;
            shift_abs += abs(term);
            if (tail_scale > T(0.0) && abs(inv_z_pow) * tail_scale <= small * shift_abs)
            {
               a_red = cd(a.real() - n_steps, a.imag());
               // the main term has the factor z^(-n_steps), and not the power reached by the steps made so far
               inv_z_pow = exp(-n_steps * lp_log(z));
               break;
            }
         }
      }
      const cd ln_z = lp_log(z);
      const cd one_minus_s = T(1.0) - s;
      if (abs(one_minus_s.imag()) < T(4096) * lp_eps_f() && one_minus_s.real() <= T(0.0) && abs(one_minus_s.real() - round(one_minus_s.real())) < T(4096) * lp_eps_f())
      {
         return lp_fail();
      }
      // pref = Gamma(1 - s) / (2 pi)^(1 - s) * z^(-a_red) is formed in log space: the factors can overflow or underflow on their
      // own when the product is an ordinary number.
      const cd log_pref = lp_lgamma(one_minus_s) - one_minus_s * log(T(2.0) * lp_pi_f()) - a_red * ln_z;
      if (!(BOOST_MATH_NAMESPACE::isfinite)(log_pref.real()) || !(BOOST_MATH_NAMESPACE::isfinite)(log_pref.imag()))
      {
         return lp_fail();
      }
      const cd pref = exp(log_pref);
      const cd e_plus = exp(cd(0, 1) * lp_pi_f() * one_minus_s * T(0.5));
      const cd e_minus = exp(-cd(0, 1) * lp_pi_f() * one_minus_s * T(0.5));
      const cd z_m = exp(cd(0, -2) * lp_pi_f() * a_red);
      const cd z_p = exp(cd(0, 2) * lp_pi_f() * a_red);
      cd w1, w2, l1, l2, t1, t2;
      T sub_kappa = T(0.0), sub_est_a = T(0.0), sub_est_b = T(0.0), kappa_a = T(0.0), kappa_b = T(0.0);
      // For a real a, one of the two arguments has a real part near 0 when z is near the cut, and the contour integral has its
      // singularity next to the path: Phi(z, s, w) = w^(-s) + z Phi(z, s, w + 1) moves it away. In single precision the
      // integral does this itself.
      const auto integral = [&](cd u, cd t, cd w) {
         if (std::numeric_limits<T>::digits <= 24 || a.imag() != T(0.0) || !(w.real() < T(0.5)))
         {
            return lp_mellin_barnes(u, t, w, a.imag() != T(0.0));
         }
         lp_result r = lp_mellin_barnes(u, t, w + T(1.0));
         if (r.ok)
         {
            const cd head = exp(-t * log(w)), value = head + u * r.value;
            r.kappa = (abs(head) + abs(r.value) * r.kappa) / abs(value);
            r.value = value;
         }
         return r;
      };
      if (z.imag() >= 0)
      {
         w1 = ln_z / cd(0, 2 * lp_pi_f());
         w2 = T(1.0) - w1;
         const lp_result R1 = integral(z_m, one_minus_s, w1);
         const lp_result R2 = integral(z_p, one_minus_s, w2);
         if (!R1.ok || !R2.ok)
         {
            return lp_fail();
         }
         l1 = R1.value;
         l2 = R2.value;
         sub_kappa = std::max(R1.kappa, R2.kappa);
         kappa_a = R1.kappa;
         kappa_b = R2.kappa;
         sub_est_a = R1.est;
         sub_est_b = R2.est;
         t1 = pref * e_plus * l1;
         t2 = pref * e_minus * z_p * l2;
      }
      else
      {
         w1 = T(1.0) + ln_z / cd(0, 2 * lp_pi_f());
         w2 = T(1.0) - w1;
         const lp_result R1 = integral(z_m, one_minus_s, w1);
         const lp_result R2 = integral(z_p, one_minus_s, w2);
         if (!R1.ok || !R2.ok)
         {
            return lp_fail();
         }
         l1 = R1.value;
         l2 = R2.value;
         sub_kappa = std::max(R1.kappa, R2.kappa);
         kappa_a = R1.kappa;
         kappa_b = R2.kappa;
         sub_est_a = R1.est;
         sub_est_b = R2.est;
         t1 = pref * e_plus * z_m * l1;
         t2 = pref * e_minus * l2;
      }
      const cd phi_red = t1 + t2;
      const cd value = inv_z_pow * phi_red - shift_sub;
      // The value is checked before kappa: after an overflow abs(value) is infinite and kappa would look small.
      if (!(BOOST_MATH_NAMESPACE::isfinite)(value.real()) || !(BOOST_MATH_NAMESPACE::isfinite)(value.imag()))
      {
         return lp_fail();
      }
      const T tot_abs = abs(inv_z_pow) * (abs(t1) + abs(t2)) + shift_abs;
      const T kappa = abs(value) > T(0.0) ? tot_abs / abs(value) : std::numeric_limits<T>::infinity();
      if (!(BOOST_MATH_NAMESPACE::isfinite)(kappa) || kappa > T(1e6))
      {
         return lp_fail();
      }
      // For complex a the two integrals are at abs(z_m) = exp(2 pi Im a) and its inverse, off the unit circle, and the result
      // inherits their error times kappa: the limits kappa <= 30 and sub-call kappa <= 1e4 were set by measurement.
      const bool complex_a = a.imag() != T(0.0);
      if (complex_a && (kappa > T(30.0) || sub_kappa > T(1e4)))
      {
         return lp_fail();
      }
      // The estimate is a multiple of epsilon times the cancellation index, in which each of the two integrals counts with its
      // own one; the factor 32 is the measured safety margin.
      T est = lp_eps_f() * T(32.0) * (abs(inv_z_pow) * (abs(t1) * kappa_a + abs(t2) * kappa_b) + shift_abs) / abs(value);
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
   // euler_maclaurin: Navas-Palencia, arXiv:2302.05928, Proposition 2.1, for abs(ln z) < 2 pi. With w = a + N,
   //   Phi = sum_{k<N} z^k (a+k)^(-s) + (-ln z)^(s-1) z^(-a) Gamma(1-s, -w ln z)
   //         + z^N w^(-s) (1/2 + sum_k B_2k/(2k)! U(-2k+1, 2-2k-s, -w ln z) w^(1-2k)).
   // Tried last. The region abs(z) <= 6, abs(s) <= 60, 0.1 <= Re a <= 30, abs(Im a) <= 30 is the measured one.
   // ---------------------------------------------------------------------------

   // Gamma(a, x) by the series of the lower function or by Legendre's continued fraction; kappa of the subtraction.
   static bool lp_gamma_upper(cd a, cd x, cd& out, T& kappa)
   {
      BOOST_MATH_STD_USING
      const int max_k = 500 * lerch_limit_scale<T>();
      const T eps = lp_eps_f();
      const cd pref = exp(a * log(x) - x);
      // Near the negative real axis the continued fraction settles on the value of another sheet, off by
      // Gamma(a) (1 - exp(+-2 pi i a)): the series is used there, and kappa refuses it when it cancels.
      if (abs(x) < abs(a) + T(1) || (x.real() < 0 && abs(x.imag()) < -x.real()))
      {
         cd term = cd(T(1)) / a, total = term;
         T abs_sum = abs(term);
         int k = 1;
         for (; k <= max_k; ++k)
         {
            term *= x / (a + T(k));
            total += term;
            abs_sum += abs(term);
            if (abs(term) <= eps * abs(total))
            {
               break;
            }
         }
         const cd full = lp_tgamma(a);
         out = full - pref * total;
         kappa = (abs(full) * T(4) + abs(pref) * abs_sum) / abs(out);
         return k <= max_k && (BOOST_MATH_NAMESPACE::isfinite)(kappa);
      }
      const T tiny = (std::numeric_limits<T>::min)() * T(100);
      cd b = x - a + T(1), c = cd(T(1) / tiny), d = cd(T(1)) / b, h = d;
      int i = 1;
      for (; i <= max_k; ++i)
      {
         const cd an = T(i) * (a - T(i));
         b += T(2);
         d = an * d + b;
         if (abs(d) < tiny)
         {
            d = cd(tiny);
         }
         c = b + an / c;
         if (abs(c) < tiny)
         {
            c = cd(tiny);
         }
         d = cd(T(1)) / d;
         const cd del = d * c;
         h *= del;
         if (abs(del - T(1)) <= T(2) * eps)
         {
            break;
         }
      }
      out = pref * h;
      kappa = 1;
      return i <= max_k && (BOOST_MATH_NAMESPACE::isfinite)(out.real()) && (BOOST_MATH_NAMESPACE::isfinite)(out.imag());
   }

   // The value with N terms summed: true when two corrections in a row and the estimate reach the tolerance.
   static bool lp_euler_maclaurin_n(cd z, cd s, cd a, cd ln_z, int N, T tol, lp_result& out)
   {
      BOOST_MATH_STD_USING
      // B_2k / (2k)! is formed in double for float, where (2k)! overflows
      using W = typename std::conditional<(std::numeric_limits<T>::digits < 53), double, T>::type;
      constexpr int max_j = 20;
      const T eps = lp_eps_f();
      cd head(T(0)), zk(T(1));
      T abs_sum = 0;
      for (int k = 0; k < N; ++k)
      {
         const cd term = zk * (a.imag() == T(0.0) ? cd(exp(-s * log(a.real() + T(k)))) : cd(exp(-s * log(a + T(k)))));
         head += term;
         abs_sum += abs(term);
         zk *= z;
      }
      const cd w = a + T(N);
      cd g;
      T gk = 1;
      if (!lp_gamma_upper(cd(T(1)) - s, -w * ln_z, g, gk))
      {
         return false;
      }
      // For complex a the argument of -w ln z can pass pi: Gamma(alpha, x e^(2 pi i m)) = e^(2 pi i m alpha) Gamma(alpha, x)
      // + (1 - e^(2 pi i m alpha)) Gamma(alpha) takes the principal value back to the sheet of the integral
      if (a.imag() != T(0.0))
      {
         const T angle = arg(w) + arg(-ln_z);
         if (fabs(angle) > lp_pi_f())
         {
            const cd alpha = cd(T(1)) - s;
            const cd turn = exp(cd(T(0), angle > T(0) ? T(2) * lp_pi_f() : T(-2) * lp_pi_f()) * alpha);
            const cd rest = (cd(T(1)) - turn) * lp_tgamma(alpha);
            const cd moved = turn * g + rest;
            gk = (abs(turn * g) * (std::max)(T(1), gk) + abs(rest) * T(4)) / abs(moved);
            g = moved;
         }
      }
      const cd integral = exp((s - T(1)) * log(-ln_z) - a * ln_z) * g;
      abs_sum += abs(integral) * (std::max)(T(1), gk);
      const cd pref = exp(T(N) * ln_z - s * log(w));
      cd partial = head + integral + pref * T(0.5);
      abs_sum += abs(pref) * T(0.5);
      bool previous = false;
      for (int k = 1; k <= max_j; ++k)
      {
         const int n = 2 * k - 1;
         const cd b = cd(T(2 - 2 * k)) - s;
         const W ratio = BOOST_MATH_NAMESPACE::bernoulli_b2n<W>(k, lp_policy()) / BOOST_MATH_NAMESPACE::factorial<W>(static_cast<unsigned>(2 * k), lp_policy());
         const T bof = static_cast<T>(ratio);
         // U(-n, b, x) w^(-n), x = -w ln z, with the powers of w shared among the factors
         cd total(T(0)), lj(T(1));
         T binom = 1, abs_u = 0;
         for (int j = 0; j <= n; ++j)
         {
            cd rising(T(1));
            for (int t = 0; t < n - j; ++t)
            {
               rising *= (b + T(j + t)) / w;
            }
            const cd q = binom * lj * rising;
            total += q;
            abs_u += abs(q);
            lj *= ln_z;
            binom = binom * T(n - j) / T(j + 1);
         }
         const cd term = -total * bof * pref;
         if (!(BOOST_MATH_NAMESPACE::isfinite)(term.real()) || !(BOOST_MATH_NAMESPACE::isfinite)(term.imag()))
         {
            return false;
         }
         partial += term;
         abs_sum += abs_u * abs(bof * pref);
         const T kappa = abs_sum / abs(partial);
         if (!(BOOST_MATH_NAMESPACE::isfinite)(kappa) || eps * kappa > tol)
         {
            return false;
         }
         const bool ok = eps * kappa + abs(term) / abs(partial) <= tol;
         if (ok && previous)
         {
            // the rounding of the powers and of the gamma function
            const T factor = T(4) + abs(s) * (T(1) + abs(log(w))) + abs(w * ln_z);
            const T est = eps * kappa * factor + abs(term) / abs(partial);
            out = {partial, est, kappa, N + k, 7, true};
            return est <= tol;
         }
         previous = ok;
      }
      return false;
   }

   static lp_result lp_euler_maclaurin(cd z, cd s, cd a, T tol)
   {
      BOOST_MATH_STD_USING
      const cd ln_z = lp_log(z);
      if (!(abs(z) <= T(6) && abs(ln_z) < T(6.2) && ln_z != cd(T(0)) && abs(s) <= T(60) && a.real() >= T(0.1) && a.real() <= T(30) && fabs(a.imag()) <= T(30)))
      {
         return lp_fail();
      }
      // A truncation that is wrong with one N differs with another: two of them have to agree
      static constexpr int steps[] = {10, 15, 20, 30, 40, 60, 90, 120, 180, 240};
      lp_result found[10];
      int count = 0;
      for (const int N : steps)
      {
         if (N > 60 && lerch_limit_scale<T>() == 1)
         {
            break;
         }
         lp_result r = lp_fail();
         if (!lp_euler_maclaurin_n(z, s, a, ln_z, N, tol, r))
         {
            continue;
         }
         for (int i = 0; i < count; ++i)
         {
            if (abs(found[i].value - r.value) <= T(0.3) * tol * abs(found[i].value))
            {
               return found[i];
            }
         }
         found[count++] = r;
      }
      return lp_fail();
   }

   // ---------------------------------------------------------------------------
   // truncated: for Re s > 1 the series, stopped where its remainder is bounded below the tolerance, also for abs(z) > 1.
   // From Phi(z, s, a) = sum_{k < N} z^k (a + k)^(-s) + z^N Phi(z, s, a + N) and the integral representation of the last term,
   // abs(remainder) <= abs(z)^N (a + N)^(-sigma) Gamma(sigma) / (abs(Gamma(s)) d), sigma = Re s, d the distance from 1 to the
   // segment [0, z].
   // ---------------------------------------------------------------------------
   static lp_result lp_truncated(cd z, cd s, cd a, T tol)
   {
      BOOST_MATH_STD_USING using std::log1p; using std::lround; using std::round;
      const T sigma = s.real(), az = abs(z);
      if (!(sigma > T(1.0)))
      {
         return lp_fail();
      }
      const T d = z.real() <= T(0.0) ? T(1.0) : (z.real() < az * az ? T(fabs(z.imag()) / az) : T(abs(T(1.0) - z)));
      if (!(d > T(0.0)))
      {
         return lp_fail();
      }
      const T log_factor = lp_lgamma(cd(sigma)).real() - lp_lgamma(s).real() - log(d), log_az = log(az);
      cd sum(T(0.0), T(0.0)), zk(T(1.0), T(0.0));
      T abs_sum = T(0.0);
      for (int k = 0; k < 2000 * lerch_limit_scale<T>(); ++k)
      {
         // for complex a the bound holds with Re a: abs(exp(-(a + N) t)) = exp(-(Re a + N) t) under the integral
         const T ak = a.real() + static_cast<T>(k);
         if (k > 0 && sum != cd(T(0.0), T(0.0)))
         {
            const T size = abs(sum), kappa = abs_sum / size;
            const T est = exp(k * log_az - sigma * log(ak) + log_factor - log(size)) + lp_eps_f() * kappa * (T(8.0) + abs(s));
            if (est <= tol)
            {
               if (!(BOOST_MATH_NAMESPACE::isfinite)(sum.real()) || !(BOOST_MATH_NAMESPACE::isfinite)(sum.imag()))
               {
                  break;
               }
               return {sum, est, kappa, k, 8, true};
            }
            if (az > pow(T(1.0) + T(1.0) / ak, sigma))
            {
               break; // the bound grows from here on
            }
         }
         const cd term = zk * (a.imag() == T(0.0) ? cd(exp(-s * log(ak))) : cd(exp(-s * log(a + static_cast<T>(k)))));
         sum += term;
         abs_sum += abs(term);
         zk *= z;
      }
      return lp_fail();
   }

   // ---------------------------------------------------------------------------
   // reflection: Lerch's transformation formula (Erdelyi et al., vol. 1, section 1.11, equation (7)) for Re s < -0.5, real a:
   // Phi at 1 - s, with arguments on the unit circle, summed by its defining series. Not used in single precision.
   // ---------------------------------------------------------------------------
   static lp_result lp_reflection(cd z, cd s, T a, T tol)
   {
      BOOST_MATH_STD_USING using std::log1p; using std::lround; using std::round;
      const cd t = T(1.0) - s, unit(T(0.0), T(1.0));
      if (std::numeric_limits<T>::digits <= 24 || !(t.real() > T(1.5)) || a > T(100.0))
      {
         return lp_fail();
      }
      const cd inv_z = T(1.0) / z, ln_z = lp_log(z);
      cd shift(T(0.0), T(0.0)), inv_z_pow(T(1.0), T(0.0));
      T shift_abs = T(0.0), a_red = a;
      while (a_red > T(1.0))
      {
         a_red -= T(1.0);
         inv_z_pow *= inv_z;
         const cd term = inv_z_pow * exp(-s * log(a_red));
         shift += term;
         shift_abs += abs(term);
      }
      const T two_pi = T(2.0) * lp_pi_f();
      const cd log_pref = lp_lgamma(t) - t * log(two_pi) - a_red * ln_z;
      const cd z_m = exp(-two_pi * a_red * unit), z_p = exp(two_pi * a_red * unit);
      const bool upper = z.imag() >= T(0.0);
      const cd w1 = upper ? cd(ln_z / (two_pi * unit)) : cd(T(1.0) + ln_z / (two_pi * unit));
      const cd u[2] = {z_m, z_p};
      const cd w[2] = {w1, cd(T(1.0) - w1)};
      const cd half_turn = unit * lp_pi_f() * t * T(0.5);
      const cd pre[2] = {upper ? cd(log_pref + half_turn) : cd(log_pref + half_turn + log(z_m)),
                         upper ? cd(log_pref - half_turn + log(z_p)) : cd(log_pref - half_turn)};
      const int max_terms = 20000 * lerch_limit_scale<T>();
      cd sum(T(0.0), T(0.0));
      T abs_sum = T(0.0);
      int terms = 0;
      for (int b = 0; b < 2; ++b)
      {
         cd uk(T(1.0), T(0.0));
         int streak = 0;
         for (int k = 0;; ++k)
         {
            if (k == max_terms)
            {
               return lp_fail();
            }
            const cd term = uk * exp(pre[b] - t * log(w[b] + static_cast<T>(k)));
            sum += term;
            abs_sum += abs(term);
            ++terms;
            // bound of the tail of sum (k + w)^(-t)
            const T tail = abs(term) * (static_cast<T>(k) + abs(w[b]) + T(1.0)) / (t.real() - T(1.0));
            if (static_cast<T>(k) > fabs(t.imag()) + T(3.0) && tail <= lp_eps_f() * abs(sum))
            {
               if (++streak >= 3)
               {
                  break;
               }
            }
            else
            {
               streak = 0;
               // the tail decays like k^(1 - Re t): stop early where max_terms cannot be enough
               if (k == 64 && k * pow(tail / (lp_eps_f() * abs(sum)), T(1.0) / (t.real() - T(1.0))) > static_cast<T>(max_terms))
               {
                  return lp_fail();
               }
            }
            uk *= u[b];
         }
      }
      const cd value = inv_z_pow * sum - shift;
      if (!(BOOST_MATH_NAMESPACE::isfinite)(value.real()) || !(BOOST_MATH_NAMESPACE::isfinite)(value.imag()) || value == cd(T(0.0), T(0.0)))
      {
         return lp_fail();
      }
      const T kappa = (abs(inv_z_pow) * abs_sum + shift_abs) / abs(value);
      const T est = lp_eps_f() * kappa * (T(8.0) + abs(log_pref) + abs(t));
      if (!(est <= tol))
      {
         return lp_fail();
      }
      return {value, est, kappa, terms, 9, true};
   }

   // ---------------------------------------------------------------------------
   // The selector: Phi(z, s, a) with Re(a) > 0. inversion (a = 1) is tried for a real a only.
   // ---------------------------------------------------------------------------
   static lp_result lp_phi(cd z, cd s, cd a, T tol)
   {
      BOOST_MATH_STD_USING using std::log1p; using std::lround; using std::round;
      if (!(a.real() > T(0.0)) || !(BOOST_MATH_NAMESPACE::isfinite)(a.imag()) || !(BOOST_MATH_NAMESPACE::isfinite)(z.real()) || !(BOOST_MATH_NAMESPACE::isfinite)(z.imag()) || !(BOOST_MATH_NAMESPACE::isfinite)(s.real()) || !(BOOST_MATH_NAMESPACE::isfinite)(s.imag()))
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
      // In single precision and for large s the errors measured reach many times the estimate of a branch: a margin is asked there.
      const T bar = std::numeric_limits<T>::digits <= 24 && abs(s) > T(20) ? tol / T(16) : tol;
      const auto consider = [&](const lp_result& r) {
         if (r.ok && r.est < best.est)
         {
            best = r;
         }
         return r.ok && r.est <= bar;
      };
      if (a.imag() != T(0.0))
      {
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
         if (consider(lp_mellin_barnes(z, s, a, true)))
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
         const lp_result em = lp_euler_maclaurin(z, s, a, tol);
         if (em.ok && em.est <= tol)
         {
            return em;
         }
         // the expansion in ln z, valid for abs(ln z) < 2 pi, without the limits that a real a needs
         lp_result ex = lp_erdelyi(z, s, a);
         ex.est *= T(16.0); // measured: the estimate of the expansion is up to 4 times too low where it is below the tolerance
         if (consider(ex))
         {
            return best;
         }
         const lp_result series = lp_truncated(z, s, a, tol);
         if (series.ok)
         {
            return series;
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
      // uniform_ml comes first for large a: the contour integral is not reliable there.
      if (a.real() >= T(250.0) && abs(s) <= T(0.25) * a.real() && consider(lp_uniform_ml(z, s, a)))
      {
         return best;
      }
      // Above 64 bits the transformation formula is hundreds of times faster than the contour integral, and comes before it.
      if (std::numeric_limits<T>::digits > 64 && s.real() < T(0.0) && consider(lp_reflection(z, s, a.real(), tol)))
      {
         return best;
      }
      // No filter here: lerch_mellin_barnes refuses the arguments that it is not accurate for.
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
      const lp_result em = lp_euler_maclaurin(z, s, cd(a.real()), tol);
      if (em.ok && em.est <= tol)
      {
         return em;
      }
      // for large abs(s), where the methods above refuse
      const lp_result tail = s.real() > T(0.0) ? lp_truncated(z, s, a, tol) : lp_reflection(z, s, a.real(), tol);
      if (tail.ok)
      {
         return tail;
      }
      // the expansion in ln z for abs(ln z) < 2 pi, without the limits of the call above; its estimate is up to 4 times too low
      lp_result ex = lp_erdelyi(z, s, a);
      ex.est *= T(16.0);
      if (consider(ex))
      {
         return best;
      }
      lp_result none = lp_fail();
      none.est = best.est;
      none.kappa = best.kappa;
      none.terms = best.terms;
      return none;
   }

   static lp_result lp_polylog(cd s, cd z, T tol)
   {
      BOOST_MATH_STD_USING using std::log1p; using std::lround; using std::round;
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
   BOOST_MATH_STD_USING using std::log1p; using std::lround; using std::round;
   static const char* names[] = {"none", "direct", "erdelyi", "mellin_barnes", "uniform_ml", "inversion", "inversion_general", "euler_maclaurin", "truncated", "reflection"};
   return (b >= 0 && b <= 9) ? names[b] : "?";
}

// The types that are measured: a binary mantissa of up to the 64 bits of the x87 format, the 113 bits of IEEE quadruple
// precision, and the Multiprecision types up to 100 decimal digits (334 bits). The double-double long double of PowerPC (106
// bits) is not one of them.
template <class T>
constexpr bool lerch_supported_type()
{
   return std::numeric_limits<T>::is_specialized && std::numeric_limits<T>::radix == 2
          && (std::numeric_limits<T>::digits <= 64 || std::numeric_limits<T>::digits == 113 || (!std::is_floating_point<T>::value && std::numeric_limits<T>::digits <= 334));
}

// The type of the evaluation is the one of the policy (promote_float, promote_double); where that type is not a supported
// one, the argument type is used in its place.
template <class T, class Policy>
struct lerch_evaluation
{
   using promoted = typename policies::evaluation<T, Policy>::type;
   using type = typename std::conditional<lerch_supported_type<promoted>(), promoted, T>::type;
};

// The policy of the functions without one: no promotion of the arguments
using lerch_default_policy = policies::policy<policies::promote_float<false>, policies::promote_double<false>>;

// The evaluation errors of the policy, for a point where no branch answers (3), or whose value is beyond the range of T (4, 5). The
// value that comes back with a policy that ignores the error is a NaN, or an infinity for an overflow.
template <class C, class Policy>
C lerch_raise(int status, const char* function, const Policy& pol)
{
   using T = typename C::value_type;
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
   return C(bad, bad);
}

// The domain of the function: finite arguments, Re(a) > 0, and z not a real number >= 1 (the branch cut). A domain error is raised and
// its value returned through *bad where the arguments are outside it; the function returns true when they are inside.
template <class C, class Policy>
bool lerch_domain(const C& z, const C& s, const typename C::value_type& a_re, const typename C::value_type& a_im, const char* function, const Policy& pol, C* bad)
{
   using T = typename C::value_type;
   const auto domain = [&](const char* message, const T& value) {
      const T v = policies::raise_domain_error<T>(function, message, value, pol);
      *bad = C(v, v);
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

// Phi(z, s, a) for a complex type with Re(a) > 0; the public function, with a real a, calls it with a zero imaginary part.
// C is std::complex<T> for T float, double or long double, or a complex type of Multiprecision.
template <class C, class Policy>
C lerch_phi_c(const C& z, const C& s, const C& a, const Policy& pol)
{
   using T = typename C::value_type;
   using E = typename lerch_evaluation<T, Policy>::type;
   using CE = typename std::conditional<std::is_same<E, T>::value, C, std::complex<E>>::type;
   static_assert(lerch_supported_type<T>(), "boost::math::lerch_phi supports float, double, long double and the Multiprecision types up to 100 digits");
   constexpr const char* function = "boost::math::lerch_phi<%1%>(%1%, %1%, %1%)";
   C bad;
   if (!lerch_domain<C>(z, s, a.real(), a.imag(), function, pol, &bad))
   {
      return bad;
   }
   const lp_result_t<CE> r = lerch_impl<CE, Policy>::lp_phi(CE(static_cast<E>(z.real()), static_cast<E>(z.imag())), CE(static_cast<E>(s.real()), static_cast<E>(s.imag())),
                                                    CE(static_cast<E>(a.real()), static_cast<E>(a.imag())), lerch_default_tol<E>());
   if (!r.ok)
   {
      return lerch_raise<C>(3, function, pol);
   }
   const E m = abs(r.value);
   if (!(BOOST_MATH_NAMESPACE::isfinite)(m) || m > static_cast<E>((std::numeric_limits<T>::max)()))
   {
      return lerch_raise<C>(4, function, pol);
   }
   if (m < static_cast<E>((std::numeric_limits<T>::min)()))
   {
      // not zero but below the smallest normal number of T (for float, 1e-38): a result of 1e-68 must not come back as 0
      return lerch_raise<C>(5, function, pol);
   }
   return C(static_cast<T>(r.value.real()), static_cast<T>(r.value.imag()));
}

// Li_s(z) = z Phi(z, s, 1)
template <class C, class Policy>
C lerch_polylog_c(const C& s, const C& z, const Policy& pol)
{
   using T = typename C::value_type;
   using E = typename lerch_evaluation<T, Policy>::type;
   using CE = typename std::conditional<std::is_same<E, T>::value, C, std::complex<E>>::type;
   static_assert(lerch_supported_type<T>(), "boost::math::lerch_polylog supports float, double, long double and the Multiprecision types up to 100 digits");
   constexpr const char* function = "boost::math::lerch_polylog<%1%>(%1%, %1%)";
   C bad;
   if (!lerch_domain<C>(z, s, T(1), T(0), function, pol, &bad))
   {
      return bad;
   }
   const lp_result_t<CE> r = lerch_impl<CE, Policy>::lp_polylog(CE(static_cast<E>(s.real()), static_cast<E>(s.imag())), CE(static_cast<E>(z.real()), static_cast<E>(z.imag())), lerch_default_tol<E>());
   if (!r.ok)
   {
      return lerch_raise<C>(3, function, pol);
   }
   const E m = abs(r.value);
   if (!(BOOST_MATH_NAMESPACE::isfinite)(m) || m > static_cast<E>((std::numeric_limits<T>::max)()))
   {
      return lerch_raise<C>(4, function, pol);
   }
   if (m < static_cast<E>((std::numeric_limits<T>::min)()))
   {
      return lerch_raise<C>(5, function, pol);
   }
   return C(static_cast<T>(r.value.real()), static_cast<T>(r.value.imag()));
}

} // namespace detail

// ---------------------------------------------------------------------------
// The Lerch transcendent Phi(z, s, a) = sum_{k >= 0} z^k (a + k)^(-s) for complex z and s and a real a > 0, continued
// analytically off the unit disc with the branch cut on the real z >= 1, and the polylogarithm Li_s(z) = z Phi(z, s, 1).
// C is std::complex<float>, std::complex<double>, std::complex<long double> or a complex type of Multiprecision up to 100
// digits, and a has the type of its parts or the type C, with Re(a) > 0. The errors are those of the policy: a domain error for z or s that are not finite,
// a <= 0 and a real z >= 1; an evaluation error where no method reaches the tolerance 0.25 eps^0.6 (1.0e-10 for double);
// an overflow or underflow error where the value is beyond the range of T.
// ---------------------------------------------------------------------------
BOOST_MATH_EXPORT template <class C, class Policy>
C lerch_phi(const C& z, const C& s, const typename C::value_type& a, const Policy& pol)
{
   return detail::lerch_phi_c(z, s, C(a, typename C::value_type(0)), pol);
}

BOOST_MATH_EXPORT template <class C>
C lerch_phi(const C& z, const C& s, const typename C::value_type& a)
{
   return lerch_phi(z, s, a, detail::lerch_default_policy());
}

// a complex a with Re(a) > 0: a real a above is the case Im(a) = 0
BOOST_MATH_EXPORT template <class C, class Policy>
C lerch_phi(const C& z, const C& s, const C& a, const Policy& pol)
{
   return detail::lerch_phi_c(z, s, a, pol);
}

BOOST_MATH_EXPORT template <class C>
C lerch_phi(const C& z, const C& s, const C& a)
{
   return lerch_phi(z, s, a, detail::lerch_default_policy());
}

BOOST_MATH_EXPORT template <class C, class Policy>
C lerch_polylog(const C& s, const C& z, const Policy& pol)
{
   return detail::lerch_polylog_c(s, z, pol);
}

BOOST_MATH_EXPORT template <class C>
C lerch_polylog(const C& s, const C& z)
{
   return lerch_polylog(s, z, detail::lerch_default_policy());
}

BOOST_MATH_NAMESPACE_END

#endif

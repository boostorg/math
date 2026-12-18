//  Copyright Salvatore Pennacchio 2026.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

// Phi(z, s, a) = sum_{k>=0} z^k (a+k)^(-s), for complex z with z not a real number >= 1 (the branch cut), complex
// a with Re(a) > 0, complex s, in plain double. Written and tuned for the corona abs(z) in [0.72, 0.99] (where
// the direct series needs too many terms and Hasse's series has not yet taken over); also checked on abs(z) in
// [1.01, 3.0] (outside the unit circle, up to the branch cut) and right around abs(z) = 1 itself, with the same
// formula and the same code, no change needed beyond the exponent cutoff below and (for complex a, 17 December
// 2026) using Re(a) for the contour abscissa c and abs(a) in the tail-cutoff formula, in place of a itself.
//
// A Mellin-Barnes contour integral representation (kernel 1/sin(pi u)), inspired by the residue device Hardy uses
// in his proof of Ramanujan's master theorem (Hardy 1978, ch. XI) - not the theorem itself, and not previously
// written for the Lerch transcendent as far as this file's author knows; adapted and recalibrated here:
//
//    Phi(z, s, a) = -(1/(2 pi i)) int_{c - i inf}^{c + i inf} (-z)^u (a + u)^(-s) / sin(pi u) du,  -min(1, a) < c < 0,
//
// 1/sin(pi u) has a simple pole at every integer u = k with residue (-1)^k/pi; closing the contour to the right
// (valid for abs(arg(-z)) < pi, i.e. z not on the positive real axis, and abs(z) < 1 so the series the poles sum to
// converges) picks up exactly the terms (-1)^k (-z)^k (a+k)^(-s) / pi = z^k (a+k)^(-s) / pi, k = 0, 1, 2, ...; the
// prefactor is fixed by matching the sum, not re-derived from the classical pi/sin(pi s) form (checked against
// mpmath.lerchphi, not re-derived symbolically here). The integral itself is not limited to abs(z) < 1: closing
// the contour to sum residues needs it, but the contour integral converges for any z off the branch cut, which is
// how it still gives the right answer for abs(z) >= 1 (checked against mpmath, not re-derived symbolically).
//
// The integrand decays like exp(-pi abs(Im u)) along the contour but its exact rate also depends on abs(s) and
// arg(-z) (how fast (a+u)^(-s) and (-z)^u move away from 1), so a fixed node count and a fixed cutoff both
// found by a review (17 December 2026) to be too coarse in places - a fixed step of 10 units between panels can
// resonate with the integrand's own oscillation at specific panel counts (confirmed: 16 and 32 panels can be exact
// to machine precision at a point where 21 panels is wrong by 8e-8, with kappa unchanged - not a cancellation
// error, an aliasing one), and the cutoff found for Im(s) = 0 is too short once Im(s) grows (the tail of (a+u)^(-s)
// is scaled by exp(Im(s) arg(a+u)), which the original 45/margin bound did not account for). Both are fixed below;
// a nested-grid check (the same integral at twice the panel count) catches what is left and refuses rather than
// returning a confident wrong answer.
//
// A second review (17 December 2026, extending the domain to abs(z) >= 1) found the per-sample exponent cutoff
// of -55 (meant only to dodge overflow when exp(e) would be astronomically large) silently drops terms of order
// exp(-55) ~ 1.9e-24 as if they were exactly zero; that is negligible against a Phi of order 1 but not against a
// Phi that is itself only ~1e-14 (as happens for some abs(z) >= 1, large-a points), where the dropped terms are a
// relative error of ~1e-24 / 1e-14 = 1e-10 - exactly the size of the one wrong point this review started from.
// Lowering the cutoff to -300 (still far above the double underflow floor near -745) removed it: the same point
// went from 9.9e-11 relative error to 5.1e-15. Confirmed this is the whole story by replicating the identical
// discretized sum in 30-digit arithmetic: it reproduces the double answer to 1e-10 relative with the old cutoff
// and matches mpmath.lerchphi to 1e-15 with the new one, at every panel count and step tried (so it is not a
// quadrature or resonance issue, and the nested-grid check above cannot catch it either, since both grids share
// the same cutoff and agree with each other while both being equally wrong).

#ifndef BOOST_MATH_SPECIAL_FUNCTIONS_DETAIL_LERCH_MELLIN_BARNES_HPP
#define BOOST_MATH_SPECIAL_FUNCTIONS_DETAIL_LERCH_MELLIN_BARNES_HPP

#include <cmath>
#include <complex>
#include <cstddef>
#include <limits>
#include <type_traits>

#include <boost/math/constants/constants.hpp>
#include <boost/math/quadrature/gauss.hpp>
#include <boost/math/tools/config.hpp>
#include <boost/math/constants/constants.hpp>
#include <boost/math/quadrature/gauss.hpp>

BOOST_MATH_NAMESPACE_BEGIN namespace detail {

// Constants that depend on the real type T. The values for double are the ones this file was calibrated with; for another
// T they are scaled with the epsilon of T (the exponent cutoffs with the range of T), keeping the double values.
// pi to the precision of T: from Boost.Math (any T) when it is there, from a literal (up to long double) otherwise.
template <class T> inline T mb_pi()
{
   return constants::pi<T>();
}
template <class T> inline const T& mb_exp_lo()
{
   using std::abs; using std::ceil; using std::exp; using std::fabs; using std::floor; using std::isfinite; using std::lround; using std::log; using std::log1p; using std::pow; using std::round; using std::sin; using std::sqrt;
   static const T v = T(0.4235) * log((std::numeric_limits<T>::min)()); return v;
}  // -300 for double
template <class T> inline const T& mb_exp_hi()
{
   using std::abs; using std::ceil; using std::exp; using std::fabs; using std::floor; using std::isfinite; using std::lround; using std::log; using std::log1p; using std::pow; using std::round; using std::sin; using std::sqrt;
   static const T v = T(0.9158) * log((std::numeric_limits<T>::max)()); return v;
}  //  650 for double
template <class T> inline const T& mb_digits_ratio()
{
   using std::abs; using std::ceil; using std::exp; using std::fabs; using std::floor; using std::isfinite; using std::lround; using std::log; using std::log1p; using std::pow; using std::round; using std::sin; using std::sqrt;
   static const T v = log(std::numeric_limits<T>::epsilon()) / log(static_cast<T>(2.220446049250313e-16L)); return v;
} // 1 for double
template <class T> inline const T& mb_tail_switch()
{
   using std::abs; using std::ceil; using std::exp; using std::fabs; using std::floor; using std::isfinite; using std::lround; using std::log; using std::log1p; using std::pow; using std::round; using std::sin; using std::sqrt;
   static const T v = T(0.97) * (-log(std::numeric_limits<T>::epsilon())); return v;
}  // 35 for double
template <class T> inline const T& mb_cut()
{
   using std::abs; using std::ceil; using std::exp; using std::fabs; using std::floor; using std::isfinite; using std::lround; using std::log; using std::log1p; using std::pow; using std::round; using std::sin; using std::sqrt;
   static const T v = T(55) * mb_digits_ratio<T>(); return v;
}  // the 55 of y_lim: exp(-55) ~ eps^1.5
// The default tolerance: 0.25 eps^0.6 (1.03e-10 for double, which was 1e-10 before it depended on T).
template <class T> inline T lerch_default_tol()
{
   using std::pow;
   return T(0.25) * pow(std::numeric_limits<T>::epsilon(), T(0.6));
}

template <class C>
inline C mb_integrand(const C& u, const C& s, const C& a, const C& ln_neg_z, const typename C::value_type& c)
{
   using std::abs; using std::ceil; using std::exp; using std::fabs; using std::floor; using std::isfinite; using std::lround; using std::log; using std::log1p; using std::pow; using std::round; using std::sin; using std::sqrt;
   using cd = C;
   using T = typename C::value_type;
   const T pi_y = mb_pi<T>() * u.imag();
   if (pi_y > mb_tail_switch<T>())
   {
      const cd e = u * ln_neg_z - s * log(a + u) + cd(T(0.0), mb_pi<T>() * c) - pi_y;
      if (e.real() < mb_exp_lo<T>() || e.real() > mb_exp_hi<T>()) return cd(T(0.0), T(0.0));
      return cd(T(0.0), -T(2.0)) * exp(e);
   }
   if (pi_y < -mb_tail_switch<T>())
   {
      const cd e = u * ln_neg_z - s * log(a + u) - cd(T(0.0), mb_pi<T>() * c) + pi_y;
      if (e.real() < mb_exp_lo<T>() || e.real() > mb_exp_hi<T>()) return cd(T(0.0), T(0.0));
      return cd(T(0.0), T(2.0)) * exp(e);
   }
   const cd e = u * ln_neg_z - s * log(a + u);
   if (e.real() < mb_exp_lo<T>() || e.real() > mb_exp_hi<T>()) return cd(T(0.0), T(0.0));
   return exp(e) / sin(mb_pi<T>() * u);
}

// The 64 nodes and weights on [-1, 1] for the type T, computed once: with Boost.Math from quadrature::gauss<T, 64>
// (its abscissae are the non-negative zeros of the Legendre polynomial of degree 64, computed in T), without it the table above,
// which exists for double only.
template <class T>
struct mb_gl64
{
   T x[64];
   T w[64];
};

template <class T>
inline const mb_gl64<T>& mb_gauss_legendre_64()
{
   using std::abs; using std::ceil; using std::exp; using std::fabs; using std::floor; using std::isfinite; using std::lround; using std::log; using std::log1p; using std::pow; using std::round; using std::sin; using std::sqrt;
   static const mb_gl64<T> g = [] {
      mb_gl64<T> r;
      using G = quadrature::gauss<T, 64>;
      const auto& ab = G::abscissa();
      const auto& wt = G::weights();
      for (std::size_t i = 0; i < ab.size(); ++i)
      {
         r.x[32 + i] = static_cast<T>(ab[i]);
         r.w[32 + i] = static_cast<T>(wt[i]);
         r.x[31 - i] = -static_cast<T>(ab[i]);
         r.w[31 - i] = static_cast<T>(wt[i]);
      }
      return r;
   }();
   return g;
}

template <class C>
struct mb_result_t
{
   C value;
   typename C::value_type kappa;
   typename C::value_type trunc_est; // the boundary term: how much the integrand's tail, cut off at +-y_lim, could still add
   bool ok;
};
using mb_result = mb_result_t<std::complex<double>>;

// log(cosh(x)) without overflow: |x| + log1p(exp(-2|x|)) - log(2).
template <class T>
inline T mb_logcosh(T x)
{
   using std::abs; using std::ceil; using std::exp; using std::fabs; using std::floor; using std::isfinite; using std::lround; using std::log; using std::log1p; using std::pow; using std::round; using std::sin; using std::sqrt;
   const T ax = fabs(x);
   return ax + log1p(exp(-T(2.0) * ax)) - log(T(2));
}

// The integrand on the shifted contour c = N - 1/2 (the "lever at 2/3", below): there sin(pi (N - 1/2 + i y)) =
// (-1)^(N-1) cosh(pi y) exactly, so 1/sin is (-1)^(N-1) exp(-log cosh(pi y)), formed in log space.
template <class C>
inline C mb_integrand_shifted(const C& u, const C& s, const C& a, const C& ln_neg_z, const typename C::value_type& sign)
{
   using std::abs; using std::ceil; using std::exp; using std::fabs; using std::floor; using std::isfinite; using std::lround; using std::log; using std::log1p; using std::pow; using std::round; using std::sin; using std::sqrt;
   using cd = C;
   using T = typename C::value_type;
   const cd e = u * ln_neg_z - s * log(a + u) - mb_logcosh(mb_pi<T>() * u.imag());
   if (e.real() < mb_exp_lo<T>() || e.real() > mb_exp_hi<T>()) return cd(T(0.0), T(0.0));
   return sign * exp(e);
}

template <class C>
inline mb_result_t<C> lerch_mellin_barnes(C z, C s, C a)
{
   using std::abs; using std::ceil; using std::exp; using std::fabs; using std::floor; using std::isfinite; using std::lround; using std::log; using std::log1p; using std::pow; using std::round; using std::sin; using std::sqrt;
   using cd = C;
   using T = typename C::value_type;
   if (!(a.real() > T(0.0)))
   {
      return {cd(0, 0), T(0.0), T(0.0), false};
   }
   // (No guard on abs(z) > 1.05 with a.imag() != 0: one was added on 17 December 2026 for a "confidently wrong
   // answer" measured against mpmath.lerchphi, which is itself wrong there - see refresh_complex_a_refs_with_arb.py -
   // and removed the same day after this function was checked against Arb in Python and in C++.)
   // OPEN PROBLEM (17 December 2026): abs(s) > 15 was never part of this function's own calibration (its tuning
   // and all its dedicated test points stayed within Re(s) in [-12, 15], Im(s) in [-12, 12]). The blind
   // benchmark's large_s domain (Re(s) up to 40, Im(s) up to 20) found 9 points above abs(s) = 16.5, all
   // confidently wrong (kappa as low as 3.4 - no cancellation flagged - yet 1.0e-10 to 2.5e-10 true error,
   // undetected by both kappa and the nested-grid check). Refuse past the calibrated range rather than guess;
   // extending the calibration there is a separate piece of work, not done here.
   //
   // The lever at 2/3 (17 December 2026, found on Colab, reproduced here in Python against Arb before this code was
   // written: 0 wrong on about 280 answered points with abs(s) in [15, 60], real and complex a, worst error 3.2e-12): where
   // Re(s) > 0 and abs(z) <= 1.2 (plus 8 epsilon: a point at abs(z) = 1.2 whose computed modulus is one digit above is not left out), move the vertical contour to c = N - 1/2, N = min(60, round(2 abs(s) / 3)), and add
   // the N residues passed on the way - the first N terms z^k (a+k)^(-s), k < N - to the integral on the new line.
   // Used only for 15 < abs(s) <= 40 (where this function used to refuse); abs(s) <= 15 keeps the contour and the
   // code it was calibrated on, unchanged. The limit 40 is the one asked for; the sample above was clean to 60.
   const bool lever = s.real() > T(0.0) && abs(z) <= T(1.2) + T(8) * std::numeric_limits<T>::epsilon() && abs(s) > T(15.0) && abs(s) <= T(40.0);
   if (abs(s) > T(15.0) && !lever)
   {
      return {cd(0, 0), T(0.0), T(0.0), false};
   }
   const cd neg_z = -z;
   if (neg_z == cd(T(0.0), T(0.0)))
   {
      return {exp(-s * log(a)), T(1.0), T(0.0), true};
   }
   const cd ln_neg_z = log(neg_z);
   const T margin = mb_pi<T>() - fabs(ln_neg_z.imag());
   if (margin < T(0.05))
   {
      return {cd(0, 0), T(0.0), T(0.0), false};
   }
   // the contour c must stay in (-Re(a), 0): this also keeps it off the branch cut of (a+u)^(-s), which (-z)^u
   // picks the standard branch of along the negative real axis of a+u - on the vertical contour u = c + iy, a+u
   // is real only at y = -Im(a), where Re(a+u) = Re(a)+c, which is positive exactly because c > -Re(a); so the
   // cut (on the negative reals) is never crossed, for any Im(a) (checked against mpmath, not re-derived here).
   const int lever_n = lever ? (std::min)(60, static_cast<int>(lround((T(2.0) / T(3.0)) * abs(s)))) : 0;
   const T c = lever ? lever_n - T(0.5) : -T(0.5) * (std::min)(T(T(1.0)), a.real());
   const T lever_sign = (lever_n % 2 == 1) ? T(1.0) : -T(1.0); // (-1)^(N-1)
   cd head(T(0.0), T(0.0)), zk(T(1.0), T(0.0));
   T head_abs = T(0.0);
   for (int k = 0; k < lever_n; ++k)
   {
      const cd term = zk * exp(-s * log(a + static_cast<T>(k)));
      head += term;
      head_abs += abs(term);
      zk *= z;
   }

   // y_lim: 45/margin alone (the tail of exp(-pi abs(Im u))) is not enough once Im(s) is large, because
   // (a+u)^(-s) also contributes exp(Im(s) arg(a+u)), roughly exp(Im(s) * pi/2) at worst along the ray; the extra
   // pi/2 abs(Im(s)) term compensates (found and checked on one line of points, 17 December 2026). abs(a) (not
   // Re(a)) bounds the magnitude of a+u for complex a too.
   const T poly_pow = (std::max)(T(0.0), -s.real());
   const T abs_a = abs(a);
   T y_lim = (mb_cut<T>() + T(0.5) * mb_pi<T>() * fabs(s.imag())) / margin;
   for (int i = 0; i < (lever ? 0 : 3); ++i)
   {
      y_lim = (mb_cut<T>() + T(0.5) * mb_pi<T>() * fabs(s.imag()) + poly_pow * log((std::max)(T(2.0), y_lim + abs_a))) / margin;
   }
   y_lim = (std::min)(T(600.0), (std::max)(T(25.0), y_lim));

   // the panel step: 4 units (not the coarser 10 that let the quadrature resonate with the integrand at some
   // panel counts and lose 7 to 8 digits with no warning - kappa unchanged, only the panel count different).
   // (with the lever the step grows as (abs(s)/10)^(2/3): the integrand is much gentler on the line c = N - 1/2; in the
   // Python test the step 4, 4 (abs(s)/10)^(2/3) and 4 / (abs(s)/10)^(2/3) gave the same errors, so the cheapest is kept)
   const T step = lever ? T(4.0) * pow(abs(s) / T(10.0), T(2.0) / T(3.0)) : T(4.0);
   const int n_panels = (std::max)(16, (std::min)(256, static_cast<int>(ceil((T(2.0) * y_lim) / step))));

   const mb_gl64<T>& gl = mb_gauss_legendre_64<T>();
   const T* gx = gl.x;
   const T* gw = gl.w;
   const int gn = 64;

   const auto integrate = [&](int panels) {
      cd total(T(0.0), T(0.0));
      T abs_sum = T(0.0);
      const T du = (T(2.0) * y_lim) / panels;
      for (int p = 0; p < panels; ++p)
      {
         const T mid = -y_lim + (p + T(0.5)) * du;
         const T half = T(0.5) * du;
         for (int k = 0; k < gn; ++k)
         {
            const cd u(c, mid + half * gx[k]);
            const cd f = lever ? mb_integrand_shifted(u, s, a, ln_neg_z, lever_sign) : mb_integrand(u, s, a, ln_neg_z, c);
            const cd val = -T(0.5) * f * (gw[k] * half);
            if (isfinite(val.real()) && isfinite(val.imag()))
            {
               total += val;
               abs_sum += abs(val);
            }
         }
      }
      return std::pair<cd, double>(total, abs_sum);
   };

   const auto [integral, integral_abs] = integrate(n_panels);
   const cd total = head + integral;
   const T abs_sum = head_abs + integral_abs;
   if (!isfinite(total.real()) || !isfinite(total.imag()) || total == cd(T(0.0), T(0.0)))
   {
      return {cd(0, 0), T(0.0), T(0.0), false};
   }
   const T kappa = abs_sum / abs(total);

   const cd f_hi = lever ? mb_integrand_shifted(cd(c, y_lim), s, a, ln_neg_z, lever_sign) : mb_integrand(cd(c, y_lim), s, a, ln_neg_z, c);
   const cd f_lo = lever ? mb_integrand_shifted(cd(c, -y_lim), s, a, ln_neg_z, lever_sign) : mb_integrand(cd(c, -y_lim), s, a, ln_neg_z, c);
   const T trunc_est = (abs(f_hi) + abs(f_lo)) * (T(2.0) * y_lim / n_panels) / abs(total);

   // the nested-grid check: n_panels -> 2x -> 4x -> 8x, stopping at the first pair that agrees to 1e-10 (most
   // points need just the first doubling, which is also what catches the resonant case above, 8e-8 disagreement
   // there; a few that are merely under-resolved, not wrong, pass on the second or third - found 17 December
   // 2026 while using this on the general Lerch inversion formula's own abs(z) = 1 evaluations, where the
   // default single doubling was refusing points only a little short of the tolerance).
   cd prev = total;
   T last_disagree = std::numeric_limits<T>::infinity();
   for (const int mult : {2, 4, 8})
   {
      const auto [cur_integral, abs_sum_cur] = integrate(mult * n_panels);
      const cd cur = head + cur_integral;
      if (!isfinite(cur.real()) || !isfinite(cur.imag()) || cur == cd(T(0.0), T(0.0)))
      {
         return {cd(0, 0), kappa, std::numeric_limits<T>::infinity(), false};
      }
      last_disagree = abs(prev - cur) / abs(cur);
      if (last_disagree <= lerch_default_tol<T>())
      {
         return {cur, kappa, trunc_est, true};
      }
      prev = cur;
   }
   return {cd(0, 0), kappa, last_disagree, false};
}

} // namespace detail
BOOST_MATH_NAMESPACE_END

#endif

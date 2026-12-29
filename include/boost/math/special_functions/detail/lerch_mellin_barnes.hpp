//  Copyright Salvatore Pennacchio 2026.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

// The Lerch transcendent Phi(z, s, a) = sum_{k >= 0} z^k (a + k)^(-s) by a Mellin-Barnes contour integral, for complex z off the
// branch cut z >= 1, complex s and complex a with Re(a) > 0:
//
//    Phi(z, s, a) = -(1/(2 pi i)) int_{c - i inf}^{c + i inf} (-z)^u (a + u)^(-s) pi / sin(pi u) du,   -min(1, Re a) < c < 0.
//
// This is NIST DLMF 25.14.8 (https://dlmf.nist.gov/25.14.E8) at -z, with Gamma(1 + u) Gamma(-u) = -pi / sin(pi u).
// The kernel pi / sin(pi u) has a simple pole at every integer u = k with residue (-1)^k, so that closing the contour to the
// right, for abs(z) < 1 and abs(arg(-z)) < pi, gives back the defining series. The integral converges for every z off the branch
// cut and is its analytic continuation there. The residue device is the one of Hardy's proof of Ramanujan's master theorem
// (G. H. Hardy, Ramanujan, 1940, chapter XI).
//
// The integrand decays like exp(-(pi - abs(arg(-z))) abs(Im u)) and (a + u)^(-s) adds a factor of size exp(Im(s) arg(a + u)):
// both enter the cut-off of the contour. The quadrature is composite 64-point Gauss-Legendre. A fixed number of panels can alias
// with the oscillation of the integrand without any sign of cancellation, so every result is checked against a finer grid.

#ifndef BOOST_MATH_SPECIAL_FUNCTIONS_DETAIL_LERCH_MELLIN_BARNES_HPP
#define BOOST_MATH_SPECIAL_FUNCTIONS_DETAIL_LERCH_MELLIN_BARNES_HPP

#ifndef BOOST_MATH_BUILD_MODULE
#include <cmath>
#include <complex>
#include <cstddef>
#include <limits>
#include <type_traits>
#include <unordered_map>
#endif

#include <boost/math/constants/constants.hpp>
#include <boost/math/quadrature/gauss.hpp>
#include <boost/math/special_functions/fpclassify.hpp>
#include <boost/math/tools/config.hpp>

BOOST_MATH_NAMESPACE_BEGIN namespace detail {

// Constants that depend on the real type T: the values for double were found by measurement, those for another T are
// scaled with the epsilon of T (the exponent cut-offs with the range of T).
template <class T> inline T mb_pi()
{
   return constants::pi<T>();
}
template <class T> inline const T& mb_exp_lo()
{
   BOOST_MATH_STD_USING using std::log1p; using std::lround; using std::round;
   // In single precision the whole range is kept: a cut at 0.4235 log(min), about exp(-37), drops terms that are not
   // negligible against a value of 1e-15.
   static const T v = (std::numeric_limits<T>::digits <= 24 ? T(0.99) : T(0.4235)) * log((std::numeric_limits<T>::min)()); return v;
}  // -300 for double
template <class T> inline const T& mb_exp_hi()
{
   BOOST_MATH_STD_USING using std::log1p; using std::lround; using std::round;
   static const T v = T(0.9158) * log((std::numeric_limits<T>::max)()); return v;
}  //  650 for double
template <class T> inline const T& mb_digits_ratio()
{
   BOOST_MATH_STD_USING using std::log1p; using std::lround; using std::round;
   static const T v = log(std::numeric_limits<T>::epsilon()) / log(static_cast<T>(2.220446049250313e-16L)); return v;
} // 1 for double
template <class T> inline const T& mb_tail_switch()
{
   BOOST_MATH_STD_USING using std::log1p; using std::lround; using std::round;
   static const T v = T(0.97) * (-log(std::numeric_limits<T>::epsilon())); return v;
}  // 35 for double
// Above the 64 bits of the x87 format the fixed limits of the engine (numbers of terms, of panels and of residues) are
// multiplied by this factor, and the shifted contour is not restricted to the arguments that are safe in double: the extra
// digits absorb its cancellation.
template <class T> inline int lerch_limit_scale()
{
   return std::numeric_limits<T>::digits > 64 ? std::numeric_limits<T>::digits / 53 + 1 : 1;
}
template <class T> inline const T& mb_cut()
{
   BOOST_MATH_STD_USING using std::log1p; using std::lround; using std::round;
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
   BOOST_MATH_STD_USING using std::log1p; using std::lround; using std::round;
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

// The 64 nodes and weights on [-1, 1] for the type T, computed once from quadrature::gauss<T, 64>.
template <class T>
struct mb_gl64
{
   T x[64];
   T w[64];
};

template <class T>
inline const mb_gl64<T>& mb_gauss_legendre_64()
{
   BOOST_MATH_STD_USING using std::log1p; using std::lround; using std::round;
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
   BOOST_MATH_STD_USING using std::log1p; using std::lround; using std::round;
   const T ax = fabs(x);
   return ax + log1p(exp(-T(2.0) * ax)) - log(T(2));
}

// The integrand on the shifted contour c = N - 1/2 (the "lever at 2/3", below): there sin(pi (N - 1/2 + i y)) =
// (-1)^(N-1) cosh(pi y) exactly, so 1/sin is (-1)^(N-1) exp(-log cosh(pi y)), formed in log space.
template <class C>
inline C mb_integrand_shifted(const C& u, const C& s, const C& a, const C& ln_neg_z, const typename C::value_type& sign)
{
   BOOST_MATH_STD_USING using std::log1p; using std::lround; using std::round;
   using cd = C;
   using T = typename C::value_type;
   const cd e = u * ln_neg_z - s * log(a + u) - mb_logcosh(mb_pi<T>() * u.imag());
   if (e.real() < mb_exp_lo<T>() || e.real() > mb_exp_hi<T>()) return cd(T(0.0), T(0.0));
   return sign * exp(e);
}

// The nodes of the trapezoidal rule above 64 bits: v = j / 4096, the height y = 2 sinh(v) and the functions of y that do not
// depend on the arguments. They are computed once per thread and type.
template <class T> struct mb_node
{
   T y, dy, ch, sh, lc; // y, dy/dv, cosh(pi y), sinh(pi y), log(cosh(pi y))
};
template <class T> inline const mb_node<T>& mb_node_at(long j)
{
   BOOST_MATH_STD_USING using std::sinh; using std::cosh;
   static BOOST_MATH_THREAD_LOCAL std::unordered_map<long, mb_node<T>> cache;
   const auto it = cache.find(j);
   if (it != cache.end())
   {
      return it->second;
   }
   const T v = static_cast<T>(j) / T(4096), y = T(2.0) * sinh(v), py = mb_pi<T>() * y;
   const mb_node<T> n = {y, T(2.0) * cosh(v), cosh(py), sinh(py), mb_logcosh(py)};
   return cache.emplace(j, n).first->second;
}

template <class C>
inline mb_result_t<C> lerch_mellin_barnes(C z, C s, C a, bool shift_small_a = false)
{
   BOOST_MATH_STD_USING using std::log1p; using std::lround; using std::round;
   using cd = C;
   using T = typename C::value_type;
   if (!(a.real() > T(0.0)))
   {
      return {cd(0, 0), T(0.0), T(0.0), false};
   }
   // In single precision, or when the caller asks for it (a complex a), a small Re a is shifted first, Phi(z, s, a) = a^(-s) + z Phi(z, s, a + 1): the contour at c = -a/2 passes
   // close to the singularity of (a + u)^(-s) at u = -a, and the quadrature loses digits there.
   if ((std::numeric_limits<T>::digits <= 24 || shift_small_a) && a.real() < T(1.5))
   {
      const mb_result_t<C> r = lerch_mellin_barnes(z, s, C(a + T(1)), shift_small_a);
      if (!r.ok)
      {
         return r;
      }
      const cd head = exp(-s * log(a)), tail = z * r.value, value = head + tail;
      if (value == cd(T(0.0), T(0.0)))
      {
         return {cd(0, 0), T(0.0), T(0.0), false};
      }
      const T scale = abs(tail) / abs(value);
      return {value, abs(head) / abs(value) + r.kappa * scale, r.trunc_est * scale, true};
   }
   // The contour with c in (-Re(a), 0) is used for abs(s) <= 15, where it is accurate. For 15 < abs(s) <= 40, Re(s) > 0 and
   // abs(z) <= 1.2 (plus 8 epsilon, for a computed modulus one digit above) the contour is moved to c = N - 1/2 with
   // N = min(60, round(2 abs(s) / 3)), and the residues passed on the way, the terms z^k (a + k)^(-s) with k < N, are added.
   // Other arguments with abs(s) > 15 are refused: the error there is not detected by the checks below. In single precision
   // the shifted contour is also refused for a >= 10, where values wrong in the first digit passed the checks.
   const bool lever = s.real() > T(0.0) && abs(z) <= T(1.2) + T(8) * std::numeric_limits<T>::epsilon() && abs(s) > T(15.0) && (std::numeric_limits<T>::digits > 64 || abs(s) <= T(40.0))
      && (std::numeric_limits<T>::digits > 24 || a.real() < T(10.0));
   if (std::numeric_limits<T>::digits <= 64 && abs(s) > T(15.0) && !lever)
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
   // For abs(s) <= 15 the contour stays in (-Re(a), 0): on u = c + iy the number a + u is real only at y = -Im(a), where its real
   // part Re(a) + c is positive, so that the branch cut of (a + u)^(-s) is not crossed.
   const int lever_n = lever ? (std::min)(60 * lerch_limit_scale<T>(), static_cast<int>(lround((T(2.0) / T(3.0)) * abs(s)))) : 0;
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

   // The cut-off y_lim: the decay exp(-pi abs(Im u)) alone is not enough for large Im(s), because (a + u)^(-s) grows like
   // exp(Im(s) arg(a + u)), at most about exp(abs(Im s) pi / 2).
   const T poly_pow = (std::max)(T(0.0), -s.real());
   const T abs_a = abs(a);
   T y_lim = (mb_cut<T>() + T(0.5) * mb_pi<T>() * fabs(s.imag())) / margin;
   for (int i = 0; i < (lever ? 0 : 3); ++i)
   {
      y_lim = (mb_cut<T>() + T(0.5) * mb_pi<T>() * fabs(s.imag()) + poly_pow * log((std::max)(T(2.0), y_lim + abs_a))) / margin;
   }
   y_lim = (std::min)(T(600 * lerch_limit_scale<T>()), (std::max)(T(25.0), y_lim));

   // The panel length: 4 units (with 10 units some panel counts alias with the integrand and lose up to 8 digits). On the
   // shifted contour the integrand is smoother and the length grows as (abs(s) / 10)^(2/3).
   const T step = lever ? T(4.0) * pow(abs(s) / T(10.0), T(2.0) / T(3.0)) : T(4.0);
   const int n_panels = (std::max)(16, (std::min)(256 * lerch_limit_scale<T>(), static_cast<int>(ceil((T(2.0) * y_lim) / step))));

   // Above 64 bits: the trapezoidal rule, which converges exponentially on a line where the integrand is analytic and decays. A
   // halving of the step keeps the nodes already summed, while a finer grid of Gauss panels computes all of them again.
   if (std::numeric_limits<T>::digits > 64)
   {
      T node_abs = T(0.0);
      // y = 2 sinh(v): the nodes gather where the integrand is close to the poles and spread out on the tails
      using std::asinh; using std::sin; using std::cos;
      const T v_lim = asinh(y_lim / T(2.0));
      const T sin_c = lever ? T(0.0) : T(sin(mb_pi<T>() * c)), cos_c = lever ? T(0.0) : T(cos(mb_pi<T>() * c));
      const auto value_at = [&](long j) {
         const mb_node<T>& nd = mb_node_at<T>(j);
         const cd u(c, nd.y);
         const cd e = u * ln_neg_z - s * log(a + u);
         cd f(T(0.0), T(0.0));
         if (lever)
         {
            const T re = e.real() - nd.lc;
            if (!(re < mb_exp_lo<T>() || re > mb_exp_hi<T>()))
            {
               f = lever_sign * exp(cd(re, e.imag()));
            }
         }
         else if (!(e.real() < mb_exp_lo<T>() || e.real() > mb_exp_hi<T>()))
         {
            // sin(pi (c + i y)) = sin(pi c) cosh(pi y) + i cos(pi c) sinh(pi y)
            f = exp(e) / cd(sin_c * nd.ch, cos_c * nd.sh);
         }
         const cd val = f * (-T(0.5) * nd.dy);
         if (!((BOOST_MATH_NAMESPACE::isfinite)(val.real()) && (BOOST_MATH_NAMESPACE::isfinite)(val.imag())))
         {
            return cd(T(0.0), T(0.0));
         }
         node_abs += abs(val);
         return val;
      };
      // the step is a power of two, 2 v_lim / step >= 128, so that the nodes are the same in every call
      const long limit = static_cast<long>(ceil(v_lim * T(4096)));
      long stride = 4096;
      while (stride > 1 && (2 * limit) / stride < 128)
      {
         stride /= 2;
      }
      const long m = (limit + stride - 1) / stride;
      T h = static_cast<T>(stride) / T(4096);
      cd sum(T(0.0), T(0.0));
      for (long k = -m; k <= m; ++k)
      {
         sum += value_at(k * stride);
      }
      long n = 2 * m;
      cd prev = head + h * sum;
      T disagree = std::numeric_limits<T>::infinity(), kappa_t = T(0.0);
      for (int level = 0; level < 10; ++level)
      {
         if (stride == 1)
         {
            break;
         }
         stride /= 2;
         for (long k = 0; k < n; ++k)
         {
            sum += value_at((2 * (k - n / 2) + 1) * stride);
         }
         n *= 2;
         h /= T(2.0);
         const cd cur = head + h * sum;
         if (!(BOOST_MATH_NAMESPACE::isfinite)(cur.real()) || !(BOOST_MATH_NAMESPACE::isfinite)(cur.imag()) || cur == cd(T(0.0), T(0.0)))
         {
            return {cd(0, 0), T(0.0), T(0.0), false};
         }
         kappa_t = (head_abs + h * node_abs) / abs(cur);
         disagree = abs(prev - cur) / abs(cur);
         if (disagree <= lerch_default_tol<T>())
         {
            const cd f_hi = lever ? mb_integrand_shifted(cd(c, y_lim), s, a, ln_neg_z, lever_sign) : mb_integrand(cd(c, y_lim), s, a, ln_neg_z, c);
            const cd f_lo = lever ? mb_integrand_shifted(cd(c, -y_lim), s, a, ln_neg_z, lever_sign) : mb_integrand(cd(c, -y_lim), s, a, ln_neg_z, c);
            return {cur, kappa_t, (abs(f_hi) + abs(f_lo)) * (T(2.0) * y_lim / n_panels) / abs(cur), true};
         }
         prev = cur;
      }
      return {cd(0, 0), kappa_t, disagree, false};
   }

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
            if ((BOOST_MATH_NAMESPACE::isfinite)(val.real()) && (BOOST_MATH_NAMESPACE::isfinite)(val.imag()))
            {
               total += val;
               abs_sum += abs(val);
            }
         }
      }
      return std::pair<cd, T>(total, abs_sum);
   };

   const auto [integral, integral_abs] = integrate(n_panels);
   const cd total = head + integral;
   const T abs_sum = head_abs + integral_abs;
   if (!(BOOST_MATH_NAMESPACE::isfinite)(total.real()) || !(BOOST_MATH_NAMESPACE::isfinite)(total.imag()) || total == cd(T(0.0), T(0.0)))
   {
      return {cd(0, 0), T(0.0), T(0.0), false};
   }
   const T kappa = abs_sum / abs(total);

   const cd f_hi = lever ? mb_integrand_shifted(cd(c, y_lim), s, a, ln_neg_z, lever_sign) : mb_integrand(cd(c, y_lim), s, a, ln_neg_z, c);
   const cd f_lo = lever ? mb_integrand_shifted(cd(c, -y_lim), s, a, ln_neg_z, lever_sign) : mb_integrand(cd(c, -y_lim), s, a, ln_neg_z, c);
   const T trunc_est = (abs(f_hi) + abs(f_lo)) * (T(2.0) * y_lim / n_panels) / abs(total);

   // The check on a finer grid: 2, 4 and 8 times the panels, stopping at the first two results that agree to the tolerance.
   // in single precision the two grids can share a rounding error: a quarter of the tolerance is asked there
   const T accept = lerch_default_tol<T>() * (std::numeric_limits<T>::digits <= 24 ? T(0.25) : T(1.0));
   cd prev = total;
   T last_disagree = std::numeric_limits<T>::infinity();
   for (const int mult : {2, 4, 8})
   {
      const auto [cur_integral, abs_sum_cur] = integrate(mult * n_panels);
      const cd cur = head + cur_integral;
      if (!(BOOST_MATH_NAMESPACE::isfinite)(cur.real()) || !(BOOST_MATH_NAMESPACE::isfinite)(cur.imag()) || cur == cd(T(0.0), T(0.0)))
      {
         return {cd(0, 0), kappa, std::numeric_limits<T>::infinity(), false};
      }
      last_disagree = abs(prev - cur) / abs(cur);
      if (last_disagree <= accept)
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

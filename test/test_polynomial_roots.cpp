// Copyright Nick Thompson 2026.
// Distributed under the Boost Software License, Version 1.0.

#include "math_unit_test.hpp"
#include <boost/multiprecision/cpp_bin_float.hpp>
#include <boost/multiprecision/cpp_complex.hpp>
#include <boost/multiprecision/cpp_dec_float.hpp>
#include <boost/multiprecision/complex_adaptor.hpp>
#include <boost/math/constants/constants.hpp>
#include <boost/math/tools/polynomial_roots.hpp>
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <functional>
#include <limits>
#include <numeric>
#include <random>
#include <stdexcept>
#include <vector>
#if defined(__cpp_lib_span) || (__cplusplus >= 202002L && __has_include(<span>))
#include <span>
#endif

namespace {

// |p(z)| / sum |p_i| |z|^i. For |z| > 1 the same ratio comes from the reversed polynomial in 1/z, so
// that neither sum overflows at high degree.
double backward_error(std::vector<double> const& p, std::complex<double> z)
{
   std::size_t n = p.size() - 1;
   bool reversed = std::abs(z) > 1;
   std::complex<double> x = reversed ? 1.0 / z : z;
   std::complex<double> value = reversed ? p[0] : p[n];
   double scale = std::abs(value);
   for(std::size_t i = 1; i <= n; ++i)
   {
      double c = reversed ? p[i] : p[n - i];
      value = value * x + c;
      scale = scale * std::abs(x) + std::abs(c);
   }
   return std::abs(value) / (std::max)(scale, (std::numeric_limits<double>::min)());
}

// The normwise backward error |p(z)| / (||p||_2 ||(1, z, ..., z^n)||_2), the quantity the companion QR keeps
// small; computed from the reversed polynomial when |z| > 1, as above.
double normwise_backward_error(std::vector<double> const& p, std::complex<double> z)
{
   std::size_t n = p.size() - 1;
   bool reversed = std::abs(z) > 1;
   std::complex<double> x = reversed ? 1.0 / z : z;
   std::complex<double> value = reversed ? p[0] : p[n];
   double powers = 1, norm = 0;
   for(std::size_t i = 1; i <= n; ++i)
   {
      value = value * x + (reversed ? p[i] : p[n - i]);
      powers = powers * std::norm(x) + 1;
   }
   for(double c : p)
      norm += c * c;
   return std::abs(value) / std::sqrt(norm * powers);
}

void check_residuals(std::vector<double> const& p,
                     std::vector<std::complex<double> > const& roots,
                     double tolerance = 1e-12)
{
   CHECK_EQUAL(roots.size() + 1, p.size());
   for(auto root : roots)
   {
      CHECK_TRUE(std::isfinite(root.real()));
      CHECK_TRUE(std::isfinite(root.imag()));
      CHECK_LE(backward_error(p, root), tolerance);
   }
}

std::vector<double> polynomial_from_real_roots(std::vector<double> const& roots)
{
   std::vector<double> p(1, 1);
   for(double root : roots)
   {
      std::vector<double> next(p.size() + 1);
      for(std::size_t i = 0; i < p.size(); ++i)
      {
         next[i] -= root * p[i];
         next[i + 1] += p[i];
      }
      p.swap(next);
   }
   return p;
}

// The Chebyshev polynomial T_n in the monomial basis; its coefficients are exact in double up to T_65 at least.
std::vector<double> chebyshev(int n)
{
   std::vector<double> a{1}, b{0, 1};
   auto twice = [](double x) { return 2 * x; };
   auto subtract_from = [](double x, double y) { return y - x; };
   for(int k = 1; k < n; ++k)
   {
      // 2 x T_k - T_(k-1).
      std::vector<double> c(b.size() + 1, 0.0);
      std::transform(b.cbegin(), b.cend(), c.begin() + 1, twice);
      std::transform(a.cbegin(), a.cend(), c.begin(), c.begin(), subtract_from);
      a.swap(b);
      b.swap(c);
   }
   return b;
}

// The compensated polish, the default, finds the roots of ill-conditioned polynomials about as accurately as the
// precision allows, where Horner's scheme (plain_polish) leaves them only as accurate as its rounding noise: to a
// relative error of about 1e-7 for Wilkinson's of degree 15, 1e-13 for T_16, and 0.1 for T_64, whose roots near +-1 are
// closer than Horner's scheme can tell apart. The coefficients are exact in double, so the roots are known exactly.
void test_polish()
{
   using boost::math::tools::polynomial_roots;
   using boost::math::tools::plain_polish;
   using boost::multiprecision::cpp_bin_float_50;
   double const eps = std::numeric_limits<double>::epsilon();
   auto by_real_part = [](std::complex<double> a, std::complex<double> b) { return a.real() < b.real(); };

   // Wilkinson's polynomial of degree 15, whose coefficients are below 2^53: the integers 1 ... 15.
   std::vector<double> integers(15);
   std::iota(integers.begin(), integers.end(), 1.0);
   auto const wilkinson_polynomial = polynomial_from_real_roots(integers);
   auto wilkinson = polynomial_roots(wilkinson_polynomial);
   CHECK_EQUAL(wilkinson.size(), integers.size());
   std::sort(wilkinson.begin(), wilkinson.end(), by_real_part);
   for(std::size_t i = 0; i < (std::min)(wilkinson.size(), integers.size()); ++i)
      CHECK_LE(std::abs(wilkinson[i] - integers[i]), 4 * eps * integers[i]);

   // T_n: cos((2k - 1) pi / (2n)), k = 1 ... n, each found once. T_64's cluster near +-1 needs the Aberth fallback, which
   // converges on its roots by the compensated scheme too: with Horner's scheme there, the polish could take them no
   // closer than 6e-2.
   for(int n : {16, 64})
   {
      auto roots = polynomial_roots(chebyshev(n));
      CHECK_EQUAL(roots.size(), std::size_t(n));
      std::sort(roots.begin(), roots.end(), by_real_part);
      double const tolerance = n <= 16 ? 4 * eps : 1e-10;
      for(int k = 1; k <= (std::min)(int(roots.size()), n); ++k)
      {
         // Descending in k, so the k-th largest root.
         double const exact(cos(boost::math::constants::pi<cpp_bin_float_50>() * (2 * k - 1) / (2 * n)));
         CHECK_LE(std::abs(roots[n - k] - exact), tolerance);
      }
   }

   // Horner's scheme: less accurate, but every root still passes the acceptance test.
   check_residuals(wilkinson_polynomial, polynomial_roots(wilkinson_polynomial, plain_polish()), 16 * 15 * eps);
   auto const t64 = chebyshev(64);
   check_residuals(t64, polynomial_roots(t64, plain_polish()), 16 * 64 * eps);

   // The same in cpp_bin_float_50, which has no fused multiply-add.
   using C = boost::multiprecision::cpp_complex_50;
   std::vector<cpp_bin_float_50> const wide(wilkinson_polynomial.begin(), wilkinson_polynomial.end());
   auto wide_roots = polynomial_roots(wide);
   CHECK_EQUAL(wide_roots.size(), integers.size());
   auto by_wide_real_part = [](C const& a, C const& b) { return a.real() < b.real(); };
   std::sort(wide_roots.begin(), wide_roots.end(), by_wide_real_part);
   for(std::size_t i = 0; i < (std::min)(wide_roots.size(), integers.size()); ++i)
      CHECK_LE(cpp_bin_float_50(abs(wide_roots[i] - C(integers[i]))),
               4 * std::numeric_limits<cpp_bin_float_50>::epsilon() * integers[i]);
   CHECK_EQUAL(polynomial_roots(wide, plain_polish()).size(), integers.size());

   // The polish is an argument, so a call that names the container type still compiles.
   CHECK_EQUAL(polynomial_roots<std::vector<double> >(wilkinson_polynomial).size(), integers.size());
}

// The compensated inclusion radii replace Horner's for the points whose discs overlap another's by Horner's scheme, and
// for no others.
void test_compensated_radii()
{
   using C = std::complex<double>;
   using boost::math::tools::compensated_polish;
   using boost::math::tools::plain_polish;
   // (x^2 + 1) (x + 3) (x - 1) (x - 1 - gap) (x - 4), whose coefficients are exact in double.
   double const gap = std::ldexp(1.0, -25);
   auto const real_factors = polynomial_from_real_roots({-3, 1, 1 + gap, 4});
   std::vector<double> p(real_factors.size() + 2, 0.0);
   std::copy(real_factors.cbegin(), real_factors.cend(), p.begin() + 2);
   std::transform(real_factors.cbegin(), real_factors.cend(), p.begin(), p.begin(), std::plus<double>());

   // By Horner's scheme the close pair's discs overlap each other's, and the narrow one about 4 the wide one about 3.8,
   // which is no root. The rest stand alone, though some are within the wide disc's radius of each other in real part.
   // At the roots p is zero, so the compensated radii are far the smaller.
   std::vector<C> const zs{4, C(0, 1), 1 + gap, -3, 3.8, C(0, -1), 1};
   std::vector<double> radii(zs.size()), horner_radii(zs.size());
   auto const end = compensated_polish().radii(p.cbegin(), p.cend(), zs.cbegin(), zs.cend(), radii.begin());
   CHECK_EQUAL(end - radii.begin(), std::ptrdiff_t(zs.size()));
   plain_polish().radii(p.cbegin(), p.cend(), zs.cbegin(), zs.cend(), horner_radii.begin());
   for(std::size_t overlapping : {0, 2, 6})
      CHECK_LE(radii[overlapping], 1e-6 * horner_radii[overlapping]);
   for(std::size_t isolated : {1, 3, 5})
      CHECK_LE(0.5 * horner_radii[isolated], radii[isolated]);
   // By the compensated scheme the close pair's discs are disjoint.
   CHECK_LE(gap, horner_radii[2] + horner_radii[6]);
   CHECK_LE(radii[2] + radii[6], 0.5 * gap);
   std::vector<C> const none;
   auto const none_end = compensated_polish().radii(p.cbegin(), p.cend(), none.cbegin(), none.cend(), radii.begin());
   CHECK_EQUAL(none_end - radii.begin(), std::ptrdiff_t(0));
}

// The number of times each member of a polish was called back.
struct callback_counts
{
   std::size_t correction = 0, residual = 0, acceptable = 0, radii = 0;
};

// A polish of one's own: Horner's scheme, by plain_polish, counting the callbacks. It has state, which the root finder
// must keep, and no default constructor.
class counting_polish
{
public:
   explicit counting_polish(callback_counts& counts) : counts_(&counts) {}

   template <class RandomIt, class Complex>
   auto correction(RandomIt first, RandomIt last, Complex const& z) const
   {
      ++counts_->correction;
      return boost::math::tools::plain_polish().correction(first, last, z);
   }

   template <class RandomIt, class Complex>
   auto residual(RandomIt first, RandomIt last, Complex const& z) const
   {
      ++counts_->residual;
      return boost::math::tools::plain_polish().residual(first, last, z);
   }

   template <class RandomIt, class Complex>
   auto acceptable(RandomIt first, RandomIt last, Complex const& z) const
   {
      ++counts_->acceptable;
      return boost::math::tools::plain_polish().acceptable(first, last, z);
   }

   template <class RandomIt, class RootIt, class OutputIt>
   auto radii(RandomIt first, RandomIt last, RootIt roots_first, RootIt roots_last, OutputIt out) const
   {
      ++counts_->radii;
      return boost::math::tools::plain_polish().radii(first, last, roots_first, roots_last, out);
   }

private:
   callback_counts* counts_;
};

// polynomial_roots calls back the members of a polish of one's own, on the object passed to it. The roots of T_64 near
// +-1 need the Aberth fallback, which calls acceptable; residual is called only where a polished or snapped root is
// compared with the one before it, which these roots don't need.
void test_user_polish()
{
   callback_counts counts;
   auto const p = chebyshev(64);
   check_residuals(p, boost::math::tools::polynomial_roots(p, counting_polish(counts)),
                   16 * 64 * std::numeric_limits<double>::epsilon());
   CHECK_LE(std::size_t(1), counts.correction);
   CHECK_LE(std::size_t(1), counts.acceptable);
   CHECK_LE(std::size_t(1), counts.radii);
}

// The setup of the root finders: exact zeros of the highest powers are dropped, those of the lowest powers counted as
// roots at zero, and the zero polynomial and non-finite coefficients rejected.
void test_prepare_coefficients()
{
   using boost::math::tools::polynomial_roots;
   using boost::math::tools::polynomial_roots_detail::prepare_coefficients;
   double const infinity = std::numeric_limits<double>::infinity();
   double const nan = std::numeric_limits<double>::quiet_NaN();

   // The number of coefficients dropped from the lowest powers, which is the number of roots at zero, and from the
   // highest.
   auto check_trimmed = [](std::vector<double> const& p, std::ptrdiff_t lowest, std::ptrdiff_t highest)
   {
      auto const trimmed = prepare_coefficients(p.begin(), p.end(), "test");
      CHECK_EQUAL(trimmed.first - p.begin(), lowest);
      CHECK_EQUAL(p.end() - trimmed.last, highest);
      CHECK_EQUAL(trimmed.zero_roots, std::size_t(lowest));
   };
   check_trimmed({1, 2}, 0, 0);
   check_trimmed({0, 0, -2, 1}, 2, 0);
   // A nonzero constant keeps its coefficient, and x^k keeps its leading one.
   check_trimmed({3}, 0, 0);
   check_trimmed({3, 0, 0}, 0, 2);
   check_trimmed({0, 0, 0, 5}, 3, 0);
   check_trimmed({0, 0, 0, 5, 0}, 3, 1);

   std::vector<double> const zero_polynomials[] = {{}, {0}, {0, 0}};
   for(auto const& p : zero_polynomials)
      CHECK_THROW(prepare_coefficients(p.begin(), p.end(), "test"), std::domain_error);
   std::vector<double> const non_finite[] = {{nan}, {1, nan}, {nan, 1}, {0, infinity, 1}, {1, -infinity, 0}};
   for(auto const& p : non_finite)
      CHECK_THROW(prepare_coefficients(p.begin(), p.end(), "test"), std::domain_error);

   // The same through polynomial_roots: no roots for a constant, k at zero for x^k.
   CHECK_EQUAL(polynomial_roots(std::vector<double>{3}).size(), std::size_t(0));
   CHECK_EQUAL(polynomial_roots(std::vector<double>{3, 0, 0}).size(), std::size_t(0));
   auto const monomial = polynomial_roots(std::vector<double>{0, 0, 0, 5, 0});
   CHECK_EQUAL(monomial.size(), std::size_t(3));
   for(auto z : monomial)
      CHECK_EQUAL(z, std::complex<double>(0, 0));
   CHECK_THROW(polynomial_roots(std::vector<double>{}), std::domain_error);
   CHECK_THROW(polynomial_roots(std::vector<double>{nan, 1}), std::domain_error);
}

// Both solvers with a multiprecision type, which returns the matching multiprecision complex type.
void test_multiprecision()
{
   using boost::multiprecision::cpp_bin_float_50;
   using boost::multiprecision::cpp_complex_50;
   using T = cpp_bin_float_50;
   T eps = std::numeric_limits<T>::epsilon();
   auto mp_backward_error = [](std::vector<T> const& p, cpp_complex_50 z)
   {
      std::size_t n = p.size() - 1;
      bool reversed = abs(z) > 1;
      cpp_complex_50 x = reversed ? cpp_complex_50(T(1) / z) : z;
      cpp_complex_50 value(reversed ? p[0] : p[n]);
      T scale = abs(value);
      for(std::size_t i = 1; i <= n; ++i)
      {
         T c = reversed ? p[i] : p[n - i];
         value = value * x + c;
         scale = scale * abs(x) + abs(c);
      }
      return T(abs(value) / scale);
   };

   // x^2 - 2: +-sqrt(2) to the last few bits.
   std::vector<T> two{-2, 0, 1};
   for(auto const& roots : {boost::math::tools::polynomial_roots(two), boost::math::tools::polynomial_roots_companion_matrix(two)})
   {
      CHECK_EQUAL(roots.size(), std::size_t(2));
      for(auto const& z : roots)
      {
         CHECK_LE(T(abs(abs(z.real()) - sqrt(T(2)))), 4 * eps * sqrt(T(2)));
         CHECK_LE(T(abs(z.imag())), 4 * eps);
      }
   }

   // A type with expression templates on, whose arithmetic yields expression objects rather than numbers.
   using D = boost::multiprecision::cpp_dec_float_50;
   std::vector<D> two_dec{-2, 0, 1};
   for(auto const& roots : {boost::math::tools::polynomial_roots(two_dec), boost::math::tools::polynomial_roots_companion_matrix(two_dec)})
   {
      CHECK_EQUAL(roots.size(), std::size_t(2));
      for(auto const& z : roots)
         CHECK_LE(D(abs(abs(z.real()) - sqrt(D(2)))), 16 * std::numeric_limits<D>::epsilon());
   }

   // Random coefficients and a repeated root: every root passes the same acceptance test as for double.
   std::mt19937_64 generator(0xbee5);
   std::normal_distribution<double> normal;
   std::vector<T> kac(31);
   for(auto& c : kac)
      c = normal(generator);
   std::vector<T> repeated{2, -3, 0, 1}; // (x - 1)^2 (x + 2)
   for(auto const& p : {kac, repeated})
   {
      auto roots = boost::math::tools::polynomial_roots(p);
      CHECK_EQUAL(roots.size() + 1, p.size());
      for(auto const& z : roots)
         CHECK_LE(mp_backward_error(p, z), T(16 * (p.size() - 1)) * eps);
   }

   // The companion QR is normwise backward stable: |p(z)| / (||p|| ||(1, z, ..., z^n)||).
   auto companion = boost::math::tools::polynomial_roots_companion_matrix(kac);
   CHECK_EQUAL(companion.size() + 1, kac.size());
   T norm = 0;
   for(auto const& c : kac)
      norm += c * c;
   for(auto const& z : companion)
   {
      bool reversed = abs(z) > 1;
      cpp_complex_50 x = reversed ? cpp_complex_50(T(1) / z) : z;
      cpp_complex_50 value(reversed ? kac[0] : kac.back());
      T powers = 1;
      for(std::size_t i = 1; i < kac.size(); ++i)
      {
         value = value * x + (reversed ? kac[i] : kac[kac.size() - 1 - i]);
         powers = powers * T(x.real() * x.real() + x.imag() * x.imag()) + 1;
      }
      CHECK_LE(T(abs(value) / sqrt(norm * powers)), T(64 * kac.size()) * eps);
   }
}

} // namespace

int main()
{
   using boost::math::tools::polynomial_roots;

   auto quadratic = polynomial_roots(std::vector<double>{1, 0, 1});
   check_residuals({1, 0, 1}, quadratic);
   CHECK_EQUAL(quadratic.size(), std::size_t(2));

   std::vector<double> with_zero_roots{0, 0, -2, 1};
   auto zero_roots = polynomial_roots(with_zero_roots);
   check_residuals(with_zero_roots, zero_roots);
   CHECK_EQUAL(std::count(zero_roots.begin(), zero_roots.end(), std::complex<double>(0, 0)), std::ptrdiff_t(2));

   std::mt19937_64 generator(0x5eed);
   std::uniform_real_distribution<double> distribution(-2, 2);
   for(unsigned degree = 2; degree <= 32; ++degree)
   {
      std::vector<double> known(degree);
      for(auto& root : known)
         root = distribution(generator);
      auto p = polynomial_from_real_roots(known);
      check_residuals(p, polynomial_roots(p));
   }

   // A sparse polynomial exercises the finite radial bounds needed when the
   // Newton polygon has a single edge.
   std::vector<double> roots_of_unity(257);
   roots_of_unity.front() = -1;
   roots_of_unity.back() = 1;
   check_residuals(roots_of_unity, polynomial_roots(roots_of_unity), 2e-8);

   // Random coefficients of high degree: an Aberth step can throw a root to |z| ~ 2.5, where Horner's
   // rule overflows at this degree and one non-finite root used to poison all the others.
   std::normal_distribution<double> normal;
   std::vector<double> kac(1001);
   for(auto& c : kac)
      c = normal(generator);
   check_residuals(kac, polynomial_roots(kac));

   // Wilkinson's polynomial of degree 15: every root found once, despite condition numbers ~1e10.
   std::vector<double> integers(15);
   for(std::size_t i = 0; i < integers.size(); ++i)
      integers[i] = double(i + 1);
   auto wilkinson = polynomial_roots(polynomial_from_real_roots(integers));
   CHECK_EQUAL(wilkinson.size(), integers.size());
   std::vector<int> found(integers.size() + 1, 0);
   for(auto z : wilkinson)
   {
      long k = std::lround(z.real());
      CHECK_LE(std::abs(z - std::complex<double>(double(k), 0)), 1e-4);
      if(k >= 1 && k <= long(integers.size()))
         ++found[k];
   }
   for(std::size_t k = 1; k <= integers.size(); ++k)
      CHECK_EQUAL(found[k], 1);

   // A close pair must not be merged into one root.
   auto close = polynomial_roots(polynomial_from_real_roots({1, 1 + 1e-5, -2}));
   std::vector<double> close_real;
   for(auto z : close)
      close_real.push_back(z.real());
   std::sort(close_real.begin(), close_real.end());
   CHECK_EQUAL(close.size(), std::size_t(3));
   CHECK_LE(std::abs(close_real[1] - 1), 1e-9);
   CHECK_LE(std::abs(close_real[2] - (1 + 1e-5)), 1e-9);

   // (z^2 + 1)^8: the piecewise pass leaves this cluster to the global fallback, whose roots must pass
   // the same backward-error test as the others.
   std::vector<double> cluster{1, 0, 8, 0, 28, 0, 56, 0, 70, 0, 56, 0, 28, 0, 8, 0, 1};
   check_residuals(cluster, polynomial_roots(cluster), 16 * 16 * std::numeric_limits<double>::epsilon());

   // Multiple roots of every kind, (z - c)^m, (z^2 + c)^m and (z^2 - z + c)^m: each root must pass the
   // acceptance test, which needs the fallback to stop on the residual and not on a noisy small step.
   for(int m = 2; m <= 10; ++m)
      for(double c : {0.25, 0.7, 1.0, 1.3, 3.0})
      {
         std::vector<double> factors[3] = {{-c, 1}, {c, 0, 1}, {c, -1, 1}};
         for(auto const& factor : factors)
         {
            std::vector<double> p(1, 1);
            for(int i = 0; i < m; ++i)
            {
               std::vector<double> next(p.size() + factor.size() - 1);
               for(std::size_t j = 0; j < p.size(); ++j)
                  for(std::size_t k = 0; k < factor.size(); ++k)
                     next[j + k] += p[j] * factor[k];
               p.swap(next);
            }
            check_residuals(p, polynomial_roots(p), 16 * double(p.size() - 1) * std::numeric_limits<double>::epsilon());
         }
      }

   // (z - 1)^4 + 2^-51 has no real roots, and its roots come in conjugate pairs; a cluster's inclusion
   // discs reach the real axis, so snapping on that alone made two of them real.
   std::vector<double> perturbed{1.0000000000000004, -4, 6, -4, 1};
   auto no_real = polynomial_roots(perturbed);
   check_residuals(perturbed, no_real);
   CHECK_EQUAL(std::count_if(no_real.begin(), no_real.end(), [](std::complex<double> z) { return z.imag() > 0; }), std::ptrdiff_t(2));
   CHECK_EQUAL(std::count_if(no_real.begin(), no_real.end(), [](std::complex<double> z) { return z.imag() < 0; }), std::ptrdiff_t(2));

   // Any random access container: (x - 1)(x - 2).
   std::array<double, 3> array_coefficients{2, -3, 1};
   for(auto const& roots : {polynomial_roots(array_coefficients), boost::math::tools::polynomial_roots_companion_matrix(array_coefficients)})
   {
      CHECK_EQUAL(roots.size(), std::size_t(2));
      for(auto z : roots)
         CHECK_LE((std::min)(std::abs(z - 1.0), std::abs(z - 2.0)), 16 * std::numeric_limits<double>::epsilon());
   }
#ifdef __cpp_lib_span
   std::span<const double> span_coefficients(array_coefficients);
   CHECK_EQUAL(polynomial_roots(span_coefficients).size(), std::size_t(2));
   CHECK_EQUAL(boost::math::tools::polynomial_roots_companion_matrix(span_coefficients).size(), std::size_t(2));
#endif

   CHECK_THROW(polynomial_roots(std::vector<double>{0, 0}), std::domain_error);
   CHECK_THROW(polynomial_roots(std::vector<double>{1, std::numeric_limits<double>::infinity()}), std::domain_error);

   // The companion QR: n roots, each with a small normwise backward error.
   using boost::math::tools::polynomial_roots_companion_matrix;
   auto check_companion = [](std::vector<double> const& p)
   {
      auto roots = polynomial_roots_companion_matrix(p);
      CHECK_EQUAL(roots.size() + 1, p.size());
      for(auto root : roots)
      {
         CHECK_TRUE(std::isfinite(root.real()));
         CHECK_TRUE(std::isfinite(root.imag()));
         CHECK_LE(normwise_backward_error(p, root), 64 * double(p.size()) * std::numeric_limits<double>::epsilon());
      }
      return roots;
   };
   check_companion({1, 0, 1});
   check_companion({-1, 1});
   auto companion_zero_roots = check_companion(with_zero_roots);
   CHECK_EQUAL(std::count(companion_zero_roots.begin(), companion_zero_roots.end(), std::complex<double>(0, 0)), std::ptrdiff_t(2));
   for(unsigned degree = 2; degree <= 32; ++degree)
   {
      std::vector<double> known(degree);
      for(auto& root : known)
         root = distribution(generator);
      check_companion(polynomial_from_real_roots(known));
   }
   // z^256 + 1: the trailing blocks are nilpotent, so only the exceptional shift makes progress.
   check_companion(roots_of_unity);
   check_companion(kac);
   check_companion(polynomial_from_real_roots(integers));
   // The scaling x = s w keeps the scaled coefficients finite when |a_0 / a_n|^(1/n) is far from 1.
   check_companion({1e300, 0, 0, 0, 1e-300});

   CHECK_THROW(polynomial_roots_companion_matrix(std::vector<double>{0, 0}), std::domain_error);
   CHECK_THROW(polynomial_roots_companion_matrix(std::vector<double>{1, std::numeric_limits<double>::quiet_NaN()}), std::domain_error);

   test_prepare_coefficients();
   test_multiprecision();
   test_polish();
   test_compensated_radii();
   test_user_polish();

   return boost::math::test::report_errors();
}

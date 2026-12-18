//  (C) Copyright Nick Thompson 2026.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#ifndef BOOST_MATH_DISTRIBUTIONS_INVERSE_TRANSFORM_SAMPLER_HPP
#define BOOST_MATH_DISTRIBUTIONS_INVERSE_TRANSFORM_SAMPLER_HPP

#ifdef _MSC_VER
#pragma once
#endif

#include <boost/math/tools/config.hpp>
#include <boost/math/tools/precision.hpp>

#ifndef BOOST_MATH_BUILD_MODULE
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <limits>
#include <random>
#include <type_traits>
#include <utility>
#include <vector>
#endif

#include <boost/math/distributions/complement.hpp>
#include <boost/math/special_functions/fpclassify.hpp>
#include <boost/math/special_functions/next.hpp>
#include <boost/math/tools/bit.hpp>
#include <boost/math/tools/is_detected.hpp>

BOOST_MATH_NAMESPACE_BEGIN namespace detail {

// 64 random bits from a uniform random bit generator.
template <class URBG>
inline std::uint64_t random_word(URBG& g)
{
   constexpr std::uint64_t range = static_cast<std::uint64_t>((URBG::max)() - (URBG::min)());
   if (range == (std::numeric_limits<std::uint64_t>::max)())
   {
      return static_cast<std::uint64_t>(g() - (URBG::min)());
   }
   if (range == (std::numeric_limits<std::uint32_t>::max)())
   {
      const std::uint64_t high = static_cast<std::uint64_t>(g() - (URBG::min)());
      return (high << 32) | static_cast<std::uint64_t>(g() - (URBG::min)());
   }
   return std::uniform_int_distribution<std::uint64_t>()(g);
}

template <class Distribution>
using stein_score_t = decltype(stein_score(std::declval<const Distribution&>(), std::declval<const typename Distribution::value_type&>()));

template <class Distribution>
inline typename Distribution::value_type stein_score_or_zero(const Distribution& dist, const typename Distribution::value_type& x, const std::true_type&)
{
   return stein_score(dist, x);
}

template <class Distribution>
inline typename Distribution::value_type stein_score_or_zero(const Distribution&, const typename Distribution::value_type&, const std::false_type&)
{
   return 0;
}

// The quantile and the probability of the lower or upper tail, found as a non-member of the distribution.
template <class Distribution, class T>
inline T tail_quantile(const Distribution& dist, bool upper, const T& v)
{
   return upper ? quantile(complement(dist, v)) : quantile(dist, v);
}

template <class Distribution, class T>
inline T tail_probability(const Distribution& dist, bool upper, const T& x)
{
   return upper ? cdf(complement(dist, x)) : cdf(dist, x);
}

// One polynomial piece of the table. It is here, not in the class, so that argument dependent lookup on a
// std::vector of them does not find boost::math::swap.
template <class Real>
struct quantile_piece
{
   Real c[6];
   Real operator()(const Real& t) const { return c[0] + t * (c[1] + t * (c[2] + t * (c[3] + t * (c[4] + t * c[5])))); }
};

} // namespace detail

//
// Samples a continuous distribution by inversion, from a table of its quantile made by the constructor: see the
// documentation for the table. With v the probability of the nearer tail, each of the first 16 binades
// [2^-(k+2), 2^-(k+1)) of v is cut into 2^n equal pieces, on each of which the quantile is a quintic in v (a cubic,
// if the distribution has no stein_score). Elsewhere the distribution's own quantile is called.
//
// The distribution is any type with a value_type, which is the type of the samples, and the non-member functions
// pdf, cdf and quantile, with their complements.
//
BOOST_MATH_EXPORT template <class Distribution>
class inverse_transform_sampler
{
public:
   using result_type = typename Distribution::value_type;

   explicit inverse_transform_sampler(const Distribution& dist, const result_type& tolerance = result_type(1e-6f))
      : dist_(dist)
   {
      for (int upper = 0; upper < 2; ++upper)
      {
         for (int k = 0; k < binades; ++k)
         {
            tabulate(upper != 0, k, tolerance);
         }
      }
   }

   // The sample is the quantile at word / 2^64, where word is the 64 bits the generator gives: a monotone function of
   // them, in which the complement of the word gives the sample at the complement of the probability.
   template <class URBG>
   result_type operator()(URBG& g) const
   {
      // The top bit is the tail, the leading zeros of the rest are the binade, and the 52 bits after them the place.
      const std::uint64_t word = detail::random_word(g);
      const bool upper = (word >> 63) != 0;
      const std::uint64_t rest = (upper ? ~word : word) << 1;
      int k = tools::countl_zero(rest);
      std::uint64_t place = k < 63 ? (rest << (k + 1)) >> 12 : 0;
      if (k > 10)
      {
         // One sample in 2048 has fewer than 52 bits left for its place: draw them, and if there are none at all,
         // go on counting zeros for the binade.
         if (rest == 0)
         {
            int zeros;
            k = 63;
            do
            {
               zeros = tools::countl_zero(detail::random_word(g));
               k += zeros;
            } while (zeros == 64 && k < 16384);
         }
         place |= detail::random_word(g) >> (k < 62 ? 74 - k : 12);
      }
      return at(upper, k, place);
   }

   // The tabulated quantile at the probability p, in (0, 1): a monotone function of p.
   result_type quantile(const result_type& p) const
   {
      using std::frexp;
      using std::ldexp;
      const bool upper = p > result_type(0.5f);
      const result_type v = upper ? result_type(1 - p) : p;
      if (!(v > 0))
      {
         // Not in (0, 1): what the distribution's own quantile does, under its policy.
         return detail::tail_quantile(dist_, upper, v);
      }
      if (v == result_type(0.5f))
      {
         return at(upper, 0, (std::uint64_t(1) << 52) - 1);
      }
      // v = 2^-(k+2) (1 + place 2^-52)
      int exponent;
      const result_type mantissa = frexp(v, &exponent);
      return at(upper, -exponent - 1, static_cast<std::uint64_t>(ldexp(2 * mantissa - 1, 52)));
   }

   // The number of polynomial pieces in the table.
   std::size_t size() const { return pieces_.size(); }

private:
   using Real = result_type;
   static constexpr int binades = 16;
   static constexpr int max_log2_pieces = 8;

   using piece = detail::quantile_piece<Real>;
   // log2_pieces < 0: not tabulated. scale takes the low bits of the place to [0, 1).
   struct binade
   {
      std::size_t first;
      int log2_pieces;
      Real scale;
   };
   // The quantile at v = 2^-(k+2) (1 + place 2^-52), in the lower or upper tail.
   Real at(bool upper, int k, std::uint64_t place) const
   {
      if (k < binades)
      {
         const binade& b = binades_[upper][k];
         if (b.log2_pieces >= 0)
         {
            const int shift = 52 - b.log2_pieces;
            const Real t = static_cast<Real>(place & ((std::uint64_t(1) << shift) - 1)) * b.scale;
            return pieces_[b.first + static_cast<std::size_t>(place >> shift)](t);
         }
      }
      return exact(upper, k, place);
   }
   // The distribution's own quantile there: kept out of line, since it is rare and at() is not.
   BOOST_MATH_NOINLINE Real exact(bool upper, int k, std::uint64_t place) const
   {
      using std::ldexp;
      if (std::numeric_limits<Real>::is_specialized)
      {
         k = (std::min)(k, -std::numeric_limits<Real>::min_exponent - 2);
      }
      return detail::tail_quantile(dist_, upper, Real(ldexp(1 + ldexp(static_cast<Real>(place), -52), -(k + 2))));
   }

   struct knot
   {
      Real v, x, d1, d2;
   };

   using has_score = tools::is_detected<detail::stein_score_t, Distribution>;

   // The quantile at v and its first two derivatives there. In the upper tail the quantile falls as v grows.
   knot knot_at(bool upper, const Real& v) const
   {
      knot result;
      result.v = v;
      result.x = detail::tail_quantile(dist_, upper, v);
      result.d1 = (upper ? -1 : 1) / pdf(dist_, result.x);
      // At the median the two tails meet, and the score may jump, as the Laplace distribution's does: take it an
      // ulp into this tail.
      const Real inside = v < 0.5f ? result.x : upper ? float_next(result.x) : float_prior(result.x);
      result.d2 = -detail::stein_score_or_zero(dist_, inside, has_score()) * result.d1 * result.d1;
      return result;
   }

   // The polynomial on [a.v, b.v], in t from 0 to 1. False if it is not monotone or misses the tolerance.
   bool fit(bool upper, const knot& a, const knot& b, const Real& tolerance, piece& result) const
   {
      using std::fabs;
      const Real h = b.v - a.v;
      const Real rise = b.x - a.x;
      if (rise == 0)
      {
         // The quantile is the same number at both ends: a constant.
         result = piece{ { a.x, 0, 0, 0, 0, 0 } };
         return true;
      }
      const Real m0 = h * a.d1, m1 = h * b.d1, c0 = h * h * a.d2, c1 = h * h * b.d2;
      Real c[6] = { a.x, 0, 0, 0, 0, 0 };
      // The Bernstein coefficients of the derivative, other than m0 and m1, which have the sign of the tail.
      Real bernstein[3] = { 0, 0, 0 };
      if (has_score::value)
      {
         c[1] = m0;
         c[2] = c0 / 2;
         c[3] = 10 * rise - 6 * m0 - 4 * m1 - (3 * c0 - c1) / 2;
         c[4] = -15 * rise + 8 * m0 + 7 * m1 + (3 * c0 - 2 * c1) / 2;
         c[5] = 6 * rise - 3 * (m0 + m1) - (c0 - c1) / 2;
         bernstein[0] = m0 + c0 / 4;
         bernstein[1] = 5 * rise - 2 * (m0 + m1) - (c0 - c1) / 4;
         bernstein[2] = m1 - c1 / 4;
      }
      else
      {
         c[1] = m0;
         c[2] = 3 * rise - 2 * m0 - m1;
         c[3] = -2 * rise + m0 + m1;
         bernstein[1] = 3 * rise - m0 - m1;
      }
      for (int i = 0; i < 6; ++i)
      {
         if (!(BOOST_MATH_NAMESPACE::isfinite)(c[i]))
         {
            return false;
         }
         result.c[i] = c[i];
      }
      for (const Real& coefficient : bernstein)
      {
         if (upper ? coefficient > 0 : coefficient < 0)
         {
            return false;
         }
      }
      const Real ulps = tools::epsilon<Real>();
      for (int i = 1; i < 8; ++i)
      {
         const Real x = result(Real(i) / 8);
         const Real v = a.v + h * i / 8;
         if (fabs(detail::tail_probability(dist_, upper, x) - v) <= tolerance * v)
         {
            continue;
         }
         const Real exact = detail::tail_quantile(dist_, upper, v);
         if (!(fabs(x - exact) <= ulps * fabs(exact)))
         {
            return false;
         }
      }
      return true;
   }

   bool fit(bool upper, int k, int log2_pieces, const Real& tolerance, std::vector<piece>& result) const
   {
      using std::ldexp;
      const Real low = ldexp(Real(1), -(k + 2));
      const int n = 1 << log2_pieces;
      result.resize(static_cast<std::size_t>(n));
      knot left = knot_at(upper, low);
      for (int j = 0; j < n; ++j)
      {
         const knot right = knot_at(upper, Real(low + low * (j + 1) / n));
         if (!fit(upper, left, right, tolerance, result[static_cast<std::size_t>(j)]))
         {
            return false;
         }
         left = right;
      }
      return true;
   }

   void tabulate(bool upper, int k, const Real& tolerance)
   {
      using std::ldexp;
      binade& b = binades_[upper][k];
      b.first = pieces_.size();
      b.log2_pieces = -1;
      b.scale = 0;
      std::vector<piece> trial;
      for (int log2_pieces = 0; log2_pieces <= max_log2_pieces; ++log2_pieces)
      {
         bool fits = false;
#ifndef BOOST_MATH_NO_EXCEPTIONS
         try
#endif
         {
            fits = fit(upper, k, log2_pieces, tolerance, trial);
         }
#ifndef BOOST_MATH_NO_EXCEPTIONS
         catch (const std::exception&)
         {
            // A trial polynomial can leave the support, and the density can overflow at the end of it.
         }
#endif
         if (fits)
         {
            b.log2_pieces = log2_pieces;
            b.scale = ldexp(Real(1), log2_pieces - 52);
            pieces_.insert(pieces_.end(), trial.begin(), trial.end());
            return;
         }
      }
   }

   Distribution dist_;
   std::vector<piece> pieces_;
   binade binades_[2][binades];
};

#if !defined(__cpp_inline_variables) || (__cpp_inline_variables < 201606L)
template <class Distribution>
constexpr int inverse_transform_sampler<Distribution>::binades;
template <class Distribution>
constexpr int inverse_transform_sampler<Distribution>::max_log2_pieces;
#endif

BOOST_MATH_NAMESPACE_END

#endif // BOOST_MATH_DISTRIBUTIONS_INVERSE_TRANSFORM_SAMPLER_HPP

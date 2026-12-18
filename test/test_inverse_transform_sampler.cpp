//  (C) Copyright Nick Thompson 2026.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#include "math_unit_test.hpp"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <random>
#include <type_traits>
#include <vector>
#include <boost/math/distributions/beta.hpp>
#include <boost/math/distributions/fisher_f.hpp>
#include <boost/math/distributions/gamma.hpp>
#include <boost/math/distributions/inverse_transform_sampler.hpp>
#include <boost/math/distributions/laplace.hpp>
#include <boost/math/distributions/normal.hpp>
#include <boost/math/distributions/students_t.hpp>
#include <boost/multiprecision/cpp_bin_float.hpp>

using boost::math::inverse_transform_sampler;

// A generator that hands out the words it is given, so that a test chooses the tail, the binade and the place in it.
struct scripted
{
   using result_type = std::uint64_t;
   static constexpr result_type min() { return 0; }
   static constexpr result_type max() { return ~result_type(0); }
   std::vector<std::uint64_t> words;
   std::size_t next = 0;
   result_type operator()() { return words[next++ % words.size()]; }
};

// The words that make the sampler draw at v = 2^-(k+2) (1 + place 2^-52) in the lower or upper tail.
scripted at(bool upper, int k, std::uint64_t place)
{
   scripted g;
   if (k <= 10)
   {
      g.words = { (std::uint64_t(1) << (62 - k)) | (place << (10 - k)) };
   }
   else if (k <= 62)
   {
      // The first word holds the top 62 - k bits of the place, and the next one the others.
      g.words = { (std::uint64_t(1) << (62 - k)) | (k < 62 ? place >> (k - 10) : 0), place << (74 - k) };
   }
   else
   {
      g.words = { 0 };
      for (k -= 63; k >= 64; k -= 64)
      {
         g.words.push_back(0);
      }
      g.words.push_back(std::uint64_t(1) << (63 - k));
      g.words.push_back(place << 12);
   }
   if (upper)
   {
      g.words[0] = ~g.words[0];
   }
   return g;
}

// With has_score, the table is of quintics, and the tolerance is met with fewer pieces than max_pieces.
template <class Distribution>
void test_accuracy(const Distribution& dist, double tolerance, std::size_t max_pieces)
{
   const inverse_transform_sampler<Distribution> sampler(dist, tolerance);
   CHECK_LE(std::size_t(32), sampler.size());
   CHECK_LE(sampler.size(), max_pieces);
   std::mt19937_64 places(1234);
   for (int upper = 0; upper < 2; ++upper)
   {
      for (int k : { 0, 1, 2, 3, 5, 8, 10, 11, 12, 15, 16, 17, 40, 61, 62, 63, 64, 75, 200 })
      {
         double previous = upper ? std::numeric_limits<double>::infinity() : -std::numeric_limits<double>::infinity();
         std::vector<std::uint64_t> sorted(64);
         for (auto& place : sorted)
         {
            place = places() >> 12;
         }
         std::sort(sorted.begin(), sorted.end());
         for (std::uint64_t place : sorted)
         {
            scripted g = at(upper != 0, k, place);
            const double x = sampler(g);
            const double v = std::ldexp(1 + std::ldexp(static_cast<double>(place), -52), -(k + 2));
            const double exact = upper ? quantile(complement(dist, v)) : quantile(dist, v);
            if (k >= 16)
            {
               // Beyond the table, the distribution's own quantile.
               CHECK_EQUAL(exact, x);
               continue;
            }
            const double p = upper ? cdf(complement(dist, x)) : cdf(dist, x);
            if (std::fabs(x - exact) > 8 * std::numeric_limits<double>::epsilon() * std::fabs(exact))
            {
               CHECK_LE(std::fabs(p / v - 1), 2 * tolerance);
            }
            // The same quantile by its probability.
            const double by_probability = sampler.quantile(upper ? 1 - v : v);
            if (upper)
            {
               // 1 - v is rounded, to a relative error in v of 2^(k - 51).
               CHECK_LE(std::fabs((upper ? cdf(complement(dist, by_probability)) : cdf(dist, by_probability)) / v - 1), 2 * tolerance + std::ldexp(1.0, k - 50));
            }
            else
            {
               CHECK_EQUAL(x, by_probability);
            }
            // Monotone, to within the rounding of the polynomial.
            const double slack = 4 * std::numeric_limits<double>::epsilon() * std::fabs(x);
            CHECK_TRUE(upper ? x <= previous + slack : x >= previous - slack);
            previous = x;
         }
      }
   }
}

// The Kolmogorov-Smirnov distance of n samples from the distribution, times sqrt(n): above 2 once in 1500 tests.
template <class Distribution, class URBG>
double kolmogorov_smirnov(const Distribution& dist, const inverse_transform_sampler<Distribution>& sampler, URBG& g, std::size_t n)
{
   std::vector<typename Distribution::value_type> samples(n);
   for (auto& x : samples)
   {
      x = sampler(g);
   }
   std::sort(samples.begin(), samples.end());
   double distance = 0;
   for (std::size_t i = 0; i < n; ++i)
   {
      const double p = static_cast<double>(cdf(dist, samples[i]));
      distance = (std::max)({ distance, p - static_cast<double>(i) / n, static_cast<double>(i + 1) / n - p });
   }
   return distance * std::sqrt(static_cast<double>(n));
}

void test_samples()
{
   using boost::math::normal_distribution;
   const std::size_t n = 200000;
   {
      const boost::math::gamma_distribution<double> dist(2.5, 3);
      const inverse_transform_sampler<boost::math::gamma_distribution<double>> sampler(dist);
      std::mt19937_64 g64(42);
      CHECK_LE(kolmogorov_smirnov(dist, sampler, g64, n), 2.0);
      // Two words of a 32 bit generator, and a generator whose range is not a power of two.
      std::mt19937 g32(42);
      CHECK_LE(kolmogorov_smirnov(dist, sampler, g32, n), 2.0);
      std::minstd_rand odd(42);
      CHECK_LE(kolmogorov_smirnov(dist, sampler, odd, n), 2.0);
   }
   {
      // The samples have the distribution's value_type.
      const normal_distribution<float> dist_f(1, 2);
      const inverse_transform_sampler<normal_distribution<float>> sampler_f(dist_f);
      CHECK_TRUE((std::is_same<decltype(sampler_f)::result_type, float>::value));
      std::mt19937_64 g(7);
      CHECK_LE(kolmogorov_smirnov(dist_f, sampler_f, g, n), 2.0);
      const normal_distribution<double> dist(1, 2);
      for (int i = 1; i < 1024; ++i)
      {
         const float p = i / 1024.0f;
         CHECK_LE(std::fabs(cdf(dist, static_cast<double>(sampler_f.quantile(p))) / p - 1), 2e-5);
      }

      using boost::multiprecision::cpp_bin_float_50;
      const normal_distribution<cpp_bin_float_50> dist_mp(1, 2);
      const inverse_transform_sampler<normal_distribution<cpp_bin_float_50>> sampler_mp(dist_mp);
      const inverse_transform_sampler<normal_distribution<double>> sampler(dist);
      CHECK_EQUAL(sampler.size(), sampler_mp.size());
#ifdef __cpp_deduction_guides
      const inverse_transform_sampler deduced(dist_f, 1e-4f);
      CHECK_TRUE((std::is_same<decltype(deduced)::result_type, float>::value));
#endif
      std::mt19937_64 g1(9), g2(9);
      for (int i = 0; i < 200; ++i)
      {
         CHECK_ABSOLUTE_ERROR(sampler(g1), static_cast<double>(sampler_mp(g2)), 1e-5);
      }
   }
}

void test_quantile()
{
   const boost::math::normal_distribution<double> dist(0, 1);
   const inverse_transform_sampler<boost::math::normal_distribution<double>> sampler(dist);
   double previous = -std::numeric_limits<double>::infinity();
   for (int i = 1; i < 4096; ++i)
   {
      const double x = sampler.quantile(i / 4096.0);
      CHECK_LE(std::fabs(cdf(dist, x) / (i / 4096.0) - 1), 2e-6);
      CHECK_TRUE(x > previous);
      previous = x;
   }
   CHECK_ABSOLUTE_ERROR(0.0, sampler.quantile(0.5), 1e-15);
   // A sample is the quantile at word / 2^64, so the complement of the word gives the antithetic sample.
   std::mt19937_64 words(5);
   for (int i = 0; i < 1000; ++i)
   {
      const std::uint64_t word = words() | 0xFFF000u;
      scripted g{ { word } }, antithetic{ { ~word } };
      const double x = sampler(g);
      CHECK_ABSOLUTE_ERROR(sampler.quantile(std::ldexp(static_cast<double>(word >> 11), -53)), x, 1e-9);
      CHECK_ABSOLUTE_ERROR(-x, sampler(antithetic), 1e-14);
   }
   // Outside (0, 1) it is the distribution's own quantile.
   CHECK_THROW(sampler.quantile(0.0), std::overflow_error);
   CHECK_THROW(sampler.quantile(1.0), std::overflow_error);
   CHECK_THROW(sampler.quantile(1.5), std::domain_error);
   CHECK_THROW(sampler.quantile(std::numeric_limits<double>::quiet_NaN()), std::domain_error);
}

int main()
{
   test_quantile();
   // Quintics, as these distributions have a stein_score: four pieces to a binade.
   test_accuracy(boost::math::normal_distribution<double>(0, 1), 1e-6, 128);
   test_accuracy(boost::math::normal_distribution<double>(-3, 0.25), 1e-9, 1024);
   test_accuracy(boost::math::gamma_distribution<double>(2.5, 1), 1e-6, 128);
   test_accuracy(boost::math::gamma_distribution<double>(0.5, 2), 1e-6, 128);
   test_accuracy(boost::math::beta_distribution<double>(2, 3), 1e-6, 128);
   test_accuracy(boost::math::students_t_distribution<double>(3), 1e-6, 128);
   // The score jumps at the median, where the tails meet.
   test_accuracy(boost::math::laplace_distribution<double>(1, 2), 1e-6, 128);
   // Cubics, as this one has none.
   test_accuracy(boost::math::fisher_f_distribution<double>(4, 7), 1e-6, 512);
   test_samples();
   return boost::math::test::report_errors();
}

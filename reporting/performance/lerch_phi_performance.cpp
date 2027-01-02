//  Copyright Salvatore Pennacchio 2026.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

// Google Benchmark of boost::math::lerch_phi and lerch_polylog for float (without promotion), double and long double. The inputs of
// every benchmark are drawn once, outside of the timed loop (256 points, a fixed seed), and the loop cycles through them. The counter
// "answered" is the share of the points on which the function returns a value.
//
//   inside      abs(z) in [0.05, 0.9], a in [0.1, 20]
//   near_one    abs(z - 1) in [0.01, 0.4], a in [0.2, 4]
//   circle      abs(z) in [0.95, 1.05], a in [0.2, 10]
//   outside     abs(z) in [1.2, 4], a in [0.2, 10]
//   large_a     abs(z) in [0.3, 3], a in [250, 2000]
//   large_s     abs(z) in [0.3, 1.1], Re s in [2, 25], Im s in [10, 25]
//   polylog     lerch_polylog(s, z), abs(z) in [0.05, 4]
//
// Elsewhere s is uniform in [-4, 8] x [-8, 8].
//
// Build: g++ -std=c++17 -O3 -I<boost> lerch_phi_performance.cpp -lbenchmark -lpthread

#include <benchmark/benchmark.h>
#include <cmath>
#include <complex>
#include <cstddef>
#include <random>
#include <string>
#include <vector>
#include <boost/math/special_functions/fpclassify.hpp>
#include <boost/math/special_functions/lerch_phi.hpp>

namespace {

using ignore_all = boost::math::policies::policy<boost::math::policies::promote_float<false>,
                                                 boost::math::policies::domain_error<boost::math::policies::ignore_error>,
                                                 boost::math::policies::evaluation_error<boost::math::policies::ignore_error>,
                                                 boost::math::policies::overflow_error<boost::math::policies::ignore_error>,
                                                 boost::math::policies::underflow_error<boost::math::policies::ignore_error>>;

enum domain { inside, near_one, circle, outside, large_a, large_s, polylog };

constexpr std::size_t count = 256;

double uniform(std::mt19937_64& g, double lo, double hi) { return std::uniform_real_distribution<double>(lo, hi)(g); }
double log_uniform(std::mt19937_64& g, double lo, double hi) { return std::exp(uniform(g, std::log(lo), std::log(hi))); }

template <class T>
struct point
{
   std::complex<T> z, s;
   T a;
};

template <class T>
std::vector<point<T>> make_inputs(int d)
{
   std::mt19937_64 g(20261222u + static_cast<unsigned>(d));
   std::vector<point<T>> in;
   for (std::size_t i = 0; i < count; ++i)
   {
      const double r_lo[] = {0.05, 0.01, 0.95, 1.2, 0.3, 0.3, 0.05}, r_hi[] = {0.9, 0.4, 1.05, 4, 3, 1.1, 4};
      const double a_lo[] = {0.1, 0.2, 0.2, 0.2, 250, 0.5, 1}, a_hi[] = {20, 4, 10, 10, 2000, 5, 1};
      std::complex<double> z = std::polar(log_uniform(g, r_lo[d], r_hi[d]), uniform(g, -3.14159265358979, 3.14159265358979));
      if (d == near_one)
      {
         z += 1.0;
      }
      const double sr = d == large_s ? uniform(g, 2, 25) : uniform(g, -4, 8);
      const double si = d == large_s ? uniform(g, 10, 25) : uniform(g, -8, 8);
      const double a = d == polylog ? 1.0 : log_uniform(g, a_lo[d], a_hi[d]);
      in.push_back({std::complex<T>(static_cast<T>(z.real()), static_cast<T>(z.imag())), std::complex<T>(static_cast<T>(sr), static_cast<T>(si)), static_cast<T>(a)});
   }
   return in;
}

template <class T>
void lerch(benchmark::State& state, int d)
{
   const auto in = make_inputs<T>(d);
   std::size_t i = 0, answered = 0, total = 0;
   for (auto _ : state)
   {
      std::complex<T> v = d == polylog ? boost::math::lerch_polylog(in[i].s, in[i].z, ignore_all()) : boost::math::lerch_phi(in[i].z, in[i].s, in[i].a, ignore_all());
      benchmark::DoNotOptimize(v);
      answered += (boost::math::isfinite)(v.real()) ? 1 : 0;
      ++total;
      i = (i + 1) % count;
   }
   state.counters["answered"] = static_cast<double>(answered) / static_cast<double>(total);
}

template <class T>
void register_type(const std::string& type)
{
   const char* names[] = {"inside", "near_one", "circle", "outside", "large_a", "large_s", "polylog"};
   for (int d = inside; d <= polylog; ++d)
   {
      benchmark::RegisterBenchmark((type + "/" + names[d]).c_str(), lerch<T>, d)->Unit(benchmark::kMicrosecond);
   }
}

} // namespace

int main(int argc, char** argv)
{
   register_type<float>("float");
   register_type<double>("double");
   register_type<long double>("long_double");
   benchmark::Initialize(&argc, argv);
   benchmark::RunSpecifiedBenchmarks();
   benchmark::Shutdown();
   return 0;
}

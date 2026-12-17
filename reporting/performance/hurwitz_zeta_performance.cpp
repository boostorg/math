//  Copyright Salvatore Pennacchio 2026.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

// Google Benchmark of boost::math::hurwitz_zeta, one benchmark for every branch of the function and every type. The inputs of every benchmark
// are drawn once, outside of the timed loop (1024 points, a fixed seed), and the loop cycles through them, so that the time is an average over
// the domain and not the time of one point. The counter "answered" is the share of the points of the domain on which the function returns
// a value: the others are refused (NaN with a policy that ignores the errors, which is what is timed), see the page of the function.
//
//   moderate    s = x + i y, x in [-10, 30], y in [-30, 30], a = u + i v, u in [0.05, 20], v in [-10, 10]
//   large_s     x in [-100, 100], y in [-100, 100], u in [0.05, 50] (logarithmic), v in [-10, 10]
//   large_a     like moderate, u in [20, 1e5] (logarithmic), v in [-100, 100]
//   riemann     a = 1, s as in moderate
//   real_a      s as in moderate, a real in [1e-3, 1e3] (logarithmic): complex s, real a
//   real        real s in [-10, 30], real a in [1e-3, 1e3]: the overload for real arguments
//   near_pole   hurwitz_zeta_near_one(eps, a), abs(eps) in [1e-30, 1e-2] (logarithmic), any argument, a in [0.01, 100] (logarithmic)
//   zeta        boost::math::zeta(s) for real s in [-10, 30], for comparison with the real Riemann zeta of the library
//
// Build: g++ -std=c++17 -O3 -I<boost> hurwitz_zeta_performance.cpp -lbenchmark -lpthread

#include <benchmark/benchmark.h>
#include <cmath>
#include <complex>
#include <cstddef>
#include <random>
#include <string>
#include <vector>
#include <boost/math/special_functions/fpclassify.hpp>
#include <boost/math/special_functions/hurwitz_zeta.hpp>
#include <boost/math/special_functions/zeta.hpp>
#include <boost/multiprecision/cpp_bin_float.hpp>
#include <boost/multiprecision/cpp_complex.hpp>

namespace {

using ignore_all = boost::math::policies::policy<boost::math::policies::domain_error<boost::math::policies::ignore_error>,
                                                 boost::math::policies::pole_error<boost::math::policies::ignore_error>,
                                                 boost::math::policies::evaluation_error<boost::math::policies::ignore_error>,
                                                 boost::math::policies::overflow_error<boost::math::policies::ignore_error>,
                                                 boost::math::policies::underflow_error<boost::math::policies::ignore_error>>;

enum domain { moderate, large_s, large_a, riemann, real_a, real, near_pole, riemann_zeta };

constexpr std::size_t count = 1024;

double uniform(std::mt19937_64& g, double lo, double hi) { return std::uniform_real_distribution<double>(lo, hi)(g); }
double log_uniform(std::mt19937_64& g, double lo, double hi) { return std::exp(uniform(g, std::log(lo), std::log(hi))); }

template <class T>
struct inputs
{
   std::vector<boost::math::tools::detail::complex_from_real_t<T>> s;
   std::vector<boost::math::tools::detail::complex_from_real_t<T>> a;
};

template <class T>
inputs<T> make_inputs(int d)
{
   std::mt19937_64 g(20261215u + static_cast<unsigned>(d));
   inputs<T> in;
   for (std::size_t i = 0; i < count; ++i)
   {
      double sr = 0, si = 0, ar = 1, ai = 0;
      switch (d)
      {
      case moderate:
         sr = uniform(g, -10, 30); si = uniform(g, -30, 30); ar = uniform(g, 0.05, 20); ai = uniform(g, -10, 10);
         break;
      case large_s:
         sr = uniform(g, -100, 100); si = uniform(g, -100, 100); ar = log_uniform(g, 0.05, 50); ai = uniform(g, -10, 10);
         break;
      case large_a:
         sr = uniform(g, -10, 30); si = uniform(g, -30, 30); ar = log_uniform(g, 20, 1e5); ai = uniform(g, -100, 100);
         break;
      case riemann:
         sr = uniform(g, -10, 30); si = uniform(g, -30, 30);
         break;
      case real_a:
         sr = uniform(g, -10, 30); si = uniform(g, -30, 30); ar = log_uniform(g, 1e-3, 1e3);
         break;
      case real:
         sr = uniform(g, -10, 30); ar = log_uniform(g, 1e-3, 1e3);
         break;
      case near_pole:
      {
         const double m = log_uniform(g, 1e-30, 1e-2), t = uniform(g, -3.14159265358979, 3.14159265358979);
         sr = m * std::cos(t); si = m * std::sin(t); ar = log_uniform(g, 0.01, 100); ai = uniform(g, 0, 1) < 0.5 ? uniform(g, -5, 5) : 0.0;
         break;
      }
      case riemann_zeta:
         sr = uniform(g, -10, 30);
         break;
      }
      if (d == riemann_zeta && sr > 0.999 && sr < 1.001)
      {
         sr = 2.5;
      }
      in.s.push_back(boost::math::tools::detail::complex_from_real_t<T>(static_cast<T>(sr), static_cast<T>(si)));
      in.a.push_back(boost::math::tools::detail::complex_from_real_t<T>(static_cast<T>(ar), static_cast<T>(ai)));
   }
   return in;
}

template <class C>
bool finite_value(const C& v)
{
   return (boost::math::isfinite)(v.real()) && (boost::math::isfinite)(v.imag());
}

template <class T>
void complex_arguments(benchmark::State& state, int d)
{
   const inputs<T> in = make_inputs<T>(d);
   std::size_t i = 0, answered = 0, total = 0;
   for (auto _ : state)
   {
      boost::math::tools::detail::complex_from_real_t<T> v = boost::math::hurwitz_zeta(in.s[i], in.a[i], ignore_all());
      benchmark::DoNotOptimize(v);
      answered += finite_value(v) ? 1 : 0;
      ++total;
      i = (i + 1) % count;
   }
   state.counters["answered"] = static_cast<double>(answered) / static_cast<double>(total);
}

template <class T>
void real_arguments(benchmark::State& state, int d)
{
   const inputs<T> in = make_inputs<T>(d);
   std::size_t i = 0, answered = 0, total = 0;
   for (auto _ : state)
   {
      T v = boost::math::hurwitz_zeta(in.s[i].real(), in.a[i].real(), ignore_all());
      benchmark::DoNotOptimize(v);
      answered += (boost::math::isfinite)(v) ? 1 : 0;
      ++total;
      i = (i + 1) % count;
   }
   state.counters["answered"] = static_cast<double>(answered) / static_cast<double>(total);
}

template <class T>
void near_one(benchmark::State& state, int d)
{
   const inputs<T> in = make_inputs<T>(d);
   std::size_t i = 0, answered = 0, total = 0;
   for (auto _ : state)
   {
      boost::math::tools::detail::complex_from_real_t<T> v = boost::math::hurwitz_zeta_near_one(in.s[i], in.a[i], ignore_all());
      benchmark::DoNotOptimize(v);
      answered += finite_value(v) ? 1 : 0;
      ++total;
      i = (i + 1) % count;
   }
   state.counters["answered"] = static_cast<double>(answered) / static_cast<double>(total);
}

template <class T>
void riemann_of_the_library(benchmark::State& state, int d)
{
   const inputs<T> in = make_inputs<T>(d);
   std::size_t i = 0;
   for (auto _ : state)
   {
      T v = boost::math::zeta(in.s[i].real(), ignore_all());
      benchmark::DoNotOptimize(v);
      i = (i + 1) % count;
   }
}

template <class T>
void register_type(const std::string& type, bool all_domains)
{
   using benchmark::RegisterBenchmark;
   const auto name = [&](const char* branch) { return type + "/" + branch; };
   RegisterBenchmark(name("moderate").c_str(), complex_arguments<T>, static_cast<int>(moderate))->Unit(benchmark::kMicrosecond);
   RegisterBenchmark(name("riemann").c_str(), complex_arguments<T>, static_cast<int>(riemann))->Unit(benchmark::kMicrosecond);
   RegisterBenchmark(name("real_a").c_str(), complex_arguments<T>, static_cast<int>(real_a))->Unit(benchmark::kMicrosecond);
   RegisterBenchmark(name("real").c_str(), real_arguments<T>, static_cast<int>(real))->Unit(benchmark::kMicrosecond);
   RegisterBenchmark(name("near_pole").c_str(), near_one<T>, static_cast<int>(near_pole))->Unit(benchmark::kMicrosecond);
   if (all_domains)
   {
      RegisterBenchmark(name("large_s").c_str(), complex_arguments<T>, static_cast<int>(large_s))->Unit(benchmark::kMicrosecond);
      RegisterBenchmark(name("large_a").c_str(), complex_arguments<T>, static_cast<int>(large_a))->Unit(benchmark::kMicrosecond);
   }
   RegisterBenchmark(name("zeta_of_the_library").c_str(), riemann_of_the_library<T>, static_cast<int>(riemann_zeta))->Unit(benchmark::kMicrosecond);
}

} // namespace

int main(int argc, char** argv)
{
   register_type<float>("float", false);
   register_type<double>("double", true);
   register_type<long double>("long_double", false);
   register_type<boost::multiprecision::cpp_bin_float_50>("cpp_bin_float_50", false);
   register_type<boost::multiprecision::cpp_bin_float_100>("cpp_bin_float_100", false);
   benchmark::Initialize(&argc, argv);
   benchmark::RunSpecifiedBenchmarks();
   benchmark::Shutdown();
   return 0;
}

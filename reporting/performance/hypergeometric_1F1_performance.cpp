//  (C) Copyright Nick Thompson 2026.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <benchmark/benchmark.h>
#include <boost/math/special_functions/hypergeometric_1F1.hpp>

// Arguments: a - 1/4, 2b, z. Large negative a is the oscillatory region, evaluated with Tricomi's Bessel series.
template <class Real>
void Hypergeometric1F1(benchmark::State& state)
{
   Real a = static_cast<Real>(state.range(0)) + Real(0.25);  // not an integer: not a polynomial
   Real b = static_cast<Real>(state.range(1)) / 2;
   Real z = static_cast<Real>(state.range(2));
   for (auto _ : state)
   {
      benchmark::DoNotOptimize(a);
      benchmark::DoNotOptimize(b);
      benchmark::DoNotOptimize(z);
      benchmark::DoNotOptimize(boost::math::hypergeometric_1F1(a, b, z));
   }
}

BENCHMARK_TEMPLATE(Hypergeometric1F1, double)->ArgsProduct({ { -100000000000000, -100000000000, -1000000000, -10000000, -100000, -1000, -10, 10 }, { -13, 5, 29 }, { 1, 30 } });

// The same arguments at large z, where only the logarithm is finite: the Airy-type expansion, and for 2b = 501 the recurrence on b.
template <class Real>
void LogHypergeometric1F1(benchmark::State& state)
{
   Real a = static_cast<Real>(state.range(0)) + Real(0.25);
   Real b = static_cast<Real>(state.range(1)) / 2;
   Real z = static_cast<Real>(state.range(2));
   for (auto _ : state)
   {
      benchmark::DoNotOptimize(a);
      benchmark::DoNotOptimize(b);
      benchmark::DoNotOptimize(z);
      benchmark::DoNotOptimize(boost::math::log_hypergeometric_1F1(a, b, z));
   }
}

BENCHMARK_TEMPLATE(LogHypergeometric1F1, double)->ArgsProduct({ { -1000000000000, -1000000000, -10000000 }, { -13, 5, 501 }, { 100000, 10000000, 60000000 } });

BENCHMARK_MAIN();

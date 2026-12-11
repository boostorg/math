//  (C) Copyright Nick Thompson 2026.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <benchmark/benchmark.h>
#include <boost/math/distributions/weibull.hpp>

// Argument: shape.
#define WEIBULL_MOMENT(moment) \
void moment(benchmark::State& state) \
{ \
   double shape = static_cast<double>(state.range(0)); \
   for (auto _ : state) \
   { \
      benchmark::DoNotOptimize(shape); \
      benchmark::DoNotOptimize(boost::math::moment(boost::math::weibull_distribution<double>(shape, 1))); \
   } \
} \
BENCHMARK(moment)->Arg(2)->Arg(16)->Arg(1000)

WEIBULL_MOMENT(variance);
WEIBULL_MOMENT(skewness);
WEIBULL_MOMENT(kurtosis_excess);

BENCHMARK_MAIN();

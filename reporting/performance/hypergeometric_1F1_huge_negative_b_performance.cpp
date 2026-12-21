//  (C) Copyright Nick Thompson 2026.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

//
// Times hypergeometric_1F1(a, b, z) for negative integers a and b, with b = -1e16 so large that every double
// near it is an integer, and z log-uniform in [-2e16, -1e14], where the result does not overflow.
//

#include <cmath>
#include <random>
#include <vector>
#include <benchmark/benchmark.h>
#include <boost/math/special_functions/hypergeometric_1F1.hpp>

void huge_negative_integer_b(benchmark::State& state)
{
    const double a = -static_cast<double>(state.range(0));
    std::mt19937_64 mt {42};
    std::uniform_real_distribution<double> u(14, std::log10(2e16));
    std::vector<double> z(1024);
    for (auto& t : z)
        t = -std::pow(10.0, u(mt));
    std::size_t i = 0;
    for (auto _ : state)
    {
        benchmark::DoNotOptimize(boost::math::hypergeometric_1F1(a, -1e16, z[i++ & 1023]));
    }
}
BENCHMARK(huge_negative_integer_b)->Arg(10)->Arg(40)->Arg(100)->Arg(1000)->Arg(10000);

BENCHMARK_MAIN();

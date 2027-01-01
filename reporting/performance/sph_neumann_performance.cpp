//  (C) Copyright Nick Thompson 2026.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

//
// Times sph_neumann(n, x) with x uniform in [lo, hi].
//

#include <random>
#include <vector>
#include <benchmark/benchmark.h>
#include <boost/math/special_functions/bessel.hpp>

void sph_neumann(benchmark::State& state)
{
    const auto n = static_cast<unsigned>(state.range(0));
    std::mt19937_64 mt {42};
    std::uniform_real_distribution<double> u(static_cast<double>(state.range(1)), static_cast<double>(state.range(2)));
    std::vector<double> x(1024);
    for (auto& t : x)
        t = u(mt);
    std::size_t i = 0;
    for (auto _ : state)
    {
        benchmark::DoNotOptimize(boost::math::sph_neumann(n, x[i++ & 1023]));
    }
}

void orders_and_ranges(benchmark::internal::Benchmark* b)
{
    b->ArgNames({"n", "lo", "hi"});
    for (int n : {0, 1, 2, 5, 10, 20, 50, 100})
    {
        b->Args({n, 1, 8})->Args({n, 8, 30})->Args({n, 30, 250})->Args({n, 250, 3000})->Args({n, 10000, 1000000});
    }
}
BENCHMARK(sph_neumann)->Apply(orders_and_ranges);

BENCHMARK_MAIN();

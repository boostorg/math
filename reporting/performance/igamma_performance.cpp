//  (C) Copyright David Gary 2026.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

//
// Times gamma_p, gamma_q and their logs at a fixed a, with x uniform in [x_min, x_max]:
//
//   near:  x within sqrt(a) of a, where the series and the continued fraction need O(sqrt(a)) terms
//   tail:  x about 5 sqrt(a) from a
//   ratio: x / a near 1.5 or 1.9, between that region and the one where the large x series is fast
//   far:   x / a near 1/2 or 3, and a small a: these should not change when the cases above do
//

#include <random>
#include <vector>
#include <benchmark/benchmark.h>
#include <boost/math/special_functions/gamma.hpp>

auto const gamma_p = [](double a, double x) { return boost::math::gamma_p(a, x); };
auto const gamma_q = [](double a, double x) { return boost::math::gamma_q(a, x); };
auto const lgamma_p = [](double a, double x) { return boost::math::lgamma_p(a, x); };
auto const lgamma_q = [](double a, double x) { return boost::math::lgamma_q(a, x); };

template <typename F>
void igamma_performance(benchmark::State& state, F f, double a, double x_min, double x_max)
{
    std::mt19937_64 mt {42};
    std::uniform_real_distribution<double> dist(x_min, x_max);
    std::vector<double> v(1024);
    for (auto& x : v)
    {
        x = dist(mt);
    }
    std::size_t i = 0;
    // Before #1699 was fixed, gamma_q threw for a = 1e12: report that, and let the other benchmarks run.
    try
    {
        for (auto _ : state)
        {
            benchmark::DoNotOptimize(a);
            benchmark::DoNotOptimize(f(a, v[i++ & 1023]));
        }
    }
    catch (boost::math::evaluation_error const & e)
    {
        state.SkipWithError(e.what());
    }
}

BENCHMARK_CAPTURE(igamma_performance, gamma_q_near_1e4, gamma_q, 1e4, 1e4, 1e4 + 1e2);
BENCHMARK_CAPTURE(igamma_performance, gamma_q_near_1e6, gamma_q, 1e6, 1e6, 1e6 + 1e3);
BENCHMARK_CAPTURE(igamma_performance, gamma_q_near_1e8, gamma_q, 1e8, 1e8, 1e8 + 1e4);
BENCHMARK_CAPTURE(igamma_performance, gamma_q_near_1e10, gamma_q, 1e10, 1e10, 1e10 + 1e5);
BENCHMARK_CAPTURE(igamma_performance, gamma_q_near_1e12, gamma_q, 1e12, 1e12, 1e12 + 1e6);
BENCHMARK_CAPTURE(igamma_performance, lgamma_q_near_1e8, lgamma_q, 1e8, 1e8, 1e8 + 1e4);
BENCHMARK_CAPTURE(igamma_performance, lgamma_p_near_1e8, lgamma_p, 1e8, 1e8 - 1e4, 1e8);
BENCHMARK_CAPTURE(igamma_performance, gamma_q_tail_1e8, gamma_q, 1e8, 1e8 + 4.5e4, 1e8 + 5.5e4);
BENCHMARK_CAPTURE(igamma_performance, gamma_p_tail_1e8, gamma_p, 1e8, 1e8 - 5.5e4, 1e8 - 4.5e4);
BENCHMARK_CAPTURE(igamma_performance, gamma_q_ratio_1e3, gamma_q, 1e3, 1.45e3, 1.55e3);
BENCHMARK_CAPTURE(igamma_performance, lgamma_q_ratio_1e8, lgamma_q, 1e8, 1.85e8, 1.95e8);
BENCHMARK_CAPTURE(igamma_performance, gamma_q_small_a, gamma_q, 10.3, 5, 20);
BENCHMARK_CAPTURE(igamma_performance, gamma_q_far_400, gamma_q, 400, 1.15e3, 1.25e3);
BENCHMARK_CAPTURE(igamma_performance, gamma_p_far_400, gamma_p, 400, 190, 210);
BENCHMARK_CAPTURE(igamma_performance, lgamma_q_far_1e8, lgamma_q, 1e8, 2.9e8, 3.1e8);
BENCHMARK_CAPTURE(igamma_performance, lgamma_p_far_1e8, lgamma_p, 1e8, 4.9e7, 5.1e7);

BENCHMARK_MAIN();

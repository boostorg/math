//  (C) Copyright Nick Thompson 2026.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

//
// Times ibeta_inv, gamma_p_inv and gamma_q_inv where they iterate past half precision because the
// distribution is narrow (large a and b), and below that for comparison. Parameters are log-uniform
// in the range given and the probability is uniform in (0, 1).
//

#include <cmath>
#include <random>
#include <vector>
#include <benchmark/benchmark.h>
#include <boost/math/special_functions/beta.hpp>
#include <boost/math/special_functions/gamma.hpp>

struct arguments { double a, b, p; };

std::vector<arguments> make_arguments(double lo, double hi)
{
    std::mt19937_64 mt {42};
    std::uniform_real_distribution<double> u(0, 1);
    std::vector<arguments> v(1024);
    for (auto& t : v)
    {
        t.a = lo * std::pow(hi / lo, u(mt));
        t.b = lo * std::pow(hi / lo, u(mt));
        t.p = u(mt);
    }
    return v;
}

template <class F>
void run(benchmark::State& state, double lo, double hi, F f)
{
    const auto v = make_arguments(lo, hi);
    std::size_t i = 0;
    for (auto _ : state)
    {
        benchmark::DoNotOptimize(f(v[i++ & 1023]));
    }
}

#define INVERSE_BENCHMARK(name, lo, hi, call) \
    void name(benchmark::State& state) { run(state, lo, hi, [](const arguments& t) { return call; }); } \
    BENCHMARK(name)

INVERSE_BENCHMARK(ibeta_inv_1_to_1e5, 1, 1e5, boost::math::ibeta_inv(t.a, t.b, t.p));
INVERSE_BENCHMARK(ibeta_inv_1e6_to_1e9, 1e6, 1e9, boost::math::ibeta_inv(t.a, t.b, t.p));
INVERSE_BENCHMARK(ibeta_inv_1e9_to_1e12, 1e9, 1e12, boost::math::ibeta_inv(t.a, t.b, t.p));
INVERSE_BENCHMARK(ibeta_inv_1e12_to_1e15, 1e12, 1e15, boost::math::ibeta_inv(t.a, t.b, t.p));
INVERSE_BENCHMARK(gamma_p_inv_1_to_1e5, 1, 1e5, boost::math::gamma_p_inv(t.a, t.p));
INVERSE_BENCHMARK(gamma_p_inv_1e6_to_1e9, 1e6, 1e9, boost::math::gamma_p_inv(t.a, t.p));
INVERSE_BENCHMARK(gamma_p_inv_1e9_to_1e15, 1e9, 1e15, boost::math::gamma_p_inv(t.a, t.p));
INVERSE_BENCHMARK(gamma_q_inv_1e6_to_1e9, 1e6, 1e9, boost::math::gamma_q_inv(t.a, t.p));
INVERSE_BENCHMARK(gamma_q_inv_1e9_to_1e15, 1e9, 1e15, boost::math::gamma_q_inv(t.a, t.p));

BENCHMARK_MAIN();

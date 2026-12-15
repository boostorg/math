//  Copyright 2026 Nick Thompson
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <benchmark/benchmark.h>
#include <boost/math/distributions/kullback_leibler_divergence.hpp>
#include <vector>

using namespace boost::math;

// Q is P with its parameters scaled by x and 1/x; x cycles through [1, 1.1), or [1, 1000) for the far pairs.
template <class Dist>
void Pair(benchmark::State& state)
{
   const double step = state.range(0) ? 1.1 : 1.001, last = state.range(0) ? 1000 : 1.1;
   double x = 1;
   for (auto _ : state)
   {
      benchmark::DoNotOptimize(kullback_leibler_divergence(Dist(3, 5), Dist(3 * x, 5 / x)));
      x = x < last ? x * step : 1;
   }
}

BENCHMARK_TEMPLATE(Pair, normal_distribution<>)->Arg(0);
BENCHMARK_TEMPLATE(Pair, laplace_distribution<>)->Arg(0);
BENCHMARK_TEMPLATE(Pair, cauchy_distribution<>)->Arg(0);
BENCHMARK_TEMPLATE(Pair, extreme_value_distribution<>)->Arg(0);
BENCHMARK_TEMPLATE(Pair, gamma_distribution<>)->Arg(0)->Arg(1);
BENCHMARK_TEMPLATE(Pair, beta_distribution<>)->Arg(0)->Arg(1);

void Weights(benchmark::State& state)
{
   std::vector<double> p(state.range(0)), q(p.size());
   for (std::size_t i = 0; i < p.size(); ++i)
   {
      p[i] = 1 + static_cast<double>(i % 17) / 4;
      q[i] = p[i] + static_cast<double>(i % 5) / 1024;
   }
   for (auto _ : state)
      benchmark::DoNotOptimize(kullback_leibler_divergence(categorical(p), categorical(q)));
   state.SetComplexityN(state.range(0));
}
BENCHMARK(Weights)->RangeMultiplier(8)->Range(8, 4096)->Complexity(benchmark::oN);

// Dirichlet concentrations a few percent apart; n-variate normals with tridiagonal covariances.
void Dirichlet(benchmark::State& state)
{
   std::vector<double> p(state.range(0)), q(p.size());
   for (std::size_t i = 0; i < p.size(); ++i)
   {
      p[i] = 0.5 + static_cast<double>(i % 7);
      q[i] = p[i] * (1 + static_cast<double>(i % 5) / 64);
   }
   const dirichlet dp(p), dq(q);
   for (auto _ : state)
      benchmark::DoNotOptimize(kullback_leibler_divergence(dp, dq));
   state.SetComplexityN(state.range(0));
}
BENCHMARK(Dirichlet)->RangeMultiplier(4)->Range(2, 128)->Complexity(benchmark::oN);

void MultivariateNormal(benchmark::State& state)
{
   const std::size_t n = state.range(0);
   std::vector<double> mean_p(n, 0.5), mean_q(n, 0.25), covariance_p(n * n), covariance_q(n * n);
   for (std::size_t i = 0; i < n; ++i)
   {
      covariance_p[i * n + i] = 2.5;
      covariance_q[i * n + i] = 2;
      if (i > 0)
         covariance_p[i * n + i - 1] = covariance_p[(i - 1) * n + i] = covariance_q[i * n + i - 1] = covariance_q[(i - 1) * n + i] = 0.5;
   }
   const multivariate_normal p(mean_p, std::mdspan(covariance_p.data(), n, n)), q(mean_q, std::mdspan(covariance_q.data(), n, n));
   for (auto _ : state)
      benchmark::DoNotOptimize(kullback_leibler_divergence(p, q));
   state.SetComplexityN(state.range(0));
}
BENCHMARK(MultivariateNormal)->RangeMultiplier(4)->Range(2, 128)->Complexity(benchmark::oNCubed);

void ContinuousBernoulli(benchmark::State& state)
{
   double x = 1;
   for (auto _ : state)
   {
      benchmark::DoNotOptimize(kullback_leibler_divergence(continuous_bernoulli(0.3), continuous_bernoulli(0.3 * x)));
      x = x < 3 ? x * 1.01 : 1;
   }
}
BENCHMARK(ContinuousBernoulli);

BENCHMARK_MAIN();

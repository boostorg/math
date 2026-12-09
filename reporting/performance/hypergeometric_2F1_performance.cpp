//  Copyright Pablo Brubeck 2026.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at https://www.boost.org/LICENSE_1_0.txt)

#include <benchmark/benchmark.h>
#include <cmath>
#include <boost/math/special_functions/hypergeometric_pFq.hpp>

static void hypergeometric_2F1(benchmark::State& state, double a, double b, double c, double z)
{
   const auto evaluate = [&]() { return boost::math::hypergeometric_pFq({a, b}, {c}, z); };
   // Measure evaluation time only for inputs that the build supports.
   try
   {
      benchmark::DoNotOptimize(evaluate());
   }
   catch (const std::domain_error&)
   {
      state.SkipWithError("outside the domain of this build");
      return;
   }
   catch (const boost::math::evaluation_error&)
   {
      state.SkipWithError("evaluation failed");
      return;
   }
   for (auto _ : state)
   {
      benchmark::DoNotOptimize(a);
      benchmark::DoNotOptimize(b);
      benchmark::DoNotOptimize(c);
      benchmark::DoNotOptimize(z);
      benchmark::DoNotOptimize(evaluate());
   }
}

BENCHMARK_CAPTURE(hypergeometric_2F1, series, 1.25, 0.75, 2.5, 0.5);
BENCHMARK_CAPTURE(hypergeometric_2F1, near_one, 1.25, 0.75, 2.5, 0.95);
BENCHMARK_CAPTURE(hypergeometric_2F1, close_to_one, 1.25, 0.75, 2.5, 1 - std::ldexp(1.0, -30));
BENCHMARK_CAPTURE(hypergeometric_2F1, at_one, 1.25, 0.75, 2.5, 1.0);
BENCHMARK_CAPTURE(hypergeometric_2F1, shifted_euler, 2.25, 2.5, 1.75, 0.99);
BENCHMARK_CAPTURE(hypergeometric_2F1, negative_euler, 1.25, 0.75, 2.5, -2.0);
BENCHMARK_CAPTURE(hypergeometric_2F1, far_negative_euler, 1.25, 0.75, 2.5, -1e6);
BENCHMARK_CAPTURE(hypergeometric_2F1, pfaff, 2.25, 2.5, 1.75, -3.0);
BENCHMARK_CAPTURE(hypergeometric_2F1, connection, 2.25, 2.5, 1.75, -50.0);
BENCHMARK_CAPTURE(hypergeometric_2F1, connection_log, 2.25, 4.25, 1.75, -50.0);
BENCHMARK_CAPTURE(hypergeometric_2F1, connection_near_one, 2.25, 2.5, -1.75, 0.99);
BENCHMARK_CAPTURE(hypergeometric_2F1, double_word, 9.0625, 13.625, 4.5, -0.6875);
BENCHMARK_CAPTURE(hypergeometric_2F1, double_word_connection, 2.5, 4.5 + std::ldexp(1.0, -30), 1.25, -10.0);

BENCHMARK_MAIN();

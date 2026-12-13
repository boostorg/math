//  Copyright Salvatore Pennacchio 2026.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <cmath>
#include <limits>
#include <vector>
#include <benchmark/benchmark.h>
#include <boost/math/interpolators/padua.hpp>

using boost::math::interpolators::padua_family;
using boost::math::interpolators::padua_interpolant;
using boost::math::interpolators::padua_lebesgue_weights;
using boost::math::interpolators::padua_points;

template <class Real>
std::vector<Real> samples(unsigned n)
{
   auto pts = padua_points<Real>(n);
   std::vector<Real> v;
   v.reserve(pts.size());
   for (const auto& p : pts)
   {
      v.push_back(std::exp(p.x1 + p.x2));
   }
   return v;
}

template <class Real>
void PaduaConstruction(benchmark::State& state)
{
   const unsigned n = static_cast<unsigned>(state.range(0));
   const auto v = samples<Real>(n);
   for (auto _ : state)
   {
      padua_interpolant<Real> f(n, v);
      benchmark::DoNotOptimize(f.degree());
   }
   state.SetComplexityN(state.range(0));
}

template <class Real>
void PaduaEvaluation(benchmark::State& state)
{
   const unsigned n = static_cast<unsigned>(state.range(0));
   const padua_interpolant<Real> f(n, samples<Real>(n));
   Real x = Real(0.3), y = Real(-0.4);
   for (auto _ : state)
   {
      benchmark::DoNotOptimize(f(x, y));
      x += std::numeric_limits<Real>::epsilon();
      y += std::numeric_limits<Real>::epsilon();
   }
   state.SetComplexityN(state.range(0));
}

template <class Real>
void PaduaLebesgueWeights(benchmark::State& state)
{
   const unsigned n = static_cast<unsigned>(state.range(0));
   for (auto _ : state)
   {
      benchmark::DoNotOptimize(padua_lebesgue_weights<Real>(n));
   }
   state.SetComplexityN(state.range(0));
}

BENCHMARK_TEMPLATE(PaduaConstruction, double)->RangeMultiplier(2)->Range(1 << 3, 1 << 9)
   ->Complexity([](benchmark::IterationCount n) { return double(n) * double(n) * std::log2(double(n)); });
BENCHMARK_TEMPLATE(PaduaEvaluation, double)->RangeMultiplier(2)->Range(1 << 3, 1 << 9)->Complexity(benchmark::oNSquared);
BENCHMARK_TEMPLATE(PaduaLebesgueWeights, double)->RangeMultiplier(2)->Range(1 << 3, 1 << 8)->Complexity(benchmark::oNCubed);

BENCHMARK_MAIN();

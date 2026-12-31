//  (C) Copyright Sayan Samanta 2026.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)
//
// Build: c++ -std=c++17 -O2 -I../../include autodiff_performance.cpp -lbenchmark -o autodiff_performance

#include <algorithm>
#include <cmath>
#include <functional>
#include <numeric>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>
#include <benchmark/benchmark.h>
#include <boost/math/constants/constants.hpp>
#include <boost/math/differentiation/autodiff.hpp>
#include <boost/math/differentiation/autodiff_reverse.hpp>
#include <boost/math/tools/random_vector.hpp>
#include <boost/math/tools/rational.hpp>

namespace rdiff = boost::math::differentiation::reverse_mode;
using boost::math::constants::one_div_root_two;
using boost::math::differentiation::make_ftuple;
using boost::math::differentiation::make_fvar;
using boost::math::generate_random_uniform_vector;
using boost::math::tools::evaluate_polynomial;

template<class Real>
Real transcendental(const Real& x)
{
    using std::exp;
    using std::log;
    using std::sin;
    using std::sqrt;
    return exp(sin(x)) * log(1.0 + x * x) / sqrt(x);
}

template<class Real>
Real inverse_functions(const Real& x)
{
    return asin(x) * acosh(1.0 + x) + acos(x) * asinh(x);
}

template<class X, class Y>
auto two_variables(const X& x, const Y& y)
{
    return exp(sin(x) * y) * log(1.0 + x * x + y * y) / sqrt(x * y);
}

template<class X, class Y, class Z>
auto three_variables(const X& x, const Y& y, const Z& z)
{
    return exp(sin(x) * y) * log(1.0 + x * x + z * z) / sqrt(y * z) + cos(x * z) * erfc(y);
}

// From example/autodiff_black_scholes.cpp.
template<class Price, class Sigma, class Tau, class Rate>
auto black_scholes(const Price& S, const Sigma& sigma, const Tau& tau, const Rate& r)
{
    using std::exp;
    using std::sqrt;
    constexpr double K = 100.0;
    const auto sst = sigma * sqrt(tau);
    const auto d1 = (log(S / K) + (r + sigma * sigma / 2) * tau) / sst;
    const auto d2 = d1 - sst;
    auto Phi = [](const auto& z) { return 0.5 * erfc(-one_div_root_two<double>() * z); };
    return S * Phi(d1) - exp(-r * tau) * K * Phi(d2);
}

// Excess Gibbs energy of a mixed-solvent electrolyte (MSE model) as a function of the
// pressure P in MPa: a Pitzer-Debye-Huckel long-range term, through the solvent density
// and dielectric constant, and a middle-range ionic term. dG/dP is the excess volume.
template<class Real>
Real mse_gibbs_energy(const Real& P, const std::vector<double>& x, const std::vector<double>& z,
                      const std::vector<double>& b0, const std::vector<double>& b1)
{
    using std::exp;
    using std::log;
    using std::pow;
    using std::sqrt;
    const std::size_t n = x.size();
    double I = 0;
    for (std::size_t i = 0; i < n; ++i)
    {
        I += 0.5 * z[i] * z[i] * x[i];
    }
    constexpr double rho = 14.9;
    const Real density = exp(4.5e-4 * (P - 0.1));
    const Real dielectric = 1.0 + 0.0216 * log((300.0 + P) / 300.1);
    const Real Ax = 2.917 * sqrt(density) * pow(dielectric, -1.5);
    Real g = -4.0 * I / rho * std::log(1.0 + rho * std::sqrt(I)) * Ax;
    const double e = std::exp(-std::sqrt(I + 0.01));
    for (std::size_t i = 0; i < n; ++i)
    {
        for (std::size_t j = 0; j < n; ++j)
        {
            g += x[i] * x[j] * e * (b0[i * n + j] + b1[i * n + j] * P);
        }
    }
    return g;
}

template<std::size_t Order, class F>
void run(benchmark::State& state, double x, F f)
{
    const auto v = make_fvar<double, Order>(x);
    for (auto _ : state)
    {
        benchmark::DoNotOptimize(f(v));
    }
}

// Runs f on a variable of the order given by state.range(0); the order is the N of the complexity fit.
template<class F, std::size_t... Orders>
void run_at_order(benchmark::State& state, double x, F f, std::index_sequence<Orders...>)
{
    const auto order = static_cast<std::size_t>(state.range(0));
    ((order == Orders + 1 ? run<Orders + 1>(state, x, f) : void()), ...);
    state.SetComplexityN(state.range(0));
}

template<class F>
void run_at_order(benchmark::State& state, double x, F f)
{
    run_at_order(state, x, f, std::make_index_sequence<32>());
}

// Calls f(std::integral_constant<std::size_t, N>()), N = state.range(0): the order in each variable.
template<class F, std::size_t... Orders>
void run_at_order(benchmark::State& state, F f, std::index_sequence<Orders...>)
{
    const auto order = static_cast<std::size_t>(state.range(0));
    ((order == Orders + 1 ? f(std::integral_constant<std::size_t, Orders + 1>()) : void()), ...);
}

// Reverse mode: records f(x) on the tape, then sweeps it back for the gradient (Order 1) or the
// Hessian (Order 2) in every input. The inputs are recorded once; each iteration rewinds to them.
template<std::size_t Order, class F>
void run_reverse(benchmark::State& state, const std::vector<double>& inputs, F f)
{
    using rvar = rdiff::rvar<double, Order>;
    // An order 2 tape holds leaves of the order 1 tape, so the order 1 tape is cleared last.
    auto& tape = rdiff::get_active_tape<double, Order>();
    auto& first_order_tape = rdiff::get_active_tape<double, 1>();
    tape.clear();
    first_order_tape.clear();
    std::vector<rvar> x(inputs.begin(), inputs.end());
    std::vector<rvar*> xs;
    for (auto& xi : x)
    {
        xs.push_back(&xi);
    }
    tape.add_checkpoint();
    first_order_tape.add_checkpoint();
    for (auto _ : state)
    {
        tape.rewind_to_last_checkpoint();
        first_order_tape.rewind_to_last_checkpoint();
        rvar y = f(x);
        if constexpr (Order == 1)
        {
            benchmark::DoNotOptimize(rdiff::grad(y, xs));
        }
        else
        {
            benchmark::DoNotOptimize(rdiff::hess(y, xs));
        }
    }
}

void Horner(benchmark::State& state)
{
    const auto c = generate_random_uniform_vector<double>(64, 12345, -1, 1);
    run_at_order(state, 0.5, [&](const auto& x) { return evaluate_polynomial(c.data(), x, c.size()); });
}

void Transcendental(benchmark::State& state)
{
    run_at_order(state, 2.5, [](const auto& x) { return transcendental(x); });
}

void InverseFunctions(benchmark::State& state)
{
    run_at_order(state, 0.5, [](const auto& x) { return inverse_functions(x); });
}

void BlackScholes(benchmark::State& state)
{
    run_at_order(state, 105.0, [](const auto& S) { return black_scholes(S, 0.25, 0.5, 0.01); });
}

void TwoVariables(benchmark::State& state)
{
    auto f = [&](auto order) {
        constexpr std::size_t N = decltype(order)::value;
        const auto v = make_ftuple<double, N, N>(1.3, 0.7);
        for (auto _ : state)
        {
            benchmark::DoNotOptimize(two_variables(std::get<0>(v), std::get<1>(v)));
        }
    };
    run_at_order(state, f, std::make_index_sequence<12>());
}

void ThreeVariables(benchmark::State& state)
{
    auto f = [&](auto order) {
        constexpr std::size_t N = decltype(order)::value;
        const auto v = make_ftuple<double, N, N, N>(1.3, 0.7, 2.1);
        for (auto _ : state)
        {
            benchmark::DoNotOptimize(three_variables(std::get<0>(v), std::get<1>(v), std::get<2>(v)));
        }
    };
    run_at_order(state, f, std::make_index_sequence<6>());
}

// The price as a function of (S, sigma, tau, r).
void BlackScholesFourVariables(benchmark::State& state)
{
    auto f = [&](auto order) {
        constexpr std::size_t N = decltype(order)::value;
        const auto v = make_ftuple<double, N, N, N, N>(105.0, 0.25, 0.5, 0.01);
        for (auto _ : state)
        {
            benchmark::DoNotOptimize(
                black_scholes(std::get<0>(v), std::get<1>(v), std::get<2>(v), std::get<3>(v)));
        }
    };
    run_at_order(state, f, std::make_index_sequence<4>());
}

// A solvent, alternating cations and anions, and a neutral solute. ReverseOrder 0 runs fvar at every
// order on 16 species; 1 and 2 take the reverse mode gradient and Hessian in P on state.range(0)
// species, which records n^2 nodes.
template<std::size_t ReverseOrder = 0>
void MseGibbsEnergy(benchmark::State& state)
{
    const std::size_t n = ReverseOrder == 0 ? 16 : static_cast<std::size_t>(state.range(0));
    std::vector<double> x(n, 0.2 / (n - 1));
    std::vector<double> z(n, 0.0);
    x[0] = 0.8;
    for (std::size_t i = 1; i + 1 < n; ++i)
    {
        z[i] = (i % 2) ? 1 : -1;
    }
    const auto b0 = generate_random_uniform_vector<double>(n * n, 12345, -0.5, 0.5);
    const auto b1 = generate_random_uniform_vector<double>(n * n, 12345, -5e-4, 5e-4);
    const auto f = [&](const auto& P) { return mse_gibbs_energy(P, x, z, b0, b1); };
    if constexpr (ReverseOrder == 0)
    {
        run_at_order(state, 0.1, f);
    }
    else
    {
        run_reverse<ReverseOrder>(state, {0.1}, [&](const auto& v) { return f(v[0]); });
        state.SetComplexityN(state.range(0));
    }
}

// A polynomial of degree state.range(0) - 1: the tape grows linearly in the degree.
void HornerReverse(benchmark::State& state)
{
    const auto c = generate_random_uniform_vector<double>(static_cast<std::size_t>(state.range(0)), 12345, -1, 1);
    run_reverse<1>(state, {0.5}, [&](const auto& x) { return evaluate_polynomial(c.data(), x[0], c.size()); });
    state.SetComplexityN(state.range(0));
}

template<std::size_t Order = 1>
void TranscendentalReverse(benchmark::State& state)
{
    run_reverse<Order>(state, {2.5}, [](const auto& x) { return transcendental(x[0]); });
}

template<std::size_t Order = 1>
void InverseFunctionsReverse(benchmark::State& state)
{
    run_reverse<Order>(state, {0.5}, [](const auto& x) { return inverse_functions(x[0]); });
}

void TwoVariablesReverse(benchmark::State& state)
{
    run_reverse<1>(state, {1.3, 0.7}, [](const auto& x) { return two_variables(x[0], x[1]); });
}

template<std::size_t Order = 1>
void ThreeVariablesReverse(benchmark::State& state)
{
    run_reverse<Order>(state, {1.3, 0.7, 2.1}, [](const auto& x) { return three_variables(x[0], x[1], x[2]); });
}

// The extended Rosenbrock function of n = state.range(0) variables: one sweep gives all n partials,
// so the gradient is O(n); the Hessian sweeps once per variable, O(n^2).
template<class Real>
Real rosenbrock(const std::vector<Real>& x)
{
    Real f = 0.0;
    for (std::size_t i = 0; i + 1 < x.size(); ++i)
    {
        f += 100.0 * (x[i + 1] - x[i] * x[i]) * (x[i + 1] - x[i] * x[i]) + (1.0 - x[i]) * (1.0 - x[i]);
    }
    return f;
}

template<std::size_t Order>
void RosenbrockReverse(benchmark::State& state)
{
    run_reverse<Order>(state, std::vector<double>(static_cast<std::size_t>(state.range(0)), 0.5),
                       [](const auto& x) { return rosenbrock(x); });
    state.SetComplexityN(state.range(0));
}

template<std::size_t Order = 1>
void BlackScholesFourVariablesReverse(benchmark::State& state)
{
    run_reverse<Order>(state, {105.0, 0.25, 0.5, 0.01},
                   [](const auto& x) { return black_scholes(x[0], x[1], x[2], x[3]); });
}

// Logistic regression with a ridge penalty, for the rows d_i of data and labels l_i = +-1:
//    f(w) = sum_i log(1 + exp(-l_i * dot(d_i, w))) + 0.005 * dot(w, w)
template<class Real>
Real logistic_loss(const std::vector<Real>& w, const std::vector<double>& data, const std::vector<double>& labels)
{
    using std::exp;
    using std::log;
    Real loss = 0.0;
    auto row = data.begin();
    for (const double label : labels)
    {
        const Real margin = label * std::inner_product(w.begin(), w.end(), row, Real(0.0));
        loss += log(1.0 + exp(-margin));
        row += w.size();
    }
    return loss + 0.005 * std::inner_product(w.begin(), w.end(), w.begin(), Real(0.0));
}

template<std::size_t Order>
void LogisticRegressionReverse(benchmark::State& state)
{
    const auto n = static_cast<std::size_t>(state.range(0));
    const std::size_t samples = 32;
    const auto data = generate_random_uniform_vector<double>(samples * n, 12345, -1, 1);
    std::vector<double> labels(samples);
    std::generate(labels.begin(), labels.end(), [label = 1.0]() mutable { return label = -label; });
    run_reverse<Order>(state, generate_random_uniform_vector<double>(n, 54321, -1, 1),
                       [&](const auto& w) { return logistic_loss(w, data, labels); });
    state.SetComplexityN(state.range(0));
}

// The squared error of a network with one tanh layer, for the rows d_i of data and targets t_i:
//    f(w, b, v) = sum_i (sum_k v_k * tanh(b_k + dot(w_k, d_i)) - t_i)^2
// Hidden unit k stores its input weights w_k, then its bias b_k and its output weight v_k.
template<class Real>
Real network_loss(const std::vector<Real>& w, const std::vector<double>& data, const std::vector<double>& targets)
{
    using std::tanh;
    const std::size_t inputs = data.size() / targets.size();
    const std::size_t stride = inputs + 2;
    Real loss = 0.0;
    auto row = data.begin();
    for (const double target : targets)
    {
        Real error = -target;
        for (auto unit = w.begin(); unit != w.end(); unit += stride)
        {
            const Real a = std::inner_product(unit, unit + inputs, row, unit[inputs]);
            error += unit[inputs + 1] * tanh(a);
        }
        loss += error * error;
        row += inputs;
    }
    return loss;
}

// state.range(0) hidden units, 6 weights in each.
template<std::size_t Order>
void NeuralNetworkReverse(benchmark::State& state)
{
    const auto units = static_cast<std::size_t>(state.range(0));
    const auto data = generate_random_uniform_vector<double>(8 * 4, 12345, -1, 1);
    const auto targets = generate_random_uniform_vector<double>(8, 23456, -1, 1);
    run_reverse<Order>(state, generate_random_uniform_vector<double>(6 * units, 54321, -1, 1),
                       [&](const auto& w) { return network_loss(w, data, targets); });
    state.SetComplexityN(state.range(0));
}

// The Lennard-Jones energy of a cluster of atoms, where r_ij is the distance between atoms i and j:
//    f(x) = sum_{j < i} 4 * (r_ij^-12 - r_ij^-6)
// x holds three coordinates for each atom.
template<class Real>
Real lennard_jones(const std::vector<Real>& x)
{
    Real energy = 0.0;
    for (std::size_t i = 0; i < x.size(); i += 3)
    {
        for (std::size_t j = 0; j < i; j += 3)
        {
            const Real dx = x[i] - x[j];
            const Real dy = x[i + 1] - x[j + 1];
            const Real dz = x[i + 2] - x[j + 2];
            const Real s2 = 1.0 / (dx * dx + dy * dy + dz * dz);
            const Real s6 = s2 * s2 * s2;
            energy += 4.0 * s6 * (s6 - 1.0);
        }
    }
    return energy;
}

// Atoms near the sites of a cubic lattice.
std::vector<double> cluster(std::size_t atoms)
{
    auto x = generate_random_uniform_vector<double>(3 * atoms, 12345, -0.05, 0.05);
    for (std::size_t i = 0; i < atoms; ++i)
    {
        x[3 * i] += 1.1 * static_cast<double>(i % 4);
        x[3 * i + 1] += 1.1 * static_cast<double>(i / 4 % 4);
        x[3 * i + 2] += 1.1 * static_cast<double>(i / 16);
    }
    return x;
}

template<std::size_t Order>
void LennardJonesReverse(benchmark::State& state)
{
    run_reverse<Order>(state, cluster(static_cast<std::size_t>(state.range(0))),
                       [](const auto& x) { return lennard_jones(x); });
    state.SetComplexityN(state.range(0));
}

// The negative log likelihood, less its constant, of observations y at t under a Gaussian process:
//    f(theta) = dot(y, K^-1 y) / 2 + log(det(K)) / 2
//    K_ij = theta_0 * exp(-(t_i - t_j)^2 / (2 * theta_1^2)) + theta_2 * delta_ij
// With K = L L^T and L u = y, this is sum_i (u_i^2 / 2 + log(L_ii)).
template<class Real>
Real gaussian_process(const std::vector<Real>& theta, const std::vector<double>& t, const std::vector<double>& y)
{
    using std::exp;
    using std::log;
    using std::sqrt;
    const std::size_t n = t.size();
    const Real scale = -0.5 / (theta[1] * theta[1]);
    std::vector<Real> L(n * n);
    std::vector<Real> u(n);
    Real result = 0.0;
    for (std::size_t i = 0; i < n; ++i)
    {
        const auto row = L.begin() + i * n;
        // Row i of the Cholesky factor L, then element i of the solution of L u = y.
        for (std::size_t j = 0; j <= i; ++j)
        {
            Real sum = theta[0] * exp((t[i] - t[j]) * (t[i] - t[j]) * scale);
            if (i == j)
            {
                sum += theta[2];
            }
            sum = std::inner_product(row, row + j, L.begin() + j * n, sum, std::minus<>(), std::multiplies<>());
            if (i == j)
            {
                row[i] = sqrt(sum);
            }
            else
            {
                row[j] = sum / L[j * n + j];
            }
        }
        const Real residual =
            std::inner_product(row, row + i, u.begin(), Real(y[i]), std::minus<>(), std::multiplies<>());
        u[i] = residual / row[i];
        result += 0.5 * u[i] * u[i] + log(row[i]);
    }
    return result;
}

// state.range(0) observations n and three inputs: the Cholesky factorization records O(n^3) nodes.
template<std::size_t Order>
void GaussianProcessReverse(benchmark::State& state)
{
    const auto n = static_cast<std::size_t>(state.range(0));
    const auto t = generate_random_uniform_vector<double>(n, 12345, 0, 10);
    const auto y = generate_random_uniform_vector<double>(n, 54321, -1, 1);
    run_reverse<Order>(state, {1.3, 0.8, 0.1}, [&](const auto& theta) { return gaussian_process(theta, t, y); });
    state.SetComplexityN(state.range(0));
}

// The Lotka-Volterra equations, by the classical Runge-Kutta method with step h = 0.01:
//    x' = x * (p_0 - p_1 * y),  y' = y * (p_2 * x - p_3),  x(0) = p_4,  y(0) = p_5
//    f(p) = x(T) + y(T),  T = steps * h
template<class Real>
Real lotka_volterra(const std::vector<Real>& p, std::size_t steps)
{
    const double h = 0.01;
    const auto dx = [&](const Real& x, const Real& y) -> Real { return x * (p[0] - p[1] * y); };
    const auto dy = [&](const Real& x, const Real& y) -> Real { return y * (p[2] * x - p[3]); };
    Real x = p[4];
    Real y = p[5];
    for (std::size_t i = 0; i < steps; ++i)
    {
        const Real x1 = dx(x, y);
        const Real y1 = dy(x, y);
        const Real xa = x + h / 2 * x1;
        const Real ya = y + h / 2 * y1;
        const Real x2 = dx(xa, ya);
        const Real y2 = dy(xa, ya);
        const Real xb = x + h / 2 * x2;
        const Real yb = y + h / 2 * y2;
        const Real x3 = dx(xb, yb);
        const Real y3 = dy(xb, yb);
        const Real xc = x + h * x3;
        const Real yc = y + h * y3;
        x += h / 6 * (x1 + 2.0 * x2 + 2.0 * x3 + dx(xc, yc));
        y += h / 6 * (y1 + 2.0 * y2 + 2.0 * y3 + dy(xc, yc));
    }
    return x + y;
}

template<std::size_t Order>
void LotkaVolterraReverse(benchmark::State& state)
{
    run_reverse<Order>(state, {1.1, 0.4, 0.1, 0.4, 10.0, 5.0},
                       [&](const auto& p) { return lotka_volterra(p, static_cast<std::size_t>(state.range(0))); });
    state.SetComplexityN(state.range(0));
}

BENCHMARK(Horner)->DenseRange(1, 32)->Complexity();
BENCHMARK(Transcendental)->DenseRange(1, 32)->Complexity();
BENCHMARK(InverseFunctions)->DenseRange(1, 32)->Complexity();
BENCHMARK(BlackScholes)->DenseRange(1, 32)->Complexity();
BENCHMARK(MseGibbsEnergy<>)->Name("MseGibbsEnergy")->DenseRange(1, 32)->Complexity();
BENCHMARK(TwoVariables)->DenseRange(1, 12);
BENCHMARK(ThreeVariables)->DenseRange(1, 6);
BENCHMARK(BlackScholesFourVariables)->DenseRange(1, 4);

BENCHMARK(HornerReverse)->RangeMultiplier(2)->Range(8, 1024)->Complexity();
BENCHMARK(TranscendentalReverse<>)->Name("TranscendentalReverse");
BENCHMARK(TranscendentalReverse<2>);
BENCHMARK(InverseFunctionsReverse<>)->Name("InverseFunctionsReverse");
BENCHMARK(InverseFunctionsReverse<2>);
BENCHMARK(TwoVariablesReverse);
BENCHMARK(ThreeVariablesReverse<>)->Name("ThreeVariablesReverse");
BENCHMARK(ThreeVariablesReverse<2>);
BENCHMARK(BlackScholesFourVariablesReverse<>)->Name("BlackScholesFourVariablesReverse");
BENCHMARK(BlackScholesFourVariablesReverse<2>);
BENCHMARK(MseGibbsEnergy<1>)->RangeMultiplier(2)->Range(4, 128)->Complexity();
BENCHMARK(MseGibbsEnergy<2>)->RangeMultiplier(2)->Range(4, 128)->Complexity();
BENCHMARK(RosenbrockReverse<1>)->RangeMultiplier(2)->Range(8, 1024)->Complexity();
BENCHMARK(RosenbrockReverse<2>)->RangeMultiplier(2)->Range(8, 128)->Complexity();
BENCHMARK(LogisticRegressionReverse<1>)->RangeMultiplier(2)->Range(4, 256)->Complexity();
BENCHMARK(LogisticRegressionReverse<2>)->RangeMultiplier(2)->Range(4, 32)->Complexity();
BENCHMARK(NeuralNetworkReverse<1>)->RangeMultiplier(2)->Range(2, 64)->Complexity();
BENCHMARK(NeuralNetworkReverse<2>)->RangeMultiplier(2)->Range(2, 16)->Complexity();
BENCHMARK(LennardJonesReverse<1>)->RangeMultiplier(2)->Range(4, 64)->Complexity();
BENCHMARK(LennardJonesReverse<2>)->RangeMultiplier(2)->Range(4, 16)->Complexity();
BENCHMARK(GaussianProcessReverse<1>)->RangeMultiplier(2)->Range(4, 64)->Complexity();
BENCHMARK(GaussianProcessReverse<2>)->RangeMultiplier(2)->Range(4, 32)->Complexity();
BENCHMARK(LotkaVolterraReverse<1>)->RangeMultiplier(2)->Range(8, 1024)->Complexity();
BENCHMARK(LotkaVolterraReverse<2>)->RangeMultiplier(2)->Range(8, 256)->Complexity();

BENCHMARK_MAIN();

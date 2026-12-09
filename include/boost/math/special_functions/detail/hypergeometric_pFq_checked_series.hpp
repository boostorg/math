///////////////////////////////////////////////////////////////////////////////
//  Copyright 2018 John Maddock
//  Distributed under the Boost
//  Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#ifndef BOOST_HYPERGEOMETRIC_PFQ_SERIES_HPP_
#define BOOST_HYPERGEOMETRIC_PFQ_SERIES_HPP_

#ifndef BOOST_MATH_PFQ_MAX_B_TERMS
#  define BOOST_MATH_PFQ_MAX_B_TERMS 5
#endif

#ifndef BOOST_MATH_BUILD_MODULE
#include <algorithm>
#include <array>
#include <cstdint>
#include <initializer_list>
#endif
#include <boost/math/special_functions/gamma.hpp>
#include <boost/math/special_functions/expm1.hpp>
#include <boost/math/special_functions/detail/hypergeometric_series.hpp>
#include <boost/math/special_functions/detail/hypergeometric_2F1_euler.hpp>
#include <boost/math/special_functions/detail/hypergeometric_2F1_connection.hpp>
#include <boost/math/special_functions/detail/hypergeometric_2F1_double_word.hpp>

  BOOST_MATH_NAMESPACE_BEGIN namespace detail {

     // GCC 15 at -O2 follows std::sort into its introsort partition path, which only runs for
     // more than 16 elements, and warns that it indexes past the end of crossover_locations.
     // That path is unreachable: the 1F1 branch sorts at most 4 locations, and the general branch
     // relies on the caller's check that bj.size() <= BOOST_MATH_PFQ_MAX_B_TERMS.
#if defined(__GNUC__) && !defined(__clang__)
#  pragma GCC diagnostic push
#  pragma GCC diagnostic ignored "-Warray-bounds"
#endif

     template <class Seq, class Real>
     unsigned set_crossover_locations(const Seq& aj, const Seq& bj, const Real& z, unsigned int* crossover_locations)
     {
        BOOST_MATH_STD_USING
        using nothrow_policy = typename BOOST_MATH_NAMESPACE::policies::normalise<BOOST_MATH_NAMESPACE::policies::policy<>, BOOST_MATH_NAMESPACE::policies::rounding_error<BOOST_MATH_NAMESPACE::policies::ignore_error>>::type;
        unsigned N_terms = 0;

        if(aj.size() == 1 && bj.size() == 1)
        {
           //
           // For 1F1 we can work out where the peaks in the series occur,
           //  which is to say when:
           //
           // (a + k)z / (k(b + k)) == +-1
           //
           // Then we are at either a maxima or a minima in the series, and the
           // last such point must be a maxima since the series is globally convergent.
           // Potentially then we are solving 2 quadratic equations and have up to 4
           // solutions, any solutions which are complex or negative are discarded,
           // leaving us with 4 options:
           //
           // 0 solutions: The series is directly convergent.
           // 1 solution : The series diverges to a maxima before converging.
           // 2 solutions: The series is initially convergent, followed by divergence to a maxima before final convergence.
           // 3 solutions: The series diverges to a maxima, converges to a minima before diverging again to a second maxima before final convergence.
           // 4 solutions: The series converges to a minima before diverging to a maxima, converging to a minima, diverging to a second maxima and then converging.
           //
           // The first 2 situations are adequately handled by direct series evaluation, while the 2,3 and 4 solutions are not.
           //
           Real a = *aj.begin();
           Real b = *bj.begin();
           Real sq = 4 * a * z + b * b - 2 * b * z + z * z;
           if (sq >= 0)
           {
              Real t = (-sqrt(sq) - b + z) / 2;
              if (t >= 0)
              {
                 crossover_locations[N_terms] = itrunc(t, nothrow_policy());
                 ++N_terms;
              }
              t = (sqrt(sq) - b + z) / 2;
              if (t >= 0)
              {
                 crossover_locations[N_terms] = itrunc(t, nothrow_policy());
                 ++N_terms;
              }
           }
           sq = -4 * a * z + b * b + 2 * b * z + z * z;
           if (sq >= 0)
           {
              Real t = (-sqrt(sq) - b - z) / 2;
              if (t >= 0)
              {
                 crossover_locations[N_terms] = itrunc(t, nothrow_policy());
                 ++N_terms;
              }
              t = (sqrt(sq) - b - z) / 2;
              if (t >= 0)
              {
                 crossover_locations[N_terms] = itrunc(t, nothrow_policy());
                 ++N_terms;
              }
           }
           std::sort(crossover_locations, crossover_locations + N_terms, std::less<Real>());
           //
           // Now we need to discard every other terms, as these are the minima:
           //
           switch (N_terms)
           {
           case 0:
           case 1:
              break;
           case 2:
              crossover_locations[0] = crossover_locations[1];
              --N_terms;
              break;
           case 3:
              crossover_locations[1] = crossover_locations[2];
              --N_terms;
              break;
           case 4:
              crossover_locations[0] = crossover_locations[1];
              crossover_locations[1] = crossover_locations[3];
              N_terms -= 2;
              break;
           }
        }
        else
        {
           unsigned n = 0;
           for (auto bi = bj.begin(); bi != bj.end(); ++bi, ++n)
           {
              crossover_locations[n] = *bi >= 0 ? 0 : itrunc(-*bi, nothrow_policy()) + 1;
           }
           std::sort(crossover_locations, crossover_locations + bj.size(), std::less<Real>());
           N_terms = (unsigned)bj.size();
        }
        return N_terms;
     }

#if defined(__GNUC__) && !defined(__clang__)
#  pragma GCC diagnostic pop
#endif

     // Continue2F1: 0 sums the series as it is, 1 continues the Gauss function, and 2 does so in working
     // precision only, for arguments that a transformation has already rounded.
     template <bool ReportIterationLimit = true, int Continue2F1 = 1, class Seq, class Real, class Policy, class Terminal>
     std::pair<Real, Real> hypergeometric_pFq_checked_series_impl(const Seq& aj, const Seq& bj, const Real& z, const Policy& pol, const Terminal& termination, long long& log_scale)
     {
        BOOST_MATH_STD_USING
        using nothrow_policy = typename BOOST_MATH_NAMESPACE::policies::normalise<Policy, BOOST_MATH_NAMESPACE::policies::rounding_error<BOOST_MATH_NAMESPACE::policies::ignore_error>>::type;
        Real result = 1;
        Real abs_result = 1;
        Real term = 1;
        Real term0 = 0;
        Real tol = BOOST_MATH_NAMESPACE::policies::get_epsilon<Real, Policy>();
        std::uintmax_t k = 0;
        Real upper_limit(sqrt(BOOST_MATH_NAMESPACE::tools::max_value<Real>())), diff;
        if ((tools::max_value<Real>() / fabs(z) < upper_limit))
        {
           upper_limit = tools::max_value<Real>() / fabs(z);
        }
        for (auto pa = aj.begin(); pa != aj.end(); ++pa)
        {
            if (tools::max_value<Real>() / fabs(*pa) < upper_limit)
            {
               upper_limit = tools::max_value<Real>() / fabs(*pa);
            }
        }
        Real lower_limit(1 / upper_limit);
        long long log_scaling_factor = lltrunc(BOOST_MATH_NAMESPACE::tools::log_max_value<Real>(), nothrow_policy()) - 2;
        Real scaling_factor = exp(Real(log_scaling_factor));
        Real term_m1;
        long long local_scaling = 0;
        bool have_no_correct_bits = false;

        if ((aj.size() == 1) && (bj.size() == 0))
        {
           if (fabs(z) > 1)
           {
              if ((z > 0) && (floor(*aj.begin()) != *aj.begin()))
              {
                 Real r = policies::raise_domain_error("boost::math::hypergeometric_pFq", "Got p == 1 and q == 0 and |z| > 1, result is imaginary", z, pol);
                 return std::make_pair(r, r);
              }
              std::pair<Real, Real> r = hypergeometric_pFq_checked_series_impl<ReportIterationLimit>(aj, bj, Real(1 / z), pol, termination, log_scale);
              
              #if (defined(__GNUC__) && __GNUC__ == 13)
              Real mul = pow(-z, Real(-*aj.begin()));
              #else
              Real mul = pow(-z, -*aj.begin());
              #endif
              
              r.first *= mul;
              r.second *= mul;
              return r;
           }
        }

        bool sum_to_termination = false;
        if (aj.size() > bj.size())
        {
           if (aj.size() == bj.size() + 1)
           {
              bool terminating_2F1 = false;
              if (aj.size() == 2 && (BOOST_MATH_NAMESPACE::isfinite)(z))
              {
                 auto i = aj.begin();
                 const Real a = *i++;
                 const Real b = *i;
                 const Real c = *bj.begin();
                 const bool finite = (BOOST_MATH_NAMESPACE::isfinite)(a)
                    && (BOOST_MATH_NAMESPACE::isfinite)(b) && (BOOST_MATH_NAMESPACE::isfinite)(c);
                 terminating_2F1 = finite && (hypergeometric_2F1_is_pole(a) || hypergeometric_2F1_is_pole(b));
                 if (Continue2F1 && finite && z <= 1 && !hypergeometric_2F1_is_pole(c))
                 {
                    if (a == c || b == c)
                    {
                       const Real exponent = a == c ? b : a;
                       if (z < 1 || exponent < 0)
                       {
                          const Real binomial = z == 1 ? Real(0)
                             : Real(exp(-exponent * BOOST_MATH_NAMESPACE::log1p(Real(-z), pol)));
                          return {binomial, binomial};
                       }
                    }
                    // The Gauss series is slow near the unit circle and can cancel
                    // anywhere, so each transformation is judged by the ratio of
                    // the sum of its absolute terms to its result.
                    using value_and_norm = std::pair<Real, Real>;
                    const auto loss = [](const value_and_norm& v) -> Real {
                       const Real ratio = v.second / abs(v.first);
                       return (BOOST_MATH_NAMESPACE::isfinite)(ratio) ? ratio : tools::max_value<Real>();
                    };
                    const auto better = [&](const value_and_norm& u, const value_and_norm& v) { return loss(v) < loss(u) ? v : u; };
                    const Real tolerable_loss = 8;
                    const auto series = [&](const Real& p, const Real& q, const Real& r, const Real& x) {
                       long long scale = 0;
                       value_and_norm f = hypergeometric_pFq_checked_series_impl<ReportIterationLimit, 0>(
                          std::initializer_list<Real>{p, q}, std::initializer_list<Real>{r}, x, pol, termination, scale);
                       if (scale != 0)
                       {
                          const Real mul = exp(Real(scale));
                          f.first *= mul;
                          f.second *= mul;
                       }
                       return f;
                    };
                    // The quadratures are accurate but slow, so they are the last resort.
                    const bool euler = (0 < b && b < c) || (0 < a && a < c);
                    const Real smaller = (std::min)(a, b);
                    // Raising c gives a sum of Euler integrals with positive coefficients here.
                    const bool shifted = z > Real(0.9) && c > 0 && smaller >= c && smaller - c < 8;
                    const auto quadrature = [&]() {
                       if (shifted)
                          return hypergeometric_2F1_euler_shifted((std::max)(a, b), smaller, c, z,
                             static_cast<unsigned>(itrunc(Real(smaller - c), pol)) + 1, pol);
                       return 0 < b && b < c ? hypergeometric_2F1_euler(a, b, c, z, pol) : hypergeometric_2F1_euler(b, a, c, z, pol);
                    };
                    // Pfaff's transformation maps z < 0 to w = z / (z - 1) in (0, 1).
                    // For w > 0.9 the series is in 1 - w = 1 / (1 - z), which is formed directly.
                    using word = double_word<Real>;
                    const double_word_arithmetic<Real> arithmetic;
                    const auto pfaff = [&](const Real& exponent, const Real& other) {
                       // The rounding errors of 1 - z, z / (z - 1) and c - other are carried into the series and the powers.
                       const word one_minus_z = arithmetic.two_sum(Real(1), Real(-z));
                       const word difference = arithmetic.two_sum(c, Real(-other)), s = arithmetic.two_sum(other, Real(-exponent));
                       const bool polynomial = hypergeometric_2F1_is_pole(exponent) || hypergeometric_2F1_is_pole(difference.hi);
                       long long scale = 0;
                       value_and_norm f;
                       if (z < -1 && !(polynomial && floor(s.hi) == s.hi))
                          f = hypergeometric_2F1_connection(word{ exponent, Real(0) }, difference, arithmetic.two_sum(c, Real(-exponent)),
                             word{ other, Real(0) }, c, s, arithmetic.divide(word{ Real(1), Real(0) }, one_minus_z), pol, series);
                       else
                       {
                          const word w = arithmetic.divide(word{ z, Real(0) }, arithmetic.negate(one_minus_z));
                          if (w.hi <= Real(0.5))
                             f = hypergeometric_2F1_plain_series(word{ exponent, Real(0) }, difference, word{ c, Real(0) }, w.hi, Real(w.lo / w.hi), pol);
                          if (!(w.hi <= Real(0.5)) || !(BOOST_MATH_NAMESPACE::isfinite)(f.first) || !(BOOST_MATH_NAMESPACE::isfinite)(f.second))
                             f = hypergeometric_pFq_checked_series_impl<ReportIterationLimit, 2>(
                                std::initializer_list<Real>{exponent, difference.hi},
                                std::initializer_list<Real>{c}, w.hi, pol, termination, scale);
                       }
                       Real mul = pow(one_minus_z.hi, Real(-exponent)) * (1 - exponent * one_minus_z.lo / one_minus_z.hi);
                       if (scale != 0)
                          mul *= exp(Real(scale));
                       f.first *= mul;
                       f.second *= mul;
                       return f;
                    };
                    const auto transformed = [&]() {
                       value_and_norm f;
                       const Real s = c - a - b;
                       const auto connect = [&]() {
                          const word ca = arithmetic.two_sum(c, Real(-a));
                          return hypergeometric_2F1_connection(word{ a, Real(0) }, word{ b, Real(0) }, ca, arithmetic.two_sum(c, Real(-b)), c,
                             arithmetic.add(ca, Real(-b)), arithmetic.two_sum(Real(1), Real(-z)), pol, series);
                       };
                       const bool connection = !terminating_2F1 || floor(s) != s;
                       if (z > Real(0.5))
                          f = connection ? connect() : series(a, b, c, z);
                       else if (z > 0)
                       {
                          // Euler's transformation, DLMF 15.8.1.
                          f = series(Real(c - a), Real(c - b), c, z);
                          const Real mul = pow(Real(1 - z), s);
                          f.first *= mul;
                          f.second *= mul;
                          if (z > Real(0.3) && connection && loss(f) > tolerable_loss)
                             f = better(f, connect());
                       }
                       else
                       {
                          const bool a_first = hypergeometric_2F1_is_pole(Real(c - b))
                             || (!hypergeometric_2F1_is_pole(Real(c - a)) && abs(a) <= abs(b));
                          f = a_first ? pfaff(a, b) : pfaff(b, a);
                          if (loss(f) > tolerable_loss)
                             f = better(f, a_first ? pfaff(b, a) : pfaff(a, b));
                       }
                       return f;
                    };
                    if (z == 1)
                    {
                       const Real s = c - a - b;
                       if (s > 0)
                       {
                          // Gauss's summation theorem, DLMF 15.4.20.
                          Real gain = 1;
                          const Real sum = hypergeometric_2F1_gamma_ratio(c, s, Real(c - a), Real(c - b), pol, &gain);
                          return {sum, Real(abs(sum) * gain)};
                       }
                    }
                    else
                    {
                       // The series is too slow near the unit circle unless it terminates.
                       const bool slow = fabs(z) > Real(0.9) && !terminating_2F1;
                       value_and_norm f = slow ? transformed() : series(a, b, c, z);
                       // A polynomial at one of its zeros.
                       if (terminating_2F1 && f.first == 0)
                          return f;
                       if (!slow && loss(f) > tolerable_loss)
                          f = better(f, transformed());
                       else if (fabs(z) < Real(0.99) && loss(f) > tolerable_loss)
                       {
                          // The slow series after all; its truncation error is the last term over 1 - |z|.
                          value_and_norm g = series(a, b, c, z);
                          g.second /= 1 - fabs(z);
                          f = better(f, g);
                       }
                       if (Continue2F1 == 2)
                          return f;
                       if (loss(f) > tolerable_loss && (!std::numeric_limits<Real>::is_specialized || std::numeric_limits<Real>::radix == 2))
                       {
                          const hypergeometric_2F1_double_word<Real> wide;
                          const bool functions = wide.has_functions() && (std::max)(Real(fabs(a)), (std::max)(Real(fabs(b)), Real(fabs(c)))) < 50;
                          if (!slow)
                             f = better(f, wide.series(word{ a, Real(0) }, word{ b, Real(0) }, word{ c, Real(0) }, word{ z, Real(0) }, pol));
                          if (z > Real(0.5) && functions && loss(f) > tolerable_loss)
                             f = better(f, wide.connection(word{ a, Real(0) }, word{ b, Real(0) }, c, word{ Real(1 - z), Real(0) }, pol));
                          for (int second = 0; second < 2 && z < 0 && loss(f) > tolerable_loss; ++second)
                          {
                             // Pfaff's transformation, with 1 - z and c - b exact.
                             const Real exponent = second ? b : a;
                             const word other = arithmetic.two_sum(c, Real(second ? -a : -b)), one_minus_z = arithmetic.two_sum(Real(1), Real(-z));
                             value_and_norm g{ f.first, tools::max_value<Real>() };
                             if (z >= -9)
                                g = wide.series(word{ exponent, Real(0) }, other, word{ c, Real(0) }, arithmetic.divide(word{ z, Real(0) }, arithmetic.negate(one_minus_z)), pol);
                             if (functions && z < -1 && loss(g) > tolerable_loss)
                                g = better(g, wide.connection(word{ exponent, Real(0) }, other, c, arithmetic.divide(word{ Real(1), Real(0) }, one_minus_z), pol));
                             const Real mul = pow(one_minus_z.hi, Real(-exponent)) * (1 - exponent * one_minus_z.lo / one_minus_z.hi);
                             g.first *= mul;
                             g.second *= mul;
                             f = better(f, g);
                          }
                       }
                       if ((euler || shifted) && loss(f) > tolerable_loss)
                          f = better(f, quadrature());
                       if (!(abs(f.first) >= tol * f.second))
                          f.first = policies::raise_evaluation_error("boost::math::hypergeometric_pFq<%1%>",
                             "Cancellation is so severe that no bits in the result are correct, last result was %1%", f.first, pol);
                       return f;
                    }
                 }
              }
              if (fabs(z) > 1 && !terminating_2F1)
              {
                 Real r = policies::raise_domain_error("boost::math::hypergeometric_pFq", "Got p == q+1 and |z| > 1, series does not converge", z, pol);
                 return std::make_pair(r, r);
              }
              // Outside the unit disk a small polynomial term does not bound
              // the omitted terms. Sum until the numerator vanishes.
              sum_to_termination = fabs(z) > 1 && terminating_2F1;
              if (fabs(z) == 1 && !terminating_2F1)
              {
                 Real s = 0;
                 for (auto i = bj.begin(); i != bj.end(); ++i)
                    s += *i;
                 for (auto i = aj.begin(); i != aj.end(); ++i)
                    s -= *i;
                 if ((z == 1) && (s <= 0))
                 {
                    Real r = policies::raise_domain_error("boost::math::hypergeometric_pFq", "Got p == q+1 and |z| == 1, in a situation where the series does not converge", z, pol);
                    return std::make_pair(r, r);
                 }
                 if ((z == -1) && (s <= -1))
                 {
                    Real r = policies::raise_domain_error("boost::math::hypergeometric_pFq", "Got p == q+1 and |z| == 1, in a situation where the series does not converge", z, pol);
                    return std::make_pair(r, r);
                 }
              }
           }
           else
           {
              Real r = policies::raise_domain_error("boost::math::hypergeometric_pFq", "Got p > q+1, series does not converge", z, pol);
              return std::make_pair(r, r);
           }
        }

        const auto iteration_failure = [&]() {
           constexpr auto function = "boost::math::hypergeometric_pFq<%1%>";
           // With positive terms the partial sum already proves overflow.
           if (z > 0 && result > 0 && log(result) + Real(log_scale) > tools::log_max_value<Real>()
              && std::all_of(aj.begin(), aj.end(), [](const Real& value) { return value > 0; })
              && std::all_of(bj.begin(), bj.end(), [](const Real& value) { return value > 0; }))
           {
              log_scale = 0;
              const Real overflow = policies::raise_overflow_error<Real>(function, nullptr, pol);
              return std::make_pair(overflow, overflow);
           }
           const Real partial_sum = result * exp(Real(log_scale));
           log_scale = 0;
           const Real failure = policies::raise_evaluation_error(function,
              "The series did not converge within the iteration limit, last result was %1%.", partial_sum, pol);
           return std::make_pair(failure, Real(abs(failure)));
        };
        while (true)
        {
           if (termination(k))
           {
              if (ReportIterationLimit)
                 return iteration_failure();
              break;
           }
           for (auto ai = aj.begin(); ai != aj.end(); ++ai)
           {
              term *= *ai + k;
           }
           if (term == 0)
           {
              // There is a negative integer in the aj's:
              return std::make_pair(result, abs_result);
           }
           for (auto bi = bj.begin(); bi != bj.end(); ++bi)
           {
              if (*bi + k == 0)
              {
                 // The series is undefined:
                 result = BOOST_MATH_NAMESPACE::policies::raise_domain_error("boost::math::hypergeometric_pFq<%1%>", "One of the b values was the negative integer %1%", *bi, pol);
                 return std::make_pair(result, result);
              }
              term /= *bi + k;
           }
           term *= z;
           ++k;
           term /= k;
           //std::cout << k << " " << *bj.begin() + k << " " << result << " " << term << /*" " << term_at_k(*aj.begin(), *bj.begin(), z, k, pol) <<*/ std::endl;
           result += term;
           abs_result += abs(term);
           //std::cout << "k = " << k << " term = " << term * exp(log_scale) << " result = " << result * exp(log_scale) << " abs_result = " << abs_result * exp(log_scale) << std::endl;

           //
           // Rescaling:
           //
           if (fabs(abs_result) >= upper_limit)
           {
              abs_result /= scaling_factor;
              result /= scaling_factor;
              term /= scaling_factor;
              log_scale += log_scaling_factor;
              local_scaling += log_scaling_factor;
           }
           /*
           * rescaling to avoid underflow is pointless here, given that the first term is 1.
           * 
           else if ((fabs(abs_result) < lower_limit) && (fabs(abs_result) * scaling_factor < upper_limit))
           {
              abs_result *= scaling_factor;
              result *= scaling_factor;
              term *= scaling_factor;
              log_scale -= log_scaling_factor;
              local_scaling -= log_scaling_factor;
           }
           */
           if (!sum_to_termination && (abs(result * tol) > abs(term)) && (abs(term0) > abs(term)))
              break;
           if (abs_result * tol > abs(result))
           {
              // Check if result is so small compared to abs_resuslt that there are no longer any
              // correct bits... we require two consecutive passes here before aborting to
              // avoid false positives when result transiently drops to near zero then rebounds.
              if (have_no_correct_bits)
              {
                 if (!Continue2F1)
                    return std::make_pair(result, abs_result); // The caller tries a transformation.
                 // We have no correct bits in the result... just give up!
                 result = BOOST_MATH_NAMESPACE::policies::raise_evaluation_error("boost::math::hypergeometric_pFq<%1%>", "Cancellation is so severe that no bits in the result are correct, last result was %1%", Real(result * exp(Real(log_scale))), pol);
                 return std::make_pair(result, result);
              }
              else
                 have_no_correct_bits = true;
           }
           else
              have_no_correct_bits = false;
           term0 = term;
        }
        //std::cout << "result = " << result << std::endl;
        //std::cout << "local_scaling = " << local_scaling << std::endl;
        //std::cout << "Norm result = " << std::setprecision(35) << boost::multiprecision::mpfr_float_50(result) * exp(boost::multiprecision::mpfr_float_50(local_scaling)) << std::endl;
        //
        // Return straight away when the policy doesn't throw: crossover_locations below only has room for
        // BOOST_MATH_PFQ_MAX_B_TERMS entries.
        //
        if(bj.size() > BOOST_MATH_PFQ_MAX_B_TERMS)
        {
           result = policies::raise_domain_error<Real>("boost::math::hypergeometric_pFq<%1%>(Seq, Seq, %1%)",
              "The number of b terms must be less than the value of BOOST_MATH_PFQ_MAX_B_TERMS (" BOOST_MATH_STRINGIZE(BOOST_MATH_PFQ_MAX_B_TERMS)  "), but got %1%.",
              Real(bj.size()), pol);
           return std::make_pair(result, result);
        }
        //
        // We have to be careful when one of the b's crosses the origin:
        //
        unsigned crossover_locations[BOOST_MATH_PFQ_MAX_B_TERMS];

        unsigned N_crossovers = set_crossover_locations(aj, bj, z, crossover_locations);

        bool terminate = false;   // Set to true if one of the a's passes through the origin and terminates the series.

        for (unsigned n = 0; n < N_crossovers; ++n)
        {
           if (k < crossover_locations[n])
           {
              for (auto ai = aj.begin(); ai != aj.end(); ++ai)
              {
                 if ((*ai < 0) && (floor(*ai) == *ai) && (*ai > static_cast<decltype(*ai)>(crossover_locations[n])))
                    return std::make_pair(result, abs_result);  // b's will never cross the origin!
              }
              //
              // local results:
              //
              Real loop_result = 0;
              Real loop_abs_result = 0;
              long long loop_scale = 0;
              //
              // loop_error_scale will be used to increase the size of the error
              // estimate (absolute sum), based on the errors inherent in calculating
              // the pochhammer symbols.
              //
              Real loop_error_scale = 0;
              //boost::multiprecision::mpfi_float err_est = 0;
              //
              // b hasn't crossed the origin yet and the series may spring back into life at that point
              // so we need to jump forward to that term and then evaluate forwards and backwards from there:
              //
              unsigned s = crossover_locations[n];
              std::uintmax_t backstop = k;
              long long s1(1), s2(1);
              term = 0;
              for (auto ai = aj.begin(); ai != aj.end(); ++ai)
              {
                 if ((floor(*ai) == *ai) && (*ai < 0) && (-*ai <= static_cast<decltype(*ai)>(s)))
                 {
                    // One of the a terms has passed through zero and terminated the series:
                    terminate = true;
                    break;
                 }
                 else
                 {
                    int ls = 1;
                    Real p = log_pochhammer(static_cast<Real>(*ai), s, pol, &ls);
                    s1 *= ls;
                    term += p;
                    loop_error_scale = (std::max)(p, loop_error_scale);
                    //err_est += boost::multiprecision::mpfi_float(p);
                 }
              }
              //std::cout << "term = " << term << std::endl;
              if (terminate)
                 break;
              for (auto bi = bj.begin(); bi != bj.end(); ++bi)
              {
                 int ls = 1;
                 Real p = log_pochhammer(static_cast<Real>(*bi), s, pol, &ls);
                 s2 *= ls;
                 term -= p;
                 loop_error_scale = (std::max)(p, loop_error_scale);
                 //err_est -= boost::multiprecision::mpfi_float(p);
              }
              //std::cout << "term = " << term << std::endl;
              Real p = lgamma(Real(s + 1), pol);
              term -= p;
              loop_error_scale = (std::max)(p, loop_error_scale);
              //err_est -= boost::multiprecision::mpfi_float(p);
              p = s * log(fabs(z));
              term += p;
              loop_error_scale = (std::max)(p, loop_error_scale);
              //err_est += boost::multiprecision::mpfi_float(p);
              //err_est = exp(err_est);
              //std::cout << err_est << std::endl;
              //
              // Convert loop_error scale to the absolute error
              // in term after exp is applied:
              //
              loop_error_scale *= tools::epsilon<Real>();
              //
              // Convert to relative error after exp:
              //
              loop_error_scale = fabs(expm1(loop_error_scale, pol));
              //
              // Convert to multiplier for the error term:
              //
              loop_error_scale /= tools::epsilon<Real>();

              if (z < 0)
                 s1 *= (s & 1 ? -1 : 1);

              if (term <= tools::log_min_value<Real>())
              {
                 // rescale if we can:
                 long long scale = lltrunc(floor(term - tools::log_min_value<Real>()) - 2, nothrow_policy());
                 term -= scale;
                 loop_scale += scale;
              }
               if (term > 10)
               {
                  long long scale = lltrunc(floor(term), nothrow_policy());
                  term -= scale;
                  loop_scale += scale;
               }
               //std::cout << "term = " << term << std::endl;
               term = s1 * s2 * exp(term);
               //std::cout << "term = " << term << std::endl;
               //std::cout << "loop_scale = " << loop_scale << std::endl;
               k = s;
               term0 = term;
               long long saved_loop_scale = loop_scale;
               bool terms_are_growing = true;
               bool trivial_small_series_check = false;
               do
               {
                  loop_result += term;
                  loop_abs_result += fabs(term);
                  //std::cout << "k = " << k << " term = " << term * exp(loop_scale) << " result = " << loop_result * exp(loop_scale) << " abs_result = " << loop_abs_result * exp(loop_scale) << std::endl;
                  if (fabs(loop_result) >= upper_limit)
                  {
                     loop_result /= scaling_factor;
                     loop_abs_result /= scaling_factor;
                     term /= scaling_factor;
                     loop_scale += log_scaling_factor;
                  }
                  else if ((fabs(loop_result) < lower_limit) && (fabs(loop_result) * scaling_factor < upper_limit))
                  {
                     loop_result *= scaling_factor;
                     loop_abs_result *= scaling_factor;
                     term *= scaling_factor;
                     loop_scale -= log_scaling_factor;
                  }
                  term_m1 = term;
                  for (auto ai = aj.begin(); ai != aj.end(); ++ai)
                  {
                     term *= *ai + k;
                  }
                  if (term == 0)
                  {
                     // There is a negative integer in the aj's:
                     return std::make_pair(result, abs_result);
                  }
                  for (auto bi = bj.begin(); bi != bj.end(); ++bi)
                  {
                     if (*bi + k == 0)
                     {
                        // The series is undefined:
                        result = BOOST_MATH_NAMESPACE::policies::raise_domain_error("boost::math::hypergeometric_pFq<%1%>", "One of the b values was the negative integer %1%", *bi, pol);
                        return std::make_pair(result, result);
                     }
                     term /= *bi + k;
                  }
                  term *= z / (k + 1);

                  ++k;
                  diff = fabs(term / loop_result);
                  terms_are_growing = fabs(term) > fabs(term_m1);
                  if (!trivial_small_series_check && !terms_are_growing)
                  {
                     //
                     // Now that we have started to converge, check to see if the value of
                     // this local sum is trivially small compared to the result.  If so
                     // abort this part of the series.
                     //
                     trivial_small_series_check = true;
                     Real d;
                     if (loop_scale > local_scaling)
                     {
                        long long rescale = local_scaling - loop_scale;
                        if (rescale < tools::log_min_value<Real>())
                           d = 1;  // arbitrary value, we want to keep going
                        else
                           d = fabs(term / (result * exp(Real(rescale))));
                     }
                     else
                     {
                        long long rescale = loop_scale - local_scaling;
                        if (rescale < tools::log_min_value<Real>())
                           d = 0;  // terminate this loop
                        else
                           d = fabs(term * exp(Real(rescale)) / result);
                     }
                     if (d < BOOST_MATH_NAMESPACE::policies::get_epsilon<Real, Policy>())
                        break;
                  }
                  if (((diff > tol) || terms_are_growing) && termination(k - s))
                  {
                     if (ReportIterationLimit)
                        return iteration_failure();
                     break;
                  }
               } while ((diff > tol) || terms_are_growing);

               //std::cout << "Norm loop result = " << std::setprecision(35) << boost::multiprecision::mpfr_float_50(loop_result)* exp(boost::multiprecision::mpfr_float_50(loop_scale)) << std::endl;
               //
               // We now need to combine the results of the first series summation with whatever
               // local results we have now.  First though, rescale abs_result by loop_error_scale
               // to factor in the error in the pochhammer terms at the start of this block:
               //
               std::uintmax_t next_backstop = k;
               loop_abs_result += loop_error_scale * fabs(loop_result);
               if (loop_scale > local_scaling)
               {
                  //
                  // Need to shrink previous result:
                  //
                  long long rescale = local_scaling - loop_scale;
                  local_scaling = loop_scale;
                  log_scale -= rescale;
                  Real ex = exp(Real(rescale));
                  result *= ex;
                  abs_result *= ex;
                  result += loop_result;
                  abs_result += loop_abs_result;
               }
               else if (local_scaling > loop_scale)
               {
                  //
                  // Need to shrink local result:
                  //
                  long long rescale = loop_scale - local_scaling;
                  Real ex = exp(Real(rescale));
                  loop_result *= ex;
                  loop_abs_result *= ex;
                  result += loop_result;
                  abs_result += loop_abs_result;
               }
               else
               {
                  result += loop_result;
                  abs_result += loop_abs_result;
               }
               //
               // Now go backwards as well:
               //
               k = s;
               term = term0;
               loop_result = 0;
               loop_abs_result = 0;
               loop_scale = saved_loop_scale;
               trivial_small_series_check = false;
               do
               {
                  --k;
                  if (k == backstop)
                     break;
                  term_m1 = term;
                  for (auto ai = aj.begin(); ai != aj.end(); ++ai)
                  {
                     term /= *ai + k;
                  }
                  for (auto bi = bj.begin(); bi != bj.end(); ++bi)
                  {
                     if (*bi + k == 0)
                     {
                        // The series is undefined:
                        result = BOOST_MATH_NAMESPACE::policies::raise_domain_error("boost::math::hypergeometric_pFq<%1%>", "One of the b values was the negative integer %1%", *bi, pol);
                        return std::make_pair(result, result);
                     }
                     term *= *bi + k;
                  }
                  term *= (k + 1) / z;
                  loop_result += term;
                  loop_abs_result += fabs(term);

                  if (!trivial_small_series_check && (fabs(term) < fabs(term_m1)))
                  {
                     //
                     // Now that we have started to converge, check to see if the value of
                     // this local sum is trivially small compared to the result.  If so
                     // abort this part of the series.
                     //
                     trivial_small_series_check = true;
                     Real d;
                     if (loop_scale > local_scaling)
                     {
                        long long rescale = local_scaling - loop_scale;
                        if (rescale < tools::log_min_value<Real>())
                           d = 1;  // keep going
                        else
                           d = fabs(term / (result * exp(Real(rescale))));
                     }
                     else
                     {
                        long long rescale = loop_scale - local_scaling;
                        if (rescale < tools::log_min_value<Real>())
                           d = 0;  // stop, underflow
                        else
                           d = fabs(term * exp(Real(rescale)) / result);
                     }
                     if (d < BOOST_MATH_NAMESPACE::policies::get_epsilon<Real, Policy>())
                        break;
                  }

                  //std::cout << "k = " << k << " result = " << result << " abs_result = " << abs_result << std::endl;
                  if (fabs(loop_result) >= upper_limit)
                  {
                     loop_result /= scaling_factor;
                     loop_abs_result /= scaling_factor;
                     term /= scaling_factor;
                     loop_scale += log_scaling_factor;
                  }
                  if (fabs(loop_result) < lower_limit)
                  {
                     loop_result *= scaling_factor;
                     loop_abs_result *= scaling_factor;
                     term *= scaling_factor;
                     loop_scale -= log_scaling_factor;
                  }
                  diff = fabs(term / loop_result);
                  if (((diff > tol) || (fabs(term) > fabs(term_m1))) && termination(s - k))
                  {
                     if (ReportIterationLimit)
                        return iteration_failure();
                     break;
                  }
               } while ((diff > tol) || (fabs(term) > fabs(term_m1)));

               //std::cout << "Norm loop result = " << std::setprecision(35) << boost::multiprecision::mpfr_float_50(loop_result)* exp(boost::multiprecision::mpfr_float_50(loop_scale)) << std::endl;
               //
               // We now need to combine the results of the first series summation with whatever
               // local results we have now.  First though, rescale abs_result by loop_error_scale
               // to factor in the error in the pochhammer terms at the start of this block:
               //
               loop_abs_result += loop_error_scale * fabs(loop_result);
               //
               if (loop_scale > local_scaling)
               {
                  //
                  // Need to shrink previous result:
                  //
                  long long rescale = local_scaling - loop_scale;
                  local_scaling = loop_scale;
                  log_scale -= rescale;
                  Real ex = exp(Real(rescale));
                  result *= ex;
                  abs_result *= ex;
                  result += loop_result;
                  abs_result += loop_abs_result;
               }
               else if (local_scaling > loop_scale)
               {
                  //
                  // Need to shrink local result:
                  //
                  long long rescale = loop_scale - local_scaling;
                  Real ex = exp(Real(rescale));
                  loop_result *= ex;
                  loop_abs_result *= ex;
                  result += loop_result;
                  abs_result += loop_abs_result;
               }
               else
               {
                  result += loop_result;
                  abs_result += loop_abs_result;
               }
               //
               // Reset k to the largest k we reached
               //
               k = next_backstop;
           }
        }

        return std::make_pair(result, abs_result);
     }

     struct iteration_terminator
     {
        iteration_terminator(std::uintmax_t i) : m(i) {}

        bool operator()(std::uintmax_t v) const { return v >= m; }

        std::uintmax_t m;
     };

     template <class Seq, class Real, class Policy>
     Real hypergeometric_pFq_checked_series_impl(const Seq& aj, const Seq& bj, const Real& z, const Policy& pol, long long& log_scale)
     {
        BOOST_MATH_STD_USING
        iteration_terminator term(BOOST_MATH_NAMESPACE::policies::get_max_series_iterations<Policy>());
        // The dedicated 1F1 implementation retains the scaled sum and its cancellation check.
        std::pair<Real, Real> result = hypergeometric_pFq_checked_series_impl<false>(aj, bj, z, pol, term, log_scale);
        //
        // Check to see how many digits we've lost, if it's more than half, raise an evaluation error -
        // this is an entirely arbitrary cut off, but not unreasonable.
        //
        if (result.second * sqrt(BOOST_MATH_NAMESPACE::policies::get_epsilon<Real, Policy>()) > abs(result.first))
        {
           return BOOST_MATH_NAMESPACE::policies::raise_evaluation_error("boost::math::hypergeometric_pFq<%1%>", "Cancellation is so severe that fewer than half the bits in the result are correct, last result was %1%", Real(result.first * exp(Real(log_scale))), pol);
        }
        return result.first;
     }

     template <class Real, class Policy>
     inline Real hypergeometric_1F1_checked_series_impl(const Real& a, const Real& b, const Real& z, const Policy& pol, long long& log_scale)
     {
        std::array<Real, 1> aj = { a };
        std::array<Real, 1> bj = { b };
        return hypergeometric_pFq_checked_series_impl(aj, bj, z, pol, log_scale);
     }

  } BOOST_MATH_NAMESPACE_END

#endif // BOOST_HYPERGEOMETRIC_PFQ_SERIES_HPP_

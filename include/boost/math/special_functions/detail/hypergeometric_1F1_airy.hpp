///////////////////////////////////////////////////////////////////////////////
//  Copyright 2026 Nick Thompson
//  Distributed under the Boost
//  Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)
//
#ifndef BOOST_MATH_HYPERGEOMETRIC_1F1_AIRY_HPP
#define BOOST_MATH_HYPERGEOMETRIC_1F1_AIRY_HPP

#include <boost/math/special_functions/airy.hpp>
#include <boost/math/special_functions/asinh.hpp>
#include <boost/math/special_functions/gamma.hpp>
#include <boost/math/special_functions/sin_pi.hpp>
#include <boost/math/special_functions/cos_pi.hpp>
#include <boost/math/special_functions/trunc.hpp>
#include <boost/math/special_functions/detail/hypergeometric_1F1_recurrence.hpp>

  BOOST_MATH_NAMESPACE_BEGIN namespace detail {

     // (2t - sin 2t) / 4, or (sinh 2t - 2t) / 4, without cancellation at small t.
     template <class T>
     T hypergeometric_1F1_airy_phase(const T& t, bool hyperbolic)
     {
        BOOST_MATH_STD_USING
        const T u = 2 * t;
        if (u > 2)
           return (hyperbolic ? T(sinh(u) - u) : T(u - sin(u))) / 4;
        T term = u * u * u / 6, sum = 0;
        for (int j = 4; fabs(term) > tools::epsilon<T>() * fabs(sum); j += 2)
        {
           sum += term;
           term *= (hyperbolic ? T(u * u) : T(-u * u)) / (j * (j + 1));
        }
        return sum / 4;
     }

     //
     // 1F1(a, b, z) / Gamma(b) * exp(-log_scale) for large -a and 0 < z: the uniform Airy-type
     // expansion of Frenzen and Wong (1988), in the form given for Laguerre polynomials by
     // Gil, Segura and Temme, arXiv:1609.00829, (5)-(11). In their notation alpha = b - 1, nu = 4k, k = b/2 - a,
     // x = z / nu, with the turning point at x = 1. For non-integer a the Airy function of the second kind
     // comes in: (-1)^n Ai becomes cos(pi a) Ai + sin(pi a) Bi.
     // With the terms in 1 / nu^2 the error is about 4 ((1 + (1 + alpha^4) / 8x) / nu^2)^2 of the envelope of the oscillation.
     //
     template <class T, class Policy>
     T hypergeometric_1F1_airy(const T& a, const T& b, const T& z, const Policy& pol, T& log_scale)
     {
        BOOST_MATH_STD_USING
        static const char* const function = "boost::math::hypergeometric_1F1<%1%,%1%,%1%>(%1%,%1%,%1%)";
        const T alpha = b - 1, nu = 4 * (b / 2 - a), x = z / nu, eps = policies::get_epsilon<T, Policy>();
        const bool exterior = x > 1;
        // zeta^(3/2) = 3m/2, and the phase (interior) or exponent (exterior) of the Airy functions is nu * m:
        const T theta = exterior ? T(BOOST_MATH_NAMESPACE::asinh(sqrt(x - 1), pol)) : T(asin(sqrt(1 - x)));
        const T phase = nu * hypergeometric_1F1_airy_phase(theta, exterior);
        // The phase counted from z = 0 rather than from the turning point: pi k - phase, without the cancellation.
        const T phase_0 = exterior ? T(0) : T(nu * (asin(sqrt(x)) + sqrt(x * (1 - x))) / 2);
        if (!(160 * (std::min)(phase, phase_0) * eps < 1))
           return policies::raise_evaluation_error<T>(function, "1F1 oscillates too quickly in a to evaluate", std::numeric_limits<T>::quiet_NaN(), pol);
        const T root = sqrt(cbrt(3 * phase / 2));  // |y|^(1/4), y the argument of the Airy functions
        //
        // The slowly varying parts A = 1 + A_1 / nu^2 and B = B_0 + B_1 / nu^2, built as in Olver, Asymptotics and
        // Special Functions, ch. 11, from the Liouville-Green coefficients U_s of the Whittaker equation, which are
        // polynomials in P = x / (x - 1) and 1 / P; Q is P^(1/2) times the phase or exponent over nu, and c_2
        // carries the normalisation by Gamma(1 - a) / Gamma(b - a). Their poles at x = 1 cancel, so there
        // they are interpolated; zeta / (x - 1) is smooth through x = 1.
        //
        auto zeta_ratio = [&](const T& t) -> T
        {
           const T th = t > 0 ? T(BOOST_MATH_NAMESPACE::asinh(sqrt(t), pol)) : T(asin(sqrt(-t)));
           return t == 0 ? T(1 / cbrt(T(4))) : T(pow(3 * hypergeometric_1F1_airy_phase(th, t > 0) / 2, T(2) / 3) / fabs(t));
        };
        const T alpha_2 = alpha * alpha, c_2 = T(1) / 32 - alpha_2 / 8 - alpha * (alpha_2 - 1) / 3;
        auto coefficients = [&](const T& t, T* abb)  // A_1, B_0, B_1 at x = 1 + t
        {
           const T th = t > 0 ? T(BOOST_MATH_NAMESPACE::asinh(sqrt(t), pol)) : T(asin(sqrt(-t)));
           const T m = hypergeometric_1F1_airy_phase(th, t > 0);
           const T P = (1 + t) / t, Q = t > 0 ? T(sqrt(P) * m) : T(-sqrt(-P) * m);
           const T scale = sqrt(P / (t * zeta_ratio(t)));
           const T U1 = 5 * P / 24 - T(1) / 4 + (alpha_2 / 2 - T(1) / 8) / P;
           const T U2 = ((385 * P / 1152 - T(77) / 96) * P + T(121) / 192 - 7 * alpha_2 / 48) * P + alpha_2 / 2 - T(1) / 4 + c_2
              + ((alpha_2 / 8 - T(5) / 16) * alpha_2 + T(9) / 128) / P;
           const T U3 = (((85085 * P / 82944 - T(17017) / 4608) * P + T(228943) / 46080 - 455 * alpha_2 / 2304) * P + 13 * alpha_2 / 24 + 5 * c_2 / 24 - T(1153) / 384) * P
              + (5 * alpha_2 / 192 - T(187) / 384) * alpha_2 - c_2 / 4 + T(763) / 1024
              + (((17 * alpha_2 / 32 - T(57) / 64) * alpha_2 + (alpha_2 / 2 - T(1) / 8) * c_2 + T(97) / 512)
              + (((alpha_2 / 48 - T(35) / 192) * alpha_2 + T(259) / 768) * alpha_2 - T(75) / 1024) / P) / P;
           const T R = P / Q;  // the reciprocal of the phase, times P^(1/2)
           abb[0] = U2 + (7 * U1 / 72 - 455 * R / (10368 * P)) * R;
           abb[1] = scale * (U1 - 5 / (72 * Q));
           abb[2] = scale * (U3 - (5 * U2 / 72 - (385 * U1 / 10368 - 85085 * R / (2239488 * P)) * R) / Q);
           if (t < 0)
           {
              abb[1] = -abb[1];
              abb[2] = -abb[2];
           }
        };
        const T t = x - 1, h = T(1) / 1024;
        const T ratio = zeta_ratio(t);
        T abb[3] = { 0, 0, 0 };
        if (fabs(t) < h)
        {
           // Lagrange interpolation from +-h, +-2h, +-3h:
           for (int j = -3; j <= 3; ++j)
           {
              if (j == 0)
                 continue;
              T node[3], weight = 1;
              coefficients(T(j * h), node);
              for (int i = -3; i <= 3; ++i)
                 if ((i != 0) && (i != j))
                    weight *= (t - i * h) / ((j - i) * h);
              for (int i = 0; i < 3; ++i)
                 abb[i] += weight * node[i];
           }
        }
        else
           coefficients(t, abb);
        const T A = 1 + abb[0] / (nu * nu);
        const T w = (abb[1] + abb[2] / (nu * nu)) / (nu * cbrt(nu) * A);
        //
        // A times cos(pi a) (Ai + w Ai') + sin(pi a) (Bi + w Bi') at y, with the exponential taken out when it is large:
        //
        const T c = cos_pi(a, pol), s = sin_pi(a, pol);
        T airy;
        log_scale = z / 2;
        if (phase < -log(eps))
        {
           const T y = exterior ? T(root * root * root * root) : T(-root * root * root * root);
           airy = c * (airy_ai(y, pol) + w * airy_ai_prime(y, pol));
           if (s != 0)
              airy += s * (airy_bi(y, pol) + w * airy_bi_prime(y, pol));
        }
        else
        {
           // Asymptotic series, DLMF 9.7.5 - 9.7.12, split into even and odd terms. In the exterior only one
           // of Ai and Bi matters; in the interior they combine into a wave of phase pi b / 2 - pi / 4 - phase_0.
           const bool ai = s == 0;
           T uk = 1, power = 1, sum[2] = { 1, 0 }, sum_prime[2] = { 1, 0 };
           for (int j = 1; (j < 2 * phase) && (fabs(uk * power) > eps); ++j)
           {
              uk *= T(6 * j - 5) * (6 * j - 3) * (6 * j - 1) / ((2 * j - 1) * 216 * j);
              power /= phase;
              const T term = (exterior ? ai && (j & 1) : (j & 2) != 0) ? T(-uk * power) : T(uk * power);
              sum[j & 1] += term;
              sum_prime[j & 1] += term * (6 * j + 1) / (1 - 6 * j);
           }
           if (!exterior)
           {
              // omega = pi (2b - 1) / 4 - phase_0 = pi a - pi / 4 + phase: take whichever phase is smaller, and so better known.
              const T omega = phase_0 < phase ? T(constants::pi<T>() * (2 * b - 1) / 4 - phase_0) : T(phase - constants::pi<T>() / 4);
              const T cw = phase_0 < phase ? T(cos(omega)) : T(c * cos(omega) - s * sin(omega));
              const T sw = phase_0 < phase ? T(sin(omega)) : T(s * cos(omega) + c * sin(omega));
              airy = (sum[0] * cw + sum[1] * sw) / root + w * root * (sum_prime[0] * sw - sum_prime[1] * cw);
           }
           else
           {
              airy = (ai ? T(c / 2) : s) * ((sum[0] + sum[1]) / root + (ai ? T(-w) : w) * root * (sum_prime[0] + sum_prime[1]));
              // z/2 -+ phase, where for Ai the difference is taken analytically:
              log_scale = ai ? T(nu * (1 / (1 + sqrt(1 - 1 / x)) + theta) / 2) : T(z / 2 + phase);
           }
           airy /= constants::root_pi<T>();
        }
        airy *= A;
        // The prefactor Gamma(1 - a) / Gamma(b - a) (4x)^(-alpha / 2), with its powers of -a taken as logarithms:
        T shift = 1 - a, delta = alpha;
        for (; delta > 1; delta -= 1, shift += 1)
           log_scale -= log(shift);
        for (; delta < -1; delta += 1, shift -= 1)
           log_scale += log(shift - 1);
        log_scale -= alpha * log(4 * x) / 2;
        return tgamma_delta_ratio(shift, delta, pol) * constants::root_two<T>() * sqrt(sqrt(ratio / x)) * airy / cbrt(nu);
     }

     //
     // 1F1(a, b, z) for -a beyond the reach of recurrences on a, and z beyond the reach of Tricomi's series:
     // the Airy-type expansion at this b if it is accurate there, or else at b in [0.5, 2.5) followed by
     // the recurrence on b. Below the turning point that is stable in both directions; above it, upwards for
     // integer a (which decays like Ai) and downwards otherwise (which grows like Bi). In the other direction
     // 1F1 is the solution that dominates when recurring towards the b asked for from beyond it, so Miller's
     // algorithm applies: start N steps beyond with arbitrary values and normalise at b in [0.5, 2.5).
     // Close to the turning point that takes too many steps, but the recurrence on a and b together moves the
     // turning point the other way, so there it is the stable one.
     //
     template <class T, class Policy>
     T hypergeometric_1F1_large_negative_a(const T& a, const T& b, const T& z, const Policy& pol, long long& log_scaling)
     {
        BOOST_MATH_STD_USING
        static const char* const function = "boost::math::hypergeometric_1F1<%1%,%1%,%1%>(%1%,%1%,%1%)";
        const T nu = 4 * (b / 2 - a), x = z / nu, alpha = b - 1, eps = policies::get_epsilon<T, Policy>();
        const bool integer_a = floor(a) == a, up = b > 2;
        // Truncation error of the expansion, see above, and next to the turning point the error of interpolating its coefficients.
        const auto truncation = [&](const T& alpha_4) -> T
        {
           const T first = (1 + (1 + alpha_4) / (8 * (std::min)(x, T(1)))) / (nu * nu);
           return 4 * first * first + (fabs(x - 1) * 1024 < 1 ? T(1e-17f / (nu * cbrt(nu))) : T(0));
        };
        // Evaluate at this b if the error is below the epsilon times phase that rounding costs:
        const T error = truncation(alpha * alpha * alpha * alpha);
        bool recur = (fabs(alpha - 0.5f) > 1) && !((fabs(alpha) < 64) && (error < sqrt(nu * (std::min)(z, nu)) * eps));
        // The turning point 2b - 4a moves with b, so "below it" has to hold where the recurrence starts:
        const bool stable = up ? (integer_a || (z < 1 - 4 * a)) : (!integer_a || (x < 1));
        int extra = 0;
        if (recur && !stable && (x > 1))
        {
           // The two solutions separate by exp(2 theta) per step, and the other one has to be negligible at b to begin with:
           const T theta = BOOST_MATH_NAMESPACE::asinh(sqrt(x - 1), pol);
           if ((nu * hypergeometric_1F1_airy_phase(theta, true) > -log(eps)) && (theta * 2048 > -log(eps)))
           {
              extra = itrunc(T(-log(eps) / theta), pol) + 2;
              const T nu_far = up ? T(nu + 2 * extra) : T(nu - 2 * extra);
              if (!(z > nu_far) || !(2 * BOOST_MATH_NAMESPACE::asinh(sqrt(z / nu_far - 1), pol) > theta))
                 extra = 0;
           }
        }
        if (!(recur ? truncation(T(6)) < tools::root_epsilon<T>() : (fabs(alpha) < 64) && (error < tools::root_epsilon<T>())))
           return policies::raise_evaluation_error<T>(function, "1F1 arguments sit in a range with a so negative that we have no evaluation method", std::numeric_limits<T>::quiet_NaN(), pol);

        T log_scale, result;
        if (recur)
        {
           const int steps = itrunc(up ? T(floor(b - 0.5f)) : T(ceil(0.5f - b)), pol);
           const T b0 = up ? T(b - steps) : T(b + steps);
           const T a0 = stable || extra ? a : up ? T(a - steps) : T(a + steps);
           T second_scale;
           const T first = BOOST_MATH_NAMESPACE::tgamma(b0, pol) * hypergeometric_1F1_airy(a0, b0, z, pol, log_scale);
           if (extra)
           {
              // Miller: w is 1F1 up to a factor, from b -+ extra through b to b0.
              long long far_scaling = 0, near_scaling = 0;
              T w_next, w, w0;
              if (up)
              {
                 w = tools::apply_recurrence_relation_backward(hypergeometric_1F1_recurrence_b_coefficients<T>(a, T(b + extra), z), extra, T(0), T(1), &far_scaling, &w_next);
                 w0 = tools::apply_recurrence_relation_backward(hypergeometric_1F1_recurrence_b_coefficients<T>(a, b, z), steps, w_next, w, &near_scaling);
              }
              else
              {
                 w = tools::apply_recurrence_relation_forward(hypergeometric_1F1_recurrence_b_coefficients<T>(a, T(b - extra), z), extra, T(0), T(1), &far_scaling, &w_next);
                 w0 = tools::apply_recurrence_relation_forward(hypergeometric_1F1_recurrence_b_coefficients<T>(a, b, z), steps, w_next, w, &near_scaling);
              }
              result = first * (w / w0);
              log_scaling -= near_scaling;
           }
           else
           {
              T second = BOOST_MATH_NAMESPACE::tgamma(T(b0 + 1), pol) * hypergeometric_1F1_airy(stable ? a : T(a0 + 1), T(b0 + 1), z, pol, second_scale);
              if ((BOOST_MATH_NAMESPACE::isnan)(first) || (BOOST_MATH_NAMESPACE::isnan)(second))
                 return first + second;
              second *= exp(second_scale - log_scale);
              if (stable)
                 result = up ? tools::apply_recurrence_relation_forward(hypergeometric_1F1_recurrence_b_coefficients<T>(a, T(b0 + 1), z), steps - 1, first, second, &log_scaling)
                             : tools::apply_recurrence_relation_backward(hypergeometric_1F1_recurrence_b_coefficients<T>(a, b0, z), steps, second, first, &log_scaling);
              else
                 result = up ? tools::apply_recurrence_relation_forward(hypergeometric_1F1_recurrence_a_and_b_coefficients<T>(T(a0 + 1), T(b0 + 1), z), steps - 1, first, second, &log_scaling)
                             : tools::apply_recurrence_relation_backward(hypergeometric_1F1_recurrence_a_and_b_coefficients<T>(a0, b0, z), steps, second, first, &log_scaling);
           }
        }
        else
           result = BOOST_MATH_NAMESPACE::tgamma(b, pol) * hypergeometric_1F1_airy(a, b, z, pol, log_scale);
        const long long scale = lltrunc(log_scale, pol);
        log_scaling += scale;
        return result * exp(log_scale - scale);
     }

  } BOOST_MATH_NAMESPACE_END // namespaces

#endif // BOOST_MATH_HYPERGEOMETRIC_1F1_AIRY_HPP

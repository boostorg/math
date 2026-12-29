//  (C) Copyright Nick Thompson 2021.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)
#ifndef BOOST_MATH_TOOLS_CUBIC_ROOTS_HPP
#define BOOST_MATH_TOOLS_CUBIC_ROOTS_HPP
#ifndef BOOST_MATH_BUILD_MODULE
#include <algorithm>
#include <array>
#include <initializer_list>
#include <limits>
#endif
#include <boost/math/special_functions/fpclassify.hpp>
#include <boost/math/special_functions/sign.hpp>
#include <boost/math/tools/roots.hpp>

BOOST_MATH_NAMESPACE_BEGIN namespace tools {

namespace detail {

// Orders finite roots ascending and moves NaN entries to the back.
// Sorting NaNs is UB when using vanilla operator< (comparisons to NaN are always false),
// so we need to provide our own sort function that pushes NaN to the end
template <typename Real>
bool roots_less(const Real& lhs, const Real& rhs)
{
    if ((BOOST_MATH_NAMESPACE::isnan)(lhs))
    {
        return false;
    }
    if ((BOOST_MATH_NAMESPACE::isnan)(rhs))
    {
        return true;
    }
    return lhs < rhs;
}

// The largest n = exponent(c_i)/i, so that the roots of x^m + c_1 x^(m-1) + ... + c_m
// are at most a small multiple of 2^n:
template <typename Real>
int root_exponent(std::initializer_list<Real> coefficients)
{
    using std::frexp;
    int n = (std::numeric_limits<int>::min)();
    int i = 0;
    for (Real c : coefficients) {
        ++i;
        if (c != 0 && (BOOST_MATH_NAMESPACE::isfinite)(c)) {
            int e = 0;
            frexp(c, &e);
            n = (std::max)(n, e / i);
        }
    }
    return n == (std::numeric_limits<int>::min)() ? 0 : n;
}

} // namespace detail

// Solves ax^3 + bx^2 + cx + d = 0.
// Only returns the real roots, as types get weird for real coefficients and
// complex roots. Follows Numerical Recipes, Chapter 5, section 6. NB: A better
// algorithm apparently exists: Algorithm 954: An Accurate and Efficient Cubic
// and Quartic Equation Solver for Physical Applications However, I don't have
// access to that paper!
BOOST_MATH_EXPORT template <typename Real>
std::array<Real, 3> cubic_roots(Real a, Real b, Real c, Real d) {
    using std::abs;
    using std::acos;
    using std::cbrt;
    using std::cos;
    using std::fma;
    using std::ldexp;
    using std::sqrt;
    std::array<Real, 3> roots = {std::numeric_limits<Real>::quiet_NaN(),
                                 std::numeric_limits<Real>::quiet_NaN(),
                                 std::numeric_limits<Real>::quiet_NaN()};
    if (a == 0) {
        // bx^2 + cx + d = 0:
        if (b == 0) {
            // cx + d = 0:
            if (c == 0) {
                if (d != 0) {
                    // No solutions:
                    return roots;
                }
                roots[0] = 0;
                roots[1] = 0;
                roots[2] = 0;
                return roots;
            }
            roots[0] = -d / c;
            return roots;
        }
        auto [x0, x1] = quadratic_roots(b, c, d);
        roots[0] = x0;
        roots[1] = x1;
        return roots;
    }
    if (d == 0) {
        auto [x0, x1] = quadratic_roots(a, b, c);
        roots[0] = x0;
        roots[1] = x1;
        roots[2] = 0;
        std::sort(roots.begin(), roots.end(), detail::roots_less<Real>);
        return roots;
    }
    Real p = b / a;
    Real q = c / a;
    Real r = d / a;
    // Q^3 and R^2 grow like the 6th power of the roots, so solve for x/2^n:
    int n = detail::root_exponent<Real>({p, q, r});
    p = ldexp(p, -n);
    q = ldexp(q, -2 * n);
    r = ldexp(r, -3 * n);
    Real Q = (p * p - 3 * q) / 9;
    Real R = (2 * p * p * p - 9 * p * q + 27 * r) / 54;
    Real arg = R * R - Q * Q * Q;
    if (arg < 0) {
        Real rtQ = sqrt(Q);
        Real theta = acos(std::clamp(Real(R / (Q * rtQ)), Real(-1), Real(1))) / 3;
        Real st = sin(theta);
        Real ct = cos(theta);
        roots[0] = -2 * rtQ * ct - p / 3;
        roots[1] = -rtQ * (-ct + sqrt(Real(3)) * st) - p / 3;
        roots[2] = rtQ * (ct + sqrt(Real(3)) * st) - p / 3;
    } else {
        // In Numerical Recipes, Chapter 5, Section 6, it is claimed that we
        // only have one real root if R^2 >= Q^3. But this isn't true; we can
        // even see this from equation 5.6.18. The condition for having three
        // real roots is that A = B. It *is* the case that if we're in this
        // branch, and we have 3 real roots, two are a double root. Take
        // (x+1)^2(x-2) = x^3 - 3x -2 as an example. This clearly has a double
        // root at x = -1, and it gets sent into this branch.
        Real A = (R >= 0 ? -1 : 1) * cbrt(abs(R) + sqrt(arg));
        Real B = 0;
        if (A != 0) {
            B = Q / A;
        }
        roots[0] = A + B - p / 3;
        // Yes, we're comparing floats for equality:
        // Any perturbation pushes the roots into the complex plane; out of the
        // bailiwick of this routine.
        if (A == B || arg == 0) {
            // -A = R/Q, without the rounding error of cbrt:
            roots[1] = (Q != 0 ? Real(R / Q) : Real(0)) - p / 3;
            roots[2] = roots[1];
        }
    }
    for (auto &x : roots) {
        x = ldexp(x, n);
    }
    // When the root magnitudes are far apart, the smaller roots found above can be
    // wrong or missing, so recover them from the quadratic left by dividing out the
    // largest root, deflating from the end that is stable for it. If the smaller roots
    // found above don't solve the cubic to rounding error, take the quadratic's instead:
    std::size_t k = 0;
    for (std::size_t i = 1; i < 3; ++i) {
        if (abs(roots[i]) > abs(roots[k])) {
            k = i;
        }
    }
    Real r0 = roots[k];
    Real g = -d / r0;
    Real beta = (g - c) / r0;
    if (abs(a * r0 * r0) < abs(g)) {
        beta = fma(a, r0, b);
        g = fma(beta, r0, c);
    }
    auto [x1, x2] = quadratic_roots(a, beta, g);
    auto solves = [&](Real x) {
        Real s = ((abs(a) * abs(x) + abs(b)) * abs(x) + abs(c)) * abs(x) + abs(d);
        return abs(fma(fma(fma(a, x, b), x, c), x, d)) <= 32 * std::numeric_limits<Real>::epsilon() * s;
    };
    bool found = !(BOOST_MATH_NAMESPACE::isnan)(roots[1]) && solves(roots[(k + 1) % 3]) && solves(roots[(k + 2) % 3]);
    if ((BOOST_MATH_NAMESPACE::isnan)(x1) && !found && abs(beta * beta - 4 * a * g) <= 32 * std::numeric_limits<Real>::epsilon() * (beta * beta + abs(4 * a * g))) {
        // Rounding made a nearly double root complex:
        x1 = x2 = -beta / (2 * a);
    }
    if (!found && ((solves(x1) && solves(x2)) || !(BOOST_MATH_NAMESPACE::isnan)(roots[1]))) {
        roots = {r0, x1, x2};
    }
    // Root polishing:
    for (auto &r : roots) {
        // Horner's method.
        // Here I'll take John Gustaffson's opinion that the fma is a *distinct*
        // operation from a*x +b: Make sure to compile these fmas into a single
        // instruction and not a function call! (I'm looking at you Windows.)
        Real f = fma(a, r, b);
        f = fma(f, r, c);
        f = fma(f, r, d);
        Real df = fma(3 * a, r, 2 * b);
        df = fma(df, r, c);
        if (df != 0) {
            Real d2f = fma(6 * a, r, 2 * b);
            // Halley's step, without df^2, which can overflow:
            Real t = f / df;
            Real denom = 1 - t * (d2f / df) / 2;
            Real x = r - (denom != 0 ? Real(t / denom) : t);
            // At a multiple root, f and df are rounding noise, and so is the step:
            if (abs(fma(fma(fma(a, x, b), x, c), x, d)) < abs(f)) {
                r = x;
            }
        }
    }
    std::sort(roots.begin(), roots.end(), detail::roots_less<Real>);
    return roots;
}

// Computes the empirical residual p(r) (first element) and expected residual
// eps*|rp'(r)| (second element) for a root. Recall that for a numerically
// computed root r satisfying r = r_0(1+eps) of a function p, |p(r)| <=
// eps|rp'(r)|.
BOOST_MATH_EXPORT template <typename Real>
std::array<Real, 2> cubic_root_residual(Real a, Real b, Real c, Real d,
                                        Real root) {
    using std::abs;
    using std::fma;
    std::array<Real, 2> out;
    Real residual = fma(a, root, b);
    residual = fma(residual, root, c);
    residual = fma(residual, root, d);

    out[0] = residual;

    // The expected residual is:
    // eps*[4|ar^3| + 3|br^2| + 2|cr| + |d|]
    // This can be demonstrated by assuming the coefficients and the root are
    // perturbed according to the rounding model of floating point arithmetic,
    // and then working through the inequalities.
    root = abs(root);
    Real expected_residual = fma(4 * abs(a), root, 3 * abs(b));
    expected_residual = fma(expected_residual, root, 2 * abs(c));
    expected_residual = fma(expected_residual, root, abs(d));
    out[1] = expected_residual * std::numeric_limits<Real>::epsilon();
    return out;
}

// Computes the condition number of rootfinding. This is defined in Corless, A
// Graduate Introduction to Numerical Methods, Section 3.2.1.
BOOST_MATH_EXPORT template <typename Real>
Real cubic_root_condition_number(Real a, Real b, Real c, Real d, Real root) {
    using std::abs;
    using std::fma;
    // There are *absolute* condition numbers that can be defined when r = 0;
    // but they basically reduce to the residual computed above.
    if (root == static_cast<Real>(0)) {
        return std::numeric_limits<Real>::infinity();
    }

    Real numerator = fma(abs(a), abs(root), abs(b));
    numerator = fma(numerator, abs(root), abs(c));
    numerator = fma(numerator, abs(root), abs(d));
    Real denominator = fma(3 * a, root, 2 * b);
    denominator = fma(denominator, root, c);
    if (denominator == static_cast<Real>(0)) {
        return std::numeric_limits<Real>::infinity();
    }
    denominator *= root;
    return numerator / abs(denominator);
}

} BOOST_MATH_NAMESPACE_END // namespace boost::math::tools
#endif

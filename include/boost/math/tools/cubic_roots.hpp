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
#include <utility>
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

// The s for which dividing by 2^s centers the exponents of the nonzero values,
// and of the given exponents, so it keeps them as far from overflow and
// underflow as it can:
template <typename Real>
int centered_exponent(std::initializer_list<Real> values, std::initializer_list<int> exponents = {})
{
    using std::frexp;
    int lo = (std::numeric_limits<int>::max)();
    int hi = (std::numeric_limits<int>::min)();
    for (Real v : values) {
        if (v != 0) {
            int x = 0;
            frexp(v, &x);
            lo = (std::min)(lo, x);
            hi = (std::max)(hi, x);
        }
    }
    for (int x : exponents) {
        lo = (std::min)(lo, x);
        hi = (std::max)(hi, x);
    }
    return lo > hi ? 0 : lo + (hi - lo) / 2;
}

template <typename Real>
int exponent_of(Real v)
{
    using std::frexp;
    int x = 0;
    frexp(v, &x);
    return x;
}

// quadratic_roots, but solved for y = x/2^k with the leading coefficient scaled
// near 1, so b/a, c/a and the discriminant can't overflow or underflow for
// representable roots. The scaling is exact, so the roots are the same otherwise:
template <typename Real>
std::pair<Real, Real> scaled_quadratic_roots(Real a, Real b, Real c)
{
    using std::ldexp;
    if (a == 0 || !(BOOST_MATH_NAMESPACE::isfinite)(a) || !(BOOST_MATH_NAMESPACE::isfinite)(b) || !(BOOST_MATH_NAMESPACE::isfinite)(c)) {
        return quadratic_roots(a, b, c);
    }
    int e = exponent_of(a);
    int k = (std::numeric_limits<int>::min)();
    if (b != 0) {
        k = exponent_of(b) - e;
    }
    if (c != 0) {
        k = (std::max)(k, (exponent_of(c) - e) / 2);
    }
    if (k == (std::numeric_limits<int>::min)()) {
        k = 0;
    }
    auto [x0, x1] = quadratic_roots(Real(ldexp(a, -e)), Real(ldexp(b, -k - e)), Real(ldexp(c, -2 * k - e)));
    return {Real(ldexp(x0, k)), Real(ldexp(x1, k))};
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
    // Dividing all the coefficients by 2^s doesn't change the roots, and it is exact
    // unless one underflows. When they are far from 1, center their exponents, so that
    // the products below don't overflow or underflow just because a is very large or small:
    {
        using std::ldexp;
        int s = detail::centered_exponent<Real>({a, b, c, d});
        if (s > std::numeric_limits<Real>::max_exponent / 8 || s < std::numeric_limits<Real>::min_exponent / 8) {
            Real as = ldexp(a, -s);
            Real bs = ldexp(b, -s);
            Real cs = ldexp(c, -s);
            Real ds = ldexp(d, -s);
            auto normal = [](Real v) { return v == 0 || abs(v) >= (std::numeric_limits<Real>::min)(); };
            if (normal(as) && normal(bs) && normal(cs) && normal(ds)) {
                return cubic_roots(as, bs, cs, ds);
            }
        }
    }
    // Q^3 and R^2 below grow like the 6th power of the roots, so they overflow or
    // underflow when the roots are beyond about 2^(max_exponent/7). Then solve
    // a'y^3 + b'y^2 + c'y + d' = 0 for y = x/2^k instead, with a' = a/2^e near 1,
    // which only shifts exponents, and scale the roots back:
    {
        using std::frexp;
        using std::ldexp;
        Real scale = (std::max)({Real(abs(b / a)), Real(sqrt(abs(c / a))), Real(cbrt(abs(d / a)))});
        int k = 0;
        if ((BOOST_MATH_NAMESPACE::isfinite)(scale)) {
            frexp(scale, &k);
        }
        if (k > std::numeric_limits<Real>::max_exponent / 7 || k < std::numeric_limits<Real>::min_exponent / 7) {
            int e = 0;
            frexp(a, &e);
            Real as = ldexp(a, -e);
            Real bs = ldexp(b, -k - e);
            Real cs = ldexp(c, -2 * k - e);
            Real ds = ldexp(d, -3 * k - e);
            roots = cubic_roots(as, bs, cs, ds);
            for (auto& x : roots) {
                x = ldexp(x, k);
            }
            auto subnormal = [](Real v, Real vs) { return v != 0 && abs(vs) < (std::numeric_limits<Real>::min)(); };
            if (subnormal(b, bs) || subnormal(c, cs) || subnormal(d, ds)) {
                // A scaled coefficient underflowed, so it is far smaller than the
                // largest root's powers, and only the largest root is reliable.
                // Divide it out of the cubic divided by 2^e, with e chosen to center
                // the exponents of the coefficients and of -d/r0, and solve the
                // quadratic left, scaled the same way:
                std::size_t i0 = 0;
                for (std::size_t i = 1; i < 3; ++i) {
                    if (abs(roots[i]) > abs(roots[i0]) || (BOOST_MATH_NAMESPACE::isnan)(roots[i0])) {
                        i0 = i;
                    }
                }
                Real r0 = roots[i0];
                if ((BOOST_MATH_NAMESPACE::isnan)(r0)) {
                    return roots;
                }
                e = detail::centered_exponent<Real>({a, b, c, d}, {detail::exponent_of(d) - detail::exponent_of(r0)});
                as = ldexp(a, -e);
                bs = ldexp(b, -e);
                cs = ldexp(c, -e);
                ds = ldexp(d, -e);
                Real g = -ds / r0;
                Real beta = (g - cs) / r0;
                if (abs(as * r0 * r0) < abs(g)) {
                    beta = fma(as, r0, bs);
                    g = fma(beta, r0, cs);
                }
                auto [x1, x2] = detail::scaled_quadratic_roots(as, beta, g);
                roots = {r0, x1, x2};
                std::sort(roots.begin(), roots.end(), detail::roots_less<Real>);
            }
            return roots;
        }
    }
    Real p = b / a;
    Real q = c / a;
    Real r = d / a;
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
            roots[1] = -A - p / 3;
            roots[2] = -A - p / 3;
        }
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
    auto [x1, x2] = detail::scaled_quadratic_roots(a, beta, g);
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
            Real denom = 2 * df * df - f * d2f;
            if (denom != 0) {
                r -= 2 * f * df / denom;
            } else {
                r -= f / df;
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

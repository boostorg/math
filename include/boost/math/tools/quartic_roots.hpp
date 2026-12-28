//  (C) Copyright Nick Thompson 2021.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)
#ifndef BOOST_MATH_TOOLS_QUARTIC_ROOTS_HPP
#define BOOST_MATH_TOOLS_QUARTIC_ROOTS_HPP
#ifndef BOOST_MATH_BUILD_MODULE
#include <array>
#include <cmath>
#endif
#include <boost/math/tools/cubic_roots.hpp>

BOOST_MATH_NAMESPACE_BEGIN namespace tools {

namespace detail {

// Make sure the nans are always at the back of the array:
template<typename Real>
bool comparator(Real r1, Real r2) {
   using std::isnan;
   if (isnan(r1)) { return false; }
   if (isnan(r2)) { return true; }
   return r1 < r2;
}

template<typename Real>
std::array<Real, 4> polish_and_sort(Real a, Real b, Real c, Real d, Real e, std::array<Real, 4>& roots) {
    using std::fma;
    using std::abs;
    using std::sqrt;
    // As in cubic_roots, recover the smaller roots by dividing out the largest, if
    // that loses no real roots and its real roots solve the quartic to rounding
    // error, or the smaller roots found before don't:
    std::size_t k = 0;
    for (std::size_t i = 1; i < 4; ++i) {
        if (abs(roots[i]) > abs(roots[k]) || (BOOST_MATH_NAMESPACE::isnan)(roots[k])) {
            k = i;
        }
    }
    Real r0 = roots[k];
    if ((BOOST_MATH_NAMESPACE::isnan)(r0)) {
        // No real root was found, but one root may dominate the others, and then it is near -b/a:
        r0 = -b/a;
        for (int i = 0; i < 8; ++i) {
            r0 -= fma(fma(fma(fma(a, r0, b), r0, c), r0, d), r0, e)/fma(fma(fma(4*a, r0, 3*b), r0, 2*c), r0, d);
        }
    }
    if (abs(r0) > 0 && abs(a) > (std::numeric_limits<Real>::min)()) {
        Real delta = -e/r0;
        Real gamma = (delta - d)/r0;
        Real beta = (gamma - c)/r0;
        if (abs(a*r0*r0*r0) < abs(delta)) {
            beta = fma(a, r0, b);
            gamma = fma(beta, r0, c);
            delta = fma(gamma, r0, d);
        }
        auto cbrts = cubic_roots(a, beta, gamma, delta);
        auto real = [](auto const& v) { return std::count_if(v.begin(), v.end(), [](Real x) { return !(BOOST_MATH_NAMESPACE::isnan)(x); }); };
        auto solves = [&](Real x) {
            Real s = (((abs(a) * abs(x) + abs(b)) * abs(x) + abs(c)) * abs(x) + abs(d)) * abs(x) + abs(e);
            return (BOOST_MATH_NAMESPACE::isnan)(x) || abs(fma(fma(fma(fma(a, x, b), x, c), x, d), x, e)) <= 32 * std::numeric_limits<Real>::epsilon() * s;
        };
        auto others = roots;
        others[k] = std::numeric_limits<Real>::quiet_NaN();
        bool found = !(BOOST_MATH_NAMESPACE::isnan)(roots[k]) || ((BOOST_MATH_NAMESPACE::isfinite)(r0) && solves(r0));
        if (found && ((real(cbrts) >= real(others) && std::all_of(cbrts.begin(), cbrts.end(), solves)) || !std::all_of(others.begin(), others.end(), solves))) {
            roots = {r0, cbrts[0], cbrts[1], cbrts[2]};
        }
    }
    // Polish the roots with a Halley iterate. The roots found by splitting the
    // quartic can be far off when the roots are spread, so iterate while the
    // steps are large and shrinking:
    for (auto &r : roots) {
        Real last = std::numeric_limits<Real>::infinity();
        for (int i = 0; i < 4; ++i) {
            Real df = fma(4*a, r, 3*b);
            df = fma(df, r, 2*c);
            df = fma(df, r, d);
            Real d2f = fma(12*a, r, 6*b);
            d2f = fma(d2f, r, 2*c);
            Real f = fma(a, r, b);
            f = fma(f,r,c);
            f = fma(f,r,d);
            f = fma(f,r,e);
            Real denom = 2*df*df - f*d2f;
            Real step = 0;
            if (abs(denom) > (std::numeric_limits<Real>::min)())
            {
                step = 2*f*df/denom;
            }
            if ((abs(denom) <= (std::numeric_limits<Real>::min)() || !(BOOST_MATH_NAMESPACE::isfinite)(step)) && df != 0)
            {
                // The products overflowed or underflowed. The same step, without them:
                Real t = f/df;
                step = t/(1 - t*d2f/(2*df));
            }
            if (!(BOOST_MATH_NAMESPACE::isfinite)(step) || !(abs(step) < last))
            {
                break;
            }
            r -= step;
            last = abs(step);
            if (!(last > sqrt(std::numeric_limits<Real>::epsilon()) * abs(r)))
            {
                break;
            }
        }
    }
    std::sort(roots.begin(), roots.end(), detail::comparator<Real>);
    return roots;
}

}
// Solves ax^4 + bx^3 + cx^2 + dx + e = 0.
// Only returns the real roots, as these are the only roots of interest in ray intersection problems.
// Follows Graphics Gems V: https://github.com/erich666/GraphicsGems/blob/master/gems/Roots3And4.c
BOOST_MATH_EXPORT template<typename Real>
std::array<Real, 4> quartic_roots(Real a, Real b, Real c, Real d, Real e) {
    using std::abs;
    using std::sqrt;
    auto nan = std::numeric_limits<Real>::quiet_NaN();
    std::array<Real, 4> roots{nan, nan, nan, nan};
    if (abs(a) <= (std::numeric_limits<Real>::min)()) {
        auto cbrts = cubic_roots(b, c, d, e);
        roots[0] = cbrts[0];
        roots[1] = cbrts[1];
        roots[2] = cbrts[2];
        if (b == 0 && c == 0 && d == 0 && e == 0) {
           roots[3] = 0;
        }
        return detail::polish_and_sort(a, b, c, d, e, roots);
    }
    // As in cubic_roots, solve for y = x/2^k, with the leading coefficient scaled
    // near 1, when the roots are beyond about 2^(max_exponent/7). The resolvent
    // cubic below has coefficients up to the 6th power of the roots:
    {
        using std::cbrt;
        using std::fma;
        using std::frexp;
        using std::ldexp;
        Real scale = (std::max)({Real(abs(b / a)), Real(sqrt(abs(c / a))), Real(cbrt(abs(d / a))), Real(sqrt(sqrt(abs(e / a))))});
        int k = 0;
        if ((BOOST_MATH_NAMESPACE::isfinite)(scale)) {
            frexp(scale, &k);
        }
        if (k > std::numeric_limits<Real>::max_exponent / 7 || k < std::numeric_limits<Real>::min_exponent / 7) {
            int s = 0;
            frexp(a, &s);
            Real as = ldexp(a, -s);
            Real bs = ldexp(b, -k - s);
            Real cs = ldexp(c, -2 * k - s);
            Real ds = ldexp(d, -3 * k - s);
            Real es = ldexp(e, -4 * k - s);
            roots = quartic_roots(as, bs, cs, ds, es);
            for (auto& x : roots) {
                x = ldexp(x, k);
            }
            auto subnormal = [](Real v, Real vs) { return v != 0 && abs(vs) < (std::numeric_limits<Real>::min)(); };
            if (subnormal(b, bs) || subnormal(c, cs) || subnormal(d, ds) || subnormal(e, es)) {
                // As in cubic_roots, only the largest root is reliable. Divide it
                // out of the quartic divided by 2^s, with s chosen to center the
                // exponents of the coefficients and of -e/r0, and solve the cubic left:
                std::size_t i0 = 0;
                for (std::size_t i = 1; i < 4; ++i) {
                    if (abs(roots[i]) > abs(roots[i0]) || (BOOST_MATH_NAMESPACE::isnan)(roots[i0])) {
                        i0 = i;
                    }
                }
                Real r0 = roots[i0];
                if ((BOOST_MATH_NAMESPACE::isnan)(r0)) {
                    return roots;
                }
                s = detail::centered_exponent<Real>({a, b, c, d, e}, {detail::exponent_of(e) - detail::exponent_of(r0)});
                as = ldexp(a, -s);
                bs = ldexp(b, -s);
                cs = ldexp(c, -s);
                ds = ldexp(d, -s);
                es = ldexp(e, -s);
                Real delta = -es / r0;
                Real gamma = (delta - ds) / r0;
                Real beta = (gamma - cs) / r0;
                if (abs(as * r0 * r0 * r0) < abs(delta)) {
                    beta = fma(as, r0, bs);
                    gamma = fma(beta, r0, cs);
                    delta = fma(gamma, r0, ds);
                }
                auto v = cubic_roots(as, beta, gamma, delta);
                roots = {r0, v[0], v[1], v[2]};
                std::sort(roots.begin(), roots.end(), detail::comparator<Real>);
            }
            return roots;
        }
    }
    if (abs(e) <= (std::numeric_limits<Real>::min)()) {
        auto v = cubic_roots(a, b, c, d);
        roots[0] = v[0];
        roots[1] = v[1];
        roots[2] = v[2];
        roots[3] = 0;
        return detail::polish_and_sort(a, b, c, d, e, roots);
    }
    // Now solve x^4 + Ax^3 + Bx^2 + Cx + D = 0.
    Real A = b/a;
    Real B = c/a;
    Real C = d/a;
    Real D = e/a;
    Real Asq = A*A;
    // Let x = y - A/4:
    // Mathematica: Expand[(y - A/4)^4 + A*(y - A/4)^3 + B*(y - A/4)^2 + C*(y - A/4) + D]
    // We now solve the depressed quartic y^4 + py^2 + qy + r = 0.
    Real p = B - 3*Asq/8;
    Real q = C - A*B/2 + Asq*A/8;
    Real r = D - A*C/4 + Asq*B/16 - 3*Asq*Asq/256;
    if (abs(r) <= (std::numeric_limits<Real>::min)()) {
        auto [r1, r2, r3] = cubic_roots(Real(1), Real(0), p, q);
        r1 -= A/4;
        r2 -= A/4;
        r3 -= A/4;
        roots[0] = r1;
        roots[1] = r2;
        roots[2] = r3;
        roots[3] = -A/4;
        return detail::polish_and_sort(a, b, c, d, e, roots);
    }
    // Biquadratic case:
    if (abs(q) <= (std::numeric_limits<Real>::min)()) {
        auto [r1, r2] = quadratic_roots(Real(1), p, r);
        if (r1 >= 0) {
           Real rtr = sqrt(r1);
           roots[0] = rtr - A/4;
           roots[1] = -rtr - A/4;
        }
        if (r2 >= 0) {
           Real rtr = sqrt(r2);
           roots[2] = rtr - A/4;
           roots[3] = -rtr - A/4;
        }
        return detail::polish_and_sort(a, b, c, d, e, roots);
    }

    // Now split the depressed quartic into two quadratics:
    // y^4 + py^2 + qy + r = (y^2 + sy + u)(y^2 - sy + v) = y^4 + (v+u-s^2)y^2 + s(v - u)y + uv
    // So p = v+u-s^2, q = s(v - u), r = uv.
    // Then (v+u)^2 - (v-u)^2 = 4uv = 4r = (p+s^2)^2 - q^2/s^2.
    // Multiply through by s^2 to get s^2(p+s^2)^2 - q^2 - 4rs^2 = 0, which is a cubic in s^2.
    // Then we let z = s^2, to get
    // z^3 + 2pz^2 + (p^2 - 4r)z - q^2 = 0.
    auto z_roots = cubic_roots(Real(1), 2*p, p*p - 4*r, -q*q);
    // z = s^2, so s = sqrt(z).
    // Hence we require a root > 0, and for the sake of sanity we should take the largest one:
    Real largest_root = std::numeric_limits<Real>::lowest();
    for (auto z : z_roots) {
        if (z > largest_root) {
            largest_root = z;
        }
    }
    // No real roots:
    if (largest_root <= 0) {
      return detail::polish_and_sort(a, b, c, d, e, roots);
    }
    Real s = sqrt(largest_root);
    // s is nonzero, because we took care of the biquadratic case.
    Real v = (p + largest_root + q/s)/2;
    Real u = v - q/s;
    // Now solve y^2 + sy + u = 0:
    auto [root0, root1] = quadratic_roots(Real(1), s, u);

    // Now solve y^2 - sy + v = 0:
    auto [root2, root3] = quadratic_roots(Real(1), -s, v);
    roots[0] = root0;
    roots[1] = root1;
    roots[2] = root2;
    roots[3] = root3;

    for (auto& r : roots) {
        r -= A/4;
    }
    return detail::polish_and_sort(a, b, c, d, e, roots);
}

} BOOST_MATH_NAMESPACE_END
#endif

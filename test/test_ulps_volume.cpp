//  (C) Copyright Nick Thompson 2026.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)
//
// Tests the values ulps_volume computes, against a function whose error and condition number are known.

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>
#include <boost/math/tools/ulps_volume.hpp>
#include "math_unit_test.hpp"

using boost::math::tools::ulps_volume;

void test_values()
{
    std::size_t const nx = 8, ny = 6, nz = 4;
    // The reference is undefined in the first x slab:
    auto f = [](double x, double y, double z) { return x < 1.1 ? std::numeric_limits<double>::quiet_NaN() : x*y + z; };
    // Correctly rounded:
    auto exact = [](float x, float y, float z) { return static_cast<float>(static_cast<double>(x)*y + z); };
    // Two ulps high, and NaN in the last z slab:
    auto off = [&](float x, float y, float z) {
        float w = exact(x, y, z);
        w = std::nextafter(std::nextafter(w, std::numeric_limits<float>::infinity()), std::numeric_limits<float>::infinity());
        return z > 3.75f ? std::numeric_limits<float>::quiet_NaN() : w;
    };
    ulps_volume<decltype(f), double, float> vol(f, {1.0f, 2.0f, 3.0f}, {2.0f, 3.5f, 4.0f}, {nx, ny, nz}, {false, false, false}, 2);
    vol.add_fn(exact, "exact");
    vol.add_fn(off, "off");
    std::string const summary = vol.summary();
    CHECK_TRUE(summary.find("exact: 192 cells: ok=168 undefined=24 overflow_handled=0 underflow_handled=0 nan_or_domain_error=0 spurious_overflow=0 mishandled=0 over_half_ulp=0 over_envelope=0") != std::string::npos);
    CHECK_TRUE(summary.find("off: 192 cells: ok=126 undefined=24 overflow_handled=0 underflow_handled=0 nan_or_domain_error=42 spurious_overflow=0 mishandled=0 over_half_ulp=126 over_envelope=126") != std::string::npos);
    CHECK_TRUE(summary.find("NaN or domain error: first at (1.1875, 2.125, 3.875)") != std::string::npos);

    auto const exact_ulps = vol.ulps();
    auto const exact_envelope = vol.ulps_envelope();
    auto const off_ulps = vol.ulps(1);
    auto const off_envelope = vol.ulps_envelope(1);
    auto const off_over_cond = vol.error_over_cond(1);
    CHECK_EQUAL(off_ulps.extent(0), nx);
    CHECK_EQUAL(off_ulps.extent(1), ny);
    CHECK_EQUAL(off_ulps.extent(2), nz);
    CHECK_EQUAL(vol.abscissas(1)[0], 2.125f);
    CHECK_EQUAL(vol.abscissas(2)[3], 3.875f);
    CHECK_THROW(vol.ulps(2), std::out_of_range);
    for (std::size_t i = 0; i < nx; ++i)
    {
        for (std::size_t j = 0; j < ny; ++j)
        {
            for (std::size_t k = 0; k < nz; ++k)
            {
                // The cell centres, which are dyadic:
                float const x = 1.0f + (i + 0.5f)/nx;
                float const y = 2.0f + 1.5f*(j + 0.5f)/ny;
                float const z = 3.0f + (k + 0.5f)/nz;
                if (i == 0)
                {
                    CHECK_NAN((exact_ulps[i, j, k]));
                    CHECK_NAN((off_ulps[i, j, k]));
                    CHECK_NAN((exact_envelope[i, j, k]));
                    continue;
                }
                // The correctly rounded result is at the floor of both quantities:
                CHECK_EQUAL((exact_ulps[i, j, k]), 0.5f);
                CHECK_EQUAL((exact_envelope[i, j, k]), 1.0f);
                if (k == nz - 1)
                {
                    // No correct digits:
                    CHECK_EQUAL((off_ulps[i, j, k]), 1/std::numeric_limits<float>::epsilon());
                    CHECK_EQUAL((off_envelope[i, j, k]), 1/std::numeric_limits<float>::epsilon());
                    continue;
                }
                double const t = static_cast<double>(x)*y + z;
                float const abs_t = static_cast<float>(t);
                double const ulp = static_cast<double>(std::nextafter(abs_t, std::numeric_limits<float>::infinity())) - abs_t;
                double const ulps = (off(x, y, z) - t)/ulp;
                CHECK_TRUE(ulps >= 1.5 && ulps <= 2.5);
                CHECK_ULP_CLOSE(static_cast<float>(ulps), (off_ulps[i, j, k]), 1);
                // cond = (|x f_x| + |y f_y| + |z f_z|)/|f| = (2xy + z)/(xy + z):
                double const cond = (2.0*x*y + z)/t;
                CHECK_RELATIVE_ERROR(static_cast<float>(ulps/(std::max)(0.5, cond/2)), (off_envelope[i, j, k]), 1e-4f);
                double const eps = std::numeric_limits<float>::epsilon();
                CHECK_RELATIVE_ERROR(static_cast<float>((off(x, y, z) - t)/(t*eps*cond)), (off_over_cond[i, j, k]), 1e-4f);
            }
        }
    }
}

// On logarithmic axes, x y z has condition number 3, so the envelope is 3/2 everywhere:
void test_log_axes()
{
    auto f = [](double x, double y, double z) { return x*y*z; };
    auto g = [](float x, float y, float z) { return 1.00001f*x*y*z; };
    ulps_volume<decltype(f), double, float> vol(f, {0.01f, 1.0f, 10.0f}, {1.0f, 100.0f, 1000.0f}, {30, 5, 60}, {true, true, true});
    vol.add_fn(g);
    CHECK_ABSOLUTE_ERROR(-2 + 1.0/30, std::log10(static_cast<double>(vol.abscissas(0)[0])), 1e-6);
    auto const ulps = vol.ulps();
    auto const envelope = vol.ulps_envelope();
    for (std::size_t i = 0; i < ulps.extent(0); ++i)
    {
        for (std::size_t j = 0; j < ulps.extent(1); ++j)
        {
            for (std::size_t k = 0; k < ulps.extent(2); ++k)
            {
                float const u = ulps[i, j, k];
                float const e = envelope[i, j, k];
                CHECK_LE(40.0f, u);
                CHECK_RELATIVE_ERROR(u/1.5f, e, 1e-4f);
            }
        }
    }
}

void test_errors()
{
    auto f = [](double x, double y, double z) { return x*y + z; };
    using volume = ulps_volume<decltype(f), double, float>;
    CHECK_THROW(volume(f, {1.0f, 1.0f, 1.0f}, {2.0f, 1.0f, 2.0f}), std::domain_error);
    CHECK_THROW(volume(f, {1.0f, 0.0f, 1.0f}, {2.0f, 2.0f, 2.0f}, {4, 4, 4}, {false, true, false}), std::domain_error);
    CHECK_THROW(volume(f, {1.0f, 1.0f, 1.0f}, {2.0f, 2.0f, 2.0f}, {4, 1, 4}), std::domain_error);
}

int main()
{
    test_values();
    test_log_axes();
    test_errors();
    return boost::math::test::report_errors();
}

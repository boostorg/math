//  Copyright Matt Borland 2024.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

#ifdef BOOST_MATH_ENABLE_SYCL
#include "sycl/sycl.hpp"
#endif

#ifndef BOOST_MATH_BUILD_MODULE
#include <boost/math/special_functions/log1p.hpp>
#else
import boost.math;
#endif

#ifndef BOOST_MATH_BUILD_MODULE
#include <random>
#include <cmath>
#endif
#include "math_unit_test.hpp"

constexpr int N = 50000;

template <typename T>
void test()
{
    std::mt19937_64 rng(42);
    std::uniform_real_distribution<T> dist(0, 0.01);

    for (int n = 0; n < N; ++n)
    {
        const T value (dist(rng));
        CHECK_ULP_CLOSE(std::log1p(value), boost::math::log1p(value), 10);
    }
}

template <typename T>
void test_log1pmx()
{
    std::mt19937_64 rng(42);
    std::uniform_real_distribution<T> dist(0, 0.01);

    for (int n = 0; n < N; ++n)
    {
        const T value (dist(rng));
        CHECK_ULP_CLOSE(std::log1p(value) - value, boost::math::log1pmx(value), 1e9);
    }

    std::uniform_real_distribution<T> dist2(0, 10);

    for (int n = 0; n < 100; ++n)
    {
        const T value (dist2(rng));
        CHECK_ULP_CLOSE(std::log1p(value) - value, boost::math::log1pmx(value), 1e9);
    }
    // Arb:
    CHECK_ULP_CLOSE(T(-0.007216964343616545461205890529478294931519L), boost::math::log1pmx(T(0.125)), 4);
    CHECK_ULP_CLOSE(T(-0.1903842120645773137291114994731734065139L), boost::math::log1pmx(T(0.75)), 4);
    CHECK_ULP_CLOSE(T(-0.2761015177546349917397641612903490618521L), boost::math::log1pmx(T(0.9375)), 4);
    CHECK_ULP_CLOSE(T(-0.1931471805599453094172321214581765680755L), boost::math::log1pmx(T(-0.5)), 4);
    CHECK_ULP_CLOSE(T(-0.6362943611198906188344642429163531361510L), boost::math::log1pmx(T(-0.75)), 4);
    CHECK_ULP_CLOSE(T(-1.204441541679835928251696364374529704227L), boost::math::log1pmx(T(-0.875)), 4);

#ifndef BOOST_MATH_NO_EXCEPTIONS
    CHECK_THROW(boost::math::log1pmx(T(-1.1)), std::domain_error);
    CHECK_THROW(boost::math::log1pmx(T(-1.0)), std::overflow_error);
#endif
}

int main()
{
    test<float>();
    test<double>();

    test_log1pmx<float>();
    test_log1pmx<double>();

    return boost::math::test::report_errors();
}

//           Copyright Maksym Zhelyeznyakov 2025-2026.
// Distributed under the Boost Software License, Version 1.0.
//      (See accompanying file LICENSE_1_0.txt or copy at
//           https://www.boost.org/LICENSE_1_0.txt)

#include "test_autodiff_reverse.hpp"
#include <vector>

using namespace rdiff;
template<typename T>
T test_add(T x[5])
{
    return x[0] + x[1] + x[2] + x[3] + x[4];
}
template <class T>
void addition()
{
    RandomSample<T> rng{-100, 100};
    T               x1_v               = rng.next();
    T               x2_v               = rng.next();
    T               test_rvar_p_rvar_v = x1_v + x2_v;

    rvar<T, 1>      x1                 = x1_v;
    rvar<T, 1>      x2                 = x2_v;

    rvar<T, 1>      test_rvar_p_rvar   = x1 + x2;
    rvar<T, 1>      test_rvar_p_float  = x1 + x2_v;
    rvar<T, 1>      test_float_p_rvar  = x1_v + x2;
    if (!CHECK_EQUAL(test_rvar_p_rvar_v, test_rvar_p_rvar.item())) { return; }
    if (!CHECK_EQUAL(test_rvar_p_rvar_v, test_rvar_p_float.item())) { return; }
    if (!CHECK_EQUAL(test_float_p_rvar.item(), test_rvar_p_rvar_v)) { return; }

    gradient_tape<T, 1>& tape = get_active_tape<T, 1>();
    tape.zero_grad();
    test_rvar_p_rvar.backward();
    if (!CHECK_EQUAL(x1.adjoint(), T(1.0))) { return; }
    if (!CHECK_EQUAL(x2.adjoint(), T(1.0))) { return; }

    tape.zero_grad();
    rvar<T, 1> z = x1 + x1 + x1 + x1 + x1;
    z.backward();
    if (!CHECK_EQUAL(x1.adjoint(), T(5.0))) { return; }
}

template <class T>
void multiplication()
{
    RandomSample<T> rng{T(-100), T(100)};
    T               x1_v               = rng.next();
    T               x2_v               = rng.next();
    T               test_rvar_p_rvar_v = x1_v * x2_v;

    rvar<T, 1>      x1                 = x1_v;
    rvar<T, 1>      x2                 = x2_v;

    rvar<T, 1>      test_rvar_p_rvar   = x1 * x2;
    rvar<T, 1>      test_rvar_p_float  = x1 * x2_v;
    rvar<T, 1>      test_float_p_rvar  = x1_v * x2;

    if (!CHECK_EQUAL(test_rvar_p_rvar_v, test_rvar_p_rvar.item())) { return; }
    if (!CHECK_EQUAL(test_rvar_p_rvar_v, test_rvar_p_float.item())) { return; }
    if (!CHECK_EQUAL(test_float_p_rvar.item(), test_rvar_p_rvar_v)) { return; }

    gradient_tape<T, 1>& tape = get_active_tape<T, 1>();
    tape.zero_grad();
    test_rvar_p_rvar.backward();
    if (!CHECK_EQUAL(x1.adjoint(), x2_v)) { return; }
    if (!CHECK_EQUAL(x2.adjoint(), x1_v)) { return; }

    tape.zero_grad();
    auto       z = x1 * x1 * x1 * x1 * x1;
    rvar<T, 1> zz(z);
    zz.backward();
    if (!CHECK_RELATIVE_ERROR(x1.adjoint(), T(5) * x1_v * x1_v * x1_v * x1_v, (boost_close_tol<T>()) / 100)) { return; }
    tape.clear();
}

template <class T>
void minus()
{
    RandomSample<T> rng{-100, 100};
    T               x1_v               = rng.next();
    T               x2_v               = rng.next();
    T               test_rvar_p_rvar_v = x1_v - x2_v;

    rvar<T, 1>      x1                 = x1_v;
    rvar<T, 1>      x2                 = x2_v;

    rvar<T, 1>      test_rvar_p_rvar   = x1 - x2;
    rvar<T, 1>      test_rvar_p_float  = x1 - x2_v;
    rvar<T, 1>      test_float_p_rvar  = x1_v - x2;

    if (!CHECK_EQUAL(test_rvar_p_rvar_v, test_rvar_p_rvar.item())) { return; }
    if (!CHECK_EQUAL(test_rvar_p_rvar_v, test_rvar_p_float.item())) { return; }
    if (!CHECK_EQUAL(test_float_p_rvar.item(), test_rvar_p_rvar_v)) { return; }

    gradient_tape<T, 1>& tape = get_active_tape<T, 1>();
    tape.zero_grad();
    test_rvar_p_rvar.backward();
    if (!CHECK_EQUAL(x1.adjoint(), T(1.0))) { return; }
    if (!CHECK_EQUAL(x2.adjoint(), T(-1.0))) { return; }

    tape.zero_grad();
    auto       z = -x1 - x1 - x1 - x1 - x1;
    rvar<T, 1> zz(z);
    zz.backward();
    if (!CHECK_RELATIVE_ERROR(x1.adjoint(), -5, (boost_close_tol<T>()) / 100)) { return; }
    tape.clear();
}

template <class T>
void division()
{
    RandomSample<T> rng{-1, 1};
    T               x1_v               = rng.next();
    T               x2_v               = rng.next();
    T               test_rvar_p_rvar_v = x1_v / x2_v;

    rvar<T, 1>      x1                 = x1_v;
    rvar<T, 1>      x2                 = x2_v;

    rvar<T, 1>      test_rvar_p_rvar   = x1 / x2;
    rvar<T, 1>      test_rvar_p_float  = x1 / x2_v;
    rvar<T, 1>      test_float_p_rvar  = x1_v / x2;

    if (!CHECK_EQUAL(test_rvar_p_rvar_v, test_rvar_p_rvar.item())) { return; }
    if (!CHECK_EQUAL(test_rvar_p_rvar_v, test_rvar_p_float.item())) { return; }
    if (!CHECK_EQUAL(test_float_p_rvar.item(), test_rvar_p_rvar_v)) { return; }

    gradient_tape<T, 1>& tape = get_active_tape<T, 1>();
    tape.zero_grad();
    test_rvar_p_rvar.backward();
    if (!CHECK_RELATIVE_ERROR(x1.adjoint(), 1.0 / x2_v, (boost_close_tol<T>()) / 100)) { return; }
    if (!CHECK_RELATIVE_ERROR(x2.adjoint(), -x1_v / (x2_v * x2_v), (boost_close_tol<T>()) / 100)) { return; }

    tape.zero_grad();
    auto       z = 2.0 / x1 / x1 / x1 / x1 / x1;
    rvar<T, 1> zz(z);
    zz.backward();
    if (!CHECK_RELATIVE_ERROR(x1.adjoint(),
                        -10 / (x1_v * x1_v * x1_v * x1_v * x1_v * x1_v), (boost_close_tol<T>()) / 100)) { return; }
    tape.clear();
}

/* gradient test function */
template<typename T>
T f(T x, T y)
{
    return (x * y) / ((x + y) * (x - y));
}

template<typename T>
std::vector<T> grad_f_a(T x, T y)
{
    T f_x = static_cast<T>(y * (-pow(x, 2) - pow(y, 2))
                           / (pow(x, 4) - 2 * pow(x, 2) * pow(y, 2) + pow(y, 4)));
    T f_y = static_cast<T>(x * (pow(x, 2) + pow(y, 2))
                           / (pow(x, 4) - 2 * pow(x, 2) * pow(y, 2) + pow(y, 4)));
    return {f_x, f_y};
}

template<typename T>
std::vector<std::vector<T>> hess_f_a(T x, T y)
{
    T f_xx = static_cast<T>(
        2 * x * y * (pow(x, 2) + 3 * pow(y, 2))
        / (pow(x, 6) - 3 * pow(x, 4) * pow(y, 2) + 3 * pow(x, 2) * pow(y, 4) - pow(y, 6)));
    T f_xy = static_cast<T>(
        (-pow(x, 4) - 6 * pow(x, 2) * pow(y, 2) - pow(y, 4))
        / (pow(x, 6) - 3 * pow(x, 4) * pow(y, 2) + 3 * pow(x, 2) * pow(y, 4) - pow(y, 6)));
    T f_yx = static_cast<T>(
        (-pow(x, 4) - 6 * pow(x, 2) * pow(y, 2) - pow(y, 4))
        / (pow(x, 6) - 3 * pow(x, 4) * pow(y, 2) + 3 * pow(x, 2) * pow(y, 4) - pow(y, 6)));
    T f_yy = static_cast<T>(
        2 * x * y * (3 * pow(x, 2) + pow(y, 2))
        / (pow(x, 6) - 3 * pow(x, 4) * pow(y, 2) + 3 * pow(x, 2) * pow(y, 4) - pow(y, 6)));
    return {{f_xx, f_xy}, {f_yx, f_yy}};
}

template<typename T>
std::vector<std::vector<std::vector<T>>> df_3_a(T x, T y)
{
    T f_xxx = static_cast<T>(6 * y * (-pow(x, 4) - 6 * pow(x, 2) * pow(y, 2) - pow(y, 4))
                             / (pow(x, 8) - 4 * pow(x, 6) * pow(y, 2) + 6 * pow(x, 4) * pow(y, 4)
                                - 4 * pow(x, 2) * pow(y, 6) + pow(y, 8)));
    T f_xxy = static_cast<T>(2 * x * (pow(x, 4) + 14 * pow(x, 2) * pow(y, 2) + 9 * pow(y, 4))
                             / (pow(x, 8) - 4 * pow(x, 6) * pow(y, 2) + 6 * pow(x, 4) * pow(y, 4)
                                - 4 * pow(x, 2) * pow(y, 6) + pow(y, 8)));
    T f_xyx = static_cast<T>(2 * x * (pow(x, 4) + 14 * pow(x, 2) * pow(y, 2) + 9 * pow(y, 4))
                             / (pow(x, 8) - 4 * pow(x, 6) * pow(y, 2) + 6 * pow(x, 4) * pow(y, 4)
                                - 4 * pow(x, 2) * pow(y, 6) + pow(y, 8)));
    T f_xyy = static_cast<T>(2 * y * (-9 * pow(x, 4) - 14 * pow(x, 2) * pow(y, 2) - pow(y, 4))
                             / (pow(x, 8) - 4 * pow(x, 6) * pow(y, 2) + 6 * pow(x, 4) * pow(y, 4)
                                - 4 * pow(x, 2) * pow(y, 6) + pow(y, 8)));
    T f_yxx = static_cast<T>(2 * x * (pow(x, 4) + 14 * pow(x, 2) * pow(y, 2) + 9 * pow(y, 4))
                             / (pow(x, 8) - 4 * pow(x, 6) * pow(y, 2) + 6 * pow(x, 4) * pow(y, 4)
                                - 4 * pow(x, 2) * pow(y, 6) + pow(y, 8)));
    T f_yxy = static_cast<T>(2 * y * (-9 * pow(x, 4) - 14 * pow(x, 2) * pow(y, 2) - pow(y, 4))
                             / (pow(x, 8) - 4 * pow(x, 6) * pow(y, 2) + 6 * pow(x, 4) * pow(y, 4)
                                - 4 * pow(x, 2) * pow(y, 6) + pow(y, 8)));
    T f_yyx = static_cast<T>(2 * y * (-9 * pow(x, 4) - 14 * pow(x, 2) * pow(y, 2) - pow(y, 4))
                             / (pow(x, 8) - 4 * pow(x, 6) * pow(y, 2) + 6 * pow(x, 4) * pow(y, 4)
                                - 4 * pow(x, 2) * pow(y, 6) + pow(y, 8)));
    T f_yyy = static_cast<T>(6 * x * (pow(x, 4) + 6 * pow(x, 2) * pow(y, 2) + pow(y, 4))
                             / (pow(x, 8) - 4 * pow(x, 6) * pow(y, 2) + 6 * pow(x, 4) * pow(y, 4)
                                - 4 * pow(x, 2) * pow(y, 6) + pow(y, 8)));
    return {{{f_xxx, f_xxy}, {f_xyx, f_xyy}}, {{f_yxx, f_yxy}, {f_yyx, f_yyy}}};
}
template<typename T>
std::vector<std::vector<std::vector<std::vector<T>>>> df_4_a(T x, T y)
{
    T f_xxxx = static_cast<T>(24 * x * y * (pow(x, 4) + 10 * pow(x, 2) * pow(y, 2) + 5 * pow(y, 4))
                              / (pow(x, 10) - 5 * pow(x, 8) * pow(y, 2) + 10 * pow(x, 6) * pow(y, 4)
                                 - 10 * pow(x, 4) * pow(y, 6) + 5 * pow(x, 2) * pow(y, 8)
                                 - pow(y, 10)));
    T f_xxxy = static_cast<T>(
        6 * (-pow(x, 6) - 25 * pow(x, 4) * pow(y, 2) - 35 * pow(x, 2) * pow(y, 4) - 3 * pow(y, 6))
        / (pow(x, 10) - 5 * pow(x, 8) * pow(y, 2) + 10 * pow(x, 6) * pow(y, 4)
           - 10 * pow(x, 4) * pow(y, 6) + 5 * pow(x, 2) * pow(y, 8) - pow(y, 10)));
    T f_xxyx = static_cast<T>(
        6 * (-pow(x, 6) - 25 * pow(x, 4) * pow(y, 2) - 35 * pow(x, 2) * pow(y, 4) - 3 * pow(y, 6))
        / (pow(x, 10) - 5 * pow(x, 8) * pow(y, 2) + 10 * pow(x, 6) * pow(y, 4)
           - 10 * pow(x, 4) * pow(y, 6) + 5 * pow(x, 2) * pow(y, 8) - pow(y, 10)));
    T f_xxyy = static_cast<T>(
        (72 * pow(x, 5) * y + 240 * pow(x, 3) * pow(y, 3) + 72 * x * pow(y, 5))
        / (pow(x, 10) - 5 * pow(x, 8) * pow(y, 2) + 10 * pow(x, 6) * pow(y, 4)
           - 10 * pow(x, 4) * pow(y, 6) + 5 * pow(x, 2) * pow(y, 8) - pow(y, 10)));
    T f_xyxx = static_cast<T>(
        6 * (-pow(x, 6) - 25 * pow(x, 4) * pow(y, 2) - 35 * pow(x, 2) * pow(y, 4) - 3 * pow(y, 6))
        / (pow(x, 10) - 5 * pow(x, 8) * pow(y, 2) + 10 * pow(x, 6) * pow(y, 4)
           - 10 * pow(x, 4) * pow(y, 6) + 5 * pow(x, 2) * pow(y, 8) - pow(y, 10)));
    T f_xyxy = static_cast<T>(
        (72 * pow(x, 5) * y + 240 * pow(x, 3) * pow(y, 3) + 72 * x * pow(y, 5))
        / (pow(x, 10) - 5 * pow(x, 8) * pow(y, 2) + 10 * pow(x, 6) * pow(y, 4)
           - 10 * pow(x, 4) * pow(y, 6) + 5 * pow(x, 2) * pow(y, 8) - pow(y, 10)));
    T f_xyyx = static_cast<T>(
        (72 * pow(x, 5) * y + 240 * pow(x, 3) * pow(y, 3) + 72 * x * pow(y, 5))
        / (pow(x, 10) - 5 * pow(x, 8) * pow(y, 2) + 10 * pow(x, 6) * pow(y, 4)
           - 10 * pow(x, 4) * pow(y, 6) + 5 * pow(x, 2) * pow(y, 8) - pow(y, 10)));
    T f_xyyy = static_cast<T>(
        6 * (-3 * pow(x, 6) - 35 * pow(x, 4) * pow(y, 2) - 25 * pow(x, 2) * pow(y, 4) - pow(y, 6))
        / (pow(x, 10) - 5 * pow(x, 8) * pow(y, 2) + 10 * pow(x, 6) * pow(y, 4)
           - 10 * pow(x, 4) * pow(y, 6) + 5 * pow(x, 2) * pow(y, 8) - pow(y, 10)));
    T f_yxxx = static_cast<T>(
        6 * (-pow(x, 6) - 25 * pow(x, 4) * pow(y, 2) - 35 * pow(x, 2) * pow(y, 4) - 3 * pow(y, 6))
        / (pow(x, 10) - 5 * pow(x, 8) * pow(y, 2) + 10 * pow(x, 6) * pow(y, 4)
           - 10 * pow(x, 4) * pow(y, 6) + 5 * pow(x, 2) * pow(y, 8) - pow(y, 10)));
    T f_yxxy = static_cast<T>(
        (72 * pow(x, 5) * y + 240 * pow(x, 3) * pow(y, 3) + 72 * x * pow(y, 5))
        / (pow(x, 10) - 5 * pow(x, 8) * pow(y, 2) + 10 * pow(x, 6) * pow(y, 4)
           - 10 * pow(x, 4) * pow(y, 6) + 5 * pow(x, 2) * pow(y, 8) - pow(y, 10)));
    T f_yxyx = static_cast<T>(
        (72 * pow(x, 5) * y + 240 * pow(x, 3) * pow(y, 3) + 72 * x * pow(y, 5))
        / (pow(x, 10) - 5 * pow(x, 8) * pow(y, 2) + 10 * pow(x, 6) * pow(y, 4)
           - 10 * pow(x, 4) * pow(y, 6) + 5 * pow(x, 2) * pow(y, 8) - pow(y, 10)));
    T f_yxyy = static_cast<T>(
        6 * (-3 * pow(x, 6) - 35 * pow(x, 4) * pow(y, 2) - 25 * pow(x, 2) * pow(y, 4) - pow(y, 6))
        / (pow(x, 10) - 5 * pow(x, 8) * pow(y, 2) + 10 * pow(x, 6) * pow(y, 4)
           - 10 * pow(x, 4) * pow(y, 6) + 5 * pow(x, 2) * pow(y, 8) - pow(y, 10)));
    T f_yyxx = static_cast<T>(
        (72 * pow(x, 5) * y + 240 * pow(x, 3) * pow(y, 3) + 72 * x * pow(y, 5))
        / (pow(x, 10) - 5 * pow(x, 8) * pow(y, 2) + 10 * pow(x, 6) * pow(y, 4)
           - 10 * pow(x, 4) * pow(y, 6) + 5 * pow(x, 2) * pow(y, 8) - pow(y, 10)));
    T f_yyxy = static_cast<T>(
        6 * (-3 * pow(x, 6) - 35 * pow(x, 4) * pow(y, 2) - 25 * pow(x, 2) * pow(y, 4) - pow(y, 6))
        / (pow(x, 10) - 5 * pow(x, 8) * pow(y, 2) + 10 * pow(x, 6) * pow(y, 4)
           - 10 * pow(x, 4) * pow(y, 6) + 5 * pow(x, 2) * pow(y, 8) - pow(y, 10)));
    T f_yyyx = static_cast<T>(
        6 * (-3 * pow(x, 6) - 35 * pow(x, 4) * pow(y, 2) - 25 * pow(x, 2) * pow(y, 4) - pow(y, 6))
        / (pow(x, 10) - 5 * pow(x, 8) * pow(y, 2) + 10 * pow(x, 6) * pow(y, 4)
           - 10 * pow(x, 4) * pow(y, 6) + 5 * pow(x, 2) * pow(y, 8) - pow(y, 10)));
    T f_yyyy = static_cast<T>(24 * x * y * (5 * pow(x, 4) + 10 * pow(x, 2) * pow(y, 2) + pow(y, 4))
                              / (pow(x, 10) - 5 * pow(x, 8) * pow(y, 2) + 10 * pow(x, 6) * pow(y, 4)
                                 - 10 * pow(x, 4) * pow(y, 6) + 5 * pow(x, 2) * pow(y, 8)
                                 - pow(y, 10)));
    return {{{{f_xxxx, f_xxxy}, {f_xxyx, f_xxyy}}, {{f_xyxx, f_xyxy}, {f_xyyx, f_xyyy}}},
            {{{f_yxxx, f_yxxy}, {f_yxyx, f_yxyy}}, {{f_yyxx, f_yyxy}, {f_yyyx, f_yyyy}}}};
}

template <class T>
void first_derivative()
{
    //RandomSample<T> rng{-1, 1};
    T x(1.1224);   //rng.next();
    T y(5.213414); //rng.next();

    rvar<T, 1>      x_ad              = x;
    rvar<T, 1>      y_ad              = y;

    //T               fv                = f(x, y);
    rvar<T, 1>      f_ad              = f(x_ad, y_ad);
    auto            grad_f_analytical = grad_f_a(x, y);
    /* intended use case */
    f_ad.backward();
    if (!CHECK_RELATIVE_ERROR(x_ad.adjoint(), grad_f_analytical[0], (boost_close_tol<T>()) / 100)) { return; }
    if (!CHECK_RELATIVE_ERROR(y_ad.adjoint(), grad_f_analytical[1], (boost_close_tol<T>()) / 100)) { return; }

    gradient_tape<T, 1, BOOST_MATH_BUFFER_SIZE>& tape = get_active_tape<T, 1>();
    tape.zero_grad();

    /* grad test */
    auto grad_func_test_grad    = grad(f_ad, &x_ad, &y_ad);
    /* grad_nd test */
    auto grad_nd_func_test_grad = grad_nd<1>(f_ad, &x_ad, &y_ad);

    for (int i = 0; i < 2; i++) {
        if (!CHECK_RELATIVE_ERROR(grad_func_test_grad[i], grad_f_analytical[i], (boost_close_tol<T>()) / 100)) { return; }
        if (!CHECK_RELATIVE_ERROR(grad_nd_func_test_grad[i], grad_f_analytical[i], (boost_close_tol<T>()) / 100)) { return; }
    }
}
template <class T>
void second_derivative_and_hessian()
{
    //RandomSample<T>                   rng{1, 1};
    T x = 1.0; //; rng.next();
    T y = 1.5; //rng.next();

    rvar<T, 2>                        x_ad = x;
    rvar<T, 2>                        y_ad = y;

    //T                                 fv   = f(x, y);
    rvar<T, 2>                        f_ad = f(x_ad, y_ad);
    gradient_tape<T, 2, BOOST_MATH_BUFFER_SIZE>& tape = get_active_tape<T, 2>();
    tape.zero_grad();

    auto hess_analytical   = hess_f_a(x, y);
    auto hess_func_test    = hess(f_ad, &x_ad, &y_ad);
    auto grad_nd_func_test = grad_nd<2>(f_ad, &x_ad, &y_ad);

    for (int i = 0; i < 2; i++) {
        for (int j = 0; j < 2; j++) {
            if (!CHECK_RELATIVE_ERROR(hess_func_test[i][j], hess_analytical[i][j], (boost_close_tol<T>()) / 100)) { return; }
            if (!CHECK_RELATIVE_ERROR(hess_func_test[i][j], grad_nd_func_test[i][j], (boost_close_tol<T>()) / 100)) { return; }
        }
    }
}

template <class T>
void order_3_der()
{
    //RandomSample<T>                   rng{1, 2};
    T x = 1; //rng.next();
    T y = 2; //rng.next();

    rvar<T, 3>                        x_ad = x;
    rvar<T, 3>                        y_ad = y;

    //T                                 fv   = f(x, y);
    rvar<T, 3>                        f_ad = f(x_ad, y_ad);
    gradient_tape<T, 3, BOOST_MATH_BUFFER_SIZE>& tape = get_active_tape<T, 3>();
    tape.zero_grad();

    auto                                     df3     = df_3_a(x, y);
    auto                                     grad_ad = grad(f_ad, &x_ad, &y_ad);

    std::vector<std::vector<std::vector<T>>> grad_tensor;
    for (int i = 0; i < 2; i++) {
        auto df_hess = hess(grad_ad[i], &x_ad, &y_ad);
        grad_tensor.push_back(df_hess);
    }
    auto grad_nd_func_test = grad_nd<3>(f_ad, &x_ad, &y_ad);
    for (int i = 0; i < 2; i++) {
        for (int j = 0; j < 2; j++) {
            for (int k = 0; k < 2; k++) {
                if (!CHECK_RELATIVE_ERROR(grad_tensor[i][j][k], df3[i][j][k], (boost_close_tol<T>()) / 100)) { return; }
                if (!CHECK_RELATIVE_ERROR(grad_nd_func_test[i][j][k], df3[i][j][k], (boost_close_tol<T>()) / 100)) { return; }
            }
        }
    }
}

template <class T>
void fourth_derivative()
{
    //RandomSample<T> rng{1, 2};
    // this derivative is a bit unstable and so the tests
    // are difficult to get to pass for floats and doubles (need long doubles)
    // but its stable enough at x=1 y=2
    T x_val = 1; //rng.next();
    T y_val = 2; //rng.next();

    rvar<T, 4>                                                    x_ad  = x_val;
    rvar<T, 4>                                                    y_ad  = y_val;
    rvar<T, 4>                                                    f_ad  = f(x_ad, y_ad);

    auto                                                          df4   = df_4_a(x_val, y_val);
    auto                                                          gf    = grad(f_ad, &x_ad, &y_ad);
    std::array<std::array<std::array<std::array<T, 2>, 2>, 2>, 2> ggggf;
    for (int i = 0; i < 2; ++i) {
        auto hess1 = grad(gf[i], &x_ad, &y_ad);
        for (int j = 0; j < 2; ++j) {
            auto hess2 = grad(hess1[j], &x_ad, &y_ad);
            for (int k = 0; k < 2; ++k) {
                auto hess3 = grad(hess2[k], &x_ad, &y_ad);
                for (int l = 0; l < 2; ++l) {
                    ggggf[i][j][k][l] = hess3[l];
                }
            }
        }
    }
    auto grad_nd_func_test = grad_nd<4>(f_ad, &x_ad, &y_ad);
    for (int i = 0; i < 2; i++) {
        for (int j = 0; j < 2; j++) {
            for (int k = 0; k < 2; k++) {
                for (int l = 0; l < 2; l++) {
                    if (!CHECK_RELATIVE_ERROR(ggggf[i][j][k][l], df4[i][j][k][l], (boost_close_tol<T>()) / 100)) { return; }
                    if (!CHECK_RELATIVE_ERROR(grad_nd_func_test[i][j][k][l],
                                        df4[i][j][k][l], (boost_close_tol<T>()) / 100)) { return; }
                }
            }
        }
    }
}

// How many nodes recording f(x, y) at order 2 puts on the order 1 tape.
template<typename F>
std::ptrdiff_t first_order_nodes(F f)
{
    rvar<double, 2> x      = 1.5;
    rvar<double, 2> y      = 0.75;
    auto           &tape   = get_active_tape<double, 1>();
    const auto      before = tape.end() - tape.begin();
    rvar<double, 2> z      = f(x, y);
    static_cast<void>(z);
    return tape.end() - tape.begin() - before;
}

void second_order_tape_size()
{
    // one node for each operation in the value, one for the adjoint, and what the partials need
    CHECK_EQUAL(first_order_nodes([](const auto &x, const auto &y) { return x + y; }), std::ptrdiff_t(2));
    CHECK_EQUAL(first_order_nodes([](const auto &x, const auto &y) { return y + 0.3 * (0.7 + 1.1 * x); }), std::ptrdiff_t(5));
}

// Expressions defined outside the library, whose derivatives read the value v.
template<typename T, size_t N, typename ARG>
struct user_exp_expr : public abstract_unary_expression<T, N, ARG, user_exp_expr<T, N, ARG>>
{
    using inner_t = rvar_t<T, N - 1>;
    explicit user_exp_expr(const expression<T, N, ARG> &arg)
        : abstract_unary_expression<T, N, ARG, user_exp_expr<T, N, ARG>>(arg, T(0))
    {}
    inner_t evaluate() const
    {
        using std::exp;
        return exp(this->arg.evaluate());
    }
    static const inner_t derivative(const inner_t &, const inner_t &v, const T &) { return v; }
};
template<typename T, size_t N, typename ARG>
struct user_scaled_exp_expr : public abstract_unary_expression<T, N, ARG, user_scaled_exp_expr<T, N, ARG>>
{
    using inner_t = rvar_t<T, N - 1>;
    user_scaled_exp_expr(const expression<T, N, ARG> &arg, const T &scale)
        : abstract_unary_expression<T, N, ARG, user_scaled_exp_expr<T, N, ARG>>(arg, scale)
    {}
    inner_t evaluate() const
    {
        using std::exp;
        return exp(this->constant * this->arg.evaluate());
    }
    static const inner_t derivative(const inner_t &, const inner_t &v, const T &scale) { return scale * v; }
};
template<typename T, size_t N, typename ARG>
user_scaled_exp_expr<T, N, ARG> scaled_exp(const expression<T, N, ARG> &arg, const T &scale)
{
    return user_scaled_exp_expr<T, N, ARG>(arg, scale);
}
template<typename T, size_t N, typename LHS, typename RHS>
struct user_div_expr : public abstract_binary_expression<T, N, LHS, RHS, user_div_expr<T, N, LHS, RHS>>
{
    using inner_t = rvar_t<T, N - 1>;
    user_div_expr(const expression<T, N, LHS> &l, const expression<T, N, RHS> &r)
        : abstract_binary_expression<T, N, LHS, RHS, user_div_expr<T, N, LHS, RHS>>(l, r)
    {}
    inner_t evaluate() const { return this->lhs.evaluate() / this->rhs.evaluate(); }
    static const inner_t left_derivative(const inner_t &, const inner_t &r, const inner_t &) { return T(1) / r; }
    static const inner_t right_derivative(const inner_t &, const inner_t &r, const inner_t &v) { return -v / r; }
};
template<typename T, size_t N, typename LHS, typename RHS>
user_div_expr<T, N, LHS, RHS> user_div(const expression<T, N, LHS> &l, const expression<T, N, RHS> &r)
{
    return user_div_expr<T, N, LHS, RHS>(l, r);
}
// An operand without variables, which needs no propagatex.
template<typename T, size_t N>
struct user_constant : public expression<T, N, user_constant<T, N>>
{
    rvar_t<T, N - 1> evaluate() const { return rvar_t<T, N - 1>(T(3)); }
};
// A node that is not an abstract expression, and forwards propagatex to its operand.
template<typename T, size_t N, typename ARG>
struct user_twice : public expression<T, N, user_twice<T, N, ARG>>
{
    using arg_type = ARG;
    using inner_t  = rvar_t<T, N - 1>;
    const ARG arg;
    explicit user_twice(const expression<T, N, ARG> &a) : arg(static_cast<const ARG &>(a)) {}
    inner_t evaluate() const { return T(2) * arg.evaluate(); }
    template<size_t arg_index>
    void propagatex(gradient_node<T, N> *node, inner_t adj) const
    {
        arg.template propagatex<arg_index>(node, T(2) * adj);
    }
};
template<typename T, size_t N, typename ARG>
user_twice<T, N, ARG> twice(const expression<T, N, ARG> &arg)
{
    return user_twice<T, N, ARG>(arg);
}
template<typename T>
void user_defined_expressions()
{
    using std::exp;
    rvar<T, 2> x  = T(1.5);
    rvar<T, 2> y  = T(0.75);
    rvar<T, 2> e  = user_exp_expr<T, 2, rvar<T, 2>>(x);
    const auto he = hess(e, &x);
    CHECK_ULP_CLOSE(he[0][0], T(exp(T(1.5))), 5);
    rvar<T, 2> d  = user_div_expr<T, 2, rvar<T, 2>, rvar<T, 2>>(x, y);
    const auto hd = hess(d, &x, &y);
    CHECK_ULP_CLOSE(hd[0][1], T(-1 / (T(0.75) * T(0.75))), 5);
    CHECK_ULP_CLOSE(hd[1][1], T(2 * T(1.5) / (T(0.75) * T(0.75) * T(0.75))), 5);
    rvar<T, 2> n = exp(user_exp_expr<T, 2, rvar<T, 2>>(x)) * user_constant<T, 2>();
    CHECK_ULP_CLOSE(T(3 * exp(exp(T(1.5)))), n.item(), 5);
    CHECK_ULP_CLOSE(T(3 * exp(exp(T(1.5))) * exp(T(1.5))), grad(n, &x)[0].item(), 10);
    rvar<T, 2> s  = scaled_exp(x, T(-2));
    CHECK_ULP_CLOSE(T(exp(T(-3))), s.item(), 5);
    CHECK_ULP_CLOSE(T(4 * exp(T(-3))), hess(s, &x)[0][0], 10);
    rvar<T, 2> t  = twice(exp(x) * y);
    const auto ht = hess(t, &x, &y);
    CHECK_ULP_CLOSE(T(2 * exp(T(1.5)) * T(0.75)), ht[0][0], 10);
    CHECK_ULP_CLOSE(T(2 * exp(T(1.5))), ht[0][1], 10);
}

// A node whose evaluate() returns an expression of a multiprecision type.
template<typename T, size_t N, typename ARG>
struct user_shifted : public expression<T, N, user_shifted<T, N, ARG>>
{
    using arg_type = ARG;
    using inner_t  = rvar_t<T, N - 1>;
    const ARG arg;
    const T   shift;
    user_shifted(const expression<T, N, ARG> &a, const T &s) : arg(static_cast<const ARG &>(a)), shift(s) {}
    auto evaluate() const { return shift * arg.evaluate() + shift; }
    template<size_t arg_index>
    void propagatex(gradient_node<T, N> *node, inner_t adj) const
    {
        arg.template propagatex<arg_index>(node, shift * adj);
    }
};
void multiprecision_expression_as_value()
{
    using T    = bmp::number<bmp::cpp_bin_float<50>, bmp::et_on>;
    using node = user_shifted<T, 1, rvar<T, 1>>;
    static_assert(std::is_same<decltype(rdiff_detail::evaluation<node>::value), const T>::value, "the value must not refer to temporaries");
    rvar<T, 1> x = T(3);
    rvar<T, 1> z = exp(node(x, T(2))) * x;
    CHECK_ULP_CLOSE(T(3 * exp(T(8))), z.item(), 5);
    CHECK_ULP_CLOSE(T(7 * exp(T(8))), T(grad(z, &x)[0]), 10);
}

// A double that counts the calls to its functions.
struct counted
{
    double     v;
    static int calls;
    counted(double x = 0) : v(x) {}
    friend counted operator+(counted a, counted b) { return a.v + b.v; }
    friend counted operator*(counted a, counted b) { return a.v * b.v; }
    friend counted operator/(counted a, counted b) { return a.v / b.v; }
    friend counted operator-(counted a, counted b) { return a.v - b.v; }
    friend counted operator-(counted a) { return -a.v; }
    friend bool    operator==(counted a, counted b) { return a.v == b.v; }
    friend counted exp(counted a) { ++calls; return std::exp(a.v); }
    friend counted sqrt(counted a) { ++calls; return std::sqrt(a.v); }
    friend counted pow(counted a, counted b) { ++calls; return std::pow(a.v, b.v); }
    friend counted log(counted a) { return std::log(a.v); }
    friend counted sin(counted a) { return std::sin(a.v); }
    friend counted cos(counted a) { ++calls; return std::cos(a.v); }
    friend counted tan(counted a) { ++calls; return std::tan(a.v); }
};
int counted::calls = 0;

// How many calls recording f(x, y) makes.
template<typename F>
int count_calls(F f)
{
    rvar<counted, 1> x = counted(1.5);
    rvar<counted, 1> y = counted(0.75);
    counted::calls     = 0;
    rvar<counted, 1> z = f(x, y);
    static_cast<void>(z);
    return counted::calls;
}

void values_are_computed_once()
{
    CHECK_EQUAL(count_calls([](const auto &x, const auto &) { return exp(x); }), 1);
    CHECK_EQUAL(count_calls([](const auto &x, const auto &) { return exp(exp(exp(x))); }), 3);
    CHECK_EQUAL(count_calls([](const auto &x, const auto &y) { return sin(exp(x) * y); }), 2);
    CHECK_EQUAL(count_calls([](const auto &x, const auto &y) { return exp(x) * sqrt(exp(y) + x); }), 3);
    CHECK_EQUAL(count_calls([](const auto &x, const auto &y) { return sin(pow(counted(2), x * y)) / sqrt(y); }), 3);
    CHECK_EQUAL(count_calls([](const auto &x, const auto &y) { return pow(x, y); }), 2);
    CHECK_EQUAL(count_calls([](const auto &x, const auto &) { return tan(x); }), 1);
    CHECK_EQUAL(first_order_nodes([](const auto &x, const auto &) { return exp(x); }), std::ptrdiff_t(2));
}

// First and second derivatives of f, inside an expression and on its own.
template<typename T, typename F>
void check_derivatives(F f, T at, T first, T second)
{
    rvar<T, 2> x = at;
    rvar<T, 2> z = f(x);
    CHECK_ULP_CLOSE(first, grad(z, &x)[0].item(), 50);
    CHECK_ULP_CLOSE(second, hess(z, &x)[0][0], 200);
    rvar<T, 2> w = T(3) * f(x) + x;
    CHECK_ULP_CLOSE(T(3 * first + 1), grad(w, &x)[0].item(), 50);
    CHECK_ULP_CLOSE(T(3 * second), hess(w, &x)[0][0], 200);
}

template<typename T>
void derivatives_from_the_value()
{
    using std::exp;
    using std::log;
    using std::pow;
    using std::sqrt;
    using std::tan;
    const T x = T(0.375);
    check_derivatives<T>([](const auto &a) { return exp(a); }, x, exp(x), exp(x));
    check_derivatives<T>([](const auto &a) { return sqrt(a); }, x, 1 / (2 * sqrt(x)), -1 / (4 * x * sqrt(x)));
    check_derivatives<T>([](const auto &a) { return pow(T(5), a); }, x, pow(T(5), x) * log(T(5)),
                         pow(T(5), x) * log(T(5)) * log(T(5)));
    const T t = tan(x);
    check_derivatives<T>([](const auto &a) { return tan(a); }, x, 1 + t * t, 2 * t * (1 + t * t));
    const T half_root_pi = boost::math::constants::root_pi<T>() / 2;
    const T p            = boost::math::erf_inv(x);
    const T dp           = half_root_pi * exp(p * p);
    check_derivatives<T>([](const auto &a) { return erf_inv(a); }, x, dp, 2 * p * dp * dp);
    const T q  = boost::math::erfc_inv(x);
    const T dq = -half_root_pi * exp(q * q);
    check_derivatives<T>([](const auto &a) { return erfc_inv(a); }, x, dq, 2 * q * dq * dq);
}

// An expression held in auto is evaluated when it is assigned, not when it is built.
template<typename T, size_t N, typename F>
void held_expression_after_rewind(F f, bool rewind_all)
{
    rvar<T, N> x      = T(1.5);
    rvar<T, N> y      = T(0.75);
    auto      &tape   = get_active_tape<T, N>();
    auto      &tape_2 = get_active_tape<T, 2>();
    auto      &tape_1 = get_active_tape<T, 1>();
    tape.add_checkpoint();
    tape_2.add_checkpoint();
    tape_1.add_checkpoint();
    const auto expr = f(x, y);
    rvar<T, N> z    = expr;
    const auto want = hess(z, &x, &y);
    std::vector<T> want_values;
    for (const auto &row : want) {
        for (const auto &h : row) {
            want_values.push_back(static_cast<T>(h));
        }
    }
    if (rewind_all) {
        tape.rewind_to_last_checkpoint();
        tape_2.rewind_to_last_checkpoint();
    }
    tape_1.rewind_to_last_checkpoint();
    rvar<T, N> w   = expr;
    const auto got = hess(w, &x, &y);
    CHECK_EQUAL(w.item(), z.item());
    for (int i = 0; i < 2; ++i) {
        for (int j = 0; j < 2; ++j) {
            CHECK_EQUAL(static_cast<T>(got[i][j]), want_values[2 * i + j]);
        }
    }
    tape.pop_checkpoint();
    tape_2.pop_checkpoint();
    tape_1.pop_checkpoint();
}

int main()
{
   boost::mp11::mp_for_each<boost::mp11::mp_transform<boost::mp11::mp_identity, all_float_types>>([](auto t) { addition<typename decltype(t)::type>(); });
   boost::mp11::mp_for_each<boost::mp11::mp_transform<boost::mp11::mp_identity, all_float_types>>([](auto t) { multiplication<typename decltype(t)::type>(); });
   boost::mp11::mp_for_each<boost::mp11::mp_transform<boost::mp11::mp_identity, all_float_types>>([](auto t) { minus<typename decltype(t)::type>(); });
   boost::mp11::mp_for_each<boost::mp11::mp_transform<boost::mp11::mp_identity, all_float_types>>([](auto t) { division<typename decltype(t)::type>(); });
   boost::mp11::mp_for_each<boost::mp11::mp_transform<boost::mp11::mp_identity, all_float_types>>([](auto t) { first_derivative<typename decltype(t)::type>(); });
   boost::mp11::mp_for_each<boost::mp11::mp_transform<boost::mp11::mp_identity, all_float_types>>([](auto t) { second_derivative_and_hessian<typename decltype(t)::type>(); });
   boost::mp11::mp_for_each<boost::mp11::mp_transform<boost::mp11::mp_identity, all_float_types>>([](auto t) { order_3_der<typename decltype(t)::type>(); });
   boost::mp11::mp_for_each<boost::mp11::mp_transform<boost::mp11::mp_identity, all_float_types>>([](auto t) { fourth_derivative<typename decltype(t)::type>(); });
   boost::mp11::mp_for_each<boost::mp11::mp_transform<boost::mp11::mp_identity, all_float_types>>([](auto t) { derivatives_from_the_value<typename decltype(t)::type>(); });
   boost::mp11::mp_for_each<boost::mp11::mp_transform<boost::mp11::mp_identity, all_float_types>>([](auto t) { user_defined_expressions<typename decltype(t)::type>(); });
#ifdef BOOST_MATH_REVERSE_MODE_ET_ON
   boost::mp11::mp_for_each<boost::mp11::mp_transform<boost::mp11::mp_identity, all_float_types>>([](auto t) {
       using T = typename decltype(t)::type;
       held_expression_after_rewind<T, 2>([](const auto &x, const auto &y) { return (x * y + T(2)) * (x - y) / (x * x + T(1)); }, true);
   });
   multiprecision_expression_as_value();
   second_order_tape_size();
   values_are_computed_once();
   const auto f = [](const auto &x, const auto &y) { return exp(sqrt(x * y) * y) * sin(exp(x)); };
   for (const bool rewind_all : {false, true}) {
       held_expression_after_rewind<double, 2>(f, rewind_all);
       held_expression_after_rewind<double, 3>(f, rewind_all);
   }
#endif
   return boost::math::test::report_errors();
}

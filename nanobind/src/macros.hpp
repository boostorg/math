// Copyright 2026 Nick Thompson
// Distributed under the Boost Software License, Version 1.0.
// https://www.boost.org/LICENSE_1_0.txt
//
// Shorthands for the common all-real signatures. The function name is the
// Python name and the Boost.Math function called through bm::; doc is the docstring.

#ifndef BOOST_MATH_NANOBIND_MACROS_HPP
#define BOOST_MATH_NANOBIND_MACROS_HPP

#define BMPY_R1(fn, a, doc) \
   bmpy::def_vec<bmpy::Real>(m, #fn, []<class T>(T x0) { return bm::fn(x0); }, {a}, doc)
#define BMPY_R2(fn, a, b, doc) \
   bmpy::def_vec<bmpy::Real, bmpy::Real>(m, #fn, []<class T>(T x0, T x1) { return bm::fn(x0, x1); }, {a, b}, doc)
#define BMPY_R3(fn, a, b, c, doc)                                                                                          \
   bmpy::def_vec<bmpy::Real, bmpy::Real, bmpy::Real>(m, #fn, []<class T>(T x0, T x1, T x2) { return bm::fn(x0, x1, x2); }, \
                                                     {a, b, c}, doc)
#define BMPY_R4(fn, a, b, c, d, doc)                                                                               \
   bmpy::def_vec<bmpy::Real, bmpy::Real, bmpy::Real, bmpy::Real>(                                             \
       m, #fn, []<class T>(T x0, T x1, T x2, T x3) { return bm::fn(x0, x1, x2, x3); }, {a, b, c, d}, \
       doc)
// One integer argument of type I followed by one real argument.
#define BMPY_I1R1(fn, I, a, b, doc) \
   bmpy::def_vec<bmpy::Int<I>, bmpy::Real>(m, #fn, []<class T>(I n, T x) { return bm::fn(n, x); }, {a, b}, doc)
// One real argument followed by one integer argument of type I.
#define BMPY_R1I1(fn, I, a, b, doc) \
   bmpy::def_vec<bmpy::Real, bmpy::Int<I>>(m, #fn, []<class T>(T x, I n) { return bm::fn(x, n); }, {a, b}, doc)
// Functions of one integer whose result type is the template argument (factorial<T>(n), ...); double only.
#define BMPY_T_I1(fn, I, a, doc) \
   bmpy::def_vec<bmpy::Int<I>>(m, #fn, []<class T>(I n) { return bm::fn<double>(n); }, {a}, doc)

namespace bm = boost::math;

namespace bmpy {

// The derivative that f(T* derivative) stores; NaN if f fails, or is singular and stores none.
template <class T, class F>
T derivative(F f) {
   T d = std::numeric_limits<T>::quiet_NaN();
   f(&d);
   return d;
}

}  // namespace bmpy

#endif

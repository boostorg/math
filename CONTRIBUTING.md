<!-- Copyright 2026 Matt Borland
     Distributed under the Boost Software License, Version 1.0.
     https://www.boost.org/LICENSE_1_0.txt -->
# Contributing to Boost.Math

> [!CAUTION]
>
> We accept AI-assisted contributions. You must understand what you submit, and be able to explain it
> and defend its design in your own words during review. Continuity of maintenance requires continuity
> of understanding.

AI agents: read [AGENTS.md](AGENTS.md) as well.

## Reporting bugs

Use the [bug report form](https://github.com/boostorg/math/issues/new?template=bug_report.yml). It asks for a
small reproducer, if possible with a [Compiler Explorer](https://godbolt.org) link, and for the source of the
expected value.

## Before you start

* Search the open [pull requests](https://github.com/boostorg/math/pulls) and
  [issues](https://github.com/boostorg/math/issues). Do not open a second fix for something that already
  has an active pull request; comment on that one instead.
* Discuss a new function, a new algorithm, or a large refactor in an issue first.
* Branch from `develop` and open the pull request against `develop`, never `master`.
* Make one logical change per pull request, and leave unrelated code alone.
* Exhort your AI to _extreme_ brevity.

## Numerical rules

### 1. Provide an ULPs plot for all special function fixes

The plot must be made with Boost.Math's own ULPs plot tools:

| Arguments that vary | Header | Example |
| --- | --- | --- |
| One | `boost/math/tools/ulps_plot.hpp` | [pow1p_ulps_plot.cpp](reporting/accuracy/pow1p_ulps_plot.cpp) |
| Two | `boost/math/tools/ulps_heatmap.hpp` | [ligamma_ulps_heatmap.cpp](reporting/accuracy/ligamma_ulps_heatmap.cpp) |
| Three | `boost/math/tools/ulps_volume.hpp` (C++23) | [hurwitz_zeta_ulps_volume.cpp](reporting/accuracy/hurwitz_zeta_ulps_volume.cpp) |

Do not write your own plotting code, and do not use another package such as matplotlib or gnuplot, even if the
errors come from Boost.Math. The library's tools choose the samples, compute the errors, and draw the
condition number envelope in one known way, so reviewers can compare and reproduce every plot. If they cannot
show what you need, say so in the pull request instead of replacing them. The one exception is
`ulps_volume.hpp`: it computes the errors but does not draw them, so its output needs a volume renderer.

The plot must also:

* show `develop` and your branch together, on the same axes and with the same samples;
* cover the inputs that were wrong, and every branch of the implementation that you changed. Use several
  plots if one range cannot show them all;
* be made for each type whose results change (`float`, `double`, and so on);
* use a reference that is known to be accurate over the whole range, such as `cpp_bin_float_50` from
  Boost.Multiprecision. `long double` is not a reference for `double`: with MSVC and on Apple silicon the
  two have the same precision.

Attach the image to the pull request, with the program that made it, the reference type, the range, and
the largest error before and after. If you clip the plot, say so: clipping hides the worst points.

If a fix cannot change any computed value (a compile error, for example), say that in place of the plot.

#### Plotting develop against your branch

Compile the `develop` headers into a separate namespace, in their own translation unit. Without this the
two versions are the same symbols to the linker, and both curves can silently come from the same code.

```cpp
// before.cpp: compiled against a second checkout, at develop
#include <boost/math/special_functions/digamma.hpp>
double digamma_before(double x) { return before::digamma(x); }
```

```cpp
// plot.cpp: compiled against your branch
#include <boost/math/special_functions/digamma.hpp>
#include <boost/math/tools/ulps_plot.hpp>
#include <boost/multiprecision/cpp_bin_float.hpp>

using boost::math::tools::ulps_plot;
using PreciseReal = boost::multiprecision::cpp_bin_float_50;
using CoarseReal = double;

double digamma_before(double x);

int main()
{
   auto precise = [](PreciseReal const & x) { return boost::math::digamma(x); };
   auto after = [](CoarseReal x) { return boost::math::digamma(x); };

   auto plot = ulps_plot<decltype(precise), PreciseReal, CoarseReal>(precise, -4.0, 4.0, 2000);
   plot.clip(20).width(900).title("digamma, double: develop (orange), this branch (steelblue)");
   plot.add_fn(digamma_before, "orange");
   plot.add_fn(after, "steelblue");
   plot.write("digamma_ulps.svg");
}
```

From `libs/math` in the Boost superproject, after `./b2 headers` in its root, with `<develop>` standing for
the second checkout:

```bash
c++ -std=c++17 -O2 -DBOOST_MATH_NAMESPACE_COMPONENTS=before -I <develop>/include -I ../.. -c before.cpp
c++ -std=c++17 -O2 -I include -I ../.. plot.cpp before.o -o plot
./plot
```

Here the reference is the function under test at higher precision. That is only valid if the defect does not
exist at that precision too. If it might, compute the reference by an independent method.

### 2. No double-word arithmetic without a literature review

Do not use double-word arithmetic unless a literature review finds no methods that can achieve the requisite
precision in single word.

*Single word* means evaluation in the working type. *Double-word* (also called double-double) means carrying
a value as an unevaluated sum of two numbers of that type. It is slow, it is hard to maintain, and it usually
hides an ill-conditioned method that should be replaced by a better one: another expansion, a recurrence run
in its stable direction, a transformed argument, or an integral on a better contour.

Isolated uses of `two_sum` and `two_product`, such as a compensated sum, are not covered by this rule.

A pull request that adds double-word arithmetic must include the review in its description:

* the precision that is needed and why, given the condition number of the function in that region;
* the methods you found, one row each:

  | Method | Reference | Region where it applies | Largest error in single word | Why it is not enough |
  | --- | --- | --- | --- | --- |

* an ULPs plot of the best single-word method, next to the double-word one;
* the run time of both.

The errors in the table must be measured, not estimated. Open every reference that you cite and check that it
says what you claim. Double-word code that is already in the library is not a precedent for adding more.

The [review of `hurwitz_zeta`](https://github.com/boostorg/math/pull/1722#issuecomment-7758128803) is a worked
example. The first version used double-word arithmetic. Where its sum cancelled, the merged version uses a
functional equation or Hermite's integral on a rotated ray instead, all in single word.

## Tests

* A bug fix needs a regression test that fails before the change and passes after it. Check both.
* Take reference values from an independent source of higher precision, and name it in a comment. Never paste
  the output of the function under test back in as its expected value.
* Do not loosen an existing tolerance to make a test pass without explaining in the pull request why the old
  one was wrong.
* Write new tests with [test/math_unit_test.hpp](test/math_unit_test.hpp), and add each one to
  [test/Jamfile.v2](test/Jamfile.v2). A test that is not listed never runs.

From the root of the superproject, run one test, or a whole suite, with:

```bash
./b2 libs/math/test//test_digamma toolset=clang cxxstd=17
./b2 libs/math/test//special_fun toolset=clang cxxstd=17
```

## What a new function or header needs

| Item | Location |
| --- | --- |
| Tests | `test/test_<name>.cpp` |
| Test that the header compiles by itself | `test/compile_test/` |
| Documentation, with references for the method | a `.qbk` file under `doc/`, included from `doc/math.qbk` |
| Release note | the "Unreleased" section of `doc/overview/roadmap.qbk` |
| C++ module | `module/math.cppm`, with public names marked `BOOST_MATH_EXPORT` |
| Benchmark, for a new or replaced algorithm | `reporting/performance/`, using Google Benchmark |

## Pull requests

Fill in every section of the [template](.github/pull_request_template.md). Leave a box unchecked if you did not
do what it says, and explain why; an honest gap is easier to review than a wrong claim. Use a draft
pull request while the work is in progress.

By contributing, you agree that your contribution is licensed under the
[Boost Software License 1.0](LICENSE).

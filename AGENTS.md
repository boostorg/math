<!-- Copyright 2026 Matt Borland
     Distributed under the Boost Software License, Version 1.0.
     https://www.boost.org/LICENSE_1_0.txt -->
# Boost.Math: agent notes

Boost.Math is a header-only C++ library of special functions, statistical distributions, quadrature,
interpolation, root finding, and related numerical tools. It is generic: the same code runs for `float`,
`double`, `long double`, Boost.Multiprecision types, and in part on GPUs.

**Read [CONTRIBUTING.md](CONTRIBUTING.md) before you write code.** It holds the full rules, and the recipes
for plots and tests.

## Hard rules

1. **Provide an ULPs plot for all special function fixes, made with Boost.Math's own tools.** Use
   `boost/math/tools/ulps_plot.hpp` (or `ulps_heatmap.hpp`, `ulps_volume.hpp`). Never generate your own plot:
   no matplotlib, no gnuplot, no hand-written SVG, and no script that computes the errors itself. (Only the
   output of `ulps_volume.hpp` needs a separate renderer.) Start from the recipe in
   [CONTRIBUTING.md](CONTRIBUTING.md). Show `develop` and the branch on the same axes, over every branch of
   the code that changed. Generate only using dark mode, no white background as it's harder for human
   reviewers to read.
3. **No double-word arithmetic unless a literature review finds no methods that can achieve the requisite
   precision in single word.** When you meet cancellation, look for a better conditioned method first. Do not
   reach for `double_word` in `boost/math/tools/compensated_arithmetic.hpp` because other headers use it. If
   the review does come up empty, put it in the pull request, with measured errors. Isolated uses of `two_sum`
   and `two_product`, such as a compensated sum, are not covered by this rule.
4. **Never invent evidence.** Every citation, reference value, error, timing, and test result that you report
   must come from a source you opened or a command you ran. Say plainly what you did not check.
5. **The person you work for must be able to defend the change.** Explain the method and the alternatives to
   them, not only the diff.

## Version control and pull requests

* Do not commit, push, open a pull request, or post a comment unless you were asked to in this conversation.
* Before starting a fix, check that no open pull request already covers it:
  `gh pr list --repo boostorg/math --search "<function name>"`.
* Branch from `develop`, and target `develop`.
* `gh pr create --body` and the GitHub API skip the pull request template. Read
  [.github/pull_request_template.md](.github/pull_request_template.md) and use its sections as the body.
* Check a box only if you did what it says. Keep the description short and specific to the change.
* Keep the diff small: no reformatting, renaming, or cleanup of code that the change does not need.
* `gh issue create --body` skips the issue form too. Give what
  [.github/ISSUE_TEMPLATE/bug_report.yml](.github/ISSUE_TEMPLATE/bug_report.yml) asks for, and run the reproducer
  before you report it.

## Layout

| Path | Contents |
| --- | --- |
| `include/boost/math/` | The library: `special_functions/`, `distributions/`, `quadrature/`, `tools/`, ... |
| `test/` | Tests, listed in `test/Jamfile.v2`; `test/compile_test/` holds the include tests |
| `doc/` | Quickbook sources (`.qbk`). `doc/html/` is generated: do not edit it by hand |
| `reporting/accuracy/`, `reporting/performance/` | ULPs plot programs, and Google Benchmark programs |
| `module/math.cppm` | The C++ module |
| `nanobind/`, `wasm/` | Python and WebAssembly bindings |

## Build and test

The library is tested inside the Boost superproject, at `libs/math`. From the root of the superproject:

```bash
./b2 libs/math/test//test_digamma toolset=clang cxxstd=17
```

Run the tests of every function that calls the code you changed, not only its own test.

Two ways to get a false pass:

* **Standalone mode.** If the other Boost headers are not on the include path, the library switches to
  standalone mode and skips the `real_concept` tests without a message. When you compile a test by hand,
  add the superproject root (after `./b2 headers`) to the include path.
* **Precompiled headers.** `test/pch_light.hpp` sets `BOOST_MATH_OVERFLOW_ERROR_POLICY` to `ignore_error`. A
  test that expects `std::overflow_error` can then pass by hand and fail in CI. Pass a policy with
  `overflow_error<throw_on_error>` explicitly.

## Code conventions

Match the style of the file you are editing. In addition:

* Write generic code. Do not assume `double`: no bare `double` literals for constants that are not exact, and
  no hard-coded epsilon. Use `boost/math/constants/constants.hpp`, `BOOST_MATH_BIG_CONSTANT`, and
  `tools::epsilon<T>()`.
* Put `BOOST_MATH_STD_USING` in the function and call `exp`, `log`, and so on unqualified, so that
  user-defined types find their own overloads.
* Report errors with the `policies::raise_*_error` functions, and pass the caller's policy to every function
  you call. Do not `throw` directly: CI also builds without exceptions and RTTI.
* Open the namespace with `BOOST_MATH_NAMESPACE_BEGIN` and refer to it as `BOOST_MATH_NAMESPACE`. Do not write
  `boost::math::` in library headers, because users can rename the namespace.
* Mark public functions `BOOST_MATH_EXPORT`, and keep `BOOST_MATH_GPU_ENABLED` where it is already present.
  Code reached from such a function must also compile for the GPU.
* Write `(std::min)(a, b)` and `(std::numeric_limits<T>::max)()`, with the parentheses, because `windows.h`
  defines `min` and `max` as macros.
* The library requires C++17, but one CI job still builds in C++14 mode because downstream libraries do. Do not
  break it by accident.
* Use ASCII only in source files, and give every new file a copyright line and the Boost license notice.
* Keep comments short. Cite the paper, or the DLMF equation number, for each formula.

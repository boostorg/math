<!--
Read https://github.com/boostorg/math/blob/develop/CONTRIBUTING.md first.
Target the develop branch. Fill in every section, or write "not applicable" and why.
-->

## What this changes and why

<!-- What was wrong or missing, for which inputs and types? Link the issue. -->

Fixes #

## Method

<!-- How does it work, and why this way? Cite the formula or paper. Name the alternatives you rejected. -->

## Accuracy

<!--
Required for all special function fixes: an ULPs plot with develop and this branch on the same axes.
It must be made with boost/math/tools/ulps_plot.hpp (or ulps_heatmap.hpp, ulps_volume.hpp).
Plots from matplotlib, gnuplot, or your own plotting code are not accepted.
Attach the image, and the C++ program that made it.
-->

ULPs plot:

| Type | Range | Reference type | Largest error on develop (ULPs) | Largest error on this branch (ULPs) |
| --- | --- | --- | --- | --- |
| | | | | |

## Double-word arithmetic

<!--
Not accepted unless a literature review finds no methods that can achieve the requisite precision in single word.
Isolated uses of two_sum and two_product, such as a compensated sum, are fine.
Write "none added", or give that review here: the methods, their references, and the measured errors.
-->

## Testing

<!-- Which tests did you run, with which compilers and platforms? What did you not test? -->

## Checklist

- [ ] I understand this change, including any part written with AI, and can explain and defend it in review.
- [ ] No other open pull request already does this.
- [ ] An ULPs plot made with Boost.Math's own tools is attached, or this change cannot alter the result of a special function.
- [ ] There is no new double-word arithmetic, or the literature review is above.
- [ ] I opened every reference that I cite, and measured every number that I report.
- [ ] New tests fail before this change, pass after it, and are listed in `test/Jamfile.v2`.
- [ ] The documentation is updated, or no public behavior changed.
- [ ] Huge arguments are tested up to |x|<(DBL_MAX)^1/3, and no heroic workarounds for |x| > (DBL_MAX)^1/3 are implemented unless it induces a security concern (SEGFAULT, hang, etc).
- [ ] I have exhorted any AIs to brevity.

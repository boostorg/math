#  Copyright 2026 Nick Thompson
#  Distributed under the Boost Software License, Version 1.0.
#  https://www.boost.org/LICENSE_1_0.txt
"""The Kullback-Leibler divergence, and the distributions added with it."""

import math

import numpy as np
import pytest
from scipy import stats

import boost.math as bm

d = bm.distributions
kl = d.kullback_leibler_divergence
cat = d.categorical_distribution

PAIRS = [
    (d.bernoulli_distribution(0.3), d.bernoulli_distribution(0.6)),
    (d.beta_distribution(2.5, 1.5), d.beta_distribution(1.0, 4.0)),
    (d.binomial_distribution(20.0, 0.3), d.binomial_distribution(20.0, 0.6)),
    (cat([1.0, 2.0, 3.0, 4.0]), cat(bm.softmax([0.5, -1.0, 2.0, 0.25]))),
    (d.cauchy_distribution(0.5, 2.0), d.cauchy_distribution(-1.0, 0.5)),
    (d.chi_squared_distribution(3.5), d.chi_squared_distribution(7.0)),
    (d.continuous_bernoulli_distribution(0.3), d.continuous_bernoulli_distribution(0.9)),
    (d.dirichlet_distribution([0.5, 2.0, 3.25, 40.0]), d.dirichlet_distribution([3.0, 0.125, 1.0, 8.0])),
    (d.exponential_distribution(2.0), d.exponential_distribution(0.5)),
    (d.extreme_value_distribution(0.5, 2.0), d.extreme_value_distribution(-1.0, 0.5)),
    (d.gamma_distribution(2.5, 1.5), d.gamma_distribution(4.0, 0.5)),
    (d.geometric_distribution(0.3), d.geometric_distribution(0.6)),
    (d.inverse_gamma_distribution(3.0, 2.0), d.inverse_gamma_distribution(1.5, 0.5)),
    (d.laplace_distribution(0.5, 2.0), d.laplace_distribution(-1.0, 0.5)),
    (d.lognormal_distribution(0.25, 1.5), d.lognormal_distribution(-1.0, 0.75)),
    (d.normal_distribution(0.25, 1.5), d.normal_distribution(-1.0, 0.75)),
    (d.pareto_distribution(2.0, 3.0), d.pareto_distribution(1.0, 1.5)),
    (d.poisson_distribution(4.5), d.poisson_distribution(1.5)),
    (d.rayleigh_distribution(1.5), d.rayleigh_distribution(0.5)),
    (d.uniform_distribution(1.0, 2.0), d.uniform_distribution(0.0, 3.0)),
]


@pytest.mark.parametrize("p, q", PAIRS, ids=lambda x: type(x).__name__)
def test_every_family(p, q):
    assert type(kl(p, q)) is float and kl(p, q) > 0 and kl(q, p) > 0
    assert kl(p, p) == 0 and kl(q, q) == 0
    if hasattr(p, "quantile") and type(p).__name__ not in ("bernoulli_distribution", "binomial_distribution",
                                                           "geometric_distribution", "poisson_distribution"):
        # E_p[log p - log q] by the midpoint rule in the cdf of p.
        x = p.quantile((np.arange(200000) + 0.5) / 200000)
        assert kl(p, q) == pytest.approx(np.mean(p.logpdf(x) - q.logpdf(x)), rel=2e-3)


def test_values():
    assert kl(*PAIRS[15]) == pytest.approx(math.log(0.75 / 1.5) + (1.5 ** 2 + 1.25 ** 2) / (2 * 0.75 ** 2) - 0.5, rel=1e-15)
    assert kl(*PAIRS[6]) == pytest.approx(0.37633728249904064, rel=1e-14)
    assert kl(*PAIRS[7]) == pytest.approx(10.905873543148404, rel=1e-14)
    k = np.arange(21.0)
    b, c = stats.binom(20, 0.3), stats.binom(20, 0.6)
    assert kl(*PAIRS[2]) == pytest.approx(np.sum(b.pmf(k) * (b.logpmf(k) - c.logpmf(k))), rel=1e-13)


def test_errors():
    with pytest.raises(TypeError):
        kl(d.normal_distribution(), d.cauchy_distribution())
    with pytest.raises(TypeError):
        kl(d.students_t_distribution(3.0), d.students_t_distribution(4.0))
    # Infinite, where q is zero and p is not: an overflow, which errstate ignores by default.
    assert kl(d.uniform_distribution(0.0, 3.0), d.uniform_distribution(1.0, 2.0)) == math.inf
    assert kl(cat([1.0, 2.0]), cat([1.0, 0.0])) == math.inf
    with bm.errstate(overflow="raise"), pytest.raises(OverflowError):
        kl(d.uniform_distribution(0.0, 3.0), d.uniform_distribution(1.0, 2.0))
    with pytest.raises(ValueError):
        kl(d.binomial_distribution(20.0, 0.3), d.binomial_distribution(21.0, 0.3))
    with pytest.raises(ValueError):
        kl(d.dirichlet_distribution([1.0, 2.0]), d.dirichlet_distribution([1.0, 2.0, 3.0]))
    with pytest.raises(ValueError):
        kl(cat([1.0, 2.0]), cat([1.0, 2.0, 3.0]))
    for bad in ([1.0, -2.0], [], [0.0, 0.0], np.zeros((2, 3)), 1.0):
        with pytest.raises(ValueError):
            cat(bad)


def test_categorical():
    weights = lambda p, q: kl(cat(p), cat(q))
    logits = lambda p, q, t=1.0: kl(cat(bm.softmax(p, t)), cat(bm.softmax(q, t)))
    assert weights([1, 1, 1], [2, 2, 2]) == 0 and weights(np.array([0.0, 3.0]), (1.0, 3.0)) == pytest.approx(math.log(4 / 3))
    # Logits go through softmax: (1/4, 3/4) from (1/2, 1/2), also at a temperature; one of +inf is a point mass.
    assert logits([0.0, math.log(3)], [0.0, 0.0]) == pytest.approx(0.75 * math.log(1.5) - 0.25 * math.log(2), rel=1e-14)
    assert logits([0.0, 2 * math.log(3)], [5.0, 5.0], 2.0) == pytest.approx(0.75 * math.log(1.5) - 0.25 * math.log(2), rel=1e-14)
    assert logits([1.0, 2.0], [11.0, 12.0]) == pytest.approx(0, abs=1e-30)
    assert kl(cat(bm.softmax([0.0, math.inf])), cat([1.0, 3.0])) == pytest.approx(-math.log(0.75), rel=1e-15)
    p, q = np.array([0.2, 0.5, 0.3]), np.array([0.6, 0.1, 0.3])
    assert weights(p, 7 * q) == pytest.approx(stats.entropy(p, q), rel=1e-14)
    assert logits(np.log(p) + 3, np.log(q)) == pytest.approx(stats.entropy(p, q), rel=1e-14)
    # The distribution itself; it keeps its own copy of the array.
    w = np.array([0.5, 0.25, 0.125, 0.0, 2.5])
    c = cat(w)
    w[:] = 1
    assert c.weights == [0.5, 0.25, 0.125, 0.0, 2.5] and repr(c).startswith("categorical_distribution([0.5")
    assert c.pdf(0) == pytest.approx(4 / 27, rel=1e-15) and c.pdf([3, 4]).tolist() == [0, pytest.approx(20 / 27)]
    assert c.cdf(1) == pytest.approx(6 / 27, rel=1e-15) and c.cdf_complement(2) == pytest.approx(20 / 27, rel=1e-15)
    assert c.quantile([0.0, 0.2, 0.26, 1.0]).tolist() == [0, 1, 4, 4] and c.quantile_complement(0.75) == 2
    assert c.mean() == pytest.approx(28 / 9, rel=1e-15) and c.variance() == pytest.approx(2.3950617283950617284, rel=1e-15)
    assert c.mode() == 4 and c.entropy() == pytest.approx(0.82005474464583748297, rel=1e-15)
    assert cat(p).entropy() == pytest.approx(stats.entropy(p), rel=1e-14)
    with pytest.raises(ValueError):
        c.pdf(5)


def test_continuous_bernoulli():
    c = d.continuous_bernoulli_distribution(0.3)
    assert c.λ == 0.3 and c.logit == pytest.approx(-0.84729786038720366658, rel=1e-15)
    assert c.pdf(0.25) == pytest.approx(1.1997201746921557665, rel=1e-14)
    assert c.cdf(0.25) == pytest.approx(0.33406325475211288046, rel=1e-14)
    assert c.mean() == pytest.approx(0.43022250114382866372, rel=1e-14)
    assert c.variance() == pytest.approx(0.080425152206194661115, rel=1e-13)
    assert c.entropy() == pytest.approx(-0.029386202232129087076, rel=1e-12)
    assert d.continuous_bernoulli_distribution().pdf(np.array([0.1, 0.9])).tolist() == [1, 1]
    with pytest.raises(ValueError):
        d.continuous_bernoulli_distribution(1.5)


def test_dirichlet():
    a = [0.5, 2.0, 3.25, 40.0]
    x = [0.0625, 0.125, 0.0625, 0.75]
    c, ref = d.dirichlet_distribution(np.array(a)), stats.dirichlet(a)
    assert c.concentration == a and c == eval(repr(c), vars(d))
    assert c.logpdf(x) == pytest.approx(1.8791888073284280125, rel=1e-13)
    assert c.pdf(np.array(x)) == pytest.approx(ref.pdf(x), rel=1e-12)
    assert c.entropy() == pytest.approx(-7.9394869305034838169, rel=1e-13)
    assert np.allclose(c.mean(), ref.mean(), rtol=1e-14) and np.allclose(c.variance(), ref.var(), rtol=1e-14)
    for bad in ([1.0], [1.0, -2.0]):
        with pytest.raises(ValueError):
            d.dirichlet_distribution(bad)
    with pytest.raises(ValueError):
        c.pdf([0.5, 0.5])
    with pytest.raises(ValueError):
        c.pdf([0.5, 0.5, 0.5, 0.5])

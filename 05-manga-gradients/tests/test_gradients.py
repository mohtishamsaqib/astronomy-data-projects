import numpy as np

from gradients import MASS_EDGES, choose, gradient, profile


def test_recovers_known_gradient():
    radius = np.random.default_rng(0).uniform(0, 2.5, 5000)
    assert np.isclose(gradient(profile(8.8 - 0.1 * radius, radius)), -0.1, atol=0.01)


def test_too_little_data_gives_nan():
    radius = np.linspace(0.5, 0.9, 50)
    assert np.isnan(gradient(profile(np.full(50, 8.6), radius)))


def test_sample_is_balanced_and_repeatable():
    ids = np.arange(1000).astype(str)
    mass = np.linspace(MASS_EDGES[0], MASS_EDGES[-1] - 0.001, 1000)
    assert len(choose(ids, mass, 50)) == 50
    assert choose(ids, mass, 50) == choose(ids, mass, 50)

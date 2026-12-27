import numpy as np

from jwst import best_per_source, binned, select


def test_select_applies_cuts():
    t = {k: np.array(v, dtype=float) for k, v in dict(
        mass=[10, 10, 10], ha=[100, 100, 2], ha_e=[1, 1, 1],
        n2=[10, 90, 1], n2_e=[1, 1, 1]).items()}
    ok, mass, oh = select(t, 5, 3, -0.2)
    assert ok.tolist() == [True, False, False]
    assert np.isclose(oh[0], 8.33)


def test_one_spectrum_per_source():
    assert best_per_source(["a", "b", "a"], np.array([3.0, 4.0, 9.0])).tolist() == [1, 2]


def test_binned_median():
    mass = np.full(50, 8.7)
    med, err = binned(mass, np.full(50, 8.4), np.random.default_rng(0))
    assert med[0] == 8.4 and err[0] == 0

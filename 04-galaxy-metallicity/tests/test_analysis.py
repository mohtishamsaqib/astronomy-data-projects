import numpy as np

from analysis import is_star_forming, mzr, oxygen, split_by_sfr


def test_bpt_cut():
    n2 = np.array([-0.8, -0.1, 0.3])
    o3 = np.array([-0.2, 0.8, 0.0])
    assert is_star_forming(n2, o3).tolist() == [True, False, False]


def test_oxygen_calibrations():
    result = oxygen(np.array([-0.5]), np.array([0.0]))
    assert np.isclose(result["O3N2"][0], 8.57)
    assert np.isclose(result["N2"][0], 8.615)


def test_curve_levels_off_at_top():
    assert np.isclose(mzr(30.0, 8.9, 9.5, 0.5), 8.9)


def test_split_finds_known_difference():
    rng = np.random.default_rng(1)
    mass = rng.uniform(8.5, 11, 4000)
    sfr = rng.normal(0, 1, 4000)
    oh = 8.6 - 0.1 * (sfr > 0)
    rows = split_by_sfr(mass, sfr, oh, rng)
    assert np.allclose(rows[:, 1] - rows[:, 3], -0.1)

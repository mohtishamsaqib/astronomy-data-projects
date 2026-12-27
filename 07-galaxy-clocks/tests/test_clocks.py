import numpy as np

from clocks import FB, gas_model


def test_mass_is_conserved():
    run = gas_model(end=3)
    assert np.isclose(run[1:5, -1].sum(), FB * 1e12)


def test_outflows_reduce_stars():
    assert gas_model(eta=3, end=5)[3][-1] < gas_model(eta=0, end=5)[3][-1]

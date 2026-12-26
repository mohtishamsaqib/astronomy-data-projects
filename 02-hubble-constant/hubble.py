"""Reproduce the SH0ES Hubble constant from Pantheon+ supernovae.  Run: python hubble.py"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from astropy.table import Table

URL = ("https://raw.githubusercontent.com/PantheonPlusSH0ES/DataRelease/main/"
       "Pantheon%2B_Data/4_DISTANCES_AND_COVAR/Pantheon%2BSH0ES.dat")


def distance_velocity(z, mu):
    """Distance in Mpc and recession velocity in km/s (low-redshift approximation)."""
    return 10 ** ((mu - 25) / 5), 299792 * z * (1 + 0.775 * z)


def fit_h0(distance, velocity):
    """Least-squares slope of a line through the origin."""
    return np.sum(velocity * distance) / np.sum(distance ** 2)


def main():
    out = Path(__file__).parent / "figures"
    out.mkdir(exist_ok=True)
    sn = Table.read(URL, format="ascii")
    z, mu = np.array(sn["zHD"]), np.array(sn["MU_SH0ES"])
    near = (z > 0.023) & (z < 0.1)
    d, v = distance_velocity(z[near], mu[near])
    h0 = fit_h0(d, v)

    plt.scatter(d, v, s=8, alpha=0.4)
    plt.plot([0, d.max()], [0, h0 * d.max()], color="red")
    plt.xlabel("distance (Mpc)")
    plt.ylabel("recession velocity (km/s)")
    plt.title(f"H0 = {h0:.1f} km/s/Mpc, {near.sum()} measurements")
    plt.savefig(out / "hubble_diagram.png", dpi=200, bbox_inches="tight")

    print(f"H0 (least squares): {h0:.1f}")
    print(f"H0 (median v/d):    {np.median(v / d):.1f}")


if __name__ == "__main__":
    main()

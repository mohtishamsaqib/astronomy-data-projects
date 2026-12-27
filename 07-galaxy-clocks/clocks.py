"""Toy models: cooling versus free fall, and a galaxy's gas supply.  Run: python clocks.py"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

G, KB, MP = 6.674e-8, 1.381e-16, 1.673e-24
MSUN, GYR = 1.989e33, 3.156e16
H0, OM, OL, FB, LAM = 70 / 3.086e19, 0.3, 0.7, 0.16, 1e-23
TODAY = 13.47


def clocks(age, mass=1e12):
    """Free-fall and cooling times in Gyr at a given cosmic age in Gyr."""
    h2 = H0**2 * OL / np.tanh(1.5 * H0 * np.sqrt(OL) * age * GYR) ** 2
    rho = 200 * 3 * h2 / (8 * np.pi * G)
    radius = (3 * mass * MSUN / (4 * np.pi * rho)) ** (1 / 3)
    temp = 0.6 * MP * G * mass * MSUN / radius / (2 * KB)
    t_ff = np.sqrt(3 * np.pi / (32 * G * rho))
    n_h, n_all = 0.76 * FB * rho / MP, FB * rho / (0.6 * MP)
    t_cool = 1.5 * n_all * KB * temp / (1.17 * n_h**2 * LAM)
    return t_ff / GYR, t_cool / GYR


def gas_model(eta=1.0, inflow=0.0, t_sf=2.0, mass=1e12, end=TODAY, dt=0.01):
    """Track hot gas, cold gas, stars and ejected gas. inflow is in Msun per year."""
    hot, cold, stars, lost = FB * mass, 0.0, 0.0, 0.0
    rows = []
    for age in np.arange(0.5, end, dt):
        cooling = hot * min(dt / clocks(age, mass)[1], 1)
        forming = cold / t_sf * dt
        hot += inflow * 1e9 * dt - cooling
        cold += cooling - forming * (1 + eta)
        stars += forming
        lost += forming * eta
        rows.append((age, hot, cold, stars, lost, forming / dt / 1e9))
    return np.array(rows).T


def main():
    figures = Path(__file__).parent / "figures"
    figures.mkdir(exist_ok=True)
    ages = np.linspace(0.5, 30, 300)
    fig, axes = plt.subplots(1, 3, figsize=(13, 4), sharey=True)
    for ax, mass in zip(axes, [1e10, 1e12, 1e14]):
        t_ff, t_cool = clocks(ages, mass)
        for t, label in [(ages, "age"), (t_ff, "free fall"), (t_cool, "cooling")]:
            ax.plot(ages, t, label=label)
        ax.set(title=f"halo mass {mass:.0e}", xlabel="age (Gyr)", yscale="log")
    axes[0].set_ylabel("time (Gyr)")
    axes[0].legend()
    fig.savefig(figures / "1_clocks.png", dpi=200, bbox_inches="tight")

    fig, ax = plt.subplots()
    for inflow in (0, 2, 5, 10):
        run = gas_model(inflow=inflow)
        ax.plot(run[0], run[5], label=f"{inflow} Msun/yr inflow")
    ax.set(xlabel="age (Gyr)", ylabel="star formation rate (Msun/yr)", yscale="log")
    ax.legend()
    fig.savefig(figures / "2_inflow.png", dpi=200, bbox_inches="tight")

    etas, inflows = np.linspace(0, 4, 17), np.linspace(0, 10, 21)
    stars = np.array([[gas_model(eta=e, inflow=i)[3][-1] for i in inflows] for e in etas])
    fig, ax = plt.subplots()
    image = ax.pcolormesh(inflows, etas, np.log10(stars), cmap="magma", shading="auto")
    ax.set(xlabel="inflow (Msun/yr)", ylabel="outflow strength eta",
           title="Stars formed by today")
    fig.colorbar(image, label="log stellar mass")
    fig.savefig(figures / "3_parameter_map.png", dpi=200, bbox_inches="tight")


if __name__ == "__main__":
    main()

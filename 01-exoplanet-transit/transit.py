"""Recover the orbit and size of WASP-18 b from TESS data.  Run: python transit.py"""
from pathlib import Path

import lightkurve as lk
import matplotlib.pyplot as plt
import numpy as np

STAR_RADIUS_SUN = 1.23       # literature value for WASP-18
SUN_IN_JUPITERS = 9.73


def planet_radius(depth, star_radius=STAR_RADIUS_SUN):
    """Planet radius in Jupiter radii from the fractional transit depth."""
    return np.sqrt(depth) * star_radius * SUN_IN_JUPITERS


def main():
    out = Path(__file__).parent / "figures"
    out.mkdir(exist_ok=True)
    search = lk.search_lightcurve("WASP-18", mission="TESS", author="SPOC", exptime=120)
    flat = search[0].download().remove_nans().flatten(window_length=1001)
    pg = flat.to_periodogram(method="bls", period=np.linspace(0.5, 5, 10000))
    period, t0 = pg.period_at_max_power, pg.transit_time_at_max_power
    depth = float(getattr(pg.depth_at_max_power, "value", pg.depth_at_max_power))

    folded = flat.fold(period=period, epoch_time=t0)
    ax = folded.scatter(s=1)
    folded.bin(time_bin_size=0.005).plot(ax=ax, color="red")
    ax.figure.savefig(out / "folded_transit.png", dpi=200, bbox_inches="tight")
    plt.close("all")

    print(f"Period: {period.value:.4f} days")
    print(f"Depth: {depth:.5f}")
    print(f"Planet radius: {planet_radius(depth):.2f} Jupiter radii")


if __name__ == "__main__":
    main()

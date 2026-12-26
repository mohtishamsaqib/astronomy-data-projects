"""Colour-magnitude diagram of the Pleiades from Gaia DR3.  Run: python pleiades.py"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

QUERY = """
SELECT parallax, phot_g_mean_mag, bp_rp
FROM gaiadr3.gaia_source
WHERE 1 = CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', 56.75, 24.12, 5))
  AND parallax BETWEEN 6.8 AND 8.0
  AND pmra BETWEEN 17 AND 23
  AND pmdec BETWEEN -48 AND -42
  AND parallax_over_error > 10
"""


def absolute_magnitude(apparent, parallax_mas):
    return apparent + 5 * np.log10(parallax_mas) - 10


def main():
    from astroquery.gaia import Gaia
    out = Path(__file__).parent / "figures"
    out.mkdir(exist_ok=True)
    stars = Gaia.launch_job_async(QUERY).get_results()
    mag = absolute_magnitude(np.array(stars["phot_g_mean_mag"]), np.array(stars["parallax"]))
    plt.scatter(stars["bp_rp"], mag, s=5)
    plt.gca().invert_yaxis()
    plt.xlabel("BP - RP colour")
    plt.ylabel("Absolute G magnitude")
    plt.title(f"Pleiades candidates (n={len(stars)})")
    plt.savefig(out / "pleiades_cmd.png", dpi=200, bbox_inches="tight")
    print(f"{len(stars)} stars plotted")


if __name__ == "__main__":
    main()

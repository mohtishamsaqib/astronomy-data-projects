"""Gas-phase metallicity, stellar mass and star formation in SDSS DR17 galaxies.

Run:  python analysis.py
"""
import time
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from astropy.table import Table
from scipy.optimize import curve_fit

ROOT = Path(__file__).parent
DATA = ROOT / "data" / "galaxies.csv"
FIGURES = ROOT / "figures"
RESULTS = ROOT / "results" / "summary.txt"
EDGES = np.arange(8.5, 11.01, 0.25)   # mass bins, log solar masses

# About 1 in 40 galaxies, picked using far decimals of RA (pseudo-random, repeatable)
QUERY = """
SELECT e.lgm_tot_p50 AS mass, e.sfr_tot_p50 AS sfr,
  l.h_alpha_flux AS ha, l.h_beta_flux AS hb,
  l.oiii_5007_flux AS o3, l.nii_6584_flux AS n2
FROM SpecObj AS s
JOIN galSpecLine AS l ON s.specObjID = l.specObjID
JOIN galSpecExtra AS e ON s.specObjID = e.specObjID
WHERE s.class = 'GALAXY' AND s.z BETWEEN 0.02 AND 0.1
  AND CAST(s.ra*100000 AS bigint) % 40 = 0
  AND e.lgm_tot_p50 > 0 AND e.sfr_tot_p50 > -10
  AND l.h_alpha_flux > 5*l.h_alpha_flux_err AND l.h_alpha_flux_err > 0
  AND l.h_beta_flux > 5*l.h_beta_flux_err AND l.h_beta_flux_err > 0
  AND l.oiii_5007_flux > 3*l.oiii_5007_flux_err AND l.oiii_5007_flux_err > 0
  AND l.nii_6584_flux > 3*l.nii_6584_flux_err AND l.nii_6584_flux_err > 0
"""


def load_data(attempts=5):
    """Read the saved table, or download it from SDSS and save it."""
    if DATA.exists():
        return Table.read(DATA, format="ascii.csv")
    from astroquery.sdss import SDSS
    for attempt in range(1, attempts + 1):
        try:
            table = SDSS.query_sql(QUERY, data_release=17, timeout=180)
            if table is not None and "sfr" in table.colnames:
                DATA.parent.mkdir(exist_ok=True)
                table.write(DATA, format="ascii.csv", overwrite=True)
                return table
            print(f"Attempt {attempt}: no usable data")
        except Exception as error:
            print(f"Attempt {attempt} failed: {str(error)[:80]}")
        time.sleep(10)
    raise RuntimeError("Download failed. Try again later.")


def line_ratios(t):
    n2 = np.log10(np.array(t["n2"]) / np.array(t["ha"]))
    o3 = np.log10(np.array(t["o3"]) / np.array(t["hb"]))
    return n2, o3


def is_star_forming(n2, o3):
    """Kauffmann et al. (2003) cut on the BPT diagram."""
    result = np.zeros(n2.shape, dtype=bool)
    left = n2 < 0.05                      # the curve is only valid here
    result[left] = o3[left] < 0.61 / (n2[left] - 0.05) + 1.3
    return result


def oxygen(n2, o3):
    """Pettini & Pagel (2004) calibrations."""
    return {"O3N2": 8.73 - 0.32 * (o3 - n2), "N2": 8.90 + 0.57 * n2}


def mzr(mass, top, turn, steep):
    return top - np.log10(1 + 10 ** (-steep * (mass - turn)))


def split_by_sfr(mass, sfr, oh, rng, minimum=40):
    """In each mass bin, compare median O/H above and below the median SFR."""
    rows = []
    for lo, hi in zip(EDGES[:-1], EDGES[1:]):
        group = (mass >= lo) & (mass < hi)
        if group.sum() < minimum:
            continue
        typical = np.median(sfr[group])
        row = [(lo + hi) / 2]
        for half in (group & (sfr > typical), group & (sfr <= typical)):
            boot = rng.choice(oh[half], size=(1000, half.sum()))
            row += [np.median(oh[half]), 2 * np.std(np.median(boot, axis=1))]
        rows.append(row)
    return np.array(rows)   # mass, fast, fast_err, slow, slow_err


def save(fig, name):
    FIGURES.mkdir(exist_ok=True)
    fig.savefig(FIGURES / name, dpi=200, bbox_inches="tight")
    plt.close(fig)


def main():
    table = load_data()
    n2, o3 = line_ratios(table)
    sf = is_star_forming(n2, o3)
    mass = np.array(table["mass"])[sf]
    sfr = np.array(table["sfr"])[sf]
    calibrations = {k: v[sf] for k, v in oxygen(n2, o3).items()}
    lines = [f"Galaxies downloaded: {len(table)}",
             f"Star-forming galaxies: {sf.sum()}"]

    # Figure 1: BPT diagram
    fig, ax = plt.subplots()
    ax.scatter(n2[~sf], o3[~sf], s=3, alpha=0.3, color="grey", label="removed")
    ax.scatter(n2[sf], o3[sf], s=3, alpha=0.3, label="star-forming")
    grid = np.linspace(-2, -0.2, 200)
    ax.plot(grid, 0.61 / (grid - 0.05) + 1.3, color="black")
    ax.set(xlabel="log [N II]/H-alpha", ylabel="log [O III]/H-beta")
    ax.legend()
    save(fig, "1_bpt.png")

    # Figure 2: mass-metallicity fit and residuals
    oh = calibrations["O3N2"]
    use = (mass > 8.5) & (mass < 11)
    best, cov = curve_fit(mzr, mass[use], oh[use], p0=[8.8, 9.5, 0.6])
    for name, value, error in zip(["top", "turnover", "steepness"], best,
                                  np.sqrt(np.diag(cov))):
        lines.append(f"{name}: {value:.3f} +/- {error:.3f}")
    resid = oh[use] - mzr(mass[use], *best)
    lines.append(f"Residual scatter: {np.std(resid):.3f} dex")

    fig, (a, b) = plt.subplots(2, 1, sharex=True, figsize=(7, 7))
    a.scatter(mass[use], oh[use], s=3, alpha=0.2)
    grid = np.linspace(8.5, 11, 200)
    a.plot(grid, mzr(grid, *best), color="red")
    a.set_ylabel("12 + log(O/H)")
    b.scatter(mass[use], resid, s=3, alpha=0.2)
    b.axhline(0, color="red")
    b.set(xlabel="log stellar mass", ylabel="data minus curve")
    save(fig, "2_mass_metallicity.png")

    # Figure 3: star formation split, under both calibrations
    rng = np.random.default_rng(42)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4), sharey=True)
    for ax, (name, values) in zip(axes, calibrations.items()):
        rows = split_by_sfr(mass, sfr, values, rng)
        m, fast, fast_err, slow, slow_err = rows.T
        ax.errorbar(m, fast, fast_err, fmt="o-", color="blue", capsize=3,
                    label="faster star formation")
        ax.errorbar(m, slow, slow_err, fmt="o-", color="red", capsize=3,
                    label="slower star formation")
        ax.set(title=name, xlabel="log stellar mass")
        ax.legend()
        lines.append(f"\n{name}: faster minus slower median O/H")
        lines += [f"  mass {x:.2f}: {d:+.3f}" for x, d in zip(m, fast - slow)]
    axes[0].set_ylabel("median 12 + log(O/H)")
    save(fig, "3_star_formation.png")

    RESULTS.parent.mkdir(exist_ok=True)
    RESULTS.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()

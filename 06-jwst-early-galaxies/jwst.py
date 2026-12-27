"""Oxygen in galaxies then (JWST, z 1.5-2.6) and now (SDSS).  Run: python jwst.py"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from astropy.table import Table
from astropy.utils.data import download_file
from matplotlib.colors import LinearSegmentedColormap
from scipy.optimize import curve_fit
from scipy.stats import gaussian_kde

HERE = Path(__file__).parent
DJA = ("https://zenodo.org/records/15472354/files/"
       "dja_msaexp_emission_lines_v4.4.csv.gz")
# nearby galaxies: same [N II] and H-alpha quality cuts as the JWST sample
SDSS_QUERY = """
SELECT e.lgm_tot_p50 AS mass, l.h_alpha_flux AS ha, l.h_alpha_flux_err AS ha_e,
  l.nii_6584_flux AS n2, l.nii_6584_flux_err AS n2_e
FROM SpecObj AS s
JOIN galSpecLine AS l ON s.specObjID = l.specObjID
JOIN galSpecExtra AS e ON s.specObjID = e.specObjID
WHERE s.class = 'GALAXY' AND s.z BETWEEN 0.02 AND 0.1
  AND CAST(s.ra*100000 AS bigint) % 40 = 0 AND e.lgm_tot_p50 > 0
  AND l.h_alpha_flux > 3*l.h_alpha_flux_err AND l.h_alpha_flux_err > 0
  AND l.nii_6584_flux > 2*l.nii_6584_flux_err AND l.nii_6584_flux_err > 0
"""
EDGES = np.arange(8.5, 11.01, 0.5)
BASE = dict(ha_snr=5, n2_snr=3, agn_cut=-0.2)
VARIATIONS = {
    "baseline": {},
    "stricter lines (S/N 10, 5)": dict(ha_snr=10, n2_snr=5),
    "looser lines (S/N 3, 2)": dict(ha_snr=3, n2_snr=2),
    "stricter black hole cut": dict(agn_cut=-0.3),
    "looser black hole cut": dict(agn_cut=-0.1),
}


def select(t, ha_snr, n2_snr, agn_cut):
    """Return a mask, stellar mass (log) and N2 oxygen abundance."""
    ok = ((t["mass"] > 8) & (t["ha_e"] > 0) & (t["n2_e"] > 0)
          & (t["ha"] > ha_snr * t["ha_e"]) & (t["n2"] > n2_snr * t["n2_e"]))
    with np.errstate(divide="ignore", invalid="ignore"):
        x = np.log10(t["n2"] / t["ha"])
    ok &= x < agn_cut
    return ok, t["mass"][ok], 8.90 + 0.57 * x[ok]


def best_per_source(ids, snr):
    """Indices keeping only the highest signal-to-noise spectrum of each source."""
    order = np.argsort(-np.nan_to_num(snr))
    _, first = np.unique(np.asarray(ids)[order], return_index=True)
    return np.sort(order[first])


def binned(mass, oh, rng, minimum=20):
    """Median oxygen and bootstrap standard error in each mass bin."""
    med, err = np.full(len(EDGES) - 1, np.nan), np.full(len(EDGES) - 1, np.nan)
    for i, (lo, hi) in enumerate(zip(EDGES[:-1], EDGES[1:])):
        v = oh[(mass >= lo) & (mass < hi)]
        if len(v) >= minimum:
            med[i] = np.median(v)
            err[i] = np.std(np.median(rng.choice(v, (1000, len(v))), axis=1))
    return med, err


def curve(m, top, turn, steep):
    return top - np.log10(1 + 10 ** (-steep * (m - turn)))


def load_jwst():
    t = Table.read(download_file(DJA, cache=True), format="ascii.csv")

    def col(name):
        return np.ma.filled(np.ma.asarray(t[name], dtype=float), np.nan)

    z = col("z_best")
    sharp = np.array(["PRISM" not in str(g).upper() for g in t["grating"]])
    keep = np.flatnonzero(sharp & (col("grade") == 3) & (z > 1.5) & (z < 2.6))
    data = {"mass": np.log10(np.where(col("phot_mass") > 0, col("phot_mass"), np.nan)),
            "ha": col("line_ha"), "ha_e": col("line_ha_err"),
            "n2": col("line_nii_6584"), "n2_e": col("line_nii_6584_err"), "z": z}
    data = {k: v[keep] for k, v in data.items()}
    if "root" in t.colnames and "srcid" in t.colnames:
        ids = [f"{t['root'][i]}_{t['srcid'][i]}" for i in keep]
        with np.errstate(divide="ignore", invalid="ignore"):
            one = best_per_source(ids, data["ha"] / data["ha_e"])
        data = {k: v[one] for k, v in data.items()}
    return data


def load_sdss():
    from astroquery.sdss import SDSS
    t = SDSS.query_sql(SDSS_QUERY, data_release=17, timeout=180)
    return {k: np.array(t[k], dtype=float) for k in ("mass", "ha", "ha_e", "n2", "n2_e")}


def poster(mass, oh, z, sdss_med, path):
    bg = "#05060f"
    use = (mass > 8.3) & (mass < 11.3)
    X, Y, Z = mass[use], oh[use], z[use]
    with plt.style.context("dark_background"):
        fig, ax = plt.subplots(figsize=(10, 8), facecolor=bg)
        ax.set_facecolor(bg)
        xi, yi = np.mgrid[8.3:11.3:250j, 7.95:8.82:250j]
        d = gaussian_kde([X, Y])([xi.ravel(), yi.ravel()]).reshape(xi.shape)
        cmap = LinearSegmentedColormap.from_list(
            "nebula", [bg, "#1b1464", "#6a1b9a", "#c2185b", "#ff8a65"])
        ax.contourf(xi, yi, d, levels=40, cmap=cmap)
        for size, alpha in [(90, 0.04), (30, 0.10), (7, 0.9)]:
            stars = ax.scatter(X, Y, c=Z, cmap="cool", s=size, alpha=alpha, linewidths=0)
        mids = (EDGES[:-1] + EDGES[1:]) / 2
        ax.plot(mids, binned(mass, oh, np.random.default_rng(1))[0], "o-",
                color="white", lw=3, label="JWST median")
        ax.plot(mids, sdss_med, "D--", color="#ffd54f", lw=2, label="nearby SDSS median")
        ax.set(xlim=(8.3, 11.3), ylim=(7.95, 8.82), xlabel="log stellar mass",
               ylabel="12 + log(O/H), N2", title="Young galaxies, less oxygen")
        ax.legend(loc="lower right", frameon=False)
        fig.colorbar(stars, ax=ax, label="redshift")
        fig.savefig(path, dpi=200, facecolor=bg, bbox_inches="tight")
        plt.close(fig)


def main():
    figures = HERE / "figures"
    figures.mkdir(exist_ok=True)
    rng = np.random.default_rng(42)
    jwst, sdss = load_jwst(), load_sdss()
    mids = (EDGES[:-1] + EDGES[1:]) / 2
    lines, gaps = [], {}

    for name, change in VARIATIONS.items():
        cuts = {**BASE, **change}
        ok, m, oh = select(jwst, **cuts)
        _, m0, oh0 = select(sdss, **cuts)
        now, now_e = binned(m0, oh0, rng)
        then, then_e = binned(m, oh, rng)
        gaps[name] = (then - now, np.hypot(then_e, now_e))
        lines.append(f"\n{name}: {len(m)} JWST, {len(m0)} SDSS")
        lines += [f"  mass {x:.2f}: gap {g:+.3f} +/- {2*e:.3f}"
                  for x, g, e in zip(mids, *gaps[name]) if np.isfinite(g)]
        if name == "baseline":
            z = jwst["z"][ok]
            base = (m, oh, z, m0, oh0, now)

    m, oh, z, m0, oh0, now = base
    poster(m, oh, z, now, figures / "1_poster.png")

    fig, ax = plt.subplots(figsize=(8, 5))
    for i, (name, (gap, err)) in enumerate(gaps.items()):
        ax.errorbar(mids + (i - 2) * 0.03, gap, 2 * err, fmt="o", capsize=3, label=name)
    ax.axhline(0, color="grey", ls="--")
    ax.set(xlabel="log stellar mass", ylabel="JWST minus SDSS (dex)",
           title="Does the gap survive different choices?")
    ax.legend(fontsize=8)
    fig.savefig(figures / "2_robustness.png", dpi=200, bbox_inches="tight")

    fig, ax = plt.subplots(figsize=(8, 5))
    grid = np.linspace(8.6, 11, 200)
    for label, mm, yy, colour in [("nearby", m0, oh0, "orange"),
                                  ("z 1.5-2.0", m[z < 2], oh[z < 2], "teal"),
                                  ("z 2.0-2.6", m[z >= 2], oh[z >= 2], "purple")]:
        use = (mm > 8.6) & (mm < 11)
        best, _ = curve_fit(curve, mm[use], yy[use], p0=[8.7, 9.3, 0.6], maxfev=20000)
        med, err = binned(mm, yy, rng)
        ax.errorbar(mids, med, 2 * err, fmt="o", color=colour, capsize=3)
        ax.plot(grid, curve(grid, *best), color=colour, label=label)
        lines.append(f"\nfit {label}: top {best[0]:.2f}, turnover {best[1]:.2f}, steepness {best[2]:.2f}")
    ax.set(xlabel="log stellar mass", ylabel="12 + log(O/H), N2")
    ax.legend()
    fig.savefig(figures / "3_fits_by_epoch.png", dpi=200, bbox_inches="tight")

    out = "\n".join(lines).strip()
    (HERE / "results").mkdir(exist_ok=True)
    (HERE / "results" / "summary.txt").write_text(out + "\n")
    print(out)


if __name__ == "__main__":
    main()

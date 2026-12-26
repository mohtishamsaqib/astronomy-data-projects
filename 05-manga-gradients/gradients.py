"""Do oxygen abundance gradients change with galaxy mass? (SDSS-IV MaNGA DR17)

    python gradients.py --n 10     # quick trial
    python gradients.py --n 100    # main run (about 1 GB of downloads)

Progress is saved after every galaxy, so you can stop and run it again.
"""
import argparse
import csv
import time
import urllib.request
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).parent
SAMPLE, TABLE = ROOT / "data" / "sample.csv", ROOT / "results" / "gradients.csv"
PROFILES, FIGURES = ROOT / "data" / "profiles", ROOT / "figures"
MASS_EDGES = [9.0, 9.5, 10.0, 10.5, 11.0, 11.5]
RADII = np.arange(0.5, 2.01, 0.25)          # bin edges in half-light radii
CALIBRATIONS = ("O3N2", "N2")
FIELDS = ["plateifu", "mass", "status", "spaxels", "grad_O3N2", "grad_N2"]

QUERY = """
SELECT plateifu, nsa_elpetro_mass AS mass
FROM mangadrpall
WHERE mngtarg1 != 0 AND drp3qual < 10000
  AND nsa_elpetro_mass > 0 AND nsa_elpetro_ba > 0.5
  AND ifudesignsize >= 61
"""


def choose(plateifus, masses, n, seed=42):
    """Random sample with about the same number of galaxies in each mass bin."""
    rng = np.random.default_rng(seed)
    per_bin = int(np.ceil(n / (len(MASS_EDGES) - 1)))
    chosen = []
    for lo, hi in zip(MASS_EDGES[:-1], MASS_EDGES[1:]):
        index = np.flatnonzero((masses >= lo) & (masses < hi))
        for i in rng.permutation(index)[:per_bin]:
            chosen.append((str(plateifus[i]), float(masses[i])))
    return chosen


def get_sample(n):
    if not SAMPLE.exists():
        from astroquery.sdss import SDSS
        t = SDSS.query_sql(QUERY, data_release=17, timeout=180)
        if t is None or "plateifu" not in t.colnames:
            raise RuntimeError("Sample query failed. Try again later.")
        SAMPLE.parent.mkdir(exist_ok=True)
        t.write(SAMPLE, format="ascii.csv")
    with open(SAMPLE) as f:
        rows = list(csv.DictReader(f))
    ids = np.array([r["plateifu"] for r in rows])
    # NSA masses assume h = 1, so convert to h = 0.7
    mass = np.log10([float(r["mass"]) for r in rows]) - 2 * np.log10(0.7)
    return choose(ids, mass, n)


def download(plateifu):
    plate, ifu = plateifu.split("-")
    name = f"manga-{plateifu}-MAPS-HYB10-MILESHC-MASTARSSP.fits.gz"
    path = ROOT / "data" / name
    if not path.exists():
        url = ("https://mast.stsci.edu/api/v0.1/Download/file?uri="
               f"mast:SDSS/manga/{plate}/{ifu}/{name}")
        part = path.with_suffix(".part")
        urllib.request.urlretrieve(url, part)
        part.replace(path)          # never leave a half file under the real name
    return path


def read_maps(path):
    """Return oxygen abundance maps (both calibrations) and radius in R_e."""
    from astropy.io import fits
    with fits.open(path) as hdu:
        header = hdu["EMLINE_GFLUX"].header
        chan = {str(header[k]).strip(): int(k[1:]) - 1
                for k in header if k.startswith("C") and k[1:].isdigit()}

        def line(label, min_snr):
            i = chan[label]
            flux = hdu["EMLINE_GFLUX"].data[i]
            snr = flux * np.sqrt(hdu["EMLINE_GFLUX_IVAR"].data[i])
            ok = (hdu["EMLINE_GFLUX_MASK"].data[i] == 0) & (flux > 0) & (snr > min_snr)
            return np.where(ok, flux, np.nan)

        ha, hb = line("Ha-6564", 5), line("Hb-4862", 5)
        o3, n2 = line("OIII-5008", 3), line("NII-6585", 3)
        width = np.array(hdu["EMLINE_GEW"].data[chan["Ha-6564"]])
        radius = np.array(hdu["SPX_ELLCOO"].data[1])
    return abundances(ha, hb, o3, n2, width), radius


def abundances(ha, hb, o3, n2, width):
    x, y = np.log10(n2 / ha), np.log10(o3 / hb)
    with np.errstate(divide="ignore", invalid="ignore"):
        curve = 0.61 / (x - 0.05) + 1.3
    # Kauffmann cut, plus H-alpha equivalent width to reduce diffuse gas
    sf = (x < 0.05) & (y < curve) & (width > 6)
    return {"O3N2": np.where(sf, 8.73 - 0.32 * (y - x), np.nan),
            "N2": np.where(sf, 8.90 + 0.57 * x, np.nan)}


def profile(oh, radius, minimum=5):
    """Median O/H in each radius bin (NaN where there are too few spaxels)."""
    values = []
    for lo, hi in zip(RADII[:-1], RADII[1:]):
        v = oh[(radius >= lo) & (radius < hi) & np.isfinite(oh)]
        values.append(np.median(v) if len(v) >= minimum else np.nan)
    return np.array(values)


def gradient(prof):
    """Slope in dex per R_e. Needs at least 4 filled radius bins."""
    mid = (RADII[:-1] + RADII[1:]) / 2
    ok = np.isfinite(prof)
    return np.polyfit(mid[ok], prof[ok], 1)[0] if ok.sum() >= 4 else np.nan


def measure(plateifu, mass, keep):
    path = download(plateifu)
    maps, radius = read_maps(path)
    profiles = {c: profile(maps[c], radius) for c in CALIBRATIONS}
    row = {"plateifu": plateifu, "mass": f"{mass:.3f}",
           "spaxels": int(np.isfinite(maps["O3N2"]).sum())}
    for c in CALIBRATIONS:
        row[f"grad_{c}"] = gradient(profiles[c])
    row["status"] = "ok" if np.isfinite(row["grad_O3N2"]) else "too few spaxels"
    PROFILES.mkdir(parents=True, exist_ok=True)
    np.savez(PROFILES / f"{plateifu}.npz", **profiles)
    if not keep:
        path.unlink()               # saves disk space
    return row


def read_results():
    if not TABLE.exists():
        return []
    with open(TABLE) as f:
        return list(csv.DictReader(f))


def make_figures(rows):
    FIGURES.mkdir(exist_ok=True)
    good = [r for r in rows if r["status"] == "ok"]
    if not good:
        print("No usable galaxies yet.")
        return
    mass = np.array([float(r["mass"]) for r in good])
    mids = (np.array(MASS_EDGES[:-1]) + MASS_EDGES[1:]) / 2
    rng = np.random.default_rng(1)

    fig, axes = plt.subplots(1, 2, figsize=(11, 4), sharey=True)
    for ax, c in zip(axes, CALIBRATIONS):
        grad = np.array([float(r[f"grad_{c}"]) for r in good])
        ax.scatter(mass, grad, s=12, alpha=0.4)
        for lo, hi, mid in zip(MASS_EDGES[:-1], MASS_EDGES[1:], mids):
            v = grad[(mass >= lo) & (mass < hi) & np.isfinite(grad)]
            if len(v) >= 5:
                boot = np.median(rng.choice(v, (2000, len(v))), axis=1)
                low, high = np.percentile(boot, [2.5, 97.5])
                ax.plot([mid, mid], [low, high], color="red")
                ax.plot(mid, np.median(v), "o", color="red")
                print(f"{c} mass {mid:.2f}: median {np.median(v):+.3f} "
                      f"[{low:+.3f}, {high:+.3f}] from {len(v)} galaxies")
        ax.axhline(0, color="grey", linestyle="--")
        ax.set(title=c, xlabel="log stellar mass")
    axes[0].set_ylabel("gradient (dex per R_e)")
    fig.savefig(FIGURES / "1_gradient_vs_mass.png", dpi=200, bbox_inches="tight")

    fig, ax = plt.subplots()
    for lo, hi in zip(MASS_EDGES[:-1], MASS_EDGES[1:]):
        stack = [np.load(PROFILES / f"{r['plateifu']}.npz")["O3N2"]
                 for r in good if lo <= float(r["mass"]) < hi]
        if len(stack) >= 5:
            ax.plot((RADII[:-1] + RADII[1:]) / 2, np.nanmedian(stack, axis=0),
                    "o-", label=f"{lo} to {hi} (n={len(stack)})")
    if ax.lines:
        ax.legend(title="log mass")
    ax.set(xlabel="radius / R_e", ylabel="median 12 + log(O/H), O3N2")
    fig.savefig(FIGURES / "2_profiles.png", dpi=200, bbox_inches="tight")

    # which galaxies survive the cuts? (selection effects)
    tried = np.array([float(r["mass"]) for r in rows])
    total = np.histogram(tried, MASS_EDGES)[0]
    used = np.histogram(mass, MASS_EDGES)[0]
    fig, ax = plt.subplots()
    ax.bar(mids, used / np.maximum(total, 1), width=0.4)
    ax.set(xlabel="log stellar mass", ylabel="fraction with a usable gradient")
    fig.savefig(FIGURES / "3_usable_fraction.png", dpi=200, bbox_inches="tight")
    plt.close("all")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--n", type=int, default=100)
    parser.add_argument("--keep", action="store_true", help="keep FITS files")
    args = parser.parse_args()

    sample = get_sample(args.n)
    done = {r["plateifu"] for r in read_results()}
    TABLE.parent.mkdir(exist_ok=True)
    for i, (plateifu, mass) in enumerate(sample, 1):
        if plateifu in done:
            continue
        try:
            row = measure(plateifu, mass, args.keep)
        except Exception as error:      # not saved, so it is retried next run
            print(f"{i}/{len(sample)} {plateifu} failed: {str(error)[:70]}")
            time.sleep(5)
            continue
        new = not TABLE.exists()
        with open(TABLE, "a", newline="") as f:
            writer = csv.DictWriter(f, FIELDS)
            if new:
                writer.writeheader()
            writer.writerow(row)
        print(f"{i}/{len(sample)} {plateifu}: {row['status']}")
    make_figures(read_results())


if __name__ == "__main__":
    main()

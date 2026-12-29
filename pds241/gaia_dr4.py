"""Gaia DR4 astrometry and variability of PDS 241.

Downloads the DR4 catalogue rows, the CCD-level G epoch photometry and the epoch radial
velocities, compares the astrometry with DR3, and plots the light curve against time and
folded on the TESS eclipse ephemeris (data/eclipse_ephemeris.json).

Usage:  python gaia_dr4.py [--out OUTDIR]
"""
import argparse
import io
import json
import time
import warnings
import zipfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import requests
from astropy.table import Table
from astropy.time import Time

SOURCE_ID = 3107524257323390208          # same identifier in DR3 and DR4 (gaiadr4.dr3_neighbourhood)
TAP = "https://gea.esac.esa.int/tap-server/tap/async"
DATA = "https://gea.esac.esa.int/data-server/data"
BLUE, GREY, INK = "#257de0", "#b5b5b5", "#191919"
plt.rcParams.update({
    "savefig.dpi": 200, "axes.grid": True, "grid.color": "#e6e6e6", "grid.linewidth": 0.6,
    "axes.axisbelow": True, "axes.edgecolor": "#999999", "axes.labelcolor": INK,
    "xtick.color": "#666666", "ytick.color": "#666666",
    "axes.spines.top": False, "axes.spines.right": False, "font.size": 10,
})


def request(method, url, tries=6, **kw):
    """The archive often answers 503 (queue full); wait and retry."""
    for k in range(tries):
        try:
            r = requests.request(method, url, timeout=60, **kw)
            if r.status_code != 503:
                r.raise_for_status()
                return r
        except (requests.Timeout, requests.ConnectionError):
            pass
        time.sleep(3 * (k + 1))
    raise RuntimeError(f"no answer from {url} after {tries} tries")


def tap(query, max_wait=300):
    # CSV, because some DR4 VOTables declare column sizes that astropy cannot parse ("50x")
    job = request("POST", TAP, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv",
                                     "PHASE": "RUN", "QUERY": query}).url
    t0 = time.time()
    while (phase := request("GET", job + "/phase").text.strip()) not in ("COMPLETED", "ERROR", "ABORTED"):
        if time.time() - t0 > max_wait:
            raise RuntimeError(f"TAP job still {phase}: {query}")
        time.sleep(2)
    if phase != "COMPLETED":
        raise RuntimeError(f"TAP job {phase}: {query}")
    return Table.read(request("GET", job + "/results/result").text, format="ascii.csv")


def datalink(kind):
    r = request("GET", DATA, params={
        "ID": f"Gaia DR4 {SOURCE_ID}", "RETRIEVAL_TYPE": kind, "FORMAT": "votable", "RELEASE": "Gaia DR4",
        "DATA_STRUCTURE": "DATAMODEL_STANDARD", "USE_ZIP_ALWAYS": "true"})
    z = zipfile.ZipFile(io.BytesIO(r.content))
    return Table.read(io.BytesIO(z.read(z.namelist()[0])), format="votable")


def row_dict(t):
    out = {}
    for k in t.colnames:
        v = t[k][0]
        if np.ma.is_masked(v):
            continue
        v = v.item() if hasattr(v, "item") else v
        if not (isinstance(v, float) and not np.isfinite(v)):
            out[k] = v
    return out


def transit_photometry(ccd):
    """One G magnitude per field-of-view transit: the median of its (up to 9) AF CCD values."""
    rows = []
    for r in ccd:
        ok = ~np.ma.getmaskarray(np.ma.asarray(r["af_mag"])) & np.isfinite(np.ma.filled(
            np.ma.asarray(r["af_mag"], dtype=float), np.nan))
        if ok.sum() < 3:
            continue
        m = np.asarray(r["af_mag"], float)[ok]
        t = np.asarray(r["af_obs_time"], float)[ok]
        rows.append((int(r["transit_id"]), t.mean(), np.median(m), 1.2533 * m.std(ddof=1) / np.sqrt(ok.sum()), ok.sum()))
    t = Table(rows=rows, names=["transit_id", "time_tcb_2455197p5", "g_mag", "g_mag_err", "n_ccd"])
    tcb = Time(t["time_tcb_2455197p5"], 2455197.5, format="jd", scale="tcb")
    t["btjd"] = tcb.tdb.jd - 2457000.0        # BJD_TDB - 2457000, the TESS time system
    t["year"] = tcb.tdb.decimalyear
    t.sort("btjd")
    return t


def plot(out, lc, eph):
    P, T0 = eph["period_d"], eph["T0_btjd"]
    phase = lambda t: (np.asarray(t) - T0) / P % 1
    fold = lambda ph: (ph + 0.25) % 1 - 0.25
    lc["phase"] = phase(lc["btjd"])
    # out of eclipse = away from the primary and from the full range of secondary phases seen by TESS
    ph = fold(lc["phase"])
    primary, secondary = np.abs(ph) < 0.035, (ph > 0.63) & (ph < 0.735)
    out_ecl = ~primary & ~secondary
    lc["eclipse"] = np.where(primary, "primary", np.where(secondary, "secondary", "none"))
    # slow trend: Gaussian-weighted mean (sigma = 60 d) of the out-of-eclipse transits
    w = np.exp(-0.5 * ((np.asarray(lc["btjd"])[:, None] - np.asarray(lc["btjd"])[None, out_ecl]) / 60) ** 2)
    lc["g_trend"] = (w * np.asarray(lc["g_mag"])[None, out_ecl]).sum(1) / w.sum(1)
    lc["delta_g"] = lc["g_mag"] - lc["g_trend"]

    fig, (a, b) = plt.subplots(2, 1, figsize=(8, 7.2))
    kw = dict(fmt="o", ms=5, lw=0, elinewidth=1, color=BLUE, mec="white", mew=0.6)
    a.errorbar(lc["year"], lc["g_mag"], lc["g_mag_err"], **kw)
    a.plot(lc["year"], lc["g_trend"], color="#999999", lw=1.5, zorder=1, label="slow trend, out of eclipse")
    a.legend(frameon=False, loc="lower left", fontsize=9)
    a.set_xlabel("Year"); a.set_ylabel("G (mag)")
    a.set_title(f"PDS 241: Gaia DR4 G-band light curve ({len(lc)} transits)", loc="left")

    s7 = Table.read(out / "tess_s007_qlp.ecsv")
    b.plot(fold(phase(s7["btjd"])), -2.5 * np.log10(s7["norm_flux"]), ".", ms=3, color=GREY,
           label="TESS sector 7 (2019)")
    b.errorbar(ph, lc["delta_g"], lc["g_mag_err"], label="Gaia DR4 G (2014–2020)", zorder=3, **kw)
    b.set_xlabel("Orbital phase"); b.set_ylabel("Δ mag from trend"); b.set_xlim(-0.25, 0.75)
    b.set_title(f"Trend removed, folded on the TESS eclipse period, P = {P:.5f} d", loc="left")
    b.legend(frameon=False, loc="lower center", fontsize=9)
    a.invert_yaxis(); b.invert_yaxis()
    fig.tight_layout(); fig.savefig(out / "gaia_dr4_variability.png"); plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, default=Path(__file__).parent / "data")
    out = ap.parse_args().out
    warnings.filterwarnings("ignore", module="astropy")

    tables = ["gaia_source", "all_source_flags", "vari_summary", "vari_classifier_result",
              "vari_eclipsing_binary", "nss_two_body_orbit", "spurious_signal"]
    kinds = ["EPOCH_PHOTOMETRY_CCD", "EPOCH_PARAMETERS_RVS_SINGLE"]
    with ThreadPoolExecutor(3) as ex:
        res = {n: ex.submit(tap, f"SELECT * FROM gaiadr4.{n} WHERE source_id = {SOURCE_ID}") for n in tables}
        res |= {k: ex.submit(datalink, k) for k in kinds}
        res = {k: f.result() for k, f in res.items()}

    cat = {n: (row_dict(res[n]) if len(res[n]) else None) for n in tables}
    (out / "gaia_dr4_tables.json").write_text(json.dumps(cat, indent=1, default=str))

    rv = res["EPOCH_PARAMETERS_RVS_SINGLE"]
    rv["obs_time_rv", "radial_velocity", "radial_velocity_error", "rv_validity_flag", "grvs_mag"].write(
        out / "gaia_dr4_epoch_rv.ecsv", overwrite=True)
    lc = transit_photometry(res["EPOCH_PHOTOMETRY_CCD"])
    plot(out, lc, json.loads((out / "eclipse_ephemeris.json").read_text()))
    lc.write(out / "gaia_dr4_epoch_g.ecsv", overwrite=True)

    dr3, s = row_dict(Table.read(out / "gaia_dr3_source.ecsv")[:1]), cat["gaia_source"]
    print(f"{'':16}{'DR3':>24}{'DR4':>24}")
    for k in ["ref_epoch", "ra", "ra_error", "dec", "dec_error", "parallax", "parallax_error", "pmra",
              "pmra_error", "pmdec", "pmdec_error", "ruwe", "astrometric_excess_noise", "phot_g_mean_mag"]:
        print(f"{k:16.16}{dr3[k]:24.10f}{s[k]:24.10f}")
    print("\ntransits, trend removed:")
    for e in ["none", "primary", "secondary"]:
        m = lc[lc["eclipse"] == e]
        print(f"{e:10} n={len(m):3}  median={np.median(m['delta_g']):+.4f}  faintest={max(m['delta_g']):+.4f}"
              f"  scatter={np.std(m['delta_g']):.4f}")


if __name__ == "__main__":
    main()

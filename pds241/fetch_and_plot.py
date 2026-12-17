"""Fetch all publicly available data for PDS 241 and plot it.

Sources:
  * SIMBAD      - identifiers, coordinates, spectral type, basic measurements
  * VizieR SED  - every catalogued photometric point (-> spectral energy distribution)
  * Gaia DR3    - astrometry, photometry, epoch photometry if published
  * TESS (MAST) - SPOC / TESS-SPOC / QLP light curves
  * IRSA        - ZTF light curves, WISE/NEOWISE multi-epoch photometry

Usage:  python fetch_and_plot.py [--out OUTDIR]
Every section is independent: a failing archive is reported and skipped.
"""
import argparse
import io
import json
import traceback
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits, votable
from astropy.table import Table
import requests

TARGET = "PDS 241"
COLORS = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
plt.rcParams.update({
    "figure.dpi": 110, "savefig.dpi": 200, "axes.grid": True, "grid.color": "#e6e6e6",
    "grid.linewidth": 0.6, "axes.edgecolor": "#999999", "axes.labelcolor": "#191919",
    "xtick.color": "#666666", "ytick.color": "#666666", "lines.linewidth": 1.5,
    "axes.spines.top": False, "axes.spines.right": False, "font.size": 10,
})

LOG = []


def section(name):
    def deco(fn):
        def run(*a, **k):
            print(f"\n=== {name} ===")
            try:
                r = fn(*a, **k)
                LOG.append((name, "ok", ""))
                return r
            except Exception as e:  # keep going with other archives
                traceback.print_exc()
                LOG.append((name, "FAILED", f"{type(e).__name__}: {e}"))
        return run
    return deco


# ---------------------------------------------------------------- SIMBAD
@section("SIMBAD")
def get_simbad(out):
    from astroquery.simbad import Simbad
    s = Simbad()
    s.add_votable_fields("sp", "plx", "pmra", "pmdec", "rvz_radvel", "B", "V", "G", "J", "H", "K",
                         "otype", "ids")
    t = s.query_object(TARGET)
    if t is None or len(t) == 0:
        raise RuntimeError("SIMBAD did not resolve the target")
    t.write(out / "simbad.ecsv", overwrite=True)
    print(t)
    return SkyCoord(float(t["ra"][0]), float(t["dec"][0]), unit="deg")


@section("MAST name resolver (fallback)")
def resolve_mast(out):
    r = requests.post("https://mast.stsci.edu/api/v0/invoke", data={"request": json.dumps(
        {"service": "Mast.Name.Lookup", "params": {"input": TARGET, "format": "json"}, "format": "json"})},
        timeout=60)
    r.raise_for_status()
    res = r.json()["resolvedCoordinate"][0]
    print(res)
    (out / "name_resolution.json").write_text(json.dumps(res, indent=1))
    return SkyCoord(res["ra"], res["decl"], unit="deg")


# ---------------------------------------------------------------- VizieR SED
@section("VizieR SED (all catalogues)")
def get_sed(out, coord, radius_arcsec=2.0):
    url = "https://vizier.cds.unistra.fr/viz-bin/sed"
    r = requests.get(url, params={"-c": f"{coord.ra.deg} {coord.dec.deg}",
                                  "-c.rs": radius_arcsec}, timeout=120)
    r.raise_for_status()
    t = Table.read(io.BytesIO(r.content), format="votable")
    t.write(out / "sed_vizier.ecsv", overwrite=True)
    print(f"{len(t)} SED points from {len(set(t['_tabname']))} catalogues")

    nu = np.asarray(t["sed_freq"], float) * 1e9          # GHz -> Hz
    fnu = np.asarray(t["sed_flux"], float)               # Jy
    efnu = np.asarray(np.ma.filled(t["sed_eflux"], np.nan), float)
    lam_um = 2.998e14 / nu
    nufnu = nu * fnu * 1e-23                             # erg s-1 cm-2
    enufnu = nu * efnu * 1e-23
    ok = np.isfinite(nufnu) & (nufnu > 0)

    fig, ax = plt.subplots(figsize=(8, 5))
    filt = np.asarray([str(f) for f in t["sed_filter"]])
    fams = [("Gaia", "Gaia"), ("Johnson / optical", "Johnson|SDSS|PAN-STARRS|PS1|Cousins|POSS|SkyMapper|APASS"),
            ("2MASS / near-IR", "2MASS|UKIDSS|VISTA|DENIS"),
            ("WISE / Spitzer", "WISE|Spitzer|IRAC|MIPS"),
            ("AKARI / IRAS / far-IR", "AKARI|IRAS|Herschel|PACS|SPIRE|MSX")]
    used = np.zeros(len(t), bool)
    import re
    for i, (lab, pat) in enumerate(fams):
        m = ok & ~used & np.array([bool(re.search(pat, f, re.I)) for f in filt])
        used |= m
        if m.any():
            ax.errorbar(lam_um[m], nufnu[m], yerr=np.where(np.isfinite(enufnu[m]), enufnu[m], 0),
                        fmt="o", ms=5, color=COLORS[i], mec="white", mew=0.8, label=lab, elinewidth=1)
    m = ok & ~used
    if m.any():
        ax.errorbar(lam_um[m], nufnu[m], fmt="o", ms=5, color="#8c8c8c", mec="white", mew=0.8,
                    label="other")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("Wavelength (µm)"); ax.set_ylabel(r"$\nu F_\nu$ (erg s$^{-1}$ cm$^{-2}$)")
    ax.set_title(f"{TARGET} — spectral energy distribution (VizieR, {ok.sum()} points)")
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout(); fig.savefig(out / "sed_vizier.png"); plt.close(fig)
    return t



# ---------------------------------------------------------------- catalogue SED (IRSA + Gaia)
# (catalog, column, error column, wavelength um, kind, zero point Jy / scale, quality test)
SED_BANDS = [
    ("denis3", "ipsf", "e_ipsf", 0.791, "mag", 2499.0, "DENIS"),
    ("denis3", "jpsf", "e_jpsf", 1.228, "mag", 1595.0, "DENIS"),
    ("denis3", "kpsf", "e_kpsf", 2.145, "mag", 665.0, "DENIS"),
    ("fp_psc", "j_m", "j_msigcom", 1.235, "mag", 1594.0, "2MASS"),
    ("fp_psc", "h_m", "h_msigcom", 1.662, "mag", 1024.0, "2MASS"),
    ("fp_psc", "k_m", "k_msigcom", 2.159, "mag", 666.7, "2MASS"),
    ("allwise_p3as_psd", "w1mpro", "w1sigmpro", 3.353, "mag", 309.54, "AllWISE"),
    ("allwise_p3as_psd", "w2mpro", "w2sigmpro", 4.603, "mag", 171.79, "AllWISE"),
    ("allwise_p3as_psd", "w3mpro", "w3sigmpro", 11.56, "mag", 31.674, "AllWISE"),
    ("allwise_p3as_psd", "w4mpro", "w4sigmpro", 22.08, "mag", 8.363, "AllWISE"),
    ("unwise_2019", "flux_1", "dflux_1", 3.353, "nmgy", 309.54, "unWISE"),
    ("unwise_2019", "flux_2", "dflux_2", 4.603, "nmgy", 171.79, "unWISE"),
    ("slphotdr4", "i1_f_ap1", "i1_df_ap1", 3.55, "uJy", 1e-6, "Spitzer"),
    ("slphotdr4", "i2_f_ap1", "i2_df_ap1", 4.49, "uJy", 1e-6, "Spitzer"),
    ("slphotdr4", "i3_f_ap1", "i3_df_ap1", 5.73, "uJy", 1e-6, "Spitzer"),
    ("slphotdr4", "i4_f_ap1", "i4_df_ap1", 7.87, "uJy", 1e-6, "Spitzer"),
    ("slphotdr4", "m1_f_psf", "m1_df_psf", 23.68, "uJy", 1e-6, "Spitzer"),
    ("msxc6", "b1", "e_b1", 4.29, "Jy%", 1.0, "MSX"),
    ("msxc6", "b2", "e_b2", 4.35, "Jy%", 1.0, "MSX"),
    ("msxc6", "a", "e_a", 8.28, "Jy%", 1.0, "MSX"),
    ("msxc6", "c", "e_c", 12.13, "Jy%", 1.0, "MSX"),
    ("msxc6", "d", "e_d", 14.65, "Jy%", 1.0, "MSX"),
    ("msxc6", "e", "e_e", 21.34, "Jy%", 1.0, "MSX"),
    ("akari_irc", "flux09", "ferr09", 9.0, "Jy", 1.0, "AKARI"),
    ("akari_irc", "flux18", "ferr18", 18.0, "Jy", 1.0, "AKARI"),
    ("akari_fis", "flux65", "ferr65", 65.0, "Jy", 1.0, "AKARI"),
    ("akari_fis", "flux90", "ferr90", 90.0, "Jy", 1.0, "AKARI"),
    ("akari_fis", "flux140", "ferr140", 140.0, "Jy", 1.0, "AKARI"),
    ("akari_fis", "flux160", "ferr160", 160.0, "Jy", 1.0, "AKARI"),
    ("iraspsc", "fnu_12", "relunc_12", 12.0, "Jy_rel", 1.0, "IRAS"),
    ("iraspsc", "fnu_25", "relunc_25", 25.0, "Jy_rel", 1.0, "IRAS"),
    ("iraspsc", "fnu_60", "relunc_60", 60.0, "Jy_rel", 1.0, "IRAS"),
    ("iraspsc", "fnu_100", "relunc_100", 100.0, "Jy_rel", 1.0, "IRAS"),
]
QUAL = {  # per-band quality column and "good" test; failing points are plotted as upper limits/flagged
    ("iraspsc", "fnu_12"): ("fqual_12", lambda q: int(q) >= 2), ("iraspsc", "fnu_25"): ("fqual_25", lambda q: int(q) >= 2),
    ("iraspsc", "fnu_60"): ("fqual_60", lambda q: int(q) >= 2), ("iraspsc", "fnu_100"): ("fqual_100", lambda q: int(q) >= 2),
    ("akari_fis", "flux65"): ("fqual65", lambda q: int(q) == 3), ("akari_fis", "flux90"): ("fqual90", lambda q: int(q) == 3),
    ("akari_fis", "flux140"): ("fqual140", lambda q: int(q) == 3), ("akari_fis", "flux160"): ("fqual160", lambda q: int(q) == 3),
    ("akari_irc", "flux09"): ("fqual09", lambda q: int(q) == 3), ("akari_irc", "flux18"): ("fqual18", lambda q: int(q) == 3),
}
RADII = {"iraspsc": 45, "akari_fis": 30, "msxc6": 15, "akari_irc": 8}
SURVEY_COLOR = {"Gaia": 0, "DENIS": 1, "2MASS": 2, "AllWISE": 3, "unWISE": 3, "Spitzer": 4, "MSX": 5,
                "AKARI": 6, "IRAS": 7}


@section("Catalogue SED (IRSA + Gaia)")
def get_catalog_sed(out, coord, gaia_row=None):
    from astroquery.ipac.irsa import Irsa
    rows, cache = [], {}
    for cat, col, ecol, lam, kind, zp, survey in SED_BANDS:
        if cat not in cache:
            try:
                t = Irsa.query_region(coord, catalog=cat, spatial="Cone", radius=RADII.get(cat, 3) * u.arcsec)
                cache[cat] = t
                if len(t):
                    t.write(out / f"irsa_{cat}.ecsv", overwrite=True)
                print(f"  {cat}: {len(t)} match")
            except Exception as e:
                print(f"  {cat}: {e}"); cache[cat] = None
        t = cache[cat]
        if t is None or len(t) == 0 or col not in t.colnames:
            continue
        v = t[col][0]; e = t[ecol][0] if ecol in t.colnames else np.ma.masked
        if np.ma.is_masked(v) or not np.isfinite(float(v)) or (kind != "mag" and float(v) <= 0):
            continue
        v = float(v); e = np.nan if np.ma.is_masked(e) else float(e)
        if kind == "mag":
            f = zp * 10 ** (-0.4 * v); ef = f * 0.4 * np.log(10) * e
        elif kind == "nmgy":   # unWISE: Vega nanomaggies
            m = 22.5 - 2.5 * np.log10(v); f = zp * 10 ** (-0.4 * m); ef = f * e / v
        elif kind == "uJy":
            f, ef = v * zp, e * zp
        elif kind == "Jy%":    # MSX: error column in percent
            f, ef = v, v * e / 100
        elif kind == "Jy_rel": # IRAS: relative uncertainty in percent
            f, ef = v, v * e / 100
        else:
            f, ef = v, e
        good = True
        if (cat, col) in QUAL:
            qc, test = QUAL[(cat, col)]
            good = bool(test(t[qc][0]))
        if cat == "msxc6":
            good = int(t["q_" + col][0]) >= 2
        if cat == "unwise_2019":   # unWISE is unreliable for bright/saturated stars
            b = col[-1]
            good = float(t[f"qf_{b}"][0]) >= 0.9 and int(t[f"flags_unwise_{b}"][0]) == 0
        rows.append((survey, f"{cat}.{col}", lam, f, ef, good))
    if gaia_row is not None:
        for band, lam, zp in [("bp", 0.511, 3552.0), ("g", 0.6218, 3229.0), ("rp", 0.7769, 2555.0)]:
            m = gaia_row[f"phot_{band}_mean_mag"]
            if not np.ma.is_masked(m):
                f = zp * 10 ** (-0.4 * float(m))
                rows.insert(0, ("Gaia", f"gaia_dr3.{band}", lam, f, 0.01 * f, True))
    tab = Table(rows=rows, names=["survey", "band", "lambda_um", "fnu_Jy", "efnu_Jy", "good_quality"])
    tab.write(out / "sed_catalogs.ecsv", overwrite=True)
    print(tab)

    lam = np.asarray(tab["lambda_um"]); fnu = np.asarray(tab["fnu_Jy"]); ef = np.asarray(tab["efnu_Jy"])
    nu = 2.998e14 / lam; y = nu * fnu * 1e-23; ey = np.nan_to_num(nu * ef * 1e-23)
    good = np.asarray(tab["good_quality"])
    fig, ax = plt.subplots(figsize=(8.5, 5.2))
    for sv in dict.fromkeys(tab["survey"]):
        m = np.asarray(tab["survey"]) == sv
        c = COLORS[SURVEY_COLOR.get(sv, 0)]
        mk = "s" if sv == "unWISE" else "o"
        ax.errorbar(lam[m & good], y[m & good], yerr=ey[m & good], fmt=mk, ms=6, color=c, mec="white", mew=0.8,
                    elinewidth=1, label=sv)
        if (m & ~good).any():
            ax.errorbar(lam[m & ~good], y[m & ~good], yerr=ey[m & ~good], fmt=mk, ms=6, color=c, mfc="white",
                        mew=1.2, elinewidth=1)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("Wavelength (µm)"); ax.set_ylabel(r"$\nu F_\nu$ (erg s$^{-1}$ cm$^{-2}$)")
    ax.set_title(f"{TARGET} — SED from catalogue photometry (open symbols: flagged by the catalogue)", fontsize=10)
    ax.legend(frameon=False, fontsize=8, ncol=2)
    fig.tight_layout(); fig.savefig(out / "sed.png"); plt.close(fig)
    return tab


# ---------------------------------------------------------------- Gaia DR3
GAIA_TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
GAIA_DL = "https://gea.esac.esa.int/data-server/data"


@section("Gaia DR3")
def get_gaia(out, coord):
    # plain HTTPS (astroquery.gaia uses http.client, which bypasses HTTPS proxies)
    q = f"""SELECT *, DISTANCE(POINT(ra, dec), POINT({coord.ra.deg}, {coord.dec.deg}))*3600 AS dist
            FROM gaiadr3.gaia_source
            WHERE 1 = CONTAINS(POINT(ra, dec), CIRCLE({coord.ra.deg}, {coord.dec.deg}, {3/3600}))
            ORDER BY dist"""
    r = requests.post(GAIA_TAP, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "votable", "QUERY": q},
                      timeout=180)
    r.raise_for_status()
    t = Table.read(io.BytesIO(r.content), format="votable")
    if len(t) == 0:
        raise RuntimeError("no Gaia DR3 source within 3 arcsec")
    t.rename_columns(t.colnames, [c.lower() for c in t.colnames])
    # pick the brightest source within 3" (the target dominates; fainter companions exist)
    t = t[np.argsort(np.ma.filled(t["phot_g_mean_mag"].astype(float), 99))]
    t.write(out / "gaia_dr3_source.ecsv", overwrite=True)
    src = t[0]
    keep = ["source_id", "ra", "dec", "parallax", "parallax_error", "pmra", "pmdec", "ruwe",
            "phot_g_mean_mag", "phot_bp_mean_mag", "phot_rp_mean_mag", "bp_rp", "radial_velocity",
            "teff_gspphot", "distance_gspphot", "ag_gspphot", "phot_variable_flag", "has_xp_continuous",
            "has_xp_sampled", "has_rvs", "has_epoch_photometry", "dist"]
    summary = {}
    for k in keep:
        if k in t.colnames:
            v = src[k]
            v = None if np.ma.is_masked(v) else (v.item() if hasattr(v, "item") else v)
            if isinstance(v, bytes):
                v = v.decode()
            if isinstance(v, float) and not np.isfinite(v):
                v = None
            summary[k] = v
    if summary.get("parallax"):
        summary["distance_1_over_plx_pc"] = 1000 / summary["parallax"]
    print(json.dumps(summary, indent=1, default=str))
    (out / "gaia_dr3_summary.json").write_text(json.dumps(summary, indent=1, default=str))
    sid = int(src["source_id"])

    for kind, flag in [("EPOCH_PHOTOMETRY", "has_epoch_photometry"), ("XP_SAMPLED", "has_xp_sampled"),
                       ("RVS", "has_rvs")]:
        if not summary.get(flag):
            print(f"  {kind}: not published for this source ({flag} = {summary.get(flag)})")
            continue
        r = requests.get(GAIA_DL, params={"RETRIEVAL_TYPE": kind, "ID": sid, "FORMAT": "votable",
                                          "RELEASE": "Gaia DR3", "DATA_STRUCTURE": "INDIVIDUAL"}, timeout=180)
        r.raise_for_status()
        import zipfile
        content = r.content
        if content[:2] == b"PK":
            z = zipfile.ZipFile(io.BytesIO(content)); content = z.read(z.namelist()[0])
        tab = Table.read(io.BytesIO(content), format="votable")
        tab.rename_columns(tab.colnames, [c.lower() for c in tab.colnames])
        tab.write(out / f"gaia_{kind.lower()}.ecsv", overwrite=True)
        print(f"  {kind}: {len(tab)} rows")
        {"EPOCH_PHOTOMETRY": plot_gaia_epoch, "XP_SAMPLED": plot_gaia_xp, "RVS": plot_gaia_rvs}[kind](out, tab)
    return t


def plot_gaia_rvs(out, tab):
    wl = np.asarray(tab["wavelength"], float); fl = np.asarray(tab["flux"], float)
    fig, ax = plt.subplots(figsize=(8, 3.5))
    ax.plot(wl, fl, color=COLORS[0]); ax.set_xlabel("Wavelength (nm)"); ax.set_ylabel("normalised flux")
    ax.set_title(f"{TARGET} — Gaia DR3 RVS spectrum")
    fig.tight_layout(); fig.savefig(out / "gaia_rvs_spectrum.png"); plt.close(fig)


def plot_gaia_epoch(out, tab):
    fig, ax = plt.subplots(figsize=(8, 4))
    for i, band in enumerate(["G", "BP", "RP"]):
        m = np.array([str(b).strip() == band for b in tab["band"]])
        tt = np.ma.filled(tab["time"][m].astype(float), np.nan); mm = np.ma.filled(tab["mag"][m].astype(float), np.nan)
        rej = np.zeros(m.sum(), bool)
        for c in ["rejected_by_photometry", "rejected_by_variability"]:
            if c in tab.colnames:
                rej |= np.ma.filled(tab[c][m], False).astype(bool)
        ok = np.isfinite(tt) & np.isfinite(mm) & ~rej
        ax.plot(tt[ok], mm[ok], "o", ms=4, color=COLORS[i], mec="white", mew=0.5, label=f"Gaia {band} ({ok.sum()})")
    ax.invert_yaxis(); ax.set_xlabel("BJD − 2455197.5 (Gaia time, d)"); ax.set_ylabel("mag")
    ax.set_title(f"{TARGET} — Gaia DR3 epoch photometry"); ax.legend(frameon=False)
    fig.tight_layout(); fig.savefig(out / "gaia_epoch_photometry.png"); plt.close(fig)


def plot_gaia_xp(out, tab):
    wl = np.asarray(tab["wavelength"], float); fl = np.asarray(tab["flux"], float)
    er = np.asarray(tab["flux_error"], float)
    fig, ax = plt.subplots(figsize=(8, 4))
    ax.fill_between(wl, fl - er, fl + er, color=COLORS[0], alpha=0.2, lw=0)
    ax.plot(wl, fl, color=COLORS[0])
    ax.axvline(656.3, color="#999999", ls=":", lw=1); ax.text(658, ax.get_ylim()[1] * 0.95, "Hα", color="#666666")
    ax.set_xlabel("Wavelength (nm)"); ax.set_ylabel(r"Flux (W m$^{-2}$ nm$^{-1}$)")
    ax.set_title(f"{TARGET} — Gaia DR3 BP/RP (XP) sampled spectrum")
    fig.tight_layout(); fig.savefig(out / "gaia_xp_spectrum.png"); plt.close(fig)


# ---------------------------------------------------------------- TESS
# pipeline -> (time column, flux column, quality column). Raw/systematics-corrected (not detrended) flux
# is used because a young star's variability is the signal, and high-pass detrending would erase it.
TESS_FMT = {
    "qlp": ("TIME", "SAP_FLUX", "QUALITY"),
    "tess-yso": ("TIME", "FLUX", "QUALITY"),
    "gsfc-eleanor-lite": ("TIME", "CORR_FLUX", "QUALITY"),
    "tglc": ("time", "cal_aper_flux", "TESS_flags"),
    "tequila": ("TIME", "FLUX", "SAP_QUALITY"),
    "spoc": ("TIME", "PDCSAP_FLUX", "QUALITY"),
    "tess-spoc": ("TIME", "PDCSAP_FLUX", "QUALITY"),
}


def tess_pipeline(fn):
    fn = fn.lower()
    if fn.startswith("hlsp_"):
        return fn.split("_")[1]
    return "spoc"


@section("TESS (MAST)")
def get_tess(out, coord, gaia_id=None):
    from astroquery.mast import Observations
    from astropy.table import vstack
    # the target's TIC ID
    r = requests.post("https://mast.stsci.edu/api/v0/invoke", data={"request": json.dumps({
        "service": "Mast.Catalogs.Filtered.Tic.Position", "format": "json",
        "params": {"columns": "ID,Tmag,GAIA,ra,dec", "filters": [],
                   "ra": coord.ra.deg, "dec": coord.dec.deg, "radius": 10 / 3600}})}, timeout=120)
    tic = r.json()["data"]
    for x in tic:
        x["sep_arcsec"] = SkyCoord(x["ra"], x["dec"], unit="deg").separation(coord).arcsec
    tic.sort(key=lambda x: x["sep_arcsec"])
    print("TIC sources within 10\":", [(x["ID"], x["Tmag"], x["GAIA"], round(x["sep_arcsec"], 1)) for x in tic])
    target = next((x for x in tic if gaia_id and str(x["GAIA"]) == str(gaia_id)), tic[0])
    tic_id = str(target["ID"])
    print("Target TIC", tic_id)
    (out / "tic_neighbours.json").write_text(json.dumps(tic, indent=1))

    obs = Observations.query_criteria(coordinates=coord, radius=0.003 * u.deg,
                                      obs_collection=["TESS", "HLSP"], dataproduct_type="timeseries")
    prods = Observations.get_product_list(obs)
    ids = {tic_id.zfill(16), "tic" + tic_id.zfill(13), str(gaia_id)}
    want = [p for p in prods if str(p["productFilename"]).lower().endswith(".fits")
            and any(i in str(p["productFilename"]) for i in ids)
            and tess_pipeline(str(p["productFilename"])) in TESS_FMT
            and ("lc.fits" in str(p["productFilename"]).lower())]
    if not want:
        raise RuntimeError("no light curves for the target TIC")
    d = out / "tess_raw"; d.mkdir(exist_ok=True)
    man = Observations.download_products(vstack(want), download_dir=str(d))
    files = [Path(f) for f, st in zip(man["Local Path"], man["Status"]) if st == "COMPLETE"]

    lcs = []
    for f in sorted(files):
        pipe = tess_pipeline(f.name)
        tc, fc, qc = TESS_FMT[pipe]
        with fits.open(f) as h:
            sector = h[0].header.get("SECTOR")
            if sector is None:
                import re
                sector = int(re.search(r"-s(\d{4})", f.name).group(1))
            data = h[1].data
            tt = np.asarray(data[tc], float); ff = np.asarray(data[fc], float)
            q = np.asarray(data[qc]) if qc in data.columns.names else np.zeros(len(tt))
        ok = np.isfinite(tt) & np.isfinite(ff) & (q == 0) & (ff > 0)
        if ok.sum() < 20:
            print(f"  skip {f.name}: {ok.sum()} good points"); continue
        lcs.append(dict(sector=int(sector), pipe=pipe, col=fc, t=tt[ok], f=ff[ok] / np.nanmedian(ff[ok]),
                        cad=float(np.nanmedian(np.diff(tt[ok])) * 1440)))
        Table([tt[ok], ff[ok] / np.nanmedian(ff[ok])], names=["btjd", "norm_flux"]).write(
            out / f"tess_s{int(sector):03d}_{pipe}.ecsv", overwrite=True)
    summary = [dict(sector=l["sector"], pipeline=l["pipe"], flux=l["col"], cadence_min=round(l["cad"], 1),
                    n=len(l["t"]), rms_pct=round(100 * np.std(l["f"]), 2),
                    p2p_pct=round(100 * (np.percentile(l["f"], 99) - np.percentile(l["f"], 1)), 2)) for l in lcs]
    for x in summary:
        print(" ", x)
    (out / "tess_summary.json").write_text(json.dumps(summary, indent=1))

    # Figure 1: one light curve per sector, QLP preferred (same pipeline across all sectors)
    pref = ["qlp", "tess-yso", "tglc", "gsfc-eleanor-lite", "tequila", "spoc", "tess-spoc"]
    best = {}
    for l in sorted(lcs, key=lambda l: pref.index(l["pipe"])):
        best.setdefault(l["sector"], l)
    sel = [best[k] for k in sorted(best)]
    fig, axs = plt.subplots(len(sel), 1, figsize=(10, 2.3 * len(sel) + 0.7), squeeze=False)
    for ax, l in zip(axs[:, 0], sel):
        ax.plot(l["t"], l["f"], "o", ms=1.8, color=COLORS[0], mew=0)
        ax.set_ylabel("norm. flux")
        ax.text(0.01, 0.95, f"Sector {l['sector']} · {l['pipe'].upper()} {l['col']} · {l['cad']:.0f}-min",
                transform=ax.transAxes, va="top", fontsize=8, color="#191919")
    axs[-1, 0].set_xlabel("BTJD (BJD − 2457000)")
    axs[0, 0].set_title(f"{TARGET} (TIC {tic_id}) — TESS light curves")
    fig.tight_layout(); fig.savefig(out / "tess_lightcurves.png"); plt.close(fig)

    # Figure 2: every pipeline for every sector, offset vertically, so the pipelines can be compared
    secs = sorted({l["sector"] for l in lcs})
    fig, axs = plt.subplots(len(secs), 1, figsize=(10, 3.0 * len(secs)), squeeze=False)
    for ax, sec in zip(axs[:, 0], secs):
        these = sorted([l for l in lcs if l["sector"] == sec], key=lambda l: pref.index(l["pipe"]))
        for j, l in enumerate(these):
            c = COLORS[pref.index(l["pipe"])]
            off = -0.15 * j
            ax.plot(l["t"], l["f"] + off, "o", ms=1.3, color=c, mew=0)
            ax.text(l["t"].max() + 0.3, np.median(l["f"]) + off, l["pipe"], fontsize=7.5, va="center",
                    color="#191919")
        ax.set_ylabel("norm. flux + offset"); ax.set_title(f"Sector {sec}", fontsize=9, loc="left")
        ax.set_xlim(None, max(l["t"].max() for l in these) + 3)
    axs[-1, 0].set_xlabel("BTJD (BJD − 2457000)")
    fig.suptitle(f"{TARGET} — all TESS light-curve pipelines available at MAST", fontsize=10)
    fig.tight_layout(); fig.savefig(out / "tess_pipelines_comparison.png"); plt.close(fig)

    # Figure 3: Lomb-Scargle per sector (YSO variability is rarely coherent across years)
    from astropy.timeseries import LombScargle
    freq = np.linspace(0.04, 12, 30000)
    fig, ax = plt.subplots(figsize=(9, 3.6))
    for i, l in enumerate(sel):
        pw = LombScargle(l["t"], l["f"]).power(freq)
        k = np.argmax(pw)
        ax.plot(freq, pw, color=COLORS[i], lw=1, label=f"S{l['sector']}: peak P = {1/freq[k]:.2f} d")
    ax.set_xscale("log"); ax.set_xlabel("Frequency (d⁻¹)"); ax.set_ylabel("LS power")
    ax.set_title(f"{TARGET} — Lomb-Scargle periodograms per TESS sector"); ax.legend(frameon=False, fontsize=8)
    fig.tight_layout(); fig.savefig(out / "tess_periodogram.png"); plt.close(fig)
    return lcs


# ---------------------------------------------------------------- eclipses
def eclipse_minima(t, f, thresh=0.975):
    """Times and depths of individual eclipse minima (parabola fit to the lowest points)."""
    idx = np.where(f < thresh)[0]
    out = []
    for g in np.split(idx, np.where(np.diff(idx) > 3)[0] + 1):
        if len(g) < 3:
            continue
        lo = g[np.argmin(f[g])]
        w = np.abs(t - t[lo]) < 0.08
        if w.sum() < 4:
            out.append((t[lo], f[lo])); continue
        c = np.polyfit(t[w] - t[lo], f[w], 2)
        tm = t[lo] - c[1] / (2 * c[0]) if c[0] > 0 else t[lo]
        out.append((tm, f[lo]))
    return out


@section("Eclipse analysis (TESS)")
def eclipse_analysis(out, lcs):
    from astropy.timeseries import BoxLeastSquares
    q = sorted([l for l in lcs if l["pipe"] == "qlp"], key=lambda l: l["sector"])
    if not q:
        raise RuntimeError("no QLP light curves")
    # 1. trial period from BLS on the first sector
    l0 = q[0]
    P_grid = np.linspace(0.5, 10, 40000)
    r = BoxLeastSquares(l0["t"], l0["f"]).power(P_grid, 0.12)
    P = P_grid[np.argmax(r.power)]
    # 2. primary (deeper) and secondary minima in each sector
    prim, sec = [], []
    for l in q:
        mins = eclipse_minima(l["t"], l["f"])
        if not mins:
            continue
        d = np.array([m[1] for m in mins]); split = 0.5 * (d.min() + d.max())
        for tm, fm in mins:
            (prim if fm < split and d.max() - d.min() > 0.01 else sec).append((l["sector"], tm, fm))
    # 3. bootstrap a linear ephemeris: fit sectors one at a time so the cycle count never slips
    T0 = prim[0][1]
    for k in range(1, len(q) + 1):
        use = [x for x in prim if x[0] in [l["sector"] for l in q[:k]]]
        tt = np.array([x[1] for x in use]); E = np.round((tt - T0) / P)
        (P, T0), cov = np.polyfit(E, tt, 1, cov=True) if len(tt) > 2 else ((P, T0), None)
    tt = np.array([x[1] for x in prim]); E = np.round((tt - T0) / P)
    oc = tt - (T0 + P * E)
    eP = float(np.sqrt(cov[0, 0])) if cov is not None else np.nan
    ts = np.array([x[1] for x in sec]); Es = np.floor((ts - T0) / P)
    phase_sec = (ts - T0) / P - Es
    res = dict(period_d=float(P), period_err_d=eP, T0_btjd=float(T0),
               n_primary=len(prim), n_secondary=len(sec),
               secondary_phase_by_sector={int(sc): round(float(np.median(phase_sec[[x[0] == sc for x in sec]])), 4)
                                          for sc in sorted({x[0] for x in sec})},
               primary_depth_by_sector={int(sc): round(float(1 - np.median([x[2] for x in prim if x[0] == sc])), 3)
                                        for sc in sorted({x[0] for x in prim})},
               secondary_depth_by_sector={int(sc): round(float(1 - np.median([x[2] for x in sec if x[0] == sc])), 3)
                                          for sc in sorted({x[0] for x in sec})})
    print(json.dumps(res, indent=1))
    (out / "eclipse_ephemeris.json").write_text(json.dumps(res, indent=1))
    Table(rows=[(x[0], "primary", x[1], x[2]) for x in prim] + [(x[0], "secondary", x[1], x[2]) for x in sec],
          names=["sector", "type", "t_min_btjd", "min_flux"]).write(out / "eclipse_times.ecsv", overwrite=True)

    # phase-folded light curves, one colour per sector
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.2), gridspec_kw={"width_ratios": [2.2, 1]})
    for i, l in enumerate(q):
        ph = ((l["t"] - T0) / P + 0.25) % 1 - 0.25
        axs[0].plot(ph, l["f"], "o", ms=1.6, mew=0, color=COLORS[i], alpha=0.7)
        axs[0].plot([], [], "o", ms=5, color=COLORS[i], label=f"Sector {l['sector']} ({l['cad']:.0f}-min)")
        for ax in axs[1:]:
            ax.plot(ph, l["f"], "o", ms=1.6, mew=0, color=COLORS[i], alpha=0.7)
    axs[0].set_xlim(-0.25, 0.75); axs[0].set_xlabel("Orbital phase"); axs[0].set_ylabel("norm. flux (QLP SAP)")
    axs[0].legend(frameon=False, fontsize=8, loc="lower right")
    axs[0].set_title(f"{TARGET} — TESS folded on P = {P:.5f} d", fontsize=10, loc="left")
    sp = list(res["secondary_phase_by_sector"].values())
    axs[1].set_xlim(min(sp) - 0.05, max(sp) + 0.05); axs[1].set_xlabel("Orbital phase")
    axs[1].set_title("zoom: secondary eclipse", fontsize=10, loc="left")
    fig.tight_layout(); fig.savefig(out / "tess_phase_folded.png"); plt.close(fig)

    # O-C of the primary eclipses
    fig, ax = plt.subplots(figsize=(8, 3.4))
    ax.plot(E, oc * 1440, "o", color=COLORS[0], ms=5, mec="white", mew=0.6, label="primary")
    ax.axhline(0, color="#999999", lw=0.8)
    ax.set_xlabel("Cycle number E"); ax.set_ylabel("O − C (min)")
    ax.set_title(f"{TARGET} — primary eclipse timing residuals (linear ephemeris)", fontsize=10)
    fig.tight_layout(); fig.savefig(out / "eclipse_o_minus_c.png"); plt.close(fig)
    return res


# ---------------------------------------------------------------- IRSA: ZTF + NEOWISE
@section("ZTF (IRSA)")
def get_ztf(out, coord):
    url = "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves"
    r = requests.get(url, params={"POS": f"CIRCLE {coord.ra.deg} {coord.dec.deg} 0.000417",
                                  "FORMAT": "csv", "BAD_CATFLAGS_MASK": 32768}, timeout=180)
    r.raise_for_status()
    import pandas as pd
    df = pd.read_csv(io.StringIO(r.text))
    print(f"{len(df)} ZTF epochs")
    if df.empty:
        raise RuntimeError("no ZTF epochs within 1.5 arcsec")
    df.to_csv(out / "ztf_lightcurve.csv", index=False)
    fig, ax = plt.subplots(figsize=(9, 4))
    for i, (fid, name) in enumerate([("zg", "ZTF g"), ("zr", "ZTF r"), ("zi", "ZTF i")]):
        d = df[df["filtercode"] == fid]
        if len(d):
            ax.errorbar(d["mjd"], d["mag"], d["magerr"], fmt="o", ms=3, color=COLORS[i], label=name, elinewidth=0.8)
    ax.invert_yaxis(); ax.set_xlabel("MJD"); ax.set_ylabel("mag"); ax.legend(frameon=False)
    ax.set_title(f"{TARGET} — ZTF light curve")
    fig.tight_layout(); fig.savefig(out / "ztf_lightcurve.png"); plt.close(fig)


@section("WISE / NEOWISE (IRSA)")
def get_neowise(out, coord):
    from astroquery.ipac.irsa import Irsa
    tabs = {}
    for cat in ["allwise_p3as_mep", "neowiser_p1bs_psd"]:
        try:
            t = Irsa.query_region(coord, catalog=cat, spatial="Cone", radius=4 * u.arcsec)
            print(cat, len(t), "rows")
            if len(t):
                t.write(out / f"{cat}.ecsv", overwrite=True)
                tabs[cat] = t
        except Exception as e:
            print(f"  {cat}: {e}")
    if not tabs:
        raise RuntimeError("no multi-epoch WISE photometry")
    fig, axs = plt.subplots(2, 1, figsize=(9, 5.5), sharex=True)
    for ax, band, c in [(axs[0], "w1", COLORS[0]), (axs[1], "w2", COLORS[1])]:
        for cat, t in tabs.items():
            mcol, ecol = f"{band}mpro" + ("_ep" if "allwise" in cat else ""), f"{band}sigmpro" + ("_ep" if "allwise" in cat else "")
            if mcol not in t.colnames:
                continue
            mjd = np.asarray(t["mjd"], float); m = np.ma.filled(t[mcol].astype(float), np.nan)
            e = np.ma.filled(t[ecol].astype(float), np.nan)
            ok = np.isfinite(m)
            ax.errorbar(mjd[ok], m[ok], e[ok], fmt="o", ms=2.5, color=c, alpha=0.35, elinewidth=0.5)
            # per-visit means (visits are ~6 months apart)
            if ok.sum():
                vis = np.round((mjd[ok] - mjd[ok].min()) / 30).astype(int)
                for v in np.unique(vis):
                    s = vis == v
                    ax.plot(mjd[ok][s].mean(), np.nanmedian(m[ok][s]), "D", ms=6, color=c, mec="#191919", mew=0.6)
        ax.invert_yaxis(); ax.set_ylabel(f"{band.upper()} (mag)")
    axs[1].set_xlabel("MJD")
    axs[0].set_title(f"{TARGET} — WISE/NEOWISE single exposures (dots) and visit medians (diamonds)")
    fig.tight_layout(); fig.savefig(out / "wise_neowise_lightcurve.png"); plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(Path(__file__).parent / "data"))
    args = ap.parse_args()
    out = Path(args.out); out.mkdir(parents=True, exist_ok=True)
    coord = get_simbad(out) or resolve_mast(out)
    if coord is None:
        raise SystemExit("Cannot continue without coordinates")
    print("Coordinates:", coord.to_string("hmsdms"))
    get_sed(out, coord)
    gaia = get_gaia(out, coord)
    get_catalog_sed(out, coord, gaia[0] if gaia is not None else None)
    gid = int(gaia["source_id"][0]) if gaia is not None else None
    lcs = get_tess(out, coord, gid)
    if lcs:
        eclipse_analysis(out, lcs)
    get_ztf(out, coord)
    get_neowise(out, coord)
    print("\n=== Summary ===")
    for n, s, m in LOG:
        print(f"{n:25s} {s:7s} {m}")


if __name__ == "__main__":
    main()

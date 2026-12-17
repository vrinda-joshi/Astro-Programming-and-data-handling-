"""Fetch everything the ESO Science Archive holds for PDS 241 and plot it.

* Reduced (Phase 3) products, e.g. FEROS, HARPS, UVES, X-shooter 1D spectra:
  table ivoa.ObsCore -> downloaded and plotted.
* Raw frames from every instrument (FEROS, CRIRES, ...): table dbo.raw -> listed
  in eso_raw_frames.csv; downloaded only with --raw (they are large and need reduction).

Usage:  python eso_archive.py [--out OUTDIR] [--radius ARCSEC] [--raw]
"""
import argparse
import io
import json
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import requests
from astropy.io import fits
from astropy.table import Table

RA, DEC = 107.16162783734, -4.31801323226   # PDS 241 (Gaia DR3 3107524257323390208)
TARGET = "PDS 241"
TAP = "https://archive.eso.org/tap_obs/sync"
FILE = "https://dataportal.eso.org/dataPortal/file/{}"
COLORS = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
plt.rcParams.update({"savefig.dpi": 200, "axes.grid": True, "grid.color": "#e6e6e6", "grid.linewidth": 0.6,
                     "axes.spines.top": False, "axes.spines.right": False, "font.size": 10,
                     "xtick.color": "#666666", "ytick.color": "#666666", "axes.edgecolor": "#999999"})
LINES = {"Hδ": 410.17, "Hγ": 434.05, "He I 4471": 447.15, "Hβ": 486.13, "He I 5876": 587.56,
         "Na D": 589.3, "Hα": 656.28, "He I 6678": 667.82, "O I 7774": 777.4, "Ca II": 866.2}


def tap(query):
    r = requests.post(TAP, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "votable", "QUERY": query},
                      timeout=300)
    r.raise_for_status()
    return Table.read(io.BytesIO(r.content), format="votable")


def query_products(radius):
    t = tap(f"""SELECT * FROM ivoa.ObsCore
                WHERE intersects(s_region, circle('ICRS', {RA}, {DEC}, {radius / 3600})) = 1""")
    print(f"Phase 3 products: {len(t)}")
    return t


def query_raw(radius):
    # box search: some dbo.raw rows have invalid coordinates, which breaks contains()/circle()
    r = radius / 3600
    t = tap(f"""SELECT * FROM dbo.raw
                WHERE ra BETWEEN {RA - r / np.cos(np.radians(DEC))} AND {RA + r / np.cos(np.radians(DEC))}
                AND dec BETWEEN {DEC - r} AND {DEC + r} AND dp_cat = 'SCIENCE'""")
    if len(t):
        sep = np.hypot((np.asarray(t["ra"], float) - RA) * np.cos(np.radians(DEC)), np.asarray(t["dec"], float) - DEC)
        t = t[sep * 3600 <= radius]
    print(f"Raw science frames: {len(t)}")
    return t


def download(dp_id, dest):
    dest.mkdir(parents=True, exist_ok=True)
    for f in dest.glob(f"{dp_id}*"):
        return f
    r = requests.get(FILE.format(dp_id), timeout=600, stream=True)
    r.raise_for_status()
    name = r.headers.get("Content-Disposition", "").split("filename=")[-1].strip('"; ') or f"{dp_id}.fits"
    path = dest / name
    with open(path, "wb") as fh:
        for chunk in r.iter_content(1 << 20):
            fh.write(chunk)
    return path


def read_sdp_spectrum(path):
    """ESO Science Data Product 1D spectrum: one-row binary table with WAVE/FLUX arrays."""
    with fits.open(path) as h:
        hdr = h[0].header
        d = h[1].data
        cols = {c.upper(): c for c in d.columns.names}
        wave = np.asarray(d[cols["WAVE"]]).ravel().astype(float)
        fcol = next(cols[c] for c in ["FLUX", "FLUX_REDUCED", "FLUX_EL"] if c in cols)
        flux = np.asarray(d[fcol]).ravel().astype(float)
        unit = (h[1].columns[cols["WAVE"]].unit or hdr.get("WAVEUNIT", "nm")).strip().lower()
    if unit in ("angstrom", "a", "0.1 nm"):
        wave = wave / 10
    elif unit in ("um", "micron"):
        wave = wave * 1000
    return wave, flux, hdr


def despike(f, k=11, nsig=5):
    """Display-only cleaning: replace isolated spikes (cosmics, order edges) by the running median."""
    from scipy.ndimage import median_filter
    med = median_filter(f, size=k, mode="nearest")
    r = f - med
    mad = 1.4826 * np.nanmedian(np.abs(r - np.nanmedian(r)))
    out = f.copy()
    out[np.abs(r) > nsig * mad] = med[np.abs(r) > nsig * mad]
    return out


def binned(w, f, n=4000):
    """Median-bin a spectrum to about n points (for overview plots)."""
    if len(w) <= n:
        return w, f
    edges = np.linspace(0, len(w), n + 1).astype(int)
    return (np.array([np.nanmedian(w[i:j]) for i, j in zip(edges[:-1], edges[1:])]),
            np.array([np.nanmedian(f[i:j]) for i, j in zip(edges[:-1], edges[1:])]))


ZOOMS = [  # (label, centre nm, half-width nm, lines to mark)
    ("Hδ", 410.17, 4, [410.17]), ("Hγ", 434.05, 4, [434.05]), ("He I 4471 + Mg II 4481", 447.6, 2.0, [447.15, 448.13]),
    ("Hβ", 486.13, 4, [486.13]), ("He I 5876 + Na D", 588.5, 3.5, [587.56, 589.0, 589.6]),
    ("Hα", 656.28, 4, [656.28]), ("He I 6678", 667.82, 1.5, [667.82]), ("O I 7774", 777.4, 1.5, [777.19, 777.42, 777.54]),
    ("Ca II triplet", 857.0, 14, [849.8, 854.2, 866.2]), ("Paδ", 1004.9, 3, [1004.9]),
    ("He I 10830", 1083.2, 2.5, [1083.0]), ("Paγ", 1093.8, 3, [1093.8]), ("Paβ", 1281.8, 4, [1281.8]),
    ("H₂ 1-0 S(1)", 2121.8, 4, [2121.8]), ("Brγ", 2166.1, 5, [2166.1]), ("CO 2-0 bandhead", 2296, 12, [2293.5]),
]


def plot_spectra(out, specs):
    if not specs:
        return
    good = [s for s in specs if (s.get("snr") or 0) >= 10 or s["instrument"] == "KMOS"]
    # ---- overview: X-shooter (flux calibrated) + UVES + CRIRES (relative)
    insts = [i for i in ["XSHOOTER", "UVES", "CRIRES", "KMOS"] if any(s["instrument"] == i for s in good)]
    fig, axs = plt.subplots(len(insts), 1, figsize=(11, 3.0 * len(insts)), squeeze=False)
    for ax, inst in zip(axs[:, 0], insts):
        these = sorted([s for s in good if s["instrument"] == inst], key=lambda s: (s["mjd"], s["wave"].min()))
        epochs = sorted({round(s["mjd"], 1) for s in these})
        allf = []
        for s in these:
            ok = np.isfinite(s["flux"]) & (s["flux"] > 0)
            w, f = binned(s["wave"][ok], despike(s["flux"][ok]))
            y = f * w if inst == "XSHOOTER" else f / np.nanmedian(f)
            ci = epochs.index(round(s["mjd"], 1))
            ax.plot(w, y, lw=0.6, color=COLORS[ci % 8])
            allf.append(y)
        for ci, e in enumerate(epochs):
            ax.plot([], [], color=COLORS[ci % 8], label=f"MJD {e:.1f}")
        allf = np.concatenate(allf)
        lo, hi = np.nanpercentile(allf, [0.5, 99.8])
        if inst == "XSHOOTER":
            ax.set_yscale("log"); ax.set_ylim(lo / 1.5, hi * 1.5)
            ax.set_ylabel(r"$\lambda F_\lambda$ (arb. × nm)")
        else:
            ax.set_ylim(lo - 0.1 * (hi - lo), hi + 0.1 * (hi - lo)); ax.set_ylabel("flux / median")
        ax.set_title(f"{inst}: {len(these)} spectra" + (" (flux calibrated)" if inst == "XSHOOTER" else ""),
                     loc="left", fontsize=10)
        ax.legend(frameon=False, fontsize=7, loc="best")
    axs[-1, 0].set_xlabel("Wavelength (nm)")
    fig.suptitle(f"{TARGET}: ESO archive spectra overview (median-binned, spikes removed for display)", fontsize=10)
    fig.tight_layout(); fig.savefig(out / "eso_spectra_overview.png"); plt.close(fig)

    # ---- line zooms: every spectrum covering each window, local linear continuum
    panels = []
    for lab, c, hw, marks in ZOOMS:
        cov = [s for s in good if s["wave"].min() < c - hw and s["wave"].max() > c + hw]
        cov = [s for s in cov if (np.abs(s["wave"] - c) < hw).sum() > 20]
        if cov:
            panels.append((lab, c, hw, marks, cov))
    nc = 4; nr = int(np.ceil(len(panels) / nc))
    fig, axs = plt.subplots(nr, nc, figsize=(13, 2.9 * nr), squeeze=False)
    names = sorted({s["instrument"] for s in good})
    for ax, (lab, c, hw, marks, cov) in zip(axs.flat, panels):
        ys = []
        for s in sorted(cov, key=lambda s: s["mjd"]):
            m = np.abs(s["wave"] - c) < hw
            w, f = s["wave"][m], despike(s["flux"][m])
            edge = np.abs(w - c) > 0.75 * hw
            if edge.sum() > 4 and np.isfinite(f[edge]).sum() > 4:
                okk = edge & np.isfinite(f)
                cont = np.polyval(np.polyfit(w[okk], f[okk], 1), w)
            else:
                cont = np.nanmedian(f)
            ax.plot(w, f / cont, lw=0.7, color=COLORS[names.index(s["instrument"]) % 8])
            ys.append(f / cont)
        yy_ = np.concatenate(ys); yy_ = yy_[np.isfinite(yy_)]
        lo, hi = np.percentile(yy_, [0.3, 99.9]); pad = 0.12 * (hi - lo)
        ax.set_ylim(lo - pad, hi + pad)
        for l in marks:
            ax.axvline(l, color="#bbbbbb", lw=0.7, ls=":")
        ax.set_title(lab, fontsize=9, loc="left")
        ax.tick_params(labelsize=7)
    for ax in list(axs.flat)[len(panels):]:
        ax.axis("off")
    for i, n in enumerate(names):
        axs.flat[0].plot([], [], color=COLORS[i % 8], label=n)
    fig.legend(*axs.flat[0].get_legend_handles_labels(), loc="upper right", ncol=len(names), frameon=False, fontsize=8)
    fig.suptitle(f"{TARGET}: line profiles (normalised; x = wavelength in nm)", fontsize=10, x=0.3)
    fig.tight_layout(rect=(0, 0, 1, 0.97)); fig.savefig(out / "eso_line_profiles.png"); plt.close(fig)


def plot_vphas(out, prod):
    """1-arcmin cutouts around the target from the VPHAS+ OmegaCAM images, one per filter."""
    from astropy.wcs import WCS
    from astropy.nddata import Cutout2D
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    c = SkyCoord(RA, DEC, unit="deg")
    cuts = {}
    for row in prod:
        if str(row["obs_collection"]).strip() != "VPHASplus" or str(row["dataproduct_type"]).strip() != "image":
            continue
        f = next((out / "phase3").glob(str(row["dp_id"]).strip() + "*"), None)
        if f is None:
            continue
        with fits.open(f) as h:
            filt = str(h[0].header.get("FILTER", h[0].header.get("HIERARCH ESO INS FILT1 NAME", "?"))).split("_")[0]
            if filt in cuts:
                continue
            for ext in h[1:]:
                w = WCS(ext.header)
                x, y = w.world_to_pixel(c)
                ny, nx = ext.shape
                if 150 < x < nx - 150 and 150 < y < ny - 150:
                    cut = Cutout2D(ext.data.astype(float), c, 60 * u.arcsec, wcs=w)
                    cuts[filt] = cut
                    fits.PrimaryHDU(cut.data, header=cut.wcs.to_header()).writeto(
                        out / f"vphas_cutout_{filt}.fits", overwrite=True)
                    break
    if not cuts:
        return
    order = [f for f in ["u", "g", "r", "i", "NB-659", "NB"] if f in cuts] + \
        [f for f in cuts if f not in ["u", "g", "r", "i", "NB-659", "NB"]]
    fig, axs = plt.subplots(1, len(order), figsize=(3.1 * len(order), 3.4), squeeze=False)
    for ax, flt in zip(axs[0], order):
        d = cuts[flt].data
        lo, hi = np.nanpercentile(d, [5, 99.7])
        ax.imshow(np.arcsinh((d - lo) / (hi - lo) * 10), origin="lower", cmap="gray_r",
                  extent=[30, -30, -30, 30])
        ax.plot(0, 0, marker="+", ms=14, mew=0.8, color=COLORS[7])
        ax.set_title({"NB-659": "Hα (NB-659)", "NB": "Hα"}.get(flt, flt), fontsize=10)
        ax.set_xlabel("ΔRA (″)", fontsize=8); ax.tick_params(labelsize=7)
    axs[0, 0].set_ylabel("ΔDec (″)", fontsize=8)
    fig.suptitle(f"{TARGET}: VPHAS+ (VST/OmegaCAM) 1′ cutouts, N up, E left; + marks the Gaia position", fontsize=10)
    fig.tight_layout(); fig.savefig(out / "vphas_cutouts.png"); plt.close(fig)


def plot_kmos(out, prod):
    """KMOS K-band mosaic cube: continuum image, Brγ and H2 line maps, spectrum at the target."""
    from astropy.wcs import WCS
    from astropy.coordinates import SkyCoord
    rows = [r for r in prod if str(r["instrument_name"]).strip() == "KMOS"]
    if not rows:
        return None
    f = next((out / "phase3").glob(str(rows[0]["dp_id"]).strip() + "*"), None)
    if f is None:
        return None
    with fits.open(f, memmap=True) as h:
        hdr = h[1].header
        cube = h[1].data
        nz = cube.shape[0]
        wave = (hdr["CRVAL3"] + hdr["CD3_3"] * (np.arange(nz) + 1 - hdr["CRPIX3"])) * 1000  # nm
        w2 = WCS(hdr).celestial
        def band(lo, hi):
            m = (wave > lo) & (wave < hi)
            return np.nanmedian(cube[m], axis=0)
        cont = band(2190, 2280)
        def linemap(c, hw=0.6):
            on = band(c - hw, c + hw)
            off = 0.5 * (band(c - 4 * hw, c - 2 * hw) + band(c + 2 * hw, c + 4 * hw))
            return on - off
        brg, h2 = linemap(2166.1), linemap(2121.8)
        x0, y0 = w2.world_to_pixel(SkyCoord(RA, DEC, unit="deg"))
        yy, xx = np.indices(cont.shape)
        # the KMOS mosaic WCS can be off by a few arcsec: take the brightest K continuum source within 8"
        # of the Gaia position as the target (2MASS K = 9.9: by far the brightest K source here)
        pixs = abs(hdr.get("CD1_1", hdr.get("CDELT1"))) * 3600
        gx, gy = float(x0), float(y0)
        from scipy.ndimage import median_filter
        sm = median_filter(np.nan_to_num(cont), size=3)
        near = np.hypot(xx - gx, yy - gy) < 8 / pixs
        k = np.nanargmax(np.where(near, sm, -np.inf)); y0, x0 = np.unravel_index(k, cont.shape)
        offset = (float((gx - x0) * pixs), float((y0 - gy) * pixs))   # (dRA E+, dDec N+) of Gaia pos. vs peak
        print(f"  KMOS: K peak is {np.hypot(*offset):.1f}\" from the Gaia position (WCS offset); using the peak")
        ap = np.hypot(xx - x0, yy - y0) <= 1.0 / pixs
        spec = np.nansum(cube[:, ap], axis=1)
    Table([wave, spec], names=["wave_nm", "flux"]).write(out / "kmos_target_spectrum.ecsv", overwrite=True)
    pix = abs(hdr.get("CD1_1", hdr.get("CDELT1"))) * 3600
    ny, nx = cont.shape
    ext = [(x0 + 0.5) * pix, (x0 - nx + 0.5) * pix, (-y0 - 0.5) * pix, (ny - y0 - 0.5) * pix]
    fig = plt.figure(figsize=(13, 7.5))
    gs = fig.add_gridspec(2, 3, height_ratios=[1.4, 1])
    for i, (img, lab, cm) in enumerate([(cont, "K continuum (2.19–2.28 µm)", "gray_r"),
                                         (brg, "Brγ 2.166 µm − continuum", "RdBu_r"),
                                         (h2, "H₂ 1-0 S(1) 2.122 µm − continuum", "RdBu_r")]):
        ax = fig.add_subplot(gs[0, i])
        if cm == "gray_r":
            lo, hi = np.nanpercentile(img, [5, 99.8])
            ax.imshow(np.arcsinh((img - lo) / (hi - lo) * 10), origin="lower", cmap=cm, extent=ext)
        else:
            v = np.nanpercentile(np.abs(img), 99.5)
            ax.imshow(img, origin="lower", cmap=cm, vmin=-v, vmax=v, extent=ext)
        ax.add_patch(plt.Circle((0, 0), 1.0, fill=False, color=COLORS[1], lw=1))
        ax.plot(-offset[0], offset[1], "+", ms=10, mew=0.8, color=COLORS[0])
        ax.set_title(lab, fontsize=9); ax.set_xlabel("ΔRA (″)", fontsize=8); ax.tick_params(labelsize=7)
    ax = fig.add_subplot(gs[1, :])
    ok = np.isfinite(spec) & (spec != 0)
    ax.plot(wave[ok], despike(spec[ok]), lw=0.6, color=COLORS[0])
    for n, l in [("H₂ 1-0 S(1)", 2121.8), ("Brγ", 2166.1), ("He I", 2058.7), ("CO 2-0", 2293.5), ("Na I", 2207)]:
        ax.axvline(l, color="#bbbbbb", lw=0.7, ls=":")
        ax.text(l, 1, n, transform=ax.get_xaxis_transform(), rotation=90, va="top", ha="right", fontsize=7,
                color="#666666")
    lo, hi = np.nanpercentile(spec[ok], [0.5, 99.9]); ax.set_ylim(lo - 0.1 * (hi - lo), hi + 0.15 * (hi - lo))
    ax.set_xlabel("Wavelength (nm)"); ax.set_ylabel(r"$F_\lambda$ (erg s$^{-1}$ cm$^{-2}$ Å$^{-1}$)")
    ax.set_title(f"spectrum of the target (r = 1″ aperture, orange circle; blue + = Gaia position through the cube's WCS, "
                 f"{np.hypot(*offset):.1f}″ away)", fontsize=9, loc="left")
    fig.suptitle(f"{TARGET}: VLT/KMOS K-band mosaic cube", fontsize=10)
    fig.tight_layout(); fig.savefig(out / "kmos_cube.png"); plt.close(fig)
    (out / "kmos_wcs_offset.json").write_text(json.dumps({"gaia_minus_peak_arcsec_dRA_dDec": offset}))
    return dict(wave=wave[ok], flux=spec[ok])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(Path(__file__).parent / "data" / "eso"))
    ap.add_argument("--radius", type=float, default=5.0, help="search radius, arcsec")
    ap.add_argument("--raw", action="store_true", help="also download raw frames")
    a = ap.parse_args()
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)

    prod = query_products(a.radius)
    if len(prod):
        keep = [c for c in ["obs_collection", "instrument_name", "dataproduct_type", "dp_id", "obs_id",
                            "target_name", "t_min", "t_exptime", "em_min", "em_max", "em_res_power", "snr",
                            "obs_release_date", "access_url", "s_ra", "s_dec"] if c in prod.colnames]
        prod[keep].write(out / "eso_phase3_products.csv", format="ascii.csv", overwrite=True)
        print(prod[[c for c in ["instrument_name", "dataproduct_type", "obs_collection", "t_min", "snr"]
                    if c in prod.colnames]])
    raw = query_raw(a.radius)
    if len(raw):
        keep = [c for c in ["instrument", "dp_id", "date_obs", "mjd_obs", "exposure", "object", "target",
                            "prog_id", "dp_tech", "dp_type", "release_date", "ra", "dec", "filter_path",
                            "ins_mode"] if c in raw.colnames]
        raw[keep].write(out / "eso_raw_frames.csv", format="ascii.csv", overwrite=True)
        from collections import Counter
        print("Raw frames per instrument:", dict(Counter(str(x) for x in raw["instrument"])))

    specs, failed = [], []
    for row in prod:
        if str(row["dataproduct_type"]).strip() != "spectrum":
            continue
        try:
            p = download(str(row["dp_id"]).strip(), out / "phase3")
            w, f, hdr = read_sdp_spectrum(p)
            snr = row["snr"] if "snr" in prod.colnames and not np.ma.is_masked(row["snr"]) else None
            specs.append(dict(instrument=str(row["instrument_name"]).strip(), mjd=float(row["t_min"]),
                              wave=w, flux=f, file=p.name, snr=None if snr is None else float(snr)))
            Table([w, f], names=["wave_nm", "flux"]).write(
                out / f"spec_{specs[-1]['instrument']}_{specs[-1]['mjd']:.4f}.ecsv", overwrite=True)
        except Exception as e:
            failed.append((str(row["dp_id"]), f"{type(e).__name__}: {e}"))
    print(f"Downloaded and read {len(specs)} spectra; {len(failed)} failed")

    # images and cubes. ALMA products live in the ALMA archive (not dataportal.eso.org): listed, not fetched.
    # ELT-GSC is an all-sky guide-star catalogue tile, not an observation of the target: skipped.
    skipped = []
    for row in prod:
        coll = str(row["obs_collection"]).strip()
        if coll in ("ALMA", "ELT-GSC") or str(row["dp_id"]).startswith("uid://"):
            skipped.append((coll, str(row["dp_id"]).strip())); continue
        if str(row["dataproduct_type"]).strip() in ("image", "cube"):
            try:
                download(str(row["dp_id"]).strip(), out / "phase3")
            except Exception as e:
                failed.append((str(row["dp_id"]), str(e)))
    for name, fn in [("VPHAS+ cutouts", plot_vphas), ("KMOS cube", plot_kmos)]:
        try:
            r = fn(out, prod)
            if fn is plot_kmos and r is not None:
                specs.append(dict(instrument="KMOS", mjd=float([x for x in prod if str(x["instrument_name"]).strip()
                                                               == "KMOS"][0]["t_min"]), snr=None, file="", **r))
        except Exception as e:
            import traceback; traceback.print_exc(); failed.append((name, f"{type(e).__name__}: {e}"))
    try:
        plot_spectra(out, specs)
    except Exception as e:
        import traceback; traceback.print_exc(); failed.append(("spectra plots", str(e)))
    for x in failed:
        print("  FAILED", x)

    if a.raw and len(raw):
        for row in raw:
            try:
                download(str(row["dp_id"]).strip(), out / "raw" / str(row["instrument"]).strip())
            except Exception as e:
                failed.append((str(row["dp_id"]), str(e)))

    summary = dict(n_phase3=len(prod), n_raw=len(raw), n_spectra_plotted=len(specs), not_downloaded=skipped,
                   spectra=[dict(instrument=s["instrument"], mjd=s["mjd"], file=s["file"],
                                 wave_range_nm=[float(np.nanmin(s["wave"])), float(np.nanmax(s["wave"]))])
                            for s in specs], failed=failed)
    (out / "eso_summary.json").write_text(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()

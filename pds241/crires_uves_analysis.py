"""Single-instrument analysis of the ESO CRIRES+ and UVES spectra of PDS 241.

Run eso_archive.py first (it downloads the files into data/eso/phase3).

CRIRES+ (Y1029, R~86 000; two nights, 2023-01-29 and 2023-02-26):
  * wavelength zero-point check between nights from telluric H2O lines (topocentric frame)
  * velocity shift of He I 10830 between nights (barycentric frame)
  * Pa gamma / Pa delta profiles
UVES (blue arm, R~49 600; one night, 2022-11-06):
  * He I / He II / metal line atlas, equivalent widths, log W' = log EW(He I 4471)/EW(He II 4542)
  * rotational-profile fit of He II 4686 (velocity, v sin i; rough)
Orbital phases use the TESS eclipse ephemeris in data/eclipse_ephemeris.json.

Usage: python crires_uves_analysis.py
"""
import glob
import json
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from astropy.io import fits
from astropy.table import Table
from astropy.time import Time
from astropy.coordinates import SkyCoord, EarthLocation
import astropy.units as u
from scipy.ndimage import uniform_filter1d
from scipy.optimize import curve_fit

HERE = Path(__file__).parent
ESO = HERE / "data" / "eso"
OUT = ESO
CK = 2.99792458e5
TARGET = "PDS 241"
STAR = SkyCoord(107.16162783734, -4.31801323226, unit="deg")
PARANAL = EarthLocation.from_geodetic(-70.4045 * u.deg, -24.6272 * u.deg, 2635 * u.m)
COLORS = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
plt.rcParams.update({"savefig.dpi": 200, "axes.grid": True, "grid.color": "#e6e6e6", "grid.linewidth": 0.6,
                     "axes.spines.top": False, "axes.spines.right": False, "font.size": 9,
                     "xtick.color": "#666666", "ytick.color": "#666666", "axes.edgecolor": "#999999"})
EPH = json.loads((HERE / "data" / "eclipse_ephemeris.json").read_text())


def time_info(hdr):
    t = Time(hdr["MJD-OBS"] + hdr["EXPTIME"] / 2 / 86400, format="mjd", scale="utc", location=PARANAL)
    bjd = (t.tdb + t.light_travel_time(STAR)).jd
    berv = STAR.radial_velocity_correction(obstime=t).to(u.km / u.s).value
    phase = ((bjd - 2457000 - EPH["T0_btjd"]) / EPH["period_d"]) % 1
    return dict(mjd_mid=t.mjd, bjd=bjd, berv=berv, phase=phase)


def chi2_shift(grid, prof, tmpl, win, rng=30):
    shifts = np.arange(-rng, rng + 0.01, 0.25)
    chi = np.array([np.nanmean((prof - np.interp(grid - s, grid, tmpl))[win] ** 2) for s in shifts])
    k = int(np.nanargmin(chi))
    if 0 < k < len(chi) - 1:
        a, b, _ = np.polyfit(shifts[k - 1:k + 2], chi[k - 1:k + 2], 2)
        return -b / (2 * a)
    return shifts[k]


# ===================================================================== CRIRES+
def crires():
    rows = [r for r in Table.read(ESO / "eso_phase3_products.csv") if str(r["instrument_name"]) == "CRIRES"]
    spec = []
    for r in rows:
        f = glob.glob(str(ESO / "phase3" / (str(r["dp_id"]) + "*")))[0]
        with fits.open(f) as h:
            hd, d = h[0].header, h[1].data
            ti = time_info(hd)
            spec.append(dict(dp=str(r["dp_id"]), snr=float(r["snr"]), date=hd["DATE-OBS"][:10], **ti,
                             w=d["WAVE"][0], f=d["FLUX"][0], q=d["QUAL"][0], o=d["ORDER"][0], de=d["DETEC"][0]))
    spec.sort(key=lambda s: s["mjd_mid"])
    nights = sorted({s["date"] for s in spec})
    res = {"nights": {n: dict(n_spectra=sum(s["date"] == n for s in spec),
                              phase=[round(s["phase"], 3) for s in spec if s["date"] == n],
                              berv_kms=round(float(np.mean([s["berv"] for s in spec if s["date"] == n])), 2))
                      for n in nights}}

    def segment(s, lo, hi):
        """The (order, detector) segment fully covering lo..hi."""
        for oo in np.unique(s["o"]):
            for dd in np.unique(s["de"]):
                m = (s["o"] == oo) & (s["de"] == dd)
                if s["w"][m].min() < lo and s["w"][m].max() > hi:
                    return m & (s["q"] == 0)
        return None

    # --- 1. telluric zero point: H2O-rich segment 973-979 nm, topocentric frame
    lo, hi = 973.2, 978.9
    grid = np.linspace(lo + 0.1, hi - 0.1, 6000)
    tel = {}
    for s in spec:
        m = segment(s, lo, hi)
        ff = np.interp(grid, s["w"][m], s["f"][m]); ff = ff / np.nanpercentile(ff, 90)
        tel[s["dp"]] = ff
    vgrid = (grid - grid.mean()) / grid.mean() * CK
    ref = np.nanmean([tel[s["dp"]] for s in spec if s["date"] == nights[1]], axis=0)
    win = np.ones_like(vgrid, bool)
    # shift in km/s via resampling to a velocity grid
    tz = [chi2_shift(vgrid, tel[s["dp"]], ref, win, rng=5) for s in spec]
    n1 = [t for t, s in zip(tz, spec) if s["date"] == nights[0]]
    res["telluric_zero_point_kms"] = dict(night1_minus_night2=round(float(np.mean(n1)), 3),
                                          per_spectrum=[round(float(x), 3) for x in tz])

    # --- 2. He I 10830 (vacuum 1083.33 nm), barycentric frame
    lam = 1083.33
    vg = np.arange(-300, 250, 0.5)
    he = {}
    for s in spec:
        m = segment(s, lam - 0.8, lam + 0.45)
        m &= np.abs(s["w"] - lam) < 2.5
        v = (s["w"][m] - lam) / lam * CK + s["berv"]
        ff = s["f"][m]; ff = ff / np.median(ff[(v > -300) & (v < 0)])
        he[s["dp"]] = np.interp(vg, v, ff, left=np.nan, right=np.nan)
    trough = (vg > 20) & (vg < 100)
    tm2 = np.nanmean([he[s["dp"]] for s in spec if s["date"] == nights[1]], axis=0)
    tm1 = np.nanmean([he[s["dp"]] for s in spec if s["date"] == nights[0]], axis=0)
    per = [chi2_shift(vg, he[s["dp"]], tm2, trough) for s in spec]
    sc = np.std([p for p, s in zip(per, spec) if s["date"] == nights[0]], ddof=1)
    dv = chi2_shift(vg, tm1, tm2, trough)
    cen = {n: float(np.nansum(vg[trough] * (1 - t[trough])) / np.nansum(1 - t[trough]))
           for n, t in zip(nights, [tm1, tm2])}
    res["HeI_10830"] = dict(dv_night1_minus_night2_kms=round(float(dv), 2),
                            scatter_single_spectra_kms=round(float(sc), 2),
                            trough_centroid_bary_kms={k: round(v, 1) for k, v in cen.items()},
                            per_spectrum_shift_kms=[round(float(x), 2) for x in per])

    # --- 3. Pa delta (vacuum 1005.21 nm): shallow broad dip; shift between nights on a smoothed profile
    l0 = 1005.21; vg2 = np.arange(-600, 560, 2.0); pd = {}
    for s in spec:
        m = segment(s, l0 - 0.4, l0 + 1.7)
        if m is None:
            continue
        m &= np.isfinite(s["f"]) & (np.abs(s["w"] - l0) < 2.5)
        v = (s["w"][m] - l0) / l0 * CK + s["berv"]
        ff = s["f"][m] / np.nanmedian(s["f"][m][(v > -500) & (v < -100)])
        pd[s["dp"]] = (s["date"], uniform_filter1d(np.interp(vg2, v, ff, left=np.nan, right=np.nan), 15))
    if len({x[0] for x in pd.values()}) == 2:
        p1 = np.nanmean([x[1] for x in pd.values() if x[0] == nights[0]], axis=0)
        p2 = np.nanmean([x[1] for x in pd.values() if x[0] == nights[1]], axis=0)
        w_ = (vg2 > -150) & (vg2 < 450)
        dvp = chi2_shift(vg2, p1, p2, w_, rng=80)
        # error from the scatter of single night-1 spectra against the night-2 mean
        per1 = [chi2_shift(vg2, x[1], p2, w_, rng=80) for x in pd.values() if x[0] == nights[0]]
        res["Pa_delta"] = dict(dv_night1_minus_night2_kms=round(float(dvp), 1),
                               single_spectrum_scatter_kms=round(float(np.std(per1, ddof=1)), 1),
                               dv_err_kms=round(float(np.std(per1, ddof=1) * np.sqrt(1 / len(per1) +
                                   1 / sum(x[0] == nights[1] for x in pd.values()))), 1),
                               depth=round(float(1 - np.nanmin(uniform_filter1d(p2, 25)[w_])), 3),
                               note="shallow (~5%) broad feature; partly filled in; treat as tentative")

    # --- figure
    fig, axs = plt.subplots(1, 3, figsize=(13, 3.8))
    for j, (n, tmpl) in enumerate(zip(nights, [tm1, tm2])):
        ph = res["nights"][n]["phase"]
        axs[0].plot(vg, tmpl, lw=0.9, color=COLORS[j], label=f"{n} (phase {min(ph):.2f}–{max(ph):.2f})")
    axs[0].set_xlim(-250, 220); axs[0].set_ylim(-0.25, 1.4)
    axs[0].set_xlabel("barycentric velocity (km s⁻¹)"); axs[0].set_ylabel("normalised flux")
    axs[0].set_title(f"He I 10830: Δv(N1−N2) = {dv:+.1f} km/s (scatter {sc:.1f})", loc="left")
    axs[0].legend(frameon=False, fontsize=7, loc="lower left")
    for ax, (name, l0, hw) in zip(axs[1:], [("Paγ", 1094.11, 4.0), ("Paδ", 1005.21, 4.0)]):
        for j, n in enumerate(nights):
            s0 = [s for s in spec if s["date"] == n][0]   # segments as in the first spectrum of the night
            for oo in np.unique(s0["o"]):
                for dd in np.unique(s0["de"]):
                    acc = []
                    for s in [s for s in spec if s["date"] == n]:
                        m = (s["o"] == oo) & (s["de"] == dd) & (s["q"] == 0) & (np.abs(s["w"] - l0) < hw) \
                            & np.isfinite(s["f"])
                        if m.sum() < 200:
                            continue
                        v = (s["w"][m] - l0) / l0 * CK + s["berv"]
                        acc.append((v, s["f"][m] / np.nanmedian(s["f"][m])))
                    if not acc:
                        continue
                    vref = acc[0][0]
                    fm = np.nanmean([np.interp(vref, v, f_) for v, f_ in acc], axis=0)
                    ax.plot(vref, uniform_filter1d(fm, 7), lw=0.6, color=COLORS[j])
        ax.set_xlim(-hw / l0 * CK, hw / l0 * CK); ax.set_ylim(0.7, 1.25)
        ax.axvline(0, color="#999999", lw=0.5)
        ax.set_xlabel("barycentric velocity (km s⁻¹)")
        if name == "Paδ" and "Pa_delta" in res:
            r_ = res["Pa_delta"]
            ax.set_title(f"Paδ: weak dip, Δv(N1−N2) = {r_['dv_night1_minus_night2_kms']:+.0f} ± "
                         f"{r_['dv_err_kms']:.0f} km/s", loc="left")
        else:
            ax.set_title(f"{name}: weak, mostly filled in; telluric lines", loc="left")
    fig.suptitle(f"{TARGET}: CRIRES+ Y1029, night 1 = {nights[0]}, night 2 = {nights[1]}", fontsize=10)
    fig.tight_layout(); fig.savefig(OUT / "crires_HeI10830_Paschen.png"); plt.close(fig)
    return res


# ===================================================================== UVES
UV_LINES = [("He I 4009", 400.926), ("He I 4026", 402.619), ("Si IV 4089", 408.886), ("Si IV 4116", 411.610),
            ("Si II 4128/30", 412.807), ("He I 4144", 414.376), ("He II 4200", 419.99), ("C II 4267", 426.726),
            ("He I 4388", 438.793), ("He I 4471", 447.148), ("Mg II 4481", 448.123), ("He II 4542", 454.16),
            ("Si III 4553", 455.262), ("Si III 4568", 456.784), ("O II/C III 4650", 464.913), ("He II 4686", 468.568),
            ("He I 4713", 471.315), ("He I 4922", 492.193)]


def uves():
    t = Table.read(sorted(ESO.glob("spec_UVES_*.ecsv"))[0])  # the 373-500 nm setting
    w, f = np.asarray(t["wave_nm"]), np.asarray(t["flux"])
    rows = [r for r in Table.read(ESO / "eso_phase3_products.csv") if str(r["instrument_name"]) == "UVES"]
    infos = []
    for r in rows:
        with fits.open(glob.glob(str(ESO / "phase3" / (str(r["dp_id"]) + "*")))[0]) as h:
            infos.append(dict(dp=str(r["dp_id"]), wmin=h[0].header["WAVELMIN"], wmax=h[0].header["WAVELMAX"],
                              snr=h[0].header.get("SNR"), R=h[0].header.get("SPEC_RES"), **time_info(h[0].header)))
    berv = float(np.mean([i["berv"] for i in infos]))
    res = dict(epochs=[{k: (round(v, 4) if isinstance(v, float) else v) for k, v in i.items()} for i in infos])

    def norm(l, vmax=900, vcont=550):
        m = np.abs(w - l) < l * vmax / CK
        v = (w[m] - l) / l * CK; fl = f[m]
        e = np.abs(v) > vcont
        p = np.polyfit(v[e], fl[e], 1)
        return v, w[m], fl / np.polyval(p, v), np.std((fl / np.polyval(p, v))[e])

    # equivalent widths (Å): integrate |v - 60| < 450 km/s (300 for narrow metal lines)
    # lines whose local continuum sits in a strong neighbour's wing: EW not measurable this way
    BLENDED = {"Si IV 4089": "in Hδ wing", "Si IV 4116": "in Hδ wing", "Mg II 4481": "in He I 4471 wing"}
    ews = {}
    for n, l in UV_LINES:
        if n in BLENDED:
            ews[n] = (None, BLENDED[n]); continue
        v, ww, fn, rms = norm(l)
        s = np.abs(v - 60) < (300 if n.split()[0] in ("Si", "Mg", "C", "O") else 450)
        W = np.trapezoid(1 - fn[s], ww[s]) * 10
        dl = np.mean(np.diff(ww)) * 10
        err = np.hypot(rms * dl * np.sqrt(s.sum()), 0.01 * (ww[s].max() - ww[s].min()) * 10)
        ews[n] = (round(float(W), 3), round(float(err), 3))
    W1, e1 = ews["He I 4471"]; W2, e2 = ews["He II 4542"]
    res["equivalent_widths_A"] = ews
    res["logWprime_4471_4542"] = (round(float(np.log10(W1 / W2)), 2),
                                  round(float(np.hypot(e1 / W1, e2 / W2) / np.log(10)), 2))

    # rotational-profile fit to He II 4686 (least Stark-broadened strong line)
    eps = 0.6
    def rot(v, v0, vs):
        x = (v - v0) / vs; g = np.zeros_like(x); m = np.abs(x) < 1
        g[m] = 2 * (1 - eps) * np.sqrt(1 - x[m] ** 2) + np.pi * eps / 2 * (1 - x[m] ** 2)
        return g / (2 * (1 - eps) + np.pi * eps / 2)
    def model(v, c0, c1, A, v0, vs):
        return (c0 + c1 * v / 1000) * (1 - A * rot(v, v0, vs))
    v, ww, fn, rms = norm(468.568)
    edges = np.arange(-850, 851, 10); vb = 0.5 * (edges[1:] + edges[:-1])
    fb = np.array([np.nanmedian(fn[(v >= a) & (v < b)]) for a, b in zip(edges[:-1], edges[1:])])
    p, cv = curve_fit(model, vb, fb, p0=[1, 0, 0.08, 60, 300], sigma=np.full_like(fb, rms / np.sqrt(len(v) / len(vb))),
                      absolute_sigma=False, bounds=([0.9, -1, 0, -300, 50], [1.1, 1, 0.5, 400, 700]))
    e = np.sqrt(np.diag(cv))
    res["HeII_4686_rotfit"] = dict(v_topo_kms=round(p[3], 1), v_bary_kms=round(p[3] + berv, 1),
                                   v_err_kms=round(e[3], 1), vsini_kms=round(p[4], 0), vsini_err_kms=round(e[4], 0),
                                   note="statistical errors only; continuum placement and line blending dominate")
    # Ca II K interstellar
    v, ww, fn, _ = norm(393.3663, vmax=200, vcont=60)
    k = np.argmin(np.where(np.abs(v - 20) < 50, fn, np.inf))
    res["CaII_K_interstellar"] = dict(v_bary_kms=round(float(v[k] + berv), 1), depth=round(float(1 - fn[k]), 2))

    # --- line atlas figure
    nc = 6; nr = int(np.ceil(len(UV_LINES) / nc))
    fig, axs = plt.subplots(nr, nc, figsize=(15, 2.5 * nr), squeeze=False)
    for ax, (n, l) in zip(axs.flat, UV_LINES):
        v, ww, fn, _ = norm(l)
        ax.plot(v + berv, fn, lw=0.3, color="#cccccc")
        ax.plot(v + berv, uniform_filter1d(fn, 41), lw=1.0, color=COLORS[1] if "II 4" in n and "He" in n else COLORS[0])
        W, err = ews[n]
        ax.set_title(f"{n}   " + (f"EW {W:.2f}±{err:.2f} Å" if W is not None else f"EW n/a ({err})"),
                     fontsize=8, loc="left")
        ax.set_xlim(-700, 800); ax.set_ylim(0.85, 1.08); ax.tick_params(labelsize=7)
        ax.axvline(res["HeII_4686_rotfit"]["v_bary_kms"], color="#999999", lw=0.6, ls=":")
    for ax in list(axs.flat)[len(UV_LINES):]:
        ax.axis("off")
    ph = np.mean([i["phase"] for i in infos])
    fig.suptitle(f"{TARGET}: UVES 2022-11-06 (orbital phase {ph:.2f}), barycentric velocity (km s⁻¹); orange = He II; "
                 f"dotted = He II 4686 fit velocity.  log W′(4471/4542) = {res['logWprime_4471_4542'][0]:.2f} ± "
                 f"{res['logWprime_4471_4542'][1]:.2f}", fontsize=9)
    fig.tight_layout(rect=(0, 0, 1, 0.96)); fig.savefig(OUT / "uves_line_atlas.png"); plt.close(fig)
    return res


if __name__ == "__main__":
    out = {"CRIRES+": crires(), "UVES": uves()}
    (OUT / "crires_uves_results.json").write_text(json.dumps(out, indent=1, default=float))
    print(json.dumps(out, indent=1, default=float))

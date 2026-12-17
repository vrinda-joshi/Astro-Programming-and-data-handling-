# PDS 241: all available archival data

`fetch_and_plot.py` downloads every public dataset we could find for PDS 241 (= RAFGL 5223,
TIC 168627773, Gaia DR3 3107524257323390208; RA 107.16163°, Dec −4.31801°) and plots it.
Outputs go to `data/`.

```
pip install astropy astroquery matplotlib requests pandas
python fetch_and_plot.py
```

Each archive is queried on its own. If one fails, it is reported in the summary at the end and the others still run.

## What is in `data/`

| Plot | Data | Source |
|---|---|---|
| `sed.png` | `sed_catalogs.ecsv`, `irsa_*.ecsv` | Gaia DR3, DENIS, 2MASS, AllWISE, unWISE, Spitzer SEIP, MSX, AKARI IRC/FIS, IRAS PSC |
| `tess_lightcurves.png` | `tess_s*_*.ecsv`, `tess_summary.json` | TESS sectors 7, 33, 87 (QLP raw SAP flux) |
| `tess_pipelines_comparison.png` | | QLP, TESS-YSO, TGLC, eleanor-lite |
| `tess_phase_folded.png`, `eclipse_o_minus_c.png` | `eclipse_ephemeris.json`, `eclipse_times.ecsv` | eclipse timing from QLP |
| `tess_periodogram.png` | | Lomb-Scargle per sector |
| `wise_neowise_lightcurve.png` | `allwise_p3as_mep.ecsv`, `neowiser_p1bs_psd.ecsv` | AllWISE + NEOWISE single exposures, 2010–2024 |
| — | `gaia_dr3_summary.json`, `gaia_dr3_source.ecsv` | Gaia DR3 astrometry and astrophysical parameters |

## Notes on the data

* **It is an eclipsing binary.** TESS shows primary eclipses with P = 3.55911 d. The secondary eclipse
  sits at phase ≈ 0.69, not 0.5, so the orbit is eccentric. The secondary's phase drifts
  (0.691 → 0.686 → 0.670 from 2019 to 2025), and the primary O−C shows ±10 min offsets between
  sectors. Both are consistent with apsidal motion, but this has not been modelled.
* Eclipse depths differ between sectors (primary 7.5 %, 10 %, 15 % in sectors 7, 33, 87) and between pipelines.
  This is mostly cadence smearing (30, 10, 3 min) and different apertures and dilution corrections. Do not read it as a
  physical change without checking.
* TIC lists a brighter entry, TIC 10000457477, 0.2″ away with no Gaia ID. It is probably a duplicate entry, and its light curves are excluded.
* Gaia DR3: G = 12.03, BP−RP = 1.06, parallax 0.168 ± 0.022 mas (≈ 4–6 kpc), GSP-Phot Teff ≈ 17 000 K,
  A_G ≈ 2.5. Gaia published no epoch photometry, XP spectrum or RVS spectrum for this source.
* SED: there is a large mid/far-IR excess. The IRAS, AKARI-FIS and MSX beams are much larger than the
  2MASS/WISE PSF, and AllWISE flags W2–W4 for halo contamination, so the long-wavelength fluxes may include
  surrounding nebulosity. unWISE flags both its bands as bad for this bright source (open symbols).
* ZTF has no detections within 1.5″.
* SIMBAD and VizieR (CDS) returned "page unavailable" when this was run. The script falls back to
  the MAST name resolver. Re-running later also adds `sed_vizier.png` (every VizieR photometric point).

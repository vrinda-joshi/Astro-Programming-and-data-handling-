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
| `gaia_dr4_variability.png` | `gaia_dr4_epoch_g.ecsv`, `gaia_dr4_epoch_rv.ecsv`, `gaia_dr4_tables.json` | Gaia DR4 (run `python gaia_dr4.py`) |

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

## Gaia DR4

Same source ID as in DR3. Position at epoch J2017.5 (ICRS): RA 107.1616222532° ± 0.020 mas,
Dec −4.3180125099° ± 0.018 mas (07:08:38.78934 −04:19:04.8450).

| | DR3 (J2016.0) | DR4 (J2017.5) |
|---|---|---|
| parallax (mas) | 0.168 ± 0.022 | 0.068 ± 0.030 |
| pmRA (mas/yr) | −1.147 ± 0.022 | −1.180 ± 0.013 |
| pmDec (mas/yr) | 0.114 ± 0.020 | 0.703 ± 0.011 |
| RUWE | 1.38 | 2.78 |
| G (mag) | 12.026 | 12.043 |

* **The DR4 parallax and proper motion are not reliable.** RUWE = 2.78 means a single-star model fits badly,
  and pmDec moved by about 25σ between releases. An unmodelled companion could do this; DR4 publishes no orbit for
  the source. The position itself changed by only about 2 mas, most of it real motion between epochs.
* **Variability:** flagged `VARIABLE`. The dips in the 81 G transits (2014–2020) fall on the TESS eclipse phases. There is also
  a slow change of about 0.05 mag, faintest in 2016–2017 and brightening to the end of 2019.
* Gaia's own classifier did not recognise it as an eclipsing binary (top class "other", 0.29) and it is not in
  `vari_eclipsing_binary`.
* The epoch radial velocities scatter from −713 to +808 km/s, about half of them flagged invalid. Do not use them for an orbit.
* **G, BP and RP light curves:** `gaia_dr4_photometry.ipynb` downloads and plots all three bands. `EPOCH_PHOTOMETRY` gives a server
  error with `DATA_STRUCTURE=DATAMODEL_STANDARD` but works with `DATAMODEL_GAIA`. `gaia_dr4.py` uses only the CCD-level G data.
* **Astrometric orbit:** `gaia_dr4_astrometric_orbit.ipynb` fits the epoch astrometry and draws the on-sky plot of A&A 674, A34, Fig. 43.
  It recovers the published orbit of that paper's star (P = 536.4 d, published 536.6 d). For PDS 241 there is a real extra motion of about
  ±0.5 mas, but any period above about 4 years fits, and a light centre shifting with the slow brightness change fits as well.
  No orbit is established.
  Residual tests (`gaia_dr4_residual_tests.png`): the motion is smooth in time and fixed on the sky, not an effect of the scan direction.
  It follows the slow brightness change (about 0.38 mas north per 1 % brighter), but random smooth curves fit as well 9–16 % of the time.
  The light centre does not follow the brightness during eclipses.
* **Images:** `gaia_dr4_images.ipynb` compares the Gaia residual image and raw epoch images with eight normal stars. PDS 241 is stretched
  north-south, the same direction as the extra motion, so it is not a single point of light. A blended second source about 45 mas away with
  about 15 % of the light would fit, but that is a model: the two sources are not seen separately.
* **Radial velocity curve:** `gaia_dr4_radial_velocity.ipynb` folds the epoch RVs on the eclipse period. There is no orbital signal
  (shuffled data fit as well 75 % of the time), so no RV amplitude or masses can be derived from Gaia.

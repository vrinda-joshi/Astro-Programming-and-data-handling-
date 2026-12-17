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

## ESO Science Archive (`eso_archive.py`, outputs in `data/eso/`)

```
python eso_archive.py            # reduced products + plots (~4 GB download, mostly VPHAS+ tiles and the KMOS cube)
python eso_archive.py --raw      # also download the 55 raw frames
```

Searched within 5″ of the Gaia position: 58 reduced (Phase 3) products and 55 raw science frames.

| Instrument | Data | Plot |
|---|---|---|
| X-shooter (2009-12-21, prog. 084.C-0952) | 6 flux-calibrated spectra, 300–2480 nm (UVB/VIS/NIR, 2 exposures) | `eso_spectra_overview.png`, `eso_line_profiles.png` |
| UVES (2022-11-06, prog. 110.23QS.003) | 2 spectra, 302–388 and 373–500 nm | same |
| CRIRES+ (2023-01-29, 2023-02-26, prog. 110.23QS.004) | 7 spectra, 950–1121 nm (Y band) | same |
| KMOS (2023-12-17) | K-band mosaic data cube, about 65″ × 43″ | `kmos_cube.png` (continuum, Brγ and H₂ maps, target spectrum) |
| VST/OmegaCAM (VPHAS+) | u, g, r, i, Hα images and source lists | `vphas_cutouts.png` (1′ cutouts) |
| ALMA (target WB89_952) | 12 data cubes | not downloaded: served by the ALMA archive, which this script does not reach |
| VISIR (2006) | 3 raw frames only | listed in `eso_raw_frames.csv` |

**There are no FEROS data for this star in the ESO archive, reduced or raw.**

Tables: `eso_phase3_products.csv` and `eso_raw_frames.csv` (everything found), `spec_*.ecsv` (each spectrum as
wavelength in nm and flux), `kmos_target_spectrum.ecsv`, `vphas_cutout_*.fits`, `eso_summary.json`.

What the spectra show (by eye, not measured):
* Broad Balmer absorption (Hγ, Hδ, Hβ) and He I 4471/5876/6678 absorption, as expected for an early-B star. This agrees with the
  Gaia Teff of about 17 000 K.
* Hα, Paβ and Brγ are in emission with double peaks, the signature of circumstellar gas (a disk).
* Very strong interstellar Na D lines, consistent with A_G ≈ 2.5.
* He I 10830 (CRIRES+) has a deep absorption next to an emission peak. Check it against telluric lines and
  the raw frames before interpreting it.
* The star sits inside an Hα nebula (VPHAS+), with extended Brγ emission around it (KMOS), i.e. an H II region.

Caveats:
* Spikes in the plots are removed for display only (5σ from an 11-pixel running median). The saved `spec_*.ecsv`
  files are unaltered.
* The KMOS cube's coordinates put the Gaia position 4.9″ from the brightest K-band source. The spectrum is extracted at that
  source (a 1″ radius aperture), on the assumption that the cube's WCS is off. The extracted flux, about 1.5×10⁻¹⁴ erg s⁻¹ cm⁻² Å⁻¹
  at 2.2 µm, is about 3× below 2MASS K. The small aperture loses some flux.
* Spectra with archive S/N below 10 are left out of the plots (one X-shooter NIR spectrum and the noisiest CRIRES+ ones).

# Provenance, construction and numeric-data availability of full-Sun EUV synchronic maps (EUVI-A/B + SDO/AIA)

Research date: 2026-12-14. All live-site checks below were made on that date.

---

## Q1. Who produces the JHU/APL EUV_synchronic maps, under what project, and is there a refereed paper / instrument paper / ATBD / abstract describing the method? What does "synchronic" mean here vs. a Carrington synoptic map?

### Takeaway
The PNG product at `solar.jhuapl.edu/secchi/EUV_synchronic/` is a **SECCHI-team browse product, not an independently published data set**: APL's own documentation attributes the two 6-hour-cadence families to **NRL** and labels a separate 12-hour family as **mirrored from JPL**. The actual map-forming algorithm is a **SolarSoft IDL routine written by William T. Thompson at the STEREO Science Center** (`ssc_euvi_synoptic.pro` and its helpers), which I retrieved and read in full. I found **no refereed paper, ATBD or conference abstract describing the PNG product itself**; the closest primary descriptions are the Liewer et al. papers that use the JPL FITS sibling and name the SSW routine as the basis.

### Cited Findings

**APL product page, verbatim (retrieved 2026-12-14):**
- "The EUVI synchronic maps are heliographic projections of the Extreme Ultraviolet (EUV) solar corona recorded by the Extreme UltraViolet Imager (EUVI) telescope on the two STEREO spacecraft. Images acquired simultaneously (hence, synchronic maps) from the two EUVIs are projected onto a latitude vs. Carrington longitude grid to reveal the instantaneous coverage of the solar atmosphere provide[d] by the STEREO imagers." — [JHUAPL Heliophysics, EUV Synchronic Maps](https://solar.jhuapl.edu/Data-Products/EUV-Synchronic-Maps.php)
- Same page: "We also provide synchronic maps from the combination of EUVI and the Atmospheric Imaging Assembly (AIA) EUV images on the Solar Dynamics Observatory (SDO) mission. SDO/AIA records the solar corona from the Sun-Earth line thus increasing the simultaneous coverage of the solar corona when the STEREO spacecraft were at the far-side of the Sun (after about 2013) and especially after the interruption of the STEREO-B communications (since 10/2014)." — [ibid.](https://solar.jhuapl.edu/Data-Products/EUV-Synchronic-Maps.php)
- The page enumerates **four** map families and attributes them explicitly: "**NRL EUVI Only**: Carrington coordinates with 6-hour cadence. At the bottom of each frame, we display the actual EUVI-A and B images and the location of the spacecraft in the inner heliosphere. The product ends with the loss of STEREO-B in September 2014." / "**NRL EUV-AIA**: Same as above with the addition of AIA." / "**JPL Carrington**: Carrington coordinates with 12-hour cadence to match GONG and far-side HMI seismic maps. The product is mirrored from the JPL SECCHI site." / "**JPL Carrington Sinlat**: Same as above but with sinlat projection (0-360° in Carrington longitude; -90° to 90° in latitude with a sine-latitude y-axis). The product is mirrored from the JPL SECCHI site." — [ibid.](https://solar.jhuapl.edu/Data-Products/EUV-Synchronic-Maps.php)
- Date ranges given on that page: NRL EUVI AIA (2010/08/15 – 2015); NRL EUVI-A and -B (2007/02/15 – 2014/09/27); JPL Carrington and JPL Carrington Sinlat (2010/08/15 – present) "* Visual only". — [ibid.](https://solar.jhuapl.edu/Data-Products/EUV-Synchronic-Maps.php)
- Wavelengths: "Maps are produced in four EUV wavelengths representing different 'nominal' temperatures of the coronal plasma: ~80,000 Kelvin (304 Å), 1 million K (171Å), 1.4 million K (195Å), and 1.8 million K (284 Å). Note that AIA observes in 193Å." — [ibid.](https://solar.jhuapl.edu/Data-Products/EUV-Synchronic-Maps.php)
- Contact given is a generic group address: "For questions and updates please contact: Solar-Research…@jhuapl.edu." No named author. — [ibid.](https://solar.jhuapl.edu/Data-Products/EUV-Synchronic-Maps.php)

**The directory landing page itself** (`/secchi/EUV_synchronic/`, retrieved 2026-12-14) is a bare HTML stub titled "360° projection maps" with two sections — "AIA/SDO + EUVI/STEREO (2010/08/15 - Present)" and "EUVI STEREO (2007/02/15 - Present)" — each linking 284/195/304 Å movie tools, plus a dead "Contact" link to `http://solar.jhuapl.edu/TBD/`. There is no README, no method description, no citation and no acknowledgement text at that level. — fetched from https://solar.jhuapl.edu/secchi/EUV_synchronic/

**The `m360` naming** is the file-level convention of the PNG product: files are `m360_YYYYMMDD_HHMMSS_WWW.png`, e.g. `m360_20100815_000556_195.png` … `m360_20160104_180530_195.png`; the `euvi_aia/195/` directory listing contains **7224** such files (verified by direct listing on 2026-12-14). — https://solar.jhuapl.edu/secchi/EUV_synchronic/euvi_aia/195/

**Algorithmic provenance (the key find).** Liewer, Qiu & Lindsey (2017) state plainly: "The procedure we used is based on the IDL procedure in the SolarSoft tree for STEREO (`$SSW/stereo/ssc/idl/beacon/ssc_euvi_synoptic.pro`), written by Wm. Thompson." — [Liewer, Qiu & Lindsey 2017, Sol. Phys. 292, 146, preprint](https://arxiv.org/pdf/1709.07801) (DOI [10.1007/s11207-017-1159-3](https://doi.org/10.1007/s11207-017-1159-3))
- Their Acknowledgements: "We would like to thank Jeffrey R. Hall and W. T. Thompson for processing the EUV data and creating the Carrington Maps." — [ibid.](https://arxiv.org/pdf/1709.07801)
- I retrieved the routine itself from the SolarSoft mirror: header reads "Project: STEREO - SSC / Name: SSC_EUVI_SYNOPTIC / Purpose: Form synoptic images from beacon data. … The most recent matched pair of EUVI images are read in, converted to heliographic coordinates, and combined. Matching SDO/AIA data are also used when available." Author "William Thompson, GSFC", Version 1 dated 8-Apr-2009, through Version 23 dated 28-Jul-2014. — https://sohoftp.nascom.nasa.gov/solarsoft/stereo/ssc/idl/beacon/ssc_euvi_synoptic.pro
- The routine's version history records the AIA integration dates: "Version 8, 22-Jun-2010, WTT, include SDO/AIA data"; "Version 12, 05-Jan-2011, WTT, added keyword FILL_MISSING. Improved AIA 304 scaling. Combine 284 with AIA 211"; "Version 18, 09-Feb-2011, WTT, call SSC_GET_AIA_304_FACTOR"; "Version 20, 28-Jun-2012, WTT, don't look for AIA before 2010-05-13"; "Version 21, 21-Apr-2014, WTT, added keyword SINGLE_SC"; "Version 22, 24-Jul-2014, WTT, rewrote to call SSC_GATHER_EUVI_SYNOPTIC and SSC_FORM_EUVI_SYNOPTIC." — [ibid.](https://sohoftp.nascom.nasa.gov/solarsoft/stereo/ssc/idl/beacon/ssc_euvi_synoptic.pro)
- The `NPIXELS` keyword in that routine — "Two-element array containing the number of pixels in the longitude and latitude directions… Also, the resulting image is displayed without any labeling. Used for generating images to be used in spherical displays." — is what produces an unlabelled fixed-pixel 360° map, i.e. the `m360` frames. (Inference, see below.)

**"Synchronic" vs "synoptic":** the APL text defines it as *simultaneity* ("Images acquired simultaneously (hence, synchronic maps)"), i.e. an instantaneous 360° snapshot assembled from multiple viewpoints at one epoch, as opposed to a classical Carrington synoptic map that accumulates ~27 days of central-meridian strips from one viewpoint. — [JHUAPL EUV Synchronic Maps](https://solar.jhuapl.edu/Data-Products/EUV-Synchronic-Maps.php). Caplan, Downs & Linker (2016) use the same sense for their multi-instrument product. — [ApJ 823, 53](https://doi.org/10.3847/0004-637X/823/1/53)

**Separate, genuinely synoptic (per-Carrington-rotation) SECCHI products exist and should not be confused with these:** the sibling `/secchi/carrmaps/` tree (subdirectories `a/`, `a_old/`, `b/`, `synomaps/`, last modified 2024-03-18, 2023-06-03, 2007-04-06, 2009-12-10 respectively) corresponds to the NRL SECCHI synoptic-map pipeline, registered in NASA's catalogs as "STEREO-A/B Carrington Maps for the SECCHI EUVI Telescope," described there as **PNG images** of synoptic/Carrington maps per Carrington rotation. — directory listing https://solar.jhuapl.edu/secchi/carrmaps/ ; [data.gov: STEREO-A Carrington Maps for SECCHI EUVI](https://catalog.data.gov/dataset/stereo-a-carrington-maps-for-the-secchi-euvi-telescope) ; [SPASE record STEREO-A/SECCHI/EUVI/CarringtonMaps](https://heliophysicsdata.gsfc.nasa.gov/WS/hdp/1/Spase?ResourceID=spase%3A%2F%2FNASA%2FDisplayData%2FSTEREO-A%2FSECCHI%2FEUVI%2FCarringtonMaps)
- The NRL SECCHI synoptic-map pipeline page is **stale**: its own "Processing Status" banner reads "Tuesday August 27, 2019: The Synoptic Map tool needs to be updated in order to continue working, we will have an update when this happens," and its "Upcoming" list still includes "Documentation" and "Reprocessing of all the maps with latest calibrations." — [SECCHI Synoptic Maps, NRL](https://secchi.nrl.navy.mil/index.php/synoptic-maps)

**Instrument / calibration documents that do exist and should be cited:**
- STEREO SECCHI/EUVI **Calibration and Measurement Algorithm Document (CMAD)** — this is the nearest thing to an ATBD for the underlying EUVI data; URL verified live (HTTP 200) on 2026-12-14: https://stereo-ssc.nascom.nasa.gov/publications/CMAD/secchi/STEREO_SECCHI_EUVI_CMAD.pdf
- SECCHI instrument paper: Howard et al. 2008, Space Sci. Rev. 136, 67 — [DOI 10.1007/s11214-008-9341-4](https://doi.org/10.1007/s11214-008-9341-4)
- AIA instrument paper: Lemen et al. 2012, Sol. Phys. 275, 17 — [DOI 10.1007/s11207-011-9776-8](https://doi.org/10.1007/s11207-011-9776-8)
- SDO mission paper: Pesnell, Thompson & Chamberlin 2012, Sol. Phys. 275, 3 — [DOI 10.1007/s11207-011-9841-3](https://doi.org/10.1007/s11207-011-9841-3)
- These three are exactly the references the one refereed paper that *uses* an APL-hosted synchronic map cites for the product's provenance. — [Hamada et al. 2024, ApJ 977, 85](https://doi.org/10.3847/1538-4357/ad8636)

### Inferences
- The PNG `EUV_synchronic` product is best described in a paper as *"browse-quality 360° EUV maps produced by the SECCHI team (NRL/JHUAPL) with W. T. Thompson's STEREO Science Center SolarSoft routine `ssc_euvi_synoptic`"* — crediting a JHU/APL "group" as the author would be wrong; APL hosts and curates, and explicitly labels two families "NRL" and two "mirrored from JPL."
- `m360` almost certainly = "**m**ap, **360**°", produced via the `NPIXELS` branch of `ssc_euvi_synoptic` (which suppresses axis labelling and emits a fixed-pixel map) — consistent with your measured fixed 1060×720 frame with a 997×498 unlabelled map panel. Not stated anywhere I could find; treat as inference.
- The "nominal 6-hour cadence at 00/06/12/18 UT" with second-level offsets in the filenames (e.g. `…_000556_`, `…_060556_`) is the *actual observation time of the chosen EUVI image*, not a nominal grid time — the routine picks "the most recent matched pair" / nearest images. Plan the catalog's time axis on the filename timestamp, not on a synthetic 6-hour grid.

### Gaps
- **No refereed paper, ATBD, conference abstract or release note for the PNG `EUV_synchronic` product itself.** I searched ADS-indexed literature via web search and found only *users* of the sibling FITS product. If you need a citable reference, the honest construction is: cite the SSW routine + the APL/NRL hosting page + Liewer et al. (2017) for the algorithm description.
- No named individual producer at APL. The only named people in the chain are W. T. Thompson (GSFC/STEREO Science Center, routine author) and Jeffrey R. Hall (JPL, processing), both from the Liewer et al. acknowledgement.
- I could not find documentation of whether the APL PNGs were ever reprocessed, or which SSW version produced which epoch.

---

## Q2. How are the two or three instruments' intensities normalized onto a common scale? Published cross-calibration? Seams? Poles?

### Takeaway
The APL/NRL/JPL maps use **hard-coded scalar fudge factors, explicitly disclaimed by their author as not a cross-calibration**, and composite by **hard nearest-to-disk-center pixel selection with no blending, no feathering and no pole treatment**. A genuine, published, data-derived cross-calibration of EUVI-A / EUVI-B / AIA exists but is a *different* product line: Caplan, Downs & Linker (2016).

### Cited Findings

**The actual normalization, read from the source (`ssc_form_euvi_synoptic.pro`, SolarSoft, retrieved 2026-12-14):** the AIA image is divided by its exposure time and then multiplied by a per-channel scalar:

```idl
c  = aia / fxpar(hc, 'exptime')
case wavelength of
    171: c = c * 1.1
    195: c = c / 1.9
    284: c = c / 3.4
    304: c = c * ssc_get_aia_304_factor(date_obs)
    else:
endcase
```
— https://sohoftp.nascom.nasa.gov/solarsoft/stereo/ssc/idl/beacon/ssc_form_euvi_synoptic.pro

- The 304 Å factor is time-dependent, read from a lookup table, with a hard-coded fallback of 15. Its own documentation disclaims it: "This routine returns a time-dependent conversion factor between the SDO/AIA 304 images and the STEREO/EUVI 304 images for use within the SSC_EUVI_SYNOPTIC program. **This conversion factor is intended \*only\* for this purpose, and should not be interpreted as an actual cross-calibration factor.** … If this file is not found, the program defaults to the conversion factor 15." (W. T. Thompson, Version 1, 9-Feb-2011) — https://sohoftp.nascom.nasa.gov/solarsoft/stereo/ssc/idl/beacon/ssc_get_aia_304_factor.pro
- I could **not** retrieve the lookup table `ssc_aia_304_factor.dat` from the SolarSoft web mirror (404 at `/solarsoft/stereo/ssc/data/`); it presumably ships inside the SSW tarball. Marked as a gap.
- **No EUVI-A↔EUVI-B normalization is applied at all** in this code path. The two EUVI images enter in native units (DN as read, after `secchi_prep` in the gather step) with no relative scaling.
- Note the channel pairing: AIA **211** Å is paired with EUVI **284** Å (routine version-12 note "Combine 284 with AIA 211"), and AIA **193** Å with EUVI **195** Å. — https://sohoftp.nascom.nasa.gov/solarsoft/stereo/ssc/idl/beacon/ssc_euvi_synoptic.pro

**Seams — the exact rule.** From the same file:
```
;  Combine the two maps, filling in from Behind where Ahead is missing.
map = map_a
w = where_missing(map_a)
map[w] = map_b[w]
;  Calculate the distance (squared) from sun center for Ahead and Behind, and
;  use whichever is closest.
... dist_a = total((coord_a/ha.rsun)^2,1) ... dist_b = ...
w = where(dist_b lt dist_a, count)  &  if count gt 0 then map[w] = map_b[w]
```
and for AIA: `w = where(((dist_c lt dist_a) or (not finite(dist_a))) and ((dist_c lt dist_b) or (not finite(dist_b))) and finite(dist_c)) & map[w] = map_c[w]`
— https://sohoftp.nascom.nasa.gov/solarsoft/stereo/ssc/idl/beacon/ssc_form_euvi_synoptic.pro
  So: **winner-takes-all per pixel, by smallest apparent distance from disk center (in units of that observer's R_sun), with no weighting, no feathering and no background matching.** Seams are therefore hard discontinuities at the loci equidistant from two observers' sub-spacecraft points.

**Poles:** there is no special polar handling anywhere in the routine. Off-disk/undefined interpolation returns `!values.f_nan` (`missing=!values.f_nan` passed to `interpolate`), and the only optional repair is `if keyword_set(k_fill_missing) then fill_missing, map, 0, 1, /extrapolate`. — [ibid.](https://sohoftp.nascom.nasa.gov/solarsoft/stereo/ssc/idl/beacon/ssc_form_euvi_synoptic.pro)

**Time alignment ("synchronic"):** when the A and B observation times differ by more than 300 s from the target epoch, the images are **differentially rotated** onto a common instant via `wcs_convert_diff_rot`; the docstring says "Normally, when the Ahead and Behind dates disagree, this routine will choose whichever date is later, and rotate the other to match." AIA is always differentially rotated to the common epoch. — [ibid.](https://sohoftp.nascom.nasa.gov/solarsoft/stereo/ssc/idl/beacon/ssc_form_euvi_synoptic.pro)

**Byte-scaling (critical for the PNG product):** the final line of the map-forming routine is `map = scc_bytscl(map, ha)` (or `hb`), i.e. the PNG carries the standard SECCHI per-wavelength display scaling, not a linear intensity. — [ibid.](https://sohoftp.nascom.nasa.gov/solarsoft/stereo/ssc/idl/beacon/ssc_form_euvi_synoptic.pro)

**Published, usable cross-calibrations (different products):**
- **Caplan, Downs & Linker 2016**, "Synchronic coronal hole mapping using multi-instrument EUV images: Data preparation and detection method," ApJ 823, 53 — [DOI 10.3847/0004-637X/823/1/53](https://doi.org/10.3847/0004-637X/823/1/53), [arXiv:1510.04718](https://arxiv.org/abs/1510.04718). Preprocessing = PSF deconvolution, a center-to-limb (limb-brightening) correction derived "from unbiased long-term averages of data," and **inter-instrument intensity normalization factors equating EUVI-A, EUVI-B and AIA**. Instruments/channels: STEREO/EUVI-A and -B 195 Å and SDO/AIA 193 Å. Segmentation by a variable-connectivity two-threshold region-growing algorithm (`ezseg`).
- Predictive Science distributes "data-derived limb brightening corrections and inter-instrument transformation factors for applying to your own EUV images," plus the `ezseg` code (FORTRAN/OpenMP and CUDA C) and the `euv2chm` MATLAB driver — [predsci.com/chd](https://www.predsci.com/chd/)
- The Caplan et al. intercalibration is the de-facto community standard for EUVI-195/AIA-193: e.g. "STEREO (195 Å) and SDO (193 Å) are intercalibrated following the procedure described by Caplan et al. (2016)" — [Heinemann et al. 2018, ApJ 861, 151](https://iopscience.iop.org/article/10.3847/1538-4357/aac897/meta)
- A warning on single-factor approaches: at least one study maps EUVI 195 → AIA 193 by **matched intensity percentiles** from near-simultaneous pairs, noting the paired EUVI/AIA intensity distributions "are not well matched by a single affine correction." — [Instrument-to-Instrument translation, arXiv:2401.08057](https://arxiv.org/pdf/2401.08057)
- Deep-learning instrument-to-instrument translation (ITI) for EUVI→AIA exists and reports quantitative gains (e.g. STEREO/EUVI 195 Å baseline MAE 29.0 → 17.5 after ITI, CC 0.97) — [Jarolim et al., Nature Communications 2025](https://www.nature.com/articles/s41467-025-58391-4); preprint [arXiv:2401.08057](https://arxiv.org/html/2401.08057v1)
- Broader photometric/thermal cross-calibration of solar EUV instruments (EIT/EUVI/AIA family) — [arXiv:1307.8045](https://arxiv.org/pdf/1307.8045)
- AIA 304 Å specifically is known to degrade badly: Hamada et al. note "significant degradation" in the 304 Å mean intensity, "possibly from insufficient AIA bake-out," citing Boerner et al. 2014 — [Hamada et al. 2024, ApJ 977, 85](https://doi.org/10.3847/1538-4357/ad8636)
- AIA 193 Å sensitivity "has been linearly interpolated between 2014 and 2018, which brings some additional uncertainty" — relevant to any long-baseline 193 Å intensity trend — [Hinode/EIS radiometric calibration, arXiv:2308.06609](https://arxiv.org/pdf/2308.06609)

### Inferences
- **Any photometric quantity derived from the APL PNG product (and from the JPL FITS, for AIA-sourced pixels) is not on a defensible physical scale.** The scalars 1.1 / 1/1.9 / 1/3.4 / 15 are display-matching constants, author-disclaimed. For a *scientific* AR catalog, use them only for detection/morphology, and derive any intensity statistic either (a) from EUVI pixels only, or (b) after re-deriving your own cross-calibration à la Caplan et al.
- Because EUVI-A and EUVI-B are **not** normalized to each other, the hard seam between A and B carries whatever relative degradation the two telescopes have accumulated. Expect step changes in intensity at A/B seams that grow with mission elapsed time, and a seam that *migrates in Carrington longitude* at the spacecraft drift rate. An AR crossing a seam will show a discontinuous brightness jump — a serious systematic for any flux-like catalog variable and for AR tracking continuity.
- Because the selection is "closest to disk center," the seam geometry is a deterministic function of the three sub-observer longitudes; it is reconstructible from SPICE/`sunpy.coordinates` ephemerides and can be masked or flagged per frame.
- The differential-rotation correction means the map is "synchronic" to ≲ a few minutes by construction, but contributes a small longitude error for features far from the sub-observer point when the input times differ.

### Gaps
- Could not retrieve `ssc_aia_304_factor.dat`, so I cannot give the actual time-dependent 304 Å factor values or their time range. (The constant-15 fallback is documented; whether the APL/JPL production runs used the table or the fallback is unknown.)
- No published EUVI-A vs EUVI-B *radiometric* cross-calibration specific to 284 Å or 304 Å surfaced in my searches. Caplan et al. covers 195/193 only.
- `scc_bytscl.pro` is not exposed on the SolarSoft web mirror path I tried (404), so I could not read the exact byte-scaling law (log vs. sqrt vs. histogram) per wavelength. You have established empirically that the PNG is a fixed 256-entry monotone table, so the 8-bit scalar is recoverable — but the *mapping back to DN/s* is what `scc_bytscl` defines, and I could not read it.

---

## Q3. Are numeric (FITS / IDL save / netCDF / HDF) versions available anywhere?

### Takeaway
**Yes — and this is the single most actionable finding.** A full FITS archive of the 12-hour-cadence **304 Å** EUVI+AIA Carrington maps (3601×1801, float32, ~25 MB each) is live and browsable at JHU/APL, covering **2010-05-13 to 2024-03-31**. The original JPL host (`solarmuse.jpl.nasa.gov`) **no longer resolves in DNS**; the APL mirror is now the working source. I found **no FITS version of the 6-hour `m360` PNG families** and none of the 195/284 Å maps.

### Cited Findings
- Working FITS archive (verified by directory listing + byte-range header read on 2026-12-14): **https://solar.jhuapl.edu/secchi/jpl/euvisdo_maps_carrington/304fits/**
  - Filenames `YYYYMMDD_HHMMSS_304.fts`, first `20100513_001615_304.fts`, last `20240331_120045_304.fts`.
  - **~4433 files** total (8866 href occurrences in the listing, each filename appearing twice as href + link text). Monthly counts ≈ 59–62, i.e. a genuine 2-per-day (00/12 UT) cadence.
  - File size ≈ **25 MB** each (consistent with 3601×1801 float32 = 25.9 MB) ⇒ **≈ 110 GB** for the whole series.
- **FITS header, read directly** from `20120310_000615_304.fts` (first 28.8 kB via HTTP range request):
  ```
  SIMPLE = T / Written by IDL:  Tue Jan 26 07:03:19 2016
  BITPIX = -32 ; NAXIS = 2 ; NAXIS1 = 3601 ; NAXIS2 = 1801
  DATE   = '2016-01-26'
  CRPIX1 = 1801 ; CRPIX2 = 901 ; CRVAL1 = 0 ; CRVAL2 = 0
  CDELT1 = 0.100000000000 ; CDELT2 = 0.100000000000
  CTYPE1 = 'CRLN-CEA' ; CTYPE2 = 'CRLT-CEA' ; CUNIT1 = 'deg' ; CUNIT2 = 'deg'
  WAVELNTH = 304
  END
  ```
  That is the **entire** header — no DATE-OBS, no BUNIT, no observer/ephemeris keywords, no provenance keywords, no per-pixel source flag. — https://solar.jhuapl.edu/secchi/jpl/euvisdo_maps_carrington/304fits/
- Sibling directory `euvisdo_maps_carrington_sinlat/` (per-year subdirs 2010–2020, plus `annual_movies/` and `hdtv_daily_maps/`) — the sine-latitude version; the year subdirectories there and in `euvisdo_maps_carrington/` (2010–2020) hold the browse imagery. — https://solar.jhuapl.edu/secchi/jpl/euvisdo_maps_carrington_sinlat/
- **Units are DN/s, EUVI-referenced**: "These maps, in Flexible Image Transport System (FITS) format, are available at https://solarmuse.jpl.nasa.gov/data/euvisdo_maps_carrington_12hr/304fits/. The intensity data in these FITS files is in EUVI DN/s; the AIA data is converted to the same units via a calibration. In contrast to the exponentially scaled Carrington maps used for the qualitative results in Papers I and II, these new maps retain the full dynamic range of the original EUV data." — [Liewer, Qiu & Lindsey 2017](https://arxiv.org/pdf/1709.07801)
- **The original JPL URL is dead**: `solarmuse.jpl.nasa.gov` fails DNS resolution ("Could not resolve host", `getent hosts` returns nothing), checked 2026-12-14. The legacy APL hostname `sd-www.jhuapl.edu` (used in Hamada et al.'s footnote `http://sd-www.jhuapl.edu/secchi/jpl/euvisdo_maps_carrington/304fits/`) also times out; `solar.jhuapl.edu` is the live hostname.
- Quantitative sanity check on the maps' absolute level: "for the two periods in 2011 and 2012, the quiescent intensity is quite stable with a time average of 367±6 and 372±9 DN/s respectively" (median map intensity, 304 Å). — [Liewer, Qiu & Lindsey 2017](https://arxiv.org/pdf/1709.07801)
- **Coverage gap, verified from the live listing** (monthly file counts, halved for the href duplication): 2014-01 → 59, 2014-07 → 37, 2014-08 → 33, **then nothing until 2015-11 (28), 2015-12 (54)**, back to ~60/month from 2016-01. Yearly totals: 2010: 417, 2011: 698, 2012: 710, 2013: 686, 2014: 412, **2015: 82**, 2016: 698, 2017: 717, 2018: 719, 2019: 708, 2020: 714, 2021: 709, 2022: 706, 2023: 714, 2024 (to Mar 31): 176.
  This independently matches Hamada et al.: "About 25% (1,120 maps) are missing, with a large gap from 2014 August 19 to 2015 November 17." — [Hamada et al. 2024, ApJ 977, 85](https://doi.org/10.3847/1538-4357/ad8636)
- **Hamada et al. 2024** is the one refereed paper I found that builds an AR catalog from these maps: "Far-side Active Regions Based on Helioseismic and EUV Measurements: A New Data Set for Heliospheric Machine Learning Advancements," ApJ 977, 85, [DOI 10.3847/1538-4357/ad8636](https://doi.org/10.3847/1538-4357/ad8636), open access CC-BY. Period 2010 May 13 – 2016 May 14; 4,388 synchronic maps used; maps "averaged over 4 days"; each map log-scaled then standardized (subtract mean log intensity, divide by s.d.) to suppress instrument degradation; original linear-latitude grid **rescaled to sine latitude** to match the GONG grid. Their AR data set: **doi:10.7910/DVN/8ZKY8Z** (Harvard Dataverse prefix — the article page does not name the repository, so verify). Code: https://github.com/Amr1001Hamada/Global_and_FarSide_AR
  - Caution: the article text gives both 3601×1801 and 3601×1081 in different places; 3601×1801 is correct per the actual FITS header I read.
- **No numeric version of the 6-hour `m360` PNG families** turned up in any search or directory listing; the APL page marks the JPL products "* Visual only" on its own browse page even though the FITS exist on the same server — i.e. the page's label refers to the APL movie tool, not to data availability.
- I found **no** VSO / SDAC / Helioviewer / Zenodo deposit of these particular maps. The VSO and SDAC index the *underlying* Level-0.5/Level-1 EUVI and AIA images, not the composites. The NASA catalog/SPASE entries for `carrmaps` describe PNG only. — [data.gov STEREO-A Carrington Maps](https://catalog.data.gov/dataset/stereo-a-carrington-maps-for-the-secchi-euvi-telescope) ; [SPASE STEREO-B/SECCHI/EUVI/CarringtonMaps](https://heliophysicsdata.gsfc.nasa.gov/WS/hdp/1/Spase?ResourceID=spase%3A%2F%2FNASA%2FDisplayData%2FSTEREO-B%2FSECCHI%2FEUVI%2FCarringtonMaps)

### Inferences
- **Recommended primary data source for your catalog, if 304 Å suffices:** the APL FITS mirror. It gives you linear DN/s (no byte-scale inversion), 0.1° sampling (~3× your PNG's 2.77 px/deg), and runs 14 years instead of 5.5. Cost ≈ 110 GB for the whole series; ≈ 35 GB for 2010-05→2014-08 (the two-STEREO era).
- **The FITS WCS is internally inconsistent and you must not trust `CTYPE=*-CEA` literally.** With `CDELT2 = 0.1 deg` and `NAXIS2 = 1801`, the latitude axis spans exactly 180.0°, which is impossible for a true FITS CEA projection with λ=1 (whose native y-range is ±57.296°). Combined with Hamada et al.'s independent statement that "the original maps are in linear latitude," the `304fits/` product is a **plate carrée (CAR) grid mislabelled as CEA**; the genuine CEA version is the separate `_sinlat` tree. Treat `CTYPE` as wrong and build the WCS yourself (`CAR`, CRVAL=(0,0), CRPIX=(1801,901), CDELT=(0.1,0.1), CRLN/CRLT). *This is my inference from the header I read plus Hamada et al.; flag it, and verify on a frame with a known AR position before trusting either reading.*
- The header's total absence of `DATE-OBS` and `BUNIT` means the only time stamp is the filename, and the only units statement is in Liewer et al. (2017) prose. Record both in your catalog metadata explicitly.
- `DATE = '2016-01-26'` on a 2012 map, with listing mtimes clustered at 2016-01-27, indicates the pre-2016 part of the archive was **bulk-reprocessed in January 2016**. Post-2016 files were written as they came. A processing-version discontinuity at ~2016 is therefore plausible and should be tested (e.g. by comparing overlapping statistics across the boundary). Unverified.

### Gaps
- No FITS for 195 Å or 284 Å synchronic maps anywhere I could find — only 304 Å. If your catalog needs coronal (195/284) channels at full dynamic range, you must rebuild.
- `solarmuse.jpl.nasa.gov` being gone means the JPL side of the product is effectively unmaintained; every paper citing that URL now cites a dead link. I could not find an official notice of the move or of a successor.
- I could not determine whether the APL FITS mirror is formally archived anywhere (SDAC, HEASARC, NASA's Heliophysics Data Portal) or whether it is a single-point-of-failure web directory. Treat the latter as the working assumption and mirror what you need.
- No IDL save, netCDF or HDF version found for any of these.

---

## Q4. What other full-Sun EUV/UV synchronic map data sets exist? Which carry calibrated physical units?

### Takeaway
Three families are worth knowing: the **PSI/Predictive Science synchronic EUV + coronal-hole maps** (the only multi-spacecraft set with a published, data-derived inter-instrument calibration), **single-viewpoint EIT/AIA synoptic series** (homogeneous, long, but not synchronic), and **flux-transport/magnetic synchronic maps** (ADAPT/AFT) which are the magnetic analogue rather than an EUV product.

### Cited Findings
- **PSI / Predictive Science "CHD" synchronic EUV + coronal-hole maps.** Caplan, Downs & Linker 2016, ApJ 823, 53 — [DOI 10.3847/0004-637X/823/1/53](https://doi.org/10.3847/0004-637X/823/1/53). Inputs STEREO/EUVI-A+B 195 Å and SDO/AIA 193 Å; **6-hour cadence**; released coverage **2010-06-10 to 2014-08-18**; preprocessing includes PSF deconvolution, a center-to-limb/limb-brightening correction, and inter-instrument normalization factors. Data + corrections + `ezseg` code at [predsci.com/chd](https://www.predsci.com/chd/). Presented as "A freely available 4-yr database of synchronic full-sun EUV and coronal hole maps" — [SHINE 2016 abstract, ADS 2016shin.confE.146C](https://ui.adsabs.harvard.edu/abs/2016shin.confE.146C/abstract)
  - Follow-on using the same limb-brightening method on AIA 193: [Improving Coronal Hole Detections and Open Flux Estimates, ApJ 2024, DOI 10.3847/1538-4357/ad01b6](https://iopscience.iop.org/article/10.3847/1538-4357/ad01b6)
  - **Note the near-coincidence of windows**: PSI 2010-06-10→2014-08-18 vs. your `euvi_aia` PNGs 2010-08-15→2016-01-04. The overlap 2010-08→2014-08 is where a cross-validation of your catalog against a calibrated product is possible.
- **Homogeneous EIT + AIA synoptic (not synchronic) series**: "New Homogeneous Dataset of Solar EUV Synoptic Maps from SOHO/EIT and SDO/AIA" — [ResearchGate record](https://www.researchgate.net/publication/338281106_New_Homogeneous_Dataset_of_Solar_EUV_Synoptic_Maps_from_SOHOEIT_and_SDOAIA); FITS synoptic and coronal-hole maps hosted at [satdat.oulu.fi/solar_data/](http://satdat.oulu.fi/solar_data/). Single viewpoint (Earth line), so Carrington-rotation synoptic, **not** synchronic; EIT+AIA only, **no STEREO**.
- **IAS/IDOC "UV/EUV synchronous synoptic maps"** — a separate French (IAS, Orsay) synoptic-map service: [idoc-ssa-prod.ias.u-psud.fr/synopticmaps/s050a/portal/help/product](https://idoc-ssa-prod.ias.u-psud.fr/synopticmaps/s050a/portal/help/product). I did not fetch the page, so its instrument mix, units and current status are unverified.
- **NRL SECCHI Carrington/synoptic maps** (`carrmaps/a/`, `b/`, `synomaps/`): PNG only, per Carrington rotation, pipeline stale since 2019. — [SECCHI Synoptic Maps](https://secchi.nrl.navy.mil/index.php/synoptic-maps) ; [SPASE record](https://heliophysicsdata.gsfc.nasa.gov/WS/hdp/1/Spase?ResourceID=spase%3A%2F%2FNASA%2FDisplayData%2FSTEREO-A%2FSECCHI%2FEUVI%2FCarringtonMaps)
- **Far-side helioseismic AR maps** as a complementary (non-EUV) full-Sun data set at matched 12-hour cadence: HMI/GONG far-side maps at [jsoc.stanford.edu/data/farside/](http://jsoc.stanford.edu/data/farside/), which is exactly why the JPL maps are on a 00/12 UT cadence. — [Liewer, Qiu & Lindsey 2017](https://arxiv.org/pdf/1709.07801); [JHUAPL page](https://solar.jhuapl.edu/Data-Products/EUV-Synchronic-Maps.php)
- **Hamada et al. 2024 AR data set** (far-side + global ARs from the APL/JPL 304 Å maps, 2010-05-13 → 2016-05-14), FITS binary AR maps + catalog, doi:10.7910/DVN/8ZKY8Z, code at https://github.com/Amr1001Hamada/Global_and_FarSide_AR — [ApJ 977, 85](https://doi.org/10.3847/1538-4357/ad8636). **This is the closest existing analogue to the catalog you want to build and is the obvious benchmark.**

### Inferences
- Only the PSI/Caplan product carries a defensible, published inter-instrument intensity scale among the multi-viewpoint EUV sets; the APL/JPL 304 Å FITS carry *nominal* EUVI DN/s with an author-disclaimed AIA conversion; the PNGs carry byte-scaled display values.
- For a catalog that must survive referee scrutiny on photometric claims, the defensible design is: detect on the APL/JPL FITS (or your own rebuild), and quote intensities either in EUVI DN/s with the caveat stated, or re-derive factors following Caplan et al.

### Gaps
- I did not verify the IAS/IDOC synchronous synoptic map product (instruments, units, coverage, whether it includes STEREO). Worth 10 minutes.
- ADAPT and AFT (flux-transport synchronic *magnetic* maps) did not surface with usable primary URLs in my searches; I did not pursue them because they are magnetic, not EUV, and are a separate research line. No findings to report — treat as unexamined rather than absent.
- "4pi" / "4piuvsun" style EUV irradiance reconstructions: nothing authoritative surfaced; unexamined.

---

## Q5. Practical path to rebuilding equivalent maps with current Python tooling

### Takeaway
The machinery is mature and the canonical worked example is in the SunPy gallery, but it is a *toy* (1°/pixel, sample data, nearest-neighbour-ish interpolation). A production rebuild is mostly a data-engineering and calibration problem, not an algorithmic one.

### Cited Findings
- **Canonical example:** "Creating a Full Sun Map with AIA and EUVI" — SunPy gallery. Uses `sunpy.data.sample` files `AIA_193_JUN2012`, `STEREO_A_195_JUN2012`, `STEREO_B_195_JUN2012`; builds `sunpy.map.Map` per file; resamples each to 1024×1024 for memory; **resets AIA's `rsun_ref` to the IAU 2015 solar radius so all three maps share one solar radius, "which avoids coordinate-transform problems"**; output frame is **heliographic Stonyhurst at the AIA observation time with a plate carrée (CAR) projection**, header via `sunpy.map.make_fitswcs_header` with shape (180, 360) = 1°/pixel. — [docs.sunpy.org gallery: reprojection_aia_euvi_mosaic](https://docs.sunpy.org/en/stable/generated/gallery/map_transformations/reprojection_aia_euvi_mosaic.html)
- Same page, compositing: `reproject_and_coadd(maps, out_wcs, out_shape, reproject_function=reproject_interp)`; `reproject_interp` is "the fastest but least accurate option," `reproject_adaptive` the "more accurate, slower alternative." Weighting: each pixel's **heliocentric Z coordinate**, normalized to 0–1, **raised to the third power** to steepen the falloff toward the limb, with off-disk NaN set to 0; passed as `input_weights`, with `match_background=True` and `background_reference=0` (AIA as the brightness reference, one scaling factor per input). — [ibid.](https://docs.sunpy.org/en/stable/generated/gallery/map_transformations/reprojection_aia_euvi_mosaic.html)
- Stated caveats on that page: the unweighted first pass "leaves a little to be desired" because of warping near the limb; warnings about off-disk coordinates converting to NaN appear during reprojection, with `SphericalScreen()` suggested as a possible remedy (not used in the example); the example "works only for specific dates, when the three spacecraft views line up"; **no quantitative accuracy metrics, validation or error estimates are given**. — [ibid.](https://docs.sunpy.org/en/stable/generated/gallery/map_transformations/reprojection_aia_euvi_mosaic.html)
- **AIA preparation:** `aiapy.calibrate` provides `degradation()` and `correct_degradation()`, which divide out the time-dependent factor and return a new map; the correction table is fetched from JSOC and updated periodically. — [aiapy.calibrate.prep docs](https://aiapy.readthedocs.io/en/stable/_modules/aiapy/calibrate/prep.html); [aiapy demo post](https://sunpy.org/posts/2022/2022-01-06-aiapy-demo/); aiapy paper: Barnes et al. 2020, JOSS — [ResearchGate record](https://www.researchgate.net/publication/346904580_aiapy_A_Python_Package_for_Analyzing_Solar_EUV_Image_Data_from_AIA)
- **Ordering of AIA corrections:** community guidance (SunPy mailing list, *not* official docs) — degradation correction and exposure normalization are scalar multiplications so their order is immaterial; **pointing update and registration must come before degradation**. — [groups.google.com/g/sunpy thread](https://groups.google.com/g/sunpy/c/ut7By_NybAk)
- **EUVI preparation has no Python equivalent:** EUVI Level-0.5 data are calibrated with **`secchi_prep` in SolarSoft**, converting DN to photons/s; documented in the STEREO SECCHI/EUVI CMAD. No Python EUVI degradation route surfaced. — [STEREO_SECCHI_EUVI_CMAD.pdf](https://stereo-ssc.nascom.nasa.gov/publications/CMAD/secchi/STEREO_SECCHI_EUVI_CMAD.pdf) (URL verified HTTP 200, 2026-12-14)
- SunPy ecosystem design note: instrument-specific degradation correction lives in `aiapy`, not in `sunpy` core — so expect to supply EUVI's yourself. — [The SunPy Project: An Interoperable Ecosystem, arXiv:2304.09794](https://arxiv.org/pdf/2304.09794)
- **Reference implementation of the "right" preprocessing** (PSF deconvolution + limb-brightening + inter-instrument factors + segmentation) with released code and factors: [predsci.com/chd](https://www.predsci.com/chd/), [Caplan et al. 2016](https://doi.org/10.3847/0004-637X/823/1/53).
- Data-volume anchor for the composite side: the existing 304 Å FITS series is ~25 MB/map at 3601×1801 float32, ~110 GB for 4433 maps (2010–2024) — measured from the live listing, see Q3.

### Inferences
- A faithful rebuild of the *existing* product is easy: the algorithm is 150 lines of IDL that you now have verbatim. Reimplementing `ssc_form_euvi_synoptic` in SunPy is: `reproject_to` each prepped map onto a `HeliographicCarrington` CAR WCS → compute each observer's apparent disk-center distance per output pixel → `argmin` select. That reproduces the seams exactly, which is useful for validating against the PNGs.
- A *better* rebuild (what I'd recommend for a catalog) replaces the three hard-coded scalars with Caplan-et-al.-style derived factors, replaces winner-takes-all with `reproject_and_coadd(..., input_weights=μ^k, match_background=True)`, and applies limb-brightening flattening before compositing — otherwise every AR's measured intensity depends on where it sits relative to the nearest sub-observer point.
- Main pitfalls, in the order they will bite: (1) EUVI has no Python calibration path, so either shell out to SSW `secchi_prep` or reimplement; (2) `rsun_ref` mismatch between AIA and EUVI silently corrupts coordinate transforms (the gallery explicitly patches this); (3) off-disk→NaN handling and the `SphericalScreen` question; (4) exposure normalization and time-dependent degradation for both instruments; (5) PSF/stray light, which Caplan et al. treat and the SSW routine ignores entirely; (6) roll angle — EUVI images must be rotated to solar north, which `secchi_prep`'s `/rotate_on` handles but a naive FITS read does not; (7) differential rotation to a common epoch when input times differ by >300 s (the SSW threshold).
- Input data volume: AIA Level-1 synoptic-cadence 4096² at 6-hour cadence over 2010–2016 is modest (~2 frames/day/channel), but EUVI-A and EUVI-B 2048² at the same cadence over 2007–2014 for three channels is the bulk. Rough order: tens of GB of inputs, ~100 GB of outputs at 0.1°. **Unverified — I did not find a published figure for EUVI archive volume; estimate from the SSC archive if precision matters.**

### Gaps
- No published example or gallery entry for a *production-scale, multi-year, multi-spacecraft* EUV mosaic in Python surfaced; the SunPy gallery entry is the only worked multi-spacecraft EUV mosaic example I found, and it is deliberately coarse.
- `sunpy-soar` is for Solar Orbiter archive access and is not relevant to EUVI/AIA retrieval (use `sunpy.net.Fido` with the VSO/SSC and JSOC clients). I found no EUVI-specific Python prep package.
- I could not verify current `sunpy`/`reproject`/`aiapy` version behaviours as of late 2026; the sources above are 2020–2023-era documentation plus the current stable gallery page. Check release notes before committing to an API.

---

## Q6. STEREO-A/B and SDO orbital geometry 2010–2016; loss-of-contact and conjunction dates

### Takeaway
STEREO-B was lost **2014-10-01**; STEREO-A's superior-conjunction outage ran roughly **mid-March to mid-July 2015** (with the data gap in the 304 Å FITS archive actually running **2014-08-19 → 2015-11-17**). These set the hard boundaries of 360° coverage, and the FITS archive's own file counts corroborate them precisely.

### Cited Findings
- **STEREO-B loss of contact: 2014-10-01**, during a test of the command-loss timer, "due to multiple hardware anomalies affecting control of the spacecraft orientation"; the test was "in preparation for STEREO to be out of contact with Earth as it passed behind the sun." — [NASA STEREO Behind status page](https://stereoftp.nascom.nasa.gov/behind_status.shtml); [Loss of Contact with STEREO Behind](https://www.spaceref.com/solar-physics/loss-of-contact-with-stereo-behind.html)
  - Conflicting cause attribution: Wikipedia attributes it to an uncontrolled spin preventing the panels from generating power. — [Wikipedia: STEREO](https://en.wikipedia.org/wiki/STEREO)
  - Note the APL product page instead says "the loss of STEREO-B in **September** 2014" and dates the EUVI-only product's end at **2014/09/27** — consistent with the last *science telemetry*, not with the 2014-10-01 loss-of-signal. — [JHUAPL EUV Synchronic Maps](https://solar.jhuapl.edu/Data-Products/EUV-Synchronic-Maps.php)
- **Brief recontact 2016-08-21**, then nothing; NASA ended periodic recovery operations with "the last support on October 17, 2018." — [Space.com](https://www.space.com/33826-long-lost-nasa-sun-probe-phones-home-stereo-b.html); [The Watchers](https://watchers.news/2016/08/23/contact-with-stereo-b-solar-observatory-reestablished-after-22-months/)
- **STEREO-A superior conjunction:** "STEREO-A had passed its superior conjunction uneventfully, with no radio contact possible (and thus no data available) for several months from **mid-March until mid-July 2015**." — [STCE news item](https://stce.be/news/656/welcome.html)
- **Independent corroboration from the data themselves** (my measurement from the live 304 Å FITS listing): monthly map counts fall from ~59 (2014-01) to 37 (2014-07), 33 (2014-08), then **zero from 2014-09 through 2015-10**, resuming 28 in 2015-11 and ~60/month from 2016-01. Yearly: 2014 → 412 maps, **2015 → 82 maps**, 2016 → 698.
- **Hamada et al.'s independent statement of the same gap**: "a large gap from 2014 August 19 to 2015 November 17." — [ApJ 977, 85](https://doi.org/10.3847/1538-4357/ad8636)
- **Current geometry tool and live ephemeris**: NASA STEREO Science Center "Where is STEREO?" page gives instantaneous positions, HEE longitudes, roll from solar north and A–B separation (e.g. on 2026-12-14: STEREO-A at 72.602° separation from Earth, 0.9654 AU; A–B separation 151.893°). Links: STEREO Orbit Tool (`/cgi-bin/make_where_gif`), orbit simulations (`/orbit.shtml`), early orbit summary (`/orbit_summary.shtml`), CalTech attitude/orbit text files (`http://www.srl.caltech.edu/STEREO/attorb.html`), SSCWeb, HelioWeb. — [stereo-ssc.nascom.nasa.gov/where.shtml](https://stereo-ssc.nascom.nasa.gov/where.shtml)

### Inferences
- The three coverage regimes for a catalog are: **2007-02 → ~2011-02** (two EUVI only, growing separation, incomplete 360°); **~2011-02 → 2014-08/09** (A+B+AIA, true 360° with margin — this is the golden window, and matches your measured "complete 360° coverage ~2011-02 to ~2014-09"); **2014-10 → present** (A+AIA only, with a ~14-month hole around A's conjunction). The 2011-02 start corresponds to the A–B separation reaching ~180° (the February 2011 "first full-Sun view"), which is the geometric condition for closure.
- The 304 Å FITS archive continues to 2024 because A + AIA alone still gives partial far-side coverage; **those post-2014 maps are not full-Sun** and will have a large permanently unobserved longitude wedge. Any catalog using them must carry a per-pixel coverage mask.
- The discrepancy between "EUVI-only product ends 2014/09/27," "STEREO-B lost 2014-10-01," and "304 Å FITS gap starts 2014-08-19" is real and each refers to a different thing (last B science map / LOS / last map of any kind). Record which boundary you use.

### Gaps
- I did not find a published table of A–B separation angle vs. date over 2010–2016. The authoritative route is the SSC orbit tool / SPICE kernels / `sunpy.coordinates.get_horizons_coord`, which you can compute yourself rather than cite.
- Exact STEREO-A conjunction start/end dates differ between sources (STCE: mid-March to mid-July 2015; Space.com, writing in advance: "between January and March 2015"). The STCE retrospective is the better source; the data gap is longer than either, implying processing (not just telemetry) drove the restart date.

---

## Q7. Known data-quality caveats of the PNG product

### Takeaway
The PNG product is a browse product with byte-scaled intensities, hard un-blended seams, burned-in annotation, no per-pixel provenance, and an instrument mix that changes silently in time. None of this is documented by the provider; everything below is either read from the source code or measured.

### Cited Findings
- **Burned-in annotation is by design.** The default (non-`NPIXELS`) path draws axes, tick labels, an optional 30°/60° grid, and writes "`Observation date: <date>`" into the frame via `xyouts`; the `NPIXELS` path suppresses labelling. The `BACKGRID` keyword additionally **overwrites pixel values** — `w = where(map[ii,*] eq 0) ... map[ii,w] = 128` — i.e. grid lines are painted into the data array at value 128 where the map is zero. — https://sohoftp.nascom.nasa.gov/solarsoft/stereo/ssc/idl/beacon/ssc_form_euvi_synoptic.pro ; https://sohoftp.nascom.nasa.gov/solarsoft/stereo/ssc/idl/beacon/ssc_euvi_synoptic.pro
  The APL page confirms the NRL families carry extra panels: "At the bottom of each frame, we display the actual EUVI-A and B images and the location of the spacecraft in the inner heliosphere." — [JHUAPL EUV Synchronic Maps](https://solar.jhuapl.edu/Data-Products/EUV-Synchronic-Maps.php) (consistent with your measured map panel occupying only rows 6–503 of a 720-row frame).
- **Intensities are byte-scaled, not linear** (`map = scc_bytscl(map, ha)`), and the pre-2016 JPL FITS were explicitly introduced as the fix for this: "In contrast to the **exponentially scaled** Carrington maps used for the qualitative results in Papers I and II, these new maps retain the full dynamic range of the original EUV data." — [Liewer, Qiu & Lindsey 2017](https://arxiv.org/pdf/1709.07801)
- **Missing data** is NaN in the float map and becomes whatever `scc_bytscl` maps NaN/0 to in the PNG; the optional `FILL_MISSING` keyword runs `fill_missing, map, 0, 1, /extrapolate`, i.e. **silently extrapolates across gaps**. Whether production runs used it is undocumented. — https://sohoftp.nascom.nasa.gov/solarsoft/stereo/ssc/idl/beacon/ssc_form_euvi_synoptic.pro
- **Timestamps are observation times, not grid times**: filenames carry seconds (`m360_20100815_000556_195.png`, `m360_20160104_180530_195.png`), and the APL browse index lists entries like `2010-08-15-00-16-56` alongside off-nominal entries such as `2010-08-26-17-16-57`, `2010-09-16-11-16-59`, `2010-09-19-00-11-59` **and** `2010-09-19-00-16-59` on the same day, `2010-09-20-00-06-59` **and** `2010-09-20-00-16-59`, `2010-09-21-00-11-59` **and** `2010-09-21-00-16-59`, `2010-09-21-06-09-29` **and** `2010-09-21-06-16-59`, `2010-09-21-12-01-59` **and** `2010-09-21-12-16-59`. — frame index embedded in [JHUAPL EUV Synchronic Maps](https://solar.jhuapl.edu/Data-Products/EUV-Synchronic-Maps.php)
  ⇒ **Near-duplicate frames exist for the same nominal epoch** (two frames minutes apart), and some epochs are shifted by up to an hour (17 UT instead of 18, 11 UT instead of 12). This also explains counts above the nominal 4/day.
- **File counts are not a clean multiple of 4/day**: `euvi_aia/195/` holds 7224 PNGs over 2010-08-15 → 2016-01-04 (≈1969 days ⇒ 7876 nominal slots), i.e. ~8% short even before accounting for the duplicates above. — measured 2026-12-14 from https://solar.jhuapl.edu/secchi/EUV_synchronic/euvi_aia/195/
- **The instrument mix changes silently with time and with pixel**: the composite is EUVI-A + EUVI-B until 2014-09/10 and EUVI-A + AIA after; AIA is only sought after 2010-05-13 (routine version 20); and within one frame the source instrument varies pixel-by-pixel by the disk-center rule. **No per-pixel provenance channel is recorded anywhere.** — https://sohoftp.nascom.nasa.gov/solarsoft/stereo/ssc/idl/beacon/ssc_euvi_synoptic.pro
- **Processing-version changes over the mission are documented only in the routine's history**, spanning Version 1 (2009-04-08) to Version 23 (2014-07-28), including substantive changes mid-series: AIA added 2010-06-22; AIA 304 scaling "improved" and 284 paired with AIA 211 on 2011-01-05; `SSC_GET_AIA_304_FACTOR` introduced 2011-02-09; a bug fix "corrected bug when at 180 degrees" on 2010-09-27; "Fix rot. bug with only 1 s/c" on 2014-10-07. — [ibid.](https://sohoftp.nascom.nasa.gov/solarsoft/stereo/ssc/idl/beacon/ssc_euvi_synoptic.pro)
- **A known production artefact in the sibling FITS**: all pre-2016 FITS carry `DATE = '2016-01-26'` and listing mtimes of 2016-01-27, i.e. a bulk reprocessing. — measured from the live listing and header, see Q3.
- **A note on the carrmaps siblings**: the NRL pipeline's own page lists unresolved issues — "Some PNGs for the COR2 images are missing when using the Quick Look Browser"; problems with "months of March, April and May 2007"; and "Reprocessing of all the maps with latest calibrations and correction of defaults when possible" still listed as Upcoming as of a 2019 status note. — [SECCHI Synoptic Maps](https://secchi.nrl.navy.mil/index.php/synoptic-maps)

### Inferences
- **Practical QC list for ingesting the PNGs:** (1) parse the filename timestamp and de-duplicate epochs that fall within, say, 30 min of each other, keeping the one nearest the nominal hour; (2) flag frames whose timestamp deviates >30 min from 00/06/12/18; (3) reconstruct the expected seam loci from ephemerides and mask/flag ARs that straddle them; (4) build a per-frame coverage mask from the un-filled (NaN→background) pixels rather than assuming full 360°; (5) treat the 2010-05-13 (AIA on), ~2011-02 (360° closure), 2014-08/09 (B ends) and ~2016-01 (reprocessing boundary in the FITS sibling) as candidate changepoints and test catalog statistics for steps across them.
- The duplicate/off-hour frames are most likely the routine having run on a different "most recent matched pair" than the nominal one — a scheduling artefact, not corrupted data. Unverified.
- **Strong recommendation:** if the catalog's measurements are intensity-based at all, use the 304 Å FITS (linear DN/s) rather than the PNGs, and use the PNGs only for the 195/284 Å channels where no FITS exist — and there, restrict to morphology/detection rather than photometry.

### Gaps
- I did not systematically enumerate missing/duplicate frames across all six PNG directories; I verified the mechanism and gave one channel's count. A full inventory is a cheap local job once the listings are downloaded.
- No provider-published list of known issues, missing frames, or processing-version boundaries exists for the PNG product — I searched and found none. Everything in this section is reconstructed from source code, directory listings and the one refereed user paper.
- I could not read `scc_bytscl.pro` (404 on the SolarSoft web mirror), so the exact PNG→DN/s inverse remains underdetermined from public sources; it is in the SSW tarball (`$SSW/stereo/secchi/idl/display/`).

---

## Working URL summary (all checked 2026-12-14)

| What | URL | Status |
|---|---|---|
| APL product description page | https://solar.jhuapl.edu/Data-Products/EUV-Synchronic-Maps.php | live |
| PNG `m360` families | https://solar.jhuapl.edu/secchi/EUV_synchronic/ | live |
| **304 Å FITS archive (3601×1801, DN/s, 2010-05-13→2024-03-31, ~4433 files, ~110 GB)** | **https://solar.jhuapl.edu/secchi/jpl/euvisdo_maps_carrington/304fits/** | **live** |
| Sine-latitude browse sibling | https://solar.jhuapl.edu/secchi/jpl/euvisdo_maps_carrington_sinlat/ | live |
| NRL per-CR Carrington maps (PNG) | https://solar.jhuapl.edu/secchi/carrmaps/ | live |
| Original JPL host cited in all the papers | https://solarmuse.jpl.nasa.gov/… | **DNS failure — dead** |
| Legacy APL hostname in Hamada et al. footnote | http://sd-www.jhuapl.edu/secchi/jpl/… | **times out** |
| Map-forming source code | https://sohoftp.nascom.nasa.gov/solarsoft/stereo/ssc/idl/beacon/ssc_euvi_synoptic.pro (+ `ssc_form_euvi_synoptic.pro`, `ssc_gather_euvi_synoptic.pro`, `ssc_get_aia_304_factor.pro`) | live |
| EUVI CMAD (ATBD-equivalent) | https://stereo-ssc.nascom.nasa.gov/publications/CMAD/secchi/STEREO_SECCHI_EUVI_CMAD.pdf | live (HTTP 200) |
| PSI calibrated synchronic EUV + CH maps | https://www.predsci.com/chd/ | per search results, not fetched |
| Benchmark AR catalog (Hamada et al. 2024) | https://doi.org/10.3847/1538-4357/ad8636 ; doi:10.7910/DVN/8ZKY8Z ; https://github.com/Amr1001Hamada/Global_and_FarSide_AR | live / repository name unverified |
| SunPy multi-spacecraft mosaic example | https://docs.sunpy.org/en/stable/generated/gallery/map_transformations/reprojection_aia_euvi_mosaic.html | live |

Local working copies from this session (scratch, may be cleared): `/tmp/claude-8132/s/588880088203/scratchpad/ssc_euvi_synoptic.pro`, `/tmp/claude-8132/s/588880088203/scratchpad/ssw/`, `/tmp/claude-8132/s/588880088203/scratchpad/liewer2017.txt`, `/tmp/claude-8132/s/588880088203/scratchpad/l304.html` (full 304fits directory listing), `/tmp/claude-8132/s/588880088203/scratchpad/hdr.fts` (first 28.8 kB of a sample map).

# EUV brightness as a quantitative proxy for photospheric magnetic flux, AR area and sunspot presence (2010–2016)

Scope note: the target application is an 8-bit, ~0.36°/pixel full-Sun composite Carrington map at 6-hour cadence built from EUVI-A + EUVI-B + AIA. Throughout, I flag which published relations survive that loss of radiometric fidelity and which do not. Items I could not verify from a primary source are marked **[UNVERIFIED]**.

---

## Q1. Published relationship between EUV/UV intensity and photospheric unsigned magnetic flux

### Takeaway
There is a robust, decades-old power-law ("flux–luminosity") relation between emission and photospheric unsigned flux, but the exponent is strongly band-dependent: ~1.1–1.2 for soft X-rays (near-linear), and distinctly **sub-linear (~0.5–0.7)** for chromospheric/transition-region diagnostics including He II 304 Å. There is exactly one widely used, explicitly calibrated **304 Å ↔ |Φ| relation** — Ugarte-Urra et al. (2015) — and it is the single most directly applicable result for this project.

### Cited Findings

**The 304 Å–flux relation (the key result for this project)**
- Ugarte-Urra, Upton, Warren & Hathaway (2015), *ApJ* 815, 90, derive for ten tracked active regions: `log(I_AIA304) = A + B·log|Φ|` with **B = 0.71 ± 0.01** and **A = −8.41 ± 0.15**, where I_AIA304 is the AR-integrated intensity in DN/s and Φ is the HMI total unsigned flux in Mx — [arXiv:1511.04030](https://arxiv.org/abs/1511.04030)
- Their segmentation: an **AIA 304 threshold of 85 DN/s/pixel** separates AR pixels from quiet Sun; in the magnetograms only |B| > 20 G is counted; field of view 215″–325″ per region (10000″×11000″ for AR 11672); 1-hour cadence, tracked limb-to-limb — [arXiv:1511.04030](https://arxiv.org/abs/1511.04030)
- **Threshold sensitivity is explicitly tested**: they repeat the fit with AIA thresholds of 5, 85 and 190 DN/s and HMI thresholds of 20, 40 and 80 G. "While the slopes of the power law can change significantly in all those permutations due to the added or reduced 304 Å counts and magnetic fluxes, the correlation coefficients are larger than 0.90 in all of them." Their adopted case has **r = 0.96**. For the 40 G and 80 G cases the coefficients become **A = −7.69, B = 0.68** and **A = −6.83, B = 0.64** respectively — [arXiv:1511.04030](https://arxiv.org/abs/1511.04030)
- They also publish the **STEREO-heliographic-map → AIA intensity bridge** needed to apply the relation to a remapped product: `log(I_AIA304) = C + D·log(I_HG304)` with **C = −0.9 ± 0.3** and **D = 1.11 ± 0.04** — [arXiv:1511.04030](https://arxiv.org/abs/1511.04030)
- Accuracy of the resulting flux estimate: "The flux can be consistently predicted within a factor of 2," with precision remaining "rather constant" as a function of time since peak intensity — [arXiv:1511.04030](https://arxiv.org/abs/1511.04030)
- They corrected AIA 304 for time-dependent degradation using the instrument team's standard SSW processing before fitting — [arXiv:1511.04030](https://arxiv.org/abs/1511.04030)
- Their physical argument for preferring 304: "The 304 Å emission is better than other lines at tracking flux evolution. It is formed closer to the solar surface than other EUV and X-ray lines, which extend over larger volumes in the atmosphere and are more sensitive to transient energetic events" — [arXiv:1511.04030](https://arxiv.org/abs/1511.04030)

**Soft X-ray / coronal relations (near-linear)**
- Fisher, Longcope, Metcalf & Pevtsov (1998), *ApJ* 508, 885: from 333 vector magnetograms (Haleakala Stokes Polarimeter) with cotemporal Yohkoh/SXT images, 1991–1995, **L_X ≈ 1.2 × 10²⁶ erg s⁻¹ (Φ_tot/10²² Mx)^1.19**; L_X correlated best with total unsigned flux among the global magnetic variables tested — [ApJ 10.1086/306435](https://iopscience.iop.org/article/10.1086/306435)
- Fisher et al. found **no evidence that magnetic twist or shear contributes additional heating** beyond total flux — [arXiv:2610.17972](https://arxiv.org/pdf/2610.17972)
- **Normalization caveat**: the Fisher et al. L_X values were later reduced by a factor of 4 to correct an incorrect conversion of Yohkoh half-resolution images to full resolution; this "does not affect any of the correlation studies" but does affect absolute normalization — [Linsky review PDF](https://jila.colorado.edu/~jlinsky/16398.web.pdf)
- Pevtsov et al. (2003), *ApJ* 598, 1387, "The Relationship Between X-ray Radiance and Magnetic Flux": quiet regions, X-ray bright points, active regions, disk averages and active stars together follow a power law spanning **~12 orders of magnitude in flux**, described as very nearly linear with significant scatter — [Linsky review PDF](https://jila.colorado.edu/~jlinsky/16398.web.pdf); [CU Experts record](https://experts.colorado.edu/display/pubid_270077)
- Secondary sources quote the Pevtsov exponent as **~1.15** ([arXiv:1203.0241](https://arxiv.org/pdf/1203.0241)) and as **1.13 ± 0.05** ([arXiv:1404.2733](https://arxiv.org/pdf/1404.2733)). The 1.13 figure uses Zeeman-broadening flux for the stellar points, so the two are not strictly interchangeable. **I did not retrieve the published ApJ text to adjudicate; treat the exact exponent as [UNVERIFIED] at the ±0.02 level.**

**Chromospheric / TR relations (sub-linear), and how they vary with feature class**
- Barczynski, Peter, Chitta & Solanki (2018), *A&A* 619, A5 (arXiv:1807.02372): the emission–|B| relation is nonlinear "irrespective of spatial resolution or whether we investigate active regions, plage areas, quiet Sun, or coronal holes," with power-law index **below one**, so the relation **flattens at higher field strength** — [A&A abstract](https://www.aanda.org/articles/aa/abs/2018/11/aa31650-17/aa31650-17.html); [ar5iv full text](https://ar5iv.labs.arxiv.org/html/1807.02372)
- Barczynski et al. regions/resolutions: AR 11850 (24 Sep 2013), quiet Sun (13 Oct 2013), coronal hole (12 Oct 2013); binned at 0.5, 1.5, 3.0 and 6.0″/pixel; fits restricted to |B| ≤ 200 G with basal flux taken from pixels below 4 G — [ar5iv](https://ar5iv.labs.arxiv.org/html/1807.02372)
- Key structural result: the power-law index has a "hockey-stick" dependence on formation temperature — it drops sharply from AIA 1600 Å (log T < 3.6) to Mg II k1r (log T 3.6), then rises through k2r (3.8), k3 (3.9), C II (4.6) and Si IV (4.9). The index is nearly the same for 0.5–3″/pixel and slightly higher at coarser resolution — [ar5iv](https://ar5iv.labs.arxiv.org/html/1807.02372)
- **Plage indices are "significantly lower" than the active region as a whole**; quiet-Sun and coronal-hole indices are comparable to the AR value — [ar5iv](https://ar5iv.labs.arxiv.org/html/1807.02372)
- Spearman correlation of emission with |B| **drops monotonically with formation temperature**, roughly 0.6–0.9 across resolutions, **higher at lower resolution**, and lower for plage, lower again for quiet Sun, lowest for coronal hole — [ar5iv](https://ar5iv.labs.arxiv.org/html/1807.02372)
- Historical anchors cited by Barczynski et al.: **Schrijver et al. (1989) report a Ca II power-law exponent ≈ 0.6 for plage**, and **Loukitcheva et al. (2009a) report ≈ 0.5 for the quiet-Sun network** — [ar5iv](https://ar5iv.labs.arxiv.org/html/1807.02372)
- Schrijver (1987) is the standard citation for establishing the EUV/X-ray intensity ↔ AR total unsigned flux relation — [arXiv:1708.04324](https://arxiv.org/pdf/1708.04324)

**Why a single global exponent is dangerous**
- Fludra & Ireland (2008) derive power laws between EUV line intensities and total AR magnetic flux and caution that the **global power laws are dominated by the size of the region**, warning against inferring heating mechanisms from global power laws without knowing the flux-density distribution and instrument response — [A&A 10.1051/0004-6361:20078183](https://www.aanda.org/10.1051/0004-6361:20078183)

### Inferences
- The exponent B ≈ 0.71 means EUV 304 brightness is a **compressive** proxy: a factor-10 change in flux produces only a factor ~5 change in integrated 304 intensity. Conversely, inverting it amplifies intensity errors by 1/0.71 ≈ 1.4×, so a 20% photometric error in the composite map maps to a ~30% flux error — on top of the already-quoted factor-of-2 scatter.
- The Ugarte-Urra relation is an **integrated-intensity-over-an-AR** relation, not a per-pixel relation. It is therefore comparatively robust to an 8-bit, 0.36°/pixel map **provided the quantization does not clip the AR peaks and provided the threshold is placed on a photometrically stationary scale**. The explicit publication of the `I_HG304 → I_AIA304` bridge (D = 1.11) shows the authors themselves anticipated applying it to remapped heliographic products.
- The threshold-permutation test (r > 0.90 for every combination, but A and B moving by ~0.07 in B and ~1.6 in A) is the single most useful number for this project: **the correlation is robust but the calibration constants are not**. Any catalog that changes its threshold mid-series silently changes its implied flux calibration.
- Because the plage exponent is lower than the whole-AR exponent (Barczynski), a catalog that preferentially segments plage (which a 304 threshold does) will have a flatter effective calibration than one that captures sunspot-adjacent strong field.

### Gaps
- No published 304 Å–|B| relation measured **per pixel on a Carrington map** rather than integrated per AR. Ugarte-Urra is AR-integrated.
- No published flux–radiance calibration for the **211 Å or 284 Å** channels against |Φ| that I could locate. The Fe XII 195/193 case is covered only indirectly through Fludra & Ireland and the generic coronal relations.
- I could not retrieve the full Pevtsov et al. (2003) text; the exponent is from secondary citations.
- Loukitcheva's exponent (~0.5) is reported second-hand through Barczynski et al.; I did not retrieve the original.

---

## Q2. How well He II 304 plage area tracks sunspot area, Ca II K plage area, Mg II, F10.7 and irradiance

### Takeaway
The best-quantified analogue is the **Ca II K plage ↔ sunspot area** relation, which is clearly **sub-linear (power law, exponent ~0.35 daily / ~0.78 annual against sunspot area)** with a plage-to-spot area ratio of ~17–21. I found **no published paper that directly measures He II 304 plage *area* against sunspot area, Ca II K plage area or Mg II over a solar cycle** — this is a real gap in the literature and should be stated as such in the report.

### Cited Findings

**Ca II K plage area vs sunspot area (the closest published analogue)**
- Chatzistergos, Ermolli, Krivova, Barata, Carvalho & Malherbe (2022), *A&A* 667, A167, "Scrutinizing the relationship between plage areas and sunspot areas and numbers": daily values give **p_a = (0.34 ± 0.09) × s_a^(0.35 ± 0.08) − (0.004 ± 0.008)** where areas are projected fractions of the disc — [arXiv:2209.07077](https://arxiv.org/abs/2209.07077); [A&A 10.1051/0004-6361/202244913](https://www.aanda.org/10.1051/0004-6361/202244913)
- Against group sunspot number: **p_a = (0.005 ± 0.001) × s_gn^(0.86 ± 0.06) + (0.004 ± 0.001)** — [arXiv:2209.07077](https://arxiv.org/abs/2209.07077)
- A power law fits far better than a linear relation: RSS/DOF **0.066 (power law) vs 0.604 (linear)** for MEA20 sunspot areas; 0.078 vs 0.114 for CEA17 group numbers (their Table 4) — [arXiv:2209.07077](https://arxiv.org/abs/2209.07077)
- **Annual** values: exponent **0.78 ± 0.06** against MEA20 sunspot areas; against sunspot-number series the exponents are ISNv1 0.87, ISNv2 0.94, SvSc16 1.03, CEA17 1.12 (their Table 5). Against group numbers the annual relation is "to a good approximation linear" — [arXiv:2209.07077](https://arxiv.org/abs/2209.07077)
- **Plage-to-spot area ratio**: annual average **17 ± 4** (range ~6–30); daily average **21 ± 11** (range ~0.6–147). Their Sect. 3.3 quotes 18 for the CEA20 composite — [arXiv:2209.07077](https://arxiv.org/abs/2209.07077)
- **Cycle-strength dependence**: the sunspot-area power-law exponent *decreases* with cycle-averaged sunspot area (slope ≈ −53.3 ± 4.0); for group numbers the exponent increases weakly (0.021 ± 0.003). Accounting for this gives only small reconstruction improvements — [arXiv:2209.07077](https://arxiv.org/abs/2209.07077)
- **Bandwidth dependence**: narrower-bandwidth Ca II K archives (0.15–0.2 Å) show steeper relations than broad ones (2.5 Å); the exponent tends to increase with nominal bandwidth, with high scatter (Cycle 23 only) — [arXiv:2209.07077](https://arxiv.org/abs/2209.07077)
- Reconstruction skill: MEA20 + power law gives RMS difference 0.009 with correlation **0.83**; CEA17 GSN + power law gives 0.0079 and **0.88** — [arXiv:2209.07077](https://arxiv.org/abs/2209.07077)
- The underlying plage-area composite analyses **>290,000 full-disc Ca II K observations from 43 datasets spanning 1892–2019**, with the composite built from 38 archives — [arXiv:2005.01435](https://arxiv.org/abs/2005.01435)
- The ratio of plage area to sunspot number was roughly constant, ≈ **0.0043**, at all activity maxima from Cycles 15 to 23 — [arXiv:2209.07077](https://arxiv.org/abs/2209.07077)

**Irradiance proxies**
- Toriumi, Airapetian, Namekata & Notsu (2022), *ApJS* 262, 46, "Universal Scaling Laws for Solar and Stellar Atmospheric Heating: Catalog of Power-law Index between Solar Activity Proxies and Various Spectral Irradiances" — proxies are **total magnetic flux, total sunspot number, total sunspot area, and F10.7**; lines span log(T/K) = 6–7 (corona) to ≈4 (chromosphere) — [arXiv:2208.10511](https://arxiv.org/abs/2208.10511), DOI [10.3847/1538-4365/ac8b15](https://doi.org/10.3847/1538-4365/ac8b15). **This is the right source for per-line power-law indices vs proxies, including He II 304 and Fe lines, but I did not retrieve the catalog tables; the specific He II 304 index is [UNVERIFIED] here.**
- A search snippet attributes to this catalog a **correlation coefficient 0.923 (N = 2998) for He II 304 Å** and **0.949 (N = 3120) for Mg II k**, but the pairing with a specific proxy was not confirmed in the snippet — **[UNVERIFIED]** — [arXiv:2208.10511](https://arxiv.org/pdf/2208.10511)
- Viereck et al. (2001) report the **Mg II core-to-wing ratio is a better proxy than F10.7 for 25–35 nm EUV**, the band that contains He II 30.4 nm — [EarthRef record](https://earthref.org/ERR/7356/)
- The **S10.7 proxy is dominated by He II 30.4 nm emission**, which physically links the two indices — [arXiv:1910.12964](https://arxiv.org/pdf/1910.12964)
- Caution on 304 absolute calibration: the He II 304 Å line "had a calibration error of about a factor of two for roughly forty years," corrected only by recent CDS and EVE measurements; the Mg II index is described as a very good proxy for hotter coronal lines — [arXiv:2504.08463](https://arxiv.org/html/2504.08463v1)
- Long-term EUV level change between minima: SOHO/SEM showed ~**15% decrease** between the 1996 and 2008 minima; Didkovsky & Gurman report the He II band level **15 ± 6% lower** in the Cycle 23/24 minimum than in Cycle 22/23 — [arXiv:1103.4933](https://arxiv.org/pdf/1103.4933); [arXiv:1305.2230](https://www.arxiv.org/pdf/1305.2230)

### Inferences
- If a 304 Å plage-area series behaves like the Ca II K plage-area series, expect it to track sunspot area **sub-linearly with an exponent near 0.35 (daily) and ~0.8 (annual)**, and a plage/spot area ratio around 15–20. A catalog that reports a near-linear EUV-area-vs-sunspot-area relation should be treated as suspicious (likely a threshold artifact).
- The strong **bandwidth dependence** of the Ca II K exponent is a direct warning for the EUV case: the AIA/EUVI bandpasses differ (AIA 193 vs EUVI 195; AIA 211 vs EUVI 284 are *different lines entirely*), so an EUV-area exponent measured from a mixed-instrument composite inherits an analogous, uncorrected systematic.
- The 2010–2016 window spans Cycle 24 rise and maximum only. The cycle-strength dependence of the exponent (Chatzistergos) therefore cannot be calibrated out from this window alone.

### Gaps
- **No published He II 304 plage-*area* time series validated against sunspot area, Ca II K plage area, Mg II or F10.7 over a cycle.** The 304 literature works with *intensity* (Ugarte-Urra) or with *binary activity masks* (Broock et al.), not with a calibrated area index.
- No correlation coefficient found linking 304 plage area to total solar irradiance or EUV irradiance.
- Saturation behaviour of 304 plage area at cycle maximum is undocumented.

---

## Q3. Center-to-limb variation in 304, 195/193, 211/284 and how map builders correct it

### Takeaway
The authoritative, directly applicable reference is **Caplan, Downs & Linker (2016)**, who built exactly this kind of product — 6-hour-cadence synchronic maps from EUVI-A/B 195 + AIA 193 over 2010–2014 — and published both a data-derived limb-brightening correction (LBCC) and inter-instrument transform (IIT) with validation statistics. 304 Å is the band *least* affected by limb brightening; the Fe bands are the most affected. **I found no published table of CLV coefficients for 304/211/284**; Caplan et al. distribute their β(μ), y(μ) tables as data rather than printing them.

### Cited Findings

**Caplan, Downs & Linker (2016), *ApJ* 823, 53** — [DOI 10.3847/0004-637X/823/1/53](https://doi.org/10.3847/0004-637X/823/1/53); [arXiv:1510.04718](https://arxiv.org/abs/1510.04718); [ar5iv full text](https://ar5iv.arxiv.org/html/1510.04718)
- Inputs: synchronized EUVI-A 195, EUVI-B 195 and AIA 193, 2048×2048 (AIA binned to match), **6-hour cadence, 2010 June 10 – 2014 Aug 18** (Sect. 2 states June 2010 – Oct 2014 with 6051 frames per instrument; the paper does not reconcile these). Preprocessing = PSF deconvolution + data-derived CLV correction + inter-instrument normalization
- **LBCC derivation**: from one-year running time averages at 6-hour cadence, binned in μ = cos θ. Disk-center reference strip is within ±π/64 (≈2.8°); Δμ ≈ 0.06 outside the center bin; 15 μ-bins in their example; 300 intensity bins in the histograms. Data used only to r = R_⊙ (μ = 0.14037), extrapolated to R₀ = 1.01 R_⊙
- **Functional forms**: intensity-independent `L(μ) = I(μ) − I₀` (their Eq. 1), applied as `I′ = I − L`; and the preferred **intensity-dependent** form `I₀ = β(μ)·I(μ) + y(μ)` (Eq. 5), equivalently `L(μ, I₀) = (1/β − 1)·I₀ − y/β` (Eq. 6). Fitting is a least-squares match of normalized histograms via Nelder–Mead simplex
- **Inter-instrument transform**: `I_a = α·I_b + x` (Eq. 7), applied *after* the LBCC, with a one-year window, latitude limit ±75.3°, 400 intensity bins, relative tolerance 10⁻⁴; computed for STB→STA and AIA→STA from 2010-12-21 to 2014-02-17 at 6-hour cadence. The factors vary with time but the changes are described as "small"
- **Validation (their Table 1, μ₀ > 0.4, whole dataset)** — percent difference of peak distribution median (Dpdm) and normalized RMS difference, before → after correction:

| Pair | Dpdm before | Dpdm after | NRMSD before | NRMSD after |
|---|---|---|---|---|
| AIA–STA | −10.81% | 0.05% | 0.15 | 0.11 |
| AIA–STB | −13.80% | −0.31% | 0.18 | 0.11 |
| STA–STB | 4.03% | 0.67% | 0.11 | 0.10 |

- **Projection**: full-Sun maps use a **sin(latitude)–longitude (equal-area) grid**, not equirectangular in latitude; the number of sin(ζ) points equals the maximum number of disk-image pixels along a vertical centered cut
- Detection is a simplified **variable-connectivity two-threshold region-growing** segmentation (`ezseg`), distributed in FORTRAN/OpenMP and CUDA C with a MATLAB driver `euv2chm`
- **Data products** (synchronic EUV + coronal-hole maps at 6-hour cadence, LBCC tables for EUVI-A/B 195 and AIA 193, IIT factors, `ezseg`): **[predsci.com/chd](http://www.predsci.com/chd)**
- The paper gives **no printed AIA/EUVI limb-brightening factors or percentages**; magnitudes appear only in their Figs. 5, 8, 9, 11. It notes the effect is "much larger towards the limb" and that the AIA curve "differs noticeably" from STA/STB
- **The paper does not discuss instrument degradation.** It handles time variation by recomputing LBCC and IIT on a running one-year window, attributing the need to a "data-driven approach"

**CLV behaviour by band**
- A multi-instrument limb study reports that "all other IRIS mosaics and AIA filtergrams (except AIA 304 Å) show … more or less obvious center-to-limb brightening, with the Si IV mosaics and the hotter AIA bands being the most conspicuous" — i.e. **304 is the least CLV-affected EUV band; 171/193/211 are the most** — [arXiv:1906.09497](https://arxiv.org/pdf/1906.09497)
- The same work corrects CLV "through a standardized empirical method which take[s] into account the center-to-limb trend of each waveband/wavelength," and reports that "the cubic function fits very well the observed average center-to-limb variation of intensities" — [arXiv:1906.09497](https://arxiv.org/pdf/1906.09497)
- A 2025 AIA analysis finds that with the CCD response corrected, the CLV of quiescent-Sun intensity vs μ is well described by a **linear function**, and notes that quiescent and plage emission from the lower atmosphere is subject to CLV (citing Brekke & Kjeldseth-Moe 1994) — [A&A aa60462-26](https://www.aanda.org/articles/aa/pdf/forth/aa60462-26.pdf)
- Coronal-hole segmentation reviews note that a strict intensity threshold "may not adequately segment CHs as the intensity of CH regions within solar EUV observations can vary as a result of both intrinsic and extrinsic properties including limb brightening, stray light from nearby" structures — the same logic applies to AR thresholds — [arXiv:2501.13211](https://arxiv.org/pdf/2501.13211)

### Inferences
- The AIA–STEREO median offsets of **−10.8% and −13.8% before correction, reduced to <0.5% after** (Caplan Table 1) set the realistic scale of what inter-instrument normalization buys for a three-instrument composite. On an 8-bit map, a 10–14% systematic offset is ~25–35 DN of 255 — far above quantization noise and therefore the dominant error if left uncorrected.
- The residual **NRMSD of 0.11 even after correction** is the floor: inter-instrument agreement is good in the median but the *distributions* still differ by ~10%. A fixed intensity threshold placed near a distribution shoulder will therefore produce different area for AIA vs EUVI pixels on the same map.
- Caplan et al.'s choice of a **sin-latitude (equal-area) grid** is deliberate and avoids the cos(lat) weighting problem entirely (see Q6). An equirectangular 0.36°/pixel map does not have that property and must weight explicitly.
- Because 304 has the weakest CLV and 193/195 the strongest, a 304-based catalog needs a smaller (and hence less error-prone) CLV correction — a practical argument for 304 in a low-fidelity composite.

### Gaps
- **No published CLV coefficient table for 304, 211 or 284 Å.** Caplan et al. cover only 193/195 and distribute coefficients as data files, not in print.
- No published quantification (as a number or percentage) of the limb-brightening amplitude in AIA 193 or EUVI 195 that I could extract; it exists only in Caplan et al.'s figures.
- Off-limb masking and annulus-normalization practice is not documented in any source I retrieved beyond the generic statement that Caplan et al. use data only to r = R_⊙ and extrapolate to 1.01 R_⊙.

---

## Q4. How EUV-bright regions map onto NOAA active region numbers

### Takeaway
EUV detections systematically **outnumber** NOAA regions, because NOAA assigns a number only when sunspots are present. The best quantified statement in the 2010–2016 era comes from the far-side helioseismology literature: roughly **95% of seismically detected regions show an EUV brightening, but only ~50% of EUV brightenings have a seismic counterpart** — i.e. EUV brightness is a much lower bar than a strong magnetic/sunspot region.

### Cited Findings
- Verbeeck, Delouille, Mampaey & De Visscher (2013), *Sol. Phys.* 283, 67–95, DOI [10.1007/s11207-011-9859-6](https://doi.org/10.1007/s11207-011-9859-6): "**NOAA counts are lower than both [SMART and SPoCA] because NOAA only assigns a region when sunspots are present**" — [arXiv:1109.0473](https://arxiv.org/abs/1109.0473); [full text](https://arxiv.org/pdf/1109.0473)
- SMART reports more regions per day than SPoCA; the authors attribute this to **SPoCA merging two nearby photospheric regions into one** when projection effects make them look like a single coronal feature — [arXiv:1109.0473](https://arxiv.org/pdf/1109.0473)
- On areas: SMART AR areas were corrected for line-of-sight projection, but **SPoCA areas were presented as raw values because "coronal loop projection does not follow the same systematic trend."** The authors report good agreement between the two area series and note both vary smoothly — [arXiv:1109.0473](https://arxiv.org/pdf/1109.0473). This is a qualitative assessment; **no correlation coefficient is given**
- Overall benchmark result: **total sunspot area agreed well with NOAA and SIDC catalogues, while feature counts agreed poorly**; magnetic flux and total sunspot area were the best indicators of AR emergence — [arXiv:1109.0473](https://arxiv.org/abs/1109.0473)
- Liewer et al. (2014), *Sol. Phys.*: comparing GONG and HMI far-side predictions with STEREO EUV Carrington maps over nine months of 2011–2012, visual comparison found **EUV activity at about 90% of predicted locations** for both instruments; 9 of 27 regions were judged probably too weak to be predicted — [Springer 10.1007/s11207-014-0542-6](https://link.springer.com/article/10.1007/s11207-014-0542-6)
- Summarizing the Liewer 2012/2014/2017 series: "**about 95% of seismically detected far-side regions matched an EUV brightening, but only about 50% of EUV brightenings matched a seismic detection**" — [arXiv:1912.06736](https://web3.arxiv.org/pdf/1912.06736)
- Liewer, Qiu & Lindsey (2017): over nine months, only a **low but significant correlation between seismic signature strength and EUV intensity** — [arXiv:1709.07801](https://arxiv.org/pdf/1709.07801)
- A multi-skip acoustic imaging method found **97.3%** of detected regions above a size threshold matched a strong EUV brightening — but only for a size-thresholded subset over three months — [arXiv:1912.06736](https://web3.arxiv.org/pdf/1912.06736)
- EUV brightening is used as the *reference truth* in this literature, with the acknowledgement that seismic methods mainly detect the strongest regions — [A&A 10.1051/0004-6361/202141006](https://www.aanda.org/10.1051/0004-6361/202141006)
- Plage/spot area ratio as a quantitative anchor (Ca II K, not EUV): **annual 17 ± 4, daily 21 ± 11** — [arXiv:2209.07077](https://arxiv.org/abs/2209.07077)

### Inferences
- The ~50% figure is the most important single number for interpreting an EUV-derived catalog: **about half of what a 304/195 threshold calls an "active region" is not a strong, sunspot-bearing magnetic region.** Expect an EUV catalog to contain substantially more entries than NOAA SRS over the same period, with the excess being plage remnants, decayed ARs and enhanced network.
- The Verbeeck finding that SPoCA merges nearby regions implies an EUV catalog will also *under*-count in the opposite direction for close pairs — so count comparisons against NOAA are biased in two directions at once and area is the safer comparison statistic.

### Gaps
- **No published measurement of the offset (in degrees) between an EUV plage centroid and the sunspot-group position.** I found nothing quantifying this. Ugarte-Urra et al. fit 2D Gaussians to the 304 intensity distribution but report that estimating tilt this way "proved unreliable in general without further constraints," falling back on Joy's law γ(L) = 0.5·|L| − 0.8 ([arXiv:1511.04030](https://arxiv.org/abs/1511.04030)) — which indirectly says the EUV morphology does *not* cleanly reproduce the bipole geometry.
- No published figure for "what fraction of NOAA ARs are EUV-bright" (as opposed to the reverse direction).
- No published EUV-plage-area ÷ sunspot-group-area ratio. The 17–21 figure is Ca II K, not EUV, and should be labelled as such.

---

## Q5. Independent validation catalogs for 2010–2016

### Takeaway
Five independent, downloadable catalogs cover 2010–2016 with complementary strengths: **NOAA/SWPC SRS** (daily, sunspot-defined, operational), **DPD/HMIDD** (per-spot, foreshortening-corrected areas), **HMI SHARPs** (magnetic flux and area per tracked patch at 12-min cadence), **SMARPs** (the MDI predecessor, ends Oct 2010), **Kislovodsk** (independent ground-based), and **HEK/SPoCA** (the only EUV-native AR catalog, 4-hourly from AIA). Each has a documented bias.

### Cited Findings

**NOAA/SWPC Solar Region Summary (SRS)**
- Daily product, **1996 to present**, filename form `YYYYMMDDSRS.txt`; NCEI is the official long-term archive — [NCEI products and data](https://www.ncei.noaa.gov/products/space-weather/space-weather-prediction-center/products-and-data)
- Machine-readable path used by SunPy: `ftp://ftp.ngdc.noaa.gov/STP/swpc_products/daily_reports/solar_region_summaries/%Y/%m/%Y%m%dSRS.txt`, with an HTTPS equivalent under `ngdc.noaa.gov/stp/space-weather/swpc-products/daily_reports/solar_region_summaries/` — [sunpy SRSClient docs](https://docs.sunpy.org/en/latest/api/sunpy.net.dataretriever.SRSClient.html)
- Issued daily at **0030 UTC**; joint NOAA/USAF product — [SWPC Solar Region Summary](https://www.swpc.noaa.gov/products/solar-region-summary)
- SunPy notes that **pre-1996 data is free-form text and cannot be parsed**; 1996-onward is fixed-format — [sunpy docs](https://docs.sunpy.org/en/latest/api/sunpy.net.dataretriever.SRSClient.html)
- Known structural limit: NOAA assigns a region number **only when sunspots are present** — [arXiv:1109.0473](https://arxiv.org/pdf/1109.0473)
- NOAA ARs are detected from **relatively low-resolution continuum images** — [NSF PAR 10205105](https://par.nsf.gov/servlets/purl/10205105)

**Debrecen Photoheliographic Data (DPD) and SDO/HMI Debrecen Data (HMIDD)**
- DPD is "the first sunspot catalog containing the position and area data of all observable sunspots and sunspot groups on a daily basis"; the formal continuation of the Greenwich Photoheliographic Results — [arXiv:1606.00669](https://arxiv.org/pdf/1606.00669)
- **HMIDD** uses SDO/HMI magnetic and white-light images, **2010 onward** — the directly relevant series for this project's window — [arXiv:1612.03274](https://arxiv.org/abs/1612.03274v1)
- **Cross-calibration**: DPD daily total corrected sunspot areas are **5% smaller** than HMIDD; revised DPD daily total corrected *umbra* areas are **9% smaller** than HMIDD — [arXiv:1612.03274](https://arxiv.org/pdf/1612.03274)
- Start-date disagreement between sources: one lists DPD as 1974–, another says Debrecen continued the program from 1977 — **[UNVERIFIED]** which is correct — [arXiv:1612.03274](https://arxiv.org/abs/1612.03274v1); [arXiv:1606.00669](https://arxiv.org/pdf/1606.00669)
- Because DPD is ground-based, comparison with HMIDD also measures **how seeing influences ground-based observations** — [arXiv:1612.03274](https://arxiv.org/pdf/1612.03274)
- **Format** ([DPDformat.txt at NGDC](https://www.ngdc.noaa.gov/stp/space-weather/solar-data/solar-features/sunspot-regions/Debrecen/Debrecen_Photoheliographic_Data/DPDformat.txt)): fixed-width, three row types — `d` (daily), `g` (group), `s` (spot). Day rows carry the observing-station origin code (16 stations incl. DEBR, KANZ, MWIL, SOHO), daily sums of **projected** and **corrected** umbra (U) and umbra+penumbra (U+P) areas, Julian Date (.50000 = 0000 UT), P (position angle of solar north) and B0. Group rows carry the NOAA number (letter suffix when no standard NOAA number exists), group totals, heliographic latitude B and longitude L, longitudinal distance from central meridian (LCM), position angle, and distance from disc centre in solar radii. **Group positions are area-weighted means of the spots' U+P areas.** Spot rows add a spot number within the group
- **Units (critical)**: *projected* areas are in **millionths of the solar disc**; *corrected* areas are in **millionths of the solar hemisphere** and therefore account for foreshortening near the limb. The format document does not spell out the correction method — [DPDformat.txt](https://www.ngdc.noaa.gov/stp/space-weather/solar-data/solar-features/sunspot-regions/Debrecen/Debrecen_Photoheliographic_Data/DPDformat.txt)
- Sentinel conventions: all areas 0 means no spots observed; group totals 0 with positions 999999 indicate an intermittent phase; negative U means a fragmented umbra shares area with another spot; negative U+P means several umbrae share one penumbra — [DPDformat.txt](https://www.ngdc.noaa.gov/stp/space-weather/solar-data/solar-features/sunspot-regions/Debrecen/Debrecen_Photoheliographic_Data/DPDformat.txt)
- Parsing pitfall: the spot-row NOAA field is documented at columns 22–28 while the group-row field is at 23–28 — check against actual files
- Debrecen does **not** publish Carrington longitude in DPD; it publishes heliographic longitude L and LCM

**SDO/HMI SHARPs and MDI SMARPs**
- Bobra et al. (2014), *Sol. Phys.* 289, 3549, define the SHARP products; `hmi.Mharp_720s` defines "the geometry of a rectangular bounding box on the CCD that encloses the maximum heliographic area achieved by a patch during its lifetime" — [Springer 10.1007/s11207-014-0529-3](https://link.springer.com/10.1007/s11207-014-0529-3)
- Two flavours: `hmi.sharp_720s` provides vector data "in its original format, i.e. a direct cutout from the full-disk image with no coordinate change or interpolation"; `hmi.sharp_cea_720s` is "remapped and projected onto heliographic **cylindrical equal area** coordinates centered on the HARP" — [arXiv:1404.1881](https://arxiv.org/pdf/1404.1881); dataset DOI [10.48322/m97j-0816](https://doi.org/10.48322/m97j-0816); [NASA data catalog](https://data.nasa.gov/dataset/sharp-cylindrical-equal-area-data)
- **Definitive vs quick-look**: definitive SHARP processing "is completed only after the region rotates off the visible disk"; quick-look (NRT) products come from near-real-time data and "the size of the NRT regions will evolve with time" — [NRT CEA dataset](https://catalog.data.gov/dataset/sharp-near-real-time-cylindrical-equal-area-data); [arXiv:1404.1881](https://arxiv.org/pdf/1404.1881)
- HARPs include "active pixel" maps within the bounding boxes unique to each HARP, **even if two or more HARP bounding boxes overlap** — [arXiv:1404.1881](https://arxiv.org/pdf/1404.1881)
- Documented systematics: measurements are subject to orbital-velocity effects, limited dynamic range and sensitivity, and systematic errors; the per-pixel inversion "cannot resolve the inherent 180° azimuth ambiguity" — [arXiv:1309.2392](https://arxiv.org/pdf/1309.2392v1.pdf)
- **SMARPs**: Bobra, Wright, Sun & Turmon (2021), *ApJS* 256, 26 — SoHO/MDI-derived, **96-minute cadence**, covering every AR MDI observed **1996 January – 2010 October**. "Combined, the SMARP and SHARP databases provide a continuous, seamless set of active region data from both Cycles 23 and 24." Accessible via an open-source Python package or the JSOC web interface — [arXiv:2108.07918](https://arxiv.org/abs/2108.07918); [ApJS via NSF PAR](https://par.nsf.gov/servlets/purl/10338150); [github.com/mbobra/SMARPs](https://github.com/mbobra/SMARPs)
- **SMARP known limit**: "optical distortion in the MDI data limits the ability for high-precision alignment between the two data series" — [github.com/mbobra/SMARPs](https://github.com/mbobra/SMARPs)
- Note for this project's window: **SMARP ends October 2010**, so it overlaps only the first ~4 months of 2010–2016 and is useful for cross-era continuity, not for validation within the window

**Kislovodsk / SOON**
- Kislovodsk Mountain Astronomical Station has observed sunspots daily **since 1948**, with processed group data covering **1956–2021**; a daily group catalogue for 2010–2020 exists and has been used in ML work — [arXiv:2203.04722](https://arxiv.org/pdf/2203.04722); [arXiv:2201.05840](https://arxiv.org/pdf/2201.05840)
- **Kislovodsk vs Debrecen**: Tlatov et al. (2019), *Geomagn. Aeron.*, DOI [10.1134/S0016793219070235](https://link.springer.com/article/10.1134/S0016793219070235), report that for 1974–2018 "the number of groups [in DPD] is ~50% higher than that for the KMAS data, mainly because of a large number of groups in the DPD data with an area of 1 mdp or less"
- **SOON**: the USAF-compiled group database covering the period after the RGO program ended in 1976, from the Solar Optical Observing Network — [arXiv:1410.6281](https://arxiv.org/pdf/1410.6281)
- Mandal et al. (2020) cross-calibrated **nine archives including Kislovodsk and SOON** into a common area record 1874–2019, and note that Kislovodsk sunspot areas "are significantly (by almost 50%) underestimated as compared to RGO" — [arXiv:2004.14618](https://arxiv.org/pdf/2004.14618)

**HEK / SPoCA (the only EUV-native AR catalog)**
- The SPoCA-suite "is applied in near real time on the AIA archive and produces entries into the AR and CH catalogs of the **HEK every four hours**"; SPoCA has fed AIA AR and CH results to HEK **since September 2010** — [arXiv:1208.1483](https://arxiv.org/pdf/1208.1483)
- SPoCA's AIA AR configuration uses the **bandpasses (193, 171)**, 4 classes, the HPCM2 classifier, median-of-last-10 center values, and threshold segmentation — [arXiv:1208.1483](https://arxiv.org/pdf/1208.1483)
- SPoCA segments EUV images into active regions, coronal holes and quiet Sun — [arXiv:1109.0473](https://arxiv.org/abs/1109.0473)
- A competing ML method reports "the SPoCA model did not capture all the flaring AR activities in the presented observations" — a single-case claim by authors of a rival method, to be treated as a claim to check — [arXiv:2306.08270](https://arxiv.org/pdf/2306.08270)

**Far-side / EUV Carrington map products**
- The JPL SolarMUSE EUVI+SDO Carrington map product is referenced as `https://solarmuse.jpl.nasa.gov/data/euvisdo_maps_carrington_*` in Broock et al. (2021) — a directly comparable EUV composite Carrington map product for this era — [arXiv:2106.09365](https://arxiv.org/abs/2106.09365)
- Caplan/Predictive Science synchronic EUV + CH maps at 6-hour cadence, 2010–2014, with LBCC and IIT tables: [predsci.com/chd](http://www.predsci.com/chd)
- **Coverage limit on far-side validation**: STEREO far-side coverage is available only before **October 2014** because of spacecraft anomalies — [SWPC presentation](https://www.swpc.noaa.gov/sites/default/files/images/u59/06%20Joe%20Werne%20Official.pdf)

### Inferences
- A sensible validation stack for 2010–2016: **SRS** for sunspot-group presence/position/class (daily, operational truth for "does this EUV region have spots?"); **HMIDD/DPD** for foreshortening-corrected spot areas; **SHARP CEA** for unsigned flux (USFLUX) and tracked patch area at high cadence — the only one that gives the quantity the 304 relation actually predicts; **HEK/SPoCA** as an EUV-native baseline to benchmark detection counts and merging behaviour; **Kislovodsk** as an independent ground-based check knowing it under-counts small groups by ~50% relative to DPD and under-measures areas ~50% relative to RGO.
- The cross-catalog area discrepancies are large and must be budgeted: **DPD vs HMIDD 5–9%**, **Kislovodsk vs RGO ~50%**, **DPD vs Kislovodsk group counts ~50%**. Any claim that an EUV catalog agrees with "sunspot area" to better than ~10% is meaningless without naming the catalog.
- SHARP is the only catalog in this list that is in a **cylindrical equal-area** projection, matching Caplan's sin-latitude choice and *not* matching an equirectangular 0.36°/pixel grid. Area comparisons must go through a common area measure (see Q6).

### Gaps
- I could not retrieve the JSOC SHARP documentation page ([jsoc.stanford.edu/doc/data/hmi/sharp/sharp.htm](http://jsoc.stanford.edu/doc/data/hmi/sharp/sharp.htm) — the fetch failed on an SSL protocol error), so the **exact keyword list and units (USFLUX, AREA, AREA_ACR, NOAA_AR/NOAA_ARS/NOAA_NUM, LAT_FWT/LON_FWT, QUALITY, CONF_DISAMBIG)** are **[UNVERIFIED]** here and should be read off that page directly.
- No download URL confirmed for the Kislovodsk catalogue; I confirmed only that it exists and has been used in published work.
- Public downloadability of the SOON group database was not confirmed.
- I found no formal format specification for the SRS text layout itself (only the archive paths and the fact that it is fixed-format post-1996).

---

## Q6. Measuring area on a Carrington equirectangular map

### Takeaway
Published practice splits cleanly: map builders who care about area use an **equal-area (sin-latitude or cylindrical-equal-area) grid** (Caplan et al.; SHARP CEA), while catalogs that measure on the disk publish **projected** areas in millionths of the disc *and* **foreshortening-corrected** areas in millionths of the hemisphere (DPD). An equirectangular Carrington map is neither, and requires explicit cos(latitude) pixel weighting. The weighting arithmetic itself is elementary geometry, not a citable literature result — I flag it as derivation.

### Cited Findings
- Caplan, Downs & Linker (2016) build their full-Sun maps on a **sin(ζ)–φ grid** where ζ is latitude — an equal-area projection in which every pixel subtends the same solid angle — [ar5iv:1510.04718](https://ar5iv.arxiv.org/html/1510.04718)
- SHARP's remapped series is "remapped and projected onto heliographic **cylindrical equal area** coordinates centered on the HARP" (`hmi.sharp_cea_720s`), while `hmi.sharp_720s` keeps native CCD coordinates with no coordinate change or interpolation — [arXiv:1404.1881](https://arxiv.org/pdf/1404.1881)
- DPD distinguishes **projected areas in millionths of the solar disc** (as seen on the image) from **corrected areas in millionths of the solar hemisphere**, which "account for foreshortening near the limb." The format document does not spell out the correction method — [DPDformat.txt](https://www.ngdc.noaa.gov/stp/space-weather/solar-data/solar-features/sunspot-regions/Debrecen/Debrecen_Photoheliographic_Data/DPDformat.txt)
- DPD group positions are **area-weighted means of the constituent spots' U+P areas** — the published convention for a group "position" — [DPDformat.txt](https://www.ngdc.noaa.gov/stp/space-weather/solar-data/solar-features/sunspot-regions/Debrecen/Debrecen_Photoheliographic_Data/DPDformat.txt)
- Far-side seismology uses the **millionth of hemisphere (μHem)** as its area unit, so that seismic strength is given in μHem·rad — [arXiv:2106.09365](https://arxiv.org/abs/2106.09365)
- Verbeeck et al. (2013) made exactly this choice explicitly: SMART (photospheric) areas were **corrected for line-of-sight projection**, but SPoCA (coronal) areas were left **raw**, "because coronal loop projection does not follow the same systematic trend" — [arXiv:1109.0473](https://arxiv.org/pdf/1109.0473)
- Ugarte-Urra et al. note a related map-construction subtlety: "While making the heliographic maps we tuned the rotation rate to the latitude of the region; the maps produced by the SFT model are made at the Carrington rotation rate, thus active regions can rotate out of a fixed longitude." They found rotation of flux out of the integration box was not a major error source, but that **enlarging the integration area for the weakest region (NOAA 11672) increased the flux because background quiet-Sun flux carried more weight** — [arXiv:1511.04030](https://arxiv.org/abs/1511.04030)

### Inferences (derivations, not citations — flag as such in the report)
- On an equirectangular Carrington map of pixel size Δ (here 0.36° in both axes), the solid angle of a pixel at latitude θ is **ΔΩ = Δλ·Δθ·cos θ** in steradians (with Δλ, Δθ in radians). Summing raw pixel counts without the cos θ factor **over-weights high latitudes**. At θ = 60° the error is a factor of 2; at the AR belt (|θ| ≲ 30°) the factor is cos 30° = 0.866, so a naive pixel count over-states a 30°-latitude AR's area by ~15% relative to an equatorial one of the same true size.
- Unit conversions (elementary, from R_⊙ = 696 Mm): the hemisphere subtends 2π sr and has area 2πR_⊙² ≈ 3.04 × 10¹² km², so **1 μHem ≈ 3.04 × 10⁶ km² ≈ 2π × 10⁻⁶ sr ≈ 6.28 × 10⁻⁶ sr**. Converting an equirectangular pixel sum to μHem: μHem = (Σ cos θ_i · Δλ · Δθ) / (2π) × 10⁶. Square degrees are a trap: a "square degree" on the sphere is not a fixed area, so square-degree areas are only meaningful if already cos-weighted.
- **The deeper pitfall is not the weighting but the comparison.** DPD/SRS "corrected" areas are *disk-measured and then divided by the foreshortening factor* — they correct a photospheric, optically-thin-at-the-surface structure. An EUV plage area measured on a Carrington map is the *projection of an optically thin, vertically extended emitting volume* onto the sphere. Verbeeck et al.'s decision not to project-correct SPoCA areas is the published acknowledgement that these two quantities are not the same measurement and should not be assumed to differ only by a geometric factor. The practical consequence: an EUV area measured near the limb is inflated by the vertical extent of the emission, and that inflation is *larger* in 193/195/211 (coronal, extended) than in 304 (chromospheric/TR, low-lying).
- Ugarte-Urra's observation about the weakest region is a quantitative warning for threshold-based area on a low-dynamic-range map: for weak regions the integrated signal is dominated by how much quiet Sun the aperture admits, so area and flux estimates for weak regions are threshold-dominated, not signal-dominated.

### Gaps
- No published paper I found gives a quantitative bias estimate for comparing EUV-map-measured areas against disk-measured foreshortening-corrected sunspot areas. Verbeeck et al. flag the problem but do not quantify it.
- The DPD foreshortening correction method is not documented in the format file; it would need to be read out of Győri, Baranyi & Ludmány (2011).

---

## Q7. Non-stationarity: quiet-Sun background drift and instrument degradation 2010–2016

### Takeaway
A fixed intensity threshold is demonstrably non-stationary over 2010–2016. There is direct published evidence that the **optimal 304 Å threshold for STEREO/SDO activity masks drifts linearly with date**, attributed partly to detector degradation. AIA has a well-maintained, documented correction (`aiapy`/`aia_bp_corrections.pro`); **EUVI has no comparably documented long-term degradation curve in the literature I found**, and published practice is to tie EUVI to AIA with a time-dependent scaling factor.

### Cited Findings

**Direct evidence of threshold drift in exactly this kind of product**
- Broock, Felipe & Asensio Ramos (2021), *A&A*, "Performance of solar far-side active regions neural detection": they build EUV activity masks from **STEREO/SDO 304 Å composite Carrington maps** and determine the best threshold by matching to HMI magnetogram masks (magnetogram resized, Gaussian-smoothed on |B|, **25 G threshold** for feature determination; the EUV image is square-root transformed, resized and Gaussian smoothed). "**We found that the ideal EUV threshold depends on the date of the observations. The threshold shows a clear trend with date with negative slope. No clear trend though is found with proxies of activity like the number of sunspots. This trend could be due to the degradation of the STEREO detectors over time.**" — [arXiv:2106.09365](https://arxiv.org/abs/2106.09365)
- The same authors offer a second, non-instrumental explanation: "although photospheric active regions have a huge effect on the EUV irradiance, they do not explain the whole emission. Approximately 80% of the total solar irradiance is due to photospheric magnetic activity, but chromospheric and coronal processes need to be taken into account, being those especially relevant on the EUV part of the spectrum" — [arXiv:2106.09365](https://arxiv.org/abs/2106.09365)
- They cite Ugarte-Urra et al. (2015) for the proposition that 304 Å images "show a good correlation with magnetic flux maps" — [arXiv:2106.09365](https://arxiv.org/abs/2106.09365)

**AIA degradation correction**
- `aiapy.calibrate.degradation` "returns a correction to account for time-dependent degradation of the instrument," adapted directly from `aia_bp_corrections.pro` in SolarSoft. The correction normalizes to the calibration epoch closest to the observation time, then interpolates within that epoch; inputs come from the `aia.response` series in JSOC or a user-supplied table — [aiapy degradation API](https://aiapy.readthedocs.io/en/stable/api/aiapy.calibrate.degradation.html)
- `aiapy.calibrate.correct_degradation` divides observed intensity by the correction factor; the corrected image is what the telescope would have taken **at the first calibration epoch** — [aiapy correct_degradation API](https://aiapy.readthedocs.io/en/latest/api/aiapy.calibrate.correct_degradation.html); [gallery example](https://aiapy.readthedocs.io/en/stable/generated/gallery/skip_correct_degradation.html)
- The AIA team models transmission change vs time following Boerner et al. (2012); the correction parameter table is publicly available via JSOC. The **335 Å channel is the standard demonstration case because it has degraded most**; in the gallery example uncorrected intensity decreases monotonically while corrected intensity recovers to pre-2011 values by 2020 — [aiapy instrument degradation gallery](https://aiapy.readthedocs.io/en/stable/generated/gallery/instrument_degradation.html)
- An independent CNN-based cross-check reproduces "the degradation corrections derived from the sounding-rocket cross-calibration measurements within the experimental measurement uncertainty" — [A&A aa40051-20](https://www.aanda.org/articles/aa/abs/2021/04/aa40051-20/aa40051-20.html); [arXiv:2012.14023](https://arxiv.org/pdf/2012.14023)
- Magnitude of the 304 problem specifically: a cross-calibration study of EUV instruments reports a long-term drop in **SDO/AIA 304 Å sensitivity**, attributed in part to contamination, noting "a thin layer of contamination might easily attenuate the 304 Å by a factor of two without having a noticeable effect on the 94 Å" — [arXiv:1307.8045](https://arxiv.org/pdf/1307.8045)

**EUVI degradation**
- EUVI "follows the same photometric calibration procedures as other EUV telescopes," converting raw DN to photon units following Dere et al. (2000) — [STEREO SECCHI EUVI CMAD](https://stereo-ssc.nascom.nasa.gov/publications/CMAD/secchi/STEREO_SECCHI_EUVI_CMAD.pdf) (I could not extract this PDF's text; this statement is from the search index — **[UNVERIFIED]** against the document itself)
- A far-side ML study states that "both of the STEREO-A and STEREO-B EUVI instruments also suffered gradual degradation, and the two instruments might have experienced different levels of degradation," and corrects for it by **matching EUVI fluxes to SDO/AIA with a time-dependent scaling factor** — [arXiv:2211.12666](https://arxiv.org/pdf/2211.12666)
- Caplan et al.'s implicit treatment: their inter-instrument transform factors are recomputed on a **running one-year window** rather than fixed, which absorbs slow degradation even though the paper does not name it as such — [ar5iv:1510.04718](https://ar5iv.arxiv.org/html/1510.04718)

**Solar-cycle drift of the quiet-Sun EUV background**
- A synoptic-map study found that "**AIA median intensities have calibration and degradation problems**" and reported **no solar-cycle variation of EUV intensities for Cycle 24**, whereas their EIT median intensities rose from 1996 to a maximum and then fell — [arXiv:1712.01522](https://arxiv.org/pdf/1712.01522)
- Kamio & Mariska, using Hinode/EIS spectra 2006–2011, concluded that **heat input to the quiet corona varies with the activity cycle**, while noting that EIS sensitivity decreases over time and complicates trend work — [arXiv:1204.5575](https://arxiv.org/pdf/1204.5575)
- Between-minima EUV level change: SOHO/SEM showed ~**15% decrease** from the 1996 to the 2008 minimum; Didkovsky & Gurman report the He II band **15 ± 6% lower** in the Cycle 23/24 minimum than in Cycle 22/23 — [arXiv:1103.4933](https://arxiv.org/pdf/1103.4933); [arXiv:1305.2230](https://www.arxiv.org/pdf/1305.2230)
- A secondary source (Phys.org summary of an AIA study, authors not named) reports quiet-corona mean temperature rising from ~1.4 to ~1.8 MK and emission measure rising ~50% from minimum to maximum — **[UNVERIFIED]**, secondary — [phys.org](https://phys.org/news/2017-07-nasa-solar-dynamics-observatory-clues.pdf)

### Inferences
- Broock et al. is the strongest single piece of evidence for this project's central risk: **the correct EUV threshold for AR masks moves with date, and the drift does not track sunspot number**. Any fixed 8-bit threshold on a 2010–2016 composite will therefore produce a spurious secular trend in detected area, superposed on the real cycle.
- Because the drift has two candidate causes (detector degradation *and* the genuine cycle variation of the chromospheric/coronal background), a degradation correction alone will not make the threshold stationary. The defensible approach is a **relative threshold** (a multiple of the contemporaneous disk median or a quiet-Sun percentile), not an absolute DN or 8-bit level — and that is in fact what the 304 segmentation literature uses (see Q8).
- The "contamination could attenuate 304 by a factor of two without affecting 94" result means that a 304-based catalog has the *largest* degradation exposure of the candidate channels in absolute terms, while simultaneously having the *best* magnetic calibration (Ugarte-Urra) and the *smallest* CLV correction. That tension is the central design trade for this project.
- An 8-bit composite destroys the information needed to apply `aiapy` corrections *after the fact*: the degradation correction is multiplicative on the original DN/s, and must be applied **before** scaling and quantization. If the composite was built with a time-varying or per-frame normalization (e.g. percentile stretch), then part of the degradation is already absorbed — but unrepeatably and unrecorded, which is worse than not correcting at all. This should be checked against the actual map-building code.
- The arXiv:1712.01522 finding — AIA shows *no* cycle variation in median intensity where EIT does — is a red flag that uncorrected AIA medians are not a usable background reference, and argues for deriving the quiet-Sun reference from the map itself at each epoch.

### Gaps
- **No quantified EUVI 195 or 304 long-term sensitivity curve.** I found no paper or document giving per-year sensitivity loss figures for EUVI-A or EUVI-B. The EUVI CMAD PDF could not be text-extracted. The primary references to chase are Wuelser et al. (2004), Howard et al. (2008) *Space Sci. Rev.* 136, 67, and the SolarSoft SECCHI calibration routines.
- No numerical value for the slope of Broock et al.'s threshold-vs-date trend (it is given as a figure, not a number, in the text I extracted).
- No degradation-corrected quiet-Sun AIA 193 trend published that I could find.

---

## Q8. Is 304 or 195/193 the better single channel, and what do multi-channel methods gain?

### Takeaway
There is **no published head-to-head quantitative comparison of 304 vs 193/195 for active-region segmentation**. The indirect evidence favours **304** for a magnetic-flux proxy (it has the only calibrated flux relation, the weakest CLV, and the most compact emitting volume), and favours **193/171** for operational segmentation purely because that is what SPoCA uses. Multi-channel methods are used in practice (SPoCA uses 193+171) but I found no paper quantifying the gain over single-channel.

### Cited Findings
- **The explicit physical argument for 304** (Ugarte-Urra et al. 2015): "The 304 Å emission is better than other lines at tracking flux evolution. It is formed closer to the solar surface than other EUV and X-ray lines, which extend over larger volumes in the atmosphere and are more sensitive to transient energetic events that generate significant density changes with their respective intensity fluctuations" — [arXiv:1511.04030](https://arxiv.org/abs/1511.04030)
- 304 is the one EUV band that does **not** show obvious center-to-limb brightening, unlike the hotter AIA bands — [arXiv:1906.09497](https://arxiv.org/pdf/1906.09497)
- 304 is the band used as the reference for far-side magnetic activity in the entire helioseismic validation literature (Liewer et al. 2012, 2014; Zhao et al. 2019; Broock et al. 2021) — [arXiv:2106.09365](https://arxiv.org/abs/2106.09365)
- **SPoCA's AIA active-region configuration uses bandpasses (193, 171)** — a two-channel method, 4 classes, HPCM2 classifier, median-of-last-10 center values, threshold segmentation — [arXiv:1208.1483](https://arxiv.org/pdf/1208.1483)
- A Bayesian unsupervised segmentation method uses **171 Å for AR recognition and 193 Å for CH recognition** — i.e. in that framework 193 is the coronal-hole channel, not the AR channel — [arXiv:1604.04988](https://arxiv.org/pdf/1604.04988)
- Published 304 thresholding practice is **relative, not absolute**: one study computes the median intensity over the solar disk and identifies pixels exceeding **k × median(I) with k = 3**, describing this as "widely used in EUV-based detection of active regions and plages"; a separate plage study uses a fixed threshold of 3× a reference level with a semi-automated clustering procedure to track evolution in 304 — [arXiv:2308.05679](https://arxiv.org/html/2308.05679v2); [Sol. Phys. 10.1007/s11207-023-02228-0](https://link.springer.com/10.1007/s11207-023-02228-0)
- Verbeeck et al.'s multi-algorithm benchmark concluded that **magnetic flux and total sunspot area are the best indicators of AR emergence** — i.e. the EUV channels are secondary to magnetic information where it exists — [arXiv:1109.0473](https://arxiv.org/abs/1109.0473)
- The one quantitative statement about coronal projection: SPoCA (coronal, 193/171) areas could not be line-of-sight corrected "because coronal loop projection does not follow the same systematic trend" as photospheric areas — [arXiv:1109.0473](https://arxiv.org/pdf/1109.0473)

### Inferences
- For *this* project — an 8-bit, low-resolution, three-instrument composite intended to yield a physically meaningful AR catalog over 2010–2016 — **304 is the better single channel**, for four independently-sourced reasons: (1) it is the only band with a published, threshold-tested |Φ| calibration (Ugarte-Urra, r = 0.96, factor-2 accuracy); (2) it has the weakest CLV, so the correction that an 8-bit map can least afford to get wrong is smallest; (3) its emission is the most compact vertically, so projected area on a Carrington map is closest to a surface area; (4) EUVI-A, EUVI-B and AIA all have a 304 channel at essentially the same line, whereas the Fe XII pairing is AIA 193 vs EUVI 195 (different nominal bandpasses) and the Fe XV/XIV pairing is AIA 211 vs EUVI 284 (**different ions entirely**), so 304 is the only channel where the three-instrument composite is physically homogeneous.
- The 211/284 pairing should be treated as a **two-instrument-families problem, not a single channel**. Any catalog built on it inherits a discontinuity whenever the dominant contributing instrument changes with spacecraft separation.
- The fact that all published 304 segmentation uses a **relative threshold (k × disk median, k ≈ 3)** rather than an absolute level is the single most transferable methodological finding for an 8-bit product: a relative threshold is invariant to any monotonic per-frame rescaling, which is exactly what an 8-bit composite applies.
- What survives 8-bit, 0.36°/pixel quantization: relative/percentile thresholds; AR *presence* and *centroid*; area ratios and their *temporal* variation; the *shape* of the flux–area relation. What does not survive: absolute DN-based thresholds (85 DN/s); absolute flux via `A = −8.41` (the intercept is in DN/s and is meaningless post-rescaling); any CLV correction expressed as an additive intensity offset in physical units (Caplan Eq. 1 form); small/weak regions, whose integrated signal Ugarte-Urra showed is threshold- not signal-dominated. The slope B = 0.71 *does* survive a global multiplicative rescaling (it shifts only A), which is the one piece of good news — but it does **not** survive a *time-varying* rescaling, which is what degradation plus per-frame normalization produces.

### Gaps
- **No published 304-vs-193 segmentation comparison with agreement metrics.** Confirming this absence is itself a useful finding for the report. Producing one (both thresholds against co-registered HMI magnetograms) would be novel.
- No paper quantifies what multi-channel adds over single-channel for AR detection; SPoCA's use of 193+171 is a design choice without a published ablation.
- No published AR-detection work using 284 Å that I located.

---

## Cross-cutting summary of the most transferable numbers

| Quantity | Value | Source |
|---|---|---|
| 304 Å AR-integrated intensity vs \|Φ\| | `log I = −8.41±0.15 + (0.71±0.01)·log\|Φ\|`, r = 0.96 | [Ugarte-Urra+2015](https://arxiv.org/abs/1511.04030) |
| …robustness to thresholds | r > 0.90 for all of {5, 85, 190 DN/s} × {20, 40, 80 G}; B ranges 0.64–0.71 | [ibid](https://arxiv.org/abs/1511.04030) |
| …resulting flux accuracy | within a factor of 2 | [ibid](https://arxiv.org/abs/1511.04030) |
| STEREO heliographic → AIA 304 bridge | `log I_AIA = −0.9±0.3 + (1.11±0.04)·log I_HG` | [ibid](https://arxiv.org/abs/1511.04030) |
| X-ray luminosity vs \|Φ\| | `L_X ≈ 1.2e26 (Φ/1e22 Mx)^1.19` (normalization ÷4 by erratum) | [Fisher+1998](https://iopscience.iop.org/article/10.1086/306435); [erratum note](https://jila.colorado.edu/~jlinsky/16398.web.pdf) |
| X-ray radiance vs \|Φ\| across 12 dex | exponent ≈1.13–1.15 | [Pevtsov+2003 via](https://arxiv.org/pdf/1404.2733) **[UNVERIFIED exponent]** |
| Ca II plage vs \|B\| exponent | ≈0.6 (Schrijver+1989); ≈0.5 quiet network (Loukitcheva+2009a) | via [Barczynski+2018](https://ar5iv.labs.arxiv.org/html/1807.02372) |
| Ca II K plage area vs sunspot area | `p = 0.34·s^0.35 − 0.004` (daily); exponent 0.78±0.06 (annual) | [Chatzistergos+2022](https://arxiv.org/abs/2209.07077) |
| Plage/spot area ratio | 17 ± 4 (annual), 21 ± 11 (daily) | [ibid](https://arxiv.org/abs/2209.07077) |
| AIA↔EUVI median intensity offset | −10.8% (STA), −13.8% (STB) before correction; <0.5% after | [Caplan+2016 Table 1](https://ar5iv.arxiv.org/html/1510.04718) |
| Residual inter-instrument NRMSD after correction | 0.11 | [ibid](https://ar5iv.arxiv.org/html/1510.04718) |
| Seismic AR → EUV brightening | ~95% (also ~90% in Liewer+2014) | [arXiv:1912.06736](https://web3.arxiv.org/pdf/1912.06736); [Liewer+2014](https://link.springer.com/article/10.1007/s11207-014-0542-6) |
| EUV brightening → seismic AR | ~50% | [arXiv:1912.06736](https://web3.arxiv.org/pdf/1912.06736) |
| DPD vs HMIDD sunspot area | DPD 5% smaller (U+P), 9% smaller (umbra) | [Győri+2016](https://arxiv.org/pdf/1612.03274) |
| DPD vs Kislovodsk group counts | DPD ~50% higher (small groups) | [Tlatov+2019](https://link.springer.com/article/10.1134/S0016793219070235) |
| Kislovodsk vs RGO areas | ~50% underestimated | [Mandal+2020](https://arxiv.org/pdf/2004.14618) |
| Published 304 AR threshold convention | k × disk median, k = 3 | [arXiv:2308.05679](https://arxiv.org/html/2308.05679v2) |
| 304 mask threshold drift | clear negative trend with date, not tracking sunspot number | [Broock+2021](https://arxiv.org/abs/2106.09365) |
| 304 contamination sensitivity | thin contamination can attenuate 304 by ×2 with no effect on 94 | [arXiv:1307.8045](https://arxiv.org/pdf/1307.8045) |

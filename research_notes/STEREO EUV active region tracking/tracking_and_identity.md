# Tracking Solar Features Through Time and Assigning Persistent Identity

Scope note: this note targets the problem of linking active-region (AR) detections across a
~4-year sequence of full-Sun Carrington longitude/latitude maps at 6-hour cadence, and giving
each physical region one identity (and a lineage record) over its whole life. Where a claim
could not be verified from a primary source in this session it is marked **[UNVERIFIED]**.

---

## Q1. Established solar feature-tracking codes: algorithms, association rules, merge/split handling

### Takeaway
The dominant solar association rule is **flux- or area-weighted maximum overlap between
consecutive frames**, usually required to be *mutual* (each feature's best overlap is the other).
Essentially every production solar code resolves merges and splits by *terminating* the old
identity and *starting* new ones (or by arbitrarily inheriting one label), so identity is **not**
preserved through merges/splits unless you add a lineage layer yourself; DeForest et al. (2007)
is the canonical reference that both defines the event taxonomy and warns that measured
lifetimes are code-dependent artifacts of this choice.

### Cited Findings

**DeForest et al. 2007 — "Solar Magnetic Tracking I" (the benchmark paper; ApJ, in press 2007)**
- The paper compares four codes — **CURV** (Hagenaar), **MCAT** (Parnell), **SWAMIS** (DeForest/Lamb), **YAFTA** (Welsch & Longcope) — on one SOHO/MDI dataset (600 one-minute images, averaged into five-minute blocks; noise σ = 18.3 G) — [arXiv:0704.2921](https://ar5iv.labs.arxiv.org/html/0704.2921)
- Discrimination/identification per code: CURV = curvature test (local extremum + value threshold + concave test in 4 directions) with direct clumping; MCAT = hysteresis (high threshold for seeds, low for neighbours) + direct clumping; SWAMIS = hysteresis extended in time by a "contagion" algorithm, clumping *or* downhill (switchable); YAFTA = simple threshold, clumping or downhill, with label conflicts resolved by maximum overlap — [arXiv:0704.2921](https://ar5iv.labs.arxiv.org/html/0704.2921)
- **The association rule, quoted:** the technique "associates two features B and C in adjacent frames only if B∩C is larger (in a flux-weighted sense) than any other intersection with either B or C." The paper calls this the **dual-maximum-overlap criterion** — [arXiv:0704.2921](https://ar5iv.labs.arxiv.org/html/0704.2921)
- Recommended practice: "we recommend a flux-weighted maximum overlap method of association between frames, as is currently used by SWAMIS" (§5.3) — [arXiv:0704.2921](https://ar5iv.labs.arxiv.org/html/0704.2921)
- **Failure mode:** overlap association fails when features move more than ~their own radius per frame, producing the "mistaken identity problem"; the paper's fix is higher cadence (it used a 12-minute effective cadence with anti-aliased time averaging). Alternatives considered but not implemented: linear location extrapolation and minimum-distance association — [arXiv:0704.2921](https://ar5iv.labs.arxiv.org/html/0704.2921)
- **Event taxonomy (origin events):** *isolated appearance*; *balanced emergence* (approximately balanced opposite-sign pair appears together); *unbalanced emergence* (new feature appears next to an opposite-sign feature in a roughly flux-conserving way); *fragmentation/splitting* (one feature breaks into several like-signed pieces roughly conserving flux; "calving" when one daughter carries much more flux); plus a *complex* catch-all class — [arXiv:0704.2921](https://ar5iv.labs.arxiv.org/html/0704.2921)
- **Demise events** "should be classified in the exact same way as origin events, in a time reversed sense": isolated disappearance, balanced cancellation, unbalanced cancellation, merging — [arXiv:0704.2921](https://ar5iv.labs.arxiv.org/html/0704.2921)
- **Identity through merge/split:** no general rule; code-specific hacks. MCAT: "Twin features that merge for a single frame are forced to remain separate" and "single features that split for a single frame are forced to remain merged". SWAMIS re-associates short-lived features with nearby larger features when overlap is sufficient (fixing the "oscillating twins" and "Swiss cheese" problems). CURV avoids the problem by oversampling the time axis — [arXiv:0704.2921](https://ar5iv.labs.arxiv.org/html/0704.2921)
- **Lifetime is code-dependent:** minimum-longevity filters differ (MCAT > 2 frames = 10 min; YAFTA discards features < 4 frames = 20 min); fragmentation and merging create end-of-life events while the flux survives, shortening measured lifetimes and inflating apparent turnover. The paper concludes that "average magnetic lifetime results from magnetic tracking of arcsecond-scale data should be considered weak" — [arXiv:0704.2921](https://ar5iv.labs.arxiv.org/html/0704.2921)
- Recommended per-feature tabulation: area, total flux, flux-weighted centroid, and three flux-weighted quadrupole moments (7 quantities per feature per frame); avoid pixel maximum, variance, and unweighted centroid. Also: resample into an **authalic (equal-area)** projection, not plate carrée, and derotate **rigidly**, not per-pixel — [arXiv:0704.2921](https://ar5iv.labs.arxiv.org/html/0704.2921)

**SWAMIS**
- SWAMIS (Southwest Automatic Magnetic Identification Suite) is free, open-source, written for magnetic feature tracking but applicable to any image sequence; it uses a two-threshold hysteresis scheme in space *and time*, a hybrid clumping/downhill identification, and separates "associating features" from "tabulating feature histories" into two passes — [SWAMIS project page](https://boulder.swri.edu/swamis); [SWAMIS Guide](https://www.boulder.swri.edu/swamis/SwamisGuide.html)
- Suggested hysteresis thresholds: high 3–6σ, low 1–3σ, with the low threshold applying only to pixels adjacent to already-selected pixels — [arXiv:0704.2921](https://ar5iv.labs.arxiv.org/html/0704.2921)

**YAFTA (Welsch & Longcope)**
- IDL code; detects clumps with a flux-ranked **downhill** labelling algorithm and matches between frames; it assigns arbitrary labels on a first pass then resolves label conflicts by maximum overlap — [arXiv:0704.2921](https://ar5iv.labs.arxiv.org/html/0704.2921); [SoFT paper's description](https://ar5iv.labs.arxiv.org/html/2412.05601)
- Applied studies use it to identify "all merging, fragmentation and cancellation events that magnetic patches may undergo during their lifetimes", with widely varying thresholds across studies (e.g. 35 G ≈ 2.5σ; 12 Mx cm⁻² ≈ 3σ with min size 4 px and duration ≥ 2 frames; 100 G on GONG) — [arXiv:2211.09111](https://arxiv.org/pdf/2211.09111); [arXiv:1408.2369](https://arxiv.org/pdf/1408.2369); [arXiv:1210.4200](https://arxiv.org/pdf/1210.4200)

**"MCT / Magnetic Clustering Tracking"**
- No code by that name was found. The closest actual codes are **MCAT** (Parnell; hysteresis + direct clumping, in the DeForest comparison) and modern density-clustering detectors (below). If the brief meant MCAT, use the DeForest 2007 description — [arXiv:0704.2921](https://ar5iv.labs.arxiv.org/html/0704.2921)

**SoFT (2024/2025) — the most directly reusable Python analogue**
- Berretti, Stangalini, Mestici, Jess, Jafarzadeh, Berrilli, "SoFT: Detecting and Tracking Magnetic Structures in the Solar Photosphere", accepted A&A — [arXiv:2412.05601](https://arxiv.org/abs/2412.05601); A&A record [aa52665-24](https://www.aanda.org/articles/aa/abs/2025/01/aa52665-24/aa52665-24.html)
- Detection: mask pixels below l_thr ("common practice" 3σ; HMI test used 2σ ≈ 6 G), find local maxima separated by `min_distance`, compute Euclidean distance transform, apply **watershed**; remove structures below `m_size`; a "coarse" mode skips the distance transform — [ar5iv 2412.05601](https://ar5iv.labs.arxiv.org/html/2412.05601)
- Association: overlap-based following YAFTA and SWAMIS; best-overlapping candidate forward, then checked backwards — "If the two features, M(n) and M(n+1), select each other, they are considered matched successfully"; then "the label of the feature on the frame n is passed to the matched feature on the frame n+1". **No numeric overlap percentage is given** — [ar5iv 2412.05601](https://ar5iv.labs.arxiv.org/html/2412.05601)
- **SoFT does not describe explicit birth/death/merge/split events and does not store a parent/child lineage graph** — [ar5iv 2412.05601](https://ar5iv.labs.arxiv.org/html/2412.05601)
- Lifetime = "the duration of the tracked feature"; HMI analysis applied min lifetime > 4 time steps (180 s at 45 s cadence) and min size > 4 px. Output is a pandas DataFrame exported as JSON (label, lifetime, X/Y barycentres, area, flux, frames, Vx/Vy and σ); code at [github.com/mib-unitn/SoFT](https://github.com/mib-unitn/SoFT) — [ar5iv 2412.05601](https://ar5iv.labs.arxiv.org/html/2412.05601)

**SPoCA-AR tracking (Verbeeck, Delouille, Mampaey, De Visscher)**
- SPoCA-suite paper: A&A 561, A29 (2014) — [A&A abstract](https://www.aanda.org/articles/aa/abs/2014/01/aa21243-13/aa21243-13.html); preprint [arXiv:1208.1483](https://arxiv.org/abs/1208.1483)
- Purpose of tracking: to "appoint the same ID number to a physical region (AR or CH) over time" (§2.7) — [ar5iv 1208.1483](https://ar5iv.labs.arxiv.org/html/1208.1483)
- **Tracking is explicitly a directed graph**: nodes are individual regions at given timestamps, edges link regions between timestamps. An edge is created between regions at t1 and t2 if their time difference is "smaller than some value", if they overlap, and if "there is not already a path between them" (§2.7) — [ar5iv 1208.1483](https://ar5iv.labs.arxiv.org/html/1208.1483)
- Differential rotation: "possible to first derotate the regions maps before comparing them", which "is necessary when large time difference are involved". The rotation model is not named — [ar5iv 1208.1483](https://ar5iv.labs.arxiv.org/html/1208.1483)
- Merges/splits: a region "can split (and produce two children), or it can merge with other neighboring regions". **Whether a merged region keeps one ID is not stated in the paper** — [ar5iv 1208.1483](https://ar5iv.labs.arxiv.org/html/1208.1483)
- Filters: ARs under 1500 arcsec² and CHs under 3000 arcsec² are discarded before tracking; only CHs older than three days are reported to HEK (no equivalent AR age filter is described). SPoCA runs in near real time on the AIA archive and writes AR/CH catalog entries to HEK every four hours — [ar5iv 1208.1483](https://ar5iv.labs.arxiv.org/html/1208.1483)
- Benchmark context: Verbeeck et al. (2011/2013) compare SPoCA with SMART, ASAP and STARA, benchmark detection against NOAA and SIDC catalogues, run tracking case studies on NOAA 10377 and 10365 to test "algorithm stability for tracking the evolution of individual features", and report that magnetic flux and total sunspot area are the best indicators of AR emergence — [arXiv:1109.0473](https://www.arxiv.org/abs/1109.0473)

**SDO Feature Finding Team (Martens et al. 2012) and HEK**
- Martens et al., "Computer Vision for the Solar Dynamics Observatory (SDO)", Solar Phys. 275, 79–113, DOI [10.1007/s11207-010-9697-y](https://asaip.psu.edu/recent-papers/january-june-2012-p1/computer-vision-for-the-solar-dynamics-observatory-sdo). The software is modular (an independent program per feature-finding task); the main new element is a trainable feature-detection module from a generalized image-classification algorithm — [ASAIP summary of Martens et al. 2012](https://asaip.psu.edu/recent-papers/january-june-2012-p1/computer-vision-for-the-solar-dynamics-observatory-sdo)
- **A dedicated tracking module is not evident in the 2012 FFT paper**; a 2011 AGU abstract by the team lists 16 feature-finding modules plus a general trainable detection module and does not mention tracking — [2011 AGU abstract](https://ui.adsabs.harvard.edu/abs/2011AGUFMSH13B1963M)
- The companion infrastructure paper is Hurlburt, Cheung, Schrijver et al., "Heliophysics Event Knowledgebase for the Solar Dynamics Observatory (SDO) and Beyond", Solar Phys. 275, 67–78 (2012), DOI [10.1007/s11207-010-9624-2](https://link.springer.com/article/10.1007/s11207-010-9624-2); preprint [arXiv:1008.1291](https://arxiv.org/pdf/1008.1291). HEK combines automated data mining with feature-detection methods plus web services for searching the metadata. As of 2022 HEK held 24 event classes and >1.7 million event records — [arXiv:2203.09544](https://arxiv.org/pdf/2203.09544)
- **Tracking on top of HEK was done later and separately** by Kempton, Pillai & Angryk: multiple-hypothesis tracking that builds spatiotemporal trajectories from HEK detection reports, applied to two event types over four years and benchmarked against a crowd-sourced trajectory database; the authors report results "as good as or better than the event-specific detection module" — Kempton et al., ApJ 869, 54 (2018) — [ADS](https://ui.adsabs.harvard.edu/abs/2018ApJ...869...54K/abstract); earlier IEEE Big Data 2014 "Tracking Solar Events through Iterative Refinement" — [record](https://www.bohrium.com/paper-details/tracking-solar-events-through-iterative-refinement/814583902357159937-664); AGU 2016 abstract notes MHT is "a difficult and only partially solved problem in computer vision" — [AGU 2016](https://ui.adsabs.harvard.edu/abs/2016AGUFMSH34A..07K)

**SHARP / SMARP / HARP / TARP patch tracking (Bobra, Turmon, Hoeksema)**
- Bobra, Wright, Sun & Turmon, "SMARPs and SHARPs: Two Solar Cycles of Active Region Data", ApJS — [arXiv:2108.07918](https://ar5iv.arxiv.org/html/2108.07918); code/notebooks at [github.com/mbobra/SMARPs](https://www.github.com/mbobra/SMARPs)
- Detection is **not** a threshold rule: active pixels come from a Bayesian classification — "The overall effect does not correspond to a threshold rule on the magnetic field data"; groups are found "by convolving the full-disk magnetic field activity bitmaps with a template", a matched filter with an elongated Gaussian kernel (FWHM ≈ 50×25 Mm) — [ar5iv 2108.07918](https://ar5iv.arxiv.org/html/2108.07918)
- Linking: the previous bitmap is advanced one step "using standard latitude-dependent solar rotation rates" (motion compensation of the *bitmap*, not derotation of the data), then "we computed an overlap score for each group of pixels in the motion-compensated bitmap" and "used these overlap scores to determine the likely movement of each group of pixels between successive bitmaps". The overlap threshold, one-to-one constraint, and ambiguity resolution are **not stated**; merges and splits are **not described** — [ar5iv 2108.07918](https://ar5iv.arxiv.org/html/2108.07918)
- A 2013 AGU handout by Turmon, Hoeksema & Bobra describes the approach as **"single-link most likely tracker using overlap area"** to chain regions into tracks — [JSOC AGU FM2013 handout](https://jsoc1.stanford.edu/data/mdi/mdi-tarp/doc/agu-fm2013-mtarp-handout.pdf)
- **Identity is per disk passage**: "While we assign a new TARPNUM per active region disk passage, users can link consecutive disk passages of any given active region with the metadata keyword NOAA_ARS" — [ar5iv 2108.07918](https://ar5iv.arxiv.org/html/2108.07918)
- Temporal padding (SMARP): data cover a region "starting two days before it emerges or rotates onto the solar disk until two days after it submerges or disappears from view behind the limb"; cadence 96 minutes — [ar5iv 2108.07918](https://ar5iv.arxiv.org/html/2108.07918). Hoeksema et al. (2014) state HARPs "follow a region during its entire lifetime or disk passage, beginning one day before the first flux emerges and continuing one day after the region has decayed" — DOI [10.1007/s11207-014-0516-8](https://link.springer.com/article/10.1007/s11207-014-0516-8). **These two paddings differ (2 days vs 1 day) between the MDI and HMI products — verify per product before use.**
- Counts: "The SMARP database contains 6063 TARPs tracked throughout their lifetime"; "About half, or 2975, of these regions are associated with one or more NOAA active region numbers". For 1 May–28 Oct 2010 there were 127 SMARP and 137 SHARP regions vs 57 NOAA regions — [ar5iv 2108.07918](https://ar5iv.arxiv.org/html/2108.07918). **Conflict:** a search snippet attributed "9496 unique active regions" to the SMARP paper; the paper text says 6063 TARPs. Treat 6063 as the sourced figure.
- HARP method reference is Turmon et al. (2014); the HARP tracking module "numbers each HMI Active Region Patch and generates a time series of bitmaps large enough to contain the maximum known heliographic extent of the region", and the HARP database "generally captures more patches of solar magnetic activity than the NOAA active-region database" — Bobra et al. 2014, Solar Phys., DOI [10.1007/s11207-014-0529-3](https://link.springer.com/doi/10.1007/s11207-014-0529-3)

**SMART (Higgins, Gallagher, McAteer & Bloomfield 2011)**
- "Solar Magnetic Feature Detection and Tracking for Space Weather Monitoring", Adv. Space Res. 47(12), 2105–2117 — [arXiv:1006.5898](https://arxiv.org/abs/1006.5898)
- Method: consecutive image differencing to remove quiet-Sun and transient features, then **region growing** to group flux concentrations into classifiable features (highest pixel as seed; region saved and removed; next-highest pixel becomes the next seed) — [arXiv:1006.5898](https://arxiv.org/pdf/1006.5898)
- **A persistence algorithm links developed regions to earlier emerging flux and tracks regions beyond the limb through multiple solar rotations** — [arXiv:1006.5898](https://arxiv.org/pdf/1006.5898)

**Solar Demon (Kraaikamp & Verbeeck 2015)**
- J. Space Weather Space Clim. 5, A18, DOI [10.1051/swsc/2015019](https://www.swsc-journal.org/10.1051/swsc/2015019); full text [here](https://www.swsc-journal.org/articles/swsc/full_html/2015/01/swsc140062/swsc140062.html)
- Flares: "a region-based paradigm, tracking increases in pixel intensity in 9.4 nm SDO/AIA images within regions rather than macropixels", which gives a more precise flare location. Dimmings: running and base difference images of AIA 21.1 nm, needing no prior time/location. EUV waves are detected semi-automatically — [JSWSC 2015](https://www.swsc-journal.org/articles/swsc/full_html/2015/01/swsc140062/swsc140062.html)

**CACTus (Robbrecht & Berghmans 2004)**
- A&A 425, 1097–1106: "Computer Aided CME Tracking" detects CMEs as **bright ridges in (time, height) maps using the Hough transform**, then uses clustering and morphological closing to separate different CMEs; validated against the SOHO/LASCO CDAW catalog — [A&A full text](https://www.aanda.org/articles/aa/full/2004/39/aa1302/aa1302.right.html)
- Known limitation: the Hough approach "imposes a linear height–time evolution, therefore forcing constant velocity profiles for each bright feature", making it unsuitable for CME acceleration studies — [arXiv:1610.01904](https://arxiv.org/pdf/1610.01904)
- The project site reports CACTus recovers ~75% of catalog CMEs (project's own figure) — [CACTus about page](https://stereo-ssc.nascom.nasa.gov/instruments/documentation/secchi/cactus/about/index.html)

**Debrecen (DPD) and Greenwich (GPR) sunspot-group catalogs**
- DPD is the continuation of the Greenwich photoheliographic programme and is "the first sunspot catalog containing the position and area data of all observable sunspots and sunspot groups on a daily basis" — [arXiv:1608.08419](https://arxiv.org/pdf/1608.08419); online tools paper [arXiv:1606.00669](https://arxiv.org/pdf/1606.00669)
- **Identity is inherited from NOAA numbering, not computed**: group splitting leads to confusion between sub-designations (NOAA "NN" becoming NN, NNa or NNA in either DPD or USAF), so cross-matching "has to extend the search to all possible nomenclatures in both catalogs"; one cross-catalog study matched groups by Euclidean distance between groups with differing NOAA numbers and found "about 80% of the DPD sunspot groups have a straightforward correspondence in the USAF group catalog" — [IAU S273 survey of sunspot/AR catalogs](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/CC1AF6C8BDADBC156E21FCC99B5CDA52/S1743921311015286a.pdf/indepth_survey_of_sunspot_and_active_region_catalogs.pdf)
- DPD record format: rows beginning `s` are spots, rows beginning `g` carry total areas and mean positions of a sunspot group — [NOAA DPD format file](https://www.ngdc.noaa.gov/stp/space-weather/solar-data/solar-features/sunspot-regions/Debrecen/Debrecen_Photoheliographic_Data/DPDformat.txt)

**HARDAT (2026) — the most recent AR detection+tracking method**
- Shi, C. X., Hao, Q., Chen, P. F., & Guo, Y. (2026), "An Improved HDBSCAN-based Detection and Tracking Method for Solar Active Regions in Magnetograms", accepted ApJS — [arXiv:2605.23150](https://arxiv.org/abs/2605.23150)
- Detection uses **HDBSCAN** to handle "multi-density magnetic structures dynamically", removing the need for fixed thresholds; PIL identification uses support vector classification. Input: SOHO/MDI LOS magnetograms (1996–2011) and SDO/HMI (2010–2024) — [arXiv:2605.23150](https://arxiv.org/abs/2605.23150)
- Tracking uses "a solar differential rotation-based algorithm that combines physical motion models with Hamming distance similarity metrics"; the authors claim "identity continuity" and "robust multi-object tracking", and evaluate against NOAA and DSARD catalogues, claiming superiority "in terms of sensitivity, accuracy, and stability", especially for clustered ARs. **No quantitative metrics, merge/split rule, or code repository is given on the abstract page** — [arXiv:2605.23150](https://arxiv.org/abs/2605.23150)

### Inferences
- Every solar code surveyed uses a *greedy, local, two-frame* association. None performs global (multi-frame) optimization, and none of the production codes stores a lineage graph except SPoCA, whose graph is built for ID propagation rather than for event bookkeeping. For a point-process science goal over emergence events, you will have to add the lineage layer regardless of which detector you adopt.
- SPoCA's directed-graph formulation and SoFT's mutual-maximum-overlap rule are the two solar precedents closest to what the project needs, and SoFT is the only one that is Python, open source, and documented at the function level.
- The TARP/HARP convention — a new ID per disk passage, with cross-passage identity delegated to an external key (NOAA_ARS) — is a deliberate, defensible design: it separates "track" (what the algorithm saw) from "object" (what the physics says), which is exactly the separation a lineage graph formalizes.

### Gaps
- SPoCA's numeric overlap threshold, time-difference limit, rotation model, ID rule at splits/merges, and HEK naming scheme are not in the published paper (the paper says code is available on request from the corresponding author).
- The HARP tracking algorithm itself (Turmon et al. 2014) was not retrieved; the "Solar Physics 2014" citation commonly given for it could not be confirmed — the only located records are the JSOC documentation and an AAS meeting abstract ("Tracked Active Region Patches for MDI and HMI", AAS Meeting #224).
- No code named "MCT / Magnetic Clustering Tracking" was found. Confirm whether the intended reference is MCAT (Parnell) or something else.
- Welsch & Longcope (2003), the primary YAFTA paper, was not retrieved directly; all YAFTA descriptions here come from DeForest et al. 2007 and from SoFT.

---

## Q2. General-purpose multi-object tracking machinery available in Python

### Takeaway
Only a minority of general MOT tools record merge/split lineage natively: **u-track / LAP (Jaqaman
et al. 2008)**, **btrack**, **TrackMate's LAP trackers**, and **tobac** do; **trackpy**, **SORT**,
**ByteTrack** and plain Hungarian assignment do **not**. For a lineage-graph requirement the
Jaqaman two-step LAP formulation (or tobac's merge/split machinery, which additionally supports
periodic boundaries) is the strongest Python-era starting point.

### Cited Findings

**trackpy (Crocker–Grier)**
- `trackpy.link(f, search_range, pos_columns=None, t_column='frame', memory=0, ...)` is "an implementation of the Crocker-Grier linking algorithm", citing Crocker & Grier, DOI [10.1006/jcis.1996.0217](http://dx.doi.org/10.1006/jcis.1996.0217) — [trackpy.link docs](https://soft-matter.github.io/trackpy/v0.6.4/generated/trackpy.link.html)
- Parameters: `search_range` = maximum distance a feature can move between frames (optionally per-dimension); **`memory` (int, default 0) = the maximum number of frames during which a feature can vanish, then reappear nearby, and still be counted as the same particle**; `predictor` = optional function guessing next-frame position; `neighbor_strategy` ∈ {`KDTree` (default), `BTree`}; `link_strategy` ∈ {`recursive`, `nonrecursive`, `numba`, `hybrid`, `drop`, `auto`} for resolving subnetworks — [trackpy.link docs](https://soft-matter.github.io/trackpy/v0.6.4/generated/trackpy.link.html)
- Subnet solving "is usually the slowest part of linking" and can make the algorithm unusable; adaptive search (`adaptive_stop`, `adaptive_step`, default 0.95) shrinks `search_range` locally, raising `SubnetOversizeException` when it falls to `adaptive_stop` — [adaptive search tutorial](https://soft-matter.github.io/trackpy/dev/tutorial/adaptive-search.html); [subnets tutorial](https://soft-matter.github.io/trackpy/dev/tutorial/subnets.html)
- The `trackpy.link` API page **does not state** support for merging or splitting trajectories — [trackpy.link docs](https://soft-matter.github.io/trackpy/v0.6.4/generated/trackpy.link.html)

**Jaqaman et al. 2008 / u-track — the reference lineage-capable LAP**
- Jaqaman, Loerke, Mettlen, Kuwata, Grinstein, Schmid & Danuser, "Robust single-particle tracking in live-cell time-lapse sequences", *Nature Methods* 5, 695–702 (2008), DOI [10.1038/nmeth.1237](https://www.doi.org/10.1038/NMETH.1237); open text at [PMC2747604](https://pmc.ncbi.nlm.nih.gov/articles/PMC2747604)
- Two-step formulation: frame-to-frame linking first, then **gap closing between track segments, "accounting for particle appearance, disappearance, merging and splitting"**, both steps "compactly formulated as a linear assignment problem, leading to a globally optimal solution" — [PMC2747604](https://pmc.ncbi.nlm.nih.gov/articles/PMC2747604)
- Explicit cost terms: `g_IJ` = cost of closing a gap between the end of segment I and the start of segment J; `m_IJ` = cost of the end of segment I **merging** with a middle point of segment J; `s_IJ` = cost of the start of segment J **splitting** from a middle point of segment I — [PMC2747604](https://pmc.ncbi.nlm.nih.gov/articles/PMC2747604)
- Design: "the initial particle assignment is temporally greedy, while the subsequent track assignment is accomplished via temporally global optimization", described as "a computationally feasible approximation to MHT, allowing the robust tracking of particles under high density conditions" — [PMC2747604](https://pmc.ncbi.nlm.nih.gov/articles/PMC2747604)
- Software is u-track (MATLAB) — [PMC2747604](https://pmc.ncbi.nlm.nih.gov/articles/PMC2747604). TrackMate's LAP trackers are described as "a stripped down version of the renowned method contributed by Jaqaman and colleagues" — [ImageJ/TrackMate LAP trackers page](https://imagej.net/plugins/trackmate/trackers/lap-trackers)

**LapTrack (pure-Python LAP tracking)**
- Fukai & Kawaguchi, "LapTrack: linear assignment particle tracking with tunable metrics", *Bioinformatics* 39(1), btac799 (2022/2023) — [OUP](https://academic.oup.com/bioinformatics/article/39/1/btac799/6887138); [PMC9825786](https://pmc.ncbi.nlm.nih.gov/articles/PMC9825786); [PyPI](https://pypi.org/project/laptrack)
- Features: arbitrary tunable cost functions for linking, integration with other Python tools, option to keep ground-truth annotated connections, and an API for custom workflows. The paper attributes the two-stage LAP approach **for splitting and merging branches** to Jaqaman et al. (2008) and names Cell-ACDC and TrackMate as tools with splitting detection — [PMC9825786](https://pmc.ncbi.nlm.nih.gov/articles/PMC9825786). **Whether LapTrack itself exposes merging natively is not clearly stated in the paper — verify in the API docs. [UNVERIFIED]**
- License changed from GPL v3 in early releases to 3-Clause BSD from ~0.7.0 — [PyPI 0.1.0](https://pypi.org/project/laptrack/0.1.0); [PyPI 0.8.0](https://pypi.org/project/laptrack/0.8.0)

**btrack (Bayesian tracker, Python + C++)**
- Ulicna, Vallardi, Charras & Lowe, "Automated deep lineage tree analysis using a Bayesian single cell tracking approach", *Frontiers in Computer Science* 3:734559 (2021), DOI [10.3389/fcomp.2021.734559](https://www.frontiersin.org/articles/10.3389/fcomp.2021.734559/full); code [github.com/quantumjot/btrack](https://github.com/quantumjot/btrack)
- Pipeline: segmentation → cell state labelling → "cell tracking with lineage tree reconstruction". **The reconstructed trees carry generational depth, parent and root (founder) identity, and labelling of leaf cells (those with no known progeny)** — [Frontiers 2021](https://www.frontiersin.org/articles/10.3389/fcomp.2021.734559/full)
- Workflow: append objects, set volume, `tracker.track_interactive(step_size=100)`, then `tracker.optimize()` to "generate hypotheses and run the global optimizer"; export to HDF5 or read `tracker.tracks`; `pip install btrack`; lineage visualization via the napari plugin *arboretum* — [btrack GitHub](https://github.com/quantumjot/btrack)

**tobac (atmospheric-science tracking; merge/split + periodic boundaries)**
- tobac v1.5 paper, *Geoscientific Model Development* 17, 5309 (2024) — [GMD article](https://gmd.copernicus.org/articles/17/5309/2024/). v1.5 adds fast 3D tracking, splits and mergers, and periodic boundary treatments
- `tobac.merge_split.merge_split_MEST` finds merges and splits using a **minimum Euclidean spanning tree** and combines merged cells into unique tracks, labelling cells with a **track number in addition to their cell number** (i.e. a two-level identity: cell = segment, track = lineage) — [tobac merge_split API](https://tobac.readthedocs.io/en/latest/api/generated/tobac.merge_split.html); [Merge and Split docs](https://tobac.readthedocs.io/en/latest/getting_started/merge_split.html)
- Periodic boundaries: `PBC_flag` ∈ {`'none'`, `'hdim_1'`, `'hdim_2'`, `'both'`}, with `min_h1/max_h1`, `min_h2/max_h2` defining the wrapping domain extent, where `max - min` must equal the grid size in that dimension — [tobac merge_split API](https://tobac.readthedocs.io/en/latest/api/generated/tobac.merge_split.html)
- tobac's linking layer wraps trackpy and exposes `subnetwork_size` to limit features in the search range — [tobac linking tutorial](https://tobac.readthedocs.io/en/latest/examples/Basics/Methods-and-Parameters-for-Linking.html)

**IoU-based tracking-by-detection**
- **SORT**: Bewley, Ge, Ott, Ramos & Upcroft, "Simple Online and Realtime Tracking" — [arXiv:1602.00763](https://arxiv.org/abs/1602.00763). Uses only previous and current frames, a **Kalman filter** for motion prediction and the **Hungarian method** for data association; the authors report "the tracker updates at a rate of 260 Hz which is over 20× faster than other state-of-the-art trackers" (authors' own benchmark). The paper argues that adding re-identification "adds significant overhead", and finds that "changing the detector can improve tracking by up to 18.9%" — [arXiv:1602.00763](https://arxiv.org/pdf/1602.00763); secondary description of the IoU cost matrix + Hungarian loop at [arXiv:2509.18451](https://arxiv.org/pdf/2509.18451)
- **ByteTrack**: Zhang et al., "ByteTrack: Multi-Object Tracking by Associating Every Detection Box", ECCV 2022 — [arXiv:2110.06864](https://arxiv.org/abs/2110.06864); [ECVA PDF](https://www.ecva.net/papers/eccv_2022/papers_ECCV/papers/136820001.pdf). Two-stage association: stage 1 matches **high-score** boxes to tracklets by Kalman-predicted position + IoU; stage 2 matches the **leftover** tracklets against **low-score** boxes with the same motion cue, recovering occluded objects and dropping unmatched low-score boxes as background. Motivation: "simply eliminating all low-score boxes is sub-optimal since low-score detection boxes sometimes indicate the existence of objects, e.g. the occluded objects". Reported: 80.3 MOTA, 77.3 IDF1 on MOT17 test at 30 FPS; BYTE applied to 9 other trackers improved IDF1 by 1–10 points — [arXiv:2110.06864](https://www.arxiv.org/pdf/2110.06864)
- **DeepSORT** was not retrieved in this session. **[UNVERIFIED]** — the usual reference is Wojke, Bewley & Paulus (2017), SORT plus a deep appearance-embedding cascade; confirm before citing.
- Neither SORT nor ByteTrack models merges or splits; both are identity-preserving trackers for rigid, non-dividing objects. (Inference from the papers' formulations, not a direct quotation.)

**Cell-tracking lineage tooling and benchmarking**
- Cell Tracking Challenge **TRA/AOGM**: cell tracks are represented as acyclic oriented graphs, and a forest-of-trees structure lets the measure handle division and cell death, which earlier particle-tracking measures could not — [PMC4686175](https://pmc.ncbi.nlm.nih.gov/articles/PMC4686175)
- AOGM = graph-edit cost to turn the predicted lineage graph into the ground truth, with weighted penalties for false positives, false negatives, missing/incorrect links, and mitosis errors; `TRA = 1 − min(AOGM, AOGM₀)/AOGM₀`, where AOGM₀ is the cost of building the reference graph from nothing — [arXiv:2509.09943](https://arxiv.org/pdf/2509.09943); [arXiv:2411.00552](https://arxiv.org/pdf/2411.00552)
- Reported challenge penalty factors: splitting p=5, false-negative vertices p=10, false-positive vertices p=1 — [arXiv:2210.11441](https://arxiv.org/pdf/2210.11441). **Treat as that paper's report, not an authoritative spec. [UNVERIFIED]**
- Related CTC metrics: LNK (links only), DET (detection only); TRA combines both — [arXiv:2512.01885](https://arxiv.org/pdf/2512.01885)

### Inferences
- The cleanest architecture for this project: (1) per-frame detection; (2) frame-to-frame candidate costs; (3) a Jaqaman-style second pass over *track segments* that closes gaps and explicitly scores merge and split hypotheses; (4) persist the result as a directed acyclic lineage graph with "segment" and "lineage" as two distinct identity levels, exactly as tobac's cell/track split does. Steps 2–3 are both `scipy.optimize.linear_sum_assignment` problems with augmented cost matrices.
- Given the 6-hour cadence (a slow, large, quasi-rigidly-moving object), Kalman/ByteTrack appearance machinery buys little; the hard problems are (a) overlap failing when a region moves more than its own extent per frame, (b) merge/split bookkeeping, and (c) wrap-around. All three are addressed by LAP-with-merge/split plus a periodic metric.
- `scipy.optimize.linear_sum_assignment` is the standard Hungarian/Jonker–Volgenant implementation and is the natural engine for the above; **its documentation page was not fetched in this session, so cite the SciPy docs directly rather than this note. [UNVERIFIED]**
- min-cost-flow global linking (e.g. via `networkx`) was not retrieved in this session; the Jaqaman LAP route is the better-sourced option here.

### Gaps
- No source was retrieved on min-cost-flow / network-flow global tracking formulations (Zhang, Li & Nevatia 2008 and successors), nor on their Python implementations.
- DeepSORT's primary reference was not retrieved.
- Whether LapTrack exposes merging (as opposed to splitting) natively remains unconfirmed.

---

## Q3. Differential rotation: laws, coefficients, what SunPy implements, and the circularity risk

### Takeaway
Rotation rate depends strongly on the tracer: Doppler and magnetic-feature fits give equatorial
rates near 14.0–14.4 deg/day with strong latitudinal shear, while sunspot-group fits give ~14.5
deg/day with a much larger sin²θ term. SunPy implements four named profiles (`howard`,
`snodgrass`, `allen`, `rigid`). The documented hazard is circularity: fitting a rotation rate to
the same emergence catalogue you then test for longitudinal clustering has been shown to
manufacture apparent persistence, and the fitted rotation parameters are themselves unstable
across methods.

### Cited Findings

**What SunPy implements**
- `sunpy.sun.models.differential_rotation(duration, latitude, *, model='howard', frame_time='sidereal')` returns the change in longitude; allowed `model` values are `howard`, `snodgrass`, `allen`, `rigid`; profile form is `A + B sin²θ + C sin⁴θ` — [SunPy API page](https://docs.sunpy.org/en/stable/generated/api/sunpy.sun.models.differential_rotation.html)

| model | A | B | C | units as published |
|---|---|---|---|---|
| `howard` | 2.894 | −0.428 | −0.370 | microrad/s |
| `snodgrass` | 2.851 | −0.343 | −0.474 | microrad/s |
| `allen` | 14.44 | −3.0 | 0 | deg/day |
| `rigid` | 14.1844 | 0 | 0 | deg/day |

  — [SunPy API page](https://docs.sunpy.org/en/stable/generated/api/sunpy.sun.models.differential_rotation.html). Converting the microrad/s rows at ~4.95 deg/day per microrad/s gives `howard` ≈ 14.33/−2.12/−1.83 and `snodgrass` ≈ 14.11/−1.70/−2.35 deg/day; **this conversion is derived, not printed on the page.**
- References cited by that page: Howard, Harvey & Forgach (1990), "Solar surface velocity fields determined from small magnetic features", Solar Phys. 130(1), 295–311, DOI [10.1007/BF00156795](https://doi.org/10.1007/BF00156795); Snodgrass (1983), "Magnetic rotation of the solar photosphere", ApJ 270, 288, DOI [10.1086/161121](https://doi.org/10.1086/161121); Beck (2000), "A comparison of differential rotation measurements", Solar Phys. 191(1), 47–70, DOI [10.1023/A:1005226402796](https://doi.org/10.1023/A:1005226402796). The `allen` model is attributed to *Allen's Astrophysical Quantities* without author/year; `rigid` uses `sunpy.sun.constants.sidereal_rotation_rate` — [SunPy API page](https://docs.sunpy.org/en/stable/generated/api/sunpy.sun.models.differential_rotation.html)
- Higher-level functions in `sunpy.physics.differential_rotation`: `solar_rotate_coordinate` (maps a coordinate on the Sun to where it appears to a new observer at a different time under the solar rotation profile) and `differential_rotate` (warps a `GenericMap` for both differential rotation and the changing observer location) — [SunPy physics reference](https://docs.sunpy.org/en/stable/reference/physics.html)

**Published coefficient sets by tracer (sidereal, deg/day, ω = A + B sin²θ + C sin⁴θ unless noted)**
- **Snodgrass (1983), magnetograms:** A = 14.307 ± 0.005, B = −1.980 ± 0.064, C = −2.15 ± 0.11, in the convention ω(θ) = A − B sin²θ − C sin⁴θ, per a published comparison table — [A&A 2025 comparison table](https://www.aanda.org/articles/aa/full_html/2025/11/aa55654-25/T1.html). **This conflicts with the "14.37, 2.30, 1.62" set in the brief, which could not be traced to Snodgrass (1983); the value 14.37 appears in a comparison table attributed to Brajša et al. (2002) for 1880–1976 sunspot groups, not to Snodgrass** — [A&A 2025 comparison table](https://www.aanda.org/articles/aa/full_html/2025/11/aa55654-25/T1.html). Note also that the SunPy `snodgrass` row converts to A ≈ 14.11, a third distinct value. **Check the original ApJ 270, 288 before quoting any of these.**
- **Snodgrass (1984), Doppler (quiet Sun):** A = 14.050 ± 0.016, B = −1.492 ± 0.005, C = −2.606 ± 0.019 — [A&A 2025 comparison table](https://www.aanda.org/articles/aa/full_html/2025/11/aa55654-25/T1.html)
- **Howard et al. (1983), Doppler:** A = 14.193, B = −1.708, C = −2.361 — [A&A 2025 comparison table](https://www.aanda.org/articles/aa/full_html/2025/11/aa55654-25/T1.html)
- **Howard et al. (1984), Mount Wilson sunspot positions 1921–1982:** ω = 14.52 − 2.84 sin²λ deg/day (two-term law only; the comparison paper notes a quadratic-only law "fits well the observations") — [arXiv:2508.08196](https://arxiv.org/pdf/2508.08196)
- **Balthasar et al. (1986), all spots:** A = 14.551, B = −2.87 — [A&A 2025 comparison table](https://www.aanda.org/articles/aa/full_html/2025/11/aa55654-25/T1.html)
- **Hathaway & Rightmire (2011), SOHO/MDI magnetograms:** A = 14.437, B = −1.48, C = −2.99 — [A&A 2025 comparison table](https://www.aanda.org/articles/aa/full_html/2025/11/aa55654-25/T1.html); paper at [Hathaway & Rightmire 2011, ApJ 729:80](https://webarchive.library.unt.edu/web/20130214215455/http:/solarscience.msfc.nasa.gov/papers/hathadh/2011HathawayRightmire.pdf)
- **Pelt, Korpi & Tuominen (2010), "Solar active regions: a nonparametric statistical analysis", A&A 513, A48:** the analysis uses **only the first appearance of each sunspot group**; the authors find that "the regions where spots form rotate differentially, in the same way the spots and groups do", and that the spatial correlations break down over about 7–15 rotations — [A&A 513, A48](https://www.aanda.org/articles/aa/abs/2010/05/aa13193-09/aa13193-09.html); preprint [arXiv:0908.4155](https://pdf.arxiv.org/pdf/0908.4155). The specific rotation-period values for first-appearance groups were **not extracted** in this session.

**The circularity risk, documented**
- Pelt, Tuominen & Brooke (2005) showed that "the bimodal structure of the distribution demonstrates that century-scale persistence of the active longitudes appear even in randomly distributed phases", tracing the artefact to a phase-jump selection step that "tends to introduce extra statistical dependencies between neighbouring maxima in different rotations" — [A&A 429, 1093 (2005)](https://www.aanda.org/articles/aa/full/2005/03/aa1357/aa1357.right.html); [arXiv:astro-ph/0508422](https://arxiv.org/pdf/astro-ph/0508422)
- The follow-up, Pelt et al. (2006) "Kinematic frames and 'active longitudes': does the Sun have a face?", reports that "despite a very thorough search in parameter space" they could not reproduce the century-persistent active longitudes, and that **"values obtained for the parameters of differential rotation are not stable across different methods of analysis proposed to track persistent active longitudes"** — [arXiv:astro-ph/0609345](https://ar5iv.labs.arxiv.org/html/astro-ph/0609345); [A&A DOI 10.1051/0004-6361:20065399](https://www.aanda.org/10.1051/0004-6361:20065399)
- The rebuttal: Usoskin, Berdyugina & Poutanen (2005) argue their new analysis "confirms the previous conclusions and dispels the doubts expressed by Pelt et al. that the active longitude separation is an artefact of the data processing" — [Berdyugina/Usoskin A&A 2005](https://cc.oulu.fi/~usoskin/personal/berd_AA_2005.pdf)
- A 2025 review states plainly: "Identification of activity nests, hot spots, or active longitudes is sensitive to the rotation rate assumed in the analysis" — [arXiv:2511.03646](https://arxiv.org/html/2511.03646v1); and that Berdyugina & Usoskin (2003) conclude active longitudes "can persist for much longer if changes in rotation rate relative to the Carrington rate are accounted for" — [arXiv:1502.07020](https://arxiv.org/pdf/1502.07020)
- A 2026 paper cites Pelt et al. (2005) for the general point that "apparent longitudinal preferences can arise from analysis methods applied to stochastic emergence patterns" — [arXiv:2608.12263](https://arxiv.org/pdf/2608.12263)

### Inferences
- For a 6-hour cadence the mean displacement of an AR at 15° latitude is roughly 3.5° per frame under any of these laws, so the *choice* of law matters little for frame-to-frame linking but matters a great deal for multi-rotation identity (a 0.2 deg/day error accumulates to ~5.4° per 27-day rotation, ~22° over four rotations).
- The defensible protocol implied by the Pelt critique: fix the rotation law *a priori* from an independent tracer-matched reference (e.g. Snodgrass magnetic or Howard sunspot), use it only for *prediction inside the tracker*, and run the downstream longitudinal-clustering test under that pre-registered law — never fit the rate on the same emergence catalogue being tested, and report sensitivity of the clustering result across at least the Carrington-rigid, Snodgrass and Howard laws.
- The three mutually inconsistent "Snodgrass 1983" coefficient sets encountered here (14.307 / 14.11 / 14.37) are a concrete reason to cite from the original paper and to state the sign convention explicitly in the project's code.

### Gaps
- The brief's "Hathaway Doppler" law could not be located; Hathaway & Rightmire (2011) is a *magnetogram* cross-correlation result, not Doppler. The Doppler references found are Snodgrass (1984) and Howard et al. (1983).
- Pelt et al. (2010) first-appearance rotation coefficients were not extracted.
- No source was found that quantifies the spurious rotation rate produced by the fit-then-test circularity (only that the fitted parameters are unstable).

---

## Q4. Defining lifetime, emergence time and decay time; threshold sensitivity; published distributions

### Takeaway
There is no single accepted definition: published emergence times use at least four different
rules (fixed fraction of peak flux, pore appearance in continuum, fixed flux threshold breach,
and piecewise-linear breakpoint), and tracked "lifetimes" are strongly conditioned on the
detector's threshold, minimum-longevity filter, and merge/split policy. Reported AR lifetime
distributions span ~1–34 days, and the fraction of regions persisting across more than one
Carrington rotation is reported at ~13% for one strictly defined long-lived cohort.

### Cited Findings

**Emergence-time definitions in use**
- *Fraction of peak flux*: the HMI emerging-active-region (HEAR) survey defines emergence as "the time at which the region has reached 10% of the maximum unsigned flux within the first 36 h after the active region is first recorded by NOAA" — [arXiv:1608.08005](https://arxiv.org/pdf/1608.08005)
- *Continuum pores*: another study takes emergence as the initial appearance of pores in continuum intensity, with a separate 575 Mx cm⁻² threshold applied to B_r pixels to exclude weak/zero flux from the timing — [arXiv:1705.02053](https://arxiv.org/pdf/1705.02053)
- *Threshold breach*: Rees-Crockford et al. define emergence as the initial breach of flux above a chosen threshold, matched to Toriumi et al.'s value — [arXiv:1811.12089](https://arxiv.org/pdf/1811.12089)
- *Piecewise-linear breakpoint*: a two-segment linear fit to the flux curve with "the intersection point of the segments ... defined as the emergence onset" — [arXiv:1811.12089](https://arxiv.org/pdf/1811.12089)
- Documented sensitivity: a 10% threshold "may appear very early, when the uncertainty in the total flux is relatively large", and "the exact maximum of a region's unsigned flux can also be somewhat uncertain"; several studies note the fitted onset t₀ precedes the first NOAA observation t_s — [arXiv:1811.12089](https://arxiv.org/pdf/1811.12089)

**Lifetime distributions**
- Simple ARs show a **bimodal** lifetime distribution with modes near 12 and 26 days and lifetimes spanning 1–34 days; complex ARs show a left-skewed distribution with mean ≈ 24 days over SC23+SC24 combined, 87.8% lasting longer than 20 days — [arXiv:2505.21759](https://arxiv.org/pdf/2505.21759)
- **Long-lived ARs (LLARs)**, defined as regions seen in at least two consecutive Carrington rotations that did not undergo significant new flux emergence once decay began, made up **13% of NOAA-numbered regions from 2011 to 2019**; LLARs were 3–6× more likely than other regions to produce a GOES C-class or greater flare — [arXiv:2510.24924](https://arxiv.org/html/2510.24924v1)
- An eight-month study (June–August 2022 window) found that most regions did not last a full rotation, and that new regions often appeared near earlier ones — [arXiv:2410.16555](https://arxiv.org/pdf/2410.16555)
- Decay/emergence rates: Plotnikov et al. (2023) measured the total unsigned flux decay rate for **910 ephemeral and active regions** in SDO/HMI LOS magnetograms from 2010 onward, finding the emergence rate follows a power law with a shallower slope than the decay-rate power law — [arXiv:2303.01321](https://arxiv.org/html/2303.01321v2)
- The Gnevyshev–Waldmeier rule relates a sunspot group's lifetime to its maximum area; an AR's lifetime should exceed that of its sunspot group — [arXiv:2303.01321](https://arxiv.org/html/2303.01321v2)
- Petrovay et al. (1999): decay-rate deviations are lognormal, with the surrounding plage field acting as multiplicative noise on the decay process — [arXiv:astro-ph/9906258](https://arxiv.org/pdf/astro-ph/9906258)
- Ugarte-Urra et al. (2015): from 304 Å light curves, AR evolution curves are scalable, so peak intensity can be used to estimate lifetime — [arXiv:1504.06633](https://arxiv.org/pdf/1504.06633) **[attribution of this finding to the specific paper is from a search synthesis; verify]**
- Nesting is strong enough to matter for emergence-event statistics: the classic Castenmiller et al. (1986) criterion counts a nest as ≥3 ARs within 4 Carrington rotations and within ±7.5° longitude and ±5° latitude, with 30–40% of ARs in 1959–1964 participating in nests — [arXiv:2511.03646](https://arxiv.org/html/2511.03646v1); a recent KDE+DBSCAN quantification gives a mean nesting degree ⟨D⟩ = 0.61 ± 0.12, "implying that about 60 percent all sunspot groups emerge within nests" — [arXiv:2512.17364](https://arxiv.org/html/2512.17364v2)

**Threshold / algorithm sensitivity of "lifetime" itself**
- DeForest et al. 2007: minimum-longevity filters alone vary by a factor of 2 between codes (10 vs 20 minutes); fragmentation and merging terminate identities while the flux survives, which "shortens measured lifetimes and inflates apparent turnover"; their conclusion is that average magnetic lifetimes from tracking "should be considered weak", and turnover-time results "depend strongly on the code used" — [arXiv:0704.2921](https://ar5iv.labs.arxiv.org/html/0704.2921)
- Feature counts below ~10¹⁸ Mx are unreliable across methods; the four codes agreed only for features of roughly 2–6 × 10¹⁸ Mx — [arXiv:0704.2921](https://ar5iv.labs.arxiv.org/html/0704.2921)
- HARP/SMARP lifetimes are padded by design (see Q1): the catalogued track extends 1–2 days before emergence and after decay, so a "SHARP lifetime" is not an AR lifetime — [ar5iv 2108.07918](https://ar5iv.arxiv.org/html/2108.07918); [Hoeksema et al. 2014](https://link.springer.com/article/10.1007/s11207-014-0516-8)

### Inferences
- Because the emergence-time definitions differ structurally (fraction-of-peak vs absolute-threshold vs breakpoint), reported emergence times are not comparable across studies, and a point-process analysis must pick one, state it, and report the event-rate under at least one alternative.
- For a point process over emergence events specifically, the fraction-of-peak definitions are hazardous because they are retrospective (they depend on the peak, which is only known after the fact) and because they shift systematically with detection threshold. A threshold-breach or breakpoint definition is more defensible for a prospective catalogue.
- The 13% LLAR figure is the only sourced number close to "fraction surviving more than one rotation", but it uses a stricter definition (no significant renewed emergence) and so is a *lower bound* on the raw multi-rotation survival fraction.

### Gaps
- No study was found that directly reports a plage-specific lifetime distribution derived from tracked magnetograms or EUV maps.
- No systematic sensitivity analysis of SHARP-based emergence times to the flux threshold was found.
- No clean, all-region published fraction of ARs surviving more than one Carrington rotation was found.

---

## Q5. Quantitative evaluation of tracking

### Takeaway
The computer-vision standard is now the MOTA / IDF1 / HOTA triad plus identity-switch and
fragmentation counts, with HOTA explicitly designed to balance detection against association;
for lineage-producing trackers the cell-tracking community's AOGM/TRA graph-edit metric is the
right analogue because it is the only one that scores division (split) events. Solar-specific
validation is almost entirely "compare to NOAA/SIDC catalogues" plus a crowd-sourced trajectory
benchmark.

### Cited Findings
- **HOTA**: Luiten et al., "HOTA: A Higher Order Metric for Evaluating Multi-Object Tracking", *IJCV* (2021), DOI [10.1007/s11263-020-01375-2](https://link.springer.com/article/10.1007/s11263-020-01375-2); preprint [arXiv:2009.07736](https://arxiv.org/pdf/2009.07736). The authors argue **MOTA weights detection too heavily and IDF1 weights association too heavily**; HOTA combines a detection score (DetA) and an association score (AssA) as their geometric mean, averaged over localisation thresholds — [PMC7881978](https://pmc.ncbi.nlm.nih.gov/articles/PMC7881978); a survey reports thresholds from 0.05 to 0.95 in 0.05 steps — [arXiv:2506.13457](https://arxiv.org/pdf/2506.13457)
- The HOTA paper lists five problems with IDF1, including **non-monotonicity in detection** — adding a correct detection can lower the score — whereas HOTA is strictly monotonic in detection — [arXiv:2009.07736](https://arxiv.org/pdf/2009.07736)
- MOTA remains "the most common benchmark metric, though it has been widely criticised", with IDF1 often a secondary metric; recent papers commonly report MOTA, IDF1, HOTA and ID switches together — [arXiv:2009.07736v2](https://arxiv.org/pdf/2009.07736v2.pdf); [arXiv:2609.15171](https://arxiv.org/pdf/2609.15171)
- **Lineage-aware metric (AOGM/TRA)**: graph-edit distance with weighted penalties for false positives, false negatives, missing/incorrect links and **mitosis (split) errors**; TRA = 1 − min(AOGM, AOGM₀)/AOGM₀ — [arXiv:2509.09943](https://arxiv.org/pdf/2509.09943); the acyclic-oriented-graph representation and its ability to handle division and death are from the original Cell Tracking Challenge measure paper — [PMC4686175](https://pmc.ncbi.nlm.nih.gov/articles/PMC4686175)
- **Solar-specific validation**: Kempton et al. benchmark HEK-based trajectories against a crowd-sourced trajectory database and report results "as good as or better than the event-specific detection module" for two event types over four years — [ApJ 869, 54 (2018)](https://ui.adsabs.harvard.edu/abs/2018ApJ...869...54K/abstract); earlier iterative-refinement work "compare[s] results to labeled data" and shows improvements over a non-hierarchical sequential approach — [IEEE Big Data 2014 record](https://www.bohrium.com/paper-details/tracking-solar-events-through-iterative-refinement/814583902357159937-664)
- **Detector benchmarking against NOAA/SIDC**: Verbeeck et al. benchmark SPoCA, SMART, ASAP and STARA, with "the overall detection performance of each algorithm ... benchmarked against NOAA and SIDC catalogues", plus tracking stability case studies on NOAA 10377 and 10365 — [arXiv:1109.0473](https://www.arxiv.org/abs/1109.0473)
- HARDAT (2026) is "evaluated against the NOAA and DSARD catalogues" but the abstract reports no quantitative metrics — [arXiv:2605.23150](https://arxiv.org/abs/2605.23150)
- DeForest et al. 2007 warn that weak-feature sensitivity claims require **noise-injection null tests**, and that their own dataset was not controlled for false positives; also that results are reproducible only when the algorithm is fully specified — [arXiv:0704.2921](https://ar5iv.labs.arxiv.org/html/0704.2921)

### Inferences
- For a lineage-producing AR tracker, TRA/AOGM is the metric that actually tests the thing the downstream science depends on (correct split/merge bookkeeping); HOTA/IDF1 should be reported alongside it to make the result legible to the CV-literate reader, and ID switches + track fragmentation counts reported raw.
- NOAA AR numbering is a *weak* reference standard, not ground truth: HARP/SMARP routinely detect 2–2.5× more regions than NOAA numbers over the same interval (127 SMARP / 137 SHARP vs 57 NOAA in one half-year), and the DPD–USAF cross-match succeeds "straightforwardly" for only ~80% of groups. Any MOTA-style score computed against NOAA will therefore be dominated by a detection-definition mismatch, not by tracking error.
- A practical validation design: hand-label a few hundred region trajectories (or reuse NOAA where unambiguous), compute TRA plus HOTA/IDF1, and separately report a noise-injection null test as DeForest recommends.

### Gaps
- The primary references for MOTA/MOTP (CLEAR metrics, Bernardin & Stiefelhagen 2008) and IDF1 (Ristani et al. 2016) were not retrieved in this session. **[UNVERIFIED]**
- No published solar study was found that reports MOTA/IDF1/HOTA for an AR tracker.
- The official Cell Tracking Challenge penalty weights were not verified against primary documentation.

---

## Q6. Periodic (wrap-around) longitude and missing frames

### Takeaway
Two sourced approaches exist for periodicity: **replicate near-boundary objects** before
clustering (the sunspot-nesting literature's method) or **use a tracker with native periodic
boundary conditions** (tobac's `PBC_flag`). For gaps, the two sourced mechanisms are trackpy's
`memory` parameter (vanish-and-reappear tolerance) and the Jaqaman LAP gap-closing pass, which
is the stronger option because it scores gap closures globally against merge/split alternatives.

### Cited Findings
- **Replication method** (Karapınar et al.): "we implement a wraparound correction by replicating sunspot groups near the boundary" — groups at φ > 275° are duplicated at φ − 360°, groups at φ < 85° are duplicated beyond φ + 360°, and "only groups within the original [0°,360°) range are retained when computing the nesting degree". Their KDE step does **not** use a periodic boundary; it only z-score normalises longitude and time — [arXiv:2512.17364v2](https://arxiv.org/html/2512.17364v2)
- **Native periodic boundaries**: tobac's `PBC_flag` ∈ {`'none'`, `'hdim_1'`, `'hdim_2'`, `'both'`}, with `min_h1/max_h1`, `min_h2/max_h2` specifying the wrapping extent, where `max − min` must equal the grid size in that dimension; periodic boundary treatments were added in tobac v1.5 — [tobac merge_split API](https://tobac.readthedocs.io/en/latest/api/generated/tobac.merge_split.html); [GMD 17, 5309 (2024)](https://gmd.copernicus.org/articles/17/5309/2024/)
- **Gap handling, local**: trackpy's `memory` is "the maximum number of frames during which a feature can vanish, then reappear nearby, and still be counted as the same particle" — [trackpy.link docs](https://soft-matter.github.io/trackpy/v0.6.4/generated/trackpy.link.html)
- **Gap handling, global**: the Jaqaman second LAP step closes gaps between track segments with cost `g_IJ`, simultaneously against merge (`m_IJ`) and split (`s_IJ`) hypotheses, "leading to a globally optimal solution" — [PMC2747604](https://pmc.ncbi.nlm.nih.gov/articles/PMC2747604)
- Relevant precedent for the Carrington frame: the sunspot-nesting analysis works "in the Carrington frame, defined to be co-rotating with about ±16° latitudes with a sidereal period of about 25.4 days", and gives no differential-rotation law or coefficients — [arXiv:2512.17364v2](https://arxiv.org/html/2512.17364v2)
- SPoCA's graph-edge condition already tolerates gaps implicitly: an edge is created if the time difference between two regions is "smaller than some value", they overlap, and "there is not already a path between them" — i.e. skipped frames can be bridged, but only when no existing path already connects the pair — [ar5iv 1208.1483](https://ar5iv.labs.arxiv.org/html/1208.1483)

### Inferences
- The cleanest formulation for a Carrington map is to make longitude a circular coordinate in the *cost function* rather than in the data: define Δφ = ((φ₁ − φ₂ + 180) mod 360) − 180 and use that everywhere a distance enters (IoU on wrapped masks, centroid distance, KD-tree queries on the (cos φ, sin φ, latitude) embedding). Replication-before-clustering, as in Karapınar et al., is the quick equivalent and is what a published paper actually did.
- Overlap-based association is itself the easiest place to get wrap-around wrong: compute mask intersections with `numpy.roll`-style wrapping, or pad each map by a duplicated strip wider than the maximum per-frame displacement (~4° at 6-hour cadence) and de-duplicate afterwards.
- With 6-hour cadence over four years (~5840 frames), isolated missing frames are better handled by a gap-closing pass than by raising `memory`, because `memory` does not re-score the alternative that the feature split or merged during the gap.

### Gaps
- No source was found on circular statistics (von Mises / Rayleigh tests) applied specifically to Carrington-longitude null models for emergence clustering; the sunspot-nesting paper uses an analytic Poisson test under uniform random emergence rather than a Monte Carlo null — [arXiv:2512.17364v2](https://arxiv.org/html/2512.17364v2)
- tobac's internal periodic-boundary algorithm is documented only at parameter level; the GMD full text would be needed for the method.

---

## Q7. Tracking active regions continuously around the full Sun, including the far side

### Takeaway
There is a real literature on far-side AR detection (helioseismic holography validated against
STEREO/EUVI), and recent work on assimilating far-side detections into surface flux transport
models, but **no retrieved paper demonstrates continuous identity-preserving tracking of
individual ARs around 360° of longitude**. The only solar code found that claims to maintain
identity across the limb over multiple rotations is SMART, via a "persistence" algorithm.

### Cited Findings
- **Method**: the Sun's far side "is essentially transparent to acoustic waves"; the standard pipeline propagates the near-side wavefield to far-side targets, multiplies forward and backward wavefields to measure a phase map, and subtracts a quiet-Sun reference — Yang, Gizon & Barucq — [arXiv:2211.07219](https://ar5iv.labs.arxiv.org/html/2211.07219)
- **Performance**: seismic maps averaged over 3 days give an AR detection rate "as high as 75%" with a low false discovery rate, on the authors' own test set; their improved method is described as enabling study of the evolution of medium-size far-side ARs — [arXiv:2211.07219](https://arxiv.org/pdf/2211.07219)
- **STEREO validation**: "Beginning in February 2011, the twin Solar Terrestrial Relations Observatory (STEREO) spacecraft provided a view of the entire far side of the Sun"; Liewer et al. report that 100% (22 of 22) of far-side seismic regions corresponded to an EUV plage in their comparison — Liewer et al., [arXiv:1709.07801](https://arxiv.org/pdf/1709.07801); earlier, more limited GONG-era comparison — [STEREO SWG 2010 presentation](https://stereo-ssc.nascom.nasa.gov/meetings/SWG/SWG_Mar_2010/farside.pdf)
- **Full-Sun EUV products**: combined SDO/AIA and STEREO/EUVI 304 Å maps give 360° coverage, "but it is limited by the availability of STEREO observations" — [arXiv:2609.00225](https://arxiv.org/pdf/2609.00225). The same paper presents "A Probabilistic Framework for Incorporating Helioseismic Far-Side Active Regions into SFT Models", i.e. flux-transport assimilation of far-side detections — [arXiv:2609.00225](https://arxiv.org/pdf/2609.00225)
- **HMI far-side products** are published twice daily — [arXiv:2503.07880](https://arxiv.org/pdf/2503.07880)
- **The only across-limb identity claim found**: SMART includes "a persistence algorithm" that links developed ARs to earlier emerging flux and tracks "regions beyond the limb through multiple solar rotations" — [arXiv:1006.5898](https://arxiv.org/pdf/1006.5898)
- **TARP/SHARP alternative**: a new TARPNUM per disk passage, with cross-passage identity delegated to the NOAA_ARS metadata keyword — [ar5iv 2108.07918](https://ar5iv.arxiv.org/html/2108.07918)
- STEREO's near-continuous far-side coverage is reported as having ended around 2014, limiting new work using the combined 360° EUV maps — reported in a search synthesis of [arXiv:2609.00225](https://arxiv.org/pdf/2609.00225). **[PARTLY UNVERIFIED — the end-of-coverage date was not confirmed from a primary source in this session; the usual cause cited is the loss of STEREO-B contact in October 2014 and STEREO-A's solar conjunction in 2015.]**

### Inferences
- For a project built on full-Sun Carrington maps that already include far-side coverage, the across-limb identity problem reduces to the ordinary tracking problem in the map frame — which is exactly why this data product is unusual and why no prior art on "identity through the limb" exists in the form the brief asks for. The relevant prior art is instead (a) SMART's persistence heuristic and (b) the TARP convention of separating per-passage tracks from a cross-passage object key.
- The 75% detection rate for 3-day-averaged helioseismic maps implies that if any part of the input maps is helioseismic rather than EUV, the tracker must model *detection dropout* explicitly (a gap-closing pass, not just overlap), because a quarter of far-side regions can be missing from a given frame.

### Gaps
- No paper was found that tracks individual ARs continuously around 360° of longitude with preserved identity across the limb. If one exists it was not surfaced by these searches.
- Turmon/Bobra's cross-passage NOAA_ARS linkage quality (how often it correctly re-identifies a returning region) is not quantified in the retrieved text.

---

## Cross-cutting recommendation for an implementable Python design

*(This section is synthesis, not a sourced finding. Every component below is sourced above.)*

1. **Detect** per frame (watershed as in SoFT, or HDBSCAN as in HARDAT); store area, total flux/intensity, flux-weighted centroid and quadrupole moments per DeForest et al.'s tabulation recommendation.
2. **Link** frame-to-frame with *mutual* maximum overlap (SoFT/SWAMIS rule), computing overlap on wrapped masks and after advancing the previous frame's mask by a pre-registered differential-rotation law (the SMARP "motion-compensated bitmap" approach).
3. **Second pass**: a Jaqaman-style LAP over track segments with explicit gap-closing, merge and split costs, solved with `scipy.optimize.linear_sum_assignment`, with Δφ computed circularly.
4. **Persist** the result as a directed acyclic lineage graph with two identity levels — *segment* (unbroken observed track) and *lineage/object* (what survives merges and splits) — exactly tobac's cell-vs-track distinction, with every birth/death classified in DeForest et al.'s taxonomy (isolated appearance, balanced/unbalanced emergence, fragmentation; and the time-reverse set for demise).
5. **Evaluate** with TRA/AOGM against hand-labelled lineages plus HOTA/IDF1/ID-switch counts, and report a noise-injection null test.
6. **Pre-register** the rotation law and the emergence-time definition, and report the clustering result under at least Carrington-rigid, Snodgrass-magnetic and Howard-sunspot laws, to avoid the Pelt et al. circularity.

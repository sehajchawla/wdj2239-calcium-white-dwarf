# WDJ223900.68+665500.58: a calcium-polluted white dwarf that faded by 25% in 2015

**Sehaj Hitesh Chawla** (Independent Researcher) · ORCID [0009-0009-6806-8566](https://orcid.org/0009-0009-6806-8566)

[![DOI](https://zenodo.org/badge/github/1492077673.svg)](https://doi.org/10.5281/zenodo.25076667)

The white dwarf **WDJ223900.68+665500.58** (Gaia DR4 2212797391765189760; G = 19.20; 275 pc)
faded by about 25% for six months in 2015 in Gaia DR4 epoch photometry. This repository shows
that **the star is polluted by calcium**: a public SDSS-V spectrum shows strong Ca II H and K
absorption along with He I lines. It is a metal-polluted, helium-atmosphere (DB(A)Z) white dwarf
that is accreting planetary material, which supports a planetary-debris origin for the 2015 event.

![Light curve and spectrum](figures/rnaas_fig1.png)

*(a) Pan-STARRS, Gaia DR4 G and ZTF, 2010-2025. (b) Gaia G, BP and RP in 2014.6-2016.6, with the
median of 12 field stars measured in the same transits (grey). (c) SDSS-V spectrum showing Ca II
K and H and He I lines.*

## Results

**Metal pollution (SDSS-V BOSS spectrum, 2022-11-16, one 900 s exposure, S/N ≈ 5)**
- The fiber was 0.15″ from the star's Gaia position, and SDSS targeted it by this Gaia ID.
- Ca II K: equivalent width 5.0 ± 0.9 Å (4.0-6.4 Å for different continuum and window choices;
  errors scaled by 1.2 from a null test on line-free windows). Ca II H: 3.9 ± 0.9 Å, possibly
  blended with H-epsilon. Lines at the stellar velocity (+17 km/s).
- Interstellar Ca II K at 275 pc is expected to be ≲ 0.3 Å, an order of magnitude weaker.
- He I 4471 and 5876 Å (3.7σ each), weak H-alpha (5.4 ± 1.8 Å), no H-beta.
- The SDSS redshift pipeline's best template is a calcium white dwarf. The SDSS-V SnowWhite
  classifier lists it only as an uncertain DB.

**The 2015 dimming (Gaia DR4)**
- At baseline in 2014.7-2015.0; 6% faint at 2015.17. All nine transits from 2015.27 to 2015.78
  are 19-30% faint in G. 3.5% faint at 2015.89; at baseline for all later transits to 2019.6.
- **Not instrumental:**
  - 12 field stars in the same transits have median relative flux 0.99-1.02.
  - Undimmed transits at the same scan angles as dimmed ones are at baseline.
  - Every dimmed transit has 8-9 CCD measurements and normal flags.
  - The nearest Gaia source is 7.9″ away.
- **Also seen in the separate BP/RP epoch spectra:** flux ratios 0.77 (BP) and 0.66 (RP).
  Their ratio, 1.16 (95% range 0.91-1.40), excludes the reddening expected from
  interstellar-like small dust grains, so the dimming is grey or slightly deeper in the red.
- Pan-STARRS (2010-2014) and ZTF (2018-2025) show no comparable dimming.

## Prior identifications
- Gaia DR3 flagged the star as variable (Eyer et al. 2023), and VSX lists it as a white-dwarf
  variable.
- The 2015 event was first listed as a candidate in two public Gaia DR4 search releases:
  - C. Vander Galien, [wd-fading-gaia-dr4](https://github.com/CraigVG/wd-fading-gaia-dr4)
    (lead "L4")
  - C. Olafson, [gaia-dr4-deep-dimming](https://github.com/carson-olaf/gaia-dr4-deep-dimming)
    (Silver candidate #4)
- We recovered it independently. The calcium pollution, the BP/RP colour, the scan-angle test
  and the 12-field-star test are new here.

## Reproducing the results
```bash
pip install -r requirements.txt
python3 scripts/sdss_lines.py                                          # Ca II, He I, H equivalent widths
python3 scripts/field_check.py 2212797391765189760 data/field_c1.csv 2015.2 2015.85   # field-star test
python3 scripts/scan_angle.py 2212797391765189760                      # scan-angle test
python3 scripts/xp_epoch_ratio.py data/xp/c1_EPOCH_SPECTRUM_XP.ecsv 2015.2 2015.85 plots/xp_ratio   # BP/RP depths
python3 scripts/rnaas_figure.py                                        # figure
```
These run offline from the files in `data/`. Outputs go to `plots/`, `data/sdss/` and `figures/`.

The search that found the star (`pull_wd.py` → `rank.py` → `fetch_lc.py` → `vet.py`) queries
the Gaia ESA archive. It selects 687,926 white dwarf candidates from DR4, keeps 105,767 with
clean photometry, ranks them by the skewness and faint tail of their flux distributions, and vets
their epoch photometry. It recovers the known debris transiters WD 1145+017, ZTF J0139+5245 and
ZTF J0328-1219 without prior input. `known.py` and `ztf.py` cross-match catalogues and fetch ZTF.

## Contents
| Path | What |
|---|---|
| `data/lc/` | Gaia DR4 epoch photometry of the star and 12 field stars |
| `data/epoch_astrometry/` | Gaia DR4 epoch astrometry (scan angles) |
| `data/xp/` | Gaia DR4 epoch and mean BP/RP spectra |
| `data/sdss/` | SDSS-V BOSS spectrum (spec-101715-59897-27021597837098647) |
| `data/ztf/`, `data/ps1/` | ZTF (IRSA) and Pan-STARRS DR2 (MAST) photometry |
| `results/` | BP/RP depth measurements |
| `figures/` | Figure and diagnostic plots |

## v1.1 additions: search selection, vetting and SDSS-V crossmatch

Reproduces the numbers in the Research Note (v5).

selection/
- `clean_sample_cut_statistics.parquet`: the 105,767 white-dwarf candidates with clean DR4 photometry
  (HR-diagram selection, ipd_frac_multi_peak <= 5, not blended, phot_g_n_cal >= 200, G < 19.5,
  phot_bp_n_contaminated_transits <= 5) with every statistic used by the cuts (scripts/rank.py):
  low_tail, hi_tail, min_depth, max_excess, rel_mad and their magnitude-bin references mad_ref, lt_ref,
  asym, dip_sig, min_asym, and the flags selA, selB.
  selA = skewness < -1 & asym > 3 & dip_sig > 2; selB = skewness < -0.5 & min_asym > 10 & min_depth > 8 mad_ref.
- `passing_final_cuts_157.csv`: the 157 clean sources with selA or selB.
- `vetted_415.csv`: the 415 light curves vetted: all 157 above, plus 258 from looser, earlier
  versions of the ranking. Verdicts from scripts/vet.py: no-dips, G-only-artefact (G dips without
  BP/RP dimming), REAL-candidate.
- `sdssv_snowwhite_x_dr4.csv`: SDSS-V DR19 Astra SnowWhite white dwarfs matched to the DR4 sample
  within 1.5 arcsec: 8,053 matched, 5,730 with clean photometry ("clean" column), 4 of which pass
  selA/selB (a CV, two photometric artefacts, and WDJ2239+6655).

scripts/: selection, vetting, injection-recovery, final candidate cut, calcium calibration,
accretion, grain size, recurrence and intra-visit analyses.

## Data credits
This work uses data from the ESA mission Gaia, processed by the Gaia Data Processing and Analysis
Consortium, and from SDSS-V, Pan-STARRS1 and ZTF, obtained through the ESA Gaia archive, the SDSS
Science Archive Server, MAST and IRSA. The archive data in `data/` remain under their providers'
terms. The code is MIT-licensed.

The analysis code was written with the assistance of a large language model (Claude, Anthropic).
The author verified the data, results and references.

## Citation
Please cite the Zenodo archive: Chawla, S. H. 2026, doi:[10.5281/zenodo.25076667](https://doi.org/10.5281/zenodo.25076667) (see `CITATION.cff`). A Research Note of the AAS describing these results is in preparation.

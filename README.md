# WDJ223900.68+665500.58: a calcium-polluted white dwarf with a six-month fade in Gaia DR4 photometry in 2015

**Sehaj Hitesh Chawla** (Independent Researcher) · ORCID [0009-0009-6806-8566](https://orcid.org/0009-0009-6806-8566)

[![DOI](https://zenodo.org/badge/github/1492077673.svg)](https://doi.org/10.5281/zenodo.25076667)

Code and data for a Research Note of the AAS (Chawla, Vander Galien, Olafson & Wasserbaech,
submitted to RNAAS) on the white dwarf **WDJ223900.68+665500.58** (Gaia DR4 2212797391765189760; G = 19.20;
275 pc). In Gaia DR4 epoch photometry it lost a median 26% of its flux for 185 days in 2015. Its SDSS-V
spectra show Ca II H and K absorption, first reported publicly by H. Wasserbaech
([skydex entry](https://github.com/macrogrants/skydex/blob/687b1f7c22b66ca8b932b7dc0509697aa92a2e23/findings/followups/gaia-dr4-5266565932888683904/j2239-calcium.md)).
This repository tests the 2015 event and adds a calcium abundance and accretion rate.

![Light curve and spectrum](figures/rnaas_fig1.png)

*(a) Pan-STARRS, Gaia DR4 G and ZTF, 2010-2025. (b) Gaia G, BP and RP in 2014.6-2016.6, with the
median of 12 field stars measured in the same transits (grey). (c) SDSS-V spectrum (2022) showing
Ca II K and H.*

## Results

**Calcium (SDSS-V BOSS spectra, 2022 November 14 and 2024 November 1, 900 s each, S/N ≈ 5)**
- EW(Ca II K) = 4.8 ± 0.8 Å (2022) and 5.1 ± 0.8 Å (2024), consistent with Wasserbaech and unchanged
  over two years. A shorter 2024 November 10 exposure (S/N ≈ 3, 2.6 ± 2.0 Å) is consistent but not used.
- Interstellar Ca II K at 275 pc is expected to be ≲ 0.3 Å. H-beta is absent; He I 4471, 5876 Å and
  H-alpha are marginal, so DBZ and DZ are both possible.
- Calibrated against 113 polluted helium-atmosphere white dwarfs: log(Ca/He) ≈ -7.8 ± 1.4, dominated by
  the temperature uncertainty. For steady accretion of bulk-Earth material this gives
  5×10^7 - 4×10^10 g/s.
- The calcium is consistent with accretion of planetary material. Two low-resolution spectra cannot
  exclude circumstellar gas or an unresolved companion, and the link to the 2015 fade is not shown.

**The 2015 dimming (Gaia DR4)**
- At baseline in 2014.7-2015.0; 6% faint at 2015.17. Nine transits from 2015 April 10 to October 12
  have a median G flux loss of 26% (range 19-30%). 4% faint on 2015 November 22; at baseline in all
  later transits to 2020 January.
- Instrumental causes are disfavoured:
  - 12 field stars in the same transits have median relative flux 0.99-1.02.
  - Undimmed transits at the same scan angles as dimmed ones are at baseline.
  - Every dimmed transit has 8-9 CCD measurements and normal flags.
  - The nearest Gaia source (7.9″) is constant during the event.
- BP and RP epoch spectra: median flux ratios 0.78 (BP) and 0.66 (RP), ratio 1.19 (95%: 0.91-1.35).
  No significant reddening is detected, which disfavours small interstellar-like grains.
- ATLAS (five frames on 2015 October 10 and 12) does not confirm the fade, so the event rests on Gaia
  alone. Pan-STARRS (2010-2014) and ZTF (2018-2025) show no comparable dimming.

## Prior identifications
- The 2015 event was first listed as a candidate in two public Gaia DR4 search releases:
  - C. Vander Galien, [wd-fading-gaia-dr4](https://github.com/CraigVG/wd-fading-gaia-dr4)
    (lead "L4")
  - C. Olafson, [gaia-dr4-deep-dimming](https://github.com/carson-olaf/gaia-dr4-deep-dimming)
    (Silver candidate #4)
- The Ca II absorption was first reported by H. Wasserbaech (skydex entry linked above).
- Gaia DR3 flagged the star as variable (Eyer et al. 2023).
- We recovered the event independently in our own search. The calcium abundance and accretion
  rate, the BP/RP colour, the scan-angle and field-star tests and the ATLAS check are added here.

## Reproducing the results
```bash
pip install -r requirements.txt
python3 scripts/sdss_lines.py                                          # Ca II, He I, H equivalent widths (2022 spectrum)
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
Please cite the Zenodo archive: Chawla, S. H. 2026, doi:[10.5281/zenodo.25076667](https://doi.org/10.5281/zenodo.25076667) (see `CITATION.cff`). A Research Note of the AAS describing these results has been submitted to RNAAS.

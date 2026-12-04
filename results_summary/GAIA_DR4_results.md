# Gaia DR4 check (run 2026-12-04)

Script: `gaia_dr4_check.py`. The data come from the Gaia archive TAP service (gea.esac.esa.int). Outputs are written to `results/gaia_dr4/`.

## TIC 308184057 (Gaia DR3 5223463775709403520)

| Quantity | Gaia DR4 value |
|---|---|
| DR4 source_id | 5223463775709403520, the same ID as in DR3 (0.025″ from the DR3 position, probable match) |
| G, BP−RP | 15.29, 1.58 |
| Parallax | 2.338 ± 0.015 mas (≈ 428 pc); GSP-Phot distance 422 pc |
| RUWE | 0.970 |
| astrometric_excess_noise | 0.0 |
| ipd_frac_multi_peak, ipd_frac_odd_win | 0, 0 |
| blended | 0 |
| phot_variable_flag | NON_VARIABLE (score 2e-4) |
| GSP-Phot Teff, log g | 4552 K, 4.63 (K dwarf) |
| RVS radial velocity | 18.7 ± 4.4 km/s (32 transits) |

There are no entries for this star in gaia_exoplanet_candidates or in any of the non-single-star tables: nss_two_body_orbit, nss_acceleration_astro, nss_multiplicity, nss_resolved_pair, nss_non_linear_spectro and rvs_two_body_orbit.

There are also no entries in the variability tables vari_planetary_transit, vari_eclipsing_binary, vari_rotation_modulation and vari_classifier_result. The vari_summary query was rejected by the archive.

Gaia DR4 therefore shows no sign that the star is a binary and no stellar variability. The earlier DR3-based vetting still holds.

Neighbours within 30″:

| G | Separation | Note |
|---|---|---|
| 21.25 | 19.9″ | |
| 16.43 | 23.1″ | TIC 308184061 |
| 15.87 | 26.3″ | |
| 20.28 | 27.3″ | |

There is no new source within 19.9″, which matches DR3.

## DR4 survey (southern sky)

The DR4 candidates were cross-matched within 5″ against the NASA Exoplanet Archive TOI and PSCompPars tables.

- **gaia_exoplanet_candidates:** 9586 entries in total, of which 944 are already known and 8642 are not in the NASA lists. Most of these are astrometric orbit or probability-based candidates.
- **Southern unregistered K/M candidates** (BP−RP > 1.0, dec < −15): 1512. These are listed in `exoplanet_candidates_south_KM_unregistered.csv`.
- **vari_planetary_transit, dec < −15:** 429 detections, of which 233 are not in the NASA lists (G = 8.9–14.8). These are listed in `planetary_transit_south_not_in_nasa_lists.csv`.

These are Gaia's own published candidates, so they are a cross-check list and not new discoveries from this project. The southern transit detections can be tested against TESS light curves using the frozen pipeline.

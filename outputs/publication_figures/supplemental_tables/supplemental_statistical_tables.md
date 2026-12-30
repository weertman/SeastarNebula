# Supplemental statistical tables

Unified GLMM (`glmmTMB` NB2 with Site + Dive random intercepts, MLE dispersion, `DHARMa` diagnostics), site-leverage and Whidbey-exclusion sensitivity analyses, mixed-effects and within-site body-size comparisons, ShoreZone agreement (with Cohen's κ), and revised exact/multinomial settlement statistics.

## S Table 1. Survey analysis input and dive-nesting summary

| Quantity | Value |
| --- | --- |
| Survey habitat-depth bins (rows) | 3,978 |
| Survey sites | 133 |
| Basins | 9 |
| Survey-level habitat categories | 6 (5 in count GLMM; Sponge Garden had 0 detections in 15 bins) |
| Total survey effort, hours | 848.0 |
| Total P. helianthoides observed | 2,651 |
| Bins with zero P. helianthoides | 85.3% |
| Unique site-date dive clusters | 777 (median 4, max 24 bins/dive) |
| Survey bin duration, min (median; 5th–90th pct; range) | 10; 3–26; 1–118 |
| Positive individual length measurements | 1,954 (73.7% of counted stars) |
| Sites with positive length measurements | 48 |

## S Table 2. Unified GLMM sensitivity suite (depth, temporal, effort, site leverage, Whidbey exclusion, survey-level habitat, and ShoreZone)

| Model / Sensitivity Analysis | Focal term | IRR / OR | 95% CI | p | Bins | Sites | AIC | Note |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| NB2 GLMM: Basin + Habitat (no DepthBin) | SiteHasEelgrass | 2.88 | 1.31–6.31 | 0.008 | 3,963 | 133 | 4373.6 | Site+Dive RE |
| NB2 GLMM: Primary (+ DepthBin) | SiteHasEelgrass | 2.91 | 1.33–6.38 | 0.008 | 3,963 | 133 | 4339.2 | Primary model; excl. Sponge Garden |
| NB2 GLMM: + DepthBin + Year + Season | SiteHasEelgrass | 2.99 | 1.37–6.55 | 0.006 | 3,960 | 133 | 4313.4 | 2022-2025 surveys with valid dates |
| NB2 GLMM: + DepthBin + log(Site effort) | SiteHasEelgrass | 3.13 | 1.40–6.99 | 0.005 | 3,963 | 133 | 4340.7 | Tests effort-dependent eelgrass recording |
| NB2 GLMM: log(Site total hours) covariate | LogSiteTotalHours | 0.90 | 0.67–1.22 | 0.503 | 3,963 | 133 | 4340.7 | Effort covariate in S04 |
| NB2 GLMM: Excl. Strait of Georgia | SiteHasEelgrass | 2.75 | 1.24–6.06 | 0.012 | 3,955 | 131 | 4325.7 | Excludes 2-site / 1-hr basin |
| NB2 GLMM: Shallow transects only | SiteHasEelgrass | 7.38 | 1.28–42.56 | 0.025 | 1,032 | 96 | 943.8 | Basins with >=1 shallow detection |
| NB2 GLMM: Shallow only (excl. Whidbey) | SiteHasEelgrass | 3.00 | 0.47–19.19 | 0.245 | 793 | 87 | 470.1 | Shallow transects outside Whidbey |
| NB2 GLMM: Excl. Top 1 site (Langley) | SiteHasEelgrass | 2.72 | 1.24–6.00 | 0.013 | 3,751 | 132 | 3398.8 | Removes 31.7% of total count |
| NB2 GLMM: Excl. Top 3 sites | SiteHasEelgrass | 2.06 | 1.00–4.25 | 0.051 | 3,618 | 130 | 2604.0 | Removes 66.1% of total count |
| NB2 GLMM: Excl. Top 4 Whidbey sites | SiteHasEelgrass | 1.56 | 0.87–2.81 | 0.139 | 3,528 | 129 | 2229.8 | Removes 72.8% of total count |
| NB2 GLMM: Excl. Top 6 sites | SiteHasEelgrass | 1.42 | 0.77–2.64 | 0.263 | 3,445 | 127 | 1965.3 | Removes 78.6% of total count |
| NB2 GLMM: Excl. Whidbey Basin | SiteHasEelgrass | 1.26 | 0.69–2.30 | 0.444 | 3,094 | 121 | 2110.6 | Tests general Salish Sea effect outside Whidbey |
| NB2 GLMM: Whidbey Basin only | SiteHasEelgrass | 34.02 | 3.98–290.51 | 0.001 | 869 | 12 | 2150.6 | Within-Whidbey eelgrass contrast |
| Survey-level habitat only: Eelgrass vs Nat. Reef | HabitatTypeEelgrass | 0.80 | 0.45–1.42 | 0.456 | 3,963 | 133 | 4344.0 | Without SiteHasEelgrass |
| Survey-level habitat only: Soft Bottom vs Nat. Reef | HabitatTypeSoft Bottom | 1.01 | 0.68–1.51 | 0.953 | 3,963 | 133 | 4344.0 | Without SiteHasEelgrass |
| Binomial GLMM: Survey detection OR (All sites) | SiteHasEelgrass | 2.95 | 1.14–7.63 | 0.026 | 3,963 | 133 | 1825.3 | Presence/absence sensitivity |
| Binomial GLMM: Survey detection OR (Excl. Whidbey) | SiteHasEelgrass | 1.26 | 0.59–2.70 | 0.546 | 3,094 | 121 | 1232.9 | Presence/absence outside Whidbey |
| ShoreZone Continuous vs Absent (All matched sites) | SZ_EelgrassContinuous | 37.73 | 10.65–133.71 | <0.001 | 3,712 | 104 | 4192.4 | Integrated ShoreZone GLMM |
| ShoreZone Patchy vs Absent (All matched sites) | SZ_EelgrassPatchy | 0.88 | 0.44–1.75 | 0.708 | 3,712 | 104 | 4192.4 | Integrated ShoreZone GLMM |
| ShoreZone Continuous vs Absent (Excl. Whidbey) | SZ_EelgrassContinuous | 2.25 | 0.14–36.62 | 0.568 | 2,850 | 94 | 1985.1 | Integrated ShoreZone GLMM outside Whidbey |

## S Table 3. Primary NB2 GLMM terms (Site + Dive RE, + DepthBin, excluding 15 Sponge Garden zero-count bins)

| Primary NB2 GLMM term | Term group | IRR | 95% CI | p |
| --- | --- | --- | --- | --- |
| Eelgrass recorded at site | Focal eelgrass term | 2.91 | 1.33–6.38 | 0.008 |
| Basin: Hood Canal | Basin covariate | 32.74 | 11.02–97.25 | <0.001 |
| Basin: Strait of Juan de Fuca | Basin covariate | 22.83 | 6.12–85.17 | <0.001 |
| Basin: Whidbey | Basin covariate | 16.03 | 4.91–52.27 | <0.001 |
| Basin: Strait of Georgia | Basin covariate | 12.15 | 0.57–260.74 | 0.110 |
| Basin: Admiralty Inlet | Basin covariate | 3.27 | 0.77–13.97 | 0.110 |
| Basin: Howe Sound | Basin covariate | 0.67 | 0.11–4.00 | 0.656 |
| Basin: San Juan | Basin covariate | 0.38 | 0.11–1.38 | 0.143 |
| Basin: South | Basin covariate | 0.11 | 0.01–1.10 | 0.061 |
| Habitat: Soft Bottom | Habitat covariate | 0.96 | 0.65–1.44 | 0.851 |
| Habitat: Kelp Forest | Habitat covariate | 0.82 | 0.35–1.88 | 0.632 |
| Habitat: Eelgrass | Habitat covariate | 0.75 | 0.42–1.33 | 0.327 |
| Habitat: Artificial Reef | Habitat covariate | 0.39 | 0.25–0.63 | <0.001 |
| Depth bin: Intermediate | Depth covariate | 2.26 | 1.73–2.94 | <0.001 |
| Depth bin: Deep | Depth covariate | 1.64 | 1.18–2.28 | 0.003 |

## S Table 4. Descriptive habitat-by-eelgrass and basin-by-eelgrass cells

| Grouping | Group | Eelgrass status | Bins | Sites | Survey hours | P. helianthoides | Total rate hr^-1 | Mean bin rate hr^-1 | Sparse cell |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Habitat × eelgrass | Soft Bottom | Eelgrass at site | 536 | 32 | 105.0 | 1,484 | 14.14 | 12.97 | No |
| Habitat × eelgrass | Eelgrass | Eelgrass at site | 243 | 34 | 31.2 | 175 | 5.60 | 4.10 | No |
| Habitat × eelgrass | Artificial Reef | Eelgrass at site | 548 | 16 | 131.5 | 523 | 3.98 | 3.14 | No |
| Habitat × eelgrass | Kelp Forest | Eelgrass at site | 48 | 4 | 13.2 | 31 | 2.35 | 1.93 | No |
| Habitat × eelgrass | Soft Bottom | No eelgrass at site | 316 | 41 | 52.0 | 73 | 1.40 | 1.39 | No |
| Habitat × eelgrass | Natural Reef | Eelgrass at site | 368 | 20 | 80.1 | 95 | 1.19 | 1.30 | No |
| Habitat × eelgrass | Natural Reef | No eelgrass at site | 1,377 | 78 | 290.9 | 229 | 0.79 | 0.77 | No |
| Habitat × eelgrass | Artificial Reef | No eelgrass at site | 468 | 17 | 126.4 | 39 | 0.31 | 0.20 | No |
| Habitat × eelgrass | Kelp Forest | No eelgrass at site | 59 | 17 | 13.6 | 2 | 0.15 | 0.03 | No |
| Habitat × eelgrass | Sponge Garden | Eelgrass at site | 3 | 1 | 1.0 | 0 | 0.00 | 0.00 | Yes |
| Habitat × eelgrass | Sponge Garden | No eelgrass at site | 12 | 2 | 3.1 | 0 | 0.00 | 0.00 | Yes |
| Basin × eelgrass | Whidbey | Eelgrass at site | 506 | 6 | 122.5 | 1,940 | 15.84 | 16.88 | No |
| Basin × eelgrass | Strait of Georgia | Eelgrass at site | 4 | 1 | 0.5 | 3 | 6.43 | 5.73 | Yes |
| Basin × eelgrass | Hood Canal | Eelgrass at site | 143 | 4 | 27.9 | 141 | 5.04 | 5.17 | No |
| Basin × eelgrass | Strait of Juan de Fuca | Eelgrass at site | 177 | 4 | 40.3 | 200 | 4.96 | 4.36 | No |
| Basin × eelgrass | Hood Canal | No eelgrass at site | 354 | 19 | 66.5 | 242 | 3.64 | 3.39 | No |
| Basin × eelgrass | Strait of Juan de Fuca | No eelgrass at site | 18 | 5 | 10.1 | 20 | 1.98 | 4.42 | Yes |
| Basin × eelgrass | Admiralty Inlet | Eelgrass at site | 90 | 3 | 15.9 | 7 | 0.44 | 0.57 | No |
| Basin × eelgrass | Admiralty Inlet | No eelgrass at site | 270 | 5 | 85.6 | 33 | 0.39 | 0.53 | No |
| Basin × eelgrass | Central | No eelgrass at site | 350 | 15 | 73.5 | 24 | 0.33 | 0.18 | No |
| Basin × eelgrass | Central | Eelgrass at site | 501 | 10 | 98.3 | 15 | 0.15 | 0.20 | No |
| Basin × eelgrass | Howe Sound | No eelgrass at site | 158 | 9 | 30.0 | 4 | 0.13 | 0.20 | No |
| Basin × eelgrass | San Juan | No eelgrass at site | 656 | 35 | 121.5 | 14 | 0.12 | 0.08 | No |
| Basin × eelgrass | Whidbey | No eelgrass at site | 363 | 6 | 87.9 | 6 | 0.07 | 0.06 | No |
| Basin × eelgrass | South | Eelgrass at site | 162 | 3 | 29.5 | 2 | 0.07 | 0.07 | No |
| Basin × eelgrass | Howe Sound | Eelgrass at site | 21 | 1 | 3.8 | 0 | 0.00 | 0.00 | Yes |
| Basin × eelgrass | Strait of Georgia | No eelgrass at site | 4 | 1 | 0.5 | 0 | 0.00 | 0.00 | Yes |
| Basin × eelgrass | San Juan | Eelgrass at site | 142 | 2 | 23.2 | 0 | 0.00 | 0.00 | Yes |
| Basin × eelgrass | South | No eelgrass at site | 59 | 4 | 10.5 | 0 | 0.00 | 0.00 | Yes |

## S Table 5. Length distribution-shape analyses (with site-cluster bootstrap 95% CIs and basin-stratified sensitivity)

| Panel/contrast | Comparison | N individuals | N sites | KS D | KS 95% CI | KS p/q | Energy distance | Energy p/q or CI | Sparse |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Soft Bottom only | Eelgrass at site vs No eelgrass at site | 1,052 vs 59 | 11 vs 10 | 0.623 | 0.21–0.80 | p=0.001; q=0.006 | 4.009 | p=0.001; q=0.006 | No |
| Natural Reef only | Eelgrass at site vs No eelgrass at site | 98 vs 180 | 9 vs 23 | 0.316 | 0.13–0.76 | p=0.368; q=0.614 | 1.953 | p=0.343; q=0.572 | No |
| Overall positive length distribution | Eelgrass at site vs No eelgrass at site | 1,698 vs 256 | 17 vs 31 | 0.259 | 0.20–0.53 | p=0.110; q=0.275 | 1.600 | p=0.051; q=0.126 | No |
| Kelp Forest only | Eelgrass at site vs No eelgrass at site | 22 vs 2 | 2 vs 1 | 0.409 | 0.41–1.00 | p=1.000; q=1.000 | 1.828 | p=1.000; q=1.000 | Yes |
| Artificial Reef only | Eelgrass at site vs No eelgrass at site | 384 vs 15 | 5 vs 5 | 0.353 | 0.19–0.74 | p=0.655; q=0.819 | 1.566 | p=0.637; q=0.796 | Yes |
| Soft Bottom (basin-stratified) | Eelgrass at site vs No eelgrass at site | 1,052 vs 59 | 11 vs 10 | 0.623 | 0.21–0.80 | p=0.016 | 4.009 | p=0.019 | No |
| Soft Bottom excl. Whidbey (basin-stratified) | Eelgrass at site vs No eelgrass at site | 89 vs 59 | 6 vs 10 | 0.628 | 0.22–0.84 | p=0.167 | 4.297 | p=0.068 | No |
| S2 panel: Eelgrass at site | Eelgrass vs Artificial Reef | 142 vs 384 | 6 vs 5 | 0.513 | 0.23–0.81 | sensitivity q=<0.001 | 2.475 | bootstrap CI: 0.86–4.79 | No |
| S2 panel: Eelgrass at site | Soft Bottom vs Eelgrass | 1,052 vs 142 | 11 vs 6 | 0.459 | 0.20–0.59 | sensitivity q=<0.001 | 2.038 | bootstrap CI: 0.78–2.73 | No |
| S2 panel: Eelgrass at site | Eelgrass vs Natural Reef | 142 vs 98 | 6 vs 9 | 0.441 | 0.21–0.90 | sensitivity q=<0.001 | 3.112 | bootstrap CI: 1.06–6.22 | No |
| S2 panel: Eelgrass at site | Soft Bottom vs Natural Reef | 1,052 vs 98 | 11 vs 9 | 0.406 | 0.24–0.86 | sensitivity q=<0.001 | 2.192 | bootstrap CI: 1.26–5.12 | No |
| S2 panel: Eelgrass at site | Artificial Reef vs Natural Reef | 384 vs 98 | 5 vs 9 | 0.371 | 0.23–0.81 | sensitivity q=<0.001 | 1.970 | bootstrap CI: 1.18–4.75 | No |
| S2 panel: Eelgrass at site | Soft Bottom vs Artificial Reef | 1,052 vs 384 | 11 vs 5 | 0.123 | 0.05–0.67 | sensitivity q=<0.001 | 0.549 | bootstrap CI: 0.17–3.43 | No |
| S2 panel: No eelgrass at site | Soft Bottom vs Natural Reef | 59 vs 180 | 10 vs 23 | 0.502 | 0.17–0.72 | sensitivity q=<0.001 | 3.820 | bootstrap CI: 0.87–5.40 | No |

## S Table 6. Exploratory ShoreZone random-forest summary

### S Table 6A. Model performance

| Metric | Value |
| --- | --- |
| Survey sites with complete ShoreZone features | 104 |
| One-hot encoded ShoreZone features | 77 |
| Cross-validated R^2, mean ± SD | 0.104 ± 0.263 |
| Prediction vs observed Pearson r | 0.291 |
| Prediction vs observed p | 0.003 |
| RMSE, individuals hr^-1 | 5.08 |
| MAE, individuals hr^-1 | 2.64 |

### S Table 6B. Top ShoreZone permuted features

| Feature | Prediction loss | SE |
| --- | --- | --- |
| Eelgrass: continuous | 0.292 | 0.065 |
| BC shoreline type: Sand beach | 0.069 | 0.028 |
| Low-exposure sand/gravel habitat | 0.05 | 0.013 |
| Oyster beds: absent | 0.036 | 0.006 |
| Oyster beds: patchy | 0.009 | 0.004 |
| Fucus band: patchy | 0.009 | 0.002 |
| Eelgrass: absent | 0.005 | 0.002 |
| Supratidal + two intertidal + subtidal components | 0.005 | 0.003 |
| Eelgrass: patchy | 0.004 | 0.003 |
| Ulva green algae: absent | 0.003 | 0.002 |

## S Table 7. ShoreZone group contrasts and eelgrass agreement tests (including Cohen's κ)

### S Table 7A. Protected-exposure by continuous-eelgrass group summaries

| Exposure group | ShoreZone eelgrass group | Sites | Mean encounter rate hr^-1 | SE | Median encounter rate hr^-1 | P. helianthoides | Survey hours |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Protected / very protected | Eelgrass: continuous | 6 | 15.29 | 5.97 | 11.75 | 1,931 | 110.6 |
| Protected / very protected | Other | 41 | 1.8 | 0.45 | 0.1 | 333 | 269.6 |
| Other exposure | Other | 62 | 1.01 | 0.32 | 0.0 | 336 | 429.6 |
| Other exposure | Eelgrass: continuous | 2 | 1.0 | 1.0 | 1.0 | 1 | 1.7 |

### S Table 7B. Group tests

| Contrast | Test | Statistic | p |
| --- | --- | --- | --- |
| protected_continuous_eelgrass_vs_all_other | Mann-Whitney U | 532.5 | 0.003 |
| continuous_eelgrass_vs_other_zos | Mann-Whitney U | 631.0 | 0.008 |
| four_fig4b_groups | Kruskal-Wallis | 11.42 | 0.01 |
| protected_or_very_protected_vs_other_exposure | Mann-Whitney U | 1863.0 | 0.023 |

### S Table 7C. ShoreZone vs survey-recorded eelgrass agreement tests

| Agreement contrast | Test | Statistic | df | p | Effect | Effect value |
| --- | --- | --- | --- | --- | --- | --- |
| shorezone_three_category_by_diver_binary | chi-square | 12.092 | 2 | 0.002 | Cramers_V | 0.341 |
| shorezone_any_eelgrass_by_diver_binary | Fisher exact | 3.549 |  | 0.005 | phi | 0.265 |
| shorezone_any_eelgrass_by_diver_binary_kappa | Cohen kappa | 0.282 |  | 0.005 | Cohens_kappa | 0.282 |

## S Table 8. GLMM family/zero-inflation DHARMa diagnostics, Basin × Eelgrass LRTs, and site concentration

### S Table 8A. Candidate GLMM families and DHARMa residual checks

| Candidate Model | SiteHasEelgrass IRR | 95% CI | p | AIC | Est. θ | Pred zero % | DHARMa disp p | DHARMa ZI p |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Poisson GLMM (Site + Dive RE) | 3.08 | 1.41–6.74 | 0.005 | 4786.3 | 1.00 | 83.5% | <0.001 | <0.001 |
| NB2 GLMM (Site RE only) | 2.59 | 1.22–5.50 | 0.013 | 4451.7 | 0.62 | 85.3% | 0.088 | 0.280 |
| NB2 GLMM (Site + Dive RE; Primary) | 2.91 | 1.33–6.38 | 0.008 | 4339.2 | 1.13 | 84.6% | 0.672 | 0.496 |
| NB1 GLMM (Site + Dive RE) | 2.99 | 1.55–5.77 | 0.001 | 4288.2 | 1.94 | 85.9% | 0.136 | 0.976 |
| Zero-inflated NB2 (constant ZI) | 2.92 | 1.34–6.38 | 0.007 | 4340.9 | 1.28 | 84.9% | 0.696 | 0.560 |
| Zero-inflated NB2 (habitat ZI) | 2.95 | 1.36–6.40 | 0.006 | 4342.4 | 1.65 | 85.3% | 0.960 | 0.744 |
| Hurdle truncated NB2 | 1.80 | 0.93–3.49 | 0.083 | 4651.0 | 1.84 | 80.8% | 0.024 | 0.128 |

### S Table 8B. Formal Basin × SiteHasEelgrass interaction LRTs

| Interaction LRT | AIC (additive) | AIC (interaction) | Chi-sq | df | p |
| --- | --- | --- | --- | --- | --- |
| Whidbey x SiteHasEelgrass (7 multi-site basins) | 4284.3 | 4267.1 | 19.26 | 1 | <0.001 |
| Basin x SiteHasEelgrass (5 basins w/ detections in both groups) | 4147.1 | 4135.3 | 19.78 | 4 | <0.001 |

### S Table 8C. Individual site concentration of observed P. helianthoides

| Site subset | Sites | P. helianthoides | % of all stars | Survey hours |
| --- | --- | --- | --- | --- |
| Top 1 site | 1 | 841 | 31.7% | 61.5 |
| Top 3 sites | 3 | 1,753 | 66.1% | 90.1 |
| Top 4 sites | 4 | 1,929 | 72.8% | 109.9 |
| Top 6 sites | 6 | 2,083 | 78.6% | 128.0 |
| Whidbey eelgrass-recorded sites | 6 | 1,940 | 73.2% | 122.5 |

## S Table 9. Mixed-effects body-size GLMM and within-site paired habitat comparisons

### S Table 9A. Log(Length) GLMM terms (Site random intercept)

| Length GLMM | Term | Length ratio | 95% CI | p | Individuals | Sites |
| --- | --- | --- | --- | --- | --- | --- |
| Length_Habitat_refEelgrass_Basin_SiteRE | HabitatTypeEGArtificial Reef | 1.86 | 1.65–2.10 | <0.001 | 1,954 | 48 |
| Length_Habitat_refEelgrass_Basin_SiteRE | HabitatTypeEGKelp Forest | 1.00 | 0.77–1.30 | 0.997 | 1,954 | 48 |
| Length_Habitat_refEelgrass_Basin_SiteRE | HabitatTypeEGNatural Reef | 2.07 | 1.77–2.43 | <0.001 | 1,954 | 48 |
| Length_Habitat_refEelgrass_Basin_SiteRE | HabitatTypeEGSoft Bottom | 1.70 | 1.54–1.88 | <0.001 | 1,954 | 48 |
| Length_SoftBottom_SiteEG_Basin_SiteRE | SiteHasEelgrass | 0.82 | 0.47–1.45 | 0.503 | 1,111 | 21 |
| Length_SoftBottom_ExclWhidbey_SiteRE | SiteHasEelgrass | 0.82 | 0.43–1.58 | 0.556 | 148 | 16 |

### S Table 9B. Within-site paired Eelgrass vs adjacent habitats

| Site | Basin | Eelgrass n | Eelgrass median (cm) | Adjacent habitats n | Adjacent median (cm) | Mann-Whitney p |
| --- | --- | --- | --- | --- | --- | --- |
| Beverly Beach | Whidbey | 75 | 9.0 | 402 | 18.0 | <0.001 |
| Freeland Park | Whidbey | 14 | 21.0 | 151 | 23.0 | 0.168 |
| Holmes Harbor | Whidbey | 1 | 10.0 | 96 | 15.5 | 0.163 |
| Sekiu | Strait of Juan de Fuca | 3 | 12.0 | 47 | 20.0 | 0.902 |

## S Table 10. Revised settlement statistics (Exp 1 exact Fisher/LRT & Exp 4 multinomial choice assay)

### S Table 10A. Experiment 1 exact pairwise tests (resolving all-zero MFSW separation)

| Outcome | Contrast | Rates | Fisher p (Holm) | Profile LRT p | Haldane OR |
| --- | --- | --- | --- | --- | --- |
| Settlement | Coralline algae vs MFSW control | 31/44 (70.5%) vs 0/45 (0.0%) | <0.001 | <0.001 | 212.33 |
| Settlement | Coralline algae vs Healthy eelgrass leaves | 31/44 (70.5%) vs 2/45 (4.4%) | <0.001 | <0.001 | 40.60 |
| Settlement | MFSW control vs Healthy eelgrass leaves | 0/45 (0.0%) vs 2/45 (4.4%) | 0.494 | 0.093 | 0.19 |
| Attachment | Coralline algae vs MFSW control | 7/44 (15.9%) vs 2/45 (4.4%) | 0.090 | 0.066 | 3.48 |
| Attachment | Coralline algae vs Healthy eelgrass leaves | 7/44 (15.9%) vs 31/45 (68.9%) | <0.001 | <0.001 | 0.09 |
| Attachment | MFSW control vs Healthy eelgrass leaves | 2/45 (4.4%) vs 31/45 (68.9%) | <0.001 | <0.001 | 0.03 |
| Attached + Settled | Coralline algae vs MFSW control | 38/44 (86.4%) vs 2/45 (4.4%) | <0.001 | <0.001 | 103.06 |
| Attached + Settled | Coralline algae vs Healthy eelgrass leaves | 38/44 (86.4%) vs 33/45 (73.3%) | 0.187 | 0.123 | 2.21 |
| Attached + Settled | MFSW control vs Healthy eelgrass leaves | 2/45 (4.4%) vs 33/45 (73.3%) | <0.001 | <0.001 | 0.02 |

### S Table 10B. Experiment 4 mutually exclusive choice assay

| Timepoint | Accounted larvae | Necrotic / Healthy / Jar / Not settled | Necrotic share of leaf settlers (95% CI) | Exact binom p | 3-substrate multinomial p |
| --- | --- | --- | --- | --- | --- |
| 24 hr | 36 | 16 (44.4%) / 7 (19.4%) / 4 (11.1%) / 9 (25.0%) | 69.6% (47.1–86.8%) | 0.093 | 0.015 |
| 72 hr | 35 | 23 (65.7%) / 6 (17.1%) / 5 (14.3%) / 1 (2.9%) | 79.3% (60.3–92.0%) | 0.002 | <0.001 |

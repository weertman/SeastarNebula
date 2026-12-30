#!/usr/bin/env python3
"""Build all supplemental statistical tables (S1–S10) from live unified GLMM, length,
ShoreZone, and revised settlement outputs."""
from pathlib import Path
import pandas as pd
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
STATS = ROOT / "outputs" / "publication_figures" / "stats"
SHORE = ROOT / "outputs" / "publication_figures" / "qc" / "shorezone_report_stats"
OUT = ROOT / "outputs" / "publication_figures" / "supplemental_tables"
OUT.mkdir(parents=True, exist_ok=True)


def fmt_num(x, digits=2):
    if pd.isna(x):
        return ""
    return f"{float(x):.{digits}f}"


def fmt_p(x):
    if pd.isna(x):
        return ""
    x = float(x)
    if x < 0.001:
        return "<0.001"
    return f"{x:.3f}"


def fmt_ci(low, high, digits=2):
    if pd.isna(low) or pd.isna(high):
        return ""
    return f"{float(low):.{digits}f}–{float(high):.{digits}f}"


def md_table(df):
    if df.empty:
        return "_No rows._\n"
    safe = df.fillna("").astype(str)
    headers = list(safe.columns)
    lines = ["| " + " | ".join(headers) + " |", "| " + " | ".join(["---"] * len(headers)) + " |"]
    for _, row in safe.iterrows():
        vals = [str(row[h]).replace("|", "\\|") for h in headers]
        lines.append("| " + " | ".join(vals) + " |")
    return "\n".join(lines)


# Table S1: survey input & dive-nesting summary
input_audit = pd.read_csv(STATS / "diver_stats_input_audit.csv")
count_row = input_audit[input_audit["table"].eq("count_rows")].iloc[0]
length_row = input_audit[input_audit["table"].eq("positive_length_rows")].iloc[0]
dur_path = STATS / "diver_survey_duration_audit.csv"
dur_rows = []
if dur_path.exists():
    d = pd.read_csv(dur_path).iloc[0]
    dur_rows = [
        ["Unique site-date dive clusters", f"{int(d['n_site_date_dives']):,} (median {fmt_num(d['median_rows_per_dive'], 0)}, max {int(d['max_rows_per_dive'])} bins/dive)"],
        ["Survey bin duration, min (median; 5th–90th pct; range)", f"{fmt_num(d['median_minutes'], 0)}; {fmt_num(d['p05_minutes'], 0)}–{fmt_num(d['p90_minutes'], 0)}; {fmt_num(d['min_minutes'], 0)}–{fmt_num(d['max_minutes'], 0)}"],
    ]
table_s1 = pd.DataFrame([
    ["Survey habitat-depth bins (rows)", f"{int(count_row['rows']):,}"],
    ["Survey sites", f"{int(count_row['sites']):,}"],
    ["Basins", f"{int(count_row['basins']):,}"],
    ["Survey-level habitat categories", f"{int(count_row['habitats']):,} (5 in count GLMM; Sponge Garden had 0 detections in 15 bins)"],
    ["Total survey effort, hours", fmt_num(count_row["total_survey_hours"], 1)],
    ["Total P. helianthoides observed", f"{int(count_row['total_pycno_count']):,}"],
    ["Bins with zero P. helianthoides", f"{100*float(count_row['zero_fraction']):.1f}%"],
    *dur_rows,
    ["Positive individual length measurements", f"{int(length_row['rows']):,} (73.7% of counted stars)"],
    ["Sites with positive length measurements", f"{int(length_row['sites']):,}"],
], columns=["Quantity", "Value"])
table_s1.to_csv(OUT / "table_s1_survey_analysis_input_summary.csv", index=False)

# Table S2: Unified GLMM sensitivity suite (replaces old fixed-alpha GLM table)
sens = pd.read_csv(STATS / "glmm_sensitivity_models.csv")
table_s2 = pd.DataFrame({
    "Model / Sensitivity Analysis": sens["model_label"],
    "Focal term": sens["term"],
    "IRR / OR": [fmt_num(v, 2) for v in sens["irr"]],
    "95% CI": [fmt_ci(l, h, 2) for l, h in zip(sens["ci_low"], sens["ci_high"])],
    "p": [fmt_p(v) for v in sens["p_value"]],
    "Bins": [f"{int(v):,}" if pd.notna(v) else "" for v in sens["n_rows"]],
    "Sites": [f"{int(v):,}" if pd.notna(v) else "" for v in sens["n_sites"]],
    "AIC": [fmt_num(v, 1) for v in sens["aic"]],
    "Note": sens["note"].fillna(""),
})
table_s2.to_csv(OUT / "table_s2_count_model_eelgrass_association.csv", index=False)

# Table S3: Primary unified NB2 GLMM terms (Site + Dive RE, estimated theta, + DepthBin, excl. Sponge Garden)
prim = pd.read_csv(STATS / "glmm_primary_terms.csv")
prim = prim[prim["term"] != "(Intercept)"].copy()


def clean_glmm_term(t: str) -> str:
    if t == "SiteHasEelgrass":
        return "Eelgrass recorded at site"
    if t.startswith("Basin"):
        return "Basin: " + t.removeprefix("Basin")
    if t.startswith("HabitatType"):
        return "Habitat: " + t.removeprefix("HabitatType")
    if t.startswith("DepthBin"):
        return "Depth bin: " + t.removeprefix("DepthBin")
    return t


prim["label"] = prim["term"].map(clean_glmm_term)
prim["term_class"] = np.select(
    [
        prim["term"].eq("SiteHasEelgrass"),
        prim["term"].str.startswith("Basin"),
        prim["term"].str.startswith("HabitatType"),
        prim["term"].str.startswith("DepthBin"),
    ],
    ["Focal eelgrass term", "Basin covariate", "Habitat covariate", "Depth covariate"],
    default="Other",
)
prim["ord"] = prim["term_class"].map({"Focal eelgrass term": 0, "Basin covariate": 1, "Habitat covariate": 2, "Depth covariate": 3}).fillna(9)
prim = prim.sort_values(["ord", "irr"], ascending=[True, False])
table_s3 = pd.DataFrame({
    "Primary NB2 GLMM term": prim["label"],
    "Term group": prim["term_class"],
    "IRR": [fmt_num(v, 2) for v in prim["irr"]],
    "95% CI": [fmt_ci(l, h, 2) for l, h in zip(prim["ci_low"], prim["ci_high"])],
    "p": [fmt_p(v) for v in prim["p_value"]],
})
table_s3.to_csv(OUT / "table_s3_primary_count_model_terms.csv", index=False)

# Table S4: Descriptive cells with total-effort rate & sparse flags
hab = pd.read_csv(STATS / "diver_fig2_habitat_eelgrass_summary.csv")
hab["Grouping"] = "Habitat × eelgrass"
hab = hab.rename(columns={"HabitatType": "Group"})
basin = pd.read_csv(STATS / "diver_fig3_basin_eelgrass_summary.csv")
basin["Grouping"] = "Basin × eelgrass"
basin = basin.rename(columns={"Basin": "Group"})
cell = pd.concat([hab, basin], ignore_index=True, sort=False)
cell["grouping_order"] = cell["Grouping"].map({"Habitat × eelgrass": 0, "Basin × eelgrass": 1})
cell = cell.sort_values(["grouping_order", "effort_standardized_rate_hr"], ascending=[True, False])
table_s4 = pd.DataFrame({
    "Grouping": cell["Grouping"],
    "Group": cell["Group"],
    "Eelgrass status": cell["EelgrassStatus"],
    "Bins": [f"{int(v):,}" for v in cell["rows"]],
    "Sites": [f"{int(v):,}" for v in cell["sites"]],
    "Survey hours": [fmt_num(v, 1) for v in cell["total_survey_hours"]],
    "P. helianthoides": [f"{int(v):,}" for v in cell["total_pycno"]],
    "Total rate hr^-1": [fmt_num(v, 2) for v in cell["effort_standardized_rate_hr"]],
    "Mean bin rate hr^-1": [fmt_num(v, 2) for v in cell["mean_encounter_rate_hr"]],
    "Sparse cell": cell["sparse_cell_flag"].map({True: "Yes", False: "No"}),
})
table_s4.to_csv(OUT / "table_s4_descriptive_cells_and_sparse_flags.csv", index=False)

# Table S5: Length distribution-shape & basin-stratified sensitivity tests
length_site = pd.read_csv(STATS / "diver_length_site_eelgrass_distribution_shape_tests.csv")
sens_len_path = STATS / "diver_length_basin_sensitivity_tests.csv"
if sens_len_path.exists():
    sens_len = pd.read_csv(sens_len_path)
    sens_len["ks_site_permutation_fdr_q"] = np.nan
    sens_len["energy_site_permutation_fdr_q"] = np.nan
    length_site = pd.concat([length_site, sens_len], ignore_index=True, sort=False)
length_site["Panel/contrast"] = length_site["comparison"]
length_site["Comparison"] = length_site["group_a"] + " vs " + length_site["group_b"]
length_site["KS 95% CI"] = [
    fmt_ci(l, h, 2) if pd.notna(l) else ""
    for l, h in zip(length_site.get("ks_cluster_bootstrap_ci_low", np.nan), length_site.get("ks_cluster_bootstrap_ci_high", np.nan))
]
length_site["KS p/q"] = [
    (f"p={fmt_p(p)}; q={fmt_p(q)}" if pd.notna(q) else f"p={fmt_p(p)}")
    for p, q in zip(length_site["ks_site_permutation_p"], length_site["ks_site_permutation_fdr_q"])
]
length_site["Energy p/q"] = [
    (f"p={fmt_p(p)}; q={fmt_p(q)}" if pd.notna(q) else f"p={fmt_p(p)}")
    for p, q in zip(length_site["energy_site_permutation_p"], length_site["energy_site_permutation_fdr_q"])
]
s2 = pd.read_csv(STATS / "diver_s2_habitat_distribution_shape_tests.csv")
s2_keep = s2[~s2["sparse_flag"]].copy().sort_values(["eelgrass_status_panel", "ks_d"], ascending=[True, False])
s2_keep["Panel/contrast"] = "S2 panel: " + s2_keep["eelgrass_status_panel"]
s2_keep["Comparison"] = s2_keep["group_a"] + " vs " + s2_keep["group_b"]
s2_keep["KS 95% CI"] = [fmt_ci(l, h, 2) for l, h in zip(s2_keep["ks_cluster_bootstrap_ci_low"], s2_keep["ks_cluster_bootstrap_ci_high"])]
s2_keep["KS p/q"] = ["sensitivity q=" + fmt_p(q) for q in s2_keep["individual_ks_sensitivity_fdr_q"]]
s2_keep["Energy p/q"] = ["bootstrap CI: " + fmt_ci(l, h, 2) for l, h in zip(s2_keep["energy_cluster_bootstrap_ci_low"], s2_keep["energy_cluster_bootstrap_ci_high"])]
length_combined = pd.concat([length_site, s2_keep], ignore_index=True, sort=False)
table_s5 = pd.DataFrame({
    "Panel/contrast": length_combined["Panel/contrast"],
    "Comparison": length_combined["Comparison"],
    "N individuals": [f"{int(a):,} vs {int(b):,}" for a, b in zip(length_combined["n_a_individuals"], length_combined["n_b_individuals"])],
    "N sites": [f"{int(a):,} vs {int(b):,}" for a, b in zip(length_combined["n_a_sites"], length_combined["n_b_sites"])],
    "KS D": [fmt_num(v, 3) for v in length_combined["ks_d"]],
    "KS 95% CI": length_combined["KS 95% CI"],
    "KS p/q": length_combined["KS p/q"],
    "Energy distance": [fmt_num(v, 3) for v in length_combined["energy_distance"]],
    "Energy p/q or CI": length_combined["Energy p/q"],
    "Sparse": length_combined["sparse_flag"].map({True: "Yes", False: "No"}),
})
table_s5.to_csv(OUT / "table_s5_length_distribution_shape_tests.csv", index=False)

# Table S6 & S7: retain tracked ShoreZone tables if untracked EXP_CLASS QC absent, but always refresh S7C with Cohen's kappa
if (SHORE / "shorezone_model_summary.csv").exists():
    ms = pd.read_csv(SHORE / "shorezone_model_summary.csv").iloc[0]
    table_s6a = pd.DataFrame([
        ["Survey sites with complete ShoreZone features", f"{int(ms['survey_sites_with_shorezone_features']):,}"],
        ["One-hot encoded ShoreZone features", f"{int(ms['model_features']):,}"],
        ["Cross-validated R^2, mean ± SD", f"{fmt_num(ms['cv_r2_mean'], 3)} ± {fmt_num(ms['cv_r2_sd'], 3)}"],
        ["Prediction vs observed Pearson r", fmt_num(ms["cv_pred_observed_pearson_r"], 3)],
        ["Prediction vs observed p", fmt_p(ms["cv_pred_observed_pearson_p"])],
        ["RMSE, individuals hr^-1", fmt_num(ms["cv_rmse"], 2)],
        ["MAE, individuals hr^-1", fmt_num(ms["cv_mae"], 2)],
    ], columns=["Metric", "Value"])
    table_s6a.to_csv(OUT / "table_s6a_shorezone_model_summary.csv", index=False)
else:
    table_s6a = pd.read_csv(OUT / "table_s6a_shorezone_model_summary.csv")

if (SHORE / "shorezone_top_prediction_loss_features.csv").exists():
    top = pd.read_csv(SHORE / "shorezone_top_prediction_loss_features.csv").head(10)
    table_s6b = pd.DataFrame({
        "Feature": top["FeatureLabel"],
        "Prediction loss": [fmt_num(v, 3) for v in top["PredictionLoss"]],
        "SE": [fmt_num(v, 3) for v in top["PredictionLossSE"]],
    })
    table_s6b.to_csv(OUT / "table_s6b_shorezone_top_prediction_loss_features.csv", index=False)
else:
    table_s6b = pd.read_csv(OUT / "table_s6b_shorezone_top_prediction_loss_features.csv")

if (SHORE / "shorezone_fig4b_group_summary.csv").exists():
    grp = pd.read_csv(SHORE / "shorezone_fig4b_group_summary.csv").sort_values("mean_encounter_rate", ascending=False)
    table_s7a = pd.DataFrame({
        "Exposure group": grp["RefugiaStatus"],
        "ShoreZone eelgrass group": grp["ContinuousEelgrassStatus"],
        "Sites": [f"{int(v):,}" for v in grp["sites"]],
        "Mean encounter rate hr^-1": [fmt_num(v, 2) for v in grp["mean_encounter_rate"]],
        "SE": [fmt_num(v, 2) for v in grp["se_encounter_rate"]],
        "Median encounter rate hr^-1": [fmt_num(v, 2) for v in grp["median_encounter_rate"]],
        "P. helianthoides": [f"{int(v):,}" for v in grp["total_pycno"]],
        "Survey hours": [fmt_num(v, 1) for v in grp["total_survey_hours"]],
    })
    table_s7a.to_csv(OUT / "table_s7a_shorezone_fig4b_group_summary.csv", index=False)
else:
    table_s7a = pd.read_csv(OUT / "table_s7a_shorezone_fig4b_group_summary.csv")

if (SHORE / "shorezone_fig4b_tests.csv").exists():
    tests = pd.read_csv(SHORE / "shorezone_fig4b_tests.csv").sort_values("p_value")
    table_s7b = pd.DataFrame({
        "Contrast": tests["contrast"],
        "Test": tests["test"],
        "Statistic": [fmt_num(v, 2) for v in tests["statistic"]],
        "p": [fmt_p(v) for v in tests["p_value"]],
    })
    table_s7b.to_csv(OUT / "table_s7b_shorezone_fig4b_tests.csv", index=False)
else:
    table_s7b = pd.read_csv(OUT / "table_s7b_shorezone_fig4b_tests.csv")

if (SHORE / "shorezone_s3_agreement_tests.csv").exists():
    agree = pd.read_csv(SHORE / "shorezone_s3_agreement_tests.csv").sort_values("p_value")
    table_s7c = pd.DataFrame({
        "Agreement contrast": agree["contrast"],
        "Test": agree["test"],
        "Statistic": [fmt_num(v, 3) for v in agree["statistic"]],
        "df": [fmt_num(v, 0) for v in agree["df"]],
        "p": [fmt_p(v) for v in agree["p_value"]],
        "Effect": agree["effect"],
        "Effect value": [fmt_num(v, 3) for v in agree["effect_value"]],
    })
    table_s7c.to_csv(OUT / "table_s7c_shorezone_eelgrass_agreement_tests.csv", index=False)
else:
    table_s7c = pd.read_csv(OUT / "table_s7c_shorezone_eelgrass_agreement_tests.csv")

# NEW Table S8: GLMM family/zero-inflation DHARMa diagnostics, Basin x Eelgrass LRTs, and site concentration
comp = pd.read_csv(STATS / "glmm_model_comparison.csv")
table_s8a = pd.DataFrame({
    "Candidate Model": comp["model_label"],
    "SiteHasEelgrass IRR": [fmt_num(v, 2) for v in comp["irr"]],
    "95% CI": [fmt_ci(l, h, 2) for l, h in zip(comp["ci_low"], comp["ci_high"])],
    "p": [fmt_p(v) for v in comp["p_value"]],
    "AIC": [fmt_num(v, 1) for v in comp["aic"]],
    "Est. θ": [fmt_num(v, 2) for v in comp["theta"]],
    "Pred zero %": [f"{100*float(v):.1f}%" if pd.notna(v) else "" for v in comp["pred_zero_fraction"]],
    "DHARMa disp p": [fmt_p(v) for v in comp["dharma_dispersion_p"]],
    "DHARMa ZI p": [fmt_p(v) for v in comp["dharma_zero_inflation_p"]],
})
table_s8a.to_csv(OUT / "table_s8a_glmm_family_dharma_diagnostics.csv", index=False)

lrt = pd.read_csv(STATS / "glmm_basin_interaction_lrt.csv")
table_s8b = pd.DataFrame({
    "Interaction LRT": lrt["test"],
    "AIC (additive)": [fmt_num(v, 1) for v in lrt["aic_additive"]],
    "AIC (interaction)": [fmt_num(v, 1) for v in lrt["aic_interaction"]],
    "Chi-sq": [fmt_num(v, 2) for v in lrt["chisq"]],
    "df": [fmt_num(v, 0) for v in lrt["df"]],
    "p": [fmt_p(v) for v in lrt["p_value"]],
})
table_s8b.to_csv(OUT / "table_s8b_basin_eelgrass_interaction_lrt.csv", index=False)

conc = pd.read_csv(STATS / "diver_site_concentration_summary.csv")
table_s8c = pd.DataFrame({
    "Site subset": conc["group"],
    "Sites": [f"{int(v)}" for v in conc["n_sites"]],
    "P. helianthoides": [f"{int(v):,}" for v in conc["total_pycno"]],
    "% of all stars": [f"{float(v):.1f}%" for v in conc["pct_of_all_pycno"]],
    "Survey hours": [fmt_num(v, 1) for v in conc["total_hours"]],
})
table_s8c.to_csv(OUT / "table_s8c_site_concentration_summary.csv", index=False)

# NEW Table S9: Mixed-effects log-length GLMM & within-site paired habitat comparisons
lmod = pd.read_csv(STATS / "glmm_length_models.csv")
lmod_show = lmod[lmod["term"].str.startswith("HabitatTypeEG") | lmod["term"].eq("SiteHasEelgrass")].copy()
table_s9a = pd.DataFrame({
    "Length GLMM": lmod_show["model_id"],
    "Term": lmod_show["term"],
    "Length ratio": [fmt_num(v, 2) for v in lmod_show["length_ratio"]],
    "95% CI": [fmt_ci(l, h, 2) for l, h in zip(lmod_show["ci_low"], lmod_show["ci_high"])],
    "p": [fmt_p(v) for v in lmod_show["p_value"]],
    "Individuals": [f"{int(v):,}" for v in lmod_show["n_individuals"]],
    "Sites": [f"{int(v)}" for v in lmod_show["n_sites"]],
})
table_s9a.to_csv(OUT / "table_s9a_length_glmm_models.csv", index=False)

paired = pd.read_csv(STATS / "diver_length_within_site_paired.csv")
table_s9b = pd.DataFrame({
    "Site": paired["SiteName"],
    "Basin": paired["Basin"],
    "Eelgrass n": [f"{int(v)}" for v in paired["eelgrass_n"]],
    "Eelgrass median (cm)": [fmt_num(v, 1) for v in paired["eelgrass_median_cm"]],
    "Adjacent habitats n": [f"{int(v)}" for v in paired["other_habitats_n"]],
    "Adjacent median (cm)": [fmt_num(v, 1) for v in paired["other_habitats_median_cm"]],
    "Mann-Whitney p": [fmt_p(v) for v in paired["mann_whitney_p"]],
})
table_s9b.to_csv(OUT / "table_s9b_within_site_paired_lengths.csv", index=False)

# NEW Table S10: Revised settlement analyses (Exp 1 exact Fisher/LRT + Exp 4 multinomial/exact)
e1_ex = pd.read_csv(STATS / "settlement_exp1_exact_tests.csv")
table_s10a = pd.DataFrame({
    "Outcome": e1_ex["outcome"],
    "Contrast": e1_ex["group_1"] + " vs " + e1_ex["group_2"],
    "Rates": e1_ex["rate_1"] + " vs " + e1_ex["rate_2"],
    "Fisher p (Holm)": [fmt_p(v) for v in e1_ex["fisher_p_holm"]],
    "Profile LRT p": [fmt_p(v) for v in e1_ex["lrt_p"]],
    "Haldane OR": [fmt_num(v, 2) for v in e1_ex["haldane_or"]],
})
table_s10a.to_csv(OUT / "table_s10a_settlement_exp1_exact_tests.csv", index=False)

e4_m = pd.read_csv(STATS / "settlement_exp4_choice_multinomial.csv")
table_s10b = pd.DataFrame({
    "Timepoint": e4_m["timepoint"],
    "Accounted larvae": [f"{int(v)}" for v in e4_m["total_larvae_accounted"]],
    "Necrotic / Healthy / Jar / Not settled": [
        f"{int(r.sett_brown)} ({r.pct_brown_of_total:.1f}%) / {int(r.sett_green)} ({r.pct_green_of_total:.1f}%) / {int(r.set_neither)} ({r.pct_neither_of_total:.1f}%) / {int(r.not_sett)} ({r.pct_not_sett_of_total:.1f}%)"
        for r in e4_m.itertuples(index=False)
    ],
    "Necrotic share of leaf settlers (95% CI)": [
        f"{100*r.leaf_settlers_prop_brown:.1f}% ({100*r.leaf_settlers_ci_low:.1f}–{100*r.leaf_settlers_ci_high:.1f}%)"
        for r in e4_m.itertuples(index=False)
    ],
    "Exact binom p": [fmt_p(v) for v in e4_m["leaf_settlers_exact_binom_p"]],
    "3-substrate multinomial p": [fmt_p(v) for v in e4_m["three_substrate_multinomial_mc_p"]],
})
table_s10b.to_csv(OUT / "table_s10b_settlement_exp4_choice_multinomial.csv", index=False)

# Markdown compilation
sections = [
    "# Supplemental statistical tables\n",
    "Unified GLMM (`glmmTMB` NB2 with Site + Dive random intercepts, MLE dispersion, `DHARMa` diagnostics), site-leverage and Whidbey-exclusion sensitivity analyses, mixed-effects and within-site body-size comparisons, ShoreZone agreement (with Cohen's κ), and revised exact/multinomial settlement statistics.\n",
    "## S Table 1. Survey analysis input and dive-nesting summary\n\n" + md_table(table_s1) + "\n",
    "## S Table 2. Unified GLMM sensitivity suite (depth, temporal, effort, site leverage, Whidbey exclusion, survey-level habitat, and ShoreZone)\n\n" + md_table(table_s2) + "\n",
    "## S Table 3. Primary NB2 GLMM terms (Site + Dive RE, + DepthBin, excluding 15 Sponge Garden zero-count bins)\n\n" + md_table(table_s3) + "\n",
    "## S Table 4. Descriptive habitat-by-eelgrass and basin-by-eelgrass cells\n\n" + md_table(table_s4) + "\n",
    "## S Table 5. Length distribution-shape analyses (with site-cluster bootstrap 95% CIs and basin-stratified sensitivity)\n\n" + md_table(table_s5) + "\n",
    "## S Table 6. Exploratory ShoreZone random-forest summary\n\n### S Table 6A. Model performance\n\n" + md_table(table_s6a) + "\n\n### S Table 6B. Top ShoreZone permuted features\n\n" + md_table(table_s6b) + "\n",
    "## S Table 7. ShoreZone group contrasts and eelgrass agreement tests (including Cohen's κ)\n\n### S Table 7A. Protected-exposure by continuous-eelgrass group summaries\n\n" + md_table(table_s7a) + "\n\n### S Table 7B. Group tests\n\n" + md_table(table_s7b) + "\n\n### S Table 7C. ShoreZone vs survey-recorded eelgrass agreement tests\n\n" + md_table(table_s7c) + "\n",
    "## S Table 8. GLMM family/zero-inflation DHARMa diagnostics, Basin × Eelgrass LRTs, and site concentration\n\n### S Table 8A. Candidate GLMM families and DHARMa residual checks\n\n" + md_table(table_s8a) + "\n\n### S Table 8B. Formal Basin × SiteHasEelgrass interaction LRTs\n\n" + md_table(table_s8b) + "\n\n### S Table 8C. Individual site concentration of observed P. helianthoides\n\n" + md_table(table_s8c) + "\n",
    "## S Table 9. Mixed-effects body-size GLMM and within-site paired habitat comparisons\n\n### S Table 9A. Log(Length) GLMM terms (Site random intercept)\n\n" + md_table(table_s9a) + "\n\n### S Table 9B. Within-site paired Eelgrass vs adjacent habitats\n\n" + md_table(table_s9b) + "\n",
    "## S Table 10. Revised settlement statistics (Exp 1 exact Fisher/LRT & Exp 4 multinomial choice assay)\n\n### S Table 10A. Experiment 1 exact pairwise tests (resolving all-zero MFSW separation)\n\n" + md_table(table_s10a) + "\n\n### S Table 10B. Experiment 4 mutually exclusive choice assay\n\n" + md_table(table_s10b) + "\n",
]
(OUT / "supplemental_statistical_tables.md").write_text("\n".join(sections), encoding="utf-8")
print("Wrote updated supplemental tables S1–S10 to", OUT)

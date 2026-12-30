#!/usr/bin/env Rscript
# Unified hierarchical GLMM analysis for SeastarNebula field survey counts and body sizes.
# Fits glmmTMB negative-binomial count models with (1 | SiteName) + (1 | DiveID) random intercepts,
# estimated dispersion, DHARMa residual/zero-inflation diagnostics, sensitivity models (site leverage,
# Whidbey exclusion, DepthBin, Year/Season, site effort, sparse categories, ShoreZone ZOS_UNIT),
# natural-scale marginal predictions, and mixed-effects log-length models.

suppressPackageStartupMessages({
  library(glmmTMB)
  library(DHARMa)
})

set.seed(42)

args <- commandArgs(trailingOnly = TRUE)
project_root <- if (length(args) >= 1) args[[1]] else "."
data_dir <- file.path(project_root, "data")
stats_dir <- file.path(project_root, "outputs", "publication_figures", "stats")
sz_dir <- file.path(project_root, "outputs", "15_shorezone_site_analysis")
dir.create(stats_dir, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------
# 1. Load & prepare count data
# ------------------------------------------------------------------
df <- read.csv(file.path(data_dir, "PycnoCountCLean_12_31_2025.csv"), stringsAsFactors = FALSE)
df <- df[df$Basin != "Queen Charlotte Strait", ]
df$SurveyTimeMinutes <- suppressWarnings(as.numeric(df$Survey.Time))
df$SurveyHours <- df$SurveyTimeMinutes / 60.0
df$Pycnopodia_count <- suppressWarnings(as.numeric(df$Pycnopodia_count))
df$Pycnopodia_count[is.na(df$Pycnopodia_count)] <- 0
df <- df[!is.na(df$SiteName) & !is.na(df$Basin) & !is.na(df$HabitatType) &
           !is.na(df$SurveyHours) & df$SurveyHours > 0, ]
df$LogSurveyHours <- log(df$SurveyHours)
df$Detected <- as.integer(df$Pycnopodia_count > 0)

site_eg <- tapply(df$HabitatType == "Eelgrass", df$SiteName, any)
df$SiteHasEelgrass <- as.integer(site_eg[df$SiteName])
site_hrs <- tapply(df$SurveyHours, df$SiteName, sum)
df$SiteTotalHours <- as.numeric(site_hrs[df$SiteName])
df$LogSiteTotalHours <- log(df$SiteTotalHours)
df$DiveID <- paste(df$SiteName, df$Date, sep = "||")

# Parse Date -> Year and meteorological Season (fixing known /0204 typo -> /2024)
raw_date <- trimws(df$Date)
raw_date_fixed <- sub("/0204$", "/2024", raw_date)
parsed_date <- suppressWarnings(as.Date(raw_date_fixed, format = "%m/%d/%Y"))
df$Year <- format(parsed_date, "%Y")
df$Month <- as.integer(format(parsed_date, "%m"))
df$Season <- ifelse(df$Month %in% c(12, 1, 2), "Winter",
             ifelse(df$Month %in% c(3, 4, 5), "Spring",
             ifelse(df$Month %in% c(6, 7, 8), "Summer",
             ifelse(df$Month %in% c(9, 10, 11), "Fall", NA))))

df$Basin <- relevel(factor(df$Basin), ref = "Central")
df$HabitatType <- relevel(factor(df$HabitatType), ref = "Natural Reef")
df$DepthBin <- relevel(factor(df$DepthBin), ref = "Shallow")
df$SiteNameF <- factor(df$SiteName)
df$DiveIDF <- factor(df$DiveID)

# Exclude Sponge Garden (15 rows, 0 stars -> numerical separation) from primary GLMMs
df_nosg <- droplevels(df[df$HabitatType != "Sponge Garden", ])
df_clean <- droplevels(df_nosg[df_nosg$Basin != "Strait of Georgia", ])
df_yr <- droplevels(df_nosg[df_nosg$Year %in% c("2022", "2023", "2024", "2025") & !is.na(df_nosg$Season), ])
df_yr$YearF <- factor(df_yr$Year)
df_yr$SeasonF <- factor(df_yr$Season, levels = c("Winter", "Spring", "Summer", "Fall"))

fit_safe <- function(expr) {
  tryCatch(expr, error = function(e) { message("Model error: ", conditionMessage(e)); NULL })
}

extract_term <- function(mod, term, model_id, model_label, note = "") {
  if (is.null(mod)) {
    return(data.frame(
      model_id = model_id, model_label = model_label, term = term,
      estimate_log = NA, se_log = NA, z_value = NA, p_value = NA,
      irr = NA, ci_low = NA, ci_high = NA,
      n_rows = NA, n_sites = NA, n_dives = NA,
      aic = NA, theta = NA, converged = FALSE, note = note,
      stringsAsFactors = FALSE
    ))
  }
  cf <- summary(mod)$coefficients$cond
  if (!(term %in% rownames(cf))) {
    return(NULL)
  }
  est <- cf[term, "Estimate"]
  se <- cf[term, "Std. Error"]
  zv <- cf[term, "z value"]
  pv <- cf[term, "Pr(>|z|)"]
  mf <- model.frame(mod)
  n_sites <- if ("SiteNameF" %in% names(mf)) length(unique(mf$SiteNameF)) else NA
  n_dives <- if ("DiveIDF" %in% names(mf)) length(unique(mf$DiveIDF)) else NA
  data.frame(
    model_id = model_id,
    model_label = model_label,
    term = term,
    estimate_log = est,
    se_log = se,
    z_value = zv,
    p_value = pv,
    irr = exp(est),
    ci_low = exp(est - 1.96 * se),
    ci_high = exp(est + 1.96 * se),
    n_rows = nrow(mf),
    n_sites = n_sites,
    n_dives = n_dives,
    aic = AIC(mod),
    theta = tryCatch(sigma(mod), error = function(e) NA),
    converged = isTRUE(mod$sdr$pdHess),
    note = note,
    stringsAsFactors = FALSE
  )
}

# ------------------------------------------------------------------
# 2. Candidate Family & Zero-Inflation Diagnostics
# ------------------------------------------------------------------
m_pois <- fit_safe(glmmTMB(Pycnopodia_count ~ SiteHasEelgrass + Basin + HabitatType + DepthBin + offset(LogSurveyHours) + (1 | SiteNameF) + (1 | DiveIDF), family = poisson, data = df_nosg))
m_nb2_site <- fit_safe(glmmTMB(Pycnopodia_count ~ SiteHasEelgrass + Basin + HabitatType + DepthBin + offset(LogSurveyHours) + (1 | SiteNameF), family = nbinom2, data = df_nosg))
m_nb2_primary <- fit_safe(glmmTMB(Pycnopodia_count ~ SiteHasEelgrass + Basin + HabitatType + DepthBin + offset(LogSurveyHours) + (1 | SiteNameF) + (1 | DiveIDF), family = nbinom2, data = df_nosg))
m_nb1 <- fit_safe(glmmTMB(Pycnopodia_count ~ SiteHasEelgrass + Basin + HabitatType + DepthBin + offset(LogSurveyHours) + (1 | SiteNameF) + (1 | DiveIDF), family = nbinom1, data = df_nosg))
m_zinb2_1 <- fit_safe(glmmTMB(Pycnopodia_count ~ SiteHasEelgrass + Basin + HabitatType + DepthBin + offset(LogSurveyHours) + (1 | SiteNameF) + (1 | DiveIDF), ziformula = ~1, family = nbinom2, data = df_nosg))
m_zinb2_hab <- fit_safe(glmmTMB(Pycnopodia_count ~ SiteHasEelgrass + Basin + HabitatType + DepthBin + offset(LogSurveyHours) + (1 | SiteNameF) + (1 | DiveIDF), ziformula = ~HabitatType, family = nbinom2, data = df_nosg))
m_hurdle <- fit_safe(glmmTMB(Pycnopodia_count ~ SiteHasEelgrass + Basin + HabitatType + DepthBin + offset(LogSurveyHours) + (1 | SiteNameF) + (1 | DiveIDF),
                             ziformula = ~SiteHasEelgrass + Basin + HabitatType + DepthBin + offset(LogSurveyHours) + (1 | SiteNameF),
                             family = truncated_nbinom2, data = df_nosg))

cands <- list(
  list(id = "Poisson_SiteDive", label = "Poisson GLMM (Site + Dive RE)", mod = m_pois),
  list(id = "NB2_Site", label = "NB2 GLMM (Site RE only)", mod = m_nb2_site),
  list(id = "NB2_SiteDive", label = "NB2 GLMM (Site + Dive RE; Primary)", mod = m_nb2_primary),
  list(id = "NB1_SiteDive", label = "NB1 GLMM (Site + Dive RE)", mod = m_nb1),
  list(id = "ZINB2_const_SiteDive", label = "Zero-inflated NB2 (constant ZI)", mod = m_zinb2_1),
  list(id = "ZINB2_hab_SiteDive", label = "Zero-inflated NB2 (habitat ZI)", mod = m_zinb2_hab),
  list(id = "HurdleNB2_SiteDive", label = "Hurdle truncated NB2", mod = m_hurdle)
)

comp_rows <- list()
for (citem in cands) {
  m <- citem$mod
  if (is.null(m)) next
  sim <- tryCatch(simulateResiduals(m, n = 250, plot = FALSE), error = function(e) NULL)
  disp_p <- if (!is.null(sim)) testDispersion(sim, plot = FALSE)$p.value else NA
  zi_p <- if (!is.null(sim)) testZeroInflation(sim, plot = FALSE)$p.value else NA
  sim_y <- tryCatch(simulate(m, nsim = 100), error = function(e) NULL)
  pred_zero <- if (!is.null(sim_y)) mean(colMeans(sim_y == 0)) else NA
  row <- extract_term(m, "SiteHasEelgrass", citem$id, citem$label, "")
  row$obs_zero_fraction <- mean(df_nosg$Pycnopodia_count == 0)
  row$pred_zero_fraction <- pred_zero
  row$dharma_dispersion_p <- disp_p
  row$dharma_zero_inflation_p <- zi_p
  comp_rows[[length(comp_rows) + 1]] <- row
}
comp_df <- do.call(rbind, comp_rows)
write.csv(comp_df, file.path(stats_dir, "glmm_model_comparison.csv"), row.names = FALSE)

# ------------------------------------------------------------------
# 3. Primary Model Full Coefficient Table
# ------------------------------------------------------------------
cf_p <- as.data.frame(summary(m_nb2_primary)$coefficients$cond)
cf_p$term <- rownames(cf_p)
rownames(cf_p) <- NULL
names(cf_p)[1:4] <- c("estimate_log", "se_log", "z_value", "p_value")
cf_p$irr <- exp(cf_p$estimate_log)
cf_p$ci_low <- exp(cf_p$estimate_log - 1.96 * cf_p$se_log)
cf_p$ci_high <- exp(cf_p$estimate_log + 1.96 * cf_p$se_log)
cf_p$model_id <- "NB2_SiteDive_Primary"
cf_p$n_rows <- nrow(df_nosg)
cf_p$n_sites <- length(unique(df_nosg$SiteNameF))
cf_p$n_dives <- length(unique(df_nosg$DiveIDF))
cf_p$theta <- sigma(m_nb2_primary)
cf_p$aic <- AIC(m_nb2_primary)
vc <- VarCorr(m_nb2_primary)$cond
cf_p$re_sd_site <- as.numeric(attr(vc$SiteNameF, "stddev"))
cf_p$re_sd_dive <- as.numeric(attr(vc$DiveIDF, "stddev"))
write.csv(cf_p[, c("model_id", "term", "estimate_log", "se_log", "z_value", "p_value",
                   "irr", "ci_low", "ci_high", "n_rows", "n_sites", "n_dives",
                   "theta", "aic", "re_sd_site", "re_sd_dive")],
          file.path(stats_dir, "glmm_primary_terms.csv"), row.names = FALSE)

# ------------------------------------------------------------------
# 4. Comprehensive Sensitivity Models
# ------------------------------------------------------------------
m_base_nodp <- fit_safe(glmmTMB(Pycnopodia_count ~ SiteHasEelgrass + Basin + HabitatType + offset(LogSurveyHours) + (1 | SiteNameF) + (1 | DiveIDF), family = nbinom2, data = df_nosg))
m_yr_seas <- fit_safe(glmmTMB(Pycnopodia_count ~ SiteHasEelgrass + Basin + HabitatType + DepthBin + YearF + SeasonF + offset(LogSurveyHours) + (1 | SiteNameF) + (1 | DiveIDF), family = nbinom2, data = df_yr))
m_effort <- fit_safe(glmmTMB(Pycnopodia_count ~ SiteHasEelgrass + LogSiteTotalHours + Basin + HabitatType + DepthBin + offset(LogSurveyHours) + (1 | SiteNameF) + (1 | DiveIDF), family = nbinom2, data = df_nosg))
m_no_sog <- fit_safe(glmmTMB(Pycnopodia_count ~ SiteHasEelgrass + Basin + HabitatType + DepthBin + offset(LogSurveyHours) + (1 | SiteNameF) + (1 | DiveIDF), family = nbinom2, data = df_clean))
m_hab_only <- fit_safe(glmmTMB(Pycnopodia_count ~ Basin + HabitatType + DepthBin + offset(LogSurveyHours) + (1 | SiteNameF) + (1 | DiveIDF), family = nbinom2, data = df_nosg))

site_totals <- sort(tapply(df_nosg$Pycnopodia_count, df_nosg$SiteName, sum), decreasing = TRUE)
top1 <- names(site_totals)[1]
top3 <- names(site_totals)[1:3]
top4 <- names(site_totals)[1:4]
top6 <- names(site_totals)[1:6]

m_no_top1 <- fit_safe(glmmTMB(Pycnopodia_count ~ SiteHasEelgrass + Basin + HabitatType + DepthBin + offset(LogSurveyHours) + (1 | SiteNameF) + (1 | DiveIDF), family = nbinom2, data = droplevels(df_nosg[!(df_nosg$SiteName %in% top1), ])))
m_no_top3 <- fit_safe(glmmTMB(Pycnopodia_count ~ SiteHasEelgrass + Basin + HabitatType + DepthBin + offset(LogSurveyHours) + (1 | SiteNameF) + (1 | DiveIDF), family = nbinom2, data = droplevels(df_nosg[!(df_nosg$SiteName %in% top3), ])))
m_no_top4 <- fit_safe(glmmTMB(Pycnopodia_count ~ SiteHasEelgrass + Basin + HabitatType + DepthBin + offset(LogSurveyHours) + (1 | SiteNameF) + (1 | DiveIDF), family = nbinom2, data = droplevels(df_nosg[!(df_nosg$SiteName %in% top4), ])))
m_no_top6 <- fit_safe(glmmTMB(Pycnopodia_count ~ SiteHasEelgrass + Basin + HabitatType + DepthBin + offset(LogSurveyHours) + (1 | SiteNameF) + (1 | DiveIDF), family = nbinom2, data = droplevels(df_nosg[!(df_nosg$SiteName %in% top6), ])))
m_no_wh <- fit_safe(glmmTMB(Pycnopodia_count ~ SiteHasEelgrass + Basin + HabitatType + DepthBin + offset(LogSurveyHours) + (1 | SiteNameF) + (1 | DiveIDF), family = nbinom2, data = droplevels(df_nosg[df_nosg$Basin != "Whidbey", ])))
m_wh_only <- fit_safe(glmmTMB(Pycnopodia_count ~ SiteHasEelgrass + HabitatType + DepthBin + offset(LogSurveyHours) + (1 | SiteNameF) + (1 | DiveIDF), family = nbinom2, data = droplevels(df_nosg[df_nosg$Basin == "Whidbey", ])))

df_sh <- droplevels(df_nosg[df_nosg$DepthBin == "Shallow", ])
sh_b <- tapply(df_sh$Pycnopodia_count, df_sh$Basin, sum)
df_sh_pos <- droplevels(df_sh[df_sh$Basin %in% names(sh_b)[sh_b > 0], ])
m_sh_all <- fit_safe(glmmTMB(Pycnopodia_count ~ SiteHasEelgrass + Basin + HabitatType + offset(LogSurveyHours) + (1 | SiteNameF) + (1 | DiveIDF), family = nbinom2, data = df_sh_pos))
m_sh_nowh <- fit_safe(glmmTMB(Pycnopodia_count ~ SiteHasEelgrass + Basin + HabitatType + offset(LogSurveyHours) + (1 | SiteNameF) + (1 | DiveIDF), family = nbinom2, data = droplevels(df_sh_pos[df_sh_pos$Basin != "Whidbey", ])))

m_bin_all <- fit_safe(glmmTMB(Detected ~ SiteHasEelgrass + Basin + HabitatType + DepthBin + LogSurveyHours + (1 | SiteNameF) + (1 | DiveIDF), family = binomial, data = df_nosg))
m_bin_nowh <- fit_safe(glmmTMB(Detected ~ SiteHasEelgrass + Basin + HabitatType + DepthBin + LogSurveyHours + (1 | SiteNameF) + (1 | DiveIDF), family = binomial, data = droplevels(df_nosg[df_nosg$Basin != "Whidbey", ])))

# ShoreZone ZOS_UNIT inside GLMM
zos_path <- file.path(sz_dir, "shorezone_ZOS_UNIT_proportions.csv")
m_sz_all <- NULL; m_sz_nowh <- NULL
if (file.exists(zos_path)) {
  zos <- read.csv(zos_path, stringsAsFactors = FALSE, check.names = FALSE)
  a_col_name <- names(zos)[trimws(names(zos)) == "ZOS_UNIT_"][1]
  zos$SZ_Eelgrass <- ifelse(tolower(as.character(zos[["ZOS_UNIT_C"]])) == "true", "Continuous",
                     ifelse(tolower(as.character(zos[["ZOS_UNIT_P"]])) == "true", "Patchy",
                     ifelse(tolower(as.character(zos[[a_col_name]])) == "true", "Absent", NA)))
  df_sz <- merge(df_nosg, zos[, c("SiteName", "SZ_Eelgrass")], by = "SiteName", all.x = FALSE)
  df_sz <- droplevels(df_sz[!is.na(df_sz$SZ_Eelgrass), ])
  df_sz$SZ_Eelgrass <- relevel(factor(df_sz$SZ_Eelgrass), ref = "Absent")
  m_sz_all <- fit_safe(glmmTMB(Pycnopodia_count ~ SZ_Eelgrass + Basin + HabitatType + DepthBin + offset(LogSurveyHours) + (1 | SiteNameF) + (1 | DiveIDF), family = nbinom2, data = df_sz))
  m_sz_nowh <- fit_safe(glmmTMB(Pycnopodia_count ~ SZ_Eelgrass + Basin + HabitatType + DepthBin + offset(LogSurveyHours) + (1 | SiteNameF) + (1 | DiveIDF), family = nbinom2, data = droplevels(df_sz[df_sz$Basin != "Whidbey", ])))
}

sens_rows <- list(
  extract_term(m_base_nodp, "SiteHasEelgrass", "S01_base_no_depth", "NB2 GLMM: Basin + Habitat (no DepthBin)", "Site+Dive RE"),
  extract_term(m_nb2_primary, "SiteHasEelgrass", "S02_primary_depth", "NB2 GLMM: Primary (+ DepthBin)", "Primary model; excl. Sponge Garden"),
  extract_term(m_yr_seas, "SiteHasEelgrass", "S03_depth_year_season", "NB2 GLMM: + DepthBin + Year + Season", "2022-2025 surveys with valid dates"),
  extract_term(m_effort, "SiteHasEelgrass", "S04_effort_controlled", "NB2 GLMM: + DepthBin + log(Site effort)", "Tests effort-dependent eelgrass recording"),
  extract_term(m_effort, "LogSiteTotalHours", "S04b_effort_term", "NB2 GLMM: log(Site total hours) covariate", "Effort covariate in S04"),
  extract_term(m_no_sog, "SiteHasEelgrass", "S05_excl_sog", "NB2 GLMM: Excl. Strait of Georgia", "Excludes 2-site / 1-hr basin"),
  extract_term(m_sh_all, "SiteHasEelgrass", "S06_shallow_only", "NB2 GLMM: Shallow transects only", "Basins with >=1 shallow detection"),
  extract_term(m_sh_nowh, "SiteHasEelgrass", "S07_shallow_excl_whidbey", "NB2 GLMM: Shallow only (excl. Whidbey)", "Shallow transects outside Whidbey"),
  extract_term(m_no_top1, "SiteHasEelgrass", "S08_excl_top1", "NB2 GLMM: Excl. Top 1 site (Langley)", "Removes 31.7% of total count"),
  extract_term(m_no_top3, "SiteHasEelgrass", "S09_excl_top3", "NB2 GLMM: Excl. Top 3 sites", "Removes 66.1% of total count"),
  extract_term(m_no_top4, "SiteHasEelgrass", "S10_excl_top4", "NB2 GLMM: Excl. Top 4 Whidbey sites", "Removes 72.8% of total count"),
  extract_term(m_no_top6, "SiteHasEelgrass", "S11_excl_top6", "NB2 GLMM: Excl. Top 6 sites", "Removes 78.6% of total count"),
  extract_term(m_no_wh, "SiteHasEelgrass", "S12_excl_whidbey", "NB2 GLMM: Excl. Whidbey Basin", "Tests general Salish Sea effect outside Whidbey"),
  extract_term(m_wh_only, "SiteHasEelgrass", "S13_whidbey_only", "NB2 GLMM: Whidbey Basin only", "Within-Whidbey eelgrass contrast"),
  extract_term(m_hab_only, "HabitatTypeEelgrass", "S14_survey_eelgrass_only", "Survey-level habitat only: Eelgrass vs Nat. Reef", "Without SiteHasEelgrass"),
  extract_term(m_hab_only, "HabitatTypeSoft Bottom", "S15_survey_softbottom_only", "Survey-level habitat only: Soft Bottom vs Nat. Reef", "Without SiteHasEelgrass"),
  extract_term(m_bin_all, "SiteHasEelgrass", "S16_binary_all", "Binomial GLMM: Survey detection OR (All sites)", "Presence/absence sensitivity"),
  extract_term(m_bin_nowh, "SiteHasEelgrass", "S17_binary_excl_whidbey", "Binomial GLMM: Survey detection OR (Excl. Whidbey)", "Presence/absence outside Whidbey"),
  extract_term(m_sz_all, "SZ_EelgrassContinuous", "S18_sz_continuous_all", "ShoreZone Continuous vs Absent (All matched sites)", "Integrated ShoreZone GLMM"),
  extract_term(m_sz_all, "SZ_EelgrassPatchy", "S19_sz_patchy_all", "ShoreZone Patchy vs Absent (All matched sites)", "Integrated ShoreZone GLMM"),
  extract_term(m_sz_nowh, "SZ_EelgrassContinuous", "S20_sz_continuous_excl_whidbey", "ShoreZone Continuous vs Absent (Excl. Whidbey)", "Integrated ShoreZone GLMM outside Whidbey")
)
sens_df <- do.call(rbind, Filter(Negate(is.null), sens_rows))
write.csv(sens_df, file.path(stats_dir, "glmm_sensitivity_models.csv"), row.names = FALSE)

# ------------------------------------------------------------------
# 5. Formal Basin x SiteHasEelgrass Interaction LRTs
# ------------------------------------------------------------------
multi_basins <- c("Admiralty Inlet", "Central", "Hood Canal", "San Juan", "South", "Strait of Juan de Fuca", "Whidbey")
df_int <- droplevels(df_nosg[df_nosg$Basin %in% multi_basins, ])
df_int$IsWhidbey <- as.integer(df_int$Basin == "Whidbey")
m_int_add <- glmmTMB(Pycnopodia_count ~ SiteHasEelgrass + Basin + HabitatType + DepthBin + offset(LogSurveyHours) + (1 | SiteNameF) + (1 | DiveIDF), family = nbinom2, data = df_int)
m_int_wh <- glmmTMB(Pycnopodia_count ~ SiteHasEelgrass + Basin + SiteHasEelgrass:IsWhidbey + HabitatType + DepthBin + offset(LogSurveyHours) + (1 | SiteNameF) + (1 | DiveIDF), family = nbinom2, data = df_int)
lrt_wh <- anova(m_int_add, m_int_wh)

det_basins <- c("Admiralty Inlet", "Central", "Hood Canal", "Strait of Juan de Fuca", "Whidbey")
df_detb <- droplevels(df_nosg[df_nosg$Basin %in% det_basins, ])
m_detb_add <- glmmTMB(Pycnopodia_count ~ SiteHasEelgrass + Basin + HabitatType + DepthBin + offset(LogSurveyHours) + (1 | SiteNameF) + (1 | DiveIDF), family = nbinom2, data = df_detb)
m_detb_int <- glmmTMB(Pycnopodia_count ~ SiteHasEelgrass * Basin + HabitatType + DepthBin + offset(LogSurveyHours) + (1 | SiteNameF) + (1 | DiveIDF), family = nbinom2, data = df_detb)
lrt_5b <- anova(m_detb_add, m_detb_int)

lrt_df <- data.frame(
  test = c("Whidbey x SiteHasEelgrass (7 multi-site basins)", "Basin x SiteHasEelgrass (5 basins w/ detections in both groups)"),
  aic_additive = c(lrt_wh$AIC[1], lrt_5b$AIC[1]),
  aic_interaction = c(lrt_wh$AIC[2], lrt_5b$AIC[2]),
  chisq = c(lrt_wh$Chisq[2], lrt_5b$Chisq[2]),
  df = c(lrt_wh$`Chi Df`[2], lrt_5b$`Chi Df`[2]),
  p_value = c(lrt_wh$`Pr(>Chisq)`[2], lrt_5b$`Pr(>Chisq)`[2]),
  stringsAsFactors = FALSE
)
write.csv(lrt_df, file.path(stats_dir, "glmm_basin_interaction_lrt.csv"), row.names = FALSE)

# ------------------------------------------------------------------
# 6. Natural-Scale Marginal Predictions for Figs 2A, 3, and S1B
#    (Evaluated at 1 hr effort, population-level fixed effects re.form = NA,
#     averaged evenly over non-focal factors on the link scale, then back-transformed)
# ------------------------------------------------------------------
predict_marginal_grid <- function(mod, grid_df) {
  grid_df$LogSurveyHours <- 0.0 # 1 survey hour
  grid_df$SiteNameF <- NA
  grid_df$DiveIDF <- NA
  pr <- predict(mod, newdata = grid_df, type = "link", se.fit = TRUE, re.form = NA)
  grid_df$fit_link <- pr$fit
  grid_df$se_link <- pr$se.fit
  grid_df
}

# 6A. Basin marginal predictions (overall per basin from primary model -> S1 Fig B)
basins_all <- levels(df_nosg$Basin)
habs_all <- levels(df_nosg$HabitatType)
depths_all <- levels(df_nosg$DepthBin)

# Exact delta-method marginal mean on link scale for each Basin (averaged over Habitat, Depth, and observed EG share or equal EG=0/1)
vc_p <- vcov(m_nb2_primary)$cond
beta_p <- fixef(m_nb2_primary)$cond
terms_p <- delete.response(terms(Pycnopodia_count ~ SiteHasEelgrass + Basin + HabitatType + DepthBin))

calc_emm <- function(mod, beta, V, terms_obj, sub_grid) {
  X <- model.matrix(terms_obj, data = sub_grid)
  xbar <- colMeans(X)
  est <- sum(xbar * beta)
  se <- sqrt(as.numeric(t(xbar) %*% V %*% xbar))
  c(rate = exp(est), ci_low = exp(est - 1.96 * se), ci_high = exp(est + 1.96 * se), est_link = est, se_link = se)
}

# Basin-level marginal rates (for S1 Fig Panel B)
basin_pred_rows <- list()
for (b in basins_all) {
  g <- expand.grid(
    SiteHasEelgrass = c(0, 1),
    Basin = factor(b, levels = basins_all),
    HabitatType = factor(habs_all, levels = habs_all),
    DepthBin = factor(depths_all, levels = depths_all)
  )
  # Exclude impossible (SiteHasEelgrass == 0 & HabitatType == "Eelgrass")
  g <- g[!(g$SiteHasEelgrass == 0 & g$HabitatType == "Eelgrass"), ]
  res <- calc_emm(m_nb2_primary, beta_p, vc_p, terms_p, g)
  sub_raw <- df_nosg[df_nosg$Basin == b, ]
  basin_pred_rows[[b]] <- data.frame(
    Basin = b,
    predicted_rate_hr = res["rate"],
    ci_low = res["ci_low"],
    ci_high = res["ci_high"],
    n_sites = length(unique(sub_raw$SiteName)),
    n_surveys = nrow(sub_raw),
    total_hours = sum(sub_raw$SurveyHours),
    total_pycno = sum(sub_raw$Pycnopodia_count),
    observed_total_rate_hr = sum(sub_raw$Pycnopodia_count) / sum(sub_raw$SurveyHours),
    low_effort_flag = sum(sub_raw$SurveyHours) < 5.0,
    stringsAsFactors = FALSE
  )
}
write.csv(do.call(rbind, basin_pred_rows), file.path(stats_dir, "glmm_marginal_predictions_basin.csv"), row.names = FALSE)

# 6B. Basin x SiteHasEelgrass marginal rates (using full-rank Whidbey-interaction model so Fig 3 reflects actual Whidbey vs non-Whidbey rates!)
df_nosg$IsWhidbey <- as.integer(df_nosg$Basin == "Whidbey")
m_fig3 <- glmmTMB(Pycnopodia_count ~ SiteHasEelgrass + Basin + SiteHasEelgrass:IsWhidbey + HabitatType + DepthBin + offset(LogSurveyHours) + (1 | SiteNameF) + (1 | DiveIDF),
                  family = nbinom2, data = df_nosg)
vc_3 <- vcov(m_fig3)$cond
beta_3 <- fixef(m_fig3)$cond
terms_3 <- delete.response(terms(Pycnopodia_count ~ SiteHasEelgrass + Basin + SiteHasEelgrass:IsWhidbey + HabitatType + DepthBin))

bxeg_rows <- list()
for (b in basins_all) {
  for (eg in c(1, 0)) {
    g <- expand.grid(
      SiteHasEelgrass = eg,
      IsWhidbey = as.integer(b == "Whidbey"),
      Basin = factor(b, levels = basins_all),
      HabitatType = factor(habs_all, levels = habs_all),
      DepthBin = factor(depths_all, levels = depths_all)
    )
    if (eg == 0) g <- g[g$HabitatType != "Eelgrass", ]
    X <- model.matrix(terms_3, data = g)
    X <- X[, names(beta_3), drop = FALSE]
    xbar <- colMeans(X)
    est <- sum(xbar * beta_3)
    se <- sqrt(as.numeric(t(xbar) %*% vc_3 %*% xbar))
    sub_raw <- df_nosg[df_nosg$Basin == b & df_nosg$SiteHasEelgrass == eg, ]
    bxeg_rows[[length(bxeg_rows) + 1]] <- data.frame(
      Basin = b,
      SiteHasEelgrass = eg,
      EelgrassStatus = ifelse(eg == 1, "Eelgrass at site", "No eelgrass at site"),
      predicted_rate_hr = exp(est),
      ci_low = exp(est - 1.96 * se),
      ci_high = exp(est + 1.96 * se),
      n_sites = length(unique(sub_raw$SiteName)),
      n_surveys = nrow(sub_raw),
      total_hours = sum(sub_raw$SurveyHours),
      total_pycno = sum(sub_raw$Pycnopodia_count),
      observed_total_rate_hr = if (sum(sub_raw$SurveyHours) > 0) sum(sub_raw$Pycnopodia_count) / sum(sub_raw$SurveyHours) else NA,
      stringsAsFactors = FALSE
    )
  }
}
write.csv(do.call(rbind, bxeg_rows), file.path(stats_dir, "glmm_marginal_predictions_basin_eelgrass.csv"), row.names = FALSE)

# 6C. Habitat x SiteHasEelgrass marginal rates (for Fig 2A)
hxeg_rows <- list()
for (h in habs_all) {
  for (eg in c(1, 0)) {
    if (eg == 0 && h == "Eelgrass") next
    g <- expand.grid(
      SiteHasEelgrass = eg,
      Basin = factor(basins_all, levels = basins_all),
      HabitatType = factor(h, levels = habs_all),
      DepthBin = factor(depths_all, levels = depths_all)
    )
    res <- calc_emm(m_nb2_primary, beta_p, vc_p, terms_p, g)
    sub_raw <- df_nosg[df_nosg$HabitatType == h & df_nosg$SiteHasEelgrass == eg, ]
    hxeg_rows[[length(hxeg_rows) + 1]] <- data.frame(
      HabitatType = h,
      SiteHasEelgrass = eg,
      EelgrassStatus = ifelse(eg == 1, "Eelgrass at site", "No eelgrass at site"),
      predicted_rate_hr = res["rate"],
      ci_low = res["ci_low"],
      ci_high = res["ci_high"],
      n_sites = length(unique(sub_raw$SiteName)),
      n_surveys = nrow(sub_raw),
      total_hours = sum(sub_raw$SurveyHours),
      total_pycno = sum(sub_raw$Pycnopodia_count),
      observed_total_rate_hr = if (sum(sub_raw$SurveyHours) > 0) sum(sub_raw$Pycnopodia_count) / sum(sub_raw$SurveyHours) else NA,
      stringsAsFactors = FALSE
    )
  }
}
write.csv(do.call(rbind, hxeg_rows), file.path(stats_dir, "glmm_marginal_predictions_habitat_eelgrass.csv"), row.names = FALSE)

# ------------------------------------------------------------------
# 7. Mixed-Effects Body-Size GLMMs
# ------------------------------------------------------------------
ldf <- read.csv(file.path(data_dir, "PycnoLengthCLean_12_31_2025.csv"), stringsAsFactors = FALSE)
ldf <- ldf[ldf$Basin != "Queen Charlotte Strait", ]
ldf$Length_cm <- suppressWarnings(as.numeric(trimws(ldf$Length.cm.)))
ldf <- ldf[!is.na(ldf$Length_cm) & ldf$Length_cm > 0, ]
ldf$SiteHasEelgrass <- as.integer(site_eg[ldf$SiteName])
ldf$LogLength <- log(ldf$Length_cm)
ldf$HabitatTypeEG <- relevel(factor(ldf$HabitatType), ref = "Eelgrass")
ldf$Basin <- relevel(factor(ldf$Basin), ref = "Central")
ldf$SiteNameF <- factor(ldf$SiteName)

m_len_eg <- glmmTMB(LogLength ~ HabitatTypeEG + Basin + (1 | SiteNameF), data = ldf)
cf_le <- as.data.frame(summary(m_len_eg)$coefficients$cond)
cf_le$term <- rownames(cf_le); rownames(cf_le) <- NULL
names(cf_le)[1:4] <- c("estimate_log", "se_log", "z_value", "p_value")
cf_le$length_ratio <- exp(cf_le$estimate_log)
cf_le$ci_low <- exp(cf_le$estimate_log - 1.96 * cf_le$se_log)
cf_le$ci_high <- exp(cf_le$estimate_log + 1.96 * cf_le$se_log)
cf_le$model_id <- "Length_Habitat_refEelgrass_Basin_SiteRE"
cf_le$n_individuals <- nrow(ldf)
cf_le$n_sites <- length(unique(ldf$SiteNameF))

ldf_sb <- droplevels(ldf[ldf$HabitatType == "Soft Bottom", ])
m_len_sb <- glmmTMB(LogLength ~ SiteHasEelgrass + Basin + (1 | SiteNameF), data = ldf_sb)
m_len_sb_nowh <- glmmTMB(LogLength ~ SiteHasEelgrass + Basin + (1 | SiteNameF), data = droplevels(ldf_sb[ldf_sb$Basin != "Whidbey", ]))

extract_len_row <- function(mod, term, model_id, sub_df) {
  cf <- summary(mod)$coefficients$cond
  est <- cf[term, "Estimate"]; se <- cf[term, "Std. Error"]
  data.frame(
    estimate_log = est, se_log = se, z_value = cf[term, "z value"], p_value = cf[term, "Pr(>|z|)"],
    term = term, length_ratio = exp(est), ci_low = exp(est - 1.96*se), ci_high = exp(est + 1.96*se),
    model_id = model_id, n_individuals = nrow(sub_df), n_sites = length(unique(sub_df$SiteNameF)),
    stringsAsFactors = FALSE
  )
}

len_out <- rbind(
  cf_le[, c("model_id", "term", "estimate_log", "se_log", "z_value", "p_value", "length_ratio", "ci_low", "ci_high", "n_individuals", "n_sites")],
  extract_len_row(m_len_sb, "SiteHasEelgrass", "Length_SoftBottom_SiteEG_Basin_SiteRE", ldf_sb)[, c("model_id", "term", "estimate_log", "se_log", "z_value", "p_value", "length_ratio", "ci_low", "ci_high", "n_individuals", "n_sites")],
  extract_len_row(m_len_sb_nowh, "SiteHasEelgrass", "Length_SoftBottom_ExclWhidbey_SiteRE", droplevels(ldf_sb[ldf_sb$Basin != "Whidbey", ]))[, c("model_id", "term", "estimate_log", "se_log", "z_value", "p_value", "length_ratio", "ci_low", "ci_high", "n_individuals", "n_sites")]
)
write.csv(len_out, file.path(stats_dir, "glmm_length_models.csv"), row.names = FALSE)

# ------------------------------------------------------------------
# 8. Extended Sensitivity, Variance-Structure, Relabeling, Year,
#    Duplicate, Length-Depth, and Settlement Jar-RE Audit Suite
# ------------------------------------------------------------------
# 8A. NB1 / Heterogeneous Variance / Langley Relabeling / Duplicates / Short-Survey / Year
df_nb1 <- df
df_nb1$HabitatPooled <- as.character(df_nb1$HabitatType)
df_nb1$HabitatPooled[df_nb1$HabitatPooled == "Sponge Garden"] <- "Natural Reef"
df_nb1 <- droplevels(df_nb1[df_nb1$Basin != "Strait of Georgia", ])
df_nb1$HabitatPooled <- relevel(factor(df_nb1$HabitatPooled), ref = "Natural Reef")
df_nb1$Basin <- relevel(factor(df_nb1$Basin), ref = "Central")
df_nb1$SiteNameF <- factor(df_nb1$SiteName)
df_nb1$DiveIDF <- factor(df_nb1$DiveID)
df_nb1$IsWhidbey <- as.integer(df_nb1$Basin == "Whidbey")
df_nb1$WhGroup <- factor(ifelse(df_nb1$Basin == "Whidbey", "Whidbey", "Other"))

# Primary NB1 (without and with DepthBin)
m_nb1_nodp <- fit_safe(glmmTMB(
  Pycnopodia_count ~ SiteHasEelgrass + Basin + HabitatPooled + offset(LogSurveyHours) + (1 | SiteNameF) + (1 | DiveIDF),
  family = nbinom1, data = df_nb1
))
m_nb1_dp <- fit_safe(glmmTMB(
  Pycnopodia_count ~ SiteHasEelgrass + Basin + HabitatPooled + DepthBin + offset(LogSurveyHours) + (1 | SiteNameF) + (1 | DiveIDF),
  family = nbinom1, data = df_nb1
))

# Heterogeneous variance structure (Whidbey-specific site SD, dive SD, and dispersion)
m_nb1_het <- fit_safe(glmmTMB(
  Pycnopodia_count ~ SiteHasEelgrass + Basin + HabitatPooled + offset(LogSurveyHours) +
    (0 + WhGroup | SiteNameF) + (0 + WhGroup | DiveIDF),
  dispformula = ~ WhGroup,
  family = nbinom1, data = df_nb1
))
het_lrt_chisq <- NA; het_lrt_df <- NA; het_lrt_p <- NA; het_daic <- NA
if (!is.null(m_nb1_nodp) && !is.null(m_nb1_het)) {
  het_an <- tryCatch(anova(m_nb1_nodp, m_nb1_het), error = function(e) NULL)
  if (!is.null(het_an)) {
    het_lrt_chisq <- het_an$Chisq[2]
    het_lrt_df <- het_an$`Chi Df`[2]
    het_lrt_p <- het_an$`Pr(>Chisq)`[2]
    het_daic <- AIC(m_nb1_het) - AIC(m_nb1_nodp)
  }
}

# Non-Whidbey NB1 & Whidbey-only NB1
m_nb1_nowh <- fit_safe(glmmTMB(
  Pycnopodia_count ~ SiteHasEelgrass + Basin + HabitatPooled + offset(LogSurveyHours) + (1 | SiteNameF) + (1 | DiveIDF),
  family = nbinom1, data = droplevels(df_nb1[df_nb1$Basin != "Whidbey", ])
))
m_nb1_wh_only <- fit_safe(glmmTMB(
  Pycnopodia_count ~ SiteHasEelgrass + HabitatPooled + offset(LogSurveyHours) + (1 | SiteNameF) + (1 | DiveIDF),
  family = nbinom1, data = droplevels(df_nb1[df_nb1$Basin == "Whidbey", ])
))

# Top-site (Langley Tire Reef) relabeled as No Eelgrass
top1_name <- names(sort(tapply(df_nb1$Pycnopodia_count, df_nb1$SiteName, sum), decreasing = TRUE))[1]
df_relabel <- df_nb1
df_relabel$SiteHasEelgrassRelab <- ifelse(df_relabel$SiteName == top1_name, 0L, df_relabel$SiteHasEelgrass)
m_nb1_relab_all <- fit_safe(glmmTMB(
  Pycnopodia_count ~ SiteHasEelgrassRelab + Basin + HabitatPooled + offset(LogSurveyHours) + (1 | SiteNameF) + (1 | DiveIDF),
  family = nbinom1, data = df_relabel
))
m_nb1_relab_wh <- fit_safe(glmmTMB(
  Pycnopodia_count ~ SiteHasEelgrassRelab + HabitatPooled + offset(LogSurveyHours) + (1 | SiteNameF) + (1 | DiveIDF),
  family = nbinom1, data = droplevels(df_relabel[df_relabel$Basin == "Whidbey", ])
))

# Exact duplicate-row exclusion & short-survey (<5 min) exclusion
raw_full <- read.csv(file.path(data_dir, "PycnoCountCLean_12_31_2025.csv"), stringsAsFactors = FALSE)
raw_full <- raw_full[raw_full$Basin != "Queen Charlotte Strait", ]
raw_full$SurveyTimeMinutes <- suppressWarnings(as.numeric(raw_full$Survey.Time))
raw_full$SurveyHours <- raw_full$SurveyTimeMinutes / 60.0
raw_full <- raw_full[!is.na(raw_full$SiteName) & !is.na(raw_full$Basin) & !is.na(raw_full$HabitatType) &
                     !is.na(raw_full$SurveyHours) & raw_full$SurveyHours > 0, ]
dup_cols <- setdiff(names(raw_full), c("X", "SurveyTimeMinutes", "SurveyHours"))
dup_mask_all <- duplicated(raw_full[, dup_cols])
n_exact_dups <- sum(dup_mask_all)
dup_mask_nb1 <- dup_mask_all[df$Basin != "Strait of Georgia"]
df_nodup <- droplevels(df_nb1[!dup_mask_nb1, ])
m_nb1_nodup <- fit_safe(glmmTMB(
  Pycnopodia_count ~ SiteHasEelgrass + Basin + HabitatPooled + offset(LogSurveyHours) + (1 | SiteNameF) + (1 | DiveIDF),
  family = nbinom1, data = df_nodup
))
m_nb1_ge5m <- fit_safe(glmmTMB(
  Pycnopodia_count ~ SiteHasEelgrass + Basin + HabitatPooled + offset(LogSurveyHours) + (1 | SiteNameF) + (1 | DiveIDF),
  family = nbinom1, data = droplevels(df_nb1[df_nb1$SurveyTimeMinutes >= 5, ])
))

# Site-adjusted year effects (2023-2025 vs 2022)
df_nb1_yr <- droplevels(df_nb1[df_nb1$Year %in% c("2022", "2023", "2024", "2025"), ])
df_nb1_yr$YearF <- relevel(factor(df_nb1_yr$Year), ref = "2022")
m_nb1_yr <- fit_safe(glmmTMB(
  Pycnopodia_count ~ SiteHasEelgrass + Basin + HabitatPooled + YearF + offset(LogSurveyHours) + (1 | SiteNameF) + (1 | DiveIDF),
  family = nbinom1, data = df_nb1_yr
))

ext_rows <- list(
  extract_term(m_nb1_nodp, "SiteHasEelgrass", "E01_nb1_primary", "NB1 GLMM: Site+Dive RE (excl. SoG, SG pooled)", "Matches compact primary NB1"),
  extract_term(m_nb1_dp, "SiteHasEelgrass", "E02_nb1_plus_depth", "NB1 GLMM: + DepthBin", "Depth sensitivity"),
  extract_term(m_nb1_het, "SiteHasEelgrass", "E03_nb1_het_whidbey_var", "NB1 GLMM: Whidbey-specific site/dive SD + disp",
               sprintf("vs common LRT chi2=%.2f df=%s p=%.2e dAIC=%.1f", het_lrt_chisq, het_lrt_df, het_lrt_p, het_daic)),
  extract_term(m_nb1_nowh, "SiteHasEelgrass", "E04_nb1_excl_whidbey", "NB1 GLMM: Outside Whidbey (7 basins)", "Non-Whidbey association"),
  extract_term(m_nb1_wh_only, "SiteHasEelgrass", "E05_nb1_whidbey_only", "NB1 GLMM: Whidbey Basin only", "Site-replicated within Whidbey"),
  extract_term(m_nb1_relab_all, "SiteHasEelgrassRelab", "E06_nb1_top_relabeled_all", paste0("NB1 GLMM: ", top1_name, " relabeled no-eelgrass (All)"), "Top-site label sensitivity"),
  extract_term(m_nb1_relab_wh, "SiteHasEelgrassRelab", "E07_nb1_top_relabeled_whidbey", paste0("NB1 GLMM: ", top1_name, " relabeled no-eelgrass (Whidbey)"), "Within-Whidbey label sensitivity"),
  extract_term(m_nb1_nodup, "SiteHasEelgrass", "E08_nb1_excl_exact_dups", "NB1 GLMM: Excl. exact duplicate raw rows", sprintf("Removed %d exact duplicate rows across full scope", n_exact_dups)),
  extract_term(m_nb1_ge5m, "SiteHasEelgrass", "E09_nb1_surveys_ge_5min", "NB1 GLMM: Surveys >= 5 min only", "Short-survey sensitivity"),
  extract_term(m_nb1_yr, "YearF2023", "E10a_year_2023_vs_2022", "Site-adjusted year effect: 2023 vs 2022", "NB1 GLMM temporal trend"),
  extract_term(m_nb1_yr, "YearF2024", "E10b_year_2024_vs_2022", "Site-adjusted year effect: 2024 vs 2022", "NB1 GLMM temporal trend"),
  extract_term(m_nb1_yr, "YearF2025", "E10c_year_2025_vs_2022", "Site-adjusted year effect: 2025 vs 2022", "NB1 GLMM temporal trend")
)
ext_df <- do.call(rbind, Filter(Negate(is.null), ext_rows))
write.csv(ext_df, file.path(stats_dir, "glmm_extended_sensitivity_suite.csv"), row.names = FALSE)

# 8B. Length depth-confounding, natural-history summary, and 2024-2025 Whidbey stationarity
ldf$DateClean <- sub("/0204$", "/2024", trimws(ldf$Date))
ldf$Year <- format(suppressWarnings(as.Date(ldf$DateClean, format = "%m/%d/%Y")), "%Y")
eg_meas <- ldf[ldf$HabitatType == "Eelgrass", ]
eg_shallow_n <- sum(eg_meas$DepthBin == "Shallow", na.rm = TRUE)
eg_total_n <- nrow(eg_meas)

# Top 4 Whidbey sites 2024 vs 2025 length stationarity
ldf_top4_2425 <- droplevels(ldf[ldf$SiteName %in% top4 & ldf$Year %in% c("2024", "2025"), ])
ldf_top4_2425$YearF <- relevel(factor(ldf_top4_2425$Year), ref = "2024")
m_len_2425 <- fit_safe(glmmTMB(LogLength ~ YearF + (1 | SiteNameF), data = ldf_top4_2425))
r2425 <- NA; r2425_lo <- NA; r2425_hi <- NA; r2425_p <- NA
if (!is.null(m_len_2425)) {
  cf2425 <- summary(m_len_2425)$coefficients$cond["YearF2025", ]
  r2425 <- exp(cf2425["Estimate"])
  r2425_lo <- exp(cf2425["Estimate"] - 1.96 * cf2425["Std. Error"])
  r2425_hi <- exp(cf2425["Estimate"] + 1.96 * cf2425["Std. Error"])
  r2425_p <- cf2425["Pr(>|z|)"]
}

len_audit_df <- data.frame(
  metric = c(
    "all_measured_share_le_25cm",
    "eelgrass_survey_median_cm",
    "eelgrass_survey_share_le_10cm",
    "eelgrass_survey_share_le_15cm",
    "eelgrass_survey_shallow_count_and_share",
    "beverly_beach_eelgrass_vs_softbottom_median_cm",
    "top4_whidbey_length_ratio_2025_vs_2024"
  ),
  value = c(
    mean(ldf$Length_cm <= 25),
    median(eg_meas$Length_cm),
    mean(eg_meas$Length_cm <= 10),
    mean(eg_meas$Length_cm <= 15),
    eg_shallow_n / eg_total_n,
    median(ldf$Length_cm[ldf$SiteName == "Beverly Beach" & ldf$HabitatType == "Eelgrass"]),
    r2425
  ),
  detail = c(
    sprintf("%d/%d (%.1f%%)", sum(ldf$Length_cm <= 25), nrow(ldf), 100 * mean(ldf$Length_cm <= 25)),
    sprintf("median=%.1f cm (IQR %.1f-%.1f, n=%d)", median(eg_meas$Length_cm), quantile(eg_meas$Length_cm, 0.25), quantile(eg_meas$Length_cm, 0.75), eg_total_n),
    sprintf("%d/%d (%.1f%%)", sum(eg_meas$Length_cm <= 10), eg_total_n, 100 * mean(eg_meas$Length_cm <= 10)),
    sprintf("%d/%d (%.1f%%)", sum(eg_meas$Length_cm <= 15), eg_total_n, 100 * mean(eg_meas$Length_cm <= 15)),
    sprintf("%d/%d (%.1f%%) in Shallow bin", eg_shallow_n, eg_total_n, 100 * eg_shallow_n / eg_total_n),
    sprintf("Eelgrass=%.1f cm (n=%d) vs Soft Bottom=%.1f cm (n=%d)",
            median(ldf$Length_cm[ldf$SiteName == "Beverly Beach" & ldf$HabitatType == "Eelgrass"]),
            sum(ldf$SiteName == "Beverly Beach" & ldf$HabitatType == "Eelgrass"),
            median(ldf$Length_cm[ldf$SiteName == "Beverly Beach" & ldf$HabitatType == "Soft Bottom"]),
            sum(ldf$SiteName == "Beverly Beach" & ldf$HabitatType == "Soft Bottom")),
    sprintf("ratio=%.3f (95%% CI %.3f-%.3f, p=%.3f, n=%d)", r2425, r2425_lo, r2425_hi, r2425_p, nrow(ldf_top4_2425))
  ),
  stringsAsFactors = FALSE
)
write.csv(len_audit_df, file.path(stats_dir, "glmm_length_depth_and_year_audit.csv"), row.names = FALSE)

# 8C. Settlement Jar-Random-Effect Audit & Unreported exp3_sett.csv Check
sett_dir <- file.path(data_dir, "settlement_experiments", "rdata_exports")
sett_rows <- list()

# Exp 3 (exp5_sett_nokgb.csv): jar-RE binomial GLMM with trimmed team codes + Tukey pairwise contrasts
e5_path <- file.path(sett_dir, "exp5_sett_nokgb.csv")
if (file.exists(e5_path)) {
  e5 <- read.csv(e5_path, stringsAsFactors = FALSE)
  e5$team_clean <- trimws(e5$team)
  e5$treat_f <- factor(trimws(e5$treat), levels = c("agreen", "brown", "wrack", "seedling", "calli"))
  e5$jar_id <- factor(seq_len(nrow(e5)))
  m_e5_jar <- fit_safe(glmmTMB(cbind(success, fail) ~ treat_f + team_clean + (1 | jar_id), family = binomial, data = e5))
  if (!is.null(m_e5_jar)) {
    b <- fixef(m_e5_jar)$cond
    V <- vcov(m_e5_jar)$cond
    lvls <- levels(e5$treat_f)
    k_grp <- length(lvls)
    pairs <- list(
      c("brown", "agreen"), c("seedling", "agreen"), c("wrack", "agreen"),
      c("calli", "agreen"), c("seedling", "brown"), c("wrack", "brown"), c("calli", "brown")
    )
    for (pr in pairs) {
      g1 <- pr[1]; g2 <- pr[2]
      cvec <- rep(0, length(b)); names(cvec) <- names(b)
      if (g1 != "agreen") cvec[paste0("treat_f", g1)] <- 1
      if (g2 != "agreen") cvec[paste0("treat_f", g2)] <- -1
      est <- sum(cvec * b)
      se <- sqrt(as.numeric(t(cvec) %*% V %*% cvec))
      z <- est / se
      p_raw <- 2 * pnorm(-abs(z))
      p_tukey <- ptukey(abs(z) * sqrt(2), nmeans = k_grp, df = Inf, lower.tail = FALSE)
      sett_rows[[length(sett_rows) + 1]] <- data.frame(
        experiment = "Exp3_five_treatment_jar_GLMM",
        contrast = paste0(g1, "_vs_", g2),
        or_or_prop = exp(est),
        ci_low = exp(est - 1.96 * se),
        ci_high = exp(est + 1.96 * se),
        p_unadjusted = p_raw,
        p_tukey = p_tukey,
        note = sprintf("Jar RE SD=%.3f; trimmed team codes", as.numeric(attr(VarCorr(m_e5_jar)$cond$jar_id, "stddev"))),
        stringsAsFactors = FALSE
      )
    }
  }
}

# Exp 4 (exp4_sett_72hr.csv): jar-RE binomial GLMM on leaf settlers (necrotic/brown vs healthy/green)
e4_path <- file.path(sett_dir, "exp4_sett_72hr.csv")
if (file.exists(e4_path)) {
  e4 <- read.csv(e4_path, stringsAsFactors = FALSE)
  e4$jar_id <- factor(e4$rep)
  m_e4_jar <- fit_safe(glmmTMB(cbind(sett_brown, sett_green) ~ 1 + (1 | jar_id), family = binomial, data = e4))
  if (!is.null(m_e4_jar)) {
    cf4 <- summary(m_e4_jar)$coefficients$cond["(Intercept)", ]
    sett_rows[[length(sett_rows) + 1]] <- data.frame(
      experiment = "Exp4_72hr_choice_jar_GLMM",
      contrast = "necrotic_share_vs_0.5",
      or_or_prop = plogis(cf4["Estimate"]),
      ci_low = plogis(cf4["Estimate"] - 1.96 * cf4["Std. Error"]),
      ci_high = plogis(cf4["Estimate"] + 1.96 * cf4["Std. Error"]),
      p_unadjusted = cf4["Pr(>|z|)"],
      p_tukey = NA,
      note = sprintf("Raw %d/%d (%.1f%%) across %d jars; jar RE SD=%.3f",
                     sum(e4$sett_brown), sum(e4$sett_brown + e4$sett_green),
                     100 * sum(e4$sett_brown) / sum(e4$sett_brown + e4$sett_green),
                     nrow(e4), as.numeric(attr(VarCorr(m_e4_jar)$cond$jar_id, "stddev"))),
      stringsAsFactors = FALSE
    )
  }
}

# Unreported exp3_sett.csv audit
e3u_path <- file.path(sett_dir, "exp3_sett.csv")
if (file.exists(e3u_path)) {
  e3u <- read.csv(e3u_path, stringsAsFactors = FALSE)
  for (cu in unique(e3u$cue)) {
    sub <- e3u[e3u$cue == cu, ]
    s <- sum(sub$success); tot <- sum(sub$success + sub$fail)
    bt <- binom.test(s, tot)
    sett_rows[[length(sett_rows) + 1]] <- data.frame(
      experiment = "Unreported_exp3_sett_csv",
      contrast = paste0("settlement_prop_", gsub(" ", "_", cu)),
      or_or_prop = s / tot,
      ci_low = bt$conf.int[1],
      ci_high = bt$conf.int[2],
      p_unadjusted = NA,
      p_tukey = NA,
      note = sprintf("Unreported repo file: %d/%d (%.1f%%) across %d jars", s, tot, 100 * s / tot, nrow(sub)),
      stringsAsFactors = FALSE
    )
  }
}

if (length(sett_rows) > 0) {
  write.csv(do.call(rbind, sett_rows), file.path(stats_dir, "glmm_settlement_jar_re_audit.csv"), row.names = FALSE)
}

cat("Wrote unified + extended GLMM outputs to", stats_dir, "\n")

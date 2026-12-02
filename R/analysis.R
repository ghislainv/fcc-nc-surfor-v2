# Table Of Content
# 1. Disagreement (disag)
# 2. Best percentage for gfc (gfc_perc)
# 3. Validation forest cover 2004, 2008, 2021 and 2021 (F/NF) with photointerpretation (val_for)
# 4. Validation forest cover 2015 with AMAP map (val_for2015)
# 5. (merged into section 3)
# 6. Validation forest cover change 2004--2008--2021 (see alt_reference.R)
# 7. Deriving 2005--2015--2025 fcc maps for NC (fcc_map)
# 8. Forest fragmentation in 2025 (forest_frag_2025)

# Libraries
library(readr)
library(glue)
library(dplyr)
library(here)
library(ggplot2)
library(sf)
library(tidyr)
library(tibble)

# Output directories
out_dir <- "outputs"
dir.create(here(out_dir), showWarnings=FALSE)

# Consensus reference dataset (formatting-data.R)
df <- read_csv(here("data", "df_surfor_consensus.csv"), show_col_types=FALSE)

#' @brief Accuracy indices of a forest / non-forest map.
#'
#' @param obs  character vector of reference classes ("Forest", "NonForest").
#' @param pred character vector of predicted classes ("Forest", "NonForest").
#'   Pixels with NA in `obs` or `pred` are discarded.
#'
#' @return one-row tibble with the confusion matrix counts (`n_ff`: pred F /
#'   ref F, `n_fnf`: pred F / ref NF, `n_nff`: pred NF / ref F, `n_nfnf`:
#'   pred NF / ref NF), the number of pixels (`n`), the overall accuracy
#'   (`oa`), and the user's (`ua_*`) and producer's (`pa_*`) accuracies of
#'   the forest (`f`) and non-forest (`nf`) classes.
acc_fnf <- function(obs, pred) {
  ok <- !is.na(obs) & !is.na(pred)
  obs <- factor(obs[ok], levels=c("Forest", "NonForest"))
  pred <- factor(pred[ok], levels=c("Forest", "NonForest"))
  stopifnot(!anyNA(obs), !anyNA(pred))
  cm <- table(pred, obs)  # rows: map, columns: reference
  tibble(
    n_ff=cm["Forest", "Forest"], n_fnf=cm["Forest", "NonForest"],
    n_nff=cm["NonForest", "Forest"], n_nfnf=cm["NonForest", "NonForest"],
    n=sum(cm),
    oa=sum(diag(cm)) / sum(cm),
    ua_f=cm["Forest", "Forest"] / sum(cm["Forest", ]),
    pa_f=cm["Forest", "Forest"] / sum(cm[, "Forest"]),
    ua_nf=cm["NonForest", "NonForest"] / sum(cm["NonForest", ]),
    pa_nf=cm["NonForest", "NonForest"] / sum(cm[, "NonForest"]))
}

#' @brief Forest / non-forest predicted by GFC at the end of year y-1.
#'
#' Forest if tree cover in 2000 >= `perc` and no loss up to year y-1.
gfc_fnf <- function(d, year, perc) {
  lossmax <- c(`2004`=3, `2008`=7, `2021`=20)[[as.character(year)]]
  ifelse((d$treecover2000 >= perc) & !(d$lossyear %in% 1:lossmax),
         "Forest", "NonForest")
}

#' @brief Forest / non-forest predicted by TMF at the end of year y-1.
#'
#' Forest if TMF class (Dec of year y-1) is undisturbed (1), degraded (2) or
#' regrowth (4).
tmf_fnf <- function(d, year) {
  dec <- c(`2004`="Dec2003", `2008`="Dec2007", `2021`="Dec2020")[[as.character(year)]]
  ifelse(d[[dec]] %in% c(1, 2, 4), "Forest", "NonForest")
}

# ========================================================
# 2. Best percentage of tree cover for GFC based on year 2021
# ========================================================

subdir <- "2_gfc_perc"
dir.create(here(out_dir, subdir), showWarnings=FALSE)

# Overall accuracy of GFC against the 2021 forest/non-forest dataset
perc <- seq(10, 90, by=5)
mat_acc <- tibble(
  perc,
  acc=sapply(perc, function(p) acc_fnf(df$for2021_fnf, gfc_fnf(df, 2021, p))$oa))

# Save results
mat_acc |> write_csv(here(out_dir, subdir, "gfc_perc_mat_accuracy.csv"))

# Which perc
gfc_perc <- mat_acc$perc[which.max(mat_acc$acc)]

# Plot
p <- mat_acc |>
  ggplot(aes(perc, acc)) +
  geom_point() +
  geom_line(col=grey(0.5)) +
  xlab("Tree cover (%)") +
  ylab("Overall accuracy") +
  scale_x_continuous(limits=c(0, 100), breaks=seq(from=0, to=100, by=20),
                     expand=expansion(mult=c(0.05, 0))) +  # axis ends at 100
  scale_y_continuous(limits=c(0.60, 0.85), breaks=seq(from=0.60, to=0.85, by=0.05),
                     expand=expansion(mult=c(0.05, 0))) +  # axis ends at 0.85
  theme_bw(base_size=18) +
  theme(
    panel.border = element_blank(),  # Supprime le cadre complet de la zone de tracé
    axis.line = element_line(color = "black"), # Ajoute explicitement les lignes X et Y
    plot.margin = margin(t=15, r=20, b=5, l=5)  # room for the labels at the axis ends
  )
ggsave(here(out_dir, subdir, "gfc_perc_plot_accuracy.pdf"))

# ========================================================================
# 3. Validation forest cover 2004, 2008, 2021 and 2021 (F/NF) with
#    photointerpretation (val_for)
# ========================================================================

subdir <- "3_val_for"
dir.create(here(out_dir, subdir), showWarnings=FALSE)

# Reference datasets: for2004, for2008, for2021 (change datasets, stratified
# sampling) and for2021_fnf (random sampling). The map year is the year of
# the reference (forest at the end of year y-1).
ref <- tribble(
  ~dataset,      ~year,
  "for2004",     2004,
  "for2008",     2008,
  "for2021",     2021,
  "for2021_fnf", 2021)

val_for <- bind_rows(lapply(seq_len(nrow(ref)), function(i) {
  obs <- df[[ref$dataset[i]]]
  y <- ref$year[i]
  bind_rows(
    acc_fnf(obs, gfc_fnf(df, y, gfc_perc)) |> mutate(map="gfc"),
    acc_fnf(obs, tmf_fnf(df, y)) |> mutate(map="tmf")) |>
    mutate(dataset=ref$dataset[i], .before=1)
})) |>
  relocate(map, .after=dataset) |>
  mutate(across(c(oa, starts_with(c("ua_", "pa_"))), ~ round(.x, 3)))

val_for |> write_csv(here(out_dir, subdir, "val_for_accuracy.csv"))

# ===========================================================
# 4. Validation forest cover 2015 with AMAP map (val_for2015)
# ===========================================================

# See python script val_for2015.py

# ====================================================================
# 5. (merged into section 3)
# ====================================================================

# ===========================================================================
# 6. Validation forest cover change 2004--2008--2021 with photointerpretation
# ===========================================================================

# See R script alt_reference.R (UA, PA and composition of pixels mapped as
# loss or gain, and effect of interpreter variability)

# =====================================================
# 7. Deriving 2005--2015--2025 fcc maps for NC (fcc_map)
# =====================================================

# See python script fcc_map_2005_2015_2025.py

# ==================================================
# 8. Forest fragmentation in 2025 (forest_frag_2025)
# ==================================================

# See python script forest_frag_2025.py

subdir <- "8_forest_fragmentation_2025"
dir.create(here(out_dir, subdir), showWarnings=FALSE)

# Load data
df_patches <- read_csv(here("outputs", "8_forest_fragmentation_2025", "forest_frag_patches_4n.csv"))

# Statistics
patch_stats_all <- df_patches |>
  summarise(
    n          = n(),
    area_total = sum(area_ha),
    area_mean  = mean(area_ha),
    area_sd    = sd(area_ha),
    area_min   = min(area_ha),
    q05        = quantile(area_ha, 0.05),
    q25        = quantile(area_ha, 0.25),
    area_med   = median(area_ha),
    q75        = quantile(area_ha, 0.75),
    q90        = quantile(area_ha, 0.90),
    q95        = quantile(area_ha, 0.95),
    q99        = quantile(area_ha, 0.99),
    area_max   = max(area_ha)
  ) |>
  mutate(across(everything(), ~ round(.x, 2))) |>
  pivot_longer(everything(), names_to = "variable", values_to = "value")

write_csv(patch_stats_all, here("outputs", subdir, "forest_frag_patch_stats_all.csv"))

patch_stats <- df_patches |>
  filter(area_ha >= 0.5) |>
  summarise(
    n          = n(),
    area_total = sum(area_ha),
    area_mean  = mean(area_ha),
    area_sd    = sd(area_ha),
    area_min   = min(area_ha),
    q05        = quantile(area_ha, 0.05),
    q25        = quantile(area_ha, 0.25),
    area_med   = median(area_ha),
    q75        = quantile(area_ha, 0.75),
    q90        = quantile(area_ha, 0.90),
    q95        = quantile(area_ha, 0.95),
    q99        = quantile(area_ha, 0.99),
    area_max   = max(area_ha)
  ) |>
  mutate(across(everything(), ~ round(.x, 2))) |>
  pivot_longer(everything(), names_to = "variable", values_to = "value")

write_csv(patch_stats, here("outputs", subdir, "forest_frag_patch_stats.csv"))

patch_areas <- df_patches |>
  filter(area_ha >= 0.5) |>
  summarise(
    # patches of 6 pixels (minimum size retained)
    pct_n_min_size     = 100 * mean(area_ha <= 0.54),
    pct_n_below_1ha    = 100 * mean(area_ha < 1),
    pct_area_below_1ha = 100 * sum(area_ha[area_ha < 1]) / sum(area_ha),
    pct_area_top1      = 100 * max(area_ha) / sum(area_ha),
    pct_area_top10     = 100 * sum(sort(area_ha, decreasing = TRUE)[1:10]) / sum(area_ha),
    # weighted median patch size: patch size such that 50% of the forest
    # is in patches larger than this value
    area_weighted_med  = {
      o <- order(area_ha)
      a <- area_ha[o]
      a[which(cumsum(a) >= sum(a) / 2)[1]]
    }
  ) |>
  mutate(across(everything(), ~ round(.x, 2))) |>
  pivot_longer(everything(), names_to = "variable", values_to = "value")

write_csv(patch_areas, here("outputs", subdir, "forest_frag_patch_areas.csv"))

## Forest patches were delineated using a 4-neighbour rule on a 30 m
## raster. Before filtering, 101,296 patches were identified,
## totalling 848,834 ha. Patch numbers were dominated by very small
## fragments: 44.7% were single-pixel patches (0.09 ha) and 85.3% were
## smaller than 1 ha, yet these small patches accounted for only 2.25%
## of the forest area. Patches smaller than 0.5 ha were therefore
## excluded, leaving 24,653 patches (24% of the initial number) that
## covered 836,681 ha (98.6% of the initial forest area).

## Among the retained patches, size was still highly right-skewed. The
## median was 1.35 ha (interquartile range: 0.72-3.42 ha), 90% of
## patches were smaller than 10.44 ha, and only 5% and 1% exceeded
## 22.50 ha and 122.22 ha, respectively. Small patches remained
## numerous: 10.6% of retained patches were at the minimum retained
## size (6 pixels, 0.54 ha) and 39.6% were smaller than 1 ha, but
## together the latter represented only 0.83% of the retained forest
## area. The mean patch size (33.94 ha) was far higher than the median
## and is not representative (SD = 1,550.02 ha), so the median and
## quantiles are preferred.

## Forest area was strongly concentrated in a few very large
## patches. The largest patch covered 137,057 ha, i.e. 16.4% of the
## retained forest area, and likely corresponds to the continuous
## forest matrix. The ten largest patches together accounted for 73.6%
## of the retained area. The area-weighted median patch size was
## 99,862 ha, meaning that half of the retained forest area lies in
## patches of that size or larger.



# End

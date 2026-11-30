# Effect of interpreter variability on the user's accuracy (UA) of forest
# cover change maps (loss, gain).
#
# Principle: the consensus reference is (for most pixels) the classification
# of a single interpreter. We compute the UA that would be expected if the
# reference had been produced by another interpreter chosen at random.
#
# Outputs (outputs/9_alt_ref/):
# - alt_ref_p_single.csv: P(another interpreter says forest | label of
#   one interpreter), per date, with the number of replicated pixels and
#   pairs of labels used for the estimation
# - alt_ref_ceiling.csv: expected UA of loss/gain for a map identical to
#   the consensus, evaluated against another interpreter (ceiling)
# - alt_ref_loss_gain.csv: UA against the consensus, expected UA against a
#   another interpreter, PA (indicative only, upper bound) and composition of
#   pixels mapped as loss/gain (reference classes from the consensus)

# Libraries
library(readr)
library(dplyr)
library(tidyr)
library(tibble)
library(here)

# Output directory
out_dir <- "outputs"
subdir <- "9_alt_ref"
dir.create(here(out_dir, subdir), showWarnings=FALSE, recursive=TRUE)

# Optimal GFC threshold (from analysis.R, section 2)
mat_acc <- read_csv(here(out_dir, "2_gfc_perc", "gfc_perc_mat_accuracy.csv"),
                    show_col_types=FALSE)
gfc_perc <- mat_acc$perc[which.max(mat_acc$acc)]

# Consensus dataset (formatting-data.R), change datasets only
df <- read_csv(here("data", "df_surfor_consensus.csv"), show_col_types=FALSE) |>
  filter(dataset != "for2021")
stopifnot("gain" %in% names(df))

# ===================================
# 1. Individual annotations (raw data)
# ===================================
# Same id shift as in formatting-data.R for the 2021 change dataset.
read_ann <- function(file, date, shift=FALSE) {
  read_csv(here("data_raw", file), show_col_types=FALSE) |>
    transmute(
      date = date,
      plotid = plotid + ifelse(shift, 1000, 0),
      sampleid = sampleid + ifelse(shift, 16000, 0),
      email,
      cls = case_when(
        Classification == "Forêt" ~ "F",
        Classification == "Non Forêt" ~ "NF",
        .default = "NI"))
}
ann <- bind_rows(
  read_ann("38354-samples_2000.csv", "for2004"),
  read_ann("38356-samples_2010.csv", "for2008"),
  read_ann("38355-samples_2021.csv", "for2021", shift=TRUE))

# ======================================================
# 2. Probability that another interpreter says "forest"
# ======================================================
# P(F | label of one interpreter), per date, estimated from all pairs
# of different interpreters on the replicated pixels ("not interpretable"
# labels excluded). Each unordered pair of labels {a, b} contributes twice
# (a given b, and b given a), so the estimate is symmetric.
pairs <- ann |>
  filter(cls != "NI") |>
  inner_join(ann |> filter(cls != "NI"), by=c("date", "plotid", "sampleid"),
             relationship="many-to-many") |>
  filter(email.x != email.y)

p_single <- pairs |>
  summarise(n_ordered_pairs=n(), pF_single=mean(cls.y == "F"),
            .by=c(date, cls.x)) |>
  rename(cls1=cls.x) |>
  # Number of replicated pixels and of (unordered) pairs of labels per date
  left_join(pairs |>
              summarise(n_pix=n_distinct(plotid, sampleid), n_pairs=n() / 2,
                        .by=date),
            by="date") |>
  relocate(n_pix, n_pairs, .after=date) |>
  arrange(date, cls1)
write_csv(p_single |> mutate(pF_single=round(pF_single, 3)),
          here(out_dir, subdir, "alt_ref_p_single.csv"))

#' @brief Probability that another interpreter says "forest", given the
#' consensus label.
#'
#' @param lab character vector of consensus labels ("F" or "NF").
#' @param dt  character. Date identifier ("for2004", "for2008", "for2021").
#'
#' @return numeric vector of the same length as `lab`.
#'
#' @note Depends on the global object `p_single`.
get_p <- function(lab, dt) {
  pt <- filter(p_single, date == dt)
  pt$pF_single[match(lab, pt$cls1)]
}

# ===========================
# 3. Forest predicted by maps
# ===========================
# GFC forest in year y: tree cover in 2000 >= theta and no loss up to year y-1.
# For 2008 in the period 2004-2008 only (use_gain=TRUE), pixels of GFC gain
# (2000-2012) are also considered as forest, as described in the Methods.
# Gain is not used for 2008 in the period 2008-2021, nor for 2021.
forest <- function(d, map, year, use_gain=FALSE) {
  y <- as.character(year)
  if (map == "gfc") {
    lossmax <- c(`2004`=3, `2008`=7, `2021`=20)[[y]]
    f <- ((d$treecover2000 >= gfc_perc) %in% TRUE) & !(d$lossyear %in% 1:lossmax)
    if (use_gain) f <- f | (d$gain %in% 1)
    f
  } else {
    dec <- c(`2004`="Dec2003", `2008`="Dec2007", `2021`="Dec2020")[[y]]
    d[[dec]] %in% c(1, 2, 4)
  }
}

# ===========================
# 4. Loss and gain per period
# ===========================
# Second interpreter: forest at each date ~ Bernoulli(p), independently
# between dates, with p = P(F | consensus label at this date).
# P(loss) = p1 * (1 - p2), P(gain) = (1 - p1) * p2.
# The expected UA of a set of mapped pixels is the mean of this probability
# over these pixels (no random draw needed, as the number of mapped pixels is
# fixed).

#' @brief Compute the user's accuracy (UA) of the loss/gain classes for one
#' period, for the GFC and TMF maps and for a map identical to the consensus
#' (ceiling).
#'
#' @details
#' Selects from `df` the pixels of dataset `ds` having a consensus class
#' (`fcc_col` not NA). The consensus labels at the two dates are derived from
#' the consensus change class (loss = F/NF, gain = NF/F, stableF = F/F,
#' stableNF = NF/NF), and converted into probabilities that a second
#' interpreter says "forest" with `get_p()`.
#'
#' Two kinds of results are computed:
#' 1. **Ceiling**: expected UA of a map identical to the consensus (pixels
#'    with consensus = loss or gain), evaluated against another interpreter.
#' 2. **GFC and TMF maps**: loss = forest at y1 and non-forest at y2;
#'    gain = non-forest at y1 and forest at y2 (via `forest()`). For each
#'    predicted class, computes
#'    - the UA against the consensus (`ua_cons`),
#'    - the expected UA against another interpreter (`ua_alt`), to be
#'      compared with the ceiling,
#'    - the PA against the consensus (`pa_cons`; indicative only, an upper
#'      bound, as pixels stable in both products are not representatively
#'      sampled),
#'    - the consensus composition of the predicted pixels (`prop_*`).
#'
#' @param ds        character. Change dataset to analyse (value of
#'                  `df$dataset`).
#' @param y1,y2     numeric. Start and end years of the period.
#' @param fcc_col   character. Name of the column of `df` holding the
#'                  consensus class ("loss", "gain", "stableF", "stableNF").
#' @param period    character. Period label copied into the output tables.
#' @param gfc_gain  logical. If TRUE, GFC gain (2000-2012) is counted as
#'                  forest at `y2` (see `forest()`). Default FALSE.
#'
#' @return A list of two tibbles: `ceiling` (`period`, `class`, `n`,
#'   `ua_ceiling`) and `maps` (`period`, `map`, `pred_class`, `n_pred`,
#'   `ua_cons`, `ua_alt`, `pa_cons`, `prop_*`). Combinations with no
#'   predicted pixel (e.g. no GFC gain in 2008--2021) are omitted.
#'
#' @seealso get_p, forest
run_period <- function(ds, y1, y2, fcc_col, period, gfc_gain=FALSE) {
  d <- df |> filter(dataset == ds, !is.na(.data[[fcc_col]]))
  cons <- d[[fcc_col]]
  stopifnot(all(cons %in% c("loss", "gain", "stableF", "stableNF")))
  lab1 <- ifelse(cons %in% c("loss", "stableF"), "F", "NF")
  lab2 <- ifelse(cons %in% c("gain", "stableF"), "F", "NF")
  p1 <- get_p(lab1, paste0("for", y1))
  p2 <- get_p(lab2, paste0("for", y2))
  stopifnot(!anyNA(p1), !anyNA(p2))
  p_ref <- list(loss=p1 * (1 - p2), gain=(1 - p1) * p2)

  # Ceiling: map identical to the consensus
  ceiling <- bind_rows(lapply(c("loss", "gain"), function(cl) {
    tibble(period, class=cl, n=sum(cons == cl),
           ua_ceiling=mean(p_ref[[cl]][cons == cl]))
  }))

  # GFC and TMF maps
  maps <- bind_rows(lapply(c("gfc", "tmf"), function(m) {
    f1 <- forest(d, m, y1)
    f2 <- forest(d, m, y2, use_gain=gfc_gain)
    pred <- list(loss=f1 & !f2, gain=!f1 & f2)
    bind_rows(lapply(c("loss", "gain"), function(cl) {
      if (!any(pred[[cl]])) return(NULL)  # e.g. no GFC gain in 2008-2021
      ref <- cons[pred[[cl]]]
      tibble(period, map=m, pred_class=cl, n_pred=sum(pred[[cl]]),
             ua_cons=mean(ref == cl),
             ua_alt=mean(p_ref[[cl]][pred[[cl]]]),
             pa_cons=sum(pred[[cl]] & cons == cl) / sum(cons == cl),
             prop_loss=mean(ref == "loss"), prop_gain=mean(ref == "gain"),
             prop_stableF=mean(ref == "stableF"),
             prop_stableNF=mean(ref == "stableNF"))
    }))
  }))
  list(ceiling=ceiling, maps=maps)
}

# GFC gain (2000-2012) is used for the period 2004-2008 only
res <- list(
  run_period("change_0408", 2004, 2008, "fcc_p1", "2004--2008", gfc_gain=TRUE),
  run_period("change_0821", 2008, 2021, "fcc_p2", "2008--2021", gfc_gain=FALSE))

bind_rows(lapply(res, `[[`, "ceiling")) |>
  mutate(ua_ceiling=round(ua_ceiling, 3)) |>
  write_csv(here(out_dir, subdir, "alt_ref_ceiling.csv"))

bind_rows(lapply(res, `[[`, "maps")) |>
  mutate(across(starts_with(c("ua_", "pa_", "prop_")), ~ round(.x, 3))) |>
  write_csv(here(out_dir, subdir, "alt_ref_loss_gain.csv"))

# End

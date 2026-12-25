# =============================================================================================
#  CI-MABC : Climate Imprint - Markov-chain-Aware Bias Correction
#  NOTE
#    Research code written by Hong; not a professionally developed package.

#  WHAT THIS SCRIPT DOES
#    Bias-corrects a pair of daily variables - tasmax (daily maximum temperature, degC) and
#    hurs (daily mean relative humidity, %) - of ONE downscaled climate model against ONE
#    gridded observational reference, independently at every grid cell.
#    The correction is *conditioned on the transition between thermodynamic states*: each day
#    is labelled by the state of the previous day and the state of the current day, and the
#    correction is estimated and applied separately within each
#    (season x previous state x current state) group: tasmax by quantile mapping, hurs by
#    quantile mapping within tasmax bins.
#    The script also contains the three multivariate benchmarks used in the paper
#    (R2D2, MBCn, MRec). They use the same CAL/APP split and are applied per season block
#    (MJJASO / NDJFMA), without the state-pair grouping.
#
#  TWO RUN MODES (set MODE in USER SETTINGS)
#    MODE = "cal_val" -> split-sample validation: CAL = 1981-1998 estimates the correction,
#                        APP = 1999-2014 serves as the independent VAL period for which OBS
#                        exist. The grid is run in memory, nothing is written to disk, and
#                        the EVALUATION PLOTS block at the end of the script compares, from
#                        left to right, GCM (raw, native coarse grid, drawn as-is), OBS, CI
#                        (input) and CI-MABC (output) on the VAL window, for the spatial
#                        maps and the pooled PDFs. The Q-Q plot shows CI and CI-MABC against
#                        OBS only; the cor(tasmax,hurs) maps add GCM as a first panel on its
#                        own native grid (no resampling).
#    MODE = "full"    -> production run: CAL = 1981-2014 estimates the correction and
#                        APP = 2015-2100 is corrected for projections. OBS do NOT exist in
#                        APP; the EVALUATION PLOTS block is skipped. NetCDF files are
#                        written if WRITE_NC = TRUE.
#
#  WHAT IT DOES *NOT* DO
#    It does not alter the sequence of states. No transition matrix is estimated in order to
#    change the modelled sequence and no state is simulated stochastically: the ordered state
#    pair only decides *which days are corrected together*. GCM is NEVER fed into the
#    correction and is NEVER remapped - it is drawn on its own native grid.
#
#  INPUTS (NetCDF files, daily time axis)
#    OBS_FILE       observations; must contain variables "tasmax" (degC) and "hurs" (%).
#    MOD_TAS_FILE / MOD_HURS_FILE
#                   model fields *after* the Climate Imprint spatial downscaling (the "CI"
#                   prior of the paper). Same grid as OBS, used as input to CI-MABC.
#    GCM_TAS_FILE / GCM_HURS_FILE   (plot-only, optional, MODE = "cal_val")
#                   raw GCM fields on their NATIVE coarse grid, cropped to the OBS extent
#                   (whole GCM cells kept, no resampling).
#                   If paths do not exist, the GCM panel/curve is dropped and the rest runs.
#
#  OUTPUT
#    MODE = "full" & WRITE_NC = TRUE :
#      Two NetCDF files (tasmax, hurs) covering CAL_YEARS + APP_YEARS, same grid and calendar
#      as the model input. Cells where the correction fails (e.g. constant series) are
#      written as NA; cells with missing values in the inputs are skipped and keep the input.
#      All cells are corrected and written; MASK_LAND only affects the maps.
#    MODE = "cal_val" :
#      nothing is written; the corrected matrices live in out_t / out_h and feed the plots.
#    Grid-wide diagnostics are kept in diag_all (printed only if PRINT_DIAG = TRUE).
#
#  MAP FROM CODE TO THE EQUATIONS OF THE PAPER
#    classify_state()               - the three states S_t (Eq. 5); Q90 is computed over the
#                                     warm-season (MJJASO) days of the calibration period of
#                                     each dataset and held fixed for the application period
#    eqm1d()                        - empirical quantile mapping, historical period (Eq. 6)
#    qdm1d()                        - quantile delta mapping (Cannon et al., 2015), application
#                                     period; tau = non-exceedance probability of each value
#                                     within the application sample itself (whole APP block,
#                                     no moving window)
#    apply_hurs_bins()              - rh mapped conditionally within tasmax bins (the step
#                                     that preserves the tasmax-rh dependence inside a state)
#    ci_mabc() STEP 3               - historical correction within each group
#    ci_mabc() STEP 4               - first pass: pooled QDM, gives the provisional states
#    ci_mabc() STEP 5               - application (projection) period, within each group
#    MIN_OBS                        - N_min
#
#  REQUIREMENTS
#    packages: terra, parallel (base). Only for the benchmarks: MBC, FNN, SBCK.
#    Only for MASK_LAND = TRUE: rnaturalearth, rnaturalearthdata (land polygons, 1:50m).
#    Memory: all input series are read into memory, so RAM grows with grid size x number of
#    days. CHUNK_SIZE only sets how many cells are sent to the workers at a time.
#
# =============================================================================================

library(terra)
library(parallel)

# =============================================================================================
#  USER SETTINGS
# =============================================================================================

## ---- files -------------------------------------------------------------------------------
OBS_FILE      <- "obs_hurs_tasmax.nc"              # observations, variables "tasmax" and "hurs"
MOD_TAS_FILE  <- "ci_tasmax_histssp585_ACCESS-CM2.nc"  # model tasmax after CI downscaling
MOD_HURS_FILE <- "ci_hurs_histssp585_ACCESS-CM2.nc"    # model hurs   after CI downscaling
GCM_TAS_FILE  <- "gcm_tasmax_histssp585_ACCESS-CM2.nc" # raw GCM tasmax (plot-only, native grid)
GCM_HURS_FILE <- "gcm_hurs_histssp585_ACCESS-CM2.nc"   # raw GCM hurs   (plot-only, native grid)
OUT_DIR       <- "out_CI-MABC/"                  # output folder (created if absent)
OUT_TAG       <- "ACCESS-CM2_ssp585"               # appended to the output file names
WRITE_NC      <- FALSE                             # TRUE = write the two NetCDF files (only honoured in MODE = "full")

## ---- experiment --------------------------------------------------------------------------
MODE       <- "cal_val"     # "cal_val" = split-sample validation (CAL 1981-1998, VAL 1999-2014, plots on)
# "full"    = production run (CAL 1981-2014, APP 2015-2100, plots off)
METHOD     <- "MABC"        # "MABC" (= CI-MABC), or a benchmark: "R2D2", "MBCn", "MRec"
USE_MARKOV <- TRUE          # TRUE  = condition on (previous state, current state)  <- the method
# FALSE = condition on the current state only; this is the ablation
#         called "no S_{t-1}" / S3b-noMk in the paper

# year windows for the two modes (do NOT touch CAL_YEARS/APP_YEARS directly - MODE picks)
SPLIT_CAL_YEARS <- 1981:1998
SPLIT_APP_YEARS <- 1999:2014
FULL_CAL_YEARS  <- 1981:2014
FULL_APP_YEARS  <- 2015:2100
if (MODE == "cal_val") {
  CAL_YEARS <- SPLIT_CAL_YEARS; APP_YEARS <- SPLIT_APP_YEARS
} else if (MODE == "full") {
  CAL_YEARS <- FULL_CAL_YEARS;  APP_YEARS <- FULL_APP_YEARS
} else stop("MODE must be \"cal_val\" or \"full\"")

## ---- state definition (Eq. 5 of the paper) -----------------------------------------------
Q_HW       <- 0.90          # heatwave temperature threshold, quantile of warm-season (MJJASO) daily tasmax of CAL
RH_MOIST   <- 66.0          # moisture threshold in % of relative humidity
N_STATES   <- 3L            # 3 states (non-HW / Moist HW / non-moist HW). 4 adds a pre-HW buffer.
Q_PRE      <- 0.75          # pre-HW buffer quantile (warm-season CAL), only used when N_STATES = 4
WARM_MONTHS <- 5:10         # warm season MJJASO; cool is NDJFMA. Correction is per seasonal block.

## ---- sample-size rules -------------------------------------------------------------------
MIN_OBS    <- 10L           # N_min: a (season x previous state x current state) group is
# corrected group-wise only if it holds at least this many days in
# every sample the step needs
FALLBACK   <- "raw"         # "raw" = keep CI value when group below N_min (used in the paper)
# "pooled" = use the provisional pooled-QDM value in APP instead
N_BINS_MAX <- 5L            # max tasmax bins when mapping rh conditionally inside a group
FIX_REF    <- TRUE          # TRUE = QDM reference is the UNcorrected model CAL, grouped by
#        the states of the CORRECTED series (used in the paper)

## ---- benchmark settings (ignored when METHOD = "MABC") -----------------------------------
R2D2_REF   <- 1L                   # R2D2 conditioning variable; 1 = tasmax
QDM_RATIO  <- c(FALSE, FALSE)      # additive QDM for both variables in the benchmarks
QDM_TRACE  <- 0.05
MBCN_ITER  <- 20L              
SEED       <- 12345L

## ---- performance -------------------------------------------------------------------------
RUN_SINGLE_CELL_DEMO <- FALSE
DEMO_CELL  <- NULL
CHUNK_SIZE <- 500L
N_CORES    <- max(1L, min(8L, detectCores() - 2L))

## ---- land mask / console / plots ---------------------------------------------------------
MASK_LAND   <- TRUE         # TRUE = maps show land cells only (Natural Earth 1:50m); correction covers all cells
LAND_FRAC   <- 0.5          # a cell counts as land if at least this fraction of it is covered by land
PRINT_DIAG  <- FALSE        # TRUE = print the grid-wide group/state diagnostics (always kept in diag_all)
PLOT_WINDOW <- FALSE        # FALSE = draw in the current device (RStudio Plots pane); TRUE = new window per figure

MOIST <- if (N_STATES == 4L) 2L else 1L   # index of the Moist HW state

# =============================================================================================
#  UNIVARIATE BUILDING BLOCKS
# =============================================================================================

# Empirical quantile mapping (historical period).
eqm1d <- function(mod, obs_ref, mod_ref) {
  n <- length(mod_ref)
  if (n < 5 || sd(mod_ref, na.rm = TRUE) == 0)           return(mod)
  if (length(obs_ref) < 5 || sd(obs_ref, na.rm = TRUE) == 0) return(mod)
  ms  <- sort(mod_ref); prb <- (seq_len(n) - 0.5) / n
  idx <- pmax(1L, pmin(findInterval(mod, ms, rightmost.closed = TRUE), n - 1L))
  lo  <- ms[idx]; hi <- ms[idx + 1L]
  tau <- pmin(pmax(prb[idx] + ifelse(hi > lo, (mod - lo) / (hi - lo), 0) *
                     (prb[idx + 1L] - prb[idx]), 1e-6), 1 - 1e-6)
  quantile(obs_ref, probs = tau, type = 7, na.rm = TRUE)
}

# Quantile delta mapping (application period), Cannon et al. (2015).
# tau is the non-exceedance probability of each value WITHIN the application sample passed in
# (the whole APP block: 2015-2100 in "full", 1999-2014 in "cal_val"; no moving window).
# The observed quantile at tau receives the model-simulated change at that quantile:
# additively for tasmax, multiplicatively for rh (clipped to [0, 100]).
qdm1d <- function(fut, obs_hist, mod_hist, additive = TRUE) {
  n_f <- length(fut); n_h <- length(mod_hist)
  if (n_f < 5 || n_h < 5 || sd(mod_hist, na.rm = TRUE) == 0)    return(fut)
  if (length(obs_hist) < 5 || sd(obs_hist, na.rm = TRUE) == 0) return(fut)
  tau  <- pmin(pmax((rank(fut, ties.method = "average") - 0.5) / n_f, 1e-6), 1 - 1e-6)
  q_mh <- quantile(mod_hist, probs = tau, type = 7, na.rm = TRUE, names = FALSE)
  q_ob <- quantile(obs_hist, probs = tau, type = 7, na.rm = TRUE, names = FALSE)
  if (additive) q_ob + (fut - q_mh)
  else pmin(pmax(q_ob * pmin(pmax(ifelse(q_mh > 0, fut / q_mh, 1), 0.1), 10), 0), 100)
}

# =============================================================================================
#  STATE CLASSIFICATION  (Eq. 5)
#  Q90 (and Q_PRE) = quantile of ref_tas over its WARM-SEASON days only (ref_sea == 1).
#  ref_tas is always a calibration-period series, so the threshold is held fixed when the
#  states of the application period are classified.
# =============================================================================================
classify_state <- function(tas, hurs, ref_tas, ref_sea) {
  r    <- ref_tas[ref_sea == 1L]
  q_hw <- quantile(r, Q_HW, na.rm = TRUE)
  s <- integer(length(tas))
  if (N_STATES == 4L) {
    q_pre <- quantile(r, Q_PRE, na.rm = TRUE)
    s[tas >  q_pre & tas <= q_hw]      <- 1L
    s[tas >  q_hw  & hurs >= RH_MOIST] <- 2L
    s[tas >  q_hw  & hurs <  RH_MOIST] <- 3L
  } else {
    s[tas >  q_hw  & hurs >= RH_MOIST] <- 1L
    s[tas >  q_hw  & hurs <  RH_MOIST] <- 2L
  }
  s
}

# =============================================================================================
#  rh CORRECTED CONDITIONALLY ON tasmax
# =============================================================================================
apply_hurs_bins <- function(obs_t, obs_h, src_t, src_h, ref_t, ref_h,
                            idx_out, out_vec, use_qdm = FALSE) {
  nb  <- min(N_BINS_MAX, max(2L, floor(length(obs_t) / 10)))
  brk <- quantile(obs_t, probs = seq(0, 1, length.out = nb + 1L), na.rm = TRUE)
  if (length(unique(brk)) < nb + 1L) return(out_vec)
  brk[1L] <- -Inf; brk[nb + 1L] <- Inf
  bo <- findInterval(obs_t, brk, rightmost.closed = TRUE)
  bs <- findInterval(src_t, brk, rightmost.closed = TRUE)
  br <- findInterval(ref_t, brk, rightmost.closed = TRUE)
  for (b in seq_len(nb)) {
    io <- which(bo == b); im <- which(bs == b); ir <- which(br == b)
    if (length(io) < 5 || length(im) < 5 || length(ir) < 5) next
    out_vec[idx_out[im]] <- if (use_qdm) qdm1d(src_h[im], obs_h[io], ref_h[ir], additive = FALSE)
    else                                 eqm1d(src_h[im], obs_h[io], ref_h[ir])
  }
  out_vec
}

# =============================================================================================
#  CI-MABC, ONE GRID CELL
# =============================================================================================
ci_mabc <- function(o.c, m.c, m.p, season_obs, season_hist, season_fut) {
  obs_t <- o.c[, 1]; obs_h <- o.c[, 2]
  mh_t  <- m.c[, 1]; mh_h  <- m.c[, 2]
  mf_t  <- m.p[, 1]; mf_h  <- m.p[, 2]
  nf <- length(mf_t); ST <- 0:(N_STATES - 1)
  
  prev <- function(s) if (USE_MARKOV) c(0L, s[-length(s)]) else integer(length(s))
  
  dn <- c("c_grp_fit", "c_grp_skip", "v_grp_fit", "v_grp_skip",
          paste0("c_fit", ST), paste0("c_skip", ST), paste0("v_fit", ST), paste0("v_skip", ST),
          "c_n", "c_chg", "v_n", "v_chg", "v_diff", "v_p1", "v_f1", "v_p1f1")
  dg  <- setNames(numeric(length(dn)), dn)
  add <- function(k, x) dg[k] <<- dg[k] + x
  
  # STEP 1-2: label days (each dataset's own warm-season CAL Q90), index observed days by (season, state pair)
  so  <- classify_state(obs_t, obs_h, obs_t, season_obs)
  smh <- classify_state(mh_t,  mh_h,  mh_t,  season_hist)
  po  <- prev(so); pmh <- prev(smh)
  cht <- mh_t; chh <- mh_h; cft <- mf_t; cfh <- mf_h
  
  om <- lapply(0:1, function(seas) {
    so2 <- which(season_obs == seas)
    lapply(ST, function(ps) lapply(ST, function(cs) so2[po[so2] == ps & so[so2] == cs]))
  })
  
  # STEP 3: correct CAL inside each group (EQM)
  for (seas in 0:1) {
    smh2 <- which(season_hist == seas)
    for (ps in ST) for (cs in ST) {
      io <- om[[seas + 1]][[ps + 1]][[cs + 1]]
      im <- smh2[pmh[smh2] == ps & smh[smh2] == cs]
      if (length(io) < MIN_OBS || length(im) < MIN_OBS) {
        if (length(im) > 0L) { add("c_grp_skip", 1); add(paste0("c_skip", cs), length(im)) }
        next
      }
      add("c_grp_fit", 1); add(paste0("c_fit", cs), length(im))
      ot <- obs_t[io]; oh <- obs_h[io]; mt <- mh_t[im]; mhh <- mh_h[im]
      cht[im] <- eqm1d(mt, ot, mt)
      chh <- apply_hurs_bins(ot, oh, mt, mhh, mt, mhh, im, chh, use_qdm = FALSE)
    }
  }
  
  # states of the corrected CAL series (its own warm-season Q90); this Q90 also classifies APP
  sc <- classify_state(cht, chh, cht, season_hist); pc <- prev(sc)
  rt_all <- if (FIX_REF) mh_t else cht
  rh_all <- if (FIX_REF) mh_h else chh
  
  # STEP 4: pooled QDM over the whole APP block, provisional states for APP
  rft <- qdm1d(mf_t, obs_t, rt_all, additive = TRUE)
  rfh <- qdm1d(mf_h, obs_h, rh_all, additive = FALSE)
  sf  <- classify_state(rft, rfh, cht, season_hist); pf <- prev(sf)
  if (FALLBACK == "pooled") { cft <- rft; cfh <- rfh }
  
  fm <- lapply(0:1, function(seas) {
    sf2 <- which(season_fut == seas); sr2 <- which(season_hist == seas)
    list(fut  = lapply(ST, function(ps) lapply(ST, function(cs)
      sf2[pf[sf2] == ps & sf[sf2] == cs])),
      mref = lapply(ST, function(ps) lapply(ST, function(cs)
        sr2[pc[sr2] == ps & sc[sr2] == cs])))
  })
  
  # STEP 5: QDM inside each (season x state pair) group
  for (seas in 0:1) for (ps in ST) for (cs in ST) {
    io  <- om[[seas + 1]][[ps + 1]][[cs + 1]]
    imf <- fm[[seas + 1]]$fut[[ps + 1]][[cs + 1]]
    imr <- fm[[seas + 1]]$mref[[ps + 1]][[cs + 1]]
    if (length(io) < MIN_OBS || length(imf) < MIN_OBS || length(imr) < MIN_OBS) {
      if (length(imf) > 0L) { add("v_grp_skip", 1); add(paste0("v_skip", cs), length(imf)) }
      next
    }
    add("v_grp_fit", 1); add(paste0("v_fit", cs), length(imf))
    ot <- obs_t[io]; oh <- obs_h[io]
    ft <- mf_t[imf]; fh <- mf_h[imf]
    rt <- rt_all[imr]; rh <- rh_all[imr]
    cft[imf] <- qdm1d(ft, ot, rt, additive = TRUE)
    cfh <- apply_hurs_bins(ot, oh, ft, fh, rt, rh, imf, cfh, use_qdm = TRUE)
  }
  
  # diagnostics, MJJASO days only; each series classified with its own warm-season CAL Q90
  wc <- season_hist == 1L; wf <- season_fut == 1L
  s_in  <- classify_state(mf_t, mf_h, mh_t, season_hist)     # APP input (CI) states
  s_fin <- classify_state(cft,  cfh,  cht,  season_hist)     # APP final states
  add("c_n", sum(wc)); add("c_chg", sum(((sc == MOIST) != (smh == MOIST))[wc]))
  add("v_n", sum(wf)); add("v_chg", sum(((s_fin == MOIST) != (s_in == MOIST))[wf]))
  add("v_diff", sum((s_fin != sf)[wf]))
  add("v_p1", sum((sf == MOIST)[wf])); add("v_f1", sum((s_fin == MOIST)[wf]))
  add("v_p1f1", sum((sf == MOIST & s_fin == MOIST)[wf]))
  
  list(mhat.c = cbind(cht, chh), mhat.p = cbind(cft, cfh), diag = dg)
}

diag_summary <- function(d) {
  pc <- function(a, b) 100 * a / max(b, 1); ST <- 0:(N_STATES - 1)
  cs <- sum(d[paste0("c_skip", ST)]); cf <- sum(d[paste0("c_fit", ST)])
  vs <- sum(d[paste0("v_skip", ST)]); vf <- sum(d[paste0("v_fit", ST)])
  c(hist_groups_below_Nmin_pct = pc(d[["c_grp_skip"]], d[["c_grp_skip"]] + d[["c_grp_fit"]]),
    hist_days_uncorrected_pct  = pc(cs, cs + cf),
    hist_MoistHW_uncorrected_pct = pc(d[[paste0("c_skip", MOIST)]],
                                      d[[paste0("c_skip", MOIST)]] + d[[paste0("c_fit", MOIST)]]),
    app_groups_below_Nmin_pct  = pc(d[["v_grp_skip"]], d[["v_grp_skip"]] + d[["v_grp_fit"]]),
    app_days_uncorrected_pct   = pc(vs, vs + vf),
    app_MoistHW_uncorrected_pct = pc(d[[paste0("v_skip", MOIST)]],
                                     d[[paste0("v_skip", MOIST)]] + d[[paste0("v_fit", MOIST)]]),
    hist_MJJASO_days_changing_MoistHW_pct  = pc(d[["c_chg"]], d[["c_n"]]),
    app_MJJASO_days_changing_MoistHW_pct   = pc(d[["v_chg"]], d[["v_n"]]),
    app_final_differs_from_provisional_pct = pc(d[["v_diff"]], d[["v_n"]]),
    app_provisional_MoistHW_retained_pct   = pc(d[["v_p1f1"]], d[["v_p1"]]))
}

# =============================================================================================
#  BENCHMARKS
# =============================================================================================
nrank <- function(x) (rank(x, ties.method = "first") - 0.5) / length(x)

r2d2_block <- function(o, mc, mp) {
  qc <- mc; qp <- mp
  for (i in 1:2) {
    f <- MBC::QDM(o.c = o[, i], m.c = mc[, i], m.p = mp[, i],
                  ratio = QDM_RATIO[i], trace = QDM_TRACE)
    qc[, i] <- f$mhat.c; qp[, i] <- f$mhat.p
  }
  o.r <- apply(o, 2, nrank)
  reord <- function(q) {
    nn  <- FNN::knnx.index(o.r[, R2D2_REF, drop = FALSE],
                           query = matrix(nrank(q[, R2D2_REF]), ncol = 1), k = 1)[, 1]
    out <- q
    for (i in setdiff(1:2, R2D2_REF))
      out[, i] <- sort(q[, i])[rank(o.r[nn, i], ties.method = "random")]
    out
  }
  list(c = reord(qc), p = reord(qp))
}
mbcn_block <- function(o, mc, mp) {
  f <- MBC::MBCn(o.c = o, m.c = mc, m.p = mp, iter = MBCN_ITER,
                 ratio.seq = QDM_RATIO, trace = QDM_TRACE, silent = TRUE)
  list(c = f$mhat.c, p = f$mhat.p)
}
mrec_block <- function(o, mc, mp) {
  bc <- SBCK::MRec$new(); bc$fit(o, mc, mp); z <- bc$predict(mp, mc)
  list(c = z$Z0, p = z$Z1)
}

# =============================================================================================
#  ONE GRID CELL, ANY METHOD
# =============================================================================================
process_cell <- function(j) {
  ot <- sub_obs_tas[j, ]; oh <- sub_obs_hurs[j, ]
  mt <- sub_mod_tas[j, ]; mh <- sub_mod_hurs[j, ]
  if (any(!is.finite(c(ot, oh, mt, mh)))) return(list(status = "na"))
  ic <- which(yr_mod %in% CAL_YEARS); ip <- which(yr_mod %in% APP_YEARS)
  
  if (METHOD == "MABC") {
    if (sd(ot) == 0 || sd(oh) == 0 || sd(mt[ic]) == 0 || sd(mh[ic]) == 0)
      return(list(status = "err"))
    fit <- tryCatch(ci_mabc(cbind(ot, oh), cbind(mt[ic], mh[ic]), cbind(mt[ip], mh[ip]),
                            sea_obs, sea_mod[ic], sea_mod[ip]), error = function(e) NULL)
    if (is.null(fit)) return(list(status = "err"))
    out_t <- mt; out_h <- mh
    out_t[ic] <- fit$mhat.c[, 1]; out_h[ic] <- fit$mhat.c[, 2]
    out_t[ip] <- fit$mhat.p[, 1]; out_h[ip] <- fit$mhat.p[, 2]
    return(list(status = "ok", tas = out_t, hurs = out_h, diag = fit$diag))
  }
  
  set.seed(SEED + ch[j]); out_t <- mt; out_h <- mh; nb <- 0L
  for (b in sort(unique(sea_mod))) {
    io  <- which(sea_obs == b); icb <- intersect(which(sea_mod == b), ic)
    ipb <- intersect(which(sea_mod == b), ip)
    if (length(io) < MIN_OBS || length(icb) < MIN_OBS || length(ipb) < MIN_OBS) next
    o <- cbind(ot[io], oh[io]); mc <- cbind(mt[icb], mh[icb]); mp <- cbind(mt[ipb], mh[ipb])
    if (any(apply(cbind(o, mc, mp), 2, sd) == 0)) next
    fit <- tryCatch(switch(METHOD, R2D2 = r2d2_block(o, mc, mp),
                           MBCn = mbcn_block(o, mc, mp),
                           MRec = mrec_block(o, mc, mp)), error = function(e) NULL)
    if (is.null(fit)) next
    out_t[icb] <- fit$c[, 1]; out_h[icb] <- fit$c[, 2]
    out_t[ipb] <- fit$p[, 1]; out_h[ipb] <- fit$p[, 2]
    nb <- nb + 1L
  }
  if (nb == 0L) return(list(status = "err"))
  list(status = "ok", tas = out_t, hurs = pmin(pmax(out_h, 0), 100))
}

# =============================================================================================
#  READ THE INPUTS
# =============================================================================================
stopifnot(METHOD %in% c("MABC", "R2D2", "MBCn", "MRec"),
          FALLBACK %in% c("raw", "pooled"), N_STATES %in% c(3L, 4L))

obs_tas_r  <- rast(OBS_FILE, subds = "tasmax")
obs_hurs_r <- rast(OBS_FILE, subds = "hurs")
t_obs      <- as.Date(time(obs_tas_r))
yr_obs_all <- as.integer(format(t_obs, "%Y"))
k_obs      <- which(yr_obs_all %in% CAL_YEARS)      # CAL only, feeds the correction
obs_tas_v  <- values(obs_tas_r[[k_obs]])
obs_hurs_v <- values(obs_hurs_r[[k_obs]])
sea_obs    <- as.integer(as.integer(format(t_obs[k_obs], "%m")) %in% WARM_MONTHS)
k_obs_val  <- which(yr_obs_all %in% APP_YEARS)      # VAL slice, kept for plots only
HAS_OBS_VAL <- (MODE == "cal_val") && length(k_obs_val) > 0L
if (HAS_OBS_VAL) {
  obs_tas_val  <- values(obs_tas_r[[k_obs_val]])
  obs_hurs_val <- values(obs_hurs_r[[k_obs_val]])
}

mod_tas_r  <- rast(MOD_TAS_FILE)
mod_hurs_r <- rast(MOD_HURS_FILE)
t_mod <- as.Date(time(mod_tas_r))
k_mod <- which(as.integer(format(t_mod, "%Y")) %in% c(CAL_YEARS, APP_YEARS))
mod_tas_r <- mod_tas_r[[k_mod]]; mod_hurs_r <- mod_hurs_r[[k_mod]]; t_mod <- t_mod[k_mod]
yr_mod  <- as.integer(format(t_mod, "%Y"))
sea_mod <- as.integer(as.integer(format(t_mod, "%m")) %in% WARM_MONTHS)
if (ncell(mod_tas_r) != nrow(obs_tas_v))
  stop("model grid differs from the observation grid: ", ncell(mod_tas_r), " vs ", nrow(obs_tas_v))

mod_tas_v <- values(mod_tas_r); mod_hurs_v <- values(mod_hurs_r)

## ---- land mask for the MAPS only (all cells are corrected) --------------------------------
# grids are assumed lon/lat (degrees); no reprojection, so PROJ is not needed
land_frac <- function(r) {
  tp <- rast(ext(r), nrows = nrow(r), ncols = ncol(r), crs = "")
  v  <- land_v; if (xmin(tp) > 180) v <- shift(v, dx = 360)   # 0-360 longitudes
  v  <- crop(v, ext(tp) + 1)
  pmin(as.vector(values(rasterize(v, tp, cover = TRUE, background = 0))), 1)
}
sea <- rep(FALSE, ncell(mod_tas_r))
if (MASK_LAND) {
  land_v <- vect(rnaturalearth::ne_countries(scale = 50, returnclass = "sf")); crs(land_v) <- ""
  sea <- land_frac(mod_tas_r) < LAND_FRAC
  if (!any(sea)) warning("land mask found no sea cell - check that the grid is lon/lat")
  cat(sprintf("land mask (maps only): %d land / %d sea cells\n", sum(!sea), sum(sea)))
}
cat(sprintf("MODE = %s | %s | CAL %d-%d (%d obs days) | APP %d-%d (%d days) | %d cells\n",
            MODE, METHOD, min(CAL_YEARS), max(CAL_YEARS), length(k_obs),
            min(APP_YEARS), max(APP_YEARS), sum(yr_mod %in% APP_YEARS), ncell(mod_tas_r)))

## ---- GCM, plot-only, NATIVE coarse grid cropped to the OBS extent (no resampling) --------
HAS_GCM_VAL <- FALSE
if (HAS_OBS_VAL && file.exists(GCM_TAS_FILE) && file.exists(GCM_HURS_FILE)) {
  gcm_ok <- tryCatch({
    g_t_all <- crop(rast(GCM_TAS_FILE),  ext(mod_tas_r), snap = "out")
    g_h_all <- crop(rast(GCM_HURS_FILE), ext(mod_tas_r), snap = "out")
    kg <- which(as.integer(format(as.Date(time(g_t_all)), "%Y")) %in% APP_YEARS)
    stopifnot(length(kg) > 0L)
    gcm_tas_r   <<- g_t_all[[kg]]            # SpatRaster on GCM native grid
    gcm_hurs_r  <<- g_h_all[[kg]]
    gcm_tas_v   <<- values(gcm_tas_r)        # ngcm_cells x ndays, native grid
    gcm_hurs_v  <<- values(gcm_hurs_r)
    rm(g_t_all, g_h_all); TRUE
  }, error = function(e) { message("GCM read failed: ", conditionMessage(e)); FALSE })
  HAS_GCM_VAL <- isTRUE(gcm_ok)
}
gsea <- if (HAS_GCM_VAL) rep(FALSE, ncell(gcm_tas_r)) else logical(0)
if (MASK_LAND && HAS_GCM_VAL) gsea <- land_frac(gcm_tas_r) < LAND_FRAC
cat(sprintf("GCM plot overlay: %s%s\n",
            if (HAS_GCM_VAL) "ON (native coarse grid, no resampling)" else "OFF",
            if (HAS_GCM_VAL) sprintf(" | %d GCM cells", nrow(gcm_tas_v)) else ""))

# =============================================================================================
#  SINGLE-CELL DEMONSTRATION
# =============================================================================================
if (RUN_SINGLE_CELL_DEMO) {
  jj <- if (is.null(DEMO_CELL))
    which(apply(is.finite(cbind(obs_tas_v, obs_hurs_v, mod_tas_v, mod_hurs_v)), 1, all))[1]
  else DEMO_CELL
  stopifnot(!is.na(jj))
  ic <- which(yr_mod %in% CAL_YEARS); ip <- which(yr_mod %in% APP_YEARS)
  ot <- obs_tas_v[jj, ]; oh <- obs_hurs_v[jj, ]
  mt <- mod_tas_v[jj, ]; mh <- mod_hurs_v[jj, ]
  fit <- ci_mabc(cbind(ot, oh), cbind(mt[ic], mh[ic]), cbind(mt[ip], mh[ip]),
                 sea_obs, sea_mod[ic], sea_mod[ip])
  seq_stats <- function(tas, hurs, ref, seas) {
    s <- classify_state(tas, hurs, ref, seas)[seas == 1L] == MOIST
    a <- s[-length(s)]; b <- s[-1]
    runs <- rle(s); L <- runs$lengths[runs$values]
    c(p01 = mean(b[!a]), p11 = mean(b[a]), p10 = 1 - mean(b[a]),
      mean_run_days = if (length(L)) mean(L) else NA_real_)
  }
  tab <- rbind(
    OBS            = seq_stats(ot, oh, ot, sea_obs),
    model_input_CI = seq_stats(mt[ic], mh[ic], mt[ic], sea_mod[ic]),
    after_CI_MABC  = seq_stats(fit$mhat.c[, 1], fit$mhat.c[, 2], fit$mhat.c[, 1], sea_mod[ic]))
  cat("\n-- cell", jj, ": Moist HW state sequence, CAL warm season --\n")
  print(round(tab, 3))
  cat("\n-- marginals and dependence (CAL) --\n")
  m <- function(lab, a, b) sprintf("%-16s tasmax mean %6.2f  p90 %6.2f | rh mean %6.2f | cor(tasmax,rh) %6.3f\n",
                                   lab, mean(a), quantile(a, .9), mean(b), cor(a, b))
  cat(m("OBS", ot, oh), m("model input CI", mt[ic], mh[ic]),
      m("after CI-MABC", fit$mhat.c[, 1], fit$mhat.c[, 2]), sep = "")
  cat("\n-- group / state diagnostics (this cell, %) --\n")
  print(round(diag_summary(fit$diag), 2))
  cat("\nSet RUN_SINGLE_CELL_DEMO = FALSE to process the whole grid.\n")
}

# =============================================================================================
#  WHOLE GRID
# =============================================================================================
if (!RUN_SINGLE_CELL_DEMO) {
  out_t <- mod_tas_v; out_h <- mod_hurs_v
  chunks <- split(seq_len(ncell(mod_tas_r)), ceiling(seq_len(ncell(mod_tas_r)) / CHUNK_SIZE))
  n_ok <- n_na <- n_er <- 0L; dg_tot <- NULL
  
  cl <- makeCluster(N_CORES)
  on.exit(try(stopCluster(cl), silent = TRUE), add = TRUE)
  if (METHOD == "MRec") {
    clusterEvalQ(cl, library(SBCK))
  } else if (METHOD != "MABC") {
    clusterEvalQ(cl, { library(MBC); library(FNN) })
  }
  clusterExport(cl, c("process_cell", "ci_mabc", "eqm1d", "qdm1d", "classify_state",
                      "apply_hurs_bins", "nrank", "r2d2_block", "mbcn_block", "mrec_block",
                      "METHOD", "USE_MARKOV", "CAL_YEARS", "APP_YEARS", "Q_HW", "Q_PRE",
                      "RH_MOIST", "N_STATES", "MOIST", "MIN_OBS", "FALLBACK", "N_BINS_MAX",
                      "FIX_REF", "R2D2_REF", "QDM_RATIO", "QDM_TRACE", "MBCN_ITER", "SEED",
                      "yr_mod", "sea_obs", "sea_mod"), envir = environment())
  
  for (k in seq_along(chunks)) {
    ch <- chunks[[k]]
    sub_obs_tas  <- obs_tas_v[ch, , drop = FALSE]; sub_obs_hurs <- obs_hurs_v[ch, , drop = FALSE]
    sub_mod_tas  <- mod_tas_v[ch, , drop = FALSE]; sub_mod_hurs <- mod_hurs_v[ch, , drop = FALSE]
    clusterExport(cl, c("sub_obs_tas", "sub_obs_hurs", "sub_mod_tas", "sub_mod_hurs", "ch"),
                  envir = environment())
    res <- parLapply(cl, seq_along(ch), process_cell)
    for (j in seq_along(ch)) {
      r <- res[[j]]
      if (r$status == "na")  { n_na <- n_na + 1L; next }
      if (r$status == "err") { n_er <- n_er + 1L
      out_t[ch[j], ] <- NA; out_h[ch[j], ] <- NA; next }
      out_t[ch[j], ] <- r$tas; out_h[ch[j], ] <- r$hurs; n_ok <- n_ok + 1L
      if (!is.null(r$diag)) dg_tot <- if (is.null(dg_tot)) r$diag else dg_tot + r$diag
    }
    if (k %% 5 == 0 || k == length(chunks))
      cat(sprintf("  [%d/%d] corrected=%d  missing=%d  failed=%d\n",
                  k, length(chunks), n_ok, n_na, n_er))
  }
  stopCluster(cl)
  if (n_ok == 0L) stop("no grid cell could be corrected - nothing written")
  diag_all <- if (!is.null(dg_tot)) round(diag_summary(dg_tot), 2) else NULL
  if (PRINT_DIAG && !is.null(diag_all)) {
    cat("\n-- group / state diagnostics, all cells (%) --\n"); print(diag_all) }
  
  if (WRITE_NC && MODE == "full") {
    dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
    to <- mod_tas_r;  values(to) <- out_t; time(to) <- t_mod
    ho <- mod_hurs_r; values(ho) <- out_h; time(ho) <- t_mod
    f_t <- file.path(OUT_DIR, sprintf("CI-%s_tasmax_%s.nc", METHOD, OUT_TAG))
    f_h <- file.path(OUT_DIR, sprintf("CI-%s_hurs_%s.nc",   METHOD, OUT_TAG))
    writeCDF(to, f_t, varname = "tasmax", longname = paste0("CI-", METHOD), overwrite = TRUE)
    writeCDF(ho, f_h, varname = "hurs",   longname = paste0("CI-", METHOD), overwrite = TRUE)
    cat(sprintf("written: %s\n         %s\n", f_t, f_h))
  } else {
    cat(sprintf("MODE = %s, WRITE_NC = %s -> results kept in out_t / out_h, nothing written.\n",
                MODE, WRITE_NC))
  }
}

# =============================================================================================
#  EVALUATION PLOTS   (MODE = "cal_val" only; OBS do not cover APP in "full")
# =============================================================================================
if (!RUN_SINGLE_CELL_DEMO && HAS_OBS_VAL) {
  iv_mod <- which(yr_mod %in% APP_YEARS)
  # maps: sea cells blanked here only; PDFs and Q-Q use all cells inside the OBS extent
  mk_r <- function(v) { v[sea] <- NA; r <- rast(mod_tas_r[[1]]); values(r) <- v; r }      # OBS/CI/CI-MABC grid
  mk_r_gcm <- function(v) { v[gsea] <- NA; r <- rast(gcm_tas_r[[1]]); values(r) <- v; r } # GCM native grid
  map_ext <- ext(mod_tas_r)                                                                 # same window for all maps
  coast <- if (MASK_LAND) crop(land_v, ext(mod_tas_r) + 3) else NULL                   # coastline overlay
  rmean <- function(m) rowMeans(m, na.rm = TRUE)
  rp90  <- function(m) apply(m, 1, quantile, probs = 0.9, na.rm = TRUE)
  sub_vec <- function(x, n = 2e5) { x <- x[is.finite(x)]; if (length(x) > n) sample(x, n) else x }
  
  pal_t <- hcl.colors(100, "YlOrRd", rev = TRUE)
  pal_h <- hcl.colors(100, "Blues 3", rev = TRUE)
  pal_d <- hcl.colors(100, "RdBu",    rev = TRUE)
  col_src <- c(GCM = "#7F7F7F", OBS = "grey20", CI = "#D7191C", `CI-MABC` = "#2C7BB6")
  
  open_dev <- function(w, h) {
    if (!PLOT_WINDOW) return(invisible(FALSE))
    ok <- tryCatch({ dev.new(width = w, height = h, noRStudioGD = TRUE); TRUE },
                   error = function(e) FALSE, warning = function(w) FALSE)
    invisible(ok)
  }
  draw_map <- function(r, main, pal, zlim) {
    try(terra::plot(r, main = main, col = pal, range = zlim, mar = c(2, 2, 2, 4), ext = map_ext,
                    cex.main = 0.9, font.main = 1), silent = TRUE)
    if (!is.null(coast)) try(lines(coast, col = "grey30", lwd = 0.6), silent = TRUE)
  }
  
  ## (1-2) spatial maps per variable: [GCM] / OBS / CI / CI-MABC / bias (CI - OBS, CI-MABC - OBS)
  spatial_block <- function(vn, pal, unit) {
    CI <- if (vn == "tasmax") mod_tas_v   else mod_hurs_v
    MB <- if (vn == "tasmax") out_t       else out_h
    OB <- if (vn == "tasmax") obs_tas_val else obs_hurs_val
    rO_m <- mk_r(rmean(OB));            rC_m <- mk_r(rmean(CI[, iv_mod])); rM_m <- mk_r(rmean(MB[, iv_mod]))
    rO_q <- mk_r(rp90(OB));             rC_q <- mk_r(rp90(CI[, iv_mod]));  rM_q <- mk_r(rp90(MB[, iv_mod]))
    rG_m <- rG_q <- NULL
    if (HAS_GCM_VAL) {
      GC <- if (vn == "tasmax") gcm_tas_v else gcm_hurs_v
      rG_m <- mk_r_gcm(rmean(GC)); rG_q <- mk_r_gcm(rp90(GC))
    }
    zm <- range(c(values(c(rO_m, rC_m, rM_m)), if (HAS_GCM_VAL) values(rG_m)), na.rm = TRUE)
    zq <- range(c(values(c(rO_q, rC_q, rM_q)), if (HAS_GCM_VAL) values(rG_q)), na.rm = TRUE)
    db <- max(abs(range(values(c(rC_m - rO_m, rM_m - rO_m)), na.rm = TRUE))); zd <- c(-db, db)
    ncol <- if (HAS_GCM_VAL) 5 else 4
    open_dev(if (HAS_GCM_VAL) 20 else 18, 9)
    op <- par(mfrow = c(2, ncol), oma = c(0, 0, 2.2, 0))
    on.exit(try(par(op), silent = TRUE), add = TRUE)
    if (HAS_GCM_VAL) draw_map(rG_m, sprintf("GCM mean [%s] (native grid)", unit), pal, zm)
    draw_map(rO_m,        sprintf("OBS mean [%s]",             unit), pal,   zm)
    draw_map(rC_m,        sprintf("CI mean [%s]",              unit), pal,   zm)
    draw_map(rM_m,        sprintf("CI-MABC mean [%s]",         unit), pal,   zm)
    draw_map(rC_m - rO_m, sprintf("CI - OBS mean [%s]",        unit), pal_d, zd)
    if (HAS_GCM_VAL) draw_map(rG_q, sprintf("GCM p90 [%s] (native grid)",  unit), pal, zq)
    draw_map(rO_q,        sprintf("OBS p90 [%s]",              unit), pal,   zq)
    draw_map(rC_q,        sprintf("CI p90 [%s]",               unit), pal,   zq)
    draw_map(rM_q,        sprintf("CI-MABC p90 [%s]",          unit), pal,   zq)
    draw_map(rM_m - rO_m, sprintf("CI-MABC - OBS mean [%s]",   unit), pal_d, zd)
    try(mtext(sprintf("%s  -  VAL period %d-%d", toupper(vn), min(APP_YEARS), max(APP_YEARS)),
              outer = TRUE, cex = 1.1, font = 2), silent = TRUE)
  }
  spatial_block("tasmax", pal_t, "degC")
  spatial_block("hurs",   pal_h, "%")
  
  ## (3) pooled PDFs over the VAL window (GCM added as a dashed grey curve, native cells)
  pdf_block <- function(vn, unit) {
    CI <- if (vn == "tasmax") mod_tas_v   else mod_hurs_v
    MB <- if (vn == "tasmax") out_t       else out_h
    OB <- if (vn == "tasmax") obs_tas_val else obs_hurs_val
    o  <- sub_vec(as.vector(OB)); c1 <- sub_vec(as.vector(CI[, iv_mod])); m1 <- sub_vec(as.vector(MB[, iv_mod]))
    g1 <- if (HAS_GCM_VAL) sub_vec(as.vector(if (vn == "tasmax") gcm_tas_v else gcm_hurs_v)) else NULL
    dO <- density(o); dC <- density(c1); dM <- density(m1)
    dG <- if (!is.null(g1)) density(g1) else NULL
    xr <- range(c(dO$x, dC$x, dM$x, if (!is.null(dG)) dG$x))
    yr <- range(c(dO$y, dC$y, dM$y, if (!is.null(dG)) dG$y))
    try({
      plot(dO, xlim = xr, ylim = yr, col = col_src[["OBS"]], lwd = 2.2, xlab = paste(vn, "[", unit, "]"),
           main = sprintf("PDF  -  %s  -  VAL %d-%d", vn, min(APP_YEARS), max(APP_YEARS)),
           font.main = 1, cex.main = 1.0)
      if (!is.null(dG)) lines(dG, col = col_src[["GCM"]], lwd = 2.2, lty = 2)
      lines(dC, col = col_src[["CI"]], lwd = 2.2); lines(dM, col = col_src[["CI-MABC"]], lwd = 2.2)
      grid(col = "grey85")
      nms  <- if (HAS_GCM_VAL) c("GCM", "OBS", "CI", "CI-MABC") else c("OBS", "CI", "CI-MABC")
      ltys <- if (HAS_GCM_VAL) c(2, 1, 1, 1) else c(1, 1, 1)
      legend("topright", nms, col = col_src[nms], lwd = 2.2, lty = ltys, bty = "n", cex = 0.9)
    }, silent = TRUE)
  }
  open_dev(13, 5)
  op <- par(mfrow = c(1, 2), mar = c(4, 4, 2.5, 1), mgp = c(2.3, 0.7, 0))
  pdf_block("tasmax", "degC"); pdf_block("hurs", "%")
  try(par(op), silent = TRUE)
  
  ## (4) pooled Q-Q over the VAL window  (no GCM, keep it clean)
  qq_block <- function(vn, unit) {
    CI <- if (vn == "tasmax") mod_tas_v   else mod_hurs_v
    MB <- if (vn == "tasmax") out_t       else out_h
    OB <- if (vn == "tasmax") obs_tas_val else obs_hurs_val
    p  <- seq(0.01, 0.99, by = 0.01)
    qO <- quantile(sub_vec(as.vector(OB),           5e5), p, na.rm = TRUE)
    qC <- quantile(sub_vec(as.vector(CI[, iv_mod]), 5e5), p, na.rm = TRUE)
    qM <- quantile(sub_vec(as.vector(MB[, iv_mod]), 5e5), p, na.rm = TRUE)
    xr <- range(c(qO, qC, qM))
    try({
      plot(qO, qC, type = "l", col = col_src[["CI"]], lwd = 2.2, xlim = xr, ylim = xr, asp = 1,
           xlab = paste("OBS quantile [", unit, "]"), ylab = paste("Model quantile [", unit, "]"),
           main = sprintf("Q-Q  -  %s  -  VAL %d-%d", vn, min(APP_YEARS), max(APP_YEARS)),
           font.main = 1, cex.main = 1.0)
      lines(qO, qM, col = col_src[["CI-MABC"]], lwd = 2.2); abline(0, 1, lty = 2, col = "grey40")
      grid(col = "grey85")
      legend("topleft", c("CI", "CI-MABC"), col = col_src[c("CI", "CI-MABC")], lwd = 2.2, bty = "n", cex = 0.9)
    }, silent = TRUE)
  }
  open_dev(13, 5)
  op <- par(mfrow = c(1, 2), mar = c(4, 4, 2.5, 1), mgp = c(2.3, 0.7, 0))
  qq_block("tasmax", "degC"); qq_block("hurs", "%")
  try(par(op), silent = TRUE)
  
  ## (5) tasmax-hurs correlation maps over the VAL window (GCM on its own native grid)
  cor_vec <- function(mat_t, mat_h) {
    n <- nrow(mat_t); out <- rep(NA_real_, n)
    for (i in seq_len(n)) {
      a <- mat_t[i, ]; b <- mat_h[i, ]
      if (all(is.finite(a)) && all(is.finite(b)) && sd(a) > 0 && sd(b) > 0) out[i] <- cor(a, b)
    }
    out
  }
  rCor_O <- mk_r(cor_vec(obs_tas_val, obs_hurs_val))
  rCor_C <- mk_r(cor_vec(mod_tas_v[, iv_mod, drop = FALSE], mod_hurs_v[, iv_mod, drop = FALSE]))
  rCor_M <- mk_r(cor_vec(out_t[, iv_mod, drop = FALSE],     out_h[, iv_mod, drop = FALSE]))
  rCor_G <- if (HAS_GCM_VAL) mk_r_gcm(cor_vec(gcm_tas_v, gcm_hurs_v)) else NULL
  ncol <- if (HAS_GCM_VAL) 4 else 3
  open_dev(if (HAS_GCM_VAL) 18 else 15, 5)
  op <- par(mfrow = c(1, ncol), oma = c(0, 0, 2.2, 0))
  if (HAS_GCM_VAL) draw_map(rCor_G, "GCM cor(tasmax,hurs) (native grid)", pal_d, c(-1, 1))
  draw_map(rCor_O, "OBS cor(tasmax,hurs)",     pal_d, c(-1, 1))
  draw_map(rCor_C, "CI cor(tasmax,hurs)",      pal_d, c(-1, 1))
  draw_map(rCor_M, "CI-MABC cor(tasmax,hurs)", pal_d, c(-1, 1))
  try(mtext(sprintf("cor(tasmax, hurs)  -  VAL %d-%d", min(APP_YEARS), max(APP_YEARS)),
            outer = TRUE, cex = 1.1, font = 2), silent = TRUE)
  try(par(op), silent = TRUE)
}

# =============================================================================================
#  MOIST HW EVENTS AND THE SIX INDICATORS 
#    Moist HW day : tasmax > Q90 and rh >= 66 % in the warm season (MJJASO);
#                   Q90 = MJJASO 1981-2014 of each dataset itself, per grid cell
#    event        : run of at least 3 consecutive Moist HW days within one season;
#                   its length is the FULL number of days in the run
#    N, TD        : number of events, total event days   (0 in a season without an event)
#    D, LD        : mean and longest event duration      (NA in a season without an event)
#    I            : mean over the events of sum[(T - Q90) * RH / 100]              (NA, same)
#    Peak_event   : the same sum for the most intense event of the season          (NA, same)
#    Result: ind_obs, ind_ci, ind_cor = arrays (cell, season, indicator); nothing is written.
# =============================================================================================
MIN_LEN    <- 3L               # minimum EVENT length (days), 1 is Moist HW day
BASE_YEARS <- 1981:2014        # period of the event threshold Q90
IND        <- c("N", "TD", "D", "LD", "I", "Peak_event")

moist_hw_indicators <- function(tas, hurs, dates) {          # tas, hurs: cells x days
  w    <- which(as.integer(format(dates, "%m")) %in% WARM_MONTHS)
  tas  <- tas[, w, drop = FALSE]; hurs <- hurs[, w, drop = FALSE]; nc <- nrow(tas)
  yr   <- as.integer(format(dates[w], "%Y")); seasons <- sort(unique(yr))
  q90  <- apply(tas[, yr %in% BASE_YEARS, drop = FALSE], 1, quantile, probs = Q_HW, na.rm = TRUE, names = FALSE)
  fin  <- is.finite(tas) & is.finite(hurs)
  hot  <- fin & tas > q90 & hurs >= RH_MOIST                 # Moist HW days
  exc  <- (tas - q90) * hurs / 100; exc[!hot] <- 0           # daily contribution to the intensity
  out  <- array(NA_real_, c(nc, length(seasons), 6L), dimnames = list(NULL, as.character(seasons), IND))
  for (s in seq_along(seasons)) {
    len <- cum <- N <- TD <- LD <- SI <- PK <- numeric(nc)
    for (k in c(which(yr == seasons[s]), NA)) {              # NA = end of season, closes an open run
      h   <- if (is.na(k)) logical(nc) else hot[, k]
      end <- !h & len >= MIN_LEN                             # a run has just ended and it is an event
      N   <- N + end;               TD <- TD + len * end;    SI <- SI + cum * end
      LD  <- pmax(LD, len * end);   PK <- pmax(PK, cum * end)
      len <- (len + 1) * h
      cum <- if (is.na(k)) numeric(nc) else (cum + exc[, k]) * h
    }
    no <- N == 0
    out[, s, ] <- cbind(N, TD, ifelse(no, NA, TD / N), ifelse(no, NA, LD),
                        ifelse(no, NA, SI / N), ifelse(no, NA, PK))
  }
  out[rowSums(fin) == 0, , ] <- NA                           # cells without data
  out
}

if (!RUN_SINGLE_CELL_DEMO) {
  ind_obs <- if (HAS_OBS_VAL) {
    moist_hw_indicators(cbind(obs_tas_v, obs_tas_val), cbind(obs_hurs_v, obs_hurs_val), t_obs[c(k_obs, k_obs_val)])
  } else moist_hw_indicators(obs_tas_v, obs_hurs_v, t_obs[k_obs])
  ind_ci  <- moist_hw_indicators(mod_tas_v, mod_hurs_v, t_mod)   # input (CI)
  ind_cor <- moist_hw_indicators(out_t, out_h, t_mod)            # corrected (METHOD)
  
  # land mean of the period means; D, LD, I, Peak_event use only the seasons with an event
  land_mean <- function(a, years) sapply(IND, function(k) {
    s <- as.integer(dimnames(a)[[2]]) %in% years
    mean(rowMeans(matrix(a[, s, k], nrow = dim(a)[1]), na.rm = TRUE)[!sea], na.rm = TRUE)
  })
  for (p in if (MODE == "cal_val") list(CAL_YEARS, APP_YEARS) else list(CAL_YEARS)) {
    cat(sprintf("\n-- Moist HW indicators, %d-%d, land mean --\n", min(p), max(p)))
    tab <- rbind(land_mean(ind_obs, p), land_mean(ind_ci, p), land_mean(ind_cor, p))
    rownames(tab) <- c("OBS", "CI", paste0("CI-", METHOD)); print(round(tab, 2))
  }
}
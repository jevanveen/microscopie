# You can learn more about package authoring with RStudio at:
#
#   https://r-pkgs.org
#
# Some useful keyboard shortcuts for package authoring:
#
#   Install Package:           'Cmd + Shift + B'
#   Check Package:             'Cmd + Shift + E'
#   Test Package:              'Cmd + Shift + T'
#   Push to github:
#       git add .
#       git commit -m "update comment"
#       git push origin main
#


#' Import experimental & control Incucyte files, then normalize
#'
#' @param exp_path            Path to experimental raw export (.txt/.csv).
#' @param control_path        Path to control raw export (.txt/.csv).
#' @param plate_map_path      Path to plate map used for BOTH files.
#' @param join_keys           Keys to align data and control (default c("well","elapsed_hour")).
#' @param method              "ratio", "delta", or "percent_change" (default).
#' @param aggregate_controls  If TRUE, pool controls by `control_group_keys` and summarize.
#' @param control_group_keys  Keys to group controls when aggregating (default "elapsed_hour").
#' @param ref_stat            "median" (default) or "mean" for aggregated controls.
#' @param eps                 Small value to avoid divide-by-zero in ratio/percent (default 1e-9).
#' @param return_components   If TRUE, return a list(list = exp_tbl, control_tbl, normalized).
#'
#' @return Tibble with normalized values (or list if `return_components = TRUE`).
#' @details
#' This is a convenience wrapper over `incucyte_import()` and
#' `incucyte_normalize_by_controls()`. The plate map is applied to both files.
#'
#' @examples
#' norm_tbl <- incucyte_import_normalize(
#'   exp_path = "exp_counts.txt",
#'   control_path = "control_counts.txt",
#'   plate_map_path = "plate_map.csv",
#'   method = "percent_change"
#' )
incucyte_import_normalize <- function(
    exp_path,
    control_path,
    plate_map_path,
    join_keys = c("well","elapsed_hour"),
    method = c("percent_change","ratio","delta"),
    aggregate_controls = FALSE,
    control_group_keys = c("elapsed_hour"),
    ref_stat = c("median","mean"),
    eps = 1e-9,
    return_components = FALSE
) {
  method   <- match.arg(method)
  ref_stat <- match.arg(ref_stat)

  exp_tbl  <- incucyte_import(file_path = exp_path,    plate_map_path = plate_map_path)
  ctrl_tbl <- incucyte_import(file_path = control_path, plate_map_path = plate_map_path)

  norm_tbl <- incucyte_normalize_by_controls(
    data_tbl            = exp_tbl,
    control_tbl         = ctrl_tbl,
    join_keys           = join_keys,
    method              = method,
    aggregate_controls  = aggregate_controls,
    control_group_keys  = control_group_keys,
    ref_stat            = ref_stat,
    eps                 = eps
    # data/control_value_col omitted: will prefer 'count'
  )

  if (isTRUE(return_components)) {
    return(list(experimental = exp_tbl, control = ctrl_tbl, normalized = norm_tbl))
  }
  norm_tbl
}


#' Normalize Incucyte time-lapse data using internal, non-responsive controls
#'
#' @param data_tbl      Tibble from `incucyte_import()` containing experimental wells.
#' @param control_tbl   Tibble (same schema) from wells that are NOT treatment-responsive.
#' @param join_keys     Character vector of columns to align on; default c("well","elapsed_hour").
#' @param method        Normalization: "ratio", "delta", or "percent_change".
#'                      - "ratio": data / control
#'                      - "delta": data - control
#'                      - "percent_change": 100 * (data - control) / control
#' @param aggregate_controls Logical. If TRUE, aggregates controls across wells/time groups
#'                      specified in `control_group_keys` using `ref_stat`.
#'                      If FALSE, matches one-to-one by `join_keys`.
#' @param control_group_keys Character vector of keys to group controls by when aggregating.
#'                      Default c("elapsed_hour"); you may include "well" to aggregate within well.
#' @param ref_stat      "median" (default) or "mean" to summarize controls when aggregating.
#' @param eps           Small numeric added to control to avoid division by zero in ratio/percent.
#' @param control_value_col Name of the control measurement column post-aggregation (advanced).
#'
#' @return Tibble with added columns:
#'         - control_count: matched/aggregated control value
#'         - normalized: normalized value per `method`
#'         - normalization_method: method label
#'         - control_mode: "matched" or "aggregated"
#'
#' @details
#' Default behavior assumes controls are aligned by `well` and `elapsed_hour`.
#' If your controls are pooled across wells, set `aggregate_controls = TRUE`
#' and choose appropriate `control_group_keys` (e.g., "elapsed_hour" only).
#'
#' @examples
#' # 1) One-to-one matching by well and time:
#' norm_tbl <- incucyte_normalize_by_controls(data_tbl, control_tbl)
#'
#' # 2) Pool controls across all control wells per timepoint:
#' norm_tbl <- incucyte_normalize_by_controls(
#'   data_tbl, control_tbl,
#'   aggregate_controls = TRUE,
#'   control_group_keys = c("elapsed_hour"),
#'   method = "percent_change"
#' )
incucyte_normalize_by_controls <- function(
    data_tbl,
    control_tbl,
    join_keys = c("well","elapsed_hour"),
    method = c("percent_change","ratio","delta"),
    aggregate_controls = FALSE,
    control_group_keys = c("elapsed_hour"),
    ref_stat = c("median","mean"),
    eps = 1e-9,
    data_value_col = NULL,
    control_value_col = NULL
) {
  method   <- match.arg(method)
  ref_stat <- match.arg(ref_stat)

  # Helper: prefer 'count', then 'mean_count', else auto-detect a single numeric column
  detect_value_col <- function(tbl, prefer = c("count","mean_count")) {
    for (nm in prefer) if (nm %in% names(tbl)) return(nm)
    num_cols <- names(tbl)[vapply(tbl, is.numeric, logical(1))]
    # Exclude obvious key/meta columns
    skip <- c(join_keys, control_group_keys,
              "datetime","row","column","elapsed_minute","time","id",
              "Group","group","Expt","expt","cell_line","hormone","receptor","passage")
    candidates <- setdiff(num_cols, intersect(num_cols, skip))
    if (length(candidates) == 1) return(candidates[[1]])
    if (length(candidates) > 1)
      stop("Ambiguous measurement columns: ", paste(candidates, collapse = ", "),
           ". Specify data_value_col/control_value_col.")
    stop("No suitable numeric measurement column found. Provide data_value_col/control_value_col.")
  }

  if (is.null(data_value_col))    data_value_col    <- detect_value_col(data_tbl)
  if (is.null(control_value_col)) control_value_col <- detect_value_col(control_tbl)

  # Key checks
  for (k in join_keys) if (!k %in% names(data_tbl)) stop("Key '", k, "' not in data_tbl.")
  for (k in join_keys) if (!k %in% names(control_tbl)) stop("Key '", k, "' not in control_tbl.")

  if (aggregate_controls) {
    for (k in control_group_keys) if (!k %in% names(control_tbl)) stop("control_group_keys '", k, "' not in control_tbl.")
    ctrl_agg <- control_tbl |>
      dplyr::group_by(dplyr::across(dplyr::all_of(control_group_keys))) |>
      dplyr::summarise(
        control_count = if (ref_stat == "median")
          stats::median(.data[[control_value_col]], na.rm = TRUE)
        else
          mean(.data[[control_value_col]], na.rm = TRUE),
        .groups = "drop"
      )
    agg_join_keys <- intersect(control_group_keys, names(data_tbl))
    if (length(agg_join_keys) == 0) stop("No overlapping keys between data_tbl and control_group_keys for join.")
    joined <- dplyr::left_join(data_tbl, ctrl_agg, by = agg_join_keys)
    control_mode <- "aggregated"
  } else {
    ctrl_matched <- control_tbl |>
      dplyr::select(dplyr::all_of(join_keys), !!rlang::sym(control_value_col)) |>
      dplyr::rename(control_count = !!rlang::sym(control_value_col))
    joined <- dplyr::left_join(data_tbl, ctrl_matched, by = join_keys)
    control_mode <- "matched"
  }

  joined <- joined |>
    dplyr::mutate(
      measure_value = .data[[data_value_col]],
      control_count_safe = dplyr::if_else(is.na(control_count) | control_count == 0, eps, control_count),
      normalized = dplyr::case_when(
        method == "ratio" ~ measure_value / control_count_safe,
        method == "delta" ~ measure_value - control_count,
        method == "percent_change" ~ 100 * (measure_value - control_count) / control_count_safe,
        TRUE ~ NA_real_
      ),
      normalization_method = method,
      control_mode = control_mode
    ) |>
    dplyr::relocate(measure_value, control_count, normalized, normalization_method, control_mode)

  miss_n <- sum(is.na(joined$control_count))
  if (miss_n > 0) warning("Controls missing for ", miss_n, " rows. Check join_keys or use aggregate_controls = TRUE.")
  joined
}





# ---- distinct internal fitter: does NOT conflict with other code ----
hlw_fit_exp_decay <- function(t, y,
                              baseline = c("auto_tail","first_k","zero"),
                              k_first = 3, min_points = 3, force_loglin = FALSE) {
  baseline <- match.arg(baseline)
  ok <- is.finite(t) & is.finite(y)
  t <- as.numeric(t[ok]); y <- as.numeric(y[ok])
  if (length(unique(t)) < 2) {
    return(tibble(method = "insufficient", t_half = NA_real_, A = NA, k = NA, C = NA, r2 = NA))
  }

  # initial baseline C0
  C0 <- switch(
    baseline,
    auto_tail = {
      tail_n <- max(3, floor(length(y) / 5))
      stats::quantile(utils::tail(y, tail_n), 0.2, na.rm = TRUE)
    },
    first_k   = median(utils::head(y, k_first), na.rm = TRUE),
    zero      = 0
  )
  yadj <- pmax(y - C0, .Machine$double.eps)

  if (length(unique(t)) >= min_points) {
    lm0 <- stats::lm(log(yadj) ~ t)
    A0  <- as.numeric(exp(stats::coef(lm0)[1]))
    k0  <- pmax(as.numeric(-stats::coef(lm0)[2]), 1e-6)

    fit <- try(
      stats::nls(y ~ C + A * exp(-k * t),
                 start = list(C = C0, A = A0, k = k0),
                 algorithm = "port",
                 lower = c(-Inf, 0, 0)),
      silent = TRUE
    )

    if (!inherits(fit, "try-error")) {
      p <- stats::coef(fit); C <- unname(p["C"]); A <- unname(p["A"]); k <- unname(p["k"])
      yhat <- as.numeric(stats::predict(fit))
      sse <- sum((y - yhat)^2); sst <- sum((y - mean(y))^2)
      r2  <- ifelse(sst > 0, 1 - sse/sst, NA_real_)
      return(tibble(method = "nls",
                    t_half = ifelse(k > 0, log(2)/k, NA_real_),
                    A = A, k = k, C = C, r2 = r2))
    }
  }

  if (force_loglin && length(unique(t)) >= 2) {
    fit <- stats::lm(log(yadj) ~ t)
    k <- pmax(1e-9, -as.numeric(stats::coef(fit)[2]))
    return(tibble(method = "loglin", t_half = log(2)/k,
                  A = exp(stats::coef(fit)[1]), k = k, C = C0, r2 = NA_real_))
  }

  # fallback: 50% crossing of yadj
  target <- 0.5 * yadj[1]
  below <- which(yadj <= target)
  if (length(below) == 0) {
    return(tibble(method = "fallback-none", t_half = NA_real_, A = NA, k = NA, C = C0, r2 = NA))
  }
  j <- below[1]
  th <- if (j == 1) t[1] else {
    t1 <- t[j-1]; t2 <- t[j]; y1 <- yadj[j-1]; y2 <- yadj[j]
    t1 + (target - y1) * (t2 - t1) / (y2 - y1)
  }
  tibble(method = "interp", t_half = th, A = yadj[1], k = NA, C = C0, r2 = NA_real_)
}

# ---- user API: windowed half-life per group (default per well) ----
incucyte_half_life_window <- function(data,
                             group = c("well"),
                             time_col  = "elapsed_hour",
                             value_col = "mean_count",
                             window = c(-Inf, Inf),
                             rebase_time = TRUE,
                             baseline = c("auto_tail","first_k","zero"),
                             k_first = 3,
                             min_points = 3,
                             force_loglin = FALSE) {
  time_sym  <- sym(time_col)
  value_sym <- sym(value_col)
  baseline  <- match.arg(baseline)

  stopifnot(all(group %in% names(data)),
            time_col %in% names(data),
            value_col %in% names(data))

  data %>%
    filter(!!time_sym >= window[1], !!time_sym <= window[2]) %>%
    group_by(across(all_of(group))) %>%
    arrange(!!time_sym, .by_group = TRUE) %>%
    mutate(.t = as.numeric(!!time_sym),
           .y = as.numeric(!!value_sym)) %>%
    { if (rebase_time) mutate(., .t = .t - min(.t, na.rm = TRUE)) else . } %>%
    tidyr::drop_na(.t, .y) %>%
    group_modify(~ hlw_fit_exp_decay(.x$.t, .x$.y,
                                     baseline = baseline,
                                     k_first = k_first,
                                     min_points = min_points,
                                     force_loglin = force_loglin)) %>%
    ungroup()
}


# Half-life estimators for TrackMate tibbles

# low-level fitter on one time series
# ---------- Core fitter (unchanged logic; returns method + t_half) ----------
.fit_half_life <- function(t, y, min_points = 3, force_loglin = TRUE) {
  ok <- is.finite(t) & is.finite(y); t <- t[ok]; y <- y[ok]
  if (length(unique(t)) < min_points) {
    if (force_loglin && length(unique(t)) >= 2) {
      C0 <- stats::quantile(tail(y, max(2, floor(length(y)/4))), 0.2, na.rm = TRUE)
      yadj <- pmax(y - C0, .Machine$double.eps)
      fit <- try(stats::lm(log(yadj) ~ t), silent = TRUE)
      if (!inherits(fit, "try-error")) {
        k <- pmax(1e-9, -as.numeric(stats::coef(fit)[2]))
        return(tibble::tibble(method = "loglin", t_half = log(2)/k,
                              A = exp(stats::coef(fit)[1]), k = k, C = C0, r2 = NA_real_))
      }
    }
    return(tibble::tibble(method = "insufficient", t_half = NA_real_, A = NA, k = NA, C = NA, r2 = NA))
  }

  C0 <- stats::quantile(tail(y, max(3, floor(length(y)/5))), 0.2, na.rm = TRUE)
  yadj <- pmax(y - C0, .Machine$double.eps)
  lm0  <- stats::lm(log(yadj) ~ t)
  A0   <- as.numeric(exp(stats::coef(lm0)[1]))
  k0   <- pmax(as.numeric(-stats::coef(lm0)[2]), 1e-6)

  fit <- try(stats::nls(y ~ C + A*exp(-k*t),
                        start = list(C = C0, A = A0, k = k0),
                        algorithm = "port",
                        lower = c(-Inf, 0, 0)), silent = TRUE)

  if (!inherits(fit, "try-error")) {
    p <- stats::coef(fit); C <- unname(p["C"]); A <- unname(p["A"]); k <- unname(p["k"])
    yhat <- as.numeric(stats::predict(fit))
    sse <- sum((y - yhat)^2); sst <- sum((y - mean(y))^2)
    r2  <- ifelse(sst > 0, 1 - sse/sst, NA_real_)
    return(tibble::tibble(method = "nls",
                          t_half = ifelse(k > 0, log(2)/k, NA_real_),
                          A = A, k = k, C = C, r2 = r2))
  }

  y0 <- yadj[1]; target <- 0.5 * y0
  below <- which(yadj <= target)
  if (length(below) == 0) {
    if (force_loglin && length(unique(t)) >= 2) {
      fit <- stats::lm(log(yadj) ~ t); k <- pmax(1e-9, -as.numeric(stats::coef(fit)[2]))
      return(tibble::tibble(method = "loglin", t_half = log(2)/k,
                            A = exp(stats::coef(fit)[1]), k = k, C = C0, r2 = NA_real_))
    }
    return(tibble::tibble(method = "fallback-none", t_half = NA_real_, A = NA, k = NA, C = C0, r2 = NA_real_))
  } else {
    j <- below[1]
    th <- if (j == 1) t[1] else {
      t1 <- t[j-1]; t2 <- t[j]; y1 <- yadj[j-1]; y2 <- yadj[j]
      t1 + (0.5*y0 - y1) * (t2 - t1) / (y2 - y1)
    }
    return(tibble::tibble(method = "interp", t_half = th, A = y0, k = NA, C = C0, r2 = NA_real_))
  }
}

# ---------- High-level API with verbose failure messages ----------
half_life <- function(df, intensity_col = "TOTAL_INTENSITY_CH1",
                      level = c("track","field"),
                      agg = c("sum","mean"),
                      dt = 1,
                      min_points = 3,
                      force_loglin = TRUE,
                      verbose = TRUE,
                      max_messages = 50) {

  level <- match.arg(level)
  agg   <- match.arg(agg)
  stopifnot(intensity_col %in% names(df), "time" %in% names(df))

  # message throttle
  msg_count <- 0
  fail_methods <- c("insufficient", "fallback-none")
  maybe_msg <- function(key_str, res, n_obs, n_time) {
    if (!verbose) return(invisible(NULL))
    fail <- is.na(res$t_half) || res$method %in% fail_methods
    if (fail && msg_count < max_messages) {
      msg_count <<- msg_count + 1
      message(sprintf(
        "[half_life] FAIL %s | method=%s, n_obs=%d, n_time=%d",
        key_str, res$method, n_obs, n_time
      ))
    }
    invisible(NULL)
  }

  if (level == "track") {
    key <- c("source","experiment","well","frame","track_id")

    out <- df %>%
      filter(!is.na(.data[[intensity_col]]), !is.na(time), !is.na(track_id)) %>%
      group_by(across(all_of(key))) %>%
      arrange(time, .by_group = TRUE) %>%
      group_modify(~ {
        n_obs  <- nrow(.x)
        n_time <- dplyr::n_distinct(.x$time)
        res <- .fit_half_life(.x$time * dt, as.numeric(.x[[intensity_col]]),
                              min_points = min_points, force_loglin = force_loglin)
        key_str <- sprintf("src=%s exp=%s well=%s frame=%s track=%s",
                           .y$source, .y$experiment, .y$well, .y$frame, .y$track_id)
        maybe_msg(key_str, res, n_obs, n_time)
        dplyr::bind_cols(res, tibble::tibble(n_obs = n_obs, n_time = n_time))
      }) %>%
      ungroup()

  } else {
    key <- c("source","experiment","well","frame")
    agg_fun <- if (agg == "sum") function(x) sum(x, na.rm = TRUE) else function(x) mean(x, na.rm = TRUE)

    out <- df %>%
      filter(!is.na(.data[[intensity_col]]), !is.na(time)) %>%
      group_by(across(all_of(key)), time) %>%
      summarise(y = agg_fun(.data[[intensity_col]]), .groups = "drop_last") %>%
      arrange(time, .by_group = TRUE) %>%
      group_modify(~ {
        n_obs  <- nrow(.x)
        n_time <- dplyr::n_distinct(.x$time)
        res <- .fit_half_life(.x$time * dt, .x$y,
                              min_points = min_points, force_loglin = force_loglin)
        key_str <- sprintf("src=%s exp=%s well=%s frame=%s",
                           .y$source, .y$experiment, .y$well, .y$frame)
        maybe_msg(key_str, res, n_obs, n_time)
        dplyr::bind_cols(res, tibble::tibble(n_obs = n_obs, n_time = n_time))
      }) %>%
      ungroup()
  }

  if (verbose && msg_count >= max_messages) {
    message(sprintf("[half_life] ... and more. Suppressed additional messages after %d.", max_messages))
  }
  out
}


# Keep whole tracks if they satisfy `...` at a specific time point.
# - time_point: numeric target in `time` column
# - ...: any dplyr filter condition(s), e.g. quality >= 30, MEAN_INTENSITY_CH1 > 500
# - nearest: allow nearest frame if exact time is missing
# - tol: max distance (in frames) allowed when nearest = TRUE
filter_tracks_at_time <- function(df, time_point, ..., nearest = FALSE, tol = 0) {
  key <- c("source","experiment","well","frame","track_id")
  stopifnot(all(key %in% names(df)), "time" %in% names(df))

  rows_at_t <- df %>%
    mutate(.dt = abs(time - time_point)) %>%
    {
      if (nearest) filter(., .dt <= tol) else filter(., time == time_point)
    } %>%
    group_by(across(all_of(key))) %>%
    slice_min(order_by = .dt, with_ties = FALSE) %>% # choose the closest one per track
    ungroup() %>%
    filter(...)                                     # apply your criteria

  keep_tracks <- rows_at_t %>% distinct(across(all_of(key)))
  df %>% semi_join(keep_tracks, by = key)
}

# If you just want the list of tracks that pass (not all their rows):
which_tracks_at_time <- function(df, time_point, ..., nearest = FALSE, tol = 0) {
  key <- c("source","experiment","well","frame","track_id")
  filter_tracks_at_time(df, time_point, ..., nearest = nearest, tol = tol) %>%
    distinct(across(all_of(key)))
}

# Compute per-track features from a parsed TrackMate tibble
# - track_length: number of distinct timepoints in the track
# - track_start : first timepoint the track appears
# - track_end   : last timepoint (handy for QC)
# - track_span  : track_end - track_start (in frames; 0-based if time is 0-based)
track_features <- function(df, include_untracked = FALSE) {
  # Choose the time axis we trust
  # If 'time' has NAs, fall back to row order within source/well/frame/track.
  df2 <- df %>%
    group_by(source, experiment, well, frame, track_id) %>%
    mutate(.t = ifelse(is.na(time),
                       row_number() - 1L,  # fallback 0..N-1
                       as.integer(time))) %>%
    ungroup()

  feats <- df2 %>%
    filter(!is.na(track_id)) %>%
    group_by(source, experiment, well, frame, track_id) %>%
    summarise(
      track_length = n_distinct(.t),
      track_start  = min(.t, na.rm = TRUE),
      track_end    = max(.t, na.rm = TRUE),
      track_span   = track_end - track_start,
      .groups = "drop"
    )

  if (!include_untracked) return(feats)

  # Optionally include rows without a track (track_id = NA) → NA stats
  untracked <- df2 %>%
    filter(is.na(track_id)) %>%
    distinct(source, experiment, well, frame, track_id)
  bind_rows(feats, untracked) %>%
    arrange(source, experiment, well, frame, track_id)
}

# Join track features back onto every spot row (if desired)
attach_track_features <- function(df) {
  tf <- track_features(df)
  df %>%
    left_join(tf, by = c("source","experiment","well","frame","track_id"))
}

incucyte_parse_trackmate_xml <- function(path, intensity_channels = NULL) {
  x <- xml2::read_xml(path)
  src <- basename(path)

  # ---------- NEW: parse experiment & well from filename ----------
  # Examples: exp93_A3_4_TrackMateExport.xml  -> experiment=exp93, well=A3
  #           exp123_D6_9_TrackMateSave.xml   -> experiment=exp123, well=D6
  m <- stringr::str_match(src, "(exp\\d{2,3}).*?_([A-D][1-6])_")
  experiment_val <- m[,2]
  well_val       <- m[,3]

  # Define well factor levels A1..A6, B1..B6, C1..C6, D1..D6
  well_levels <- as.vector(outer(c("A","B","C","D"), 1:6, paste0))
  # experiment levels: sorted unique encountered (set downstream after bind)
  # For single-file parse we can still coerce to factor later; store as character here
  # ---------------------------------------------------------------

  # ----- Spots (per frame) -----
  spots_nodes <- xml2::xml_find_all(x, ".//AllSpots/SpotsInFrame")
  if (length(spots_nodes) == 0)
    spots_nodes <- xml2::xml_find_all(x, ".//SpotsInFrame")

  spots_df <- purrr::map_dfr(spots_nodes, function(fr_node) {
    fnum <- as.integer(xml2::xml_attr(fr_node, "frame", default = NA_character_))
    purrr::map_dfr(xml2::xml_find_all(fr_node, ".//Spot"), function(s) {
      at <- as.list(xml2::xml_attrs(s))
      tibble::tibble(
        source  = src,
        experiment = experiment_val,  # filled below as factor
        well       = well_val,        # filled below as factor
        frame   = fnum,
        spot_id = readr::parse_number(at$ID),
        x = readr::parse_number(at$POSITION_X %||% at$X),
        y = readr::parse_number(at$POSITION_Y %||% at$Y),
        z = readr::parse_number(at$POSITION_Z %||% at$Z),
        t = readr::parse_number(at$POSITION_T %||% at$TIME),
        quality = readr::parse_number(at$QUALITY),
        radius  = readr::parse_number(at$RADIUS)
      ) %>%
        dplyr::bind_cols({
          ints <- at[grepl("INTENSITY", names(at), fixed = TRUE)]
          if (length(ints)) {
            stats::setNames(
              purrr::map_dbl(ints, readr::parse_number),
              stringr::str_replace(names(ints), "-", "_")
            ) |> tibble::as_tibble_row()
          } else tibble::tibble()
        })
    })
  })

  if (nrow(spots_df) == 0) return(spots_df)

  # ----- Track assignments (spot -> track) -----
  edges <- xml2::xml_find_all(x, ".//AllTracks/Track/Edge")
  if (length(edges) == 0)
    edges <- xml2::xml_find_all(x, ".//Model/AllTracks/Track/Edge")

  if (length(edges)) {
    track_map <- purrr::map_dfr(xml2::xml_find_all(x, ".//AllTracks/Track"), function(tr) {
      tid <- readr::parse_number(xml2::xml_attr(tr, "TRACK_ID"))
      purrr::map_dfr(xml2::xml_find_all(tr, ".//Edge"), function(e) {
        tibble::tibble(
          track_id = tid,
          spot_id  = readr::parse_number(xml2::xml_attr(e, "SPOT_SOURCE_ID"))
        )
      })
    }) |> dplyr::distinct()
    spots_df <- dplyr::left_join(spots_df, track_map, by = "spot_id")
  } else {
    spots_df <- dplyr::mutate(spots_df, track_id = NA_real_)
  }

  # ----- Coerce experiment & well to factors -----
  spots_df <- spots_df |>
    dplyr::mutate(
      experiment = factor(experiment, levels = sort(unique(experiment))),
      well       = factor(well,       levels = well_levels)
    )

  # ----- Optional long/wide handling -----
  if (is.null(intensity_channels)) {
    spots_df
  } else {
    keep <- c("source","experiment","well","frame","t","x","y","z",
              "spot_id","track_id","quality","radius")
    spots_df |>
      tidyr::pivot_longer(dplyr::matches("^.*INTENSITY_"),
                          names_to = "feature", values_to = "value") |>
      dplyr::mutate(
        channel = as.integer(stringr::str_extract(feature, "CH\\d+") |> stringr::str_remove("CH")),
        metric  = stringr::str_remove(feature, "_CH\\d+$")
      ) |>
      dplyr::filter(is.na(intensity_channels) | channel %in% intensity_channels) |>
      dplyr::select(dplyr::all_of(keep), channel, metric, value) |>
      tidyr::pivot_wider(names_from = c(metric, channel), values_from = value)
  }
}

`%||%` <- function(a,b) if (!is.null(a)) a else b

# Stand-alone robust parser for TrackMate *Save* XML
parse_trackmate_save_fast <- function(path) {
  x <- xml2::read_xml(path, options = c("HUGE","RECOVER","NOERROR","NOWARNING"))
  src <- basename(path)

  # --- experiment, well, and field (new "frame") from filename ---
  # Example: exp93_A1_3_STACK_TrackMateSave.xml
  m <- stringr::str_match(src, "(exp\\d{2,3}).*?_([A-D][1-6])_([0-9]+)_")
  experiment <- m[,2]
  well       <- m[,3]
  field      <- m[,4]   # integer string, e.g. "3"
  well_levels <- as.vector(outer(c("A","B","C","D"), 1:6, paste0))

  # --- Spot nodes (namespace-agnostic) ---
  spots <- xml2::xml_find_all(x, ".//*[local-name()='Spot']")
  if (length(spots) == 0) return(tibble::tibble())

  df <- purrr::map_dfr(spots, function(s) {
    at <- as.list(xml2::xml_attrs(s))

    # "time": use @FRAME or ancestor SpotsInFrame@frame
    tm <- suppressWarnings(readr::parse_number(at$FRAME))
    if (is.na(tm)) {
      anc <- xml2::xml_find_first(s, "ancestor::*[local-name()='SpotsInFrame']")
      if (!inherits(anc, "xml_missing")) {
        tm <- suppressWarnings(as.integer(xml2::xml_attr(anc, "frame")))
      }
    }

    base <- tibble::tibble(
      source     = src,
      experiment = experiment,
      well       = well,
      frame      = factor(field),   # NEW: sub-well region from filename
      time       = tm,              # RENAME: TrackMate's frame → "time"
      spot_id    = readr::parse_number(at$ID),
      x          = readr::parse_number(at$POSITION_X %||% at$X),
      y          = readr::parse_number(at$POSITION_Y %||% at$Y),
      z          = readr::parse_number(at$POSITION_Z %||% at$Z),
      t          = readr::parse_number(at$POSITION_T %||% at$TIME),
      quality    = readr::parse_number(at$QUALITY),
      radius     = readr::parse_number(at$RADIUS)
    )

    ints <- at[grepl("INTENSITY", names(at), fixed = TRUE)]
    if (length(ints)) {
      ints_tbl <- setNames(
        purrr::map_dbl(ints, readr::parse_number),
        stringr::str_replace(names(ints), "-", "_")
      ) |> tibble::as_tibble_row()
      dplyr::bind_cols(base, ints_tbl)
    } else base
  })

  # --- Track IDs ---
  tracks <- xml2::xml_find_all(x, ".//*[local-name()='AllTracks']/*[local-name()='Track']")
  if (length(tracks)) {
    track_map <- purrr::map_dfr(tracks, function(tr) {
      tid <- readr::parse_number(xml2::xml_attr(tr, "TRACK_ID"))
      purrr::map_dfr(xml2::xml_find_all(tr, ".//*[local-name()='Edge']"), function(e) {
        tibble::tibble(track_id = tid,
                       spot_id  = readr::parse_number(xml2::xml_attr(e, "SPOT_SOURCE_ID")))
      })
    }) |> dplyr::distinct()
    if (nrow(track_map)) df <- dplyr::left_join(df, track_map, by = "spot_id")
  }

  df |>
    dplyr::mutate(
      experiment = factor(experiment, levels = sort(unique(experiment))),
      well       = factor(well, levels = well_levels),
      frame      = factor(frame)
    )
}

# Minimal directory wrapper: scan + parse + bind
incucyte_parse_trackmate_dir <- function(dir, pattern = "*_TrackMateSave.xml") {
  dir <- path.expand(dir)
  files <- Sys.glob(file.path(dir, pattern))
  if (!length(files)) stop("No files matching ", pattern, " in: ", dir, call. = FALSE)

  dfs <- map(files, function(f) {
    if (file.info(f)$size <= 0) {
      message("Skipping (empty): ", basename(f)); return(tibble())
    }
    out <- try(parse_trackmate_save_fast(f), silent = TRUE)
    if (inherits(out, "try-error")) {
      message("Skipping (parse error): ", basename(f)); return(tibble())
    }
    out
  })

  dfs <- dfs[vapply(dfs, nrow, integer(1)) > 0]
  if (!length(dfs)) stop("All files parsed to 0 rows. Nothing to bind.", call. = FALSE)
  bind_rows(dfs)
}


incucyte_time_to_peak <- function(
    tidy_incucyte,
    time_col   = "elapsed_hour",
    value_col  = "mean_count",
    group_cols = c("hormone", "receptor", "id"),
    time_range = NULL,
    na_rm      = TRUE,
    tie_method = c("first", "last", "mean")
) {
  tie_method <- match.arg(tie_method)

  # Tidy-eval symbols
  tc <- rlang::sym(time_col)
  vc <- rlang::sym(value_col)

  df <- tidy_incucyte

  # Optional time-window restriction
  if (!is.null(time_range) && length(time_range) == 2) {
    df <- dplyr::filter(df, !!tc >= time_range[1], !!tc <= time_range[2])
  }

  # Optional NA removal
  if (na_rm) {
    df <- dplyr::filter(df, !is.na(!!tc), !is.na(!!vc))
  }

  out <- df %>%
    dplyr::group_by(dplyr::across(dplyr::all_of(group_cols))) %>%
    dplyr::summarise(
      value_at_max = max(!!vc, na.rm = na_rm),
      .groups = "drop_last"
    ) %>%
    dplyr::left_join(
      df %>%
        dplyr::group_by(dplyr::across(dplyr::all_of(group_cols))) %>%
        dplyr::filter(!!vc == max(!!vc, na.rm = na_rm)) %>%
        dplyr::mutate(
          time_to_max = dplyr::case_when(
            tie_method == "first" ~ min(!!tc, na.rm = na_rm),
            tie_method == "last"  ~ max(!!tc, na.rm = na_rm),
            tie_method == "mean"  ~ mean(!!tc, na.rm = na_rm)
          )
        ) %>%
        dplyr::select(dplyr::all_of(group_cols), time_to_max) %>%
        dplyr::distinct(),
      by = group_cols
    ) %>%
    dplyr::ungroup()

  out
}

# ---- 1. Compute smoothed spline derivatives per id ----
incucyte_rate_spline <- function(data, spar = NULL) {
  keys <- intersect(c("id", "receptor", "hormone", "cell_line", "expt"), names(data))

  data %>%
    group_by(across(all_of(keys))) %>%
    group_modify(~ {
      df <- .x %>% arrange(elapsed_hour)
      # Require at least 4 points to fit a spline
      if (nrow(df) < 4) return(tibble())
      fit <- smooth.spline(df$elapsed_hour, df$mean_count, spar = spar)
      deriv <- predict(fit, deriv = 1)
      tibble(
        elapsed_hour = deriv$x,
        rate = deriv$y
      )
    }) %>%
    ungroup()
}

# ---- 2. Aggregate across ids for ribbons ----
incucyte_plot_rate_spline <- function(data, spar = NULL,
                                      ylim = NULL, facet_by_expt = FALSE,
                                      agg_keys = c("receptor","hormone")) {

  # Per-id smoothed derivatives
  rate_df <- incucyte_rate_spline(data, spar = spar)

  # Aggregate over ids to get mean ± SE per condition × time
  sum_df <- rate_df %>%
    group_by(across(all_of(agg_keys)), elapsed_hour) %>%
    summarise(
      mean_rate = mean(rate, na.rm = TRUE),
      se_rate   = sd(rate, na.rm = TRUE) / sqrt(sum(!is.na(rate))),
      .groups = "drop"
    ) %>%
    mutate(ymin = mean_rate - se_rate,
           ymax = mean_rate + se_rate)

  # ---- 3. Plot ----
  p <- ggplot(sum_df,
              aes(x = elapsed_hour,
                  y = mean_rate,
                  color = receptor,
                  linetype = factor(hormone))) +
    geom_ribbon(aes(ymin = ymin, ymax = ymax,
                    fill = receptor,
                    group = interaction(!!!syms(agg_keys))),
                alpha = 0.20, color = NA) +
    geom_line(aes(group = interaction(!!!syms(agg_keys))), linewidth = 0.7) +
    labs(
      x = "elapsed time (hours)",
      y = "Rate of change (cells/hour)",
      linetype = "hormone treatment"
    ) +
    theme_classic() +
    scale_x_continuous(
      breaks = seq(0, max(sum_df$elapsed_hour, na.rm = TRUE), by = 12),
      minor_breaks = seq(0, max(sum_df$elapsed_hour, na.rm = TRUE), by = 6)
    )

  if (!is.null(ylim)) {
    p <- p + coord_cartesian(ylim = ylim)
  }

  # ---- 4. Optional facet by expt ----
  if (facet_by_expt && "expt" %in% names(data)) {
    sum_df_expt <- rate_df %>%
      group_by(expt, across(all_of(agg_keys)), elapsed_hour) %>%
      summarise(
        mean_rate = mean(rate, na.rm = TRUE),
        se_rate   = sd(rate, na.rm = TRUE) / sqrt(sum(!is.na(rate))),
        .groups = "drop"
      ) %>%
      mutate(ymin = mean_rate - se_rate,
             ymax = mean_rate + se_rate)

    p <- ggplot(sum_df_expt,
                aes(x = elapsed_hour,
                    y = mean_rate,
                    color = receptor,
                    linetype = factor(hormone))) +
      geom_ribbon(aes(ymin = ymin, ymax = ymax,
                      fill = receptor,
                      group = interaction(expt, !!!syms(agg_keys))),
                  alpha = 0.20, color = NA) +
      geom_line(aes(group = interaction(expt, !!!syms(agg_keys))), linewidth = 0.7) +
      labs(
        x = "elapsed time (hours)",
        y = "Rate of change (cells/hour)",
        linetype = "hormone treatment"
      ) +
      theme_classic() +
      facet_wrap(~ expt) +
      scale_x_continuous(
        breaks = seq(0, max(sum_df_expt$elapsed_hour, na.rm = TRUE), by = 12),
        minor_breaks = seq(0, max(sum_df_expt$elapsed_hour, na.rm = TRUE), by = 6)
      )
    if (!is.null(ylim)) p <- p + coord_cartesian(ylim = ylim)
  }

  p
}


incucyte_plot_rate <- function(data,
                               method = c("forward","central"),
                               ylim = NULL,
                               facet_by_expt = FALSE,
                               agg_keys = c("receptor","hormone")) {

  method <- match.arg(method)

  # 1) compute per-id rate series
  rate_df <- incucyte_rate_change(data, method = method)

  # 2) summarize across biological replicates (ids) at each time point
  #    within each condition defined by agg_keys
  sum_df <- rate_df %>%
    group_by(across(all_of(agg_keys)), elapsed_hour) %>%
    summarise(
      mean_rate = mean(rate, na.rm = TRUE),
      se_rate   = sd(rate, na.rm = TRUE) / sqrt(sum(!is.na(rate))),
      .groups = "drop"
    ) %>%
    mutate(ymin = mean_rate - se_rate,
           ymax = mean_rate + se_rate)

  # 3) plot: mean line + ±SE ribbon across ids
  p <- ggplot(sum_df,
              aes(x = elapsed_hour,
                  y = mean_rate,
                  color = receptor,
                  linetype = factor(hormone))) +
    geom_ribbon(aes(ymin = ymin, ymax = ymax, fill = receptor,
                    group = interaction(!!!syms(agg_keys))),
                alpha = 0.20, color = NA) +
    geom_line(aes(group = interaction(!!!syms(agg_keys))), linewidth = 0.7) +
    labs(
      x = "elapsed time (hours)",
      y = "Rate of change (cells/hour)",
      linetype = "hormone treatment"
    ) +
    theme_classic() +
    scale_x_continuous(
      breaks = seq(0, max(sum_df$elapsed_hour, na.rm = TRUE), by = 12),
      minor_breaks = seq(0, max(sum_df$elapsed_hour, na.rm = TRUE), by = 6)
    )

  if (!is.null(ylim)) {
    p <- p + coord_cartesian(ylim = ylim)
  }
  if (facet_by_expt && "expt" %in% names(data)) {
    # facet by expt using the raw rate_df, recompute summary per expt
    sum_df_expt <- rate_df %>%
      group_by(expt, across(all_of(agg_keys)), elapsed_hour) %>%
      summarise(
        mean_rate = mean(rate, na.rm = TRUE),
        se_rate   = sd(rate, na.rm = TRUE) / sqrt(sum(!is.na(rate))),
        .groups = "drop"
      ) %>%
      mutate(ymin = mean_rate - se_rate,
             ymax = mean_rate + se_rate)

    p <- ggplot(sum_df_expt,
                aes(x = elapsed_hour, y = mean_rate,
                    color = receptor, linetype = factor(hormone))) +
      geom_ribbon(aes(ymin = ymin, ymax = ymax, fill = receptor,
                      group = interaction(expt, !!!syms(agg_keys))),
                  alpha = 0.20, color = NA) +
      geom_line(aes(group = interaction(expt, !!!syms(agg_keys))), linewidth = 0.7) +
      labs(
        x = "elapsed time (hours)",
        y = "Rate of change (cells/hour)",
        linetype = "hormone treatment"
      ) +
      theme_classic() +
      facet_wrap(~ expt) +
      scale_x_continuous(
        breaks = seq(0, max(sum_df_expt$elapsed_hour, na.rm = TRUE), by = 12),
        minor_breaks = seq(0, max(sum_df_expt$elapsed_hour, na.rm = TRUE), by = 6)
      )
    if (!is.null(ylim)) p <- p + coord_cartesian(ylim = ylim)
  }

  p
}

# Compute per-series rate of change of mean_count with respect to elapsed_hour
# method = "forward":  (y_{t+1} - y_t) / (t_{+1} - t_t), rate aligned to time t
# method = "central":  average of backward and forward slopes, aligned to time t
incucyte_rate_change <- function(data,
                                 group_keys = c("id", "receptor", "hormone", "cell_line"),
                                 method = c("forward", "central")) {
  method <- match.arg(method)
  keys <- intersect(group_keys, names(data))

  # Order within each series
  data <- data %>%
    arrange(across(all_of(c(keys, "elapsed_hour")))) %>%
    group_by(across(all_of(keys)))

  if (method == "forward") {
    out <- data %>%
      mutate(
        dt   = lead(elapsed_hour) - elapsed_hour,
        dy   = lead(mean_count)   - mean_count,
        rate = if_else(dt > 0, dy/dt, NA_real_)
      )
  } else { # central difference
    out <- data %>%
      mutate(
        dt_b = elapsed_hour - lag(elapsed_hour),
        dy_b = mean_count   - lag(mean_count),
        r_b  = if_else(dt_b > 0, dy_b/dt_b, NA_real_),

        dt_f = lead(elapsed_hour) - elapsed_hour,
        dy_f = lead(mean_count)   - mean_count,
        r_f  = if_else(dt_f > 0, dy_f/dt_f, NA_real_),

        rate = rowMeans(cbind(r_b, r_f), na.rm = TRUE)
      )
  }

  out %>%
    ungroup() %>%
    select(-any_of(c("dt","dy","dt_b","dy_b","r_b","dt_f","dy_f","r_f")))
}

incucyte_import_beta <- function(file_path) {
  # deps
  requireNamespace("readr", quietly = TRUE)
  requireNamespace("dplyr", quietly = TRUE)
  requireNamespace("tidyr", quietly = TRUE)
  requireNamespace("lubridate", quietly = TRUE)
  requireNamespace("stringr", quietly = TRUE)

  # ---------- helpers ----------
  safe_parse_number <- function(x) {
    if (is.numeric(x)) as.numeric(x) else suppressWarnings(readr::parse_number(as.character(x)))
  }
  safe_parse_datetime <- function(x) {
    if (inherits(x, "POSIXt")) return(x)
    x_chr <- as.character(x)
    dt <- suppressWarnings(lubridate::parse_date_time(
      x_chr,
      orders = c("mdY HMS", "mdY HM", "Ymd HMS", "Ymd HM",
                 "m/d/Y H:M:S", "m/d/Y H:M",
                 "Y-m-d H:M:S", "Y-m-d H:M",
                 "mdY IMS p", "m/d/Y I:M:S p", "Y-m-d I:M:S p"),
      tz = "UTC"
    ))
    if (all(is.na(dt))) dt <- suppressWarnings(readr::parse_datetime(x_chr))
    dt
  }

  # ---------- locate header row ----------
  lines <- readLines(file_path, warn = FALSE)
  hdr_idx <- which(grepl("\\bDate\\s*Time\\b", lines, ignore.case = TRUE))[1]
  if (is.na(hdr_idx)) stop("Could not find the header row containing 'Date Time'.")

  raw <- readr::read_tsv(
    file_path,
    skip = hdr_idx - 1,   # row with Date Time becomes header
    show_col_types = FALSE,
    progress = FALSE
  )

  nms <- names(raw)

  # ---------- identify datetime / elapsed ----------
  datetime_col <- nms[grepl("date", nms, ignore.case = TRUE) &
                        grepl("time", nms, ignore.case = TRUE)][1]
  if (is.na(datetime_col)) stop("No 'Date Time' column in header row.")

  elapsed_col  <- nms[grepl("^\\s*elapsed\\s*$", nms, ignore.case = TRUE)][1]
  other_cols   <- setdiff(nms, c(datetime_col, elapsed_col))

  # separate value vs SE columns
  is_se        <- grepl("\\(\\s*Std\\s*Err\\s*Img\\s*\\)$", other_cols, ignore.case = TRUE)
  cols_se      <- other_cols[is_se]
  cols_value   <- other_cols[!is_se]
  strip_se_suffix <- function(x) stringr::str_replace(x, "\\s*\\(\\s*Std\\s*Err\\s*Img\\s*\\)\\s*$", "")
  se_base_names <- strip_se_suffix(cols_se)

  # ---------- parse datetime & elapsed OUTSIDE mutate ----------
  dt_vec <- safe_parse_datetime(raw[[datetime_col]])

  if (!is.na(elapsed_col)) {
    el_raw <- raw[[elapsed_col]]
    el_vec <- safe_parse_number(el_raw)
    # unit heuristic by header text
    hdr <- tolower(elapsed_col)
    if (grepl("min", hdr))       el_vec <- el_vec / 60
    else if (grepl("sec|s\\b", hdr)) el_vec <- el_vec / 3600
  } else {
    el_vec <- if (all(!is.na(dt_vec))) {
      as.numeric(difftime(dt_vec, dt_vec[1], units = "hours"))
    } else {
      rep(NA_real_, length(dt_vec))
    }
  }

  # build a working frame with normalized time columns
  work <- dplyr::bind_cols(
    dplyr::tibble(datetime = dt_vec, elapsed_hour = el_vec),
    raw[, other_cols, drop = FALSE]
  )

  # ---------- decide Group vs Well ----------
  looks_like_well <- function(v) length(v) > 0 && all(grepl("^[A-Za-z]\\d{1,3}$", v))
  pivot_as_wells  <- looks_like_well(cols_value)

  # common pivot helper
  pivot_with_optional_se <- function(df, value_cols, se_cols, key_name, value_name) {
    main_long <- df %>%
      dplyr::select(datetime, elapsed_hour, dplyr::all_of(value_cols)) %>%
      tidyr::pivot_longer(
        cols = dplyr::all_of(value_cols),
        names_to = key_name,
        values_to = value_name
      )

    if (length(se_cols) > 0) {
      se_renamed <- df %>% dplyr::select(dplyr::all_of(se_cols))
      names(se_renamed) <- strip_se_suffix(names(se_renamed))
      se_long <- dplyr::bind_cols(df[, c("datetime","elapsed_hour")], se_renamed) %>%
        tidyr::pivot_longer(
          cols = -c(datetime, elapsed_hour),
          names_to = key_name,
          values_to = "se_img"
        )
      main_long <- dplyr::left_join(main_long, se_long,
                                    by = c("datetime","elapsed_hour", key_name))
    } else {
      main_long$se_img <- NA_real_
    }

    main_long
  }

  if (pivot_as_wells) {
    tidy <- pivot_with_optional_se(
      df = work, value_cols = cols_value, se_cols = cols_se,
      key_name = "well", value_name = "value"
    ) %>%
      dplyr::mutate(
        row = substr(.data$well, 1, 1),
        column = suppressWarnings(as.integer(sub("^\\D+", "", .data$well)))
      ) %>%
      dplyr::arrange(datetime, .data$well)
  } else {
    tidy <- pivot_with_optional_se(
      df = work, value_cols = cols_value, se_cols = cols_se,
      key_name = "Group", value_name = "value"
    ) %>%
      dplyr::arrange(datetime, .data$Group)
  }

  tidy
}

incucyte_import <- function(file_path, plate_map = NULL, plate_map_path = NULL) {
  # deps
  requireNamespace("readr", quietly = TRUE)
  requireNamespace("dplyr", quietly = TRUE)
  requireNamespace("tidyr", quietly = TRUE)
  requireNamespace("lubridate", quietly = TRUE)
  requireNamespace("stringr", quietly = TRUE)

  # Find header line
  lines <- readLines(file_path)
  header_line <- which(grepl("^Date Time", lines))[1] - 1
  if (is.na(header_line)) stop("No 'Date Time' header found in the file.")

  raw_data <- readr::read_tsv(file_path, skip = header_line, show_col_types = FALSE)

  # Define standard 24-well plate layout
  well_ids <- unlist(lapply(LETTERS[1:4], function(r) paste0(r, 1:6)))
  colnames(raw_data)[1:26] <- c("datetime", "elapsed_hour", well_ids)
  raw_data <- raw_data[, 1:26]

  # Load plate map if path provided
  if (!is.null(plate_map_path)) {
    plate_map <- readr::read_csv(plate_map_path, show_col_types = FALSE)
  }

  # Metadata check and parsing
  if (!is.null(plate_map)) {
    expected_cols <- c("well", "cell_line", "hormone", "receptor", "passage", "expt")
    missing_cols <- setdiff(expected_cols, names(plate_map))
    if (length(missing_cols) > 0) stop("Missing metadata columns: ", paste(missing_cols, collapse = ", "))

    plate_map <- plate_map %>%
      dplyr::mutate(dplyr::across(dplyr::all_of(expected_cols), as.factor))

    # Well match warning
    unmatched <- setdiff(plate_map$well, well_ids)
    if (length(unmatched) > 0) {
      warning("The following wells are in the plate map but missing from the data: ",
              paste(unmatched, collapse = ", "))
    }
  }

  # Tidy reshape
  tidy_data <- raw_data %>%
    dplyr::mutate(datetime = lubridate::mdy_hms(datetime)) %>%
    tidyr::pivot_longer(
      cols = dplyr::all_of(well_ids),
      names_to = "well",
      values_to = "count"
    ) %>%
    dplyr::mutate(
      row = substr(well, 1, 1),
      column = as.integer(substr(well, 2, nchar(well)))
    )

  # Join metadata and print ASCII layout
  if (!is.null(plate_map)) {
    tidy_data <- dplyr::left_join(tidy_data, plate_map, by = "well")

    cat("\nPlate layout (hormone / receptor / passage / expt):\n\n")
    for (r in LETTERS[1:4]) {
      row_wells <- paste0(r, 1:6)
      for (field in c("hormone", "receptor", "passage", "expt")) {
        line <- sapply(row_wells, function(w) {
          val <- as.character(plate_map[[field]][plate_map$well == w])
          ifelse(length(val) == 0 || is.na(val), "  ", val)
        })
        cat(sprintf("%s: %s\n", r, paste(format(line, width = 8), collapse = "")))
      }
      cat("\n")
    }

    # ---- Order 'hormone' intelligently: by ligand (alphabetical), then dose (numeric) ----
    if ("hormone" %in% names(tidy_data)) {
      # Work on character labels to preserve original strings for levels
      h_chr <- as.character(tidy_data$hormone)

      # Extract ligand = last alphabetic token (e.g., "DHT", "E2")
      ligand <- stringr::str_extract(h_chr, "(?i)[A-Za-z]+\\s*$") %>% trimws()

      # Extract numeric dose anywhere in the string (first numeric occurrence)
      dose_num <- suppressWarnings(as.numeric(stringr::str_extract(h_chr, "[-+]?\\d*\\.?\\d+")))

      # Build unique level table with ordering keys
      level_df <- dplyr::tibble(
        hormone_label = unique(h_chr)
      ) %>%
        dplyr::mutate(
          ligand = stringr::str_extract(hormone_label, "(?i)[A-Za-z]+\\s*$") %>% trimws(),
          dose   = suppressWarnings(as.numeric(stringr::str_extract(hormone_label, "[-+]?\\d*\\.?\\d+")))
        ) %>%
        # If no numeric dose found, place after numeric within the ligand by using Inf
        dplyr::mutate(dose = ifelse(is.na(dose), Inf, dose)) %>%
        dplyr::arrange(ligand, dose)

      # Apply ordered factor
      tidy_data <- tidy_data %>%
        dplyr::mutate(hormone = factor(h_chr,
                                       levels = level_df$hormone_label,
                                       ordered = TRUE))
    }
  }

  return(tidy_data)
}


# Helper: deterministic hormone ordering (ligand alphabetical, dose ascending)
order_hormone <- function(x_chr) {
  stopifnot(is.character(x_chr))
  lvl_df <- tibble(hormone_label = unique(x_chr)) %>%
    mutate(
      ligand = str_extract(hormone_label, "(?i)[A-Za-z]+\\s*$") %>% trimws(),
      dose   = suppressWarnings(as.numeric(str_extract(hormone_label, "[-+]?\\d*\\.?\\d+"))),
      dose   = ifelse(is.na(dose), Inf, dose)
    ) %>%
    arrange(ligand, dose)
  factor(x_chr, levels = lvl_df$hormone_label, ordered = TRUE)
}

incucyte_collapse <- function(
    tidy_incucyte,
    group_cols = c("cell_line","hormone","receptor","expt","passage"),
    extra_group_cols = NULL,
    drop_cols = c("datetime","well","row","column")
) {
  # Drop only if present
  tidy_incucyte <- tidy_incucyte %>% dplyr::select(-tidyselect::any_of(drop_cols))

  # Build id when possible
  if (all(c("expt","passage") %in% names(tidy_incucyte))) {
    tidy_incucyte <- tidy_incucyte %>%
      dplyr::mutate(id = paste0(expt, "_", passage))
  }

  # Avoid ordered-factor bind issues later
  if ("hormone" %in% names(tidy_incucyte)) {
    tidy_incucyte <- tidy_incucyte %>%
      dplyr::mutate(hormone = as.character(hormone))
  }

  # Determine grouping columns present (always keep time and id if present)
  grp <- intersect(c(group_cols, extra_group_cols), names(tidy_incucyte))
  grp <- union(grp, "elapsed_hour")
  if ("id" %in% names(tidy_incucyte)) grp <- union(grp, "id")

  tidy_incucyte %>%
    dplyr::group_by(dplyr::across(dplyr::all_of(grp))) %>%
    dplyr::summarise(
      dplyr::across(
        where(is.numeric),
        list(mean = ~ mean(.x, na.rm = TRUE),
             median = ~ median(.x, na.rm = TRUE)),
        .names = "{.fn}_{.col}"
      ),
      .groups = "drop"
    )
}

# Works with the new incucyte_collapse() that summarises ALL numeric columns.
incucyte_merge <- function(
    tidy_list,
    group_cols = c("cell_line","hormone","receptor","expt","passage"),
    extra_group_cols = NULL,
    order_summaries = TRUE
) {
  # 1) Collapse each tidy table, then row-bind
  out <- purrr::map_dfr(
    tidy_list,
    ~ incucyte_collapse(.x, group_cols = group_cols, extra_group_cols = extra_group_cols)
  )

  # 2) Restore ordered hormone factor if present
  if ("hormone" %in% names(out)) {
    out <- out %>% dplyr::mutate(hormone = order_hormone(hormone))
  }

  # 3) Factorize common metadata if present
  for (nm in c("receptor","cell_line","expt","passage","id")) {
    if (nm %in% names(out)) out[[nm]] <- factor(out[[nm]])
  }

  # 4) Optional, tidy column order: group/time first, then mean_* then median_*
  if (isTRUE(order_summaries)) {
    # grouping keys that may exist
    grp_keys <- intersect(
      unique(c(group_cols, extra_group_cols, "elapsed_hour", "id")),
      names(out)
    )

    mean_cols   <- sort(grep("^mean_",   names(out), value = TRUE))
    median_cols <- sort(grep("^median_", names(out), value = TRUE))

    # everything else (non-summary) after group keys
    non_summary_other <- setdiff(names(out), c(grp_keys, mean_cols, median_cols))

    new_order <- c(grp_keys, non_summary_other, mean_cols, median_cols)
    out <- dplyr::select(out, dplyr::all_of(new_order))
  }

  out
}
incucyte_plot_timelapse <- function(
    data,
    y_col = NULL,
    ylim = NULL,
    facet_by_expt = FALSE,
    error_ribbon = "mean_se"
) {
  # ---- y column selection ----
  if (is.null(y_col)) {
    y_candidates <- c("normalized_value", "mean_count", "count", "measure_value")
    y_col <- y_candidates[y_candidates %in% names(data)][1]
    if (length(y_col) == 0 || is.na(y_col)) {
      stop("No suitable y column found. Expected one of: ",
           paste(y_candidates, collapse = ", "), ".")
    }
  }

  # Label: keep your original default, but adapt for normalized
  y_lab <- if (y_col == "normalized_value") "normalized value" else "EGFP positive cells"

  x_max <- max(data$elapsed_hour, na.rm = TRUE)

  p <- data %>%
    ggplot2::ggplot(ggplot2::aes(
      x = elapsed_hour,
      y = .data[[y_col]],
      color = receptor,
      linetype = factor(hormone)
    )) +
    ggplot2::stat_summary(
      fun = mean,
      geom = "line",
      ggplot2::aes(group = interaction(receptor, hormone))
    ) +
    ggplot2::stat_summary(
      fun.data = error_ribbon,
      geom = "ribbon",
      ggplot2::aes(group = interaction(receptor, hormone), fill = receptor),
      alpha = 0.2,
      color = NA
    ) +
    ggplot2::scale_x_continuous(
      breaks = seq(0, x_max, by = 12),
      minor_breaks = seq(0, x_max, by = 6)
    ) +
    ggplot2::labs(
      x = "elapsed time (hours)",
      y = y_lab,
      linetype = "hormone treatment"
    ) +
    ggplot2::theme_classic()

  if (!is.null(ylim)) {
    p <- p + ggplot2::coord_cartesian(ylim = ylim)
  }

  if (facet_by_expt && "expt" %in% names(data)) {
    p <- p + ggplot2::facet_wrap(~ expt)
  }

  p
}


incucyte_filter_experiments <- function(tidy_incucyte, filter_expr, mode = "any") {
  .expr <- rlang::enquo(filter_expr)

  tidy_incucyte %>%
    dplyr::group_by(expt) %>%
    dplyr::filter({
      if (mode == "any") {
        any(!! .expr)
      } else if (mode == "none") {
        !any(!! .expr)
      } else {
        stop("Unknown mode: use 'any' or 'none'")
      }
    }) %>%
    dplyr::ungroup()
}

#' AUC over time for Incucyte data, with optional baseline correction
#'
#' @param tidy_incucyte Tibble containing at least elapsed_hour and a value column.
#' @param y_col         Column name (string) to integrate over. If NULL, auto-detects
#'                      in this order: "normalized_value", "mean_count", "count", "measure_value".
#' @return Tibble with auc_raw and auc_baseline_corrected per id,hormone,receptor,expt,passage.
incucyte_auc <- function(tidy_incucyte, y_col = NULL) {
  # auto-pick a sensible measurement column if not provided
  if (is.null(y_col)) {
    candidates <- c("normalized_value", "mean_count", "count", "measure_value")
    y_col <- candidates[candidates %in% names(tidy_incucyte)][1]
    if (is.na(y_col)) stop("No suitable y_col found; expected one of: ",
                           paste(candidates, collapse = ", "), ".")
  }
  if (!"elapsed_hour" %in% names(tidy_incucyte))
    stop("Column 'elapsed_hour' is required.")
  if (!y_col %in% names(tidy_incucyte))
    stop("Column '", y_col, "' not found in data.")

  # ensure id exists (matches your collapse/merge behavior)
  if (!"id" %in% names(tidy_incucyte) &&
      all(c("expt","passage") %in% names(tidy_incucyte))) {
    tidy_incucyte <- dplyr::mutate(tidy_incucyte, id = paste0(.data$expt, "_", .data$passage))
  }

  tidy_incucyte %>%
    dplyr::group_by(.data$id) %>%
    dplyr::arrange(.data$elapsed_hour, .by_group = TRUE) %>%
    dplyr::mutate(
      .y_val     = .data[[y_col]],
      # baseline at earliest timepoint per id (matches old which.min logic post-arrange)
      baseline   = dplyr::first(.y_val),
      .y_norm    = .y_val - baseline
    ) %>%
    dplyr::ungroup() %>%
    dplyr::group_by(.data$id, .data$hormone, .data$receptor, .data$expt, .data$passage) %>%
    dplyr::summarise(
      # drop rows with NA in x or y before integrating
      auc_raw = {
        idx <- stats::complete.cases(.data$elapsed_hour, .y_val)
        MESS::auc(.data$elapsed_hour[idx], .y_val[idx])
      },
      auc_baseline_corrected = {
        idx <- stats::complete.cases(.data$elapsed_hour, .y_norm)
        MESS::auc(.data$elapsed_hour[idx], .y_norm[idx])
      },
      .groups = "drop"
    )
}


incucyte_count_reps <- function(tidy_incucyte){
  tidy_incucyte %>%
    count(id, receptor, hormone) %>%
    count(receptor, hormone)
}


incucyte_prism_export <- function(tidy_incucyte,
                                  time_col = "elapsed_hour",
                                  value_col = "mean_count",
                                  group_cols = c("hormone", "receptor", "id"),
                                  file = "prism_export.csv",
                                  mode = c("auto", "time", "column"),
                                  replicate_col = "id") {
  mode <- match.arg(mode)
  stopifnot(is.data.frame(tidy_incucyte))

  # deps
  requireNamespace("dplyr", quietly = TRUE)
  requireNamespace("tidyr", quietly = TRUE)
  requireNamespace("readr", quietly = TRUE)
  requireNamespace("rlang", quietly = TRUE)

  dplyr <- asNamespace("dplyr")
  tidyr <- asNamespace("tidyr")
  readr <- asNamespace("readr")
  rlang <- asNamespace("rlang")

  # basic checks
  missing_groups <- setdiff(group_cols, names(tidy_incucyte))
  if (length(missing_groups)) {
    stop("The following group_cols are missing from data: ",
         paste(missing_groups, collapse = ", "))
  }
  if (!value_col %in% names(tidy_incucyte)) {
    stop("value_col '", value_col, "' not found in data.")
  }

  # coerce factors and arrange
  tidy_incucyte <- tidy_incucyte |>
    dplyr::mutate(dplyr::across(dplyr::all_of(group_cols), as.factor))

  has_time <- time_col %in% names(tidy_incucyte)

  # Auto-detect mode if requested
  if (mode == "auto") {
    if (has_time) {
      # more than one time per (group_cols) -> time mode
      n_per_group <- tidy_incucyte |>
        dplyr::count(dplyr::across(dplyr::all_of(group_cols)), .drop = FALSE)
      mode <- if (any(n_per_group$n > 1)) "time" else "column"
    } else {
      mode <- "column"
    }
  }

  if (mode == "time") {
    if (!has_time) {
      stop("Time mode requested but time_col '", time_col, "' is not in data.")
    }
    # Create label including ALL group_cols (so each id curve is its own column)
    tidy_incucyte <- tidy_incucyte |>
      dplyr::arrange(dplyr::across(dplyr::all_of(c(time_col, group_cols)))) |>
      dplyr::mutate(
        group_label = do.call(paste, c(dplyr::across(dplyr::all_of(group_cols)), sep = "_"))
      )

    prism_df <- tidy_incucyte |>
      dplyr::select(dplyr::all_of(time_col), group_label, dplyr::all_of(value_col)) |>
      tidyr::pivot_wider(names_from = group_label, values_from = dplyr::all_of(value_col)) |>
      dplyr::arrange(!!rlang::sym(time_col))

  } else {
    # COLUMN (AUC) MODE:
    # One value per replicate; columns are condition (group_cols minus replicate_col).
    if (!replicate_col %in% names(tidy_incucyte)) {
      stop("replicate_col '", replicate_col, "' not found in data for column mode.")
    }
    condition_cols <- setdiff(group_cols, replicate_col)
    if (length(condition_cols) == 0) {
      stop("column mode requires at least one condition column besides replicate_col.")
    }

    # Build condition label (exclude replicate id)
    tmp <- tidy_incucyte |>
      dplyr::mutate(
        condition_label = do.call(paste, c(dplyr::across(dplyr::all_of(condition_cols)), sep = "_"))
      ) |>
      # make a within-condition row index so replicates stack down rows
      dplyr::group_by(dplyr::across(dplyr::all_of(condition_cols))) |>
      dplyr::arrange(dplyr::across(dplyr::all_of(c(condition_cols, replicate_col))), .by_group = TRUE) |>
      dplyr::mutate(.row = dplyr::row_number()) |>
      dplyr::ungroup()

    prism_df <- tmp |>
      dplyr::select(.row, condition_label, dplyr::all_of(value_col)) |>
      tidyr::pivot_wider(names_from = condition_label, values_from = dplyr::all_of(value_col)) |>
      dplyr::arrange(.row) |>
      dplyr::select(-.row)
  }

  readr::write_csv(prism_df, file)
  message("Prism export saved to: ", file)
  return(prism_df)
}


save_ploty <- function(filename, plot, font = "Arial", font_size = 10, line_width = .5,
                       ncol = 1, nrow = 1, base_height = 3.71, base_asp = 1.618, base_width = NULL,
                       strip_text = FALSE){
  plot <- plot + theme(text = element_text(family = font, size = font_size, color = 'black'),
                       axis.text = element_text(family = font, size = font_size, color = 'black'),
                       legend.text = element_text(family = font, size = font_size, color = 'black'),
                       axis.ticks = element_line(size = line_width, color = "black"),
                       axis.line = element_line(size = line_width, color = "black"))
  if(strip_text){
    plot <- plot + theme(axis.text.x = element_blank(), plot.title = element_blank(),
                         axis.text.y = element_blank(), axis.title.x = element_blank(),
                         axis.title.y = element_blank(), legend.position = "none")
  }
  save_plot(filename = filename, plot = plot, ncol = ncol, nrow = nrow, base_height = base_height,
            base_asp = base_asp, base_width = base_width)
}



add_uterine_weights <- function(tidy_micro, weight_data, column_name = "Uterine_Weight") {

  # Ensure "Mouse" column exists
  if (!"Mouse" %in% colnames(tidy_micro)) {
    stop("The 'Mouse' column is missing in the input data.")
  }

  # Ensure weight_data is a named numeric vector
  if (!is.numeric(weight_data) || is.null(names(weight_data))) {
    stop("`weight_data` must be a named numeric vector with mouse IDs as names.")
  }

  # Normalize Mouse column to character
  tidy_micro <- tidy_micro %>%
    mutate(Mouse = as.character(Mouse))

  # Normalize weight_data names to character
  names(weight_data) <- as.character(names(weight_data))

  # Debug: Print the weight map
  print("Uterine Weight Mapping:")
  print(weight_data)

  # Add the weight column based on the map
  tidy_micro <- tidy_micro %>%
    mutate(!!sym(column_name) := weight_data[Mouse])

  # Warn if any mice are missing in the weight map
  missing_weights <- tidy_micro %>%
    filter(is.na(!!sym(column_name))) %>%
    pull(Mouse) %>%
    unique()

  if (length(missing_weights) > 0) {
    warning("The following mice are missing uterine weight data: ",
            paste(missing_weights, collapse = ", "))
  }

  return(tidy_micro)
}

#' Import CSV File and Extract Information from Filename
#'
#' This function imports a CSV file and extracts specific information from its filename,
#' which is then added as columns in the resulting data frame. It is specifically designed
#' to handle files with names in the format `"quant_mouse_X_Y.csv"`, where `X` represents the
#' Mouse number and `Y` represents the Channel name.
#'
#' @param file_path A character string specifying the path to the CSV file.
#' @return A data frame with columns representing data from the CSV file, as well as `Mouse`
#' (the extracted Mouse number as a factor) and `Channel` (the extracted Channel name as a factor).
#' @importFrom tools file_path_sans_ext
#' @importFrom readr read_csv cols col_factor col_double
#' @importFrom stringr str_match
#' @importFrom dplyr mutate rename
#' @details The filename is expected to follow a specific pattern (`"quant_mouse_X_Y.csv"`). If the
#' filename does not match this pattern, the function stops with an error. The function renames
#' the first column (`...1`) to `Object` for ease of reference.
#' @examples
#' # Assuming "quant_mouse_1_green.csv" is a valid CSV file in the working directory:
#' # data <- import_csv_with_filename_info("quant_mouse_1_green.csv")
#' @export
import_csv_with_filename_info <- function(file_path) {
  # --- 1. Parse filename for metadata ---
  file_name   <- tools::file_path_sans_ext(basename(file_path))
  patt_new    <- "quant_mouse_(\\d+)_allen_(\\d{2})_([RLX])_([A-Za-z]+)"
  patt_old    <- "quant_mouse_(\\d+)_([A-Za-z]+)"

  if (str_detect(file_name, patt_new)) {
    m   <- str_match(file_name, patt_new)
    mouse   <- m[2]
    allen   <- paste0("allen_", m[3])
    side    <- m[4]
    channel <- m[5]
  } else if (str_detect(file_name, patt_old)) {
    m   <- str_match(file_name, patt_old)
    mouse   <- m[2]
    allen   <- "allen_xx"
    side    <- "X"
    channel <- m[3]
  } else {
    stop("Filename '", file_name, "' does not match expected patterns.")
  }

  # --- 2. Read the CSV, let readr guess everything ---
  df <- read_csv(
    file_path,
    col_types = cols(.default = col_guess()),
    guess_max = 10000
  )

  # --- 3. Rename first column to Object if needed ---
  if ("...1" %in% names(df)) {
    df <- rename(df, Object = `...1`)
  } else if (!"Object" %in% names(df)) {
    stop("Expected a column named `...1` or `Object`.")
  }

  # --- 4. Drop Label if it exists ---
  if ("Label" %in% names(df)) {
    df <- select(df, -Label)
  }

  # --- 5. Ensure Zone, Region, Allen_Slice columns exist ---
  if (!"Zone" %in% names(df)) {
    df$Zone <- NA_character_
  }
  if (!"Region" %in% names(df)) {
    df$Region <- NA_character_
  }
  # If the CSV itself defines Allen_Slice, we overwrite with our parsed value.
  if ("Allen_Slice" %in% names(df)) {
    df$Allen_Slice <- NULL
  }

  # --- 6. Add metadata columns from filename ---
  df <- df %>%
    mutate(
      Mouse       = factor(mouse),
      Allen_Slice = factor(allen),
      Side        = factor(side),
      Channel     = factor(channel),
      Zone        = factor(Zone),
      Region      = factor(Region)
    )

  # --- 7. Re‐order: all factor columns first, then the rest ---
  factor_cols <- names(df)[vapply(df, is.factor, logical(1))]
  other_cols  <- setdiff(names(df), factor_cols)
  df <- df[ c(factor_cols, other_cols) ]

  return(df)
}


process_and_merge_csvs <- function(directory_path, normalization_stats = TRUE, robust_z_scaling = 1, join_keys = NULL) {

  # Step 1: List all CSV files in the directory
  red_csvs <- list.files(directory_path, pattern = "\\Red.csv$", full.names = TRUE)
  green_csvs <- list.files(directory_path, pattern = "\\Green.csv$", full.names = TRUE)
  # Check if no files found
  if (length(red_csvs) == 0) {
    stop("No CSV files found in the specified directory.")
  }
  if (!(length(red_csvs) == length(green_csvs))){
    stop("Unequal number of red and green csvs in the specified directory")
  }
  # Step 2: Import all CSVs
  red_tibbles <- purrr::map(red_csvs, import_csv_with_filename_info)
  green_tibbles <- purrr::map(green_csvs, import_csv_with_filename_info)

  # Step 4: Merge tibbles within each group
  merged_groups <- map2(red_tibbles, green_tibbles, merge_dataframes, join_keys = join_keys)

  # Step 5: Combine all groups into a single tibble
  combined_tibble <- bind_rows(merged_groups)

  # Step 6: Perform normalization if requested
  if (normalization_stats) {
    combined_tibble <- calculate_normalization_stats(combined_tibble, robust_z_scaling = robust_z_scaling)
  }

  return(combined_tibble)
}



#' Merge Two Data Frames by Mouse and Object Columns
#'
#' This function merges two data frames based on the 'Mouse' and 'Object' columns and renames columns
#' according to their respective channel suffixes.
#'
#' @param df1 The first data frame or tibble, expected to contain 'Mouse', 'Object', and 'Channel' columns.
#' @param df2 The second data frame or tibble, with the same expectations as df1.
#' @return A merged data frame with channel-specific column names to avoid conflicts.
#' @export
merge_dataframes <- function(df1, df2,
                             join_keys = NULL,
                             tol       = 2e-3) {
  # Default join keys
  if (is.null(join_keys)) {
    join_keys <- c("Mouse", "Object", "Area", "Zone", "Side", "Allen_Slice")
  }

  # Ensure each key exists
  for (key in join_keys) {
    if (!(key %in% names(df1))) {
      stop(sprintf("Column '%s' not found in df1.", key))
    }
    if (!(key %in% names(df2))) {
      stop(sprintf("Column '%s' not found in df2.", key))
    }
  }

  # Helper: check if a column is (or can be coerced to) numeric
  is_numeric_column <- function(x) {
    if (is.numeric(x)) return(TRUE)
    suppressWarnings({
      as_num <- as.numeric(as.character(x))
      return(!any(is.na(as_num) & !is.na(x)))
    })
  }

  # Row‐wise comparison with tolerance for numeric columns
  for (key in join_keys) {
    col1 <- df1[[key]]
    col2 <- df2[[key]]

    if (is_numeric_column(col1) && is_numeric_column(col2)) {
      num1 <- as.numeric(as.character(col1))
      num2 <- as.numeric(as.character(col2))
      diff_vec <- abs(num1 - num2)
      mismatch_idx <- which(
        is.na(num1) & !is.na(num2) |
          !is.na(num1) & is.na(num2) |
          (!is.na(diff_vec) & diff_vec > tol)
      )
    } else {
      mismatch_idx <- which(
        (is.na(col1) & !is.na(col2)) |
          (!is.na(col1) & is.na(col2)) |
          (!is.na(col1) & !is.na(col2) & col1 != col2)
      )
    }

    if (length(mismatch_idx) > 0) {
      first_row <- mismatch_idx[1]
      bad_mouse <- df1$Mouse[first_row]
      bad_slice <- df1$Allen_Slice[first_row]
      val1 <- df1[[key]][first_row]
      val2 <- df2[[key]][first_row]

      stop(
        paste0(
          "Mismatch in column '", key, "' at row ", first_row, ":\n",
          "  df1: Mouse = ", bad_mouse, ", Allen_Slice = ", bad_slice,
          ", ", key, " = '", val1, "'\n",
          "  df2: Mouse = ", bad_mouse, ", Allen_Slice = ", bad_slice,
          ", ", key, " = '", val2, "'\n",
          "  (Allowed tolerance for numeric keys: ", tol, ")"
        )
      )
    }
  }

  message("All join keys match within tolerance (tol=", tol, ").")

  # Perform the full join
  merged_df <- full_join(df1, df2, by = join_keys)

  # Rename duplicate columns with channel suffixes
  for (col in colnames(merged_df)) {
    if (grepl("\\.x$", col)) {
      base_col <- sub("\\.x$", "", col)
      if (!(base_col %in% join_keys)) {
        new_col <- paste0(base_col, "_", unique(df1$Channel))
        names(merged_df)[names(merged_df) == col] <- new_col
      } else {
        names(merged_df)[names(merged_df) == col] <- base_col
      }
    } else if (grepl("\\.y$", col)) {
      base_col <- sub("\\.y$", "", col)
      if (!(base_col %in% join_keys)) {
        new_col <- paste0(base_col, "_", unique(df2$Channel))
        names(merged_df)[names(merged_df) == col] <- new_col
      } else {
        names(merged_df)[names(merged_df) == col] <- base_col
      }
    }
  }

  # Drop any leftover channel columns using dplyr::select
  merged_df <- merged_df %>% dplyr::select(-dplyr::starts_with("Channel_"))

  return(merged_df)
}

#' Process and Merge All CSV Files Recursively in Directories
#'
#' This function finds all CSV files in a root directory and its subdirectories, processes each directory's
#' files, and merges them into a single data frame. Optionally, it incorporates metadata.
#'
#' @param root_directory A character string specifying the root directory to search for CSV files.
#' @param meta_data Optional; a data frame or tibble containing metadata (e.g., for joining on 'Mouse').
#' @param ... Additional arguments passed to internal functions.
#' @return A combined tibble with data from all directories and merged metadata (if provided).
#' @export
process_all_csvs_recursively <- function(root_directory, meta_data = NULL, ...) {
  # Find all CSV files in the directory and its subdirectories
  csv_files <- list.files(root_directory, pattern = "\\.csv$", full.names = TRUE, recursive = TRUE)

  # Group files by directory
  directories <- unique(dirname(csv_files))

  # Process CSV files within each directory and merge them
  list_of_dataframes <- map(directories, function(dir) {
    process_and_merge_csvs(dir)
  })

  # Combine all the processed dataframes into one
  combined_dataframe <- bind_rows(list_of_dataframes)

  # Modify the combined dataframe based on metadata
  if (!is.null(meta_data) && "Mouse" %in% names(combined_dataframe)) {
    combined_dataframe <- combined_dataframe %>%
      left_join(meta_data, by = "Mouse") %>%
      mutate(Group = if_else(is.na(new_value), "Error", new_value)) %>%
      select(-new_value)  # Optionally remove the temporary new value column
    combined_dataframe$Group <- as.factor(combined_dataframe$Group)
  }

  return(combined_dataframe)
}

#' Z-Score Standardization
#'
#' This function calculates the Z-score for a numeric vector by centering it at the mean and scaling by
#' the standard deviation.
#'
#' @param X A numeric vector for which the Z-score is calculated.
#' @return A numeric vector with Z-scores.
#' @export
znorm <- function(X){
  ret <- (X - mean(X, na.rm = T)) / sd(X, na.rm = T)
  return(ret)
}

#' Robust Z-Score Standardization Using Median Absolute Deviation
#'
#' This function calculates a robust Z-score for a numeric vector using the median and median absolute
#' deviation (MAD) to reduce the influence of outliers.
#'
#' @param X A numeric vector for which the robust Z-score is calculated.
#' @param robust_z_scaling Numeric; a scaling factor applied to the MAD (default is 1). Use
#' @return A numeric vector with robust Z-scores.
#' @export
robust_z_score <- function(X, robust_z_scaling = robust_z_scaling){
  ret <- .6745 * (X - median(X, na.rm = T)) / mad(X, constant = robust_z_scaling, na.rm = T)
  return(ret)
}

add_metadata_mouse <- function(tidy_micro, meta_data, column_name = "Group") {

  # Ensure "Mouse" column exists
  if (!"Mouse" %in% colnames(tidy_micro)) {
    stop("The 'Mouse' column is missing in the input data.")
  }

  # Ensure meta_data is a named list
  if (!is.list(meta_data) || is.null(names(meta_data))) {
    stop("The `meta_data` must be a named list where names are conditions,
         and values are vectors of Mouse identifiers.")
  }

  # Normalize Mouse column to character
  tidy_micro <- tidy_micro %>%
    mutate(Mouse = as.character(Mouse))

  # Normalize meta_data mouse identifiers to character
  meta_data <- lapply(meta_data, as.character)

  # Create a lookup table from the treatment map
  treatment_lookup <- unlist(lapply(names(meta_data), function(condition) {
    setNames(rep(condition, length(meta_data[[condition]])), meta_data[[condition]])
  }))

  # Debugging: Print the lookup table
  print("Treatment Lookup Table:")
  print(treatment_lookup)

  # Check if the lookup table is created correctly
  if (length(treatment_lookup) == 0) {
    stop("The meta data did not generate a valid lookup table. Check the input `meta_data`.")
  }

  # Add the specified column based on the treatment map
  tidy_micro <- tidy_micro %>%
    mutate(!!sym(column_name) := treatment_lookup[Mouse])  # Lookup directly
  tidy_micro[[column_name]] <- as.factor(tidy_micro[[column_name]])

  # Reorder: factor columns first
  tidy_micro <- tidy_micro %>%
    select(where(is.factor), everything())

  # Warn if any mice are missing in the treatment map
  missing_treatments <- tidy_micro %>%
    filter(is.na(!!sym(column_name))) %>%
    pull(Mouse) %>%
    unique()

  if (length(missing_treatments) > 0) {
    warning("The following mice are missing in the treatment map: ",
            paste(missing_treatments, collapse = ", "))
  }

  return(tidy_micro)
}


#' Mark Z-Score Outliers Based on Linear Model Prediction
#'
#' This function calculates predicted values based on a linear model (either robust or standard)
#' for given z-score types (standard or robust) and labels each observation as "Above" or "Below"
#' the predicted value. An offset can be applied to the predicted values.
#'
#' @param tidy_micro A data frame containing columns for z-score variables (`z_mean_green`, `z_mean_red`, etc.).
#' @param linear_model A character string specifying the type of linear model to use, either `"robust"` for robust linear model or `"standard"` for ordinary least squares. Default is `"robust"`.
#' @param fluor_data A character string specifying the type of fluorescence data to use for prediction, either `"robust_z_score"`, `"standard_z_score"`, `"raw_mean"`, or `"raw_median"`. Default is `"robust_z_score"`.
#' @param offset A numeric value to add to the predicted values. Default is `2`.
#' @return A data frame with an added column `above_predicted`, indicating if `z_mean_green` or `zrob_mean_green` is "Above" or "Below" the predicted value.
#' @importFrom dplyr group_by summarise ungroup left_join mutate if_else
#' @importFrom MASS rlm
#' @examples
#' # Assuming tidy_micro contains the necessary columns:
#' result <- mark_z_outliers(tidy_micro, linear_model = "robust", z_score = "standard", offset = 3)
#' @export
mark_z_outliers_dep <-  function(tidy_micro, linear_model = "robust", fluor_data = "robust_z_score", offset = 2) {
  if("intercept" %in% colnames(tidy_micro)){tidy_micro$intercept <- NULL}
  if("slope" %in% colnames(tidy_micro)){tidy_micro$slope <- NULL}
  if (linear_model == "robust") {
    if (fluor_data == "standard_z_score") {
      slope_intercept <- tidy_micro %>%
        group_by(Mouse) %>%
        summarise(
          intercept = coef(rlm(z_mean_green ~ z_mean_red, data = .))[1],
          slope = coef(rlm(z_mean_green ~ z_mean_red, data = .))[2]
        ) %>%
        ungroup()

      ret <- tidy_micro %>%
        left_join(slope_intercept, by = "Mouse") %>%
        mutate(
          predicted_z_mean_green = intercept + slope * z_mean_red + offset,
          above_predicted = if_else(z_mean_green > predicted_z_mean_green, "Above", "Below"),
          green_delta = (z_mean_green - predicted_z_mean_green) + offset
        )
      ret$predicted_z_mean_green <- NULL

    } else if (fluor_data == "robust_z_score") {
      slope_intercept <- tidy_micro %>%
        group_by(Mouse) %>%
        summarise(
          intercept = coef(rlm(zrob_mean_green ~ zrob_mean_red, data = .))[1],
          slope = coef(rlm(zrob_mean_green ~ zrob_mean_red, data = .))[2]
        ) %>%
        ungroup()

      ret <- tidy_micro %>%
        left_join(slope_intercept, by = "Mouse") %>%
        mutate(
          predicted_zrob_mean_green = intercept + slope * zrob_mean_red + offset,
          above_predicted = if_else(zrob_mean_green > predicted_zrob_mean_green, "Above", "Below"),
          green_delta = (zrob_mean_green - predicted_zrob_mean_green) + offset
        )
      ret$predicted_zrob_mean_green <- NULL

    } else {
      stop("Unknown z_score type")
    }

  } else if (linear_model == "standard") {
    if (fluor_data == "standard_z_score") {
      slope_intercept <- tidy_micro %>%
        group_by(Mouse) %>%
        summarise(
          intercept = coef(lm(z_mean_green ~ z_mean_red, data = .))[1],
          slope = coef(lm(z_mean_green ~ z_mean_red, data = .))[2]
        ) %>%
        ungroup()

      ret <- tidy_micro %>%
        left_join(slope_intercept, by = "Mouse") %>%
        mutate(
          predicted_z_mean_green = intercept + slope * z_mean_red + offset,
          above_predicted = if_else(z_mean_green > predicted_z_mean_green, "Above", "Below"),
          green_delta = (z_mean_green - predicted_z_mean_green) + offset
        )
      ret$predicted_z_mean_green <- NULL

    } else if (fluor_data == "robust_z_score") {
      slope_intercept <- tidy_micro %>%
        group_by(Mouse) %>%
        summarise(
          intercept = coef(lm(zrob_mean_green ~ zrob_mean_red, data = .))[1],
          slope = coef(lm(zrob_mean_green ~ zrob_mean_red, data = .))[2]
        ) %>%
        ungroup()

      ret <- tidy_micro %>%
        left_join(slope_intercept, by = "Mouse") %>%
        mutate(
          predicted_zrob_mean_green = intercept + slope * zrob_mean_red + offset,
          above_predicted = if_else(zrob_mean_green > predicted_zrob_mean_green, "Above", "Below"),
          green_delta = (zrob_mean_green - predicted_zrob_mean_green) + offset
        )
      ret$predicted_zrob_mean_green <- NULL

    } else {
      stop("Unknown z_score type")
    }

  } else {
    stop("Unknown model type")
  }

  return(ret)
}


#' Calculate Normalization Statistics
#'
#' This function adds standardized scores (Z-scores) and robust Z-scores to the data based on mean, median,
#' and integrated density values for green and red channels.
#'
#' @param tidy_micro A data frame or tibble containing columns for Mean_green, Mean_red, IntDen_green, IntDen_red,
#' Median_green, and Median_red, along with a 'Mouse' column for grouping.
#' @param robust_z_scaling Numeric; a scaling factor for robust Z-score calculation (default is 1).
#' @return A tibble with added columns for Z-scores and robust Z-scores.
#' @export
calculate_normalization_stats <- function(tidy_micro, robust_z_scaling = 1) {
  tidy_micro <- tidy_micro %>%
    group_by(Mouse) %>%
    mutate(
      z_mean_green = if ("Mean_Green" %in% names(.)) znorm(Mean_Green) else NULL,
      z_mean_red = if ("Mean_Red" %in% names(.)) znorm(Mean_Red) else NULL,
      z_int_green = if ("IntDen_Green" %in% names(.)) znorm(IntDen_Green) else NULL,
      z_int_red = if ("IntDen_Red" %in% names(.)) znorm(IntDen_Red) else NULL,
      z_median_green = if ("Median_Green" %in% names(.)) znorm(Median_Green) else NULL,
      z_median_red = if ("Median_Red" %in% names(.)) znorm(Median_Red) else NULL,

      zrob_mean_green = if ("Mean_Green" %in% names(.)) robust_z_score(Mean_Green, robust_z_scaling = robust_z_scaling) else NULL,
      zrob_mean_red = if ("Mean_Red" %in% names(.)) robust_z_score(Mean_Red, robust_z_scaling = robust_z_scaling) else NULL,
      zrob_int_green = if ("IntDen_Green" %in% names(.)) robust_z_score(IntDen_Green, robust_z_scaling = robust_z_scaling) else NULL,
      zrob_int_red = if ("IntDen_Red" %in% names(.)) robust_z_score(IntDen_Red, robust_z_scaling = robust_z_scaling) else NULL,
      zrob_median_green = if ("Median_Green" %in% names(.)) robust_z_score(Median_Green, robust_z_scaling = robust_z_scaling) else NULL,
      zrob_median_red = if ("Median_Red" %in% names(.)) robust_z_score(Median_Red, robust_z_scaling = robust_z_scaling) else NULL
    ) %>%
    ungroup()
  return(tidy_micro)
}



#' Mark Z-Score Outliers Based on Linear Model Prediction
#'
#' This function calculates predicted values based on a linear model (either robust or standard)
#' for given z-score types (standard or robust) and labels each observation as "Above" or "Below"
#' the predicted value. An offset can be applied to the predicted values.
#'
#' @param tidy_micro A data frame containing columns for z-score variables (`z_mean_green`, `z_mean_red`, etc.).
#' @param linear_model A character string specifying the type of linear model to use, either `"robust"` for robust linear model or `"standard"` for ordinary least squares. Default is `"robust"`.
#' @param fluor_data A character string specifying the type of fluorescence data to use for prediction, either `"robust_z_score"`, `"standard_z_score"`, `"raw_mean"`, or `"raw_median"`. Default is `"robust_z_score"`.
#' @return A data frame with an added column `above_predicted`, indicating if `z_mean_green` or `zrob_mean_green` is "Above" or "Below" the predicted value.
#' @importFrom dplyr group_by summarise ungroup left_join mutate if_else
#' @importFrom MASS rlm
#' @examples
#' # Assuming tidy_micro contains the necessary columns:
#' result <- mark_z_outliers(tidy_micro, linear_model = "robust", z_score = "standard", offset = 3)
#' @export
mark_lm_outliers <- function(tidy_micro, response_var, explanatory_var, linear_model = "standard", cutoff = 2, z_group = "Mouse") {
  # Build formula
  formula <- reformulate(explanatory_var, response = response_var)

  # Grouped modeling and marking
  ret <- tidy_micro %>%
    dplyr::group_by(Mouse) %>%
    dplyr::group_modify(~ {
      model <- if (linear_model == "robust") MASS::rlm(formula, data = .x) else lm(formula, data = .x)

      res <- residuals(model)
      res_scaled <- scale(res)[, 1]  # standardized residuals
      slope <- coef(model)[[explanatory_var]]  # Extract slope for the explanatory_var

      .x %>%
        mutate(
          rstudent = res_scaled,
          slope = slope,   # Add slope
          green_delta = rstudent
        )
    }) %>%
    dplyr::ungroup()

  # Z-score green_delta, both standard and robust versions
  ret <- ret %>%
    dplyr::group_by(across(all_of(z_group))) %>%
    dplyr::mutate(
      green_delta_z = scale(green_delta)[, 1],
      green_delta_robust_z = (green_delta - median(green_delta, na.rm = TRUE)) / mad(green_delta, constant = 1, na.rm = TRUE),
      above_predicted = if_else(green_delta_robust_z > cutoff, "Above", "Below")
    ) %>%
    dplyr::ungroup()

  return(ret)
}


mark_red_green_outliers <- function(tidy_micro, z_group = "Mouse") {

  # Z-score green_delta, both standard and robust versions
  ret <- tidy_micro %>%
    dplyr::group_by(across(all_of(z_group))) %>%
    dplyr::mutate(
      mean_green_z = scale(Mean_Green)[, 1],
      mean_green_robust_z = (Mean_Green - median(Mean_Green, na.rm = TRUE)) / mad(Mean_Green, constant = 1, na.rm = TRUE),
      mean_red_z = scale(Mean_Red)[, 1],
      mean_red_robust_z = (Mean_Red - median(Mean_Red, na.rm = TRUE)) / mad(Mean_Red, constant = 1, na.rm = TRUE)
    ) %>%
    dplyr::ungroup()

  return(ret)
}




#' Count Z-Score Outliers by Mouse and Group
#'
#' This function counts the number of observations labeled as "Above" and "Below" predicted values
#' for each `Mouse` and `Group`, based on the output from the `mark_z_outliers` function.
#'
#' @param tidy_micro A data frame with columns `Mouse`, `Group`, and `above_predicted`, indicating "Above" or "Below" for each observation.
#' @return A data frame summarizing the count of "Above" and "Below" observations for each `Mouse` and `Group`, as well as the total number of observations.
#' @importFrom dplyr group_by summarise ungroup
#' @examples
#' # Assuming result is the output from `mark_z_outliers()`:
#' summary_counts <- count_z_outliers(result)
#' @export
count_z_outliers <- function(tidy_micro) {
  ret <- tidy_micro %>%
    group_by(Mouse, Group) %>%
    summarise(
      count_above = sum(above_predicted == "Above", na.rm = TRUE),
      count_below = sum(above_predicted == "Below", na.rm = TRUE),
      total = n()
    ) %>%
    ungroup()
  return(ret)
}



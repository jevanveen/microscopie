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
  # Extract filename core
  file_name <- tools::file_path_sans_ext(basename(file_path))
  matches <- stringr::str_match(file_name, "quant_mouse_(\\d+)_([a-zA-Z]+)")

  # Verify match
  if (is.na(matches[2]) || is.na(matches[3])) {
    stop("Filename '", file_name, "' does not match expected pattern 'quant_mouse_<number>_<channel>'")
  }

  mouse <- factor(matches[2])
  channel <- factor(matches[3])

  # Read data
  data <- readr::read_csv(file_path, col_types = cols(`...1` = col_factor(), .default = col_double(), Zone = col_factor(), Label = col_character()))

  # Apply metadata
  data <- data %>%
    mutate(Mouse = mouse, Channel = channel)

  # Rename first column if needed
  if ("...1" %in% names(data)) {
    data <- data %>% rename(Object = `...1`)
  } else {
    stop("Expected column '...1' not found in data.")
  }

  # Drop 'Label' column if present
  if ("Label" %in% colnames(data)) {
    data$Label <- NULL
  }

  # Reorder: factor columns first
  factor_cols <- names(data)[sapply(data, is.factor)]
  other_cols  <- setdiff(names(data), factor_cols)
  data <- data[, c(factor_cols, other_cols)]

  return(data)
}




process_and_merge_csvs <- function(directory_path, normalization_stats = TRUE, robust_z_scaling = 1) {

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
  merged_groups <- map2(red_tibbles, green_tibbles, merge_dataframes)

  # Step 5: Combine all groups into a single tibble
  combined_tibble <- bind_rows(merged_groups)

  # Step 6: Perform normalization if requested
  if (normalization_stats) {
    combined_tibble <- calculate_normalization_stats(combined_tibble, robust_z_scaling = robust_z_scaling)
  }

  return(combined_tibble)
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


#' Merge Two Data Frames by Mouse and Object Columns
#'
#' This function merges two data frames based on the 'Mouse' and 'Object' columns and renames columns
#' according to their respective channel suffixes.
#'
#' @param df1 The first data frame or tibble, expected to contain 'Mouse', 'Object', and 'Channel' columns.
#' @param df2 The second data frame or tibble, with the same expectations as df1.
#' @return A merged data frame with channel-specific column names to avoid conflicts.
#' @export
merge_dataframes <- function(df1, df2) {
  # Perform a full join on 'Mouse' and 'Object'
  if (!(identical(df1$Mouse, df2$Mouse) &&
        identical(df1$Area, df2$Area) &&
        identical(df1$Object, df2$Object))){ stop("red and green objects do not match size or mouse number")} else
          print("All objects match in size, mouse, and number")

  merged_df <- full_join(df1, df2, by = c("Mouse", "Object", "Area", "Zone"))

  # Ensure unique column names by appending channel suffixes
  for (col in colnames(merged_df)) {
    if (grepl("\\.x$", col)) {
      # Rename columns from df1 with the channel suffix
      new_col <- sub("\\.x$", paste0("_", unique(df1$Channel)), col)
      names(merged_df)[names(merged_df) == col] <- new_col
    } else if (grepl("\\.y$", col)) {
      # Rename columns from df2 with the channel suffix
      new_col <- sub("\\.y$", paste0("_", unique(df2$Channel)), col)
      names(merged_df)[names(merged_df) == col] <- new_col
    }
  }
  merged_df <- merged_df %>%
    select(-Channel_Red, -Channel_Green)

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



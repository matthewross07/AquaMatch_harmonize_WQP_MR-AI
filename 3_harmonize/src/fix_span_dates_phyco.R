#' @title Recover true observation dates for multi-day phycocyanin span records
#'
#' @description
#' Identifies WQP records submitted under a seasonal or deployment start date
#' where `ActivityStartTime.Time` is `NA` and either:
#' 1. `ActivityEndDate` is present and differs from `ActivityStartDate`, or
#' 2. `ActivityEndDate` is missing but the same `ActivityIdentifier` contains
#'    multiple distinct `AnalysisStartDate` values.
#'
#' For every organization, if `AnalysisStartDate` is present and falls within
#' the activity window (`[ActivityStartDate, ActivityEndDate]` when `ActivityEndDate`
#' is present, or `>= ActivityStartDate` when `ActivityEndDate` is `NA`),
#' `ActivityStartDate` (and `ActivityEndDate` when present) is updated to
#' `AnalysisStartDate` and `span_date_fix` is set to `"corrected"`. Otherwise,
#' `span_date_fix` is set to `"undated"` so downstream filtering can drop
#' unresolvable multi-day span rows. Non-span records receive `NA_character_`.
#'
#' @param dataset Data frame of formatted phycocyanin WQP records prior to
#'   `fill_date_time()` and `clean_wqp_data()`.
#'
#' @returns
#' The input data frame with updated `ActivityStartDate`/`ActivityEndDate` and
#' a character column `span_date_fix` (`"corrected"`, `"undated"`, or `NA`).
#'
fix_span_dates_phyco <- function(dataset) {
  dataset %>%
    group_by(OrganizationIdentifier, ActivityIdentifier) %>%
    mutate(
      .n_anal_dates = n_distinct(AnalysisStartDate[!is.na(AnalysisStartDate)])
    ) %>%
    ungroup() %>%
    mutate(
      .sd = suppressWarnings(as.Date(ActivityStartDate)),
      .ed = suppressWarnings(as.Date(ActivityEndDate)),
      .ad = suppressWarnings(as.Date(AnalysisStartDate)),
      .is_explicit_span = is.na(ActivityStartTime.Time) &
        !is.na(.ed) & !is.na(.sd) & .ed != .sd,
      .is_implicit_span = is.na(ActivityStartTime.Time) &
        is.na(.ed) & !is.na(.sd) & .n_anal_dates > 1,
      span_date_fix = case_when(
        .is_explicit_span & !is.na(.ad) & .ad >= .sd & .ad <= .ed ~ "corrected",
        .is_explicit_span ~ "undated",
        .is_implicit_span & !is.na(.ad) & .ad >= .sd ~ "corrected",
        .is_implicit_span ~ "undated",
        .default = NA_character_
      ),
      ActivityStartDate = if_else(
        span_date_fix %in% "corrected",
        AnalysisStartDate,
        ActivityStartDate
      ),
      ActivityEndDate = if_else(
        span_date_fix %in% "corrected" & .is_explicit_span,
        AnalysisStartDate,
        ActivityEndDate
      )
    ) %>%
    select(-.n_anal_dates, -.sd, -.ed, -.ad, -.is_explicit_span, -.is_implicit_span)
}

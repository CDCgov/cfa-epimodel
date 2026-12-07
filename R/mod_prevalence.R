#' @title Module for prevalence tracking
#'
#' @description Bespoke module for tracking STI prevalence by sex, age, and race groups. "Type" argument
#' unused per EpiModel convention for user-defined prevalence modules. Function tracks prevalence among
#' "s", "e", "i", and optionally "r" compartments, depending on "rec_state" parameter.
#' Note: "groups" and "epi.by" default EpiModel functionality not included in this module, changing those parameters
#' in param.net will not affect this module.
#'
#' @inheritParams vitals
#'
#' @export
sti_prevalence <- function(dat, at) {
  active <- get_attr(dat, "active")
  attr_list <- get_attr_list(dat)

  # Filter attr list to active nodes
  l <- lapply(seq_along(attr_list), function(x) attr_list[[x]][active == 1])
  names(l) <- names(attr_list)
  l$active <- l$inf_time <- NULL
  status <- l$status

  # Additional attributes for stratification
  # NOTE: "groups" and "epi.by" EpiModel functionality removed in favor of bespoke tracking
  female <- l$female
  age <- floor(l$age)
  race <- l$race
  age_group_epi <- l$age_group_epi
  race_groups <- get_param(dat, 'entry_race_values')
  age_group_epi_labels <- get_param(dat, "age_group_epi_labels")
  age_group <- dplyr::case_when(
    age_group_epi == 1 ~ age_group_epi_labels[1],
    age_group_epi == 2 ~ age_group_epi_labels[2],
    age_group_epi == 3 ~ age_group_epi_labels[3],
    age_group_epi == 4 ~ age_group_epi_labels[4],
    TRUE ~ NA_character_
  )

  # Always track s and i compartments
  dat <- set_epi(dat, "s.num", at, sum(status == "s"))
  dat <- set_epi(dat, "e.num", at, sum(status == "e"))
  dat <- set_epi(dat, "i.num", at, sum(status == "i"))
  for (f in unique(female)) {
    for (a in age_group_epi_labels) {
      for (r in race_groups) {
        n_ids_s <- sum(female == f & age_group == a & race == r & status == "s")
        n_ids_e <- sum(female == f & age_group == a & race == r & status == "e")
        n_ids_i <- sum(female == f & age_group == a & race == r & status == "i")
        dat <- set_epi(dat, paste("s.num", f, a, r, sep = "."), at, n_ids_s)
        dat <- set_epi(dat, paste("e.num", f, a, r, sep = "."), at, n_ids_e)
        dat <- set_epi(dat, paste("i.num", f, a, r, sep = "."), at, n_ids_i)
      }
    }
  }

  # Add r compartment tracking if R is rec state
  rec_state <- get_param(dat, "rec_state")
  if (rec_state == "r") {
    dat <- set_epi(dat, "r.num", at, sum(status == "r"))
    for (f in unique(female)) {
      for (a in age_group_epi_labels) {
        for (r in race_groups) {
          n_ids_r <- sum(
            female == f & age_group == a & race == r & status == "r"
          )
          dat <- set_epi(dat, paste("r.num", f, a, r, sep = "."), at, n_ids_r)
        }
      }
    }
  }

  # Pop size tracking always on
  dat <- set_epi(dat, "num", at, length(status))
  for (f in unique(female)) {
    for (a in age_group_epi_labels) {
      for (r in race_groups) {
        n_ids <- sum(female == f & age_group == a & race == r)
        dat <- set_epi(dat, paste("num", f, a, r, sep = "."), at, n_ids)
      }
    }
  }

  # Loss to follow up
  ltfu <- l$ltfu
  dat <- set_epi(dat, "ltfu.num", at, sum(ltfu == 1, na.rm = TRUE))

  # AMR
  amr_m <- l$amr_m
  amr_q <- l$amr_q
  dat <- set_epi(dat, "amr_m.num", at, sum(amr_m == 1, na.rm = TRUE))
  dat <- set_epi(dat, "amr_q.num", at, sum(amr_q == 1, na.rm = TRUE))

  return(dat)
}

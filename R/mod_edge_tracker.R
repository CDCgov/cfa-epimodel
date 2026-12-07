#' @title Track Number of Relationships in Each Network
#'
#' @description This module tracks the number of edges in each network at each
#' time step, storing the counts in the epidemiological summary statistics list.
#'
#' @inheritParams vitals
#' @importFrom EpiModel set_epi
#'
#' @export

track_edges <- function(dat, at) {
  # Loop through edgeslists for each network and set summary stat
  for (i in seq_along(dat$run$el)) {
    dat <- set_epi(dat, paste0("edges_net_", i), at, nrow(dat$run$el[[i]]))
  }

  # Track main / casual network degree by age/race
  active <- get_attr(dat, "active")
  attr_list <- get_attr_list(dat)
  l <- lapply(seq_along(attr_list), function(x) attr_list[[x]][active == 1])
  names(l) <- names(attr_list)
  l$active <- l$inf_time <- NULL
  deg_net_1 <- l$deg_main
  deg_net_2 <- l$deg_casual
  age <- floor(l$age)
  race <- l$race
  for (a in unique(age)) {
    for (r in unique(race)) {
      count <- sum(age == a & race == r)
      d1 <- sum(deg_net_1[age == a & race == r]) / count
      d2 <- sum(deg_net_2[age == a & race == r]) / count
      dat <- set_epi(
        dat,
        paste0("mean_degree_net_1_age_", a, "_race_", r),
        at,
        d1
      )
      dat <- set_epi(
        dat,
        paste0("mean_degree_net_2_age_", a, "_race_", r),
        at,
        d2
      )
    }
  }

  # Return dat object
  dat
}

#' @title Initialization Module
#'
#' @description Initialize networks, starting nodal attributes,
#' infection status,and other necessary components for STI
#' transmission models. Most of this module is adapted from
#' \code{EpiModel}'s \code{initialize.net} function, with bespoke
#' checks for required attributes and infection assignment (in future)
#'
#' @param x If \code{control$start == 1}, either a fitted network model object
#'        of class \code{netest} or a list of such objects. If
#'        \code{control$start > 1}, an object of class \code{netsim}. When
#'        multiple networks are used, the node sets (including network size
#'        and nodal attributes) are assumed to be the same for all networks.
#' @param param An \code{EpiModel} object of class param.net.
#' @param init An \code{EpiModel} object of class init.net.
#' @param control An \code{EpiModel} object of class control.net.
#' @param s Simulation number, used for restarting dependent simulations.
#' @details When re-initializing a simulation, the \code{netsim} object passed
#'          to \code{initialize.net} must contain the elements \code{param},
#'          \code{nwparam}, \code{epi}, \code{coef.form}, and \code{num.nw}.
#'
#' @return A \code{netsim_dat} class main data object.
#'
#' @importFrom EpiModel create_dat_object init_nets get_attr_prop sim_nets_t1 summary_nets get_control padded_vector set_param
#'
#' @export

mod_initialize_mgen <- function(x, param, init, control, s) {
  if (control$start == 1) {
    dat <- create_dat_object(param, init, control)
    dat <- init_nets(dat, x)
    if (!is.null(dat$run$nwterms)) {
      dat$run$t1.tab <- get_attr_prop(dat, dat$run$nwterms)
    }
    dat <- sim_nets_t1(dat)
    dat <- summary_nets(dat, at = 1L)

    # THIS IS THE ONLY CUSTOM CODE IN THIS FUNCTION, ALL ELSE IS FROM EpiModel::initialize.net
    dat <- init_mgen_status(dat) # initialize infection status and related attributes for M. genitalium
    # END OF CUSTOM CODE

    dat <- do.call(control[["prevalence.FUN"]], list(dat, at = 1))
  } else if (control$start > 1) {
    required_names <- c("param", "nwparam", "epi", "run", "coef.form", "num.nw")
    missing_names <- setdiff(required_names, names(x))
    if (length(missing_names) > 0) {
      stop(
        "x is missing the following elements required for re-initialization: ",
        paste.and(missing_names),
        call. = FALSE
      )
    }
    s <- (s - 1) %% length(x$run) + 1
    dat <- create_dat_object(
      param = param,
      control = control,
      run = x$run[[s]]
    )
    missing_params <- setdiff(names(x$param), names(param))
    for (mp in missing_params) {
      dat <- set_param(dat, mp, x$param[[mp]])
    }
    dat$num.nw <- x$num.nw
    dat$nwparam <- x$nwparam
    for (network in seq_len(dat$num.nw)) {
      dat$nwparam[[network]]$coef.form <- x$coef.form[[s]][[network]]
    }
    dat$epi <- sapply(x$epi, function(var) var[s])
    names(dat$epi) <- names(x$epi)
    dat$stats <- lapply(x$stats, function(var) var[[s]])
    if (get_control(dat, "save.nwstats")) {
      nsteps <- get_control(dat, "nsteps")
      start <- get_control(dat, "start")
      dat$stats$nwstats <- lapply(
        dat$stats$nwstats,
        function(oldstats) padded_vector(list(oldstats), nsteps - start + 2L)
      )
    }
    if (is.data.frame(dat$stats$transmat)) {
      nsteps <- get_control(dat, "nsteps")
      dat$stats$transmat <- padded_vector(list(dat$stats$transmat), nsteps)
    }
  }

  # Return dat
  dat
}

#' @title Initialize Infection Status
#' @description Initialize infection status and related attributes for STI
#' transmission models. This function is called within \code{mod_initialize_mgen}
#' to set up the initial infection status of the population based on the number
#' of initial infections specified in the \code{init} object.
#' @param dat The main \code{dat} object containing network and epidemic information.
#' @return A modified \code{dat} object with initialized infections
#' @rdname mod_initialize_mgen
#' @importFrom EpiModel get_attr set_attr set_epi get_param get_control get_init
#' @export
init_mgen_status <- function(dat) {
  init_by_age_group_race <- get_init(dat, "init_by_age_group_race")
  num <- sum(get_attr(dat, "active") == 1)
  female <- get_attr(dat, "female")
  age <- floor(get_attr(dat, "age"))
  race <- get_attr(dat, "race")
  mean_inf_dur_f <- get_param(dat, "mean.infection.duration.f")
  mean_inf_dur_m <- get_param(dat, "mean.infection.duration.m")
  init.ltfu.prop <- get_param(dat, "init.ltfu.prop")
  mean_days_to_clinic_visit <- get_param(dat, "mean_days_to_clinic_visit")

  # Distribution of initial infections by demographic groups
  i_num <- 0
  vec_infs <- c()

  if (init_by_age_group_race) {
    race_groups <- get_param(dat, 'entry_race_values')
    epi_age_splits <- get_param(dat, "age_group_splits_epi")
    epi_age_labels <- get_param(dat, "age_group_epi_labels")

    # First, set age_group_epi for each individual
    age_group_epi <- cut(
      age,
      breaks = c(-Inf, epi_age_splits, Inf),
      labels = FALSE,
      right = FALSE
    )
    age_group_epi_labels <- dplyr::case_when(
      age_group_epi == 1 ~ epi_age_labels[1],
      age_group_epi == 2 ~ epi_age_labels[2],
      age_group_epi == 3 ~ epi_age_labels[3],
      age_group_epi == 4 ~ epi_age_labels[4],
      TRUE ~ NA_character_
    )

    if (anyNA(age_group_epi_labels)) {
      warning(
        "Some individuals could not be assigned to an age group based on epi_age_splits in init_mgen_status."
      )
    }

    # Loop over demographic groups to assign initial infections
    for (f in unique(female)) {
      for (a in unique(age_group_epi_labels)) {
        for (r in unique(race_groups)) {
          vec_ids <- which(female == f & age_group_epi_labels == a & race == r)
          n_ids <- length(vec_ids)
          if (n_ids > 0) {
            # Determine the number of initial infections for this demographic group
            prev <- get_param(dat, paste0("prev_", f, "_", a, "_", r))
            n_inf <- ceiling(n_ids * prev)
            vec_infs <- c(vec_infs, sample(vec_ids, n_inf, replace = FALSE))
            i_num <- length(vec_infs)
          }
        }
      }
    }
  } else {
    # If not initializing by age group and race, use overall initial infection number
    i_num <- get_init(dat, "i.num")
    vec_infs <- sample(
      which(get_attr(dat, "active") == 1),
      i_num,
      replace = FALSE
    )
    i_num <- length(vec_infs)
  }

  # Defaults
  status <- rep("s", num)
  inf_time <- sympt <- rec_time <- ei_time <- ltfu <- tx_return_day <- rep(
    NA,
    num
  )

  # Assign initial infections based on above sampling
  ids_inf <- vec_infs
  status[ids_inf] <- "i"
  inf_time[ids_inf] <- 1

  ## Assign Symptomatic status
  sympt_prob_f <- get_param(dat, "init_sympt_prob_f")
  sympt_prob_m <- get_param(dat, "init_sympt_prob_m")

  sympt_prob_vec <- ifelse(
    female[ids_inf] == 1,
    sympt_prob_f,
    sympt_prob_m
  )
  ids_sympt <- get_successful_ids_binom(ids_inf, sympt_prob_vec)
  ids_asympt <- setdiff(ids_inf, ids_sympt)
  sympt[ids_sympt] <- 1
  sympt[ids_asympt] <- 0

  # Set recovery time for infected nodes based on infection duration
  rec_time_vec <- ceiling(ifelse(
    female[ids_inf] == 1,
    rexp(i_num, rate = 1 / mean_inf_dur_f),
    rexp(i_num, rate = 1 / mean_inf_dur_m)
  ))

  rec_time[ids_inf] <- 1 + rec_time_vec

  # Set LTFU and expected return day for symptomatic infected nodes
  ids_ltfu <- get_successful_ids_binom(ids_sympt, init.ltfu.prop)
  ltfu[ids_ltfu] <- 1
  ids_returning_to_clinic <- setdiff(ids_sympt, ids_ltfu)

  time_to_clinic_vec <- ifelse(
    female[ids_returning_to_clinic] == 1,
    rexp(
      length(ids_returning_to_clinic),
      rate = 1 / mean_days_to_clinic_visit[2]
    ),
    rexp(
      length(ids_returning_to_clinic),
      rate = 1 / mean_days_to_clinic_visit[1]
    )
  )
  tx_return_day[ids_returning_to_clinic] <- 1 + ceiling(time_to_clinic_vec)

  # Set AMR attributes for initially infected nodes
  amr_m <- rep(NA, num)
  amr_q <- rep(NA, num)
  amr_m[ids_inf] <- 0
  amr_q[ids_inf] <- 0

  # Set attrs
  dat <- set_attr(dat, "status", status)
  dat <- set_attr(dat, "inf_time", inf_time)
  dat <- set_attr(dat, "sympt", sympt)
  dat <- set_attr(dat, "rec_time", rec_time)
  dat <- set_attr(dat, "ei_time", ei_time)
  # THESE WILL NEED TO Be assigned for infected nodes ONCE AMR STATUS INCLUDED IN INITIALIZATION
  # initialize resistance status attributes (0 = susceptible, 1 = resistant, NA = not infected)
  dat <- set_attr(dat, "amr_q", amr_q)
  dat <- set_attr(dat, "amr_m", amr_m)
  dat <- set_attr(dat, "tx_return_day", tx_return_day)
  dat <- set_attr(dat, "ltfu", ltfu)
  dat <- set_attr(dat, "curr_tx", rep(NA, num))
  dat <- set_attr(dat, "tx_end_day", rep(NA, num))
  dat <- set_attr(dat, "tx_success", rep(NA, num))
  dat <- set_attr(dat, "contact", rep(NA, num))

  # Optional, save dat object for testing
  saveout <- get_control(dat, "save_dat", override.null.error = TRUE)
  if (is.null(saveout)) {
    saveout <- FALSE
  }
  if (saveout) {
    folder_loc <- get_control(dat, 'save_dat_folder')
    saveRDS(
      dat,
      file.path(
        folder_loc,
        paste0("dat.rds")
      )
    )
  }

  # Return dat
  dat
}

#' @title Modules for vital dynamics
#'
#' @description Handles node aging, departure, and arrivals
#'
#' @param dat Main \code{netsim_dat} object containing a \code{networkDynamic}
#'        object and other initialization information passed from
#'        \code{\link{EpiModel::netsim}}.
#' @param at Current time step.
#'
#' @importFrom EpiModel get_attr set_attr set_epi get_param get_attr_list append_core_attr append_attr
#' @name vitals
#' @rdname vitals
#' @export
mod_aging_mgen <- function(dat, at) {
  # Calc Updated Age Attributes
  age <- get_attr(dat, "age")
  age_group <- get_attr(dat, "age_group")
  units <- get_param(dat, "units_per_year")

  if (at == 2) {
    # make sure ages are initialized with a random fraction of the year
    possible_range <- seq(0, 0.999, by = 1 / units)
    units_to_add <- sample(possible_range, length(age), replace = TRUE)
    age <- age + units_to_add
  }
  # Update age and age_group vectors
  age <- age + (1 / units)
  splits <- get_param(dat, "age_group_splits")
  splits_epi <- get_param(dat, "age_group_splits_epi")

  age_group <- cut(
    age,
    breaks = c(-Inf, splits, Inf),
    labels = FALSE,
    right = FALSE
  )

  age_group_epi <- cut(
    age,
    breaks = c(-Inf, splits_epi, Inf),
    labels = FALSE,
    right = FALSE
  )

  # Update Attributes
  dat <- set_attr(dat, "age", age)
  dat <- set_attr(dat, "age_group", age_group)
  dat <- set_attr(dat, "age_group_epi", age_group_epi)

  ## Summary statistics ##
  dat <- set_epi(dat, "meanAge", at, mean(age, na.rm = TRUE))

  # Return
  dat
}

# Departures Module ----------------------------------------------------
#' @rdname vitals
#' @export
mod_departures_mgen <- function(dat, at) {
  ## Attributes
  active <- get_attr(dat, "active")
  exitTime <- get_attr(dat, "exitTime")
  age <- get_attr(dat, "age")

  ## Parameters
  exit_age <- get_param(dat, "exit_age")

  ## if we had ASMR we would add that here

  ## Query alive but past simulation age range
  ## this setup a little odd make it easier to include ASMR later
  idsElig <- which(active == 1 & age >= exit_age)
  nElig <- length(idsElig)
  nDepts <- 0

  if (nElig > 0) {
    idsDept <- idsElig
    nDepts <- length(idsDept)
    ## Update nodal attributes
    active[idsDept] <- 0
    exitTime[idsDept] <- at
  }

  ## Reset attr
  dat <- set_attr(dat, "active", active)
  dat <- set_attr(dat, "exitTime", exitTime)

  ## Summary statistics
  dat <- set_epi(dat, "d.flow", at, nDepts)

  # Return
  dat
}


# Arrivals Module ----------------------------------------------------
#' @rdname vitals
#' @importFrom EpiModel get_attr set_attr get_param get_epi set_epi apportion_lr
#' @export
mod_arrivals_mgen <- function(dat, at) {
  ## Parameters
  n <- sum(get_attr(dat, "active") == 1)
  aType <- get_param(dat, "arrivalType")

  ## Demographic attributes for new arrivals
  female_values <- get_param(dat, "entry_female_values")
  female_probs <- get_param(dat, "entry_female_probs")
  race_values <- get_param(dat, "entry_race_values")
  race_probs <- get_param(dat, "entry_race_probs")
  entry_age <- get_param(dat, "entry_age")
  entry_age_group <- 1
  entry_age_group_epi <- 1
  entry_inf_probs_female <- NULL

  ## Set up for new arrivals
  nArrivals <- 0
  arrival_inf_ids <- NULL

  if (!aType %in% c("rate", "departures")) {
    stop("Arrival Type must be either 'rate' or 'departures'")
  }

  if (aType == "rate") {
    a_rate <- get_param(dat, "arrival.rate")

    ## Process
    nArrivalsExp <- n * a_rate
    nArrivals <- stats::rpois(1, nArrivalsExp)
  }

  if (aType == "departures") {
    nArrivals <- get_epi(dat, "d.flow", at)
  }

  if (nArrivals > 0) {
    ## Determine sex, race
    if (nArrivals <= 5) {
      ## for small nArrivals, sample individually
      ## 5 is arbitrary cutoff but seems to work well in testing
      arrival_sex <- sample(
        female_values,
        nArrivals,
        prob = female_probs,
        replace = TRUE
      )
      arrival_race <- sample(
        race_values,
        nArrivals,
        prob = race_probs,
        replace = TRUE
      )
    } else {
      ## use base EpiModel apportion_lr function if nArrivals > 5
      arrival_sex <- apportion_lr(
        nArrivals,
        female_values,
        female_probs
      )
      arrival_race <- apportion_lr(nArrivals, race_values, race_probs)
    }

    ## Record length of attr vectors before new arrivals
    l <- length(get_attr_list(dat)[[1]])

    ## Update attributes for new arrivals
    ### EpiModel default core attrs: active, entryTime, exitTime, unique_id
    dat <- append_core_attr(dat, at, nArrivals)

    ### Set all new nodes to susceptible status
    dat <- append_attr(dat, "status", "s", nArrivals)

    ### Required attrs for network formation: age, age_group, female, race, deg_main, deg_casual, deg_inst
    ### These cannot be NA or you'll throw an error during network resimulation
    dat <- append_attr(dat, "age", entry_age, nArrivals)
    dat <- append_attr(dat, "age_group", entry_age_group, nArrivals)
    dat <- append_attr(dat, "age_group_epi", entry_age_group_epi, nArrivals)
    dat <- append_attr(dat, "race", arrival_race, nArrivals)
    dat <- append_attr(dat, "female", arrival_sex, nArrivals)
    dat <- append_attr(dat, "deg_main", 0, nArrivals)
    dat <- append_attr(dat, "deg_casual", 0, nArrivals)
    dat <- append_attr(dat, "deg_inst", 0, nArrivals)

    # Assign all other attrs NA (e.g. inf_time, rec_time, sympt, etc)
    # Attrs that need assignment have length equal to l,
    # the length of attr vectors before new arrivals
    attr_list <- get_attr_list(dat)
    attr_names <- names(attr_list)
    for (attr_name in attr_names) {
      if (length(attr_list[[attr_name]]) == l) {
        dat <- append_attr(dat, attr_name, NA, nArrivals)
      }
    }

    ### Probability of infection status for new arrivals
    ### Get ids of newly arrived nodes

    if (get_init(dat, "init_by_age_group_race")) {
      epi_age_group_labels <- get_param(dat, "age_group_epi_labels")
      agegroup <- epi_age_group_labels[entry_age_group_epi]
      entry_inf_probs_male <- NULL
      entry_inf_probs_female <- NULL

      for (i in race_values) {
        entry_inf_probs_male <- c(
          entry_inf_probs_male,
          get_param(
            dat,
            paste0("prev_", female_values[1], "_", agegroup, "_", i)
          )
        )
        entry_inf_probs_female <- c(
          entry_inf_probs_female,
          get_param(
            dat,
            paste0("prev_", female_values[2], "_", agegroup, "_", i)
          )
        )
      }

      arrivalTimes <- get_attr(dat, "entrTime")
      ids_new_arrivals <- which(arrivalTimes == at)
      if (length(ids_new_arrivals) != nArrivals) {
        stop(paste0(
          "Mismatch between expected number of new arrivals and actual IDs at time ",
          at
        ))
      }
      arrival_inf_probs <- ifelse(
        arrival_sex == 1,
        entry_inf_probs_female[match(arrival_race, race_values)],
        entry_inf_probs_male[match(arrival_race, race_values)]
      )
      arrival_inf_ids <- ids_new_arrivals[
        stats::rbinom(nArrivals, 1, arrival_inf_probs) == 1
      ]
      if (length(arrival_inf_ids) > 0) {
        dat <- set_infection_attrs_mgen(dat, at, ids_new_e = arrival_inf_ids)
      }
    }

    # Check that all attr vectors are now same length by pulling attr_list
    # again and checking lengths
    attr_lengths <- lengths(get_attr_list(dat))
    if (length(unique(attr_lengths)) != 1) {
      stop(paste0(
        "Not all attr vectors are same length after new arrivals at time ",
        at
      ))
    }
  }

  ## Summary statistics
  dat <- set_epi(dat, "a.flow", at, nArrivals)
  dat <- set_epi(dat, "a.infs.flow", at, length(arrival_inf_ids))

  ## Return
  dat
}

# Load test netest fit object
fit <- readRDS(test_path("input", "test_nw.RDS"))
# Extract network for attribute checks below
nw <- fit$newnetwork

# Prep input functions
## 1 time step = 1 year, to speed aging processes
## Parameters
params <- EpiModel::param.net(
  vital_dynamics = TRUE,
  units_per_year = 1,
  exit_age = 50,
  entry_age = 15,
  entry_female_values = c(0, 1),
  entry_female_probs = c(0.5, 0.5),
  entry_race_values = c("A", "B"),
  entry_race_probs = c(0.6, 0.4),
  arrivalType = "departures",
  sympt.prob.m = 0.4,
  sympt.prob.f = 0.6,
  age_group_splits = c(19, 25, 30, 35, 40, 45), # for better network dynamics, youngest age group = 15-18
  age_group_splits_epi = c(20, 25, 30, 35, 40, 45) # for epi outcomes, use standard 5-year age groups
)

## Initial Conditions
inits <- EpiModel::init.net(i.num = 5, init_by_age_group_race = FALSE)

## Control Settings & Modules
controls_aging <- EpiModel::control.net(
  nsims = 1,
  nsteps = 10,
  aging.FUN = mod_aging_mgen,
  save.other = c("attr"),
  verbose = FALSE
)
controls_all_vitals <- EpiModel::control.net(
  nsims = 1,
  nsteps = 100, # longer time to allow for aging out and new arrivals
  #initialize.FUN = mod_initialize_mgen,
  arrivals.FUN = mod_arrivals_mgen,
  departures.FUN = mod_departures_mgen,
  aging.FUN = mod_aging_mgen,
  save.other = c("attr"),
  verbose = FALSE
)

test_that("mod_aging updates age and age_group correctly", {
  # Run simulation with only aging module
  sim <- suppressMessages(EpiModel::netsim(fit, params, inits, controls_aging))

  # Test age and age_group attributes at end of simulation
  sim_age <- sim$attr$sim1$age
  sim_age_group <- sim$attr$sim1$age_group

  ## compare to expected values
  ## age should increase at 1 / units_per_year per time step
  ## but first time step is at time 0, so only nsteps - 1 increments
  age_compare <- nw %v%
    "age" +
    ((1 / sim$param$units_per_year) * (sim$control$nsteps - 1))
  age_group_compare <- dplyr::case_when(
    age_compare >= 45 ~ 7,
    age_compare < 45 & age_compare >= 40 ~ 6,
    age_compare < 40 & age_compare >= 35 ~ 5,
    age_compare < 35 & age_compare >= 30 ~ 4,
    age_compare < 30 & age_compare >= 25 ~ 3,
    age_compare < 25 & age_compare >= 19 ~ 2,
    age_compare < 19 ~ 1
  )

  expect_equal(sim_age_group, age_group_compare)
  expect_equal(sim_age, age_compare)
})

test_that("vital dynamics and arrival attr assignment working", {
  # Run simulation with all vital dynamics modules
  sim <- suppressMessages(EpiModel::netsim(
    fit,
    params,
    inits,
    controls_all_vitals
  ))

  ## First check that there are some arrivals and departures
  total_arrivals <- sum(sim$epi$a.flow$sim1, na.rm = TRUE)
  total_departures <- sum(sim$epi$d.flow$sim1, na.rm = TRUE)
  expect_gt(total_arrivals, 0)
  expect_gt(total_departures, 0)

  ## Test that total arrivals equal total departures when
  ## arrivalType is "departures"
  ## and pop size remains the same over time
  expect_equal(total_arrivals, total_departures)
  ## "num" is the total active population size at each time step
  ## regardless of whether or not departed nodes are removed
  ## from tracking & networks
  pop_sizes <- sim$epi$num$sim1
  expect_true(all(pop_sizes == pop_sizes[1]))

  # get indices of arrivals
  arrivals_indices <- which(
    sim$attr$sim1$entrTime > 1 & sim$attr$sim1$active == 1
  )

  ## Test that ages of arrivals are within expected range
  arrivals_duration <- sim$control$nsteps - (which(sim$epi$a.flow$sim1 > 0)[1])
  expected_age_range <-
    sim$param$entry_age:(sim$param$entry_age +
      (arrivals_duration / sim$param$units_per_year))

  arrivals_ages <- sim$attr$sim1$age[arrivals_indices]

  expect_true(all(arrivals_ages %in% expected_age_range))

  ## test that race apportionment for new arrivals matches
  ## specified probabilities
  n_arrivals <- length(arrivals_indices)
  arrivals_races <- sim$attr$sim1$race[arrivals_indices]
  arrivals_races_props <- table(arrivals_races) / n_arrivals

  # expect all races to be represented within some tolerance
  ## Note: with small sample sizes and many categories, this test may fail by chance.
  ## May need to increase size of network and/or nsteps if that occurs frequently.
  tolerance <- 0.2
  for (i in seq_along(sim$param$entry_race_values)) {
    race <- sim$param$entry_race_values[i]
    expected_prop <- sim$param$entry_race_probs[i]
    expect_true(race %in% names(arrivals_races_props))
    expect_equal(
      arrivals_races_props[[race]],
      expected_prop,
      tolerance = tolerance
    )
  }

  ## Test that sex assignment for new arrivals matches specified probability
  ## Assumes female attr is binary 0/1
  arrivals_sex <- sim$attr$sim1$female[arrivals_indices]
  arrivals_sex_props <- table(arrivals_sex) / n_arrivals
  expected_sex_prop <- sim$param$entry_female_probs

  for (i in seq_along(sim$param$entry_female_values)) {
    expect_equal(
      arrivals_sex_props[[i]],
      expected_sex_prop[i],
      tolerance = tolerance
    )
  }
})

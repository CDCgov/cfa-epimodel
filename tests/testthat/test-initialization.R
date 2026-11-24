# Load common objects
fit <- readRDS(test_path("input", "test_nw.RDS"))
params <- EpiModel::param.net(
  units_per_year = 1,
  exit_age = 50,
  entry_age = 15,
  entry_female_values = c(0, 1),
  entry_female_probs = c(0.5, 0.5),
  entry_race_values = c("A", "B"),
  entry_race_probs = c(0.6, 0.4),
  age_group_splits = c(19, 25, 30, 35, 40, 45), # for better network dynamics, youngest age group = 15-18
  age_group_splits_epi = c(20, 30, 40), # for epi outcomes, use standard 5-year age groups
  age_group_epi_labels = c("1419", "2029", "3039", "4049"),
  sympt.prob.m = 0.4,
  sympt.prob.f = 0.6,
  mean_incubation_period = 14,
  mean_infection_duration_m = 143,
  mean_infection_duration_f = 117,
  rec_state = "s",
  mean_days_to_clinic_visit = 7,
  prev_0_1419_A = 1,
  prev_0_1419_B = 1,
  prev_1_1419_A = 1,
  prev_1_1419_B = 1,
  prev_0_2029_A = 1,
  prev_0_2029_B = 1,
  prev_1_2029_A = 1,
  prev_1_2029_B = 1,
  prev_0_3039_A = 1,
  prev_0_3039_B = 1,
  prev_1_3039_A = 1,
  prev_1_3039_B = 1,
  prev_0_4049_A = 1,
  prev_0_4049_B = 1,
  prev_1_4049_A = 1,
  prev_1_4049_B = 1
)
controls <- EpiModel::control.net(
  nsims = 1,
  nsteps = 1,
  initialize.FUN = mod_initialize_mgen,
  save.other = c("attr"),
  verbose = FALSE
)

test_that("Nodes are initialized with infection and relevant attributes", {
  inits <- EpiModel::init.net(init_by_age_group_race = TRUE)

  sim <- suppressMessages(netsim(
    fit,
    param = params,
    init = inits,
    control = controls
  ))

  # in this sim, all nodes are expected to be initialized as infected ("i")
  expect_true(all(sim$attr$sim1$status == "i"))

  # also test that relevant attributes are present
  expect_true(all(
    c("age", "age_group", "female", "race") %in% names(sim$attr$sim1)
  ))

  # test that infection-related attributes not NA
  inf_attrs <- c("rec_time", "sympt", "amr_m", "amr_q", "inf_time")
  expect_true(!anyNA(sim$attr$sim1[inf_attrs]))
})

test_that("Nodes initialized with infection parmas when init_by_age_group_race is TRUE even if i.num is provided", {
  init_inf <- 10
  inits_default <- EpiModel::init.net(
    i.num = init_inf,
    init_by_age_group_race = TRUE
  )

  sim <- suppressMessages(netsim(
    fit,
    param = params,
    init = inits_default,
    control = controls
  ))

  # in this sim, all nodes are expected to be initialized as infected ("i")
  expect_true(all(sim$attr$sim1$status == "i"))
})

test_that("Nodes initialized with infection with default i.num when init_by_age_group_race is FALSE", {
  init_inf <- 10
  inits_default <- EpiModel::init.net(
    i.num = init_inf,
    init_by_age_group_race = FALSE
  )

  sim <- suppressMessages(netsim(
    fit,
    param = params,
    init = inits_default,
    control = controls
  ))

  # in this sim, all nodes are expected to be initialized as infected ("i")
  expect_true(sum(sim$attr$sim1$status == "i") == init_inf)
})

test_that("Sim fails when i.num missing and init_by_age_group_race is FALSE", {
  expect_error({
    inits_bad <- EpiModel::init.net(
      i.num = NULL,
      init_by_age_group_race = FALSE
    )

    sim <- suppressMessages(netsim(
      fit,
      param = params,
      init = inits_bad,
      control = controls
    ))
  })
})

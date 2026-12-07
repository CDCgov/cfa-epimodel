#' @title Module for clinical aspects of M. genitalium infection
#'
#' @description This module handles the clinical aspects of M. genitalium infection,
#' including screening, testing, diagnosis, and treatment outcomes
#' depending on the specified scenario. If treatment is sucessful, patients are flagged
#' for recovery but tracking and attribute updating occurs in the recovery module.
#'
#' @inheritParams vitals
#'
#' @export

mod_clinical_mgen <- function(dat, at) {
  # Get nodal attributes
  # NOTE: these attributes are used to determine clinical eligibility at beginning of each time step
  # DO NOT modify these attributes directly within this module, use helper functions instead
  active <- get_attr(dat, "active")
  female <- get_attr(dat, "female") # biological sex, where 1 = female and 0 = male
  status <- get_attr(dat, "status") # infection status (s = susceptible, i = infected, e = exposed)
  sympt <- get_attr(dat, "sympt") # symptom status (1 = symptomatic, 0 = asymptomatic)
  contact <- get_attr(dat, "contact") # contact tracing status (1 = identified as contact, NA = not identified)
  amr_m <- get_attr(dat, "amr_m") # macrolide resistance status, where 0 = susceptible and 1 = resistant
  amr_q <- get_attr(dat, "amr_q") # quinolone resistance status, where 0 = susceptible and 1 = resistant
  curr_tx <- get_attr(dat, "curr_tx") # current treatment status (NA = no treatment, 1 = doxycycline, 2 = moxifloxacin, 3 = azithromycin, 4 = other)
  tx_end_day <- get_attr(dat, "tx_end_day") # day of treatment evaluation (NA if not treated)
  tx_success <- get_attr(dat, "tx_success") # treatment success status (NA = not treated, 1 = successful & will recover this time step)
  tx_return_day <- get_attr(dat, "tx_return_day") # day the patient is expected to return to clinic after treatment failure

  # Get scenario number for additional parameters and clinical flow logic
  scenario <- get_param(dat, "scenario")
  mean_days_to_clinic_visit <- get_param(
    dat,
    "mean_days_to_clinic_visit"
  )

  # Establish empty vectors for clinical flow logic and tracking of clinical outcomes
  # These will be updated at each time step regardless of scenario, assign default vals here
  # Intermediate vectors not used for tracking but necessary for clinical flow logic
  # do NOT need to be initialized here
  n_naat_tests <- 0
  n_amr_m_tests <- 0
  n_amr_q_tests <- 0
  n_tx_doxy_m <- 0 # n infected who begin treatment with doxycycline, male
  n_tx_doxy_f <- 0 # n infected who begin treatment with doxycycline, female
  n_tx_moxi_m <- 0 # n infected who begin treatment with moxifloxacin, male
  n_tx_moxi_f <- 0 # n infected who begin treatment with moxifloxacin, female
  n_tx_az_m <- 0 # n infected who begin treatment with azithromycin, male
  n_tx_az_f <- 0 # n infected who begin treatment with azithromycin, female
  n_tx_lastline_m <- 0 # n infected who begin treatment with last line therapy, male
  n_tx_lastline_f <- 0 # n infected who begin treatment with last line therapy, female

  if (scenario == 1) {
    # Scenario 1: Baseline scenario with standard treatment
    # No asymptomatic screening, only symptomatic individuals seek care
    # Given course of doxycycline treatment
    # Most infections fail to clear and may persist with or without AMR
    # No resistance-guided therapy
    # Assume that GC/CT test usually administered w/ concurrent doxy tx is negative
    # If doxy fails to treat MG, proceed to moxifloxacin
    # Infections either clear or persist w/ AMR after moxifloxacin treatment
    # Men and women experience same clinical flows

    # Step 1: New Patients Seek Care and Get Treated with Doxycycline ---------
    ## Get ids of symptomatic infected individuals eligible for
    ## first-line treatment (doxycycline)
    ids_doxy_elig <- which(
      active == 1 &
        (sympt == 1 & status == "i" | contact == 1) &
        is.na(curr_tx) &
        tx_return_day == at
    )

    # Flag main partners of individuals eligible for doxycycline treatment
    dat <- flag_partners_for_treatment(dat, at, ids_doxy_elig)

    ## Update treatment status and day of treatment evaluation for those treated with doxycycline
    dat <- update_attrs_for_new_treatment(
      dat,
      at,
      ids_doxy_elig,
      "doxy"
    )

    ## Update tracker for individuals who begin doxycycline treatment
    ids_doxy_elig_m <- ids_doxy_elig[female[ids_doxy_elig] == 0]
    ids_doxy_elig_f <- ids_doxy_elig[female[ids_doxy_elig] == 1]
    n_tx_doxy_m <- length(ids_doxy_elig_m)
    n_tx_doxy_f <- length(ids_doxy_elig_f)

    # Step 2 - Success/Failure of Doxycycline Treatment ------------------------------
    ## Get ids of those treated with doxycycline who finish tx course today
    ids_doxy_eval <- which(
      active == 1 &
        curr_tx == 1 &
        tx_end_day == at
    )

    dat <- assess_treatment_outcomes(dat, at, ids_doxy_eval, "doxy")

    # Step 3 - Moxifloxacin Treatment for Doxycycline Failures ---------
    ## Get ids of those with doxycycline failure returning to clinic
    ids_moxi_elig <- which(
      active == 1 &
        curr_tx == 1 & # doxy is current treatment
        tx_success == 0 & # failed doxy
        tx_return_day == at # only consider those who are due to return today
    )

    ## Update treatment status and day of treatment evaluation for those treated with moxifloxacin
    dat <- update_attrs_for_new_treatment(
      dat,
      at,
      ids_moxi_elig,
      "moxi"
    )

    ## Update tracker for individuals who begin moxifloxacin treatment
    ids_moxi_elig_m <- ids_moxi_elig[female[ids_moxi_elig] == 0]
    ids_moxi_elig_f <- ids_moxi_elig[female[ids_moxi_elig] == 1]
    n_tx_moxi_m <- length(ids_moxi_elig_m)
    n_tx_moxi_f <- length(ids_moxi_elig_f)

    # Step 4 - Success/Failure of Moxifloxacin Treatment -----------------------------
    ## Get ids of those treated with moxifloxacin who finish tx course today
    ids_moxi_eval <- which(
      active == 1 &
        curr_tx == 2 &
        tx_end_day == at
    )

    dat <- assess_treatment_outcomes(dat, at, ids_moxi_eval, "moxi")

    # Step 5 - Last Line Treatment for Moxifloxacin Failures ---------
    ##get ids of those with moxifloxacin failure returning to clinic
    ids_lastline_elig <- which(
      active == 1 &
        curr_tx == 2 & # moxi is current treatment
        tx_success == 0 & # failed moxi
        tx_return_day == at # only consider those who are due to return today
    )
    ## update treatment status and day of treatment evaluation for those treated with last line therapy
    dat <- update_attrs_for_new_treatment(
      dat,
      at,
      ids_lastline_elig,
      "lastline"
    )

    ## Update tracker for individuals who begin last line treatment
    ids_lastline_elig_m <- ids_lastline_elig[female[ids_lastline_elig] == 0]
    ids_lastline_elig_f <- ids_lastline_elig[female[ids_lastline_elig] == 1]
    n_tx_lastline_m <- length(ids_lastline_elig_m)
    n_tx_lastline_f <- length(ids_lastline_elig_f)

    # Step 6 - Success/Failure of Last Line Treatment, Then Loss to Follow Up if Last Line Fails -----------------------------
    ids_lastline_eval <- which(
      active == 1 &
        curr_tx == 4 &
        tx_end_day == at
    )

    dat <- assess_treatment_outcomes(dat, at, ids_lastline_eval, "lastline")
  }

  if (scenario == 2) {
    # Scenario 2: Resistance-guided therapy available
    # Symptomatic individuals seek care as in scenario 1
    # Given course of doxycycline treatment
    # Most infections fail to clear and may persist with or without AMR
    # NAAT test for M.gen and macrolide resistance upon failure of doxycycline
    # If NAAT confirms M.gen infection and macrolide susceptibility, treat with moxifloxacin
    # If NAAT confirms M.gen infection and macrolide resistance, treat with azithromycin
    # Infections either clear or persist w/ AMR after moxifloxacin or azithromycin treatment

    # Parameters specific to this scenario
    p_seek_care_m <- get_param(dat, "p_seek_care_m")
    p_seek_care_f <- get_param(dat, "p_seek_care_f")
    duration_doxy_tx <- get_param(dat, "duration_doxy_tx")
    duration_moxi_tx <- get_param(dat, "duration_moxi_tx")
    duration_az_tx <- get_param(dat, "duration_az_tx")
    naat_sensitivity <- get_param(dat, "naat_sensitivity")
    p_doxy_success <- get_param(dat, "p_doxy_success")

    # Step 1: New Patients Seek Care and Get Treated with Doxycycline ---------
    # Step 2: Sucess/Failure of Doxycycline Treatment ---------
    # Step 3: NAAT for Doxycycline Failures & Resistance-Guided Tx---------
    # Step 4: Sucess/Failure of Moxifloxacin or Azithromycin Treatment ---------
  }
  # Update Epi Trackers
  dat <- set_epi(dat, "n_naat_tests", at, n_naat_tests)
  dat <- set_epi(dat, "n_amr_m_tests", at, n_amr_m_tests)
  dat <- set_epi(dat, "n_amr_q_tests", at, n_amr_q_tests)
  dat <- set_epi(dat, "n_tx_doxy_m", at, n_tx_doxy_m)
  dat <- set_epi(dat, "n_tx_doxy_f", at, n_tx_doxy_f)
  dat <- set_epi(dat, "n_tx_moxi_m", at, n_tx_moxi_m)
  dat <- set_epi(dat, "n_tx_moxi_f", at, n_tx_moxi_f)
  dat <- set_epi(dat, "n_tx_az_m", at, n_tx_az_m)
  dat <- set_epi(dat, "n_tx_az_f", at, n_tx_az_f)
  dat <- set_epi(dat, "n_tx_lastline_m", at, n_tx_lastline_m)
  dat <- set_epi(dat, "n_tx_lastline_f", at, n_tx_lastline_f)

  # Return dat object
  dat
}

#' @title  Clinical Helper Functions for Treatment and AMR Management
#' @inheritParams vitals
#' @param ids A vector of individual IDs for whom the event or treatment is being set or updated.
#' @return The updated `dat` object with modified attributes based on the specified event or treatment.
#' @name clinical_helpers
#'
NULL

#' @rdname clinical_helpers
#' @description Flags the specified individuals as having recovered from treatment.
#' @param tx_success_attr The name of the attribute indicating treatment success. Defaults to `"tx_success"`.
#' @param tx_success_val The value to set for successful treatment. Defaults to `1`.
#' @export
update_ids_for_recovery <- function(
  dat,
  at,
  ids,
  tx_success_attr = "tx_success",
  tx_success_val = 1
) {
  if (length(ids) > 0) {
    tx_success <- get_attr(dat, tx_success_attr)
    tx_success[ids] <- tx_success_val
    dat <- set_attr(dat, tx_success_attr, tx_success)
  }

  # Return
  dat
}

#' @rdname clinical_helpers
#' @description Flags the specified individuals as needing the next treatment due to current treatment failure,
#' assign AMR status if applicable, and set the return day for next clinic visit to begin the next treatment.
#' @param tx_success_attr The name of the attribute indicating treatment success. Defaults to `"tx_success"`.
#' @param tx_success_val The value to set for treatment failure. Defaults to `0`.
#' @param tx_return_day_attr The name of the attribute indicating the return day for treatment. Defaults to `"tx_return_day"`.
#' @export
update_ids_for_next_treatment <- function(
  dat,
  at,
  ids,
  which_tx,
  tx_success_attr = "tx_success",
  tx_success_val = 0,
  tx_return_day_attr = "tx_return_day",
  clinic_treatment_delay_param = 'mean_days_to_clinic_visit'
) {
  if (length(ids) > 0) {
    tx_success <- get_attr(dat, tx_success_attr)
    tx_success[ids] <- tx_success_val
    dat <- set_attr(dat, tx_success_attr, tx_success)

    # Update AMR status for those with treatment failure if applicable
    if (which_tx %in% c("moxi", "az") && length(ids) > 0) {
      amr_attr <- switch(which_tx, moxi = "amr_q", az = "amr_m")
      dat <- update_amr_status(dat, at, ids, amr_attr)
    }

    # Calculate return day for those who failed the current treatment
    female <- get_attr(dat, "female")
    mean_days_to_clinic_visit <- get_param(dat, clinic_treatment_delay_param)
    n_days_to_clinic <- round(ifelse(
      female[ids] == 1,
      rexp(length(ids), rate = 1 / mean_days_to_clinic_visit[2]),
      rexp(length(ids), rate = 1 / mean_days_to_clinic_visit[1])
    ))

    tx_return_day <- get_attr(dat, tx_return_day_attr)
    tx_return_day[ids] <- at + n_days_to_clinic
    dat <- set_attr(dat, tx_return_day_attr, tx_return_day)
  }
  # Return
  dat
}

#' @rdname clinical_helpers
#' @description Flags the specified individuals as lost to follow-up (LTFU). These individuals clear their symptoms but
#' remain infectious and do not return for additional treatment.
#' @param tx_success_attr The name of the attribute indicating treatment success. Defaults to `"tx_success"`.
#' @param tx_success_val The value to set for LTFU individuals. Defaults to `0`.
#' @param ltfu_attr The name of the attribute indicating LTFU status. Defaults to `"ltfu"`.
#' @param ltfu_val The value to set for LTFU individuals. Defaults to `1`.
#' @param tx_return_day_attr The name of the attribute indicating the return day for treatment. Defaults to `"tx_return_day"`.
#' @param tx_return_day_val The value to set for the return day for treatment. Defaults to `NA`.
#' @param symptom_attr The name of the attribute indicating symptom status. Defaults to `"symptom"`.
#' @param symptom_val The value to set for symptom status. Defaults to `0`.
#' @export
update_ids_for_ltfu <- function(
  dat,
  at,
  ids,
  tx_success_attr = "tx_success",
  tx_success_val = 0,
  ltfu_attr = "ltfu",
  ltfu_val = 1,
  tx_return_day_attr = "tx_return_day",
  tx_return_day_val = NA,
  symptom_attr = "sympt",
  symptom_val = 0
) {
  if (length(ids) > 0) {
    tx_success <- get_attr(dat, tx_success_attr)
    tx_success[ids] <- tx_success_val
    dat <- set_attr(dat, tx_success_attr, tx_success)

    ltfu <- get_attr(dat, ltfu_attr)
    ltfu[ids] <- ltfu_val
    dat <- set_attr(dat, ltfu_attr, ltfu)

    tx_return_day <- get_attr(dat, tx_return_day_attr)
    tx_return_day[ids] <- tx_return_day_val
    dat <- set_attr(dat, tx_return_day_attr, tx_return_day)

    symptom <- get_attr(dat, symptom_attr)
    symptom[ids] <- symptom_val
    dat <- set_attr(dat, symptom_attr, symptom)
  }

  # Return
  dat
}


#' @rdname clinical_helpers
#' @description Updates the antimicrobial resistance (AMR) status for the specified individuals.
#' @param amr_attr The name of the attribute indicating AMR status.
#' @param amr_present_val The value to set for individuals with AMR. Defaults to `1`.
#' @export
update_amr_status <- function(dat, at, ids, amr_attr, amr_present_val = 1) {
  if (length(ids) > 0) {
    amr_status <- get_attr(dat, amr_attr)
    amr_status[ids] <- amr_present_val
    dat <- set_attr(dat, amr_attr, amr_status)
  }

  # Return
  dat
}

#' @rdname clinical_helpers
#' @description Updates the attributes for individuals receiving a new treatment, including current treatment, treatment end day, treatment success, and return day.
#' @param treatment_type The type of treatment being administered. Should be one of `"doxy"`, `"moxi"`, `"az"`, or `"lastline"`.
#' @param curr_tx_attr The name of the attribute indicating the current treatment. Defaults to `"curr_tx"`.
#' @param tx_end_day_attr The name of the attribute indicating the treatment end day. Defaults to `"tx_end_day"`.
#' @param tx_success_attr The name of the attribute indicating treatment success. Defaults to `"tx_success"`.
#' @param tx_return_day_attr The name of the attribute indicating the return day for treatment. Defaults to `"tx_return_day"`.
#' @export
update_attrs_for_new_treatment <- function(
  dat,
  at,
  ids,
  treatment_type,
  curr_tx_attr = "curr_tx",
  tx_end_day_attr = "tx_end_day",
  tx_success_attr = "tx_success",
  tx_return_day_attr = "tx_return_day"
) {
  if (length(ids) > 0) {
    curr_tx <- get_attr(dat, curr_tx_attr)
    tx_end_day <- get_attr(dat, tx_end_day_attr)
    tx_success <- get_attr(dat, tx_success_attr)
    tx_return_day <- get_attr(dat, tx_return_day_attr)

    tx_duration <- get_param(dat, paste0("duration_", treatment_type, "_tx"))

    treatment <- switch(
      treatment_type,
      "doxy" = 1,
      "moxi" = 2,
      "az" = 3,
      "lastline" = 4
    )

    curr_tx[ids] <- treatment
    tx_end_day[ids] <- at + tx_duration
    tx_success[ids] <- NA
    tx_return_day[ids] <- NA

    dat <- set_attr(dat, curr_tx_attr, curr_tx)
    dat <- set_attr(dat, tx_end_day_attr, tx_end_day)
    dat <- set_attr(dat, tx_success_attr, tx_success)
    dat <- set_attr(dat, tx_return_day_attr, tx_return_day)
  }

  # Return
  dat
}

#' @rdname clinical_helpers
#' @description Evaluates the outcomes of a specified treatment for a set of individuals, determining clinical and microbiologic success.
#' @param dat The simulation data object.
#' @param at The current time step in the simulation.
#' @param ids The IDs of the individuals receiving the treatment.
#' @param which_tx The type of treatment being administered.
#' @param acceptable_tx_values A vector of acceptable treatment types. Defaults to `c("doxy", "moxi", "az", "lastline")`.
#' @importFrom stringr str_sub
#' @export
assess_treatment_outcomes <- function(
  dat,
  at,
  ids,
  which_tx,
  acceptable_tx_values = c("doxy", "moxi", "az", "lastline")
) {
  if (!(which_tx %in% acceptable_tx_values)) {
    stop("Invalid treatment type specified during treatment assessment.")
  }

  if (length(ids) > 0) {
    if (which_tx %in% c("moxi", "az")) {
      # Get relevant AMR-specific parameters for the specified treatments
      tx_clinical_success_prob_amr_pos <- get_param(
        dat,
        paste0("p_", which_tx, "_clinical_success_amr_pos")
      )
      tx_clinical_success_prob_amr_neg <- get_param(
        dat,
        paste0("p_", which_tx, "_clinical_success_amr_neg")
      )
      tx_micro_success_prob_amr_pos <- get_param(
        dat,
        paste0("p_", which_tx, "_micro_success_amr_pos")
      )
      tx_micro_success_prob_amr_neg <- get_param(
        dat,
        paste0("p_", which_tx, "_micro_success_amr_neg")
      )

      # Get AMR status attribute
      amr_var <- switch(which_tx, moxi = "amr_q", az = "amr_m")
      amr_status <- get_attr(dat, amr_var)

      # Determine which individuals have infections resoloved clinically (symptom resolution)
      ids_clinical_tx_success <- get_successful_ids_binom(
        ids,
        ifelse(
          amr_status[ids] == 1,
          tx_clinical_success_prob_amr_pos,
          tx_clinical_success_prob_amr_neg
        )
      )

      # Those who clinically fail treatment move to next
      ids_tx_next_treatment <- setdiff(ids, ids_clinical_tx_success)

      # Among those who had symptoms resolved by treatment, determine who achieved microbiologic cure
      ids_tx_full_success <- get_successful_ids_binom(
        ids_clinical_tx_success,
        ifelse(
          amr_status[ids_clinical_tx_success] == 1,
          tx_micro_success_prob_amr_pos,
          tx_micro_success_prob_amr_neg
        )
      )

      # Those who achieved clinical success but failed microbiologic cure are considered lost to follow-up
      ids_tx_ltfu <- setdiff(ids_clinical_tx_success, ids_tx_full_success)
    } else {
      # get relevant parameters for the specified treatments
      tx_clinical_success_prob <- get_param(
        dat,
        paste0("p_", which_tx, "_clinical_success")
      )
      tx_micro_success_prob <- get_param(
        dat,
        paste0("p_", which_tx, "_micro_success")
      )

      # Determine which individuals have infections resoloved clinically (symptom resolution)
      ids_clinical_tx_success <- get_successful_ids_binom(
        ids,
        tx_clinical_success_prob
      )

      # Those who clinically fail treatment move to next
      ids_tx_next_treatment <- setdiff(ids, ids_clinical_tx_success)

      # Among those who had symptoms resolved by treatment, determine who achieved microbiologic cure
      ids_tx_full_success <- get_successful_ids_binom(
        ids_clinical_tx_success,
        tx_micro_success_prob
      )

      # Those who achieved clinical success but failed microbiologic cure are considered lost to follow-up
      ids_tx_ltfu <- setdiff(ids_clinical_tx_success, ids_tx_full_success)
    }

    # Double check all ids have an assigned outcome
    ids_unassigned <- setdiff(
      ids,
      c(ids_tx_next_treatment, ids_tx_ltfu, ids_tx_full_success)
    )
    if (length(ids_unassigned) > 0) {
      warning(
        "Some ids have unassigned treatment outcomes at step ",
        at,
        ": ",
        paste(ids_unassigned, collapse = ", ")
      )
    }

    # Update treatment outcomes
    dat <- update_ids_for_recovery(dat, at, ids_tx_full_success)
    dat <- update_ids_for_ltfu(dat, at, ids_tx_ltfu)
    dat <- update_ids_for_next_treatment(
      dat,
      at,
      ids_tx_next_treatment,
      which_tx
    )
  }

  # Return dat object
  dat
}

#' @rdname clinical_helpers
#' @description Flags main partners of individuals eligible for doxycycline treatment.
#' @param ids_doxy_elig The IDs of individuals eligible for doxycycline treatment.
#' @export
flag_partners_for_treatment <- function(dat, at, ids_doxy_elig) {
  contact <- get_attr(dat, "contact")
  active <- get_attr(dat, "active")
  status <- get_attr(dat, "status")
  curr_tx <- get_attr(dat, "curr_tx")
  tx_return_day <- get_attr(dat, "tx_return_day")
  female <- get_attr(dat, "female")
  mean_days_to_clinic_visit <- get_param(dat, "mean_days_to_clinic_visit")

  partner_df <- get_partners(
    dat,
    ids_doxy_elig,
    networks = 1,
    truncate = 0,
    only.active.nodes = TRUE
  )
  partner_ids <- get_posit_ids(dat, partner_df$partner)
  partners_to_flag <- partner_ids[which(
    active[partner_ids] == 1 &
      status[partner_ids] %in% c("i", "e") &
      is.na(curr_tx[partner_ids])
  )]

  contact[partners_to_flag] <- 1

  n_days_to_clinic <- round(ifelse(
    female[partners_to_flag] == 1,
    rexp(length(partners_to_flag), rate = 1 / mean_days_to_clinic_visit[2]),
    rexp(length(partners_to_flag), rate = 1 / mean_days_to_clinic_visit[1])
  ))

  tx_return_day[partners_to_flag] <- at + n_days_to_clinic

  dat <- set_attr(dat, "contact", contact)
  dat <- set_attr(dat, "tx_return_day", tx_return_day)

  return(dat)
}

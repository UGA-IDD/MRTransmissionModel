#' Get routine time age-specific -- when ages of dose 1 and dose 2 are overlapping (very simple)
#'
#' @param time.step numeric -- duration of one model time step in months; must evenly divide the age bin width (1 month)
#' @param age.classes xxx
#' @param time.specific.MR1cov xxx
#' @param age.min.MR1 xxx
#' @param age.max.MR1 xxx
#' @param time.specific.MR2cov xxx
#' @param age.min.MR2 xxx
#' @param age.max.MR2 xxx
#' @param obj.vcdf.MR1 xxx
#' @param obj.vcdf.MR2 xxx
#' @param obj.prob.vsucc xxx
#' @param MR1MR2correlation xxx
#'
#' @return list for routine time
#' @export
#'

get.routine.time.age.specific.overlapping.ages <- function(time.step=0.5, age.classes = c(1:240, seq(252,1212,12)),
                                                           time.specific.MR1cov = rep(0.6, 50), age.min.MR1=rep(12, 50), age.max.MR1=rep(23,50),
                                                           time.specific.MR2cov=rep(0.5, 50), age.min.MR2=rep(24, 50), age.max.MR2=rep(35, 50),
                                                           obj.vcdf.MR1=get.vcdf.uniform(12, 23), obj.vcdf.MR2=get.vcdf.uniform(24, 35),
                                                           obj.prob.vsucc = pvacsuccess(1:(14*12), new("vsucc.constant", success.rate=0.8)),
                                                           MR1MR2correlation=F){

  time.specific.MR1 <- time.specific.MR2 <- matrix(0, length(time.specific.MR1cov), length(age.classes)) #xxamy
  one.minus.ve1 <- rep(0, length(time.specific.MR1cov))
  prop.fail.MR1 <- prop.fail.MR2 <- rep("Not Calculated", length(time.specific.MR1cov))


  #get probability of successful MR1
  for (j in 1:length(time.specific.MR1cov)) {
    if (time.specific.MR1cov[j]!=0){

      # correctly distributing vaccination events across the model's finer time grid while preserving the correct aggregate coverage
      # to do this using hazard-based rescaling to avoid over- or under-counting vaccinations when the time step doesn't align with the age-bin width
      cdf.vaccination.MR1 <- obj.vcdf.MR1@cdf[obj.vcdf.MR1@ages %in% c(age.min.MR1[j]:age.max.MR1[j])]
      prob.success.MR1 <- obj.prob.vsucc@prob.vsucc[obj.prob.vsucc@ages %in% c(age.min.MR1[j]:age.max.MR1[j])]
      if (length(cdf.vaccination.MR1)!=length(prob.success.MR1)) stop("problem matching age in vcdf and vsucc, MR1")
      cdf.scaled.vaccination <- time.specific.MR1cov[j]*(cdf.vaccination.MR1/cdf.vaccination.MR1[length(cdf.vaccination.MR1)])
      cdf.scaled.vaccination <- c(0,cdf.scaled.vaccination)
      pdf <- diff(cdf.scaled.vaccination)
      h <- pdf/(1-cdf.scaled.vaccination[2:length(cdf.scaled.vaccination)-1]) #hazard
      low.age <- (age.min.MR1[j]-1):(age.max.MR1[j]-1)
      high.age <- age.min.MR1[j]:age.max.MR1[j]
      age.sz <- high.age-low.age
      ts.per.class <- age.sz/time.step
      final.pdf <- 1-(1-h)^(1/ts.per.class)
      pdf.scaled.vaccination <- pmax(final.pdf,0)
      pvacc <- pdf.scaled.vaccination * prob.success.MR1

      if (age.min.MR1[j] == age.max.MR1[j]) {
        # Children spend geometric(aging_rate) steps in the class and are re-eligible
        # for vaccination each step. Calibrate pvacc so steady-state cohort coverage = mcv1*VE.
        # steady-state = 2p/(1+p) = mcv1*VE  ->  p* = mcv1*VE / (2 - mcv1*VE)
        design_target <- time.specific.MR1cov[j] * prob.success.MR1
        pvacc[] <- design_target / (2 - design_target)
      }

      time.specific.MR1[j,age.classes %in% c(age.min.MR1[j]:age.max.MR1[j])] <- pvacc #xx
      one.minus.ve1[j] <- sum(pdf/sum(pdf)*(1-prob.success.MR1)) #xx

      # check it worked - validates the uncalibrated hazard formula; skip when calibration override is active
      if (age.min.MR1[j] != age.max.MR1[j]) {
        prob_not_vacc <- 1
        total_vacc_prob <- 0
        for (age.idx in seq_along(pdf.scaled.vaccination)) {
          for (step in 1:ts.per.class[age.idx]) {
            total_vacc_prob <- total_vacc_prob + prob_not_vacc * pdf.scaled.vaccination[age.idx] * prob.success.MR1[age.idx]
            prob_not_vacc <- prob_not_vacc * (1-pdf.scaled.vaccination[age.idx])
          }
        }
        expected <- sum(pdf*prob.success.MR1) #xxamy
        stopifnot(abs(total_vacc_prob-expected) < 1e-6)
      }
    }
  }

  one.minus.ve1.lagged <- c(one.minus.ve1[1], one.minus.ve1[-length(one.minus.ve1)]) #lag one year so that it applies to the correct birth cohort

  #get probability of successful MR2
  for (j in 1:length(time.specific.MR2cov)) {
    if (time.specific.MR2cov[j]!=0){

      cdf.vaccination.MR2 <- obj.vcdf.MR2@cdf[obj.vcdf.MR2@ages %in% c(age.min.MR2[j]:age.max.MR2[j])]
      prob.success.MR2 <- obj.prob.vsucc@prob.vsucc[obj.prob.vsucc@ages %in% c(age.min.MR2[j]:age.max.MR2[j])]
      if (length(cdf.vaccination.MR2)!=length(prob.success.MR2)) stop("problem matching age in vcdf and vsucc, MR2")

      if (MR1MR2correlation) cdf.scaled.vaccination <- one.minus.ve1.lagged[j]*time.specific.MR2cov[j]*(cdf.vaccination.MR2/cdf.vaccination.MR2[length(cdf.vaccination.MR2)])
      if (!MR1MR2correlation) cdf.scaled.vaccination <- time.specific.MR2cov[j]*(cdf.vaccination.MR2/cdf.vaccination.MR2[length(cdf.vaccination.MR2)])
      cdf.scaled.vaccination <- c(0,cdf.scaled.vaccination)
      pdf <- diff(cdf.scaled.vaccination)
      h <- pdf/(1-cdf.scaled.vaccination[2:length(cdf.scaled.vaccination)-1]) #hazard
      low.age <- (age.min.MR2[j]-1):(age.max.MR2[j]-1)
      high.age <- age.min.MR2[j]:age.max.MR2[j]
      age.sz <- high.age-low.age
      ts.per.class <- age.sz/time.step
      final.pdf <- 1-(1-h)^(1/ts.per.class)
      pdf.scaled.vaccination <- pmax(final.pdf,0)
      pvacc <- pdf.scaled.vaccination * prob.success.MR2

      if (age.min.MR2[j] == age.max.MR2[j]) {
        design_target <- cdf.scaled.vaccination[length(cdf.scaled.vaccination)] * prob.success.MR2
        pvacc[] <- design_target / (2-design_target)
      }

      time.specific.MR2[j,age.classes %in% c(age.min.MR2[j]:age.max.MR2[j])] <- pvacc #xxamy
    }
  }

  #combine probability of successful MR1 and MR2 where vaccination ages overlap #xxamy
  time.specific.routine <- 1-(1-time.specific.MR1)*(1-time.specific.MR2) #xxamy

  return(list(age.time.specific.routine=time.specific.routine,
              prop.fail.MR1=prop.fail.MR1,
              prop.fail.MR2=prop.fail.MR2)) #xxamy
}

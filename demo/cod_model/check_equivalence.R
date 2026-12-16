### Equivalence check: discrete cod model vs. continuous-time windowed model
# Compares, for the same harvest rate and initial condition:
#   A. simulator.7.R                    original model, maturity ogive used directly
#   B. simulator.8_matprocess.R         maturation process, as written
#   C. simulator.8_matprocess_fixed.R   maturation process, carried along cohorts
#   D. continuous time, cohort ODEs in non-overlapping windows (deSolve)
# Effort dynamics and recruitment noise are off, as in the test versions of the simulators.
# Run from the folder that holds the four R files:  Rscript check_equivalence.R

library(deSolve)

h.test <- 0.3              # harvest proportion
n.years <- 100             # years compared (<= years in parameters.cod.R)

load_model <- function(sim_file){
  e <- new.env()
  sys.source(here::here("demo/cod_model/parameters.cod.R"), envir = e)
  sys.source(sim_file, envir = e)
  e
}

# same initial condition in every model; ic = "age1" (simulator.7) or "inv" (N.ini/a)
set_ic <- function(e, ic){
  e$N[] <- 0
  if (ic == "age1") e$N[1, 1] <- e$N.ini else e$N[1, ] <- e$N.ini / (1:e$ages)
  if (!is.null(e$MAT)) { e$MAT[] <- 0; e$MAT[1, ] <- e$mat }
  e
}

discrete_run <- function(sim_file, ic){
  e <- set_ic(load_model(sim_file), ic)
  out <- e$simulate(h.test, e$LF50)
  N <- out$N[1:n.years, ]
  list(N = N,
       SSB = as.vector(N %*% (e$W * e$mat)),    # SSB that drives recruitment, ogive-based
       SSB.model = if (!is.null(out$MAT)) rowSums(N * out$MAT[1:n.years, ] * rep(e$W, each = n.years))
                   else as.vector(N %*% (e$W * e$mat)),   # SSB the model itself used
       Y = out$summaries$Y[1:n.years],
       R = out$summaries$R[1:n.years])
}

### D. continuous-time model --------------------------------------------------
# Year [k, k+1) is split into windows, in this order:
#   maturation [0, tm) -> spawning [.., +tb) -> mortality [.., +tmu) -> growth [.., 1)
# Cohort j has age x_j; state per cohort = (immature, mature). Index 1 = age 0 (newborns).
continuous_run <- function(ic, tm = 0.25, tb = 0.25, tmu = 0.25, tg = 0.25){
  e <- load_model(here::here("demo/cod_model/simulator.7.R"))
  list2env(list(ic = ic, tm = tm, tb = tb, tmu = tmu, tg = tg), envir = e)
  with(e, {
    A <- ages
    F.max <- -log(1 - h.test)
    F <- F.max / (1 + exp(-SF * (L - LF50)))
    # rates by integer age 0..A (age 0: no mortality, no fishing, never mature)
    W0 <- c(0, W); M0 <- c(0, M); F0 <- c(0, F)
    matm1 <- c(0, mat[-A])                             # mat(a-1)
    p <- ifelse(matm1 >= 1, 1, (mat - matm1) / (1 - matm1))
    p0 <- c(0, p)
    rho <- ifelse(p0 < 1, -log(1 - pmin(p0, 1)) / tm, 0)   # maturation hazard
    mu  <- (M0 + F0) / tmu                                # mortality hazard
    Ni <- if (ic == "age1") c(N.ini, rep(0, A - 1)) else N.ini / (1:A)
    # before the start-of-year maturation, a fraction mat(a-1) is already mature
    nI <- c(0, Ni * (1 - matm1)); nM <- c(0, Ni * matm1)
    i <- 1:(A + 1)
    opts <- list(method = "lsoda", rtol = 1e-11, atol = 1e-6)

    res <- matrix(NA, n.years, 3, dimnames = list(NULL, c("SSB", "Y", "R")))
    Nout <- matrix(NA, n.years, A)
    for (yr in 1:n.years) {
      Nout[yr, ] <- (nI + nM)[-1]                        # state at t = k
      # 1. maturation window: dI = -rho I, dM = +rho I  (p = 1 -> instantaneous)
      full <- p0 >= 1; nM[full] <- nM[full] + nI[full]; nI[full] <- 0
      fmat <- function(t, y, parms) { I <- y[i]; list(c(-rho * I, rho * I)) }
      y <- do.call(ode, c(list(y = c(nI, nM), times = c(0, tm), func = fmat), opts))[2, -1]
      nI <- y[i]; nM <- y[A + 1 + i]
      # 2. spawning window: newborns (age 0) at rate r0/tb * SSB/(1+SSB/Bhalf), SSB from current state
      fspawn <- function(t, y, parms) {
        S <- sum(W0 * y[A + 1 + i]); d <- numeric(2 * (A + 1))
        d[1] <- r0 / tb * S / (1 + S / Bhalf); list(d)
      }
      SSB <- sum(W0 * nM)
      y <- do.call(ode, c(list(y = c(nI, nM), times = c(0, tb), func = fspawn), opts))[2, -1]
      nI <- y[i]; nM <- y[A + 1 + i]; R <- nI[1]
      # 3. mortality window, with the catch accumulated as a state variable
      fmort <- function(t, y, parms) {
        I <- y[i]; Mt <- y[A + 1 + i]
        list(c(-mu * I, -mu * Mt, sum(F0 / tmu * W0 * (I + Mt))))
      }
      y <- do.call(ode, c(list(y = c(nI, nM, 0), times = c(0, tmu), func = fmort), opts))[2, -1]
      nI <- y[i]; nM <- y[A + 1 + i]; Y <- y[2 * (A + 1) + 1]
      # 4. growth window: dx/dt = 1/tg moves every cohort a -> a+1; age A -> A+1 is removed
      nI <- c(0, nI[-(A + 1)]); nM <- c(0, nM[-(A + 1)])
      res[yr, ] <- c(SSB, Y, R)
    }
    list(N = Nout, SSB = res[, "SSB"], SSB.model = res[, "SSB"], Y = res[, "Y"], R = res[, "R"])
  })
}

### compare -------------------------------------------------------------------
relerr <- function(x, ref) { ok <- ref > 0; if (!any(ok)) return(0); max(abs(x[ok] - ref[ok]) / ref[ok]) }

for (ic in c("age1", "inv")) {
  cat(sprintf("\n=== h = %.2f, %d years, initial condition: %s ===\n", h.test, n.years,
              ifelse(ic == "age1", "N.ini at age 1 only (simulator.7)", "N.ini/a at all ages")))
  ref <- discrete_run(here::here("demo/cod_model/simulator.7.R"), ic)
  runs <- list("B. matprocess as written" = discrete_run("demo/cod_model/simulator.8_matprocess.R", ic),
               "C. matprocess fixed"      = discrete_run("demo/cod_model/simulator.8_matprocess_fixed.R", ic),
               "D. continuous windows"    = continuous_run(ic))
  tab <- t(sapply(runs, function(r) c(N = relerr(r$N, ref$N), SSB = relerr(r$SSB.model, ref$SSB),
                                      Y = relerr(r$Y, ref$Y), R = relerr(r$R, ref$R))))
  cat("max relative difference from A (simulator.7):\n")
  print(signif(tab, 2))
}

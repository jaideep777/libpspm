# Handoff: make the continuous cod model match the discrete model exactly

## Goal
A continuous-time version of an age-structured cod fishery model is implemented in my
population-model solver library (the draft is `cod_model.h`). It mostly matches the discrete R
model but has small discrepancies. Task: **run the checks, find every source of discrepancy in the
continuous implementation, and fix it**, so that at integer times t = 0, 1, 2, … the continuous
model reproduces the discrete model to solver tolerance.

Start by exploring the library (how it handles cohorts and boundary cohorts, time stepping, when
`computeEnv` is called, how `get_transition_matrix` is applied, and the solver method: EBT/FMU/CM,
explicit/implicit) before changing anything. Several issues below depend on those details.

## Files to bring into the repo (from the earlier chat)
- `parameters.cod.R`: parameters
- `simulator.7.R`: original discrete model; maturity ogive used directly. **Reference truth.**
- `simulator.8_matprocess.R`: maturation-process version as first written (buggy, see below)
- `simulator.8_matprocess_fixed.R`: fixed maturation-process version; identical to v7 at machine precision
- `check_equivalence.R`: compares v7, v8, v8-fixed and an independent deSolve implementation of
  the continuous model (`Rscript check_equivalence.R`, needs `deSolve`)
- `cod_model_math.tex` / `.pdf`: full derivation (v7, v8, continuous model, proofs)
- `cod_model.h`: draft continuous implementation for the library

## Test configuration (deterministic)
- Effort dynamics off (`F.real = F.max`), recruitment noise off.
- h = 0.3, so F(a) = −ln(1−h) / (1 + exp(−SF·(L(a) − LF50))). Also test h = 0.
- Initial condition: either N.ini = 5e8 at age 1 only (v7) or N.ini/a at ages 1..30.
  Every model must use the same one.
- Compare for 100 years, at integer times: N(a) for a = 1..30, SSB, yield Y and recruits R.
- Reference R results (max relative error versus v7): v8-fixed 0 to 1e-15; deSolve continuous
  about 1e-11. The library should reach roughly the solver tolerance.

## The discrete model (v7 ≡ v8-fixed), year t
- L(a) = Linf(1−e^{−k(a−a0)}), W = θL^g, Z(a) = M(a) + F(a), ogive ω(a) (ω(0) = 0, ω = 1 for a ≥ 13).
- SSB_t = Σ N_t(a) W(a) ω(a), computed **before mortality**.
- Y_t = Σ F/Z (1−e^{−Z}) N_t W (Baranov catch equation).
- N_{t+1}(1) = r0·SSB_t / (1 + SSB_t/Bhalf).
- N_{t+1}(a+1) = e^{−Z(a)} N_t(a) for a < 30. **No plus group**: age-30 fish die.
- Maturation process: p(a) = (ω(a+1)−ω(a))/(1−ω(a)) is the probability of maturing between age a
  and a+1 (p = 1 if ω(a) = 1). Maturity is carried along cohorts:
  m(a+1) = m(a) + (1−m(a))p(a). Started from ω, it stays equal to ω, so v8 reduces to v7.

## Continuous model that is proven exact (see tex, section 5)
Windows in each year, non-overlapping, with phase φ = t − floor(t):
**maturation → spawning → mortality → growth** (for example quarters).
Order rule: spawning MUST come before mortality. Maturation can be anywhere but sets the age offset below.

| Process | Rate (on in its window only) | Exact effect over the window |
|---|---|---|
| Maturation (immature→mature), age x | −ln(1−q(x))/τ_M, with **q(x) = p(x−1)** = (ω(x)−ω(x−1))/(1−ω(x−1)) | immature × (1−q); q = 1 → instant transfer (happens at x = 13) |
| Spawning | per mature fish: r0·W(x) / (τ_S (1 + SSB(t)/Bhalf)); SSB = Σ W n_M | total births r0·SSB/(1+SSB/Bhalf); SSB is constant in the window |
| Mortality | (M(x)+F(x))/τ_D; **Z(0) = F(0) = 0** | × e^{−Z}; catch rate F/τ_D·W·n integrates to Baranov |
| Growth (age) | dx/dt = 1/τ_G | every cohort a → a+1; newborns 0 → 1 |
| Removal | x > 30 removed at **all** times (not window-gated) | no plus group |

- Newborns: age 0, immature. They must not die, be fished, mature or count toward SSB/TSB until the growth window moves them to age 1.
- Initial condition: point-mass cohorts at integer ages 1..30 with numbers N0(a). The mature
  fraction before the first maturation window is ω(a−1) to reproduce v7, or 0 for a zero-maturity start.
- Mapping: N_t(a) = n_I + n_M of the cohort at x = a at time t = k (before maturation).
  Y_t = catch accumulated over year k. SSB_t = SSB during the spawning window.

## Known issues in the draft `cod_model.h` (check each one against the library's behaviour)
1. **Window order**: the draft has mortality (0.25,0.5] *before* spawning (0.5,0.75], so SSB is post-mortality. Swap them.
2. **Age cap inside the mortality gate**: `naturalMortalityRate` returns 1e20 for a > amax, but only
   inside the mortality window. Age-31 fish then survive the next maturation and spawning windows and spawn. Remove them at all times, or drop the cohort.
3. **Initial condition**: `init_density = 5e8/x` is a continuous density. It needs to be cohorts at
   integer ages with N.ini/a (or N.ini at age 1 only), matching the R run. `init_category` returns 0
   (all immature). To match v7, start with a fraction ω(a−1) mature.
4. **Fishing not implemented yet**: add F(x)/τ_D in the mortality window with F(0) = 0. The logistic
   selectivity at age 0 is about 0.002, not 0. Add a catch accumulator as an extra state/ODE if the library supports it.
5. **Maturation via the transition matrix**: exact only if the library applies the matrix ONCE per year.
   If it applies it every step within [0, 0.25), the cumulative probability is 1−(1−p)^n. Then use a per-step
   probability 1−(1−p)^{dt/τ_M}, or a hazard. Indexing `ma[a-1]→ma[a]` is already q(x) = p(x−1). ✔
6. **`int(age)` flooring**: after growth an age may be a+1−ε, so `int` gives a. Use `lround(age)`; ages
   are integers outside the growth window.
7. **`fmodf` is single precision**: use `fmod` (double) or compute the phase from the step index. Make
   the window boundaries (`<`, `<=`, `>`) consistent so every step falls in exactly one window, and
   check whether rates are evaluated at step start or step end.
8. **Mortality "correction"** `(exp(4·M·dt)−1)/dt`: exact only for implicit Euler with steps aligned to
   windows. Check the actual scheme. In the math the rate is simply Z/τ_D.
9. **Newborns and TSB**: `lambda_tsb` counts age-0 newborns. Report TSB/SSB at integer times, or exclude x < 1.
10. **Newborn cohort with zero growth**: births happen while dx/dt = 0, so newborns form a point mass
    at x = 0. Check how the library's boundary cohort handles G = 0. It must hold exactly the
    integrated births and move to x = 1 during growth.
11. Birth rate `q*r0*weight*4/(1+ssb/Bhalf)` is correct (τ_S = 1/4), once spawning precedes mortality. ✔
    Also make sure `env->ssb` is up to date during the spawning window (when `computeEnv` is called).
12. Naming clash: in R, `q` is catchability; in C++, `q` is the maturity category. Keep these straight.

## Suggested plan
1. Build and run the library model. Write its outputs at integer times (N by age, SSB, Y, R) to CSV.
2. Add an R or Python comparison script that reads that CSV and compares it with `simulator.7.R`
   (and `check_equivalence.R`'s continuous version) for both initial conditions and h ∈ {0, 0.3}.
3. Bisect the discrepancy: start with h = 0, a single cohort and no spawning (check mortality
   and ageing only), then add maturation, then spawning, then fishing. Compare a per-year error table each time.
4. Fix the issues above. Rerun until the errors are at solver tolerance and shrink as dt or tolerance is tightened.

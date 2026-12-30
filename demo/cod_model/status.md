# Cod model: status

Updated 2026-12-30 on `feature/discrete_state`: `54eb107` (which has the fixes for 6, 7, A, B, D, F and I)
plus uncommitted fishing and catch (issue 4).
Baseline: `HANDOFF_cod_continuous_model.md`. "Issue n" below is its numbering.

The model is `cod_model.h`, driven by `iebt_fish_model.cpp` (solver IEBT, dt = 1/12). Both were moved here from `tests/`,
with the two `analysis_codmodel*.R` scripts, and are now built as a demo, so `make check` no longer runs them:

    make libpspm                                          # from the repository root
    cd demo/cod_model && make && ./iebt_fish_model.exec   # writes its output here

`make demos` also runs it. Run the R scripts from the repository root.

## Summary

- Without fishing, the continuous model now matches the R model (v8-fixed, zero initial maturity) to about
  1e-13 in N, maturity, SSB, TSB and recruits, for 100 years and both initial conditions.
- With fishing, it matches to better than 1e-12 in SSB, TSB, yield, recruits and numbers, for h = 0 to 0.95 and 250 years.
- Fixed so far: 4, 6, 7, 8, A, B, D, F, I.
- Still to do: ogive start (3), and C, E, G, H.

## Handoff issues

| # | Issue | Status | Notes |
|---|---|---|---|
| 1 | Window order | Done | Maturation, spawning, mortality, growth. |
| 2 | Age cap at all times | Done, with a limit | `mortalityRate` returns 1e20 for age > 30 in every window. At dt = 1/4 growth is a single step, so age-31 fish are still present at integer t (SSB 5.6% too high in output). Fine at dt = 1/12. |
| 3 | Initial condition | Partly done | Cohorts are at ages 1..30 with bin width 1, so numbers are right; age-1-only is available via `_IC_AGE1_ONLY_`. All fish start immature, which matches v8-fixed as committed (`MAT[1,]` = 0) but not v7. See the decision below. |
| 4 | Fishing and catch | **Fixed** | See below. |
| 5 | Maturation applied once per year | Done | Solver now has a transition schedule (`ebt_state_transition_dts`, `ebt_state_transition_delay`); the driver sets both to 1 year. |
| 6 | `int(age)` flooring | **Fixed** | `maturation_rate` and `naturalMortalityRate` use `lround(age)`. |
| 7 | `fmodf` and window boundaries | **Fixed** | See below. |
| 8 | Mortality correction | **Fixed** | IEBT uses implicit Euler, for which the correction is exact when steps line up with the windows. Now uses Z = M + F. |
| 9 | Newborns in TSB | Works at integer t | Newborns have reached age 1 by then. TSB inside a year still counts them. |
| 10 | Newborn cohort with zero growth | Works | Births are held in the boundary cohort and move to age 1 exactly. |
| 11 | Birth rate, `env->ssb` timing | Works | `computeEnv` runs at the start of every step, and SSB is constant during spawning. |
| 12 | `q` naming clash | Avoided | In C++ `q` is only the maturity category. Catchability belongs to the effort model, which is not implemented. |

### Issue 4: fishing and catch
- `FishParams` has `h` (default 0), `sel_LF50` and `sel_SF`. F(a) = -log(1-h) S(L(a)), with F = 0 at age 0 and above age 30.
  Effort dynamics are not implemented, as in the R code being compared (`F.real = F.max`).
- Cumulative catch is a system variable (`S.addSystemVariables({0})`, rate set in `SeaEnv::computeEnv`). Yield of a
  year is the difference between two integer times, and equals `summaries$Y`.
- Theory: `cod_model_math.tex`, section "Fishing in the libpspm implementation".
- `iebt_fish_model.exec h1 h2 ...` runs 250 years for each h and writes only `iebt_fishmodel_harvest.txt`.
  Without arguments it runs h = 0 as before, and its output is unchanged.
- `analysis_codmodel_harvest.R` runs that program and the R model, prints the errors and plots the
  results against h. Run it from the repository root.

### Issue 7: what changed
- All four processes use one function, `in_window(t, start, end)`, in double precision. Windows are `[start, end)`
  and rates are evaluated at step start, so every step falls in exactly one window.
- Step starts are matched to window edges with a tolerance of 0.001 dt, because t accumulates rounding errors.
  (A plain switch from `fmodf` to `fmod` gave errors of 90% or more for this reason.)
- A dt that does not divide 1/4 is now a compile error. Before, dt = 1/10 gave SSB errors over 100% with no warning.

## New issues, not in the handoff

| | Issue | Status | Notes |
|---|---|---|---|
| A | `xb = 0.001` put simulated cohorts at age a + 0.001, making SSB 1.5e-4 too high | **Fixed** | `xb` is now 1e-12 (`iebt_fish_model.cpp`). |
| B | `get_transition_matrix` signature mismatch | **Fixed** | The base class now takes `(t, env)`, as the library and cod model already did. dt is not needed: the model gives the matrix per unit time and the solver scales it. `tests/fish_model_test.h` was changed to match. |
| C | `ma[-1]` is read for the age-0 boundary cohort (`maturation_rate` in `cod_model.h`) | Open | Undefined behaviour. Harmless so far because that cohort is empty. |
| D | `save`/`restore` omitted the transition schedule | **Fixed** | The next and last transition times and the index are saved. Save format is now `Solver::v4`; v3 files cannot be read. Control settings are still not saved, so set them again before restoring. |
| E | `check_equivalence.R` does not run | Open | `simulator.8_matprocess_fixed.R` needs `IC_AGE1_ONLY`, which the script never sets. `deSolve` and `here` are not installed here. |
| F | Driver output | **Fixed** | See below. Y is written in the harvest runs only. |
| G | The cod demo has no pass/fail check | Open | The pass/fail check in `iebt_fish_model.cpp` is commented out. |
| H | `step_debug = true` in `solver.tpp` | Open | Debug printing left on for all solvers. |
| I | `restore` did not restore the category, so all fish came back immature | **Fixed** | `Cohort::restore` now calls its own `set_category`, which sets `q`. A cod run saved at t = 20 or 20.5 and restored gives the same SSB as the uninterrupted run at t = 21, 22 and 40. |

### Issue F: new output format
- `iebt_fishmodel_communityprops.txt`: ages 1..30, with U_tot now positive. Initial cohorts are in the right
  class from t = 0. `analysis_codmodel.R` was updated for the new sign.
- `iebt_fishmodel_equil.txt`: now a table with a header, `t ssb tsb R`, replacing the NaN `u0_out` column.
  R at time t is the number at age 1, equal to `summaries$R[t]` in R.
- Both files are written with 15 digits.

## Measurements

Largest relative error against `simulator.8_matprocess_fixed.R` at integer times, 100 years, h = 0, zero initial
maturity, N0 = 5e8/a unless noted. "After" values come from the driver's output files, built in a scratch copy.

| Version | N | SSB | TSB | R |
|---|---|---|---|---|
| Before, dt = 1/12 | 6.5e-1 | 2.8e-2 | 1.1e-2 | not written |
| After, dt = 1/12 | 1.1e-14 | 1.5e-13 | 3.2e-13 | 8.4e-15 |
| After, dt = 1/12, age-1-only start | 1.2e-13 | 2.7e-13 | 7.6e-13 | 1.2e-13 |
| After, dt = 1/8 | 1.2e-14 | 1.7e-13 | 3.3e-13 | 8.8e-15 |
| After, dt = 1/48 | 3.1e-14 | 6.5e-13 | 5.7e-13 | 1.6e-14 |
| After, dt = 1/100 | 9.3e-14 | 3.5e-12 | 3.5e-12 | 8.7e-14 |
| After, dt = 1/4 | 1.2e-14 | 5.6e-2 | 5.0e-2 | 8.8e-15 |

At dt = 1/4 the dynamics are right but reported SSB and TSB include age-31 fish (issue 2).

With fishing (dt = 1/12, h = 0, 0.05, ..., 0.95, 250 years), the largest difference, relative to the largest value in the same run, is:

| SSB | TSB | Y | R | N | Mature fraction |
|---|---|---|---|---|---|
| 6.1e-13 | 5.3e-13 | 6.5e-13 | 4.3e-13 | 6.2e-13 | 4.8e-9 (1e-13 for h <= 0.8) |

- The stock collapses for h > 0.777, and yield is highest near h = 0.2. In collapsed stocks the relative difference in a given year
  can be large, because the solver drops cohorts with less than 1e-10 fish (`ebt_ucut`) and R does not.
- At h = 0.3 and 0.7, dt = 1/8, 1/20 and 1/48 agree with R to 1e-11 or better. At dt = 1/4 yield is right, and SSB and TSB have the
  age-31 problem described above.
- Runs with h = 0.3 saved at four times between t = 20 and 20.625 and restored give the same cumulative catch at t = 40.
  h is not saved, so the species prototype passed to `restore` must have the same h.

Tests (before issue 4, which changed only the cod test): all 42 files compile (12 before) and 41 pass. `ifmu2_equil` fails, as it did before these changes.
The Daphnia and RED demos compile except their `ifmu2_equil.cpp`. That file, and most of `RED_model_nD`, call
functions the solver does not have (such as `resetState`), which is unrelated to this work.
`analysis_codmodel.R` runs on the new output.

In R, v8-fixed matches v7 exactly in N for both initial conditions and h = 0 and 0.3, provided it starts at
the maturity ogive. With the committed zero-maturity start it matches v7 only for the age-1-only case.

Not tested: the deSolve model, and an ogive start in C++.

## Suggested order of remaining fixes

1. C, H: one-line changes.
2. G: turn the R comparison into a pass/fail check, so later changes are guarded.
3. 3: ogive start, then compare with v7.
4. E.

## Decision needed

**Initial maturity**: should the reference start be the ogive (matches v7) or zero (current v8-fixed)?
The first transition is applied at t = 1, not t = 0, so an ogive start here needs a mature fraction of
ω(a), not the ω(a-1) given in the handoff.

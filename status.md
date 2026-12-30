# libpspm: inspection status

Inspected 2026-12-30, branch `feature/discrete_state`, commit `b55ae9f`.
Updated the same day with the fixes to D1, D2, D4, D6, D7, D8, D10 and D11 (commit `3787279`), D12, D15 and T5 (commit `ae3553c`), and S2 (not committed yet).
The cod model has its own log in [demo/cod_model/status.md](demo/cod_model/status.md).

**Scope.** All of `src/` and `include/` was read, except the internals of `lsoda.*`, which were only skimmed. `tests/`, the
demos, the Makefile and the docs were checked for build state and coverage, not line by line. Not checked: the Plant demo, `mcmc.h`
(not used by the library), and models with several size dimensions beyond the existing tests.

**Evidence.** "Measured" means a small test program built against `b55ae9f` showed the problem. "Read" means it was found by
reading or searching the code, and not demonstrated by running it. The test programs are not in the repository.
Descriptions of fixed issues show the state before the fix.

## Summary

- **Discrete transitions now work for any schedule**, except for two pending issues that affect results: newborns in the boundary cohort can miss a transition (D16), and
  event times drift (D5). Both are avoided if insertions and transitions occur together at whole times, as in the cod model. Cohorts are still not merged (D3), which only costs time.
- **The matrix P is now a probability per unit time**, and for a constant P, results no longer depend on the transition interval.
- **The rest of the core has five high-severity bugs** (S1 to S5). They affect density output, `removeSpecies`,
  restoring FMU/IFMU, accumulators in explicit EBT, and LSODA.
- **The test suite is still weak.** Discrete transitions now have a real test, but about 15 of 42 tests cannot fail, and
  `make check` reports success even when a test fails.

**Issues by category and severity.** An issue can have more than one category. Fixed issues are struck through.

| Category | Meaning | High | Medium | Low |
|---|---|---|---|---|
| Numerical | Comes from time stepping or floating-point computation | - | D5, S12 | S14, S20, S21 |
| Feature | Specific to one feature or solver, including coding mistakes there | S1, ~~S2~~, S3, S4, S5 | ~~D7~~, ~~D8~~, S7, S8, S9, S10, S11 | D13, D14, S14, S15, S16, S21, S22 |
| Conceptual | The code misinterprets a quantity or process, or rests on a wrong assumption | ~~D1~~, ~~D2~~, S1, S4 | ~~D4~~, D16, S11 | ~~D10~~, ~~D12~~ |
| Math | A formula or numerical scheme is wrong | ~~D2~~ | S7, S8, S9 | S18, S22 |
| Design | Structure, interface, missing checks, or tests and build | D3, ~~D15~~ | ~~D6~~, ~~D8~~, D9, S6, S13, T1, T2, ~~T5~~ | ~~D11~~, S15, S17, S19, S20, T3, T4 |

## 1. Discrete state transitions (EBT and IEBT)

How it works now: `step_to` ([solver.tpp:15](src/solver.tpp#L15)) stops at each insertion or transition time. At a transition,
`splitCohortsByStateTransition` ([species.tpp:572](src/species.tpp#L572)) asks every cohort except the boundary cohort for its matrix P, converts it to
the interval as P^dt, reduces the cohort in place, and adds one new cohort for each other category that receives density.

Parts that work: matrix orientation (row = from, column = to), conservation of total density when all scaled probabilities are valid, copying of
size and accumulators to the new cohorts, keeping the boundary cohort last, insertion before transition when both fall at exactly the
same time, and saving the schedule.

| ID | Issue | Severity | Category | Possible fixes | Evidence | Status |
|---|---|---|---|---|---|---|
| D1 | **Boundary cohort is split using the wrong size.** It stores π0 = N0 (x - xb), but the split treats this as a size. Population mean size went from 0.76 to 32.6 in a test. Details below. | High | Conceptual | Done: the boundary cohort is skipped, with a TODO in the code. What remains is D16. [species.tpp:534](src/species.tpp#L534) | Measured | **Fixed** |
| D2 | **Scaling P by dt is wrong unless dt = 1.** `I + (P - I) dt` is a first-order approximation. Long intervals give negative densities. Details below. | High | Math, Conceptual | Done: P is the probability per unit time (annual), and the solver uses P^dt. See "Meaning of P" below. [species.tpp:575](src/species.tpp#L575), [transition_matrix.cpp](src/transition_matrix.cpp) | Measured | **Fixed** |
| D3 | **Cohorts multiply and are never merged.** `mergeCohorts_EBT` is empty. Numbers double at each reversible transition. Details below. [species.tpp:554](src/species.tpp#L554), [ebt.cpp:120](src/ebt.cpp#L120) | High | Design | After a transition, merge cohorts with the same category and (nearly) the same size. Keep total density, and density-weighted size and accumulators. | Measured | Pending (low priority: results are not affected) |
| D4 | **First transition is scaled by the delay.** With p = 0.6 per year, it moves 0 for delay 0, 0.15 for delay 0.25, and 1.05 for delay 1.75. A yearly event cannot be placed at another time of year. | Medium | Conceptual | Done: the first interval is the delay, counted from t0, because the initial state gives the categories at t0. The probabilities are P^delay, which stays valid for any delay (D2). Delay 0 therefore moves nothing. [solver.cpp:263](src/solver.cpp#L263) | Measured | **Fixed** |
| D5 | **Event times drift, and events run late.** Times are advanced by repeated addition, and the tolerance is checked only on entry to `step_to`. One `step_to(4)` with events every 0.1 ran 39 transitions and 39 insertions, not 40. Also affects EBT without discrete states, and can trigger D16 (before the fixes, D1). [solver.tpp:36](src/solver.tpp#L36), [solver.tpp:65](src/solver.tpp#L65) | Medium | Numerical | Compute event times as t0 + k dt. Compare times with the tolerance inside the loop. Treat events within it as simultaneous, with insertion first. | Measured | Pending (skipped for now) |
| D6 | **Transitions use an outdated environment and outdated precomputed values.** Both lagged by one solver step. Matters only if the matrix depends on them. | Medium | Design | Done: the environment is updated and a precompute is triggered before each transition, and the matrix call checks `need_precompute`. [ebt.cpp:148](src/ebt.cpp#L148), [cohort.h:108](include/cohort.h#L108) | Measured | **Fixed** |
| D7 | **`init_category` is never called.** All initial cohorts and newborns start in category 0. Blocks the ogive start in the cod model. | Medium | Feature | Done: `init_category` now returns the fraction of the initial population in each category, and initial cohorts are split accordingly. The transition matrix is not used. Newborns start in the category of the prototype individual. See "Starting categories" below. [species.tpp:584](src/species.tpp#L584), [individual_base.h:63](include/individual_base.h#L63) | Measured | **Fixed** |
| D8 | **Other solvers ignore transitions silently** (FMU, IFMU, CM, ICM, ABM). | Medium | Feature, Design | Done: `addSpecies` throws. [solver.cpp:64](src/solver.cpp#L64) | Measured | **Fixed** |
| D9 | **The matrix is not checked.** Rows summing to 0.7 lost 30% of the population silently. A matrix that is too small reads out of bounds. [species.tpp:577](src/species.tpp#L577) | Medium | Design | Check size, range 0 to 1, and row sums. Throw if wrong. Now also throws if the matrix is not square, and if P^dt is not valid for a fractional dt. The rest is not checked. | Measured | Pending |
| D10 | **Newborns get a full interval's transition**, although they have existed for half of it on average. No effect in the cod model. | Low | Conceptual | Done: the interval is limited to the time since the cohort's birth. This is the age of its oldest members, so on average it is still too long by half an insertion interval. [species.tpp:574](src/species.tpp#L574) | Read | **Fixed** |
| D11 | **`Species::setC` bypasses the model's `set_category`.** | Low | Design | Done, because D7 needs it. [species.tpp:184](src/species.tpp#L184) | Measured | **Fixed** |
| D12 | **New cohorts got `birth_time` = transition time**, so the real birth time was lost. Results were not affected. | Low | Conceptual | Done: a new cohort keeps the birth time of the cohort it was split from. [species.tpp:544](src/species.tpp#L544) | Read | **Fixed** |
| D13 | **Restoring a run with several `ebt_state_transition_dts` reads out of bounds** if `control` is not set again. | Low | Feature | Save the schedule settings (with S15), or check the index on restore. | Measured | Pending |
| D14 | **`getDensitySpecies1D` cannot give density for one category.** | Low | Feature | Add an optional category argument. | Read | Pending |
| D15 | **Without `initialize()`, the event schedule was wrong.** The first transition and the first cohort insertion ran at t = 0. `initialize()` is often forgotten: 15 tests and 4 demos did not call it. | High | Design | Done: `step_to` and `save` throw if `initialize()` has not been called, and the call was added to those tests and demos. Restored runs do not need it. [solver.tpp:16](src/solver.tpp#L16) | Measured | **Fixed** |
| D16 | **Newborns in the boundary cohort miss a transition that falls between two insertions**, and this is not made up for later. Left over from D1. Avoided if every transition coincides with an insertion. [species.tpp:525](src/species.tpp#L525) | Medium | Conceptual | Keep one boundary cohort per category. Or realize and insert the boundary cohort before each transition. | Read | Pending (TODO in code) |

### Meaning of P

The model gives P, the probabilities over one unit of time (a year, if time is in years). If transitions occur at constant rates Q, then P = exp(Q), and over an
interval dt the probabilities are exp(Q dt) = **P^dt**. For two categories with an irreversible transition, the probability is 1 - (1 - p)^dt.
Two transitions over dt1 and dt2 then give the same result as one over dt1 + dt2, which the old formula `I + (P - I) dt` did not.

- **Whole dt:** P^dt is a repeated product, valid for every P. For dt = 1, P is used unchanged.
- **Fractional dt:** not every P has a valid P^dt, and the solver then throws an error. A common example is a model with stages 0, 1 and 2 where fish can move
  only one stage per year. Constant rates would let some fish move two stages within a year, so no such rates can give this P.
  Use whole intervals for such a model.

### Starting categories

- **Initial cohorts** are split when the species is added, using the fractions returned by `init_category`. There must be one per category, summing to 1, or the
  solver throws an error. `init_density` gives the density summed over categories. By default, all are in the category of the prototype individual.
- **Newborns** start in the category of the prototype individual from which the species is constructed (`q`, 0 by default), whatever the category of their parents.
- **Existing models:** `init_category` used to return a single category number. Models that override it must now return a vector.

Both this split and the transitions use the same function, `Species::splitCohorts`. They differ only in where the fractions come from.

### Time of the first transition

The first transition occurs at t0 + `ebt_state_transition_delay`, and its interval is that delay, because the initial state gives the categories at t0.
With a delay of 0, it does nothing. If the delay is not set, no transitions occur, even if `dts` is set. For a model with a yearly event partway through the year,
the first event is partial (P^delay). The cod model has a delay of 1, so its first interval is a full year.

t0 can be negative: `initialize(t0)` sets the birth times of the initial cohorts to t0.

### Evidence for D1 to D3 (before the fixes)

**D1.** With a transition halfway between insertions, a boundary cohort of mean size about 0.5 was passed to the model as size 127.5.
The new cohort became a normal cohort of that size. The old one lost density but kept its π0, so its mean size also became wrong.
A model that uses size as an array index would read out of bounds.
It can happen even when the times are meant to coincide: with insertion every 1 and transitions every 0.1, the tenth transition ran at
t = 0.99999999999999989, just before the insertion, and saw size 525 instead of at most 4.5.

**D2.** Fraction still in category 0 after 4 years, with P(0→1) = 0.6 per year (exact 0.0256):

| Interval (years) | 0.25 | 0.5 | 1 | 2 | 4 |
|---|---|---|---|---|---|
| Result | 0.074 | 0.058 | 0.0256 | 0.040 | -1.4 |

At interval 2, total density also grew from 4 to 4.96, because cohorts with negative density are never split (`newU[j] > 0`).

**D3.** Number of cohorts:

| Case | Cohorts |
|---|---|
| Reversible, one initial cohort, 14 transitions | 49,151 |
| Irreversible, two categories, 100 yearly transitions, no mortality | 5,243 (grows with the square of time) |
| Cod model at t = 100 (30 ages) | 267, with up to 11 mature cohorts of the same age. Slower, but still correct |

## 2. Core solvers

| ID | Issue | Severity | Category | Possible fixes | Evidence | Status |
|---|---|---|---|---|---|---|
| S1 | **`getDensitySpecies1D` gives negative density for the largest individuals (EBT, IEBT).** It assumes the first cohort is the largest, but initial cohorts are in ascending order. For a uniform density of 1, the largest class gave -0.12. ABM uses the same line. [state_distribution.cpp:44](src/state_distribution.cpp#L44) | High | Conceptual, Feature | Use `Species::get_maxSize`, which checks every cohort. For EBT and IEBT, realize the boundary cohort first, or skip it. | Measured | Pending |
| S2 | **`removeSpecies` corrupted the remaining species.** The state vector was shortened but not refilled. The integral of size in the remaining species went from 32 to 8 (EBT, IEBT). | High | Feature | Done: the state is rebuilt from the remaining cohorts. Several species can be removed in one call, `removeSpecies({a, b})`. The solver does not free memory: remove species first, then delete them, and only between calls to `step_to`. Tested in `tests/remove_species.cpp`. [solver.cpp:209](src/solver.cpp#L209) | Measured | **Fixed** |
| S3 | **Restoring FMU and IFMU gives wrong integrals.** Grid dimensions are not saved, so cell widths are taken as 1. Birth output was 5 times too high. [species.tpp:744](src/species.tpp#L744) | High | Feature | Save `dim_centres`, `dim_edges` and `n_grid_*`, or recompute them from `x` on restore. | Measured | Pending |
| S4 | **Boundary cohort accumulators are wrong in explicit EBT.** Rates use π0 as the size (as in D1). One that should be 0.25 reached 167. IEBT is right. [ebt.cpp:68](src/ebt.cpp#L68) | High | Conceptual, Feature | Realize the boundary cohort before `accumulatorRates` and restore it after, as IEBT does. | Measured | Pending |
| S5 | **LSODA has a pointer error.** `ncf++` moves the pointer instead of counting the failure, so the failure limit never applies and memory outside the variable is read. [lsoda.cpp:534](src/lsoda.cpp#L534) | High | Feature | Write `(*ncf)++`. | Measured | Pending |
| S6 | **Nested integrals corrupt the EBT boundary cohort.** π0 is backed up in one solver variable, which the inner integral overwrites. Mean newborn size was 0.01, not 0.5. The demos checked do not do this. [solver.cpp:592](src/solver.cpp#L592) | Medium | Design | Keep the backup in a local variable, and skip realizing if already realized. | Measured | Pending |
| S7 | **CM integral above a size larger than every individual is negative** (-2, not 0). [size_integrals.tpp:90](src/size_integrals.tpp#L90) | Medium | Math, Feature | Return 0 if the lower limit is above the largest cohort. | Measured | Pending |
| S8 | **IFMU loses individuals where growth changes sign.** 4% were lost by t = 0.5 with no deaths. A comment says growth must be non-negative, but nothing checks it. [ifmu.cpp:14](src/ifmu.cpp#L14) | Medium | Math, Feature | Build the matrix from fluxes at cell edges, so that what leaves one cell enters the next. Or throw for negative growth. | Measured | Pending |
| S9 | **Zero growth at birth size breaks CM, ICM and FMU.** Boundary density is births / growth. CM and ICM gave 5e19 individuals, and FMU lost the birth. Seasonal growth needs EBT, IEBT or IFMU. [cm.cpp:33](src/cm.cpp#L33), [fmu.cpp:76](src/fmu.cpp#L76) | Medium | Math, Feature | FMU: add the birth flux directly to the first cell. CM, ICM: throw, since the method needs positive growth at birth. | Measured | Pending |
| S10 | **`getDensitySpecies1D` aborts when a grid cell is empty (FMU, IFMU)**, because of 0/0. Seen with FMU. [state_distribution.cpp:134](src/state_distribution.cpp#L134) | Medium | Feature | Use the cell centre instead of the density-weighted mean size. | Measured | Pending |
| S11 | **ABM populations cannot go extinct.** One individual is added for free when all are dead. [abm.cpp:101](src/abm.cpp#L101) | Medium | Conceptual, Feature | Allow an empty population, or subtract the added individual from later births. | Measured | Pending |
| S12 | **NaN rates pass silently.** The step error check ignores NaN (seen with EBT). [rkck45.tpp:21](src/rkck45.tpp#L21) | Medium | Numerical | Throw if the error is not finite. | Measured | Pending |
| S13 | **`step_debug = true` is left on**, so every solver prints at every step. [solver.tpp:20](src/solver.tpp#L20) | Medium | Design | Set to false, or use the existing `debug` flag. | Read | Pending |
| S14 | **`save` uses the stream's precision**, 6 digits by default. Total density differed by about 1e-7 after restoring. | Low | Numerical, Feature | Set 17 digits inside `Solver::save`. | Measured | Pending |
| S15 | **`control` and the ABM random generator are not saved.** | Low | Feature, Design | Save both, with a new format version. | Read | Pending |
| S16 | **RKCK45 saves `t_stop`, which is never set.** Restoring fails if it happens to be NaN. | Low | Feature | Give it a starting value, or remove it. | Read | Pending |
| S17 | **Settings that do nothing:** `max_cohorts`, `ebt_merge_dxcut`, `ode_initial_step_size`, `ode_rk4_stepsize`, `convergence_eps`, `ifmu_order`, `abm_burnin`, `abm_numChains`. `abm_init_on_grid = false` skips ABM initialisation. RKCK45 ignores its absolute tolerance, `ode_eps` applies only after `initialize()`, and LSODA keeps its first tolerance. | Low | Design | Remove or implement each one. Throw for `abm_init_on_grid = false`. Pass the tolerances through. | Read | Pending |
| S18 | **`calc_boundary_u` adds growth rates as integers**, so 0.9 becomes 0. Not called at present. [species.tpp:369](src/species.tpp#L369) | Low | Math | Start the sum from `0.0`, or delete the function. | Read | Pending |
| S19 | **Copying a `Solver` by value** frees the ODE solver twice. | Low | Design | Disable copying, or hold the ODE solver in a smart pointer. | Read | Pending |
| S20 | **Absolute constants depend on units:** `ebt_ucut = 1e-10`, and the 1e-12 added to N0 for the boundary cohort's size. | Low | Numerical, Design | Make the cutoff relative to total density. Test for N0 = 0 instead of adding 1e-12. | Read | Pending |
| S21 | **IEBT throws if π0 is slightly negative**, which rounding or negative growth at birth can cause. [iebt.cpp:150](src/iebt.cpp#L150) | Low | Numerical, Feature | Set tiny negative values to 0, and throw only beyond a tolerance. | Read | Pending |
| S22 | **FMU takes the flow direction at the second cell edge from the first edge.** [fmu.cpp:82](src/fmu.cpp#L82) | Low | Math, Feature | Use `growthArray[1]`. | Read | Pending |

## 3. Tests, build and docs

| ID | Issue | Severity | Category | Possible fixes | Evidence | Status |
|---|---|---|---|---|---|---|
| T1 | **`make check` always succeeds.** The FAIL message hides the exit code from scripts and CI. [Makefile:107](Makefile#L107) | Medium | Design | Print the message, then exit with an error, or count failures and exit at the end. | Measured | Pending |
| T2 | **About 15 of 42 tests cannot fail.** Discrete transitions had no real test. They now have `tests/state_transitions.cpp`, with pass/fail checks. | Medium | Design | Add checks to the 15. | Read | Pending |
| T3 | **Test programs are not rebuilt when only the library changes**, so a test can run against old code. | Low | Design | Make the test programs depend on the library file, as in the cod demo. | Read | Pending |
| T4 | **Outdated files.** 11 of 29 programs in the Daphnia, RED, RED_model_nD and cod folders do not compile (both `ifmu2_equil.cpp` and nine in `RED_model_nD`), mostly because `Solver::resetState` is gone. The README and vignettes describe the old model functions. | Low | Design | Replace `resetState` with `initialize`, or remove the files. Update the docs and add discrete states. | Measured | Pending |
| T5 | **The Plant demos did not compile.** `plant::Plant::q()` clashed with `IndividualBase::q`, the category. | Medium | Design | Done: renamed to `q_leaf()` in the demo. The 9 main demos whose code is up to date compile and run (10 years). `plant_ifmu2_1spp.cpp` and the six programs in `other_tests` still do not compile, because they use old interfaces or missing headers (as in T4). [plant.h:267](demo/Plant_model/include/plant.h#L267) | Measured | **Fixed** |

**Test run with the fixes:** 43 of 43 compile and 42 pass. `ifmu2_equil` "fails" only because its checks are commented out and it always returns 1.
Before the fixes, AddressSanitizer and UndefinedBehaviorSanitizer
found only S5. With the fixes, only the new transition test was run with them, and it is clean.

## Effect on the cod model

The model now starts at the maturity ogive, through `init_category`. This is the same as `MAT[1,]<-mat` in the R model.
That line is now enabled in `simulator.8_matprocess_fixed.R`. SSB, TSB, R and Y agree at all 250 time steps, for h = 0, 0.2 and 0.5
(largest difference 6e-13 of the maximum).

The other fixes did not change the cod output: before the change of starting maturity, it was identical to the output of `b55ae9f`.

The maturation matrix is nonzero only in the first quarter of the year, so the model still needs one transition per year, in that window.

## Suggested order of remaining fixes

1. T1: make `make check` fail properly.
2. D16 with D5: transitions that do not coincide with insertions.
3. D9 and D13.
4. One- or few-line fixes: S1, S5, S7, S13.
5. S3, S4, S6.
6. The rest as needed. D3 (merging) is low priority.

# VFI Toolkit — test coverage

The doc opens with a **suite index** that lists every bank and sub-bank in five tables: FHorz
stationary, InfHorz stationary, transition paths, calibration + estimation, and other. Each row
gives the bank's part count, its latest evidence and its git state. After the index come the
detailed sections, which cover the FHorz stationary banks, the InfHorz stationary banks, the
general-equilibrium banks and the transition-path banks (FHorz and InfHorz). The calibration,
estimation and discretization banks have index rows only.

Last updated: 2026-12-03 (the FHorz withUncertainTransitionPath part 14, local search with semiz; 2026-12-02 the InfHorz withUncertainTransitionPath rows and section, part 12; 2026-11-26 the FHorz ones, part 13; 2026-11-06 its parts 1-12; 2026-11-05 the InfHorz ones; everything else was surveyed 2026-10-27)

## Suite index

How to read the *latest evidence* column:

- **Source.** Taken from the `CoreSummary` per-part lines (`doPart(N): ... X checks, Y failed`)
  in the current diary. If a later partial run overwrote the diary, the figures come from an
  archived diary in `TestOutput/` or from the commit message that recorded the GPU run, and the
  commit hash is given.
- **Partial runs.** Most current diaries cover only the parts that were re-run last. A bank whose
  diary shows parts 12–13 has *not* gone red on parts 1–11; they simply weren't in that run.
- **Older diaries.** Diaries written before `CoreSummary` existed (late September) have no
  per-part lines and are marked *pre-CoreSummary*.
- **`failed`.** Copied as printed, not re-diagnosed. The known benign case is the DC2A exact-tie
  artefact (Policy off by one index with `max|dV|=0`; see the QH ExpAsset entry under Known open
  items). Read the `[diag]` lines before treating a count of 1 or 3 as a defect.
- **Surveyed 2026-10-27** from the working tree: diaries, driver `doPart` vectors and
  `git status`.

### FHorz stationary

| bank | sub-bank | parts | latest evidence | git |
|---|---|---|---|---|
| CoreFHorzTests | — | 13 | parts 12–13 2026-10-14: 3143 checks, 0 failed; part 10 2026-10-03: 2569, 0 | committed |
| | withQuasiHyperbolicDiscounting | 9 | all 9, 2026-09-23: 4464, 0 | committed |
| | withEpsteinZinPreferences | 7 | all 7, 2026-09-23: 4332, 0 | committed |
| | withAmbiguityAversion | 4 | all 4, 2026-09-23: 428, 0 | committed |
| | withGulPesendorferPrefs | 8 | all 8, 2026-09-23: 1034, 0 | committed |
| | withRankDependent | 2 | part 1 2026-12-10: 226, 0; part 2 2026-12-10: 80, 0 | committed |
| CoreFHorzExpAssetTests | — | 19 | full run 2026-10-01 (`ef38eea`): 2446, 1 (fig 42 DC2A tie); the five with2A2 parts 930, 0 | committed |
| | withQuasiHyperbolicDiscounting | 6 | part 6, 2026-10-02: 783, 3; parts 1–5 pre-CoreSummary | driver modified |
| | withGulPesendorferPrefs | 3 | all 3, 2026-09-25: 506, 0 | committed |
| CoreFHorzExpAssetUTests | — | 19 | 2026-10-14 (`6fc8053`): parts 15–19 700, 0; parts 1–14 1455, 1 (DC2A tie). Diary holds only the 1–14 run | committed |
| | withQuasiHyperbolicDiscounting | 6 | parts 5–6, 2026-10-02: 1536, 4; parts 1–4 pre-CoreSummary | driver modified |
| CoreFHorzExpAsseteTests | — | 16 | 2026-10-12 (`d7f06e7`): parts 1–11 856, 0; parts 12–16 580, 0 | committed |
| | withQuasiHyperbolicDiscounting | 4 | parts 1–2 2026-09-25: 1808, 0; parts 3–4 2026-10-02: 1336, 0 | committed |
| CoreFHorzExpAssetzTests | — | 17 | all 17, 2026-10-12 (`b0f782e`): 1539, 0 | committed |
| | withQuasiHyperbolicDiscounting | 3 | parts 1–2 2026-09-26: 1808, 0; part 3 2026-10-02: 1224, 0 | committed |
| CoreFHorzExpAssetzeTests | — | 16 | 2026-10-02 (`79e89f7`): parts 1–10 494, 0; parts 12–16 352, 0; part 11 left off (fig 12 OOM) | driver modified |
| | withQuasiHyperbolicDiscounting | 2 | both, 2026-10-02: 1800, 0 | committed |
| CoreFHorzExpAssetsemizTests | — | 9 | parts 7–9 2026-10-16 (`f3837fe`): 574, 0; parts 5–6 2026-10-16: 327, 1. Parts 1–4 and 5–6 need separate MATLAB sessions (memory ceiling, `39940a0`) | committed |
| | withQuasiHyperbolicDiscounting | 3 | parts 1–2 2026-09-26: 1808, 0; part 3 2026-10-02: 1336, 1 | driver modified |
| CoreFHorzRiskyAssetTests | — | 6 | parts 1–3 2026-09-29: 472, 0; parts 4–6 2026-10-02: 939, 0 | committed |
| | withEpsteinZinPreferences | 4 | all 4, 2026-09-23: 7233, 0 | committed |
| | withAmbiguityAversion | 2 | both, 2026-09-23: 220, 0 | committed |
| CoreFHorzResidAssetTests | — | 6 | all 6 in one run, 2026-12-10: 681, 0 | committed (`060f42b`) |
| | withRankDependent | 2 | part 1 2026-12-11: 316, 0; part 2 2026-12-11: 23, 0 | committed (`24e3017`) |
| CoreFHorzPTypeTests | — | 21 | every part has a 0-failed run: 1–8 and 10–19 2026-09-30, 20–21 2026-10-03, 9 2026-10-16 | committed |

### InfHorz stationary

| bank | sub-bank | parts | latest evidence | git |
|---|---|---|---|---|
| CoreInfHorzTests | — | 11 | parts 1, 2, 9, 2026-10-27: 178, 0 | committed |
| | withQuasiHyperbolicDiscounting | 6 | all 6, 2026-10-27: 253, 0 | committed |
| | with_CoreInfHorzVFIAlgoTests | 11 | parts 1, 2, 8, 9, 11, 2026-10-27: 3649, 0 | committed |
| | withEntryExit | 3 (2 on) | parts 2–3, 2026-10-12: 18, **3 (part 2, GE entry/exit, fig 5)** | committed |
| | withEpsteinZinPreferences | 8 | all 8, 2026-10-28: 568, 0 | committed |
| CoreInfHorzPTypeTests | — | 15 | parts 12, 14, 15, 2026-10-12: 118, 0 | committed |
| CoreInfHorzInheritAssetTests | — | 5 | parts 1–4, 2026-11-30: 139, 0; part 5, 2026-11-30: 82, 0 | committed |

### Transition paths (FHorz and InfHorz)

All of these banks now live in **`TransitionPaths/`**, together with the four transition-path
proposal notes. They were moved there on 2026-12-08, and every `addpath` to `SharedSubcodes` gained one
extra `../`. Paths between the transition-path banks were already relative to each other and did not
change. `RunTPathBanks.m` stays at the top of `vfitoolkitTests/`; its bank list now starts each path
with `TransitionPaths/`.

The `check sites` column counts `fprintf` lines containing `should be` in the bank's own files.
This is a static count: a check inside a loop runs more than once.

| bank | sub-bank | parts | check sites | of which `close to zero` | latest evidence | git |
|---|---|---|---|---|---|---|
| CoreFHorzTPathTests | — | 13 | — | — | all 13, 2026-10-29: 1814, 0 | committed |
| | withQuasiHyperbolicDiscounting | 3 | 446 | 32 | all 3, 2026-10-23: 486, 0 | committed |
| | with_CoreFHorzTPathAlgoTests | 2 | 29 | 2 | both, 2026-10-26: 101, **1** (part 1) | committed |
| | doParts 12-13 (was CoreFHorzTPathTwoEndoTests) | 2 | 256 | 16 | first run 2026-10-28, again in the full run 2026-10-29: 256, 0 | committed |
| | withUncertainTransitionPath | 14 | 239 | 0 | all 12, 2026-11-06: 235, 1 (part 12, a missing option default, fixed); part 12 again 2026-11-09: 33, 0; parts 1-12 again 2026-11-13 green; part 13 (semiz) 2026-11-26: 45, 0; parts 7, 13, 14 (local search with semiz) 2026-12-03: 108, 0 | committed |
| CoreFHorzTPathExpAssetTests | — | 2 | 261 | 16 | 2026-10-23: **dies in doPart(1)**, GPU OOM in `AgentDistOnTransPath_Case1_FHorz` (`repelem` of `a2primeIndexesPath`) | committed |
| CoreFHorzTPathExpAssetzTests | — | 3 | 173 | 8 | 2026-10-23: **dies in doPart(1)**, the same OOM | committed |
| CoreFHorzTPathRiskyAssetTests | — | 5 | 422 | 16 | **never run** | **untracked** |
| CoreFHorzTPathPTypeTests | — | 13 | 160 | 9 | run in progress 2026-10-27 (past doPart(12) at 10:34); no closing banner yet | modified, 2 subcodes untracked |
| | with_CoreFHorzTPathPTypeAlgoTests | 3 | 30 | 2 | all 3, 2026-10-27: 84, 0 | committed |
| CoreInfHorzTPathTests | — | 6 (5 on) | 737 | 97 | parts 4–5, 2026-10-13: 117, 0 | committed |
| | with_CoreInfHorzTPathAlgoTests | 2 | 57 | 5 | both, 2026-10-06: 96, **12** (part 1) | driver modified |
| | withUncertainTransitionPath | 12 | 221 | 0 | all 11, 2026-11-05: 261, 0; all 12 (part 12 semiz) 2026-12-02: 305, 0 | committed |
| **total** | | | **3667** | **235** | | |

### Calibration and estimation

All of these banks now live in **`CalibAndEstim/`**. They were moved there on 2026-10-27, and
every `addpath` reaching outside that folder (to `SharedSubcodes`, the Core return functions and
setups) gained one extra `../`. Paths between the Calib and Estim banks were already relative to
each other and did not change. The git column below describes the files themselves; the move is
staged as renames and has not been committed yet.

| bank | sub-bank | parts | latest evidence | git |
|---|---|---|---|---|
| CalibFHorzTests | — | 11 | parts 8, 11, 2026-10-14: 89, 0 | committed |
| CalibFHorzPTypeTests | — | 11 | parts 8, 11, 2026-10-14: 86, 0 | driver modified |
| CalibInfHorzTests | — | 7 | parts 1–6, 2026-10-13: 163, 0 | committed |
| CalibInfHorzPTypeTests | — | 6 | parts 1–5, 2026-10-13: 144, 0 | committed |
| CalibStationaryGeneralEqmTests | — | 11 (1 on) | part 11, 2026-10-22: 18, **1** | **untracked** |
| EstimFHorzTests | — | 14 | part 8, 2026-10-23: 9, 0 | committed |
| | withMaxLikelihood | 10 | all 10, 2026-10-16: 204, 0 | committed |
| EstimFHorzPTypeTests | — | 11 | part 7, 2026-10-23: 9, 0 | committed |
| | withMaxLikelihood | 3 | all 3, 2026-10-16: 53, 0 | committed |

### Other

| bank | parts | latest evidence | git |
|---|---|---|---|
| CoreStationaryGeneralEqm | 18 | all 18, diary `_allparts_2026-10-09b`: 137, **2** (parts 2 and 6, fminalgo agreement) | committed |
| DiscretizationMethodTests | 12 (10 on) | 2026-09-20, pre-CoreSummary banner: 3380, **7** (accuracy bars; the diary lists all seven) | driver modified, P11_CIR untracked |

## CoreFHorzTests + the ExpAsset family + RiskyAsset + ResidAsset

**Recounted 2026-10-27, adding a `with2A2` column** for the two-experience-asset tier, which
landed in all six ExpAsset families between 2026-10-01 and 2026-10-16. Tiers are attributed by
**the driver `doPart` section that calls the subcode**, and that applies to cross-tests too, because
all of a bank's cross-tests share one `CrossTests/` directory. Two consequences:

- **ExpAsset and ExpAssetU** move 4 cross-tests from withA1 to noa1. These are the
  `CrossTests4_{nod1,d1}_{nosemiz,semiz}` files: the noa1 parts call them, but they were counted
  as withA1 because their names have no `_noa1_`. Neither bank's total changes.
- **ExpAssetz parts 9–12** are with2A1 even though the driver's part map labels them "withA1".
  The subcodes are `..._with2A1`. They are counted as with2A here, as before.

In the with2A column, `(n OOM)` means n of the tier's variant calls are commented out in the
driver because they run out of GPU memory. They are counted, but have never run.

| bank | noa1 | withA1 | with2A | with2A2 | var | x-tests | panel vs dist | V_Jplus1 | core raws | QH | EZ | AA | GP |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| CoreFHorzTests | — | 16+6x | 16+4x | — | 32 | 10 | 32/32 | 32 + 32 QH + 16 EZ | 142 | 42 | 24 | 16 | 40 |
| ExpAsset | 16+14x | 16+10x | 16+2x (4 OOM) | 32+8x | 80 | 34 | 80/80 | 80 + 48 QH | 128 | 48 | — | — | 18 |
| ExpAssetU | 16+14x | 16+10x | 16+2x (5 OOM) | 32+8x | 80 | 34 | 80/80 | 80 + 48 QH | 128 | 48 | — | — | — |
| ExpAssete | 8+16x | 8+8x | 8+2x (1 OOM) | 16+8x | 40 | 34 | 40/40 | 40 + 24 QH | 64 | 24 | — | — | — |
| ExpAssetz | 8+16x | 8+8x | 8+4x (1 OOM) | 16+8x | 40 | 36 | 40/40 | 40 + 24 QH | 64 | 24 | — | — | — |
| ExpAssetze | 4+4x | 4+16x | 4+2x (1 OOM) | 8+8x | 20 | 30 | 20/20 | 20 + 12 QH | 32 | 12 | — | — | — |
| ExpAssetsemiz | 8+4x | 8+6x | 8+2x (1 OOM) | 16+6x | 40 | 18 | 40/40 | 40 + 24 QH | 64 | 24 | — | — | — |
| RiskyAsset | 16+0x | 16+25x | 16+4x | — | 48 | 29 | 48/48 | 32 + 32 EZ | 128 | none | 50 | — | — |
| ResidAsset | n/a | 16+22x | — | — | 16 | 22 | 16/16 | 16 | 32 ‡‡ | none | — | — | — |
| **total** | | | | | **396** | **247** | **396/396** | **640** | | **222** | **74** | **16** | **58** |

643 subtests in the main banks, plus 222 QH, 74 EZ, 16 AA and 58 GP = **1013**. Of the
643, with2A2 accounts for 166: 120 variants and 46 cross-tests. Before this recount the table
said 789, which did not count GP at all. Without GP the comparable figure is 955.

The with2A2 tier added **no new core raws**. Each existing raw handles `l_a2==2` in its own
branches, so the raw-count table further down is unchanged. **The QH mirrors have no with2A2
tier yet.** That is the last item in the with2A2 programme.

Every with2A2 variant carries a `V_Jplus1` block and a panel-vs-dist comparison. That accounts for
the whole 520 → 640 rise in the V_Jplus1 column (+120).

**Every experience-asset family now has a QH mirror with a solver behind it, and every mirror is
complete at raw level.** ExpAssetU (48) and ExpAssetsemiz (24) were the last two showing `none`;
both are implemented and have run. ExpAssetz and ExpAssetze were the last two whose mirrors were
short of a full raw set — the missing nosemiz 1A tiers landed in `6031762b` (2026-09-01) and both
banks are green. All six families now sit at exactly 2× their core raw count.

‡‡ 32 raw files covering all 64 (shock/decision × solver tier) combinations: the `_e` raws handle
both noz and z, and the SemiExo `_ze` raws handle every combination of with/without z and e.
See below.

**The RiskyAsset with2A tier is complete and GPU-green** (2026-08-19).

All 48 2A raws exist — `{DC2A, GI2A, DC2A_GI2A}` × `{nosemiz, SemiExo}` × 8 shock/decision
combinations — plus 2A routing in all six tier dispatchers. Figs 33–48 ran **754 checks with every
exact check zero**: 64 DC2A, 32 GI2A, 64 DC2A_GI2A, 432 lowmemory-ladder, and the 4
degenerate-`a1_2` cross-tests. The only non-zeros are the 32 `StationaryDist with/without grid
interp … close to zero` convergence lines, which are not exact checks.

This closes the gap that used to be the entire difference between ExperienceAsset's core raws and
RiskyAsset's: both families now stand at **128 core raws**.

Supporting toolkit changes made along the way, all of them general rather than RiskyAsset-specific:

- `CreateReturnFnMatrix_Case2_Disc{,_e,_noz}` extended from `l_d<=4` to `l_d<=6`. The *base* raws
  pack `a1` into the d slot, so each extra `a1` dimension costs a d slot and
  `[d1,d3,d4,a1_1,a1_2]`=5 was blocked. (`l_d==6` is still unreachable until
  `SubCodes/CreateGridvals.m` gains an `l_x==6` case.)
- `EvalFnOnSimPanelIndex` gained an `l_daprime==6` block plus an `else` guard. `l_daprime` is
  `length(n_d)+length(n_aprime)`, so any model with four decision variables and two chosen assets
  reaches 6; previously it fell through with `Values` unassigned, which surfaced as a confusing
  error from the caller rather than an unsupported-case message.
- `UnKronPolicyIndexes6_FHorz_{z,z_e}` added, and all six 2A tiers now store `a1_1prime` and
  `a1_2prime` as **separate** Policy channels. Two SemiExo tiers briefly used a joint channel;
  both conventions produce the identical unkronned Policy, so this was consistency, not a fix.
- `level1n=min(level1n,n_a1)` → `n_a1(1)` in the 4 DC/DC_GI dispatchers (a vector `level1n` was a
  real bug), and `if n_a1>0` → `if prod(n_a1)>0` in `ValueFnIter_FHorz_RiskyAsset.m`.

`ValueFnFromPolicy` needed no 2A work — it was already generic.

Directory-name trap when recounting: the baseline uses `With2A_subcodes`, the ExpAsset family
uses `With2A1_subcodes`. A tier rule that matches only one spelling silently collapses the
baseline's 16 `with2A` variants into `withA1`.

## ResidAsset — written test-first (2026-08-25), green 2026-12-10

`CoreFHorzResidAssetTests` exists: **70 files, 16 variants, 22 cross-tests, 661 exact checks**,
figures 1–16. It was written before most of its solver existed (4 of the 64 raws). The rest of
the solver and all the downstream support were written against it in 2026-12 (toolkit `5b540514`,
bank `060f42b`), and **all six parts ran green in one GPU run on 2026-12-10: 681 checks, 0 failed;
629 of the 661 identities exactly zero, the other 32 below 1e-10** (largest 3.6e-12, cross-test 4
with GI). The 20 checks beyond the 661 are the 16 `close to zero` lines and 4 flags.

| | |
|---|---|
| exact checks in the 16 variants | 528 |
| exact checks in the 22 cross-tests | 133 |
| of which `V_Jplus1` | 240 |
| of which the `lowmemory` ladder | 304 |
| `close to zero` convergence lines | 16 |
| anti-vacuity guards | 16 |

Before this bank, *every* residual-asset solve errored: `CreateResidualAssetFnMatrix_Case1` used
`d_gridvals` before defining it, live in the working tree for months because the family had no
tests. Building against the bank also found a real economics bug: the original z raws evaluated
`rprime` at *next* period's z (they interpolated with `rprime` indexed at `zprime` before taking
the expectation), so `LifeCycleModel38`'s answers were wrong whenever `rprimeFn` depends on z.
The `ValueFnFromPolicy` checks with z are what pin the fix: V from Policy reproduces V exactly only
when both evaluate `rprime` at this period's z.

### Why there is no noa1 tier

`rprimeFn` is a function of `(d, a1prime, a1, ...)`, so the residual asset is the residual of the
standard asset's *choice* and there has to be a standard asset for it to be a residual of. With
`isscalar(n_a)` the dispatcher sets `n_a1=0`, `N_a=prod(0)=0`, and the return-fn matrix
collapses. Structural, like `CoreFHorzTests` — not a missing raw. `with2A1` is deferred.

### What the bank needed, and what was built (2026-12)

| | before | now |
|---|---|---|
| VFI raws | 2 (`_raw`, `_nod_raw`), z only, base only | 32 files covering all 64 combinations |
| solver tiers | base only | base, DC1, GI1, DC1_GI1 |
| `z` | mandatory (explicit `error`) | optional |
| `e` | raw calls commented out | supported (`_e` raws, with or without z) |
| `semiz` | nothing | supported (`ResidAssetSemiExo/*_ze_raw`, with or without z and e) |
| `lowmemory` | 0 and 1, no `else` | 0–3; loops over blocks of the exogenous state, so every level gives exactly the same answer |
| SimPanel | none | `SimPanelIndexes_FHorz_ResidAsset`, every combination incl. GI |
| `ValueFnFromPolicy` | no `residualasset` branch | `ValueFnFromPolicy_FHorz_ResidAsset` (+ `_ze`), incl. GI |
| StationaryDist | `z`/`e`; errors on `N_z==0` and on `gridinterplayer==1` | all combinations + GI (semiz via the SemiExo nProbs iterations) |

64 = 8 shock/decision combos × {base, DC1, GI1, DC1_GI1} × {nosemiz, SemiExo}, which is exact
parity with ExperienceAsset's own withA1 tier (64 of its 128).

How the raws work: the exogenous state is one joint `S=(semiz,z,e)`. The expectation of next
period V is taken over `eprime`, then over `(semiz,z)prime` (semiz transitions given `dsemiz`), and
only then interpolated onto `rprime=rprimeFn(d,a1prime,a1,S)` at this period's S. DC is on `a1` for
each `(r,S)`; the GI layer evaluates `rprime` at the fine `a1prime` (`CreateResidualAssetFnMatrix_GI`)
and interpolates V in `a1prime` then `r`, which is also what StationaryDist and SimPanel use. The `_e`
and `_ze` raws were generated from one template, so the four tiers share their arithmetic exactly.

### The cross-tests, and why this bank leans on them

The bank was written when there was one solver tier and a one-step `lowmemory` ladder, so the
oracles were designed to do the work here more than in any other bank:

| # | test | files | checks |
|---|---|---|---|
| 1 | z as e (and z/e halves) | 4 | 36 |
| 2 | semiz as z | 2 | 6 |
| 3 | single-point z vs genuine noz | 4 | 12 |
| 4 | **ResidAsset vs ExperienceAsset** | 4 | 48 |
| 5 | plain vs frozen residual asset | 4 | 16 |
| 6 | rprime-on-grid vs two-endogenous-state | 2 | 9 |
| 7 | degenerate semiz vs nosemiz | 2 | 6 |

Cross-test 4 is the load-bearing one. `rprimeFn` cannot see `r` and `aprimeFn(d2,a2)` can see
`a2`, so the two families do not nest in general — **but they coincide exactly when the
transition is memoryless**, i.e. `phi1*(1-d2)` on both sides. Both then map `d2` to the same
value by the same lower-point-plus-probability scheme, share the same ReturnFn (`r` and `a2`
occupy the same argument slot), and produce the same Policy channels. It runs at all four solver
tiers, so it is also the acceptance test for each tier of raws. As of 2026-12-10 it is exactly 0 at
the base and DC tiers and 1e-13 to 4e-12 with GI and DC+GI: with GI the two families interpolate in
a different order, so rounding-level differences are expected there. Anything much above that, diff
`CreateResidualAssetFnMatrix_Case1` against `CreateExperienceAssetFnMatrix_Case1` first: they are
separate code computing the same weights.

### Conventions this bank pins down

- **`ReturnFn(d..., a1prime, a1, r, semiz, z, e, params...)`** and **`rprimeFn` = the same list
  minus `r`.** That absence is the family's defining feature. `semiz` and `e` must both be
  inputs, because `r` is a budget residual and both shift the budget. The
  `rprimeFnParamNames` split is `(l_d+l_a1+l_a1+l_semiz+l_z+l_e)` everywhere (VFI,
  ValueFnFromPolicy, StationaryDist and SimPanel each keep their own copy).
- **The residual asset has no decision of its own.** No `d2` analog: `n_d` is `0` / `d1` /
  `dsemiz` / `[d1,dsemiz]`, semiz decision last. `nod1_noz_noe_nosemiz` has no `d` at all.
- **`n_r>=2` is required** — `r_griddiff=r_grid(2:end)-r_grid(1:end-1)` is empty at `n_r=1`. The
  single-point-degenerate trick that works for `z` does not work for `r`, which is why
  cross-test 5 freezes `rprimeFn` rather than shrinking the grid.
- **`rprime` depends on `a1prime`**, so the arrays scale with `n_a(1)` **squared** — ExpAsset's
  `aprimeFn` arrays scale with `n_d2*n_a2`. `n_a_big` is 151, not the 1001 the ExpAsset bank
  uses. `d1_z_e_semiz` was the expected OOM point; it ran without trouble on 2026-12-10.
- **The anti-vacuity guard is new here and worth copying.** `habit=0.2` is what makes the
  residual asset payoff-relevant; without it `V` would not vary in `r` and all 661 checks would
  pass on a degenerate model. Every variant prints `Residual asset matters, this should be well
  above zero`, filtered to finite entries because `c > habit*clag` creates real `-Inf` regions.
  The RiskyAsset bank's vacuous `d2recon` calibration is the cautionary case this guards against.

### ResidAsset with RankDependentEUtility — written test-first, green 2026-12-11

Sub-bank `CoreFHorzResidAssetTests/withRankDependent/` (toolkit `52e7f681`, tests `24e3017`; proposal
`CoreFHorzResidAssetRankDepTests_proposal.md`). **339 checks, 0 failed**: part 1 316, part 2 23.
V and Policy only, per the exotic-preferences convention (the distribution, stats and SimPanel use
the objective `pi_z`/`pi_e`, so they are the residual-asset code the main bank already tests).

- **Part 1, six variants** — `{nod1,d1} × {z_noe, noz_e, z_e}` (at least one shock: there has to be
  a lottery to weight; semiz is refused). Each runs plain/DC/GI/DC+GI and checks DC vs plain and
  DC+GI vs GI, "residual asset matters", `lowmemory` 1 (and 2 for `z_e`), `ValueFnFromPolicy` (plain
  and GI), the identity `w(p)=p` vs `exoticpreferences='None'`, pessimism `w(p)=p^2` well away
  from it, and `V_Jplus1`.
- **Part 2, special tests** — frozen residual asset vs plain RDEU (4 methods, V and Policy); a
  hand-written one-period loop (toolkit agrees to `3.6e-15`); a discriminator showing that ranking
  at the `r` grid points and then interpolating would differ (`6.6e-2`); zero vs positive
  probability `-Inf`; five refusals.
- **The order is interpolate onto `rprime` for each `(zprime,eprime)`, then rank and weight** —
  the exact model. `rprime` depends on the choice and on this period's `(z,e)`, so there is one
  sort per `(d,a1prime,a1,z,e)`; under GI the sort is at the fine `a1prime`.
- **Discriminator lesson.** Within one ranking RDEU is linear in the outcomes, so the two orders
  agree exactly whenever both ends of an `r` interval rank `zprime` the same way. The first version
  of the test flipped the ranking once, *at* a grid point, and the two agreed to `2.2e-16`; the
  test value now alternates `(-1)^kk` so the ranking flips inside every interval.
- **Raws:** 8 in `ValueFnIter/FHorz/ResidualAsset/RankDependentEUtility/` (`{plain,DC1,GI1,DC1_GI1} ×
  {d1,nod1}`, each handling z and/or e), not in the raw-count table below, which has no RDEU
  column. Still refused: semiz, and more than one standard endogenous state alongside the residual
  asset.


### Column meanings

- **noa1 / withA1 / with2A** — the three asset tiers. `noa1` does not apply to the baseline,
  nor to ResidAsset (`n/a` in both cases, rather than `0`).
  Variant counts are uniform within a bank by construction: 16 per tier where three shock
  axes are free (`{nod,d} × {noz,z} × {noe,e}`, doubled for semiz), 8 where the family's
  driving shock fixes one axis, 4 for ExpAssetze where both `z` and `e` are mandatory.
- **panel vs dist** — variants that simulate a panel *and* compare it against the agent
  distribution (`AgeConditionalStats` / `AllStats`). Cross-tests are excluded: they assert
  bit-exact V/Policy/Dist agreement, which a Monte-Carlo panel cannot improve on.
  These are printed side-by-side rows, eyeballed, not thresholded assertions.
- **V_Jplus1** — subcodes that exercise the terminal-condition branch.
- **core raws** — solver raws in the family, excluding exotic-preference variants
  (which the QH/EZ/AA mirrors cover). This is the surface the main bank dispatches into.
- **QH / EZ / AA** — subtests in the bank's `withQuasiHyperbolicDiscounting` /
  `withEpsteinZinPreferences` / `withAmbiguityAversion` mirror. `—` means no mirror. (No `⚠`
  remains anywhere: the last test-first QH bank, ExpAsset, got its solver on 2026-08-22, and the
  AA mirror got its solver on 2026-09-01 and its with2A tier on 2026-09-02 — see the
  AmbiguityAversion section. AA is 16 rather than a QH-style 42 because ambiguity has no noz+noe
  variant (deliberately an error) and no semiz tier (deferred by design, not test-first); its
  with2A tier is 6+2x rather than 8+2x for the same noz+noe reason.)

### Scope of the exotic-preference mirrors

**The QH and EZ mirrors only need to test `V` and `Policy`.** That is the design principle,
and it is why the blank `panel vs dist` entries for those mirrors are not a coverage hole.

Alternative preferences change how the value function is formed, and so they change `Policy`.
They change nothing downstream of it. Every other model object — the agent distribution, the
panel simulation, and all model statistics — is computed *from* `Policy` by code that never
sees `vfoptions.exoticpreferences`. So once a QH or EZ subtest has established that `V` and
`Policy` are right, the whole downstream chain is already covered by the baseline
exponential-discounting / von-Neumann-Morgenstern banks, which exercise that same code on the
same shapes. Adding dist/panel/stats blocks to a QH or EZ subtest re-tests baseline code at
exotic-preference prices rather than extending coverage.

The exception is `ValueFnFromPolicy`, which *does* have to know the preference type — hence
its heavy use in the QH mirror (141 of 155 files), including the `Valt` reconstruction oracle
for Naive.

#### What the mirrors actually contain today

Panel simulation is absent everywhere — `SimPanelValues` appears in 0 of 155 QH, 0 of 220
EZ and 0 of 17 AA subcodes. Dist-derived output is not absent, but it is confined to two banks (TPath banks
excluded throughout):

| mirror / bank | files | asserted | displayed |
|---|---|---|---|
| QH — CoreFHorzTests | 43 | 120 | 512 |
| QH — ExpAsset, ExpAssete, ExpAssetz, ExpAssetze | 112 | **0** | **0** |
| EZ — CoreFHorzTests | 73 | 120 | 384 |
| EZ — RiskyAsset | 147 | 100 | 240 |
| AA — CoreFHorzTests | 17 | 12 | 96 |

*asserted* = `fprintf` checks whose compared value is dist-derived. *displayed* = unsuppressed
`[...]` rows that dump moments to screen with no assertion.

**The four ExpAsset-family QH mirrors already follow the principle exactly** — no dist, no
stats, no display, only `V` / `Policy` / `ValueFnFromPolicy`. The older baseline mirrors and
the RiskyAsset EZ bank predate it.

What the asserted checks compare:

- **`StationaryDist` across solver tiers** (64 QH / 96 EZ) — `StationaryDist with/without grid
  interp, this should be close to zero`, on a deliberately big `a_grid`. Base vs GI and DC vs
  DC+GI, i.e. a solver-tier comparison, not a validation of the distribution code.
- **`StationaryDist` in cross-tests** (56 QH / 112 EZ) — `z as e`, `z and e 1/2`, `semiz as z`,
  `single-point z vs no z`, `(z,e) vs merged joint-markov`, `plainvswithA1`, `semizasz`. Two
  formulations that should coincide, compared on the dist as well as on `V`/`Policy`.
- **`AllStats.Mean`** — only 12 lines, all EZ `CrossTest plainvswithA1`.
- **`LifeCycleProfiles` / `AgeConditionalStats` are never asserted anywhere.** They feed
  figures (160 QH / 312 EZ `plot`/`subplot` calls) and the displayed rows.

The displayed rows are four shapes in QH, repeated 128× each — `[AllStatsN.assets.Mean,
AllStatsM.assets.Mean]`, `[AllStatsN.earnings.Gini, …]`, `[AgeConditionalStatsN.earnings.Mean;
…]`, `[AgeConditionalStatsN.assets.StdDeviation; …]` — under the heading `With/without grid
interp, should get much the same moments (for big a_grid)`. EZ has ten shapes, adding `a1`/`a2`
variants for the two-asset tier. They reach the diaries: `CoreFHorzQHTestsdiary.txt` carries
512 `ans =` blocks against 64 `close to zero` lines.

**These are not covered by the "Policy determines everything downstream" argument, and should
stay.** They are a grid-interpolation convergence check on the exotic-preference solver: with a
big enough `a_grid`, the GI tier should reproduce the brute-force answer. `V` and `Policy`
cannot carry that check — GI returns policies off the coarse grid, so the two tiers do not
agree elementwise by construction — which is exactly why the comparison is made at the moment
level. The moments are the readout, not the object under test. That makes this a genuine
exotic-preference-specific test: it asks whether *this* solver's GI tier converges.

The caveat is that the moment rows are displayed, not asserted — no `fprintf`, no tolerance,
so a regression is caught by eye or not at all. Only the accompanying `StationaryDist …
close to zero` line is a real check. Worth converting the moment rows to tolerance checks if
the eyeballing ever becomes a problem.

The cross-test `StationaryDist` comparisons (56 QH / 112 EZ) are the group that *is* largely
redundant under the principle above: the two formulations agree exactly on `V` and `Policy`
on the same line, so the dist adds little. Harmless, but new subtests need not repeat it.

### Raw counts behind the "core raws" column

Recounted 2026-08-18 against the **working tree**, which includes 124 uncommitted raws.
ExperienceAssetz re-counted 2026-08-19 after the QH semiz work landed (commit `2f291d33`):
168 total, 104 QH (40 nosemiz + 64 semiz), 64 core. ExperienceAsset re-counted 2026-08-25 after
the QH work landed (`5cada730`): 400 total, 256 QH, 128 core — it had 0 QH raws when this table
was first written. ResidualAsset added 2026-08-25: 2 raws, and they did not then run.

Re-counted 2026-08-31. ExperienceAssetu went 128 → 384 (`71856d75` nosemiz, `2aaecbc6` SemiExo);
ExperienceAssetsemiz 64 → 192 (`d5cef0af`); ResidualAsset 2 → 4.

Re-counted 2026-12-10: ResidualAsset 4 → 32 (`5b540514`; the two old SemiExo raws were replaced by
the `_ze` raws and deleted).

Re-counted 2026-09-01: AmbiguityAversion's 6 old-style raws were deleted and replaced by 24
modern ones ({plain, DC1, GI1, DC1_GI1} × {nod,d} × {z, noz_e, z_e}), all mechanical transforms
of the modern exponential raws; the AA column (and the baseline total, 406 → 430) is new. The
old table's baseline total never counted the ambiguity (or GulPesendorfer) raws.

Re-counted again 2026-09-01 after `6031762b`: ExperienceAssetz 168 → 192 (QH 104 → 128) and
ExperienceAssetze 84 → 96 (QH 52 → 64), closing the last two raw-level QH gaps. The
ExperienceAsset row also drops 400 → 384: that figure was counting all `.m` files in the family,
including its 16 dispatchers, while every other row counted `*_raw.m` only. **This table is
`*_raw.m` only** — dispatchers are not raws and are counted in the prose, not here.

Re-counted 2026-09-02: GulPesendorfer's 7 old-style plain raws (never counted, and never
exercised — the run-1 diary caught a pre-split-Policy2-vs-UnKron mismatch and a 3-D kron in
them) grew to 32 modern ones ({plain, DC1, GI1, DC1_GI1} × {nod,d} × {noz_noe, z, noz_e, z_e};
unlike AA, GP works with no shocks, so 4 shock combos not 3), all GPU-green against the new
withGulPesendorferPrefs bank (266 zero-checks, figs 1-8). The GP column (and the baseline
total, 430 → 462) is new. No 2A/semiz GP raws yet (tier dispatchers error on those).

Re-counted 2026-09-03: GulPesendorfer 32 → 88 (baseline total 462 → 518): the semiz tier
(32 raws: {plain, DC1, GI1, DC1_GI1} × {d1,nod1} × {z,noz} × {e,noe}, per-d2 most-tempting
collection) and the 2A tiers (24 raws: {DC2A, GI2A, DC2A_GI2A} × 8 combos) landed together,
plus 4 SemiExo dispatchers, 2A branches in the GP DC/GI/DC_GI dispatchers, and
ValueFnFromPolicy GP semiz + GI2A support. GPU-green against the extended bank (746
zero-checks, figs 1-24, incl. a just-a-markov semiz-vs-markov equivalence at baseline
temptation that is exact-zero at all four tiers). GP is now the only exotic preference at
full {plain,DC,GI,DC+GI} × {1A,2A} × {nosemiz,semiz(1A)} coverage. Note: GP holds the
return matrix and its temptation twin simultaneously (~2x core memory), so the biggest
bank cases run their moments blocks on reduced grids.

Re-counted 2026-09-03 (later the same day): GulPesendorfer 88 → 112 (baseline total 518 → 542):
the semiz × 2A cross tier landed (24 raws: {DC2A, GI2A, DC2A_GI2A} × {d1,nod1} × {z,noz} ×
{e,noe} under SemiExo/, per-d2 most-tempting collection with the joint (d1,a1prime,a2prime)
max, interpolation on a1prime only), plus 2A branches in the GP SemiExo tier dispatchers and
2A support in ValueFnFromPolicy GP SemiExo. GP is the first family with the full
{plain,DC,GI,DC+GI} × {1A,2A} × {nosemiz,semiz} cube. Bank extension: 8 semiz-with2A cases +
2 cross tests (figs 25-32). GPU-GREEN 2026-09-07 (266 checks all at/below the ULP floor;
just-a-markov pins the semiz-2A machinery to the validated nosemiz-2A family, 12 exact
zeros + 4 at 8e-15). The one run-1 find: the GP SemiExo_DC dispatcher had wrongly bumped
its 2A UnKron level — DC raws return the joint aprime kron index, so DC keeps the 1A
UnKron calls (only GI/DC_GI bump); fixed to match the core dispatcher.

Re-counted 2026-09-14: GulPesendorfer 112 → 152, with the 40 new raws sitting in the
ExperienceAsset family row (384 → 424): the GulPesendorferExpAsset family ({plain incl
noa1, DC1, GI1, DC1_GI1} × the 1A1 nosemiz combos) landed with its own sub-bank
(CoreFHorzExpAssetTests/withGulPesendorferPrefs/, 508 checks, GPU-green 2026-09-14; 24
checks sit at 3-4 ULP of the poor-corner V~1.1e7, accepted as the scale-adjusted ULP
floor). Run-1 find: experience assets create states where EVERY choice is infeasible
(earnings scale with a2, a2 grid starts at 0) — GP's V=max(-Inf)-max(-Inf)=NaN then
corrupted continuations via the EV NaN-scrub; fixed by guarding every MostTempting
(-Inf -> 0, so V=-Inf exactly as the standard solver). The GP-core 112 raws carry the
same latent pattern but their models cannot trigger it (earnings never vanish); a
guarded port there is a recorded follow-up. With2A1/SemiExo GP-ExpAsset tiers and the
u/e/z/ze/semiz siblings remain gaps (dispatchers error). Unblocks KLM2021.

Re-counted 2026-10-27, `*_raw.m` per family: **no change** to any row. The with2A2 tier
(two experience assets) was implemented as `l_a2==2` branches inside the existing raws, so it
added no new files.

| family | total raws | QH | EZ | AA | GP | core |
|---|---|---|---|---|---|---|
| baseline (FHorz, excl. asset families) | 542 | 224 | 40 | 24 | 112 | 142 |
| ExperienceAsset | 424 | 256 | 0 | 0 | 40 | 128 |
| ExperienceAssetu | 384 | 256 | 0 | 0 | 0 | 128 |
| ExperienceAssete | 192 | 128 | 0 | 0 | 0 | 64 |
| ExperienceAssetz | 192 | 128 | 0 | 0 | 0 | 64 |
| ExperienceAssetze | 96 | 64 | 0 | 0 | 0 | 32 |
| ExperienceAssetsemiz | 192 | 128 | 0 | 0 | 0 | 64 |
| RiskyAsset | 208 | 0 | 80 | 0 | 0 | 128 |
| ResidualAsset | 32 | 0 | 0 | 0 | 0 | 32 |

**Every experience-asset family is now at exactly 2× its core count** — one Naive and one
Sophisticated raw per exponential raw, which is the expected ratio. The two families that were
short (ExperienceAssetz at 104 of 128, ExperienceAssetze at 52 of 64, both missing only nosemiz
1A tiers) were closed in `6031762b`; see below.

Note the toolkit is inconsistent about where exotic-preference raws live: ExpAssete/z/ze
keep them in a `QuasiHyperbolic/` subdir of their own family, while the *baseline* QH raws
sit under `ExoticPrefs/QuasiHyperbolic/`.

### QH ExperienceAssetu closed (2026-08-31)

`ExperienceAssetu` was the last family with **zero** QH raws. It now has 256 — the nosemiz half in
`71856d75`, the SemiExo half in `2aaecbc6` — plus 8 dispatchers and 4 `ValueFnFromPolicy` subfns.
The 48-config bank runs end to end: 1933 checks, no value-function failure.

Each of the 16 tiers was generated from its own exponential source and held to four instruments:
byte-exact reproduction of the committed QH ExpAsset references, an inverse check reducing back to
the ExpAssetu source, the structural gate, and a semantic checker mutation-tested against seeded
faults. **Measured across those tiers the structural gate caught 0–2 of every 15–34 seeded faults,
and the inverse check roughly half.** Treat gate-clean as a syntax precondition, never as evidence.

The dispatchers get a different instrument: a call-graph check calibrated on the committed QH
ExpAsset tree (277 calls, 256 raws, 0 findings) that verifies every callee exists, argument counts
match the callee's signature, Naive/Sophisticated branches reach the matching raw, and every raw is
reached exactly once. It does not catch a wrong *value* passed through a correct signature: the
SemiExo dispatchers derived `aprimeFnParamNames` with the nosemiz spelling, leaving `l_u` computed
but unused so that `u` was taken as a parameter name. Every call site was well-formed. What caught
it was an **assigned-but-never-used** check over the wired dispatchers, now part of that pass.

Two defects found in shared code along the way, both now fixed:

- **`aprimeProbs` accumulated its `skipinterp` zeroing across the `d3` loop** — built once per age
  outside the loop, mutated in place inside it, so a cell zeroed at one `d3` stayed zero at the
  next. 1116 sites over 192 SemiExo raws in both the ExpAsset and ExpAssetu families, the
  GPU-validated reference family included. Latent in ExpAsset (whose base tier already rebuilt per
  iteration) and live in ExpAssetu (whose base tier did not).
- **The GI `ValueFnFromPolicy` files never cleared NaN** after combining 2×2 corner weights with
  continuation values. `w_a1_upper` is exactly zero whenever the policy sits on a lower grid point,
  so `0*(-Inf)` at an infeasible corner produced NaN in `V`. 58 guards across 22 files, in the
  idiom the RiskyAsset and SemiExo GI files already used.

Both fixes are in `d7dfcd7c` and were validated by four bank runs: QH ExpAsset identical to its
pre-fix baseline over all 1933 checks, ExpAsset 514 exact-zero checks all zero, QH ExpAssetU and
ExpAssetU value-exact throughout.

**Every remaining non-zero exact check in the FHorz suite is a Policy tie** (plus, since
2026-09-01, the AA bank's 18 ULP-floor V lines — see the AmbiguityAversion section), not a wrong
value —
demonstrated rather than assumed: one was measured at 30 differing entries of 1 260 480, confined
to a single policy channel, every difference exactly ±1, with the achieved value bitwise identical
on both sides.

### QH ExperienceAssetz/ze 1A tiers closed (2026-09-01)

The last raw-level QH gap. Both families had full SemiExo mirrors but only the base method on the
nosemiz side, so `DC1`, `GI1` and `DC1_GI1` were missing: ExpAssetz 24 raws short, ExpAssetze 12.
`6031762b` adds all 36, and both families now sit at 2× core.

The leaf sets differ because the families differ. ExpAssetz has `z` structural in
`aprimeFn(d2,a2,z,…)`, so there are no `noz` variants and the leaves are `{d1,nod1}×{e,noe}` — 24
raws. ExpAssetze has **exactly one `e`**, serving both the structural role and the i.i.d. one, so
the leaves are `{d1,nod1}` alone — 12 raws.

Wiring took two shapes, and which one applies is forced by where the 2A routing already lives:

- **ExpAssetz** already had `{DC, GI, DC_GI}` sub-dispatchers carrying 2A. They gained 1A routing
  with their 2A paths left byte-identical (5250/5250/5290 bytes unchanged), and the base
  dispatcher's not-yet-implemented guards came out.
- **ExpAssetze** had no sub-dispatchers; its 2A routing sat directly in the family dispatcher.
  Three sub-dispatchers were created and the 2A block moved into them verbatim — 53 substantive
  lines, +13/−82 on the family dispatcher. This was the riskiest edit in the batch, because it
  relocates GPU-validated code. One ordering decision was deliberate: the 2A block stays ahead of
  the 1A `level1n` setup, since `min(vfoptions.level1n, n_a1)` against a vector would change what
  2A's own `min(…, n_a1DC)` produces.

The six `withA1` bank subcodes were extended from base-method-only to the full tier ladder
(`3c64211`, +244 checks in ExpAssetz, +144 in ExpAssetze). Both banks then ran green:

| bank | configs | checks | exactly 0 | at ULP floor | errors |
|---|---|---|---|---|---|
| QH ExpAssetz | 24/24 | 1512 | 1248 | 264 | 0 |
| QH ExpAssetze | 12/12 | 920 | 772 | 148 | 0 |

Three discriminators separate "at the floor" from "wrong", and all three are clean in both runs:
every `lowmemory` check exactly zero, every β₀=1 exponential cross-check exactly zero, and **zero
Policy differences anywhere** — not one argmax tie to explain away. All 412 non-zeros sit on
`ValueFnFromPolicy` (which re-evaluates `V` from `Policy`, so a different summation order) or on
the `DC1_GI1 vs GI1` / `DC2A_GI2A vs GI2A` method comparisons, and every distinct magnitude in
both diaries is dyadic (`2^-33` … `2^-28`), which is what representation-level difference looks
like and is not what a real numerical fault looks like. That covers the relocated 2A too: it
contributed 234 checks in ze with every method and β₀ comparison bitwise zero.

### V_Jplus1 project, bank 1: CoreFHorzExpAssetTests (2026-09-02)

First bank of the twelve-bank effort to put runtime coverage behind the `V_Jplus1` branches of the
experience-asset families. All 48 subcodes gained a `V_Jplus1` section (`d246b10`, `164c0a3`),
**700 checks across 42 completed variants, all exactly zero** after one real bug was fixed.

There was no toolkit gate to open: the dispatchers pass `vfoptions` straight through and the raws
read `vfoptions.V_Jplus1` directly, so every branch was already reachable. This is a test-writing
project; the toolkit work is only whatever the tests break.

**The donor is `CoreFHorzTests_subcodes`**, which already had a complete 32-subcode precedent over
the identical d×z×e×semiz structure at 1-asset and 2-asset tiers. Generated blocks were validated
by exact reproduction — 10/10 variants matched the donor's code lines byte-for-byte — so only the
3-asset `with2A1` tier had no precedent, and it differs by one colon. Three rules parameterise the
block, with `a` = asset dims and `s` = shock dims:

- V slice takes `a+s` colons, Policy `a+s+1`
- the lowmemory ladder runs `1..s`, and there is no ladder at all when `s=0`
- the age-dependent-shocks block appears iff z or e; semiz adds nothing to it

`pi_z_J` trims to `1:Njs` but `pi_e_J` trims to `1:jstar` — a pi_e column is the distribution of e
*realised* in period j, so the shorter model needs the column for the V_Jplus1 period too.

**The noa1 tier takes a different shape.** With no standard asset a1 there is nothing for DC or the
grid interp layer to operate on, so those 16 subcodes define only `vfoptions1`; giving them the
four-method block killed the first run at `Unrecognized function or variable 'vfoptions2'`. They now
use the `CoreFHorzRiskyAsset_*_noa1.m` shape — one method looped over `jstar=[round(3*N_j/4),N_j]`.
Generalises: **check that every `vfoptionsN` a generated block references is defined in the target
file**, not merely that the block's own shape is right.

#### The bug it caught

Twelve ExperienceAsset raws built `aprimeProbs` in their `V_Jplus1` branch as
`repmat(a2primeProbs,N_a1,1,1,N_z)` where their own in-loop code uses `repmat(...,N_a1,1,N_z)`.
In this family `a2primeProbs` is 2-D `[N_d2,N_a2]`, so the extra factor inserts an interior
singleton — `[D,A2,1,Z]` instead of `[D,A2,Z]` — which **broadcasts** against `Vlower [D,A2,Z]` to
give `[D,A2,Z,Z]`. The later `sum(...,3)` restores the correct shape, so it never errored; it
returned wrong values wherever `skipinterp` was non-empty, since that zeroing is what makes the
probabilities z-dependent. The line's own comment still documented the correct shape.

It surfaced as 6 of 642 checks non-zero — `8.631e-04`, `1.302e-03`, and a Policy difference of
exactly `1.000e+00` — in `d1_z_noe_nosemiz` and its `with2A1` sibling, both at the base method,
`jstar=15`. Every other non-zero in that diary was at the ULP floor. Fixed in `070afc87`.

**Method note, because the naive check gives a flood of false positives.** The 4-factor form is
*correct* in the z-bearing families, where `a2primeProbs` is 3-D, and 252 sites use it
legitimately. The valid test is per-file: **diff each file's `V_Jplus1` branch against its own
in-loop line**, since the in-loop code is exercised by every existing test. That sweep over 1082
raws returned exactly 12 — the `d1+z+noe` leaves of {base, DC1, GI1, DC1_GI1} × {exponential, QH-N,
QH-S}. This is the opposite of the "fewer `repelem` factors is legal" rule recorded elsewhere:
*fewer* is harmless because trailing singletons drop, *more* is not.

8 of the 12 are QH raws whose bank has no `V_Jplus1` tests yet, so those fixes ride on this
evidence rather than their own — which makes QH ExpAsset the natural bank 2.

#### Bank 2: CoreFHorzQHExpAssetTests (2026-09-02)

All 48 subcodes gained a V_Jplus1 section, **+2560 checks** (bank 1933 → ~4493), committed
`f684de0`. The donor is the **QH mirror of CoreFHorzTests**, and the generated code reproduces it
exactly across all 12 (a,s) combinations it covers. First run: **2056 checks reached over 42 of 48
subcodes, all exactly zero** — including the eight QH raws fixed in `070afc87`, which until then
rested on the exponential bank's evidence alone.

The quasi-hyperbolic specifics, all inherited from that donor:

- **`Valt` is what gets fed back as `vfoptions.V_Jplus1`, never `V`.** The continuation value in
  the Bellman equation is the standard-discounted one — `V_std` when Naive, `Vunderbar` when
  Sophisticated — which is the *third* output. `V` is Vtilde/Vhat, the QH-discounted object.
- Eight blocks per subcode: {Naive, Sophisticated} × {base, DC, GI, DC+GI}. Naive returns four
  outputs and gets four checks at each jstar (V, Policy, Valt, **Policyalt**); Sophisticated
  returns three. Both get three per lowmemory rung. So **28+24s** checks per subcode, or
  **14+12s** for noa1.
- The section sits **before** `%% Versus exponential discounting`, which sets `beta0=1` and would
  collapse QH onto exponential, disabling exactly what these tests exercise.
- `vfoptions1..4` are redefined in the Sophisticated section, so every block sets
  `quasi_hyperbolic` explicitly rather than inheriting whatever they currently hold.

**Deliberate gap:** the QH donor has no age-dependent-shocks block in any of its 32 subcodes, so
bank 2 has none either. QH + age-dependent `pi_z`/`pi_e` + `V_Jplus1` is untested across every QH
bank, and closing it would need a new block with no validated precedent.

The three non-zero lines in this bank's diary are the long-standing DC2A argmax ties — Naive
Policy 2, Naive Policyalt 1, Sophisticated Policy 1, unchanged from the 2026-08-22 run, with V and
Valt agreeing to `9.313e-10` and `1.863e-09`. Note this diary no longer carries the per-tie
`[diag]` lines that the 2026-08-22 run had; the V/Valt magnitudes beside the Policy difference are
what identify them as ties.

**Two caveats on bank 1's reach.** The run OOMs at config 40 (`d1_z_e_nosemiz_with2A1`), a
pre-existing ceiling; because the call is not commented out, the OOM *aborts the script*, so
configs 41–48 only run when the post-40 part is invoked separately. And one non-zero remains in the
diary — `Divide-and-conquer (DC2A)` Policy `1.000e+00` with V agreeing to `1.863e-09` — which is an
argmax tie, not a defect. The contrast is the argument: the real bug showed `1.302e-03` alongside
the same Policy difference, four orders of magnitude away.

#### Bank 3: CoreFHorzExpAssetUTests (2026-09-03) — five defects

All 48 subcodes gained a V_Jplus1 section (**+896 checks**, `900ad5b`), generated from the same
CoreFHorzTests donor as bank 1. `u` needs no special handling: it is iid, `vfoptions.pi_u` carries
no age dimension, and it is integrated out inside the a2prime transition, so it adds no dimension
to V or Policy.

**This bank took five runs, each stopped by a different toolkit defect — all five in V_Jplus1
branches, none reachable by any bank before this project.** Fixed in `ca9cdc37` (13 files):

| # | defect | sites |
|---|---|---|
| 1 | `DiscountedEVinterp` never expanded over `N_d1` in the `lowmemory==0` sub-branch | 1 |
| 2 | `n_a1,n_a2` passed twice — 19 args to a 17-parameter builder | 1 |
| 3 | `_Disc_noz` (13 params) called with the 15-argument `_Disc` list | 8 |
| 4 | reshape target contradicting its own builder's `n_e`/`special_n_e` | 17 |
| 5 | `zind` used in a `lowmemory==3` block that never defines it | 2 |

Defects 3 and 5 are **wave-1 ExpAssetu defects fixed in August and never swept into the sibling
families** — the recurring lesson that V_Jplus1 drift replicates across siblings.

Defect 4 is the subtlest and gives the most reusable rule: **a reshape target must carry `N_e`
exactly when the nearest preceding `CreateReturnFnMatrix_*` call is passed `n_e` rather than
`special_n_e`.** That is a purely local check, needing no comparison to the in-loop code. One of
the two wrong forms was `[...,N_bothz,1]`, where the trailing `,1` is a `reshape` no-op — so it
silently dropped the e dimension instead of erroring.

Each fix was generalised by a whole-toolkit sweep, and each now returns zero: 390 raws for repelem
counts, 45 854 calls for argument arity, 614 indexed reshapes against their builders, 7010
`for z_c` blocks for an undefined `zind`.

**Three of those sweeps first indicted GPU-validated reference code, and every time the checker
was wrong** — an unanchored regex matching `entireEV_d2=repelem(EV_d2,...)` as a substring, a
comma counter that ignored `[...]` brackets (20 380 false hits of 45 854), and a `for`/`end`
balance check whose region ran to end-of-file and counted the function's own terminating `end`.
When a sweep accuses the reference implementation, suspect the sweep first.

**Validation standing:** the bank exercises defects 1, 2 and 5. The 8 sites in defect 3 sit in a
conditionally-dead DC arm (`maxgap(ii)==0`), and the 15 ExpAssetz sites in defect 4 are in a
family whose V_Jplus1 bank does not exist yet — so 23 of the 29 fixed sites are unvalidated by any
run, the same standing as the `loweredge` fixes.

Final run: 42 of 48 subcodes, **700 V_Jplus1 checks, 694 exactly zero and 3 at the ULP floor**. The
3 non-zero are Policy checks in `d1_z_noe_semiz` against V agreeing to `2.220e-16`; that subcode's
*own* pre-existing Divide-and-conquer and lowmemory checks show the identical difference of 2, so
the tie predates these tests. Two OOMs in the with2A1 tier, the known ceiling.

The bank's two zero-shock noa1 subcodes also lost their `lowmemory=1` checks: with no shocks there
is nothing to loop over, all **192** zero-shock FHorz raws never mention `lowmemory`, and the check
compared a solve to itself. Eight such vacuous checks remain in other banks (AmbRiskyAsset 4,
GPFHorz 2, and 2 more), flagged to their owners.

#### Bank 4: CoreFHorzQHExpAssetUTests (2026-09-03) — clean first run

All 48 subcodes gained a V_Jplus1 section (**+2560 checks**, `ee6bef2`), from bank 2's QH template
plus bank 3's ExpAssetU facts. **First run green with no toolkit changes at all**: 39 of 48
subcodes, 1876 checks, 1857 exactly zero and 12 at the ULP floor.

The 7 above the floor are Policy/Policyalt differences of 1 or 2 in `d1_z_noe_semiz`, each paired
with a V check at `1.110e-16` or `2.220e-16`. That subcode's *own* pre-existing lowmemory and DC1
checks show the identical difference of 2 against V at `7.105e-15`, so the tie predates these
tests — and it is the same model that tied in the exponential ExpAssetU bank. One OOM, an
allocation failure on `entireRHS_tilde` in the QH twin.

**Why this bank was clean when bank 3 found five defects, and what it implies.** Four of bank 3's
five defects were in *exponential* ExpAssetu SemiExo raws, so the obvious expectation was that
their QH mirrors carried the same drift. Re-running all three class sweeps over the 256 QH
ExpAssetu raws (128 SemiExo) gave zero hits before the run, and the run confirmed it. The reason
is provenance: those QH raws were **generated** in August from the committed QH ExpAsset references
plus the `u` delta, whereas the exponential raws are older hand-maintained code. **Generated and
hand-maintained code carry different defect distributions — a defect found in one should not be
assumed to cross to the other, in either direction.**

#### Bank 5: CoreFHorzExpAsseteTests (2026-09-04) — clean, and a naming fix

All 24 subcodes gained a V_Jplus1 section (**+544 checks**, `642a14a`). **First run green with no
toolkit changes**: all 24 subcodes ran, 494 checks reached, every one exactly zero, and **not one
check anywhere in the diary above the ULP floor** — no ties either, which no other bank has
managed. One OOM, an `arrayfun` allocation failure in the largest configuration
(`z_e_with2A1_semiz`), which is why 494 of the 544 were reached.

**This family has 24 variants, not 48**, because `e` is structural in `aprimeFn(d2,a2,e)`: there is
no `noe` variant, and the shock count runs 1–3 rather than 0–3.

**A naming inconsistency fixed first (`0b23d38`).** ExpAssete was the only bank with a
semiz/nosemiz distinction that left the nosemiz case unmarked, writing
`CoreFHorzExpAssete_d1_z_e.m` where every other bank writes `..._d1_z_e_nosemiz.m`.
(`CoreFHorzExpAssetsemizTests` is also unmarked but correctly so — that family is always semiz.)
The fix renamed **36 files** — 12 subcodes, 12 QH-mirror subcodes and 12 ReturnFns — and rewrote
108 references across 56 files, including four `CoreFHorzExpAssetz` cross-tests that call ExpAssete
ReturnFns, so **the rename crosses bank boundaries**. The reference rewrite needs a negative
lookahead: `CoreFHorzExpAssete_d1_noz_e` is a prefix of `..._noa1`, `..._with2A1` and `..._semiz`.

Two benefits beyond consistency: the ExpAsset generator now works on this family **unchanged**, so
the two banks share one generator; and the run validated the rename by execution, with zero
unresolved function names across all 24 subcodes.

**This bank weakens a heuristic worth not over-trusting.** Banks 2 and 4 (generated QH code) were
clean and banks 1 and 3 (hand-maintained exponential code) carried six defects, which suggested
defects track provenance. Bank 5 is hand-maintained exponential code and is completely clean. The
provenance split is real for the QH mirrors but is not a reliable predictor for the exponential
families.

#### Bank 6: CoreFHorzQHExpAsseteTests (2026-09-04) — the first complete bank

All 24 subcodes gained a V_Jplus1 section (**+1520 checks**). **The cleanest run in the project**:
all 24 subcodes ran, **all 1520 checks were reached and every one is exactly zero**, nothing
anywhere in the diary above the ULP floor, and **no errors at all** — not even the with2A1 OOM
that stopped every previous bank short.

Bank 2's QH generator applied **unchanged**, which the `_nosemiz` rename made possible: without it
this family would have needed a token override. The two QH banks now share one generator, as the
two exponential banks share the other.

One method difference worth keeping: QH banks compute no agent distribution, so there is no
`jequaloneDist` to read asset dimensions from. Take them from the setup instead —
`n_a_justexpasset=13` (a=1), `n_a=[101,13]` (a=2), `n_a_2A1=[51,2,13]` (a=3) — after confirming the
QH main script passes the same variables as its exponential twin.

#### Bank 7: CoreFHorzExpAssetzTests (2026-09-04) — validates 3 of the 15 dormant fixes

All 24 subcodes gained a V_Jplus1 section (**+544 checks**). Green first run, no toolkit changes:
all 24 subcodes ran, 494 checks reached, every one exactly zero, nothing above the ULP floor. One
OOM in the largest configuration (`d1_z_e_semiz_with2A1`).

**24 variants, not 48**, because `z` is structural in `aprimeFn(d2,a2,z)`: no `noz` variant, shock
count 1–3. Bank 1's generator applied unchanged.

**What it validated, and what it did not.** Of the 15 reshape sites fixed in `ca9cdc37` that no run
had ever exercised, this bank reaches **3** — those in `ExpAssetzSemiExo_GI1_e_raw` (1) and
`ExpAssetzSemiExo_DC1_GI1_e_raw` (2). Both `_z_e_semiz_withA1` subcodes completed their GI and
DC+GI blocks with **34 of 34 checks exactly zero**, which is direct evidence for those three. **The
other 12 are in QH ExpAssetz raws and remain unvalidated until the QH bank runs** — a green bank 7
does not clear them.

#### Bank 8: CoreFHorzQHExpAssetzTests (2026-09-04) — two more defects, in generated code

Written with bank 2's QH generator unchanged (+1520 checks, 8/8 exact reproduction). The first run
reached 16 of 24 subcodes, 903 checks with 900 exactly zero, and surfaced **two defects — the
seventh and eighth of the project, and the first found in generated QH code.** After the fix
(`01e115aa`) the bank **completes entirely**: all 24 subcodes, all 1520 checks reached, every one
exactly zero, no errors and no OOM. **It also retires the last 12 of the 15 `ca9cdc37` reshape
sites**, verified by checking that the four `_z_e_semiz_with*A1` subcodes completed their GI and
DC+GI blocks under both preferences with 50 of 50 checks zero each — so with bank 7's 3, that
backlog is now empty.

Both are the same class: **the `e`-stride term in `maxindexfull` must match whether `e` is looped
at that lowmemory level**, and both are in the *Sophisticated* QH ExpAssetzSemiExo GI raws — the
`Vunderbar` machinery that only the Sophisticated dual exercises (the Naive raws have no
`V_ford3_under` at all and are structurally immune).

| site | lm | defect | symptom |
|---|---|---|---|
| `...S_GI1_e_raw:263` | 0 | `(0:1:(1)-1)` where `(0:1:(N_e)-1)` belongs | **silent**: V 5.083e-01, Valt 1.943e+00, Policy 44 |
| `...S_DC1_GI1_e_raw:385` | 0 | same | latent in that run |
| `...S_DC1_GI1_e_raw:469` | 1 | an extra `N_e` stride where e *is* looped | `Index exceeds matrix dimension` |

`(0:1:(1)-1)` evaluates to `0`, so at `lowmemory==0` — where e is not looped — **every e slice read
from e=1's block**, which is why it returned plausible wrong numbers rather than erroring. All
three now match their own in-loop counterparts byte-for-byte.

**Sweep discipline, again.** The first pass reported **297** mismatches including hits in
GPU-validated in-loop code, because one of its three rules ("e not looped but stride lacks `N_e`")
is unsound: DC level-2 code indexes through `curraindex` and does not follow it. Restricted to the
two rules that are wrong *on their face* — a literal `(1)` where a dimension size belongs, and an
`N_e` stride in an e-looped branch — it gives **7 of 3014 sites**, of which **4 are harmless**:
`(0:1:(1)-1)` in branches where e *is* looped is a no-op equivalent to omitting the term, and
their in-loop twins carry identical text. That leaves the 3 above.

#### Bank 9: CoreFHorzExpAssetzeTests (2026-09-04) — clean

All 12 subcodes gained a V_Jplus1 section (**+312 checks**, `d4de909`). Green first run, no toolkit
changes: all 12 subcodes ran, 270 checks reached, every one exactly zero, nothing above the ULP
floor. One OOM in the largest configuration.

**12 variants — the smallest bank in the project** — because both `z` and `e` are structural in
`aprimeFn(d2,a2,z,e)`: no `noz` or `noe` leaves, so the grid is only
`{d1,nod1} × {semiz,nosemiz} × 3 tiers` and the shock count is always 2 or 3.

#### Bank 10: CoreFHorzQHExpAssetzeTests (2026-09-04) — clean

All 12 subcodes gained a V_Jplus1 section. Green first run, no toolkit changes: **880 V_Jplus1
checks, every one exactly zero**, largest residual anywhere in the bank `5.329e-15`, no OOM. (It was
recorded in the summary table at the time — `a58bebe` — but never written up here.)

#### Bank 11: CoreFHorzExpAssetsemizTests (2026-09-07) — the largest defect of the project

All 24 subcodes gained a V_Jplus1 section (**+528 checks**). Every V_Jplus1 check that ran was
exactly zero, first time and after the fix below. But the bank also reported
`ValueFnFromPolicy, this should be zero: Inf` in **all 8 noa1 subcodes** — not a V_Jplus1 failure,
and worth chasing because it was confined to one tier of one family while the same family's withA1
tier read `1.776e-15`.

**The cause was not in ValueFnFromPolicy — it was in the solver, and it is toolkit-wide.** Every
asset-interpolation site combines neighbouring nodes with weights summing to one. When a weight is
exactly `0` and its node is `-Inf`, `0*(-Inf)` is `NaN`. Exact zero weights are routine: a2prime
landing on a grid point, off either end of the grid, and the `skipinterp` guard, which zeroes the
weight *precisely when the two nodes are equal* — so the guard written to handle the degenerate case
manufactured a NaN in exactly that case. One age later `EV(isnan(EV))=0` turned the NaN into a
continuation value of **zero**, pricing an infeasible dead end at 0. With CRRA utility negative
throughout, zero beats almost any real continuation, so the policy was drawn *towards* infeasible
states. The fingerprint was a spurious exact `-4.0000` = `F` at `c=uempbenefit=0.2` plus `beta*0`.

Only this tier fired it because it needs both interpolation nodes infeasible, which needs an
absorbing zero-consumption region: `a2_grid` starts at 0 and `aprimeFn` maps `(a2=0,semiz=0)` back to
0, so `a2=0` is absorbing and at `semiz=1` gives `c=0` for every `d2`. The withA1 model escapes via
the standard asset.

Fixed at all 684 ExpAssetsemiz solver sites and the 8 ValueFnFromPolicy ones (`ac60a3ae`): **zero
each product term BEFORE summing, never after**. On the 13x2x20 reproducer, `V` went from 70 NaN to
0 and the 44 states where one side was infinite and the other finite went to 0. Remaining scope —
2578 solver sites across 398 files in the other five families, 60 ValueFnFromPolicy sites, RiskyAsset
unsurveyed — is in `InterpZeroWeightNaN_proposal.md` in the toolkit repo.

Final run: **482 V_Jplus1 checks, all exactly zero**, all 8 `Inf` cleared to `4.441e-16`–`4.441e-15`.
Fig 24 (`d1_z_e_with2A1`) OOMs in its big-`a_grid` section, which sits *before* its V_Jplus1 block, so
34 of its checks never run — GPU capacity, not correctness. Moving that section after the block would
recover them.

#### Bank 12: CoreFHorzQHExpAssetsemizTests (2026-09-07) — closes the project

All 24 subcodes gained a V_Jplus1 section (**+1520 checks**). **1520/1520 exactly zero, full run, no
errors, no OOM.** Largest residual anywhere in the bank is `1.863e-09` = `2^-29`, one ULP at the
known |V| ≈ 8.4e6 poor corner. Its 32 noa1 `ValueFnFromPolicy ... Inf` — the QH counterpart of bank
11's 8 — were cleared by the same solver fix.

### V_Jplus1 project closed (2026-09-07)

Twelve banks, **8 toolkit defects, every one of them in a SemiExo path**, two of which returned
silently wrong answers rather than erroring. Suite V_Jplus1 coverage went **160 → 520 subcodes**.
Commits `337ae6b` (tests) and `ac60a3ae` (toolkit).

Two lessons outlast the project:

- **`max(abs(A-B))` ignores NaN.** Wherever both sides are NaN the check passes silently, so a
  `0.000e+00` line can be comparing nothing. This is what hid the interpolation defect for so long,
  and it means the noa1 checks in these banks were partly vacuous before the fix. When a result looks
  too clean, count the finite / `-Inf` / `NaN` census on each side separately rather than trusting a
  single max.
- **A sweep needs a loose match and a reconciled count.** A strict end-of-line regex found 672 of the
  684 ExpAssetsemiz sites; the 12 it missed carried a trailing `% [N_d2, N_a2, N_bothz]` shape
  comment — and all 12 were in the `noa1_e` raws, the tier that actually fires. A partial sweep would
  have left the most exposed files unfixed while reporting success.

Deliberate gap, unchanged: **QH + age-dependent `pi_z`/`pi_e` + `V_Jplus1` is untested across every
QH bank**, because the QH donor has no age-dependent block.

### AmbiguityAversion closed (2026-09-01)

`CoreFHorzAmbiguityTests` was written test-first on 2026-08-28 (9 files: 6 variants + 2
cross-test files, 156 exact checks + 8 warning checks + 1 error assert) and got its full solver
wave on 2026-09-01. First GPU run was green: 156/156, all asserts. The spec is
`AmbiguityAversion_testbank_proposal.md` in the toolkit repo.

What the bank covers: `{nod,d} × {z, e, z&e}` (no noz+noe — ambiguity with no shocks is
deliberately an error, and the bank asserts that it errors), each variant at all four solver
tiers (plain/DC/GI/DC+GI) with the full lowmemory ladder (=2 in the z&e variants) and
`ValueFnFromPolicy` at the plain and GI tiers, plus the big-`a_grid` GI-convergence
moments/dist section in the baseline-mirror style. Cross-tests, each in a markov-z and an iid-e
flavour: identical priors = vNM (with a flat-vs-`_J` input-form twin), 3-vs-9 duplicated priors
(min ignores multiplicity — catches count-weighting), an unambiguously-worse pi binding from
either prior slot (prior ordering irrelevant), age-varying `n_ambiguity` via `V_Jplus1`
(single-prior second half = vNM there; first half = short solve seeded with the vNM `V`), and
the pi-consistency warning firing/staying silent. Deferred by design (not test-first): semiz,
with2A, and a combined z&e cross-test flavour.

The solver wave: all 24 raws are mechanical transforms of the modern exponential raws (donor +
per-prior loop + min at the EV sites, nothing else), which retired the 6 old-style raws — one of
which, the z&e variant, had a real bug: its z-stage prior loop clobbered its own EV base, so
priors 2+ multiplied garbage. Also new: the `ValueFnIter_FHorz_AmbiguityAversion` dispatcher +
three level-2 dispatchers, `ExogShockSetup_FHorz_AmbiguityAversion` (each prior's pi runs
through the standard `ExogShockSetup_FHorz` pipeline via one recursive `gridpiboth=2` call per
prior, so every accepted pi shape and timing/trim convention applies to the priors for free; it
also throws the pi-consistency `warning()`), and `ValueFnFromPolicy_FHorz_AmbiguityAversion`.

Two conventions worth knowing when reading its diary or extending it:

- **GI is conditional on the prior** (like d/z/e): each prior's EV is interpolated over aprime
  and the min over priors is taken afterwards
  (`EVinterp=min(interp1(a_grid,ambEV,aprime_grid),[],4)`); same in `ValueFnFromPolicy` (per-prior
  L2-weighted lookup, then min). At grid nodes the orders coincide, which is why GI level 1 and
  all of DC (where EV is only ever read pointwise at grid nodes) just use the pointwise min.
- **The 18 non-zero exact checks are a new benign class**, distinct from Policy ties: 10
  `ValueFnFromPolicy` lines at 1e-15..1e-14 (FromPolicy does the z-expectation by matrix
  multiply where the raws broadcast-and-sum), and 8 cross-test-3 `V` lines (retirement flattens
  `V` in z, making the worse and original priors' EVs mathematically equal there, so `min` is
  free to return either one's rounding — the accompanying Policy lines are exactly zero).

**The with2A tier followed on 2026-09-02** (spec: `AmbiguityAversion_with2A_proposal.md`,
test-first, one debug iteration): 6 with2A variants (figs 7-12, the QH bank's 2A setup reused) +
2 cross-test files (identical-priors-=-vNM and V_Jplus1 both AT ALL FOUR TIERS, worse-pi-binds at
plain), plus a companion fix repeating the main-tier cross-test 4 at the DC/GI/DC+GI tiers. The
bank now totals 416 checks and is fully green: 374 exact zeros, 42 ULP-floor lines in three
benign classes — the two from the main tier plus GI2A-vs-DC2A_GI2A at ~1e-14 in the six 2A
subcodes, which is the donors' own discount-before-vs-after-interpolation asymmetry surfacing
under `%.3e` (the exponential banks hide it under `%2.8f`). Toolkit side: 18
`AmbAverse_{DC2A,GI2A,DC2A_GI2A}` raws, 2A branches in the three level-2 dispatchers, and the
GI2A block in `ValueFnFromPolicy_FHorz_AmbiguityAversion` (a2prime folded into the linear index,
QH-style).

**The riskyasset tier followed on 2026-09-02** (spec: `AmbiguityAversion_RiskyAsset_proposal.md`
in the toolkit repo; bank: `CoreFHorzRiskyAssetTests/withAmbiguityAversion/`, 220 checks, fully
green after three debug iterations; originally 240 — the 20 lowmemory checks in the four noz+noe
subcodes were removed 2026-09-02 as vacuous: with zero shocks lowmemory is silently discarded, so
each check re-solved the identical problem and compared it to itself). u is treated as
AMBIGUITY, not risk: `ambiguity_pi_u` ([N_u, max(n_ambiguity)]) is mandatory in this
combination — the agent does not know the risky
return distribution — and noz+noe becomes a valid ambiguity model (pure return ambiguity), unlike
the standard-asset family. Sequential mins innermost-first: e on the grid, z at the a2 lottery
(the lottery — the riskyasset analog of the standard family's aprime interpolation — is
conditional on the prior), u last; the d2 riskyshare refinement max comes after all the mins.
Tiers: noa1 (base only, structural) and withA1 (all four methods); 40 raws + 4 dispatchers +
FromPolicy base/GI + the setup subfn's riskyasset block. T1 (identical priors = vNM) is bit-exact
at all four methods in both d-variants via running-argmin component tracking. The worse-pi_u-binds
cross test is the marquee economics: the ambiguity-averse investor behaves as if facing the worst
return distribution. Three iteration finds worth remembering: dead `aprimeProbsK=aprimeProbs;`
initializers (the wrap assumed a variable the riskyasset donors never define — they build the
probs fresh inside the segment); the e-min stage emitting `EV` where the z-stack reads `EVpre`;
and the squeeze-form u-min collapsing `EV` in place (priors 2+ summed garbage — same bug class
the main tier caught in its e-only raws). One documented DESIGN DEVIATION: the withA1 a1
grid-interp layer is min-then-interp (all mins and the d2 max at the coarse a1prime nodes, then
`interp1` of the worst-case EV) — moving the mins to the fine grid would drag the d2 max there
too and break T1 against the vNM donors' max-at-coarse-then-interp; FromPolicy GI mirrors the
raws with per-corner min pipelines. Deferred: semiz (as everywhere in AA) and with2A1 for
riskyasset (explicit errors).

The former honest gap (DC/GI-tier `V_Jplus1` branches unexercised) is CLOSED — and closing it
paid immediately: the companion GI leg caught a real bug on its first run. `interp1` returns the
**query's** shape when its value input is a vector, and the e-only GI1 raws' per-prior `ambEV`
`[N_a,n_ambiguity(jj)]` collapses to a vector exactly when age-varying `n_ambiguity` hits 1 —
row query, row output, `min(...,[],2)` crushed it to a scalar, index error. Fixed by transposing
the query to a column in all 24 GI1/DC1_GI1 interp sites (bit-identical where the input stays a
matrix/N-D; the 2A GI families were immune, their `a1prime_grid` being column-shaped already).
Every `V_Jplus1` check in the family is now an exact zero at every tier, 1A and 2A. The trap
generalizes: any raw that interpolates a per-prior/per-something EV array whose trailing
dimension can reach 1 has this failure mode.

### Reading the diaries: the ULP floor

`%2.8f` cannot distinguish a true zero from one unit in the last place, and `V` legitimately
reaches ~1e7 at the poor corner of these grids (`sigma=2` makes the ReturnFn `1-1/c`, and the
cubic `a1_grid` puts its second point at 5e-6). One ULP there is `2^-28 = 3.7e-09`. A diary
reporting `0.00000001` may be showing 1.5 ULP.

All eight **FHorz QH banks** were converted to `%.3e` in `bf158c7` (15 700 checks) and now surface
that floor honestly — expect small non-zeros as normal. The exponential banks still print `%2.8f`,
so their "exactly zero" counts include an unknown number of sub-5e-9 values. Their true state is at
least as good as reported, but not verified to be exactly zero.

**How much the formatter was hiding, measured.** QH ExpAssetze was recorded in this doc as
"776 checks, 12/12 figures", all zero, on 2026-08-18 under `%2.8f`. Its first `%.3e` run
(2026-09-01) reports 148 non-zeros — every one of them at the floor, worst case `5.588e-09`,
i.e. 1.5 ULP. Nothing changed in the numbers; the earlier all-zero reading was an artifact of
the format string. Do not read a pre-`bf158c7` "all zero" as stronger than "all below 1e-8".

That run also shows what the floor looks like when you have enough of it to see the shape: the
non-zeros take only ten distinct values across 920 checks, all dyadic. A fault does not produce
a dyadic histogram. Three checks stay exactly zero even at the floor and are the ones worth
grepping — `lowmemory`, the β₀=1 exponential cross-checks, and anything ending `(Policy)`.

Any relative-error diagnostic in these banks must divide by `max(abs(V(isfinite(V))))`: the
ReturnFn returns `-Inf` wherever `c<=0`, so the plain max is `Inf` and silently reports 0.

### Known open items

- **V_Jplus1**: now 160 subcodes (recounted 2026-09-01 off the working tree — the earlier "80"
  missed the EZ side entirely): all 32 in `CoreFHorzTests_subcodes`, all 32 in its QH mirror
  (committed `daa90d5`), all 16 in its EZ mirror, 32 in the RiskyAsset main bank plus 32 in the
  RiskyAsset EZ mirror (both banks' noa1 and withA1 tiers incl. semiz; the with2A1 tier has
  none), and all 16 in the ResidAsset bank (240 checks, green 2026-12-10).
  ResidAsset was the first family to get V_Jplus1 coverage from day one rather than retrofitted;
  do the same for any new bank (AmbiguityAversion did: cross-test 4 covers its V_Jplus1
  branches, since 2026-09-02 at ALL solver tiers in both its 1A and 2A models — and that
  coverage caught a real interp1 shape bug on its first run; see its section). So all three
  baseline preference mirrors now have V_Jplus1 coverage: QH and EZ per-variant (retrofitted),
  AA via cross-test 4 at every tier. **The ExpAsset family is no longer a gap at all: the
  twelve-bank V_Jplus1 project closed on 2026-09-07** (see the section below), giving every
  variant subcode in all six families — and each family's QH mirror — a V_Jplus1 block. The
  suite total went 160 → 520 subcodes.

  **The exposed-raw count was wrong and is now measured.** This entry previously said 660
  ExpAsset-family raws carry a `V_Jplus1` branch, itemised per family; those per-family figures
  were internally inconsistent (some were core-only, some were not) and the total was low. A
  direct `grep -l V_Jplus1` over every `*_raw.m` in the six families returns **1440 of 1440** —
  i.e. *every* raw carries one: ExperienceAsset 384, ExperienceAssetu
  384, ExperienceAssete 192, ExperienceAssetz 192, ExperienceAssetze 96, ExperienceAssetsemiz
  192. Those branches are age-shifted copies of the in-loop code — the shape that produced the
  `jj`/`N_j` bug. Still the largest gap on any axis, by more than double what this doc claimed,
  though bank 1 has now put runtime coverage behind part of ExperienceAsset's 384.

  The QH ExperienceAssetu port put a number on the cost. Eleven real defects were found in
  shipped exponential code by diffing each `V_Jplus1` branch against the in-loop code of the same
  file, per lowmemory branch — a missing `squeeze` after the `pi_u` contraction, `EVpre`
  contracting dim 2 where `shiftdim(...,-2)` requires dim 3, a dead no-`u` lottery block calling
  the wrong builder one argument short, a 13-parameter function handed 15 arguments, a `loweredge`
  index list one short of a 6-D `maxindex1` (fusing `z` with `e`), an unbound `zind` on the
  `lowmemory==3` path, and a missing `repelem` pair. **Two of them returned silently wrong answers
  rather than erroring.** None was reachable by any bank, because no ExpAsset-family bank sets
  `V_Jplus1`. That is what this gap costs.

  **The `loweredge` defect then recurred, and the recurrence was also undetectable.** The same
  five-subscript index against a 6-D `maxindex1` was found in four more `DC1_e` raws on
  2026-09-01 and fixed in `6031762b` — two of them in *shipped exponential* code
  (`ExpAsset_DC1_e_raw`, `ExpAssetz_DC1_e_raw`), one in each of the QH ExpAsset N/S pair. All
  five sites are in `V_Jplus1` branches, so the two green bank runs that same day say nothing
  about them: **this fix shipped untested, necessarily.** It is confident by inspection only —
  the terminal and backward arms at the same position in the same files already use six
  subscripts. The operational lesson: `V_Jplus1` drift replicates across sibling families, so
  when one of these turns up, sweep the siblings immediately rather than fixing the file in hand.
- ~~**Staleness.**~~ **Closed 2026-09-01.** All three exposed banks — `QHExpAssetz`,
  `QHExpAssetze`, `QHExpAssete` — were re-run that day and are green. They had last run 18–19
  August, before the beta0 refactor, the QH `ValueFnFromPolicy` hierarchy change and the two
  fixes in `d7dfcd7c`; the hierarchy change had **turned on** their
  `experienceasset{e,z,ze}`+semiz paths, which previously routed through the generic SemiExo
  router. Same destination and same arguments, and the runs confirm it: `QHExpAssete` returns
  **exactly the same 1624 checks across 24/24 configs** as its August run, with no errors. No
  FHorz bank now predates the refactor.
- **No QH bank is test-first any more.** `CoreFHorzQHExpAssetTests` was the last one, and it
  closed on 2026-08-22. Status re-read off the working tree 2026-08-25, not off the banners:
  - `CoreFHorzQHExpAssetTests` (48 subtests) — **implemented and substantially validated.**
    `ExperienceAsset` now carries **256 QH raws** under
    `ValueFnIter/FHorz/ExperienceAsset/QuasiHyperbolic/` (8 directories x 32:
    `{base, DivideConquer, GridInterpLayer, DivideConquerGridInterpLayer}` x
    `{nosemiz, ExpAssetSemiExo}`), plus 8 dispatchers, with live routing at
    `ValueFnIter_Case1_FHorz.m:388`/`:398`. Landed across `d634db8b`, `b6bc5acf` and `5cada730`
    (the last being the 2A1 tiers, 96 raws across DC2A/GI2A/DC2A_GI2A). The earlier claim in this
    doc that the family had "0 QH raws" and that "every subtest errors at its first ValueFnIter
    call" was true on 2026-08-19 and is now wrong — do not trust it.
    The 2026-08-22 run reached **figs 1-43 of 48, 217 checks**, then aborted in
    `CoreFHorzQHExpAsset_d1_z_noe_semiz_with2A1` (fig 44) on a genuine
    `Out of memory on device` from `gpuArray/arrayfun` in `CreateReturnFnMatrix_ExpAsset_Disc`.
    That is GPU capacity, not correctness — the same OOM ceiling every ExpAsset bank hits on its
    largest 2A1+semiz variant. Figs 44-48 remain unrun for that reason.
    **Three lines in that diary are nonzero and all three are fine**: `Naive DC2A (Policy)` = 2,
    `Naive DC2A (Policyalt)` = 1, `Sophisticated DC2A (Policy)` = 1. Each is followed by its own
    diagnostic — `differs at 13 of 210080 state-age points; max|dV| there = 0 (0 => tied optima,
    not a wrong argmax)` — so `V` agrees exactly and only the argmax tie-break differs, at 13 and
    3 points respectively, all at age 14 in dim-1 index range 87..100 of 101. A plain
    grep-for-nonzero flags this diary; read the nine `[diag]` lines before concluding anything.
  - `CoreFHorzQHExpAsseteTests` (24 subtests) — **done and GPU-green.** The toolkit has 128 QH
    raws under `ExperienceAssete/QuasiHyperbolic/`, four `QuasiHyperbolicExpAssete*` dispatchers
    plus four SemiExo ones, and live routing at `ValueFnIter_Case1_FHorz.m:401`/`:411` (committed
    `b6bc5acf`). Re-run 2026-09-01 and green: **1624 checks, 24/24 figures, no errors** — Naive and
    Sophisticated on V / Valt / Policy / Policyalt across each lowmemory ladder, plus 24
    `ValueFnFromPolicy` oracle checks. Identical check count to the 2026-08-18 run, which
    confirms the beta0 refactor and the `ValueFnFromPolicy` hierarchy change left this family
    alone. 1296 exactly zero and 328 at the ULP floor (worst `5.588e-09`), every one of them on
    `ValueFnFromPolicy` or a cross-method comparison; the August run reported the same values
    under `%2.8f`, where all but two of them rounded to `0.00000000`.
    One toolkit limit remains but is not reachable from this bank:
    `QuasiHyperbolicExpAsseteSemiExo_{DC,GI,DC_GI}` error on `N_a1==0`, and the noa1+semiz
    block (figs 5-8) is base-method only.
  - `CoreFHorzQHExpAssetzTests` (24 subtests) — **done and GPU-green, re-run 2026-09-01.**
    `ExperienceAssetz` carries **128 QH raws** (64 nosemiz + 64 semiz) after `6031762b` added the
    24 nosemiz 1A raws; the `QuasiHyperbolicExpAssetzSemiExo` dispatcher and the three
    `{DC,GI,DC_GI}` sub-dispatchers all exist, and no `not yet implemented` error survives
    anywhere in the family. The current run is **1512 checks, 24/24 figures, no errors** — 1248
    exactly zero and 264 at the ULP floor (worst `3.725e-09` = 1 ULP), all of them on
    `ValueFnFromPolicy` or cross-method comparisons. Covers all four solver tiers x nod1/with-d1
    x no-e/with-e x Naive/Sophisticated, including the with-e 2A paths at lowmemory 3 and the
    beta0=1 degeneracy checks that collapse QH onto the exponential.
    `ValueFnFromPolicy_FHorz_QuasiHyperbolic_ExpAssetz_SemiExo_GI` was added earlier
    (`2f291d33`) to close the last gap — ExpAssetz had been the only family missing a SemiExo_GI
    value-from-policy. The earlier 1268-check figure predates the 1A tiers and the `%.3e`
    conversion; do not compare the two runs' zero counts directly.
  - `CoreFHorzQHExpAssetzeTests` (12 subtests) — **done and GPU-green, re-run 2026-09-01.**
    `ExperienceAssetze` carries **64 QH raws** after `6031762b` added the 12 nosemiz 1A raws and
    three sub-dispatchers, the latter taking over the 2A routing that had lived in the family
    dispatcher. **920 checks, 12/12 figures, no errors**, 772 exactly zero and 148 at the floor.
    Its previously recorded "776 checks, all zero" was measured under `%2.8f` — see the ULP-floor
    section; the numbers did not change, the format string did.
  - `CoreFHorzQHTests` (baseline, 32 subtests) — 4016 checks, none nonzero. Note this diary uses
    a different closing-marker style from the ExpAsset-family banks, so the per-figure counting
    used above does not apply to it.
  - `CoreFHorzTPathQHTests`: ~~has never produced a diary~~. All 3 parts were green on
    2026-10-23 (486 checks, 0 failed). See the transition-path section at the end of this doc.
- **QH**: RiskyAsset is now the only family with no QH mirror, and it has no QH raws.
  ~~ExpAssetU and ExpAssetsemiz~~ were closed at the end of August, and both mirrors have diaries
  dated 2026-10-02. **No QH mirror has a with2A2 tier yet.** That is the last item in the with2A2
  programme.
- **EZ**: the FHorz mirrors still exist only for the baseline and RiskyAsset. The ExpAsset family
  has no Epstein-Zin coverage, and the toolkit has no EZ raws for those families either.
  The InfHorz EZ bank (`CoreInfHorzTests/withEpsteinZinPreferences`) is complete: eight parts,
  GPU-green at 568 checks on 2026-10-28, committed; see the InfHorz section.
- **Panel means are not reproducible across calls.** `SimPanelIndexes_FHorz_*` simulates each
  agent's lifecycle inside an unconditional `parfor`, so the shock draws happen on the workers
  and a client-side `rng(1)` does not reset their streams. Two calls on identical models give
  different panels. (The seedpoint draw *is* on the client and so is reproducible.) The noa1
  cross-tests originally printed a panel-mean difference under a `this should be zero` label;
  as of 2026-08-18 it is split out into its own `sim panel means should roughly match` line
  across 32 files / 56 sites, so the diaries are once again clean under a grep-for-nonzero.
  Anything comparing panels must be written as a tolerance check, never an exact zero.
- **QH banks run no panel simulation** at all — by design, see "Scope of the exotic-preference
  mirrors" above. Not a gap.
- **RiskyAsset with2A: DONE and GPU-green** (2026-08-19). All 48 raws
  (`{DC2A, GI2A, DC2A_GI2A}` × `{nosemiz, SemiExo}` × 8) plus 2A routing in all six dispatchers.
  Figs 33-48, 754 checks, every exact check zero. RiskyAsset core raws 80 -> 128, matching
  ExperienceAsset exactly; the two families now cover the same 8 shock/decision combinations
  across {base, DC, GI, DC+GI} × {nosemiz, SemiExo} with a 2A variant in each of the 6 DC/GI
  directories. Base dirs are unaffected: brute force Krons the a1 dimensions, so no separate 2A
  raw is needed there. See the status section near the top for the supporting toolkit changes.
- **RiskyAsset calls its cross-tests as bare `fn(...)`, not `output=fn(...)`.** Every other
  bank uses the `output=` form. Any cross-bank tally that greps `^output=` will silently
  report 0 cross-tests for this bank instead of 25.
- **Missing Epstein-Zin raw**: `RiskyAsset/EpsteinZinSemiExo` has 7 of the 8 noa1
  combinations — `RiskyAsset_EpsteinZin_noa1_e_semiz` (d1, z, e, semiz) is absent while all
  seven siblings exist. Looks like an oversight rather than a deliberate omission.
- ~~RiskyAsset is the one bank that recently ran clean to completion.~~ No longer true. The suite
  index lists the most recent run of every bank.
- ~~ResidualAsset: blocker, 60 raws to write, `ValueFnFromPolicy` gate, `noz`/`e` builders,
  downstream gaps (StationaryDist noz/semiz/GI, SimPanel), DC/GI silently ignored, `lowmemory=2`
  returning zeros.~~ **All closed 2026-12-10** (toolkit `5b540514`, bank `060f42b`; 681 checks, 0
  failed). RankDependentEUtility added 2026-12-11 (`52e7f681`, sub-bank `24e3017`, 339/0; no
  semiz). What is left for the family: QH/EZ mirrors (none exist), the with2A1 tier (two standard
  assets alongside the residual asset; DC/GI and the `_e`/`_ze` raws currently refuse `l_a1>1`), two
  residual assets (`l_r>1`), and transition paths.
- **`CreaterprimePolicyResidualAsset_Case1` converted to `z_gridvals` 2026-08-25 (green 2026-12-10).** It was
  the only member of the `CreateXprimePolicy*` family taking a stacked `z_grid` — every sibling
  (`...ExperienceAssetz`, `...ze`, `...InheritanceAsset`, and the `_J` variants) takes gridvals.
  It sliced marginals onto *separate* dimensions, which silently tensor-products them and so
  cannot represent a joint grid: a discretised VAR1 would have been read as garbage with no error.
  Now every z component sits on one dimension, `shiftdim(z_gridvals(:,k),-l_a-l_r)`. Invisible at
  `l_z==1`, which is every residual-asset model that exists, which is why it never bit.
  Fixed in the same pass: `z5vals` was referenced by 20 `arrayfun` branches and never assigned;
  and `StationaryDist_FHorz_ResidAsset` passed a z-only grid alongside `n_ze`, so the helper
  indexed past the end of it as soon as the model had an `e`. The subfn now takes `z_gridvals_J`
  (matching `StationaryDist_FHorz_ExpAssetzSemiExo`) and builds the joint (z,e) gridvals itself.
- **`d1vals(1,1,1,1)=d_grid(1)` removed 2026-08-25.** It sat in the `l_d==1 && l_a==1 && l_z==1`
  branch of `CreaterprimePolicyResidualAsset_Case1` — one of ~100 — and overwrote a single
  policy-derived `d` value with the first grid point, commented only `% Requires special
  treatment`. No reading of the surrounding code makes it correct; it looks like a debugging
  leftover. Confirmed 2026-12-10: cross-test 4 (ResidAsset vs ExperienceAsset) agrees exactly,
  StationaryDist included, without it.
- ~~`CreaterprimePolicyResidualAsset_Case1` guards its `a4` case with `if l_a>=1`.~~ Fixed to
  `l_a>=4` in `5b540514`. Still cosmetic-but-misleading: `CreateResidualAssetFnMatrix_Case1` names
  its parameter `z_grid` while every caller passes joint gridvals (`z_gridvals_J(:,:,jj)`, or the
  joint (semiz,z,e) gridvals).
- **OOM ceiling**: every ExpAsset bank's largest `d1_z_e` + 2A/semiz variant exceeds GPU
  memory. Where it lands matters: in ExpAsset/ExpAssetU it hits a *leading* brute-force
  baseline and takes the rest of the script with it; in ExpAssete/ExpAssetz/ExpAssetsemiz
  it hits the *trailing* big-grid block, after that subtest's exact checks have printed.

## InfHorz stationary banks

Written 2026-10-27 from the drivers' part maps, the diaries and the commit messages. The
transition-path banks are in the transition-path table of the suite index, and the GE banks are
in "Other". In this section *variants* and *cross-tests* count distinct subcodes called per part.
*Check sites* counts `fprintf` lines containing `should be` in the bank's own files.

| bank | parts | variants | cross-tests | other subcodes | check sites | latest evidence |
|---|---|---|---|---|---|---|
| CoreInfHorzTests | 11 | 18 | 12 | 3 stats parts | 415 | parts 1, 2, 9 2026-10-27: 178, 0 |
| └ with_CoreInfHorzVFIAlgoTests | 11 | 16 | 1 | 7 scans + 5 -Inf triggers | 144 | parts 1, 2, 8, 9, 11 2026-10-27: 3649, 0 |
| └ withQuasiHyperbolicDiscounting | 6 | 4 | 5 | — | 268 | all 6 2026-10-27: 253, 0 |
| └ withEntryExit | 3 (part 1 off) | 2 | 1 (guards) | — | 77 | parts 2–3 2026-10-12: 18, **3** |
| └ withEpsteinZinPreferences | 8 | 4 + oracle | 5 | — | 225 | all 8 2026-10-28: 568, 0 |
| CoreInfHorzPTypeTests | 15 | — | — | 15 part subcodes | 84 | all 14 original parts GPU-green 2026-10-07; parts 12, 14, 15 2026-10-27: 118, 0 |
| CoreInfHorzInheritAssetTests | 5 | 1 | 2 | 2 stats parts | 221 | parts 1–4 2026-11-30: 139, 0; part 5 2026-11-30: 82, 0 |

### CoreInfHorzTests: tiers

The main bank has no noa1 tier and no V_Jplus1 axis. Neither concept applies to an infinite
horizon.

| tier | parts | variants | cross-tests |
|---|---|---|---|
| 1A nosemiz | 1–2 | 8: `{nod,d} × {noz,z} × {noe,e}` | 4: `{nod,d} × {plain, e}` |
| 2A nosemiz | 3–5 | **2: `{nod,d}`, z only, no e** | 4: second state ignored, first state ignored |
| 1A semiz | 9–11 | 8: `{nod1,d1} × {noz,z} × {noe,e}` | 4: trivial z with semiz; a semiz that is really a markov equals z |
| stats | 6–8 | AutoCorrTransProbs brute force (z, e, z+e, semiz+z, semiz+z+e); conditional restrictions in CrossSection, AllStats and AutoCorr against brute force (1A and 2A); `whichcombos` | — |

Each variant runs the base solve and the grid-interpolation solve (`gridinterplayer=1`,
`ngridinterp=5`). On both it checks `lowmemory` 0 vs 1, `howards=0` (pure VFI) against the
default, and the `ValueFnFromPolicy` oracle. It then compares the stationary distribution with and
without GI on a big `a_grid` (a `close to zero` line), checks the iid-e marginal against `pi_e`, and
runs the downstream commands: AggVars, AllStats, AutoCorrTransProbs, CrossSection, ProbDensityFn,
ValuesOnGrid, PolicyInd2Val, and SimPanelValues against the distribution.

The solver-algorithm axis lives in VFIAlgo rather than here: Howards variants, greedy Howards,
postGI and preGI, endogenous VFI, and sparse vs dense.

**Runtime evidence is thin for parts 3–8, 10 and 11.** The current diary (10-27) covers only
parts 1, 2 and 9. The commit messages record parts 1–2 and 6 as GPU-green on 2026-10-21. The other
parts have no surviving CoreSummary line because later partial runs overwrote the diary.

### with_CoreInfHorzVFIAlgoTests

This sub-bank compares solver algorithms on the same model, rather than covering shock or asset
shapes.

- **Parts 1–2:** without d and with d, each on `{noz,z} × {noe,e}`. Every config is checked
  against a pure-VFI reference: Howards variants, greedy Howards, postGI and the postGIrepeat
  layer, preGI, `relativevfi=1` (with a `V0=VE+f(exog)` discriminator), `outputkron=1`, and the
  default-vs-explicit identity at beta=0.95 and 0.99.
- **Part 3:** cross-test of a dummy d against no d.
- **Parts 8–9:** the same treatment for semiz and semiz+e.
- **Parts 4–7 and 10 are diagnostic scans, not checks:** maxaprimediff, postGIrepeat, Howards
  settings against beta, Howards on big grids, Howards with two endogenous states, and
  endogenous-VFI runtimes. They print tables to read.
- **Part 11** deliberately triggers -Inf in V under GI, on 30 models: below the natural borrowing
  limit, capped at top z, their semiz twins, and QH. It is the regression guard for the eight
  toolkit commits on -Inf in V with GI and greedy Howards: 2831 checks, 0 failed, 2026-10-27.

### withQuasiHyperbolicDiscounting

- **Variants:** 4, `{nod,d} × {plain,GI}`, z only.
- **Cross-tests:**
  - beta0=1 collapses to the exponential case.
  - z relabelled or duplicated.
  - Howards on vs off for Sophisticated.
  - Interface guards.
  - Endogenous VFI for Naive, plain vs endogenous at every call site of the exponential solve,
    together with the Sophisticated refusal.
- **Status:** GPU-green on 2026-10-21 and again on 2026-10-27, at 253 checks.

### withEpsteinZinPreferences

The EZ sibling of the QH sub-bank, built 2026-10-22 to 28 in three rounds (Tier 1, the
feasibility-conventions round, Tier 2), each committed only after its GPU run was green. Every
model is run three times: consumption units (`EZutils=0`), utility units with a positive-valued
utility fn, utility units with a negative-valued one. V and Policy only. z is overridden to a
riskier process than the parent's (innovation std 0.2) so that risk aversion moves the policy.

- **Variants:** 4, `{nod,d} × {plain,GI}`, z only (figs 1–4), plus a brute-force oracle: a tiny
  model iterated to a fixed point by loops written from the recursion formulas, sharing nothing
  with the toolkit.
- **Cross-tests:**
  - Collapse to vNM: gamma=1/phi in consumption units (V an affine transform of the vNM V),
    EZriskaversion=0 in utility units; EZoneminusbeta=1 vs manual scaling; homogeneity of degree
    one in consumption units, at gamma=3 and gamma=20. Policy comparisons between two different
    solves are graded through the EZ value of the other solve's policy (ValueFnFromPolicy), with
    the raw index difference printed as a diagnostic, because near-ties can flip a grid point in
    infinite horizon.
  - z disguises: split, permuted, degenerate vs a 1-point z, and a two-dimensional z vs the
    equivalent single z on both lowmemory paths.
  - Interface guards (every refusal asserted by a phrase of its message) and the 2A probe, which
    shows two endogenous states WORK on the plain EZ path and so are tested rather than guarded.
  - Feasibility conventions (part 6, the deliberate trigger that was red before the 2026-10-27
    toolkit fix): a dead state under negative utility used to come out of the sign chain as +Inf,
    and a return of exactly zero used to be rewritten to -Inf. Both fixed in both horizons; the
    FHorz twin is CoreFHorzEZTests part 8.
  - -Inf in V under the grid interpolation layer (part 8): the EZ twin of the VFIAlgo bank's
    part 11, two devices, at the defaults and with Howards never switched off, firing counts
    positive.
- **What the recursion identity does here:** every solver variant rebuilds the Epstein-Zin
  recursion from the FORMULA at the returned policy (with the two-point interpolated transformed
  expectation under GI) and prints beside it the same identity at the vNM-collapse risk
  aversion, which must be well above zero. That pair is what makes a wrong exponent or a dropped
  sign convention loud.
- **Toolkit work the bank drove:** interface guards and maxiter/verbose in the EZ dispatcher and
  raws (`cce9fe3e`); `ValueFnFromPolicy_InfHorz_EpsteinZin` (same commit); the feasibility
  conventions in all 156 EZ files of both horizons plus the myopic start (`6fd1dc58`,
  `EZ_feasibility_conventions_proposal.md`); the postGI raws with and without d and the GI branch
  of the dispatcher and of ValueFnFromPolicy (`d9943792`).
- **Refused, with a message, rather than ignored:** noz, e, semiz, endogenousvfi, survival
  probabilities, warm-glow, EZmortalityriskaversion, EZoneminusbeta=2, EZutils=2, lowmemory>1,
  and under the layer preGI, greedy Howards, postGIrepeat>0 and two endogenous states.
  howardssparse is not read on this path (dense two-point Howards, as for QH).
- **Status:** GPU-green on 2026-10-28, all 8 parts, 568 checks.

### withEntryExit, InheritAsset

- **EntryExit:**
  - Part 1 (endogenous exit) is off by default, as the driver explains.
  - Part 2 is general equilibrium with entry and exit. The latest diary shows **3 failed** checks
    there, and they have not been diagnosed.
  - Part 3 holds the guards and out-of-scope probes.
- **InheritAsset:** one supported tier (d1, noa1, z, noe), a cross-test against a de-risked
  inheritance asset in the plain one-asset model, and shape guards. Every other shape errors.
  Part 4 (GPU-green 2026-11-30, 109 checks) covers EvalFnOnAgentDist_AutoCorrTransProbs_InfHorz:
  the de-risked model against the plain one (one and five periods, quintile TransitionProbs, a
  conditional restriction), an estate-tax aprimeFn against a brute-force dense transition under
  the stationary and a uniform distribution, with a discriminator (a' separated from z' must
  differ), and the n_e/n_semiz/gridinterplayer refusals.
  Part 5 (GPU-green 2026-11-30, 82 checks) covers EvalFnOnAgentDist_CrossSectionCovarCorr_InfHorz and
  EvalFnOnAgentDist_ProbDensityFn_InfHorz: de-risked vs plain (with a conditional restriction), and
  the estate-tax model vs the same statistics by hand, under the stationary and a uniform distribution.

### CoreInfHorzPTypeTests

The InfHorz counterpart of CoreFHorzPTypeTests. Each part is one subcode:

- **Parts 1–8, the type machinery:**
  - The Names_i forms.
  - Grouped AllStats and AggVars via z-identity.
  - Identical types vs one solve, and two types vs separate solves with and without d.
  - A zero-mass type.
  - Shocks per type: grids, n_z and ExogShockFn.
  - The discount factor per type.
  - No z.
- **Parts 9–15, the PType stats commands:**
  - Conditional restrictions in AllStats against brute force.
  - The four new PType commands: ValuesOnGrid, CrossSectionCovarCorr, AutoCorrTransProbs and
    SimPanelValues.
  - Grouped CrossSection and AutoCorr via z-identity.
  - `whichcombos` with the type dimension.

### Gaps relative to FHorz

- **No asset-family banks.** There is no InfHorz ExperienceAsset, RiskyAsset or ResidualAsset
  bank. InheritAsset is the only asset family, and it covers one tier.
- **The 2A tier is two variants, not a tier.** It has z only, no e, no semiz, and no
  `{noz}` cell. FHorz runs 16 variants at with2A.
- **Exotic preferences:** QH and EZ are green, and there is no AA or GP mirror. Both mirrors are
  z-only: no e and no semiz (the toolkit refuses both under InfHorz exotic preferences).
- **No divide-and-conquer tier** in any InfHorz stationary bank.
- **The main bank's diary is partial,** as described above. One full run, with every doPart set
  to 1, would re-establish evidence for parts 3–8, 10 and 11.

## General-equilibrium banks

Written 2026-10-27. Stationary GE has its own two banks. GE also appears inside banks whose main
subject is something else, which are listed at the end of the table.

| bank | parts | files | check sites | latest evidence | git |
|---|---|---|---|---|---|
| CoreStationaryGeneralEqm | 18 | 23 | 129 | **all 18, 2026-10-09 (diary `_allparts_2026-10-09b`): 137 checks, 2 failed**, both the known InfHorz lsqnonlin failure (below) | committed |
| CalibAndEstim/CalibStationaryGeneralEqmTests | 11 (only part 11 on) | 18 | 93 | OLG parts 1–6 green 2026-10-13 (66/0 + 73/0 + part 6); latest diary, part 11 2026-10-22: 18, **1** | **untracked** |
| *GE inside other banks* | | | | | |
| CoreInfHorzTests/withEntryExit, part 2 | 1 | | | 2026-10-12: 12, **3** | committed |
| every FHorz TPath variant | | | | a one-iteration GE path (Anderson) as a shape check | |
| FHorz TPath Algo and PTypeAlgo | 2 + 3 | | | GEnewprice 1/2/3 compared, plus GEptype islands; PTypeAlgo 84/0, Algo 101/1 | committed |
| CoreFHorzTPathPTypeTests, parts 4–9 | 6 | | | GE with types vs no-PType, GEptype, `_tminus1/_tplus1` by type; run in progress | modified |
| CoreInfHorzTPathTests, part 6 | 1 | | | localsearch inside a real GE path; no surviving CoreSummary line | committed |

Here *check sites* counts `fprintf` lines with `should be` or `should NOT be`.

### CoreStationaryGeneralEqm

The model is Aiyagari-style with endogenous labour and a government. It has three GE prices
(`r`, `Tr`, `tau_c`) and three GE conditions (CapitalMarket, GovBudget, ConsTax). The bank runs
four families: InfHorz, FHorz, InfHorz PType and FHorz PType (`N_i=2`, `sigma` 2.2 vs 1.8). It
draws no figures, so the diary is its only output.

| parts | what | families |
|---|---|---|
| 1 | `constrainpositivemethod` round trips. These are pure transform checks with no solve. | — |
| 2, 4, 6, 8 | **fminalgo agreement**: 1 (fminsearch), 5 (shooting), 8 (lsqnonlin), 9 (Anderson Type-II and Type-I) all reach the same equilibrium; 4 (CMA-ES) runs in FHorz only | all four |
| 3, 5, 7, 9 | **constraint invariance**: `constrain0to1` on r, `constrainpositive` on Tr (unset, `'softplus'`, `'log'`), `constrainAtoB` on tau_c, all three together; each must reproduce the unconstrained answer | all four |
| 10–13 | `intermediateEqns` (plain, chained, AggVar-consuming), `jequaloneDist` as a function, and shock grids determined in GE (`pi_z` age-invariant, age-dependent, for one ptype only) | all four |
| 14–15 | **GEptype**: GE conditions by ptype (identical types, solved types, distinct types vs an independent re-derivation, all-three-per-type vs two solo solves, a per-type intermediate) | FHorz PType, InfHorz PType |
| 16–17 | GEptype constraint invariance, fminalgo 1/5/9 (a constrained per-type price spans N_i slots) | FHorz PType, InfHorz PType |
| 18 | `multiGEweights` reach lsqnonlin (4 conditions in 3 prices, one of them conflicting) | FHorz |

Three design points carry the bank:

- **`maxiter=0` neutral variants (parts 10–15).** These evaluate the GE conditions once at the
  prices in `Params`, so a variant costs one model solve rather than about 150. Two such runs of
  the same model must agree **bit-identically**, so these are identity checks, not "near zero"
  ones. Each has a geared "should NOT be zero" partner, so nothing passes vacuously, and a
  frozen-grid re-evaluation that catches a grid left stale at the initial prices.
- **The `log` vs `softplus` non-vacuity guard.** `log` is the only non-default
  `constrainpositivemethod` that goes through a full GE solve. The bank checks that it *differs*
  from `softplus`, which proves the option reaches the solver at all. Its invariance check is
  deliberately loose: on InfHorz the `log` run does not really converge.
- **The run is cut to about 11 h.** It was about 25 h before 2026-10-09: CMA-ES runs in part 4
  only, InfHorz Anderson Type-I is capped at 500 iterations, the shooting factors were retuned,
  and part 18 was redesigned. Each change is explained in its subcode.

Toolkit bugs these parts found while being built (all fixed):

- `gpuArray` called on a function-handle `jequaloneDist` in FHorz GE.
- `maxiter=0` with a per-type price, in all three PType dispatchers.
- A ptype-as-a-dimension `jequaloneDist` that could never be reached.
- `paramnamesptype` never built in InfHorz PType.
- InfHorz and MixHorz GEptype subfns that did not exist.
- `multiGEweights` dropped before lsqnonlin.

### CalibStationaryGeneralEqmTests

This bank tests `CalibrateOLGModel` (parts 1–6) and `CalibrateBIHAModel` (parts 7–11), in both
joint and nested mode. The model is the same three-price one. Each horizon runs: the moment vector
plus GE conditions vs hand-built (exact), objective forms and lsqnonlin `resnorm` (exact),
joint vs nested at the same prices, round trips (`{joint, nested} × {lsqnonlin, fminsearch}`),
then shocks, CustomModelStats, intermediateEqns and `jequaloneDist` as a function, and runtime.

**OLG is green on current code** (2026-10-13). **BIHA is not settled.** In the InfHorz economy,
`beta*(1+r)` sits so close to 1 that the 0.01 finite-difference probes leave the stationary region
(`K` hits the grid top, or V diverges). The joint round trips therefore fail, and the latest run's
one failure is part 11(a), where the joint ExogShockFn run did not run. The bank is untracked and,
per the test-first rule, stays so until BIHA is green. The PType versions are planned for this same
bank.

### Coverage by command and option

| GE entry point | tested in |
|---|---|
| `HeteroAgentStationaryEqm_Case1_FHorz` | CoreStationaryGeneralEqm, CalibSGE, FHorz TPath PType and Algo banks |
| `HeteroAgentStationaryEqm_InfHorz` | CoreStationaryGeneralEqm, CalibSGE, InfHorz TPath, EntryExit |
| `HeteroAgentStationaryEqm_Case1_FHorz_PType` | CoreStationaryGeneralEqm, FHorz TPath PType |
| `HeteroAgentStationaryEqm_InfHorz_PType` | CoreStationaryGeneralEqm |
| `CalibrateOLGModel`, `CalibrateBIHAModel` | CalibSGE |
| `HeteroAgentStationaryEqm_MixHorz_PType` (incl. its GEptype subfn) | CoreStationaryGeneralEqm parts 21–25 (built 2026-12-08, **not yet run**) |
| **`HeteroAgentStationaryEqm_FHorz_PType2L`** | **nothing** |
| **`HeteroAgentStationaryEqm_FHorz_CPU`** | **nothing** |
| **`CalibrateOLGModel_PType`, `CalibrateBIHAModel_PType`** | **nothing**; planned in CalibSGE |

| option | tested | not tested |
|---|---|---|
| `heteroagentoptions.fminalgo` | 1, 4 (FHorz only), 5, 8, 9 (Type-I and Type-II) | **0, 2, 3, 6, 7** |
| `transpathoptions.GEnewprice` | 1, 2, 3 | — |
| constraints | `constrain0to1`, `constrainpositive` (`softplus`, `log`), `constrainAtoB`, all three together, and per-type under GEptype | — |
| other | `intermediateEqns` (and per ptype), `GEptype`, `multiGEweights`, shock grids in GE, `jequaloneDist` as a function, `maxiter=0`, the `n_p` price-grid path (part 26, from 2026-12-08, not yet run) | a `jequaloneDist` function handle in **PType** GE |

### Known failures

- **InfHorz `fminalgo=8` (lsqnonlin) does not converge**, in both the plain and PType families. It
  stops with the largest GE condition about 0.07 and `tau_c` negative, 0.065 and 0.069 away from
  fminalgo=1. This has happened in every full run since 2026-09-20, and FHorz is fine. The likely
  cause is `finitedifferencestepsize=1e-2`. For `|x|<1` that is an *absolute* step, about 25% of
  `r=0.04`, so the Jacobian is a wide secant; on InfHorz, where `K(r)` is steep, the probes land
  far from the solution. This is the same wall that breaks the BIHA joint calibration. The
  default is unchanged (the user's call). These two lines are the bank's whole failure count, so
  any third failure is new.
- **CMA-ES (`fminalgo=4`) does not reproduce from run to run,** even with the rng fix, so its
  numbers are not a regression baseline. Two non-PType lines still hold it to the tight
  `near zero` bar, while the PType ones use `this should be small`. The tight ones will
  eventually fail spuriously.
- **EntryExit part 2 had 3 failures** (2026-10-12), not yet diagnosed.

### Gaps

- **Three GE entry points have no test at all:** PType2L, the CPU path and the two PType
  calibration commands. MixHorz PType (and its GEptype subfn, built test-first 2026-09-23) has
  parts 21–25 since 2026-12-08, not yet run. `fminalgo=9` and `countGEsolves` were added to
  MixHorz the same day and run there for the first time.
- **fminalgo 0, 2, 3, 6 and 7 are untested.** 6 is constrained fmincon, which needs bounds.
- **A `jequaloneDist` function handle in PType GE is untested.** The bank's PType
  `jequaloneDist` is numeric.
- **Every test uses one model,** the three-price Aiyagari one. There is no asset-family GE (no
  ExpAsset or RiskyAsset in GE), no semiz GE, and no EZ or QH preferences in stationary GE.
- **The BIHA calibration is not green,** as described above.

## Transition-path banks

Written 2026-10-27 from the drivers' part maps, the diaries, the commit messages and the toolkit
source. It replaces the 2026-09-05 survey. That survey's claims "five of six banks have never
produced a diary" and "554 of 1718 check sites ever executed" no longer hold.

In this section, *check sites* counts `fprintf` lines containing `should be` in each bank's own
files. *Subcodes* counts the bank's subcode files, excluding cross-tests.

| bank | parts | subcodes | cross-tests | check sites | of which `close to zero` | latest evidence |
|---|---|---|---|---|---|---|
| CoreFHorzTPathTests | 13 | 31 | 6 | — | — | **all 13, 2026-10-29: 1814 checks, 0 failed** (parts 9-13 added 2026-10-27/28) |
| └ withQuasiHyperbolicDiscounting | 3 | 8 | 2 | 446 | 32 | **all 3, 2026-10-23: 486, 0** |
| └ with_CoreFHorzTPathAlgoTests | 2 | 2 | — | 29 | 2 | both, 2026-10-26: 101, **1** (part 1) |
| └ doParts 12-13 (was CoreFHorzTPathTwoEndoTests, merged 2026-10-28) | 2 | 8 | — | 256 | 16 | **256, 0** (2026-10-29, inside the full run) |
| └ withUncertainTransitionPath | 14 | 14 | — | 239 | 0 | **all 12, 2026-11-06: 234 of 235** (the one fixed and re-run 2026-11-09: part 12, 33, 0); part 13 2026-11-26: 45, 0; parts 7, 13, 14 2026-12-03: 108, 0 |
| CoreFHorzTPathExpAssetTests | 2 | 9 | — | 261 | 16 | 2026-10-23: **dies in doPart(1)**, GPU OOM |
| CoreFHorzTPathExpAssetzTests | 3 | 5 | 2 | 173 | 8 | 2026-10-23: **dies in doPart(1)**, the same OOM |
| CoreFHorzTPathRiskyAssetTests | 5 | 16 | 5 | 422 | 16 | **never run**: test-first, and the toolkit refuses `riskyasset` on a path; untracked |
| CoreFHorzTPathPTypeTests | 13 | 15 | — | 160 | 9 | run in progress 2026-10-27, past doPart(12) at 10:34; no closing banner yet |
| └ with_CoreFHorzTPathPTypeAlgoTests | 3 | 3 | — | 30 | 2 | **all 3, 2026-10-27: 84, 0** |
| CoreInfHorzTPathTests | 6 (part 3 off) | 14 | — | 737 | 97 | parts 4–5, 2026-10-13: 117, 0 |
| └ with_CoreInfHorzTPathAlgoTests | 2 | 7 | 1 | 57 | 5 | both, 2026-10-06: 96, **12** (part 1) |
| └ withUncertainTransitionPath | 12 | 12 | — | 221 | 0 | **all 12, 2026-12-02: 305, 0** |
| **total** | | | | **3667** | **235** | |

Four of the eleven have a clean, complete latest run: the main FHorz bank, its QH mirror,
PTypeAlgo, and (if its run finishes green) PType.

### What a TPath variant tests that a stationary variant does not

The extra axis is **`transpathoptions.fastOLG` ∈ {0,1}**. It is crossed with the same
`{base, DC, GI, DC+GI}` ladder and the same `lowmemory` ladder as the stationary banks. On top of
that, each variant runs four oracles:

- **Do-nothing TPath.** A constant `PricePath`/`ParamPath` must reproduce the stationary solve
  exactly, on `V`, `Policy` and `AgentDist`. This is the load-bearing oracle of the whole TPath
  suite. It is the only one that pins the path code to an independently computed answer rather
  than to another tier of itself.
- **One iteration of the GE path** (`maxiter=1`, Anderson `GEnewprice=2`), with and without
  fastOLG and with and without GI. It is a shape check; the GE solver algorithms themselves are
  compared in the Algo sub-banks.
- **Big-`a_grid` GI convergence.** These are the `close to zero` lines.
- **Statistics along the path.** Since 2026-10-20, every main-bank variant checks
  `EvalFnOnTransPath_AllStats_Case1_FHorz` and `LifeCycleProfiles_TransPath_FHorz_Case1` against
  the standalone commands period by period.

`V_final` is a mandatory input to every path solve, so the terminal condition is exercised by every
variant. There is no rarely taken branch like the stationary `V_Jplus1`, which produced eleven
defects in the stationary families.

### CoreFHorzTPathTests

| parts | what |
|---|---|
| 1–2 | nosemiz, figs 1–8: `{nod,d} × {noz,z} × {noe,e}`, plus cross-tests `z as e` and `z and e` |
| 3–5 | semiz, figs 9–16, plus cross-tests `semiz as z` |
| 6 | `_tminus1` and `_tplus1` in the GE conditions, and `LifeCycleProfiles` with lagged and led FnsToEvaluate |
| 7 | population demographics; semiz in-path aggregates vs the standalone commands; `simoptions.fastOLG` 0 vs 1 inside the path |
| 8 | z and e grids that vary over the path (incl. semiz models, shock fns on a path, moving `pi_z`/`pi_e`, a `fastOLG=0` path with a `fastOLG=1` dist) |

All 8 parts ran on 2026-10-23: 860 checks, 0 failed.

**QH mirror:** Naive and Sophisticated with the `Valt`/`Vunderbar`/`Policyalt` channels, the
beta0=1 collapse onto the exponential case, and time-varying grids. All 3 parts green on
2026-10-23.

**Algo sub-banks (FHorz and PType):** these compare the GEnewprice algorithms (shooting,
Anderson, and so on) against each other on models without and with d. PTypeAlgo adds GEptype
islands.

### The experience-asset, two-endo and risky-asset banks

- **ExpAsset (8 variants + time-varying grids) and ExpAssetz (4 variants + fake-z cross-tests
  + time-varying grids):** both cover withA1 nosemiz only. Their drivers mark semiz and noa1
  `[NOT YET IMPLEMENTED]`, and the toolkit refuses both combinations. **Both currently die in
  doPart(1)** with GPU out-of-memory at
  `AgentDistOnTransPath_Case1_FHorz` (`repelem(N_a1*(a2primeIndexesPath-1),1,2,1)`). The fault is
  the toolkit's memory use, not the tests. Until that is fixed, these 434 check sites are dark.
- **TwoEndo:** 8 nosemiz variants with two standard endogenous states. Merged into CoreFHorzTPathTests as
  doPart(12) (without e) and doPart(13) (with e) on 2026-10-28, and first ran then: 256 checks, 0 failed. Before that it had
  never run.
- **RiskyAsset:** noa1 and withA1 tiers, 16 variants and 5 cross-tests. It was written test-first
  on 2026-09-06 and is untracked. `ValueFnOnTransPath_Case1_FHorz` now refuses
  `vfoptions.riskyasset>=1` with an error rather than silently returning a different model, so
  every variant errors until the toolkit family exists. The scope is in
  `TPath_RiskyAsset_proposal.md` (toolkit repo).

Two annotations in the ExpAsset drivers are still open. They can't be checked until the OOM is
fixed:

- **ExpAsset, figures 2 and 4:** `RUNS BUT: Policy differs by 2`. This is attributed to DC
  breaking ties differently, but that has been asserted, not shown. The stationary banks settle
  such cases by showing `max|dV|=0` at the differing points, and the subcode has the diagnostic
  block for it.
- **ExpAssetz, figure 4:** `Some of the lowmemory are not quite right, seems to be just the
  Policy`. **This is unexplained and is the most likely real defect in the TPath suite.** The
  stationary banks treat a `lowmemory` disagreement as never a tie.

### CoreFHorzTPathPTypeTests

| parts | what |
|---|---|
| 1–2 | Names_i forms; identical types vs one solve |
| 3 | figs 1–2 |
| 4–7 | GE with types vs a no-PType solve, with and without semiz, `fastOLG` 1 and 0 |
| 8 | GE with decoupled types (GEptype) vs solo solves |
| 9 | `_tminus1`/`_tplus1` by ptype |
| 10 | age weights and demographics by ptype |
| 11 | type masses that change over the path |
| 12 | z and e grids that vary over the path, by ptype |
| 13 | experience assets and grid interpolation by ptype |

The 2026-09-05 blocker is gone: `EvalFnOnTransPath_AllStats_Case1_FHorz_PType` and
`LifeCycleProfiles_TransPath_FHorz_Case1_PType` both exist now, and `PerTypeFnsToEvaluate` calls
them live. **Much of this bank is uncommitted.** The live stats calls and the latest extensions to the
driver and 11 subcodes are working-tree changes on top of the 2026-10-07 commit, and parts 12–13
sit in two untracked subcodes. They are
waiting on the run in progress. **Per-type `N_j` is not allowed on a
TPath**, unlike in the stationary PType commands, so there is deliberately no PerTypeNj test.

### CoreInfHorzTPathTests

| parts | what |
|---|---|
| 1 | one endogenous state; only figs 3–4 are live |
| 2 | two endogenous states (figs 9–10) |
| 3 | `_tminus1`/`_tplus1`; **switched off** |
| 4 | localsearch on its own, against DC and with GI; lowmemory as an identity |
| 5 | localsearch with d, and with d plus GI |
| 6 | localsearch inside a real GE path, by shooting and by Anderson; the stationary-GE two-tier invariant; `nlocalsearch` as a starting window |

The driver covers `{nod,d} × {noz,z} × {noe,e}` × DC × GI × lowmemory, with **no semiz**, which
the driver says is deliberate for this build. Only parts 4–5 have a current diary (10-13: 117, 0).
Parts 1, 2 and 6 have no surviving CoreSummary line. The Algo sub-bank compares the GE algorithms
and cross-tests a stacked `d_grid` against a joint one. Its last run (10-06) had **12 failures in
part 1, not yet diagnosed**.

### CoreInfHorzTPathTests / withUncertainTransitionPath

The bank for `UncertainTransitionPath_InfHorz`: a transition with an aggregate shock S, where agents face uncertainty
about next period's S in periods T1,...,T2, solved on the TREE of histories. Companion commands:
`ValueFnOnUncertainTransPath_InfHorz`, `AgentDistOnUncertainTransPath_InfHorz`,
`EvalFnOnUncertainTransPath_AggVars_InfHorz`. The tree is set up by `UncertainTransPathTree`. It has its own driver
and subcodes, and reuses the parent bank's setup and return functions.

| parts | what |
|---|---|
| 1 | the tree itself: counts, probabilities, date-major numbering, segments, prices and parameters on the tree (no solves) |
| 2 | a single history is a deterministic transition (N_S=1, a sure switch, 2-D and 3-D `pi_S`) |
| 3 | identical regimes: every history is the deterministic path; nod z, d z, nod noz, nod z e, GI, DC |
| 4 | the tree built by hand from the deterministic commands, as the ABCP2024 stopgap does it |
| 5 | local consistency on a full-support tree with d |
| 6 | refusals, each by its message |
| 7 | general eqm on the tree by shooting (against `TransitionPath_InfHorz` on a single history and on identical regimes) |
| 8 | Anderson acceleration and price constraints |
| 9 | `_tplus1` and `_tminus1`: at a branching node a condition that uses `_tplus1` holds in expectation over the children |
| 10 | a stochastic discount factor, `name_tplus1` in `DiscountFactorParamNames`, read at the child |
| 11 | local search (shooting and Anderson, certified by a standard sweep) and `transpathoptions.intermediateEqns` |
| 12 | a semi-exogenous state: identical regimes (nod1 z, d1 z, nod1 noz, nod1 z GI), a sure switch and local consistency with a `SemiExoStateFn` parameter that depends on S, general eqm (GI) against `TransitionPath_InfHorz` and on an absorbing tree, and the refusals that remain (local search) |

The strongest oracles are the identities. A single history is `ValueFnOnTransPath_InfHorz` / `TransitionPath_InfHorz`.
Identical regimes give the deterministic path. Every node is one step from its children, rebuilt by hand. Each of
these is paired with a discriminator, so that an identity can't pass because both sides ignore the feature. Two
general eqm solves of the same model are held to 10 times `toleranceGEprices`.

All 11 parts ran green 2026-11-05 (261, 0). Part 11 goes with toolkit changes that include an internal
reference-path option in `ValueFnOnTransPath_InfHorz`, which nearly every part of the parent bank calls, so the
parent bank was re-run in full (3105, 0, 2026-11-05) before they were committed.

Part 12 (semiz) ran green 2026-12-02 (44, 0), with parts 1-11 again (305, 0 in all). Before it, semiz on the InfHorz tree was neither refused nor
tested.

Not covered (refused by the command): stockvars, permanent types, z and e that vary over the path as grids, and
local search with semiz. The FHorz version is CoreFHorzTPathTests / withUncertainTransitionPath, below.

### CoreFHorzTPathTests / withUncertainTransitionPath

The bank for `UncertainTransitionPath_FHorz`, the finite horizon (OLG) counterpart of the InfHorz bank above. Companion
commands: `ValueFnOnUncertainTransPath_FHorz`, `AgentDistOnUncertainTransPath_FHorz`,
`EvalFnOnUncertainTransPath_AggVars_FHorz`. The tree is the same `UncertainTransPathTree`, shared by both horizons, with
parameters that depend on age (N_j-by-T) and on S (`ParamPath.(name).S1, .S2, ...`). It has its own driver
(`CoreFHorzUncertainTPathTests.m`) and subcodes, and reuses the parent bank's setup and return functions.

| parts | what |
|---|---|
| 1 | the tree with vector (age-dependent) and per-S parameters (no solves) |
| 2 | a single history is a deterministic transition (N_S=1, a sure switch with an age-dependent per-S parameter, 3-D `pi_S`, fastOLG 0 against 1) |
| 3 | identical regimes: every history is the deterministic path; nod z (fastOLG 1 and 0), d z, nod noz, nod z e, GI, DC |
| 4 | the tree built by hand, cohorts aging across every branch |
| 5 | local consistency on a full-support tree with d, every age |
| 6 | demographics that depend on S (age weights and newborns per S): the children of a node start apart |
| 7 | refusals, and the warning on a square (N_j=T) ParamPath entry |
| 8 | general eqm on the tree by shooting (against `TransitionPath_Case1_FHorz` on a single history and on identical regimes) |
| 9 | Anderson acceleration and price constraints |
| 10 | `_tplus1` and `_tminus1` (in expectation over the children at a branching node), and `transpathoptions.intermediateEqns` |
| 11 | a stochastic discount factor, `name_tplus1` in `DiscountFactorParamNames`, given prices and in general eqm |
| 12 | local search (shooting and Anderson, certified by a standard sweep), `transpathoptions.fastOLG=2`, and the internal reference option of `ValueFnOnTransPath_Case1_FHorz` |
| 13 | a semi-exogenous state: identical regimes (nod1 z fastOLG 1 and 0, d1 z, nod1 noz), a sure switch and local consistency with a `SemiExoStateFn` parameter that depends on S, general eqm against `TransitionPath_Case1_FHorz` and on an absorbing tree, and the refusals that remain (newborns that change over the path; local search, until part 14) |
| 14 | local search with a semi-exogenous state: shooting, Anderson and fastOLG=2 against no local search, certified by a standard sweep; the given-price commands; the internal reference option of `ValueFnOnTransPath_Case1_FHorz` with semiz (reference conditional on (d1,d2); nod1 z fastOLG 0/1/2, d1 z, nod1 noz), with the fastOLG=2 layout discriminator; the fastOLG=2 + lowmemory refusal |

The oracles are those of the InfHorz bank, each with a discriminator, plus the FHorz ones: every age of a branching
node is one step from its children, each child's start is its parent moved on one period with the child's newborns and
age weights, and the mass of each age is its age weight at every node.

All 12 parts ran 2026-11-06: 234 of 235, the one failure a missing option default in `ValueFnOnTransPath_Case1_FHorz`,
fixed, after which part 12 ran green 2026-11-09 (33, 0). Part 12 (stage F4) goes with an internal reference-path option
in `ValueFnOnTransPath_Case1_FHorz`, which parts of the parent bank call, so the parent bank was re-run in full
(2787, 0, 2026-11-06) before it was committed.

Part 13 (semiz) ran green 2026-11-26 (45, 0), after parts 1-12 ran green again with its toolkit changes (2026-11-13).

Part 14 (local search with semiz) ran green 2026-12-03 together with parts 7 and 13 (108, 0; part 14 alone 50, 0),
after its toolkit change ran green in CoreFHorzTPathTests parts 4, 5 and 18 (129, 0). With it part 13 lost its local
search refusal (now 44 checks) and part 7 its semiz one (now 14).

Not covered (refused by the command): stockvars, permanent types, experience assets, exoticpreferences, z and e that
vary over the path as grids (age-dependent ones are fine), and with semiz: newborns that change over the path or with
S, and local search with transpathoptions.fastOLG=2 and vfoptions.lowmemory>0.

### Guards: combinations that used to give silently wrong answers

On 2026-09-06 the TPath entry points gained guards for every combination that used to fall
through to the standard-endogenous-state code and return a different model without complaint.
All of them now error:

| combination | where it used to go wrong |
|---|---|
| `riskyasset` on a TPath | never read; it was solved as a standard asset |
| `residualasset` on a TPath | never read; it was solved as a standard asset |
| `experienceasset(z)` + `semiz` | reached the SemiExo subfn, which knows nothing of experience assets |
| QH + `semiz` (compute path and GE path) | QH was dispatched before the semiz branch and never reads `n_semiz` |
| QH + `experienceasset(z)` (GE path) | the ExpAsset substep has no `exoticpreferences`, so QH was dropped |

The guards are at `ValueFnOnTransPath_Case1_FHorz`, `ValueFnOnTransPath_FHorz_QuasiHyperbolic`,
`AgentDistOnTransPath_Case1_FHorz`, `TransitionPath_Case1_FHorz` and
`TransitionPath_Case1_FHorz_PType`. PType needs its own copy because it drives the substeps
directly.

### Gaps relative to the stationary suite

| axis | stationary | TPath |
|---|---|---|
| asset tiers | noa1 / withA1 / with2A / with2A2 | withA1 (plus two endogenous states, CoreFHorzTPathTests doPart 12-13); noa1 only in the never-run RiskyAsset bank |
| families | ExpAsset, U, e, z, ze, semiz, RiskyAsset, ResidAsset | ExpAsset and ExpAssetz, both OOM; RiskyAsset test-first |
| exotic prefs | QH, EZ, AA, GP | QH only (green) |
| semiz | every family | main bank and PType only |
| PType | FHorz and InfHorz | FHorz only; **no InfHorz PType TPath bank** |
| InfHorz | 1A, 2A, semiz, e | no semiz; only parts 4–5 have current evidence |

**The next steps that would most improve coverage**, in order of expected yield:

1. **Fix the ExpAsset TPath OOM** in `AgentDistOnTransPath_Case1_FHorz`. It darkens two banks
   (434 sites), and behind it sit the unexplained ExpAssetz `lowmemory` Policy difference and the
   unverified ExpAsset tie.
2. ~~Run TwoEndo~~ DONE 2026-10-28: merged into CoreFHorzTPathTests as doPart(12)-(13), 256 checks, 0 failed.
3. **Diagnose the 12 InfHorz TPathAlgo failures and the 1 FHorz TPathAlgo failure.**
4. **Re-run InfHorz TPath parts 1, 2 and 6**, and decide whether part 3 should stay off.

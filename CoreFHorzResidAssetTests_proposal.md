# Proposal: `CoreFHorzResidAssetTests` (test-first, full withA1 tier)

A new FHorz core test bank for the residual asset, built on the ExpAsset banks' pattern.

**Premise: this bank is written test-first.** It assumes the solver eventually covers the full
withA1 surface — base / DC / GI / DC+GI, the whole `lowmemory` ladder, with and without
`d1`/`z`/`e`/`semiz` — and that `StationaryDist`, `EvalFnOnAgentDist`, `LifeCycleProfiles` and
`SimPanelValues` all handle `residualasset`. None of that exists yet; §4 and §5 are the
implementation checklist the bank implies.

Scope: **withA1 tier only, 16 variants.** `noa1` does not exist for ResidualAsset (same reason
it does not exist for `CoreFHorzTests`); `with2A1` is deferred.

Supersedes the narrower 2-variant version of this proposal.

Written 2026-08-25. **BUILT 2026-08-25** — all 70 files are on disk under
`CoreFHorzResidAssetTests/`, static-checked (function names, wrapper arities, `fprintf`
specifier counts, bracket balance, every subcode reachable from the main script). Nothing has
been run: this sandbox has no GPU, and the blocker in §2 means nothing could run anyway. Actual
size came out at **661 exact checks** rather than the ~540 estimated below.

---

## 1. Where the solver actually stands today

For calibration, since everything below is aspirational:

| | today | this proposal assumes |
|---|---|---|
| VFI raws | 2 (`_raw`, `_nod_raw`) | **64** |
| solver tiers | base only | base, DC1, GI1, DC1_GI1 |
| `z` | mandatory (explicit `error`) | optional |
| `e` | raw calls commented out | supported |
| `semiz` | nothing | supported |
| `lowmemory` | 0 and 1, no `else` (2 silently returns zeros) | full ladder |
| StationaryDist | `z` and `e` paths; errors on `N_z==0` and on `gridinterplayer==1` | all combos + GI |
| EvalFnOnAgentDist / LifeCycleProfiles | works via `PolicyInd2Val` branch | + semiz + GI |
| SimPanel | none | supported |
| ValueFnFromPolicy | none | supported |

Two existing reference models supply the economics: `IntroToLifeCycleModels/Models36to39/`
`LifeCycleModel38.m` (loss aversion, `r` = lag of consumption, `nod1`, `z`) and
`Workshop/Workshop_2025/.../WorkshopModel11.m` (same with hours as `d1`).

### Blocker that must be cleared before anything runs

`SubCodes/rprimeFnMatrix/CreateResidualAssetFnMatrix_Case1.m:11` passes `d_gridvals` to
`CreateReturnFnMatrix_Disc`, but the parameter is named `d_grid` and `d_gridvals` is not
defined until line 14. Both raws call this at every `jj`, so **every ResidualAsset solve
currently errors** with `Unrecognized function or variable 'd_gridvals'`. Rename the parameter
to `d_gridvals` and delete line 14 — the callers already pass gridvals (`_raw` passes
`d_gridvals`, `_nod_raw` passes `0`), so re-converting would double-convert.

### Why `noa1` does not exist

`rprimeFn` is a function of `(d, a1prime, a1, ...)` — the residual asset is the residual of the
standard asset's choice, so there has to be a standard asset. With `isscalar(n_a)` the
dispatcher sets `n_a1=0` and `N_a=prod(0)=0`, and the return-fn matrix collapses. Structural,
not a missing raw.

---

## 2. The 16 variants

`{nod1, d1} × {noz, z} × {noe, e} × {nosemiz, semiz}`, exactly the ExpAsset withA1 tier.

Because this is the only tier in the bank, the 8 `nosemiz` subcodes sit directly in
`CoreFHorzResidAssetTests_subcodes/` and the 8 `semiz` ones in `.../Semiz_subcodes/` —
matching the ExpAsset bank, where the top level *is* the withA1 tier. When `with2A1` arrives it
gets `With2A1_subcodes/`, and the tier-from-directory rule in `vfittoolkitcoverage.md` keeps
working. Do **not** add a `WithA1_subcodes/` level; that spelling is used only by the QH mirrors.

Figures 1-16, one per variant, in the ExpAsset order (nosemiz 1-8, semiz 9-16).

### `d` structure

Unlike the experience asset, the residual asset has **no decision of its own** — there is no
`d2` analog. So:

| variant | `n_d` |
|---|---|
| `nod1_*_nosemiz` | `0` |
| `d1_*_nosemiz` | `n_d1` |
| `nod1_*_semiz` | `n_dsemiz` |
| `d1_*_semiz` | `[n_d1, n_dsemiz]` |

The semiz decision is the **last** `d`, per the family convention (`ExpAssetSemiExo` uses
`[d1, d2, d3]` with `d3` the semiz decision).

`nod1_noz_noe_nosemiz` therefore has `n_d=0` and no exogenous state at all — the leanest raw in
the family, and the one where `rprime` depends on nothing but `(a1prime, a1)`.

---

## 3. Function signatures the bank pins down

Two decisions the test bank forces, and the implementer should take them from here.

**`ReturnFn`** — the standard ordering with `r` sitting where `a2` sits for the experience
asset:

```
ReturnFn(d..., a1prime, a1, r, semiz, z, e, params...)
```

**`rprimeFn`** — the same list **minus `r`**. That absence is the defining feature of the
family: the residual asset cannot depend on its own current value.

```
rprimeFn(d..., a1prime, a1, semiz, z, e, params...)
```

`semiz` and `e` must both be inputs. This is not optional: `r` is a *budget* residual (lagged
consumption in both reference models), and both `semiz` (employment) and `e` (transitory income)
shift the budget. Leaving them out makes the residual asset economically wrong, and it is what
the cross-tests in §6 would catch first.

Consequence for the implementation: the `rprimeFnParamNames` split in
`ValueFnIter_FHorz_ResidAsset.m:26` is currently

```
if length(temp)>(l_d+l_a1+l_a1+l_z)
```

and has to become `(l_d+l_a1+l_a1+l_semiz+l_z+l_e)`. Same in
`StationaryDist_FHorz_ResidAsset.m` (which has its own copy, with a comment saying the leading
inputs are `(d2,a2)` — already wrong today).

---

## 4. The 64 raws implied

Naming follows `ExperienceAsset` exactly: modifiers `nod1`, `noz`, `e` appended in that order,
`_raw` suffix, method prefix after the family name, `SemiExo` appended to the family name.

```
ValueFnIter/FHorz/ResidualAsset/
  ValueFnIter_FHorz_ResidAsset.m                          % dispatcher
  ValueFnIter_FHorz_ResidAsset[_nod1][_noz][_e]_raw.m     % 8 base
  DivideConquer/
    ValueFnIter_FHorz_ResidAsset_DC.m                     % sub-dispatcher
    ValueFnIter_FHorz_ResidAsset_DC1[_nod1][_noz][_e]_raw.m        % 8
  GridInterpLayer/
    ValueFnIter_FHorz_ResidAsset_GI.m
    ValueFnIter_FHorz_ResidAsset_GI1[_nod1][_noz][_e]_raw.m        % 8
  DivideConquerGridInterpLayer/
    ValueFnIter_FHorz_ResidAsset_DC_GI.m
    ValueFnIter_FHorz_ResidAsset_DC1_GI1[_nod1][_noz][_e]_raw.m    % 8
  ResidAssetSemiExo/
    ValueFnIter_FHorz_ResidAssetSemiExo.m
    ValueFnIter_FHorz_ResidAssetSemiExo[_nod1][_noz][_e]_raw.m     % 8
    DivideConquer/            ..._DC1[...]_raw.m                   % 8
    GridInterpLayer/          ..._GI1[...]_raw.m                   % 8
    DivideConquerGridInterpLayer/ ..._DC1_GI1[...]_raw.m           % 8
```

8 shock/decision combos × 4 methods × {nosemiz, SemiExo} = **64 core raws**, plus 6 dispatchers
(1 family + 3 method + 1 SemiExo + 3 SemiExo method = 8 files). For comparison ExperienceAsset
is 128 core raws, of which 64 are its withA1 tier — so this proposal brings ResidualAsset to
exact parity on the tier it covers.

### Design notes for whoever writes them

These are the places where the residual asset is *not* just ExperienceAsset with a rename, and
where the bank's checks will bite:

- **`rprime` depends on `a1prime`.** ExpAsset's `aprimeFn(d2,a2)` does not touch the standard
  asset's choice; `rprimeFn` does. So the `EV` object is over `(d, a1prime, a1, z)` — a full
  four-way array, not the compact `(d2, a2)` map. This is the memory driver for the whole
  family (see §7 on grid sizes).
- **DC**: divide-and-conquer restricts the `a1prime` range per `a1`. Because `rprime` is
  indexed by `(d, a1prime, a1, z)`, the `rprimeIndexes`/`rprimeProbs` build has to happen on the
  DC-restricted `a1prime` set at both levels, not once up front. Building it whole and slicing
  defeats the point of DC.
- **GI**: the grid-interp layer evaluates `a1prime` on the fine grid, so `rprimeFn` must be
  evaluated at fine `a1prime` values, and its output then goes through the *second*
  interpolation onto `r_grid`. Two interpolation layers compose here; ExpAsset has only one.
  Expect this to be where GI1 differs most from the ExpAsset template.
- **UnKron**: today the dispatcher uses `UnKronPolicyIndexes1_FHorz_z` / `..._2_FHorz_z`. The
  `noz`, `e` and semiz combinations need their siblings, and the GI/DC_GI tiers need the bumped
  level with the trailing `PolicyL2flag` channel. This is the trap recorded for the ExpAsset
  dispatchers: the right UnKron differs by family and by tier, and generalising across them
  silently produces a wrongly-shaped Policy.
- **`lowmemory` needs an `else error(...)`.** Both current raws are
  `if lowmemory==0 ... elseif lowmemory==1` with no fallthrough, so `lowmemory=2` returns
  `V=zeros` silently. Every new raw should close the ladder with an error.
- **`ValueFnIter_Case1_FHorz` must stop silently ignoring DC/GI.** It returns at line 544,
  before `divideandconquer` and `gridinterplayer` are consulted, so today a user asking for DC
  gets a base solve and no warning. Once the raws exist this becomes routing; until then it
  should error.

---

## 5. Downstream commands assumed

The bank calls these as freely as the ExpAsset bank does. What each needs:

- **`StationaryDist_FHorz_ResidAsset`** — exists and already handles `z`, `e` and `z+e`. Needs:
  the `N_z==0` paths (currently an explicit `error`), a `..._ResidAssetSemiExo` sibling, and the
  `simoptions.gridinterplayer==1` path (currently `error('grid interpolation layer not yet
  implemented for residual assets (contact me)')`).
- **`EvalFnOnAgentDist_AllStats_FHorz_Case1` / `LifeCycleProfiles_FHorz_Case1`** — work today
  through the `residualasset` branch in `PolicyInd2Val_FHorz.m:83`. Need semiz shapes and the
  GI `PolicyL2flag` strip for this family.
- **`SimPanelValues_FHorz_Case1`** — nothing exists. `rprimeFn` appears in exactly 6 toolkit
  files and none of them is a panel simulator. A residual-asset panel has to evolve `r` by
  drawing the lower/upper `r_grid` point with `rprimeProbs`, which is new code, not a shape fix.
- **`ValueFnFromPolicy_FHorz`** — no `residualasset` branch (it defaults all six
  `experienceasset*` fields and `riskyasset`, but not this one). Needed for the 32
  `ValueFnFromPolicy, this should be zero` checks.

---

## 6. What goes in a subcode

Same skeleton as `CoreFHorzExpAsset_d1_z_noe_nosemiz.m` (~198 lines), which is the template to
copy:

1. **Base solve** (`lowmemory=0`) + `ValueFnFromPolicy` check.
2. **DC vs base** — `V`, `Policy`. 2 exact.
3. **`lowmemory` ladder on base and on DC** — see the depth table below.
4. **GI solve** + `ValueFnFromPolicy` check.
5. **DC+GI vs GI** — `V`, `Policy`. 2 exact.
6. **`lowmemory` ladder on GI and on DC+GI.**
7. **Big-`a_grid` moment comparison** — base vs GI and DC vs DC+GI, `StationaryDist ... close to
   zero` plus the displayed `AllStats` rows. Convergence checks, not exact.
8. **`V_Jplus1`** — at all four tiers. Solve the full `N_j` model, re-solve the tail from
   `jstar` feeding `V(:,:,:,jstar+1)` as `vfoptions.V_Jplus1`, compare `V` and `Policy` over the
   tail. 8 exact per variant. **Include from day one** — the coverage doc names V_Jplus1 as the
   largest remaining gap on any axis (64 subcodes against 660 raws carrying the branch), and
   these branches are exactly the age-shifted copy-paste shape that has produced bugs elsewhere.
9. **Anti-vacuity guard** — assert `max(V(:)) - min(V(:))` across the `r` dimension exceeds a
   tolerance, i.e. the residual asset actually matters. One line, and it prevents the entire
   bank being green on a model where `r` is inert. (The vacuous-`d2recon` calibration in the
   RiskyAsset work is the cautionary case.)
10. **Panel vs dist** — `SimPanelValues` against `AgeConditionalStats`, displayed rows under the
    `sim panel means should roughly match` label. Never as an exact zero: panel means are not
    reproducible across calls, because `SimPanelIndexes_FHorz_*` draws shocks inside an
    unconditional `parfor` and a client-side `rng` does not reset the workers.
11. **Figure** — 3-panel age-conditional plot, `exportgraphics` to `TestOutput/`, per the
    diary+png convention used by all 22 main scripts.
12. **"Other commands run without issue"** block.

### `lowmemory` ladder depth

One level per exogenous axis present, per the family convention (`ExpAsset_e_raw` runs 0/1/2 for
`z+e`; `ExpAssetSemiExo_e_raw` runs 0/1/2/3 for `semiz+z+e`):

| variant | axes | ladder steps | × 4 tiers × 2 objects |
|---|---|---|---|
| `noz_noe_nosemiz` | — | 0 | 0 |
| `z_noe_nosemiz` | z | 1 | 8 |
| `noz_e_nosemiz` | e | 1 | 8 |
| `z_e_nosemiz` | z,e | 2 | 16 |
| `noz_noe_semiz` | semiz | 1 | 8 |
| `z_noe_semiz` | semiz,z | 2 | 16 |
| `noz_e_semiz` | semiz,e | 2 | 16 |
| `z_e_semiz` | semiz,z,e | 3 | 24 |

Sum 12 steps per `d`-branch, 24 across `{nod1, d1}` → **192 lowmemory checks**.

### Check budget for the 16 variants

| block | exact checks |
|---|---|
| lowmemory ladder | 192 |
| DC vs base | 32 |
| DC+GI vs GI | 32 |
| `ValueFnFromPolicy` (base, GI) | 32 |
| `V_Jplus1` (4 tiers × 2 objects) | 128 |
| anti-vacuity guard | 16 |
| **subtotal** | **432** |

Plus 32 `StationaryDist ... close to zero` convergence lines, the displayed moment rows, the
panel rows, and 16 figures.

---

## 7. Cross-tests

22 files across 7 families. Cross-tests take no `figure_c` and produce no figures, per the
ExpAsset convention, and are called as `output=fn(...)` (every bank except RiskyAsset).

| # | test | what it proves | files |
|---|---|---|---|
| 1 | **z as e** (and `z`/`e` halves) | the `_e` raws agree with the `_z` raws when the shock is iid; `rprimeFn` reads `e` in the same place it reads `z` | `{nod1,d1}×{nosemiz,semiz}` = 4 |
| 2 | **semiz as z** | a `SemiExoStateFn` that ignores the decision is just a markov `z`; validates the whole `ResidAssetSemiExo` half against the `nosemiz` half | `{nod1,d1}` = 2 |
| 3 | **single-point z vs noz** | `n_z=1, pi_z=1` reproduces the genuine `noz` raws — the workaround the current error message recommends, made into a real check | `{nod1,d1}×{nosemiz,semiz}` = 4 |
| 4 | **ResidAsset vs ExpAsset** | flagship, see below | `{nod1,d1}×{nosemiz,semiz}` = 4 |
| 5 | **plain vs frozen `r`** | validates against `CoreFHorzTests` itself | `{nod1,d1}×{nosemiz,semiz}` = 4 |
| 6 | **rprime-on-grid vs two-endo** | independent-implementation oracle | `{nod1,d1}` nosemiz = 2 |
| 7 | **degenerate semiz vs nosemiz** | the semiz machinery adds nothing when semiz is inert | `{nod1,d1}` = 2 |

### 4 — ResidAsset vs ExperienceAsset (the flagship)

`rprimeFn` cannot see `r`; `aprimeFn(d2,a2)` can see `a2`. The two families do not nest in
general — **but they coincide exactly when the experience asset is memoryless.** Give both
models a `d2` and set

```
aprimeFn = @(d2,a2)                    phi1*(1-d2);
rprimeFn = @(d1,d2,a1prime,a1,z)       phi1*(1-d2);
```

Both then map `d2` to the same next-period value and land it on the same grid by the same
lower-point-plus-probability scheme. Same `ReturnFn` argument order, same Policy channels
(`d`, `a1prime`), same state ordering (`a=[a1,a2]` vs `a=[a1,r]`). `V`, `Policy` and
`StationaryDist` should agree **bit-exact, at all four solver tiers** — so this also
cross-validates ResidAsset's DC1/GI1/DC1_GI1 against ExpAsset's, which are green.

Expect-and-diagnose: if the check lands at ~1e-16 rather than 0, diff
`CreateResidualAssetFnMatrix_Case1` against `CreateExperienceAssetFnMatrix_Case1` — they are
separate code computing the same weights, and a different arithmetic order there is the likely
cause rather than anything about the residual asset.

### 5 — plain vs frozen `r`

The `plainvswithA1` analog. `rprimeFn` returns a constant equal to `r_grid(1)` and the
`ReturnFn` ignores `r`, so the model is the plain baseline FHorz model carrying a dead
dimension. Assert `V` is constant across the `r` dimension, that `V(:,1,:,:)` and the `a1prime`
Policy channel equal the plain solve exactly, and that the dist collapses onto `r_grid(1)` and
matches. This is the only cross-test that reaches all the way back to `CoreFHorzTests`.

Note `n_r>=2` is required regardless — with `n_r=1`,
`r_griddiff=r_grid(2:end)-r_grid(1:end-1)` is empty and `r_griddiff(rprimeIndexes)` indexes out
of bounds. The single-point-degenerate trick that works for `z` does not work for `r`, which is
why this test freezes `rprimeFn` instead of shrinking the grid.

### 6 — rprime-on-grid vs two-endo

Choose `rprimeFn` to depend only on `d2`, with range exactly the points of `r_grid`. Then
`rprimeProbs ∈ {0,1}`, the residual asset is deterministic, and the model is *identical* to an
ordinary two-endogenous-asset model with `a2prime = d2` and `d2_grid = r_grid` — the same shape
as ExpAsset's CrossTests3. No `-Inf` pinning needed: the agent chooses `d2` on both sides.
Compares the residual-asset code against the most-validated code in the toolkit, the plain
two-endogenous-state path.

### 7 — degenerate semiz vs nosemiz

`SemiExoStateFn` returning the same distribution regardless of state and decision, plus a
`ReturnFn` and `rprimeFn` that ignore `semiz`, collapses the semiz model onto the nosemiz one.
Exact on `V` and on the `a1prime` Policy channel; the dist collapses to the product. Cheap, and
it isolates "the semiz plumbing is wrong" from "the semiz economics are wrong" — worth having
because cross-test 2 confounds the two.

Cross-test check budget: 3-12 exact checks per file (`V`, `Policy`, `StationaryDist`; CrossTests4
repeats all three at each of the four solver tiers).

**Bank total as built: 661 exact checks, 16 figures, 38 subcode files, 70 files.**

Two things changed during the build:

- **The noz stand-in came out of CrossTests5.** As first drafted it ran `n_z=1` on *both* sides,
  so it compared two single-point-z models and tested nothing about `noz`. CrossTests3 already
  makes exactly that comparison on the residual asset directly, so the block was dropped rather
  than repaired.
- **CrossTests6 needs no `-Inf` pinning.** Setting `d2_grid=r_grid` and `rprimeFn=d2` makes the
  agent choose the same object on both sides, so the two-endo side just chooses `a2prime`
  directly. Cleaner than the penalty-term construction originally sketched.

---

## 8. Setup

`CoreFHorzResidAsset_setup.m`, following `CoreFHorzExpAsset_setup.m`:

```
n_d1=7;              % labour supply
n_d2=3;              % CrossTests 4 and 6 only (they need an ExpAsset-shaped decision)
n_dsemiz=2;          % semiz decision, always the LAST d
n_a1=101;            % standard asset; n_a1_big=1001 for the GI moment comparison
n_r=13;              % residual asset -- n_r>=2 required
n_z=5;               % AR(1), Farmer-Toda
n_semiz=2;           % employed / not-employed, hardcoded into the SemiExoStateFn
n_e=3;
N_j=20;
```

`r` = lag of consumption, as in both reference models, with `rprimeFn` = this period's
consumption. To make `r` genuinely payoff-relevant (see the anti-vacuity guard), a habit term:

```
u(c,r) = ((c - h*r)^(1-sigma))/(1-sigma) - varphi*(l^(1+eta))/(1+eta),   h=0.3
```

`simoptions` must carry `rprimeFn`, `a_grid`, `d_grid` **and** `z_grid` —
`StationaryDist_FHorz_ResidAsset` reads all four and errors on the first two by name.

### Grid sizing and the OOM ceiling

This matters more here than in any other family. Because `rprime` is indexed by
`(d, a1prime, a1, z)` — and by `(d, a1prime, a1, semiz, z, e)` in the fullest variant — the
`rprimeIndexes`/`rprimeProbs` arrays scale as `N_d·N_a1²·N_semiz·N_z·N_e`, with `N_a1` **squared**.
ExpAsset's `aprimeFn` arrays scale as `N_d2·N_a2`, which is nothing by comparison.

Two consequences for the setup file:

- The `a1_grid_big=1001` used for the GI moment comparison in ExpAsset is almost certainly
  unreachable here (`1001² × N_d × N_z × N_e` before the GI fine-grid multiplier). Size it like
  the RiskyAsset 2A `notsobig` grid — start at 151, tune down if a given GPU OOMs, and say so
  in a comment.
- Expect `d1_z_e_semiz` at the big grid to be the OOM point. Put the big-grid block **last**
  within each subcode so an OOM there lands after that subtest's exact checks have printed —
  the ExpAssete/z/semiz banks do this and it is why their OOMs cost one block rather than the
  whole script.

### Directory layout

```
CoreFHorzResidAssetTests/
  CoreFHorzResidAssetTests.m                        % diary + 16 figures + exportgraphics
  CoreFHorzResidAssetTests_Setup/
    CoreFHorzResidAsset_setup.m
    rprimeFn_CoreTestResidAsset.m
    aprimeFn_CoreTestResidAsset.m                   % memoryless; CrossTests 4 and 6
    CoreFHorzResidAssetSetup_SemiExoStateFn.m
    CoreFHorzResidAssetSetup_SemiExoStateFn_JustAMarkov.m   % CrossTests 2 and 7
  CoreFHorzResidAsset_ReturnFns/
    ReturnFn_{nod1,d1}_{noz,z}_{noe,e}_nosemiz.m    % 8
    Semiz_ReturnFns/
      ReturnFn_{nod1,d1}_{noz,z}_{noe,e}_semiz.m    % 8
    (+ TwoEndo and plain ReturnFns for CrossTests 5 and 6)
  CoreFHorzResidAssetTests_subcodes/
    CoreFHorzResidAsset_{nod1,d1}_{noz,z}_{noe,e}_nosemiz.m   % 8
    Semiz_subcodes/
      CoreFHorzResidAsset_{nod1,d1}_{noz,z}_{noe,e}_semiz.m   % 8
    CrossTests/                                     % 22 files, §7
  TestOutput/
```

---

## 9. Coverage-table row

What this bank adds to `vfittoolkitcoverage.md` once green:

| bank | noa1 | withA1 | with2A | var | x-tests | panel vs dist | V_Jplus1 | core raws | QH | EZ |
|---|---|---|---|---|---|---|---|---|---|---|
| ResidAsset | n/a | 16+22x | (deferred) | 16 | 22 | 16/16 | 16 | 64 | none | — |

`noa1` is `n/a` rather than `0`, the convention the table already uses for the baseline bank.
64 core raws is exact parity with ExperienceAsset's withA1 tier.

---

## 10. Order of work

The bank is written before the solver, so the sequencing is about which subtests can go green
first rather than about writing tests last.

1. **Clear the blocker** (§1) and confirm `LifeCycleModel38` runs end to end. Cheapest possible
   smoke test, needs no bank.
2. **Setup + ReturnFns + rprimeFn.** Fix the `rprimeFnParamNames` split for `semiz`/`e` (§3) in
   both the VFI and the StationaryDist copies while you are there.
3. ~~**Write all 16 variant subcodes and all 22 cross-tests.**~~ DONE 2026-08-25. They will error
   until the raws land; that is the premise. Figure numbering is fixed (1-8 nosemiz, 9-16 semiz)
   so diaries stay comparable across partial runs.
4. **Raws in tiers**, each tier taking the whole bank a step further green:
   base nosemiz (8) → base semiz (8) → DC1 (16) → GI1 (16) → DC1_GI1 (16).
   Cross-test 4 (vs ExpAsset) is the acceptance test for each tier, since it is exact at every
   tier and ExpAsset's own tiers are green.
5. **Downstream** (§5), in the order the subcodes need them: StationaryDist gaps → semiz →
   GI → `ValueFnFromPolicy` → SimPanel. The panel block is the only one that is genuinely new
   code rather than a shape fix, so it is the natural last item.
6. **Update `vfittoolkitcoverage.md`** with the §9 row.

`with2A1` stays out of scope. When it arrives it is `{DC2A, GI2A, DC2A_GI2A} × 8 × {nosemiz,
SemiExo}` = 48 more raws, `With2A1_subcodes/`, and the separate `a1_1prime`/`a1_2prime` Policy
channel convention now used by all six 2A tiers elsewhere.

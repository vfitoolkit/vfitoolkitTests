# Proposal: RankDependentEUtility with a residual asset, and its sub-bank

2026-12-10, v1, for review. Nothing is coded yet.

This adds `vfoptions.exoticpreferences='RankDependentEUtility'` (RDEU) to the residual-asset family,
and a test sub-bank `CoreFHorzResidAssetTests/withRankDependent/` for it. RDEU wave 1 deliberately
left the residual asset out until the residual-asset bank was complete (decision D4 in
`RankDependent_FHorz_proposal.md`); that bank went green on 2026-12-10 (681 checks, 0 failed). It
also unblocks the planned Intro example Model 38B (loss aversion plus probability weighting), because
Model 38 is itself a residual-asset model.

As usual: sub-bank first, then the toolkit wave, one GPU run, then commit both together.

## 1. What is different from plain RDEU

Plain RDEU ranks the next-period outcomes `V(a',z')` for each `a'`. That works because the outcome
lottery depends only on `a'`, so "one sort per (a',j) serves every z".

**With a residual asset that is no longer true.** The agent's choice `(d,a1')` in state `(a1,r,S)`
leads to next period's `(a1', r', S')` with `r'=rprimeFn(d,a1',a1,S)`, where `S=(z,e)` is this
period's exogenous state. `r'` is fractional, so the outcome in state `S'` is the interpolated value

    U(S') = p*V(a1', r_lo, S') + (1-p)*V(a1', r_hi, S')

and the lottery the agent faces depends on `(d, a1', a1, S)`, not just on `a1'`. In the residual
code as built, the expectation over `S'` is taken before interpolating onto `r'` (it is linear, so
the order does not matter for expected utility). **RDEU is not linear** (the ranking depends on the
values), so the order does matter and has to be decided:

- **D1-A (recommended): interpolate first, then rank.** For each `(d,a1',a1,S)`, interpolate
  `V(a1',·,S')` onto `r'` for every `S'`, then sort those `N_S'` outcomes and apply the decision
  weights `w(P_i)-w(P_{i-1})` from `pi(S,S')`. This is the exact model: the agent weights the
  lottery it actually faces. Cost: one sort per `(d,a1',a1,S)` over `N_S'`. The array is
  `N_d*N_a1^2*N_S*N_S'`. In the sub-bank (`n_a=[101,13]`, `n_z=5`, `n_e=3`, `n_d1=7`) that is about
  16M doubles, ~130 MB, a few copies at once. Fine on the GPU; `lowmemory` cuts it by `N_S` or more.
- **D1-B: rank on the grid, then interpolate.** Compute the RDEU-weighted `EV(a1',r',S)` at the `r'`
  grid points (one sort per `(a1',r')`, as in plain RDEU), then interpolate in `r'`. Cheaper, but it
  is an approximation: when the ranking at `r_lo` and at `r_hi` differ, the interpolated value is
  not the RDEU value of any lottery. It converges as `n_r` grows.

I recommend D1-A. It is the model, it is what a reader of Model 38B will assume, and the cost is
affordable at the sizes these models use.

**Grid interpolation layer.** The residual-asset GI evaluates `rprime` at the fine `a1'` and
interpolates V in `a1'` then `r`. Under D1-A the RDEU weights are then also computed at the fine
`a1'` (rank the interpolated outcomes there). That differs from plain RDEU's GI, which holds the
ranking at the coarse grid points (an approximation its proposal states). **D2 (recommended):** rank
at the fine `a1'`, which falls out of D1-A at no extra design cost. The doc should say that the two
families' GI layers differ in this respect.

Everything else follows the RDEU conventions already decided: joint ranking over `(z',e')`; `w` on the
decumulative probability; the last positive-probability outcome's decumulative probability set to
exactly one; `-Inf` where an outcome with positive **objective** probability is `-Inf`; StationaryDist,
stats and SimPanel keep the objective `pi_z/pi_e`, so the residual-asset versions of those work as
they are.

## 2. Scope (toolkit wave)

Matches RDEU wave 1's refusals, applied to the residual-asset family:
- **Shocks:** `{z, noe}`, `{noz, e}`, `{z, e}`. No shocks is refused (no lottery), as in plain RDEU.
- **Decisions:** with and without d1.
- **Tiers:** base, DC1, GI1, DC1+GI1, each with the `lowmemory` ladder (blocks of S, as the
  residual-asset raws do, so every level gives the same answer).
- **Still refused:** semiz (as in plain RDEU; it would need the weights to depend on dsemiz),
  more than one standard endogenous state, two residual assets, InfHorz, transition paths.
- **ValueFnFromPolicy** with RDEU and a residual asset (incl. GI), using the same arithmetic, so V
  from Policy reproduces V exactly.

Files, following the residual-asset family (generated from one template, as its `_e` raws were):
- `ValueFnIter/FHorz/ResidualAsset/RankDependentEUtility/`: `ValueFnIter_FHorz_ResidAsset_RankDepEU_{,DC1_,GI1_,DC1_GI1_}{,nod1_}raw.m`.
  8 raws, each handling with/without z and e, plus `ValueFnIter_FHorz_ResidAsset_RankDepEU.m` (dispatch and unkron).
  **D3:** this puts the raws in the family's folder (as ExpAsset does with its `QuasiHyperbolic/`),
  not in `ExoticPrefs/RankDependentEUtility/` (where the baseline RDEU raws are). Either works; the
  family folder keeps all residual-asset raws together.
- `ValueFnIter_FHorz_RankDependentEUtility.m`: the `residualasset` refusal becomes a dispatch to
  the above (keeping the semiz and `l_a1>1` refusals).
- `ValueFnFromPolicy/ResidAsset/ValueFnFromPolicy_FHorz_ResidAsset_RankDepEU.m`, dispatched from
  the RDEU ValueFnFromPolicy.

## 3. The sub-bank: `CoreFHorzResidAssetTests/withRankDependent/`

Laid out like `CoreFHorzTests/withRankDependent/`, sharing the ResidAsset bank's setup, ReturnFns
and rprimeFn. Following the exotic-preferences convention it checks V and Policy only (no
StationaryDist, stats or SimPanel; those are the residual-asset code already tested and use the
objective probabilities).

**doPart(1): six variants**, `{nod1,d1} × {z_noe, noz_e, z_e}`, one subcode each, the Tversky–Kahneman
`w` with `pw_gamma` as in the baseline sub-bank. Each checks:
1. **Identity:** `w(p)=p` reproduces `exoticpreferences='None'` (the residual-asset raws, a different
   code path), V and Policy, at all four tiers.
2. DC vs base and DC+GI vs GI, V and Policy.
3. The `lowmemory` ladder at all four tiers (1 everywhere; 2 where there are both z and e).
4. ValueFnFromPolicy reproduces V, without and with GI.
5. `V_Jplus1` at all four tiers.
6. **Pessimism:** with `w(p)=p^2` (`w ≤ p` on the decumulative probability, so it underweights good outcomes), `V_RDEU ≤ V_EU` everywhere, and strictly below
   somewhere (anti-vacuity), plus the existing "residual asset matters" guard.

**doPart(2): residual-specific special tests.**
- **Frozen residual asset vs plain RDEU.** `rprimeFn` constant and a ReturnFn that ignores `r`: the
  model is plain RDEU carrying a dead dimension, so V and Policy must match the baseline RDEU raws
  exactly, at all four tiers. A cross-family check like ResidAsset cross-test 5.
- **D1-A discriminator.** A small model where the ranking of `U(S')` depends on the current state
  through `rprime` (the residual asset changes which `z'` is worst). It checks D1-A against a
  hand-written loop over `(d,a1',a1,S)` on a tiny grid, which would fail under D1-B. (This is the one
  hand-coded check; plain RDEU dropped its brute force, but here the ordering question is exactly
  what needs pinning.)
- **Zero probability and -Inf**, using a ReturnFn that is `-Inf` at the lowest z, as in the baseline
  sub-bank.
- **Refusals as a set** (flag form, "should be one"): semiz, no shocks, two standard assets, and
  each `probweightingFn` check firing with a residual asset.

Rough size: about 35 checks per variant, so ~210 in doPart(1), and ~40 in doPart(2). Small next to
the main bank.

## 4. Decisions wanted

- **D1:** interpolate-then-rank (exact, recommended) or rank-on-grid-then-interpolate (approximation).
- **D2:** with GI, rank at the fine `a1'` (recommended; follows from D1-A) or hold the ranking at the
  coarse grid points as plain RDEU does.
- **D3:** raws in `ResidualAsset/RankDependentEUtility/` (recommended) or `ExoticPrefs/RankDependentEUtility/`.
- **D4:** include the hand-written D1-A discriminator (recommended) or rely on the identity and
  pessimism tests only.
- Model 38B (Intro example) is a separate step after this lands, in the RDEU project.

## 5. Order of work

1. Decisions D1–D4.
2. Build the sub-bank (doPart 1 and 2), and turn on nothing in the main ResidAsset bank.
3. Toolkit: template and 8 raws, dispatcher, RDEU dispatcher hook, ValueFnFromPolicy.
4. GPU run; fix; commit toolkit and sub-bank together; update the coverage doc.
5. Then Model 38B.

# Local search on FHorz transition paths with an experience asset (ExpAsset and ExpAssetz)

Step 3 of the TPath local search roadmap. Status: PROPOSAL, nothing built.

## What exists today

- `TransitionPath_Case1_FHorz` refuses `vfoptions.localsearch=1` with `experienceasset` or `experienceassetz`
  (the comment says the Step1 ExpAsset branch bypasses the dispatchers). That is out of date. Both
  `Step1_ValueFnIter_ExpAsset` and `Step1_ValueFnIter_ExpAssetz` call dispatchers:
  - ExpAsset: 8 of them (slowOLG and fastOLG, each z / noz / e / noz_e).
  - ExpAssetz: 4 (slowOLG and fastOLG, each z / e).
  The dispatchers then pick a raw by divide-and-conquer and grid interpolation, with and without d1.
- Because local search is refused, `transpathoptions.fastOLG=2` is unreachable with an experience asset
  (it requires local search).
- `ValueFnOnTransPath_Case1_FHorz` refuses `localsearch` with an experience asset as well.

## The experience asset structure, and what DC conditions on

- The decision is d=(d1,d2) and the endogenous state is a=(a1,a2).
- a2 is the experience asset. a2prime is not chosen: `aprimeFn` sets it from (d2,a2), and for ExpAssetz from
  (d2,a2,z) too. It lands between two grid points with a probability.
- The only endogenous choice is a1prime.
- Policy is the folded (d1,d2,a1prime) index, with d fastest, per (a1,a2,z,e,j).
- Divide-and-conquer (`ExpAsset_DC1_raw`) runs the monotonicity in a1 CONDITIONAL ON (d, a2, z):
  - `maxindex1` is the a1prime argmax per (d, level-1 a1 point, a2, z);
  - `loweredge` is per (d, a2, z).

## Design (your rule: a conditional local search, as their DC is conditional)

The window is over a1prime only. The reference is the a1prime argmax per d=(d1,d2), at every (a1,a2,z,e,j):

| | reference |
|---|---|
| no e | `[N_d1*N_d2, N_a1*N_a2, N_z, N_j]` |
| e | `[N_d1*N_d2, N_a1*N_a2, N_z, N_e, N_j]` |
| no z | the z dimension dropped |

- This is the 1A design, with d=(d1,d2) and the state a=(a1,a2).
- The window is `loweredge=min(max(ref-n,1),N_a1-2n)`, of 2n+1 points of a1prime.
- d is searched in FULL. The max is taken in two stages: over a1prime per d (that is the new reference), then
  over d.
- EV is built exactly as now, as `(d2,a1prime,a2,z)`, interpolated over a2prime. It is then gathered at the
  window, so the a2prime interpolation is untouched.
- Policy comes out in the same folded form, so the dispatchers' UnKron is unchanged.
- ExpAssetz is the same; only EV differs, because a2prime depends on z.

The 2-D window is NOT proposed: a2prime is not a choice.

## Pieces (the same layout as the semiz build)

| piece | ExpAsset | ExpAssetz |
|---|---|---|
| new `ExpAsset_LS1_raw` (plain), all shapes, slowOLG + fastOLG | 8+8 | 4+4 |
| new `ExpAsset_LS1_GI1_raw` (window over the coarse grid, then the GI layer, as `LS1_GI1`) | 8+8 | 4+4 |
| new `ExpAsset_LSseed_raw` (the full sweep, with a per-d a1prime argmax as a third output; no GI, no DC) | 8+8 | 4+4 |
| GI1 / DC1 / DC1_GI1 raws return the seed reference as a 3rd output (`nargout>2`) | 3x(8+8) | 3x(4+4) |
| dispatchers: an `aprimeReferencePolicy` argument and 3rd output; seed and LS branches | 8 | 4 |
| Step1_ValueFnIter_ExpAsset / _ExpAssetz: reference path, window-edge test, nlocalsearch ratchet, `lsdiag` | 1 | 1 |

Totals: 72 new raws, 72 modified raws, 12 dispatchers and 2 Step1 files. Also:

- `TransitionPath_Case1_FHorz` lifts the refusal.
- `TransitionPath_FHorz_substeps_Step1_ValueFnIter` passes the reference in, and the new reference and `lsdiag`
  back, through the two places where it calls the ExpAsset Step1s. Those calls come before the standard local
  search code in that file.
- `ValueFnOnTransPath`: see decision 3.

Without d1 the raws are the `_nod1_` shapes, but d2 is always there. So there is always a d, and there is no
"Policy IS the argmax" shortcut.

## Decisions for you

1. **Reference conditional on all of d=(d1,d2)** (recommended; this is what DC conditions on). The alternative is
   conditioning on d2 only, which saves memory but drops the per-d1 structure that DC keeps.
2. **transpathoptions.fastOLG=2 with an experience asset** (recommended: yes, as for semiz). The full sweeps go age
   by age through the slowOLG ExpAsset dispatchers, which needs a fastOLG=2 block in each Step1 ExpAsset file. The
   alternative is to keep refusing fastOLG=2 with an experience asset.
3. **ValueFnOnTransPath with localsearch=1 (ignored, with a warning) / 2 (forced)** (recommended: allow it, as for
   semiz, with `ValueFnOnTransPath_FHorz_ExpAsset(z)` passing `[]` as the reference).
4. **lowmemory>0**: the existing ExpAsset raws have lowmemory=1 (loop over z) branches. Recommended: the LS1 and
   LSseed raws have no lowmemory branch, and the top level refuses localsearch + experience asset + lowmemory>0.
   This follows the 2A precedent. The alternative is to write the loop-over-z branches into all 72 new raws.
5. **DC honoured on the seed sweeps** (recommended: yes, as for 1A/semiz/2A, via the DC1 raws' 3rd output).

## Tests

These would go in the existing banks (each bank keeps its own model), mirroring CoreFHorzTPathTests doParts
16/17:

- `CoreFHorzTPathExpAssetTests`:
  - new doPart(3): the value fn step. The seed against the standard sweep. Restricted around the stay-put
    reference against plain. Both layouts; z/noz/e/noz_e; with and without d1; GI, DC.
  - new doPart(4): inside a general eqm path. Shooting and Anderson from a bumped start. Plain against local
    search. The independent plain sweep check, only when the solve converged. fastOLG=2 against fastOLG=1.
- `CoreFHorzTPathExpAssetzTests`: new doPart(4) and doPart(5), the same, over z/e.
- The doPart(10) refusal set in CoreFHorzTPathTests drops the experience asset refusal.

Lessons from 17/19 carried over:

- path tol 1e-3;
- a finer grid on sticky rows;
- the stationary eqm reported, not checked;
- no-z rows report-only if they turn out lumpy.

## Commit caveat

The 66 ExpAsset/ExpAssetz TPath single-step files already carry uncommitted EV-by-matmul hunks. They are waiting
on CoreFHorzTPathExpAssetTests. Some also carry the e-without-z fix in Step1_ExpAsset. This build edits the same
files, so the green run of these banks covers both, and they would commit together, as 910a1b8f did.

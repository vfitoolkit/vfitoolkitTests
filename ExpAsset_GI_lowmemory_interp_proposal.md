# ExpAsset grid-interpolation raws: interpolate EV one shock at a time in the low-memory branches

Proposal, 2026-11-29. Nothing edited yet.

## The problem

In the experience-asset GridInterpLayer raws (and the DivideConquerGridInterpLayer ones), each period builds the
interpolated expectation for **every** shock before the `if vfoptions.lowmemory==0 / elseif ==1` split:

```matlab
DiscountedEV=DiscountFactorParamsVec*reshape(EV,[N_d2,N_a1,1,N_a2,N_z]);
DiscountedEVinterp=permute(interp1(a1_gridvals,permute(DiscountedEV,[2,1,3,4,5]),a1prime_grid),[2,1,3,4,5]); % [N_d2,N_a1prime,1,N_a2,N_z]
DiscountedEV=repelem(DiscountedEV,N_d1,1);              % [N_d1*N_d2,N_a1,1,N_a2,N_z]
DiscountedEVinterp=repelem(DiscountedEVinterp,N_d1,1);  % [N_d1*N_d2,N_a1prime,1,N_a2,N_z]
if vfoptions.lowmemory==0
    ...
elseif vfoptions.lowmemory==1
    for z_c=1:N_z
        DiscountedEV_z=DiscountedEV(:,:,:,:,z_c);
        DiscountedEVinterp_z=DiscountedEVinterp(:,:,:,:,z_c);
```

So lowmemory=1 still holds the full `[N_d,N_a1prime,1,N_a2,N_z]` array, which is the largest object in the period.
lowmemory=1 does not reduce the peak; it only adds the loop. With ngridinterp=20 this is what runs out of memory.

## The fix

lowmemory=0: unchanged. The interp1 and both repelems move inside its branch, as they are.

lowmemory>=1: interpolate and repelem inside the shock loop, from that shock's slice of the un-repelem'd
`DiscountedEV`:

```matlab
DiscountedEV=DiscountFactorParamsVec*reshape(EV,[N_d2,N_a1,1,N_a2,N_z]);
if vfoptions.lowmemory==0
    DiscountedEVinterp=permute(interp1(a1_gridvals,permute(DiscountedEV,[2,1,3,4,5]),a1prime_grid),[2,1,3,4,5]); % [N_d2,N_a1prime,1,N_a2,N_z]
    DiscountedEV=repelem(DiscountedEV,N_d1,1);              % [N_d1*N_d2,N_a1,1,N_a2,N_z]
    DiscountedEVinterp=repelem(DiscountedEVinterp,N_d1,1);  % [N_d1*N_d2,N_a1prime,1,N_a2,N_z]
    ...
elseif vfoptions.lowmemory==1
    for z_c=1:N_z
        DiscountedEV_z=DiscountedEV(:,:,:,:,z_c);
        DiscountedEVinterp_z=repelem(permute(interp1(a1_gridvals,permute(DiscountedEV_z,[2,1,3,4]),a1prime_grid),[2,1,3,4]),N_d1,1); % [N_d1*N_d2,N_a1prime,1,N_a2]
        DiscountedEV_z=repelem(DiscountedEV_z,N_d1,1);      % [N_d1*N_d2,N_a1,1,N_a2]
```

The peak in lowmemory>=1 falls by a factor of N_z, or N_bothz for the semi-exogenous versions. Your example slice is
about 120 x 1,555 x 30 x 2, roughly 11M elements, so ngridinterp=20 fits easily.

**Results are bit-for-bit identical.** interp1 interpolates each column on its own, with the same weights whatever
the other columns hold, so interpolating one z at a time gives the same numbers. repelem only copies.

## Where it is

A file is in scope when it builds an interpolated EV that **carries decision (and a2) dimensions**, for every shock,
outside the low-memory loop, and a low-memory branch then slices it by a shock index. That is 603 files with 2,920
interp1 lines (two periods per file, terminal and main loop; the QH files have several EVs per period).

| Group | Files | interp1 lines |
|---|---|---|
| ExperienceAsset, plain / QH / GP | 16 / 32 / 8 | 32 / 72 / 16 |
| ExperienceAsset SemiExo, plain / QH | 32 / 64 | 192 / 480 |
| ExperienceAssete, plain / QH / SemiExo / QH SemiExo | 16 / 32 / 16 / 12 | 32 / 72 / 112 / 84 |
| ExperienceAssetsemiz, plain / QH | 30 / 52 | 178 / 404 |
| ExperienceAssetu, plain / QH / SemiExo / QH SemiExo | 16 / 32 / 32 / 64 | 32 / 72 / 192 / 480 |
| ExperienceAssetz, plain / QH / SemiExo / QH SemiExo | 16 / 16 / 15 / 2 | 32 / 40 / 104 / 24 |
| ExperienceAssetze, plain / QH / SemiExo / QH SemiExo | 8 / 8 / 8 / 6 | 16 / 20 / 64 / 48 |
| RiskyAsset, plain / SemiExo; AmbiguityAversion RiskyAsset | 10 / 19 / 5 | 20 / 56 / 10 |
| TPath FHorz ExpAsset and ExpAssetz single steps, slowOLG + fastOLG | 32 | 32 |
| TPath InfHorz SemiExo GI single steps | 4 | 4 |

All 571 ValueFnIter files are clean at HEAD. All 32 TPath FHorz ExpAsset(z) files carry other uncommitted work (the
QH/ExpAsset fastOLG=2 and per-period-block copies), so their commit would go in with that work.

**Not in scope:** 181 files that also interpolate for every shock before the low-memory loop, but where the
interpolated array has no decision dimension: plain FHorz GI, QH, GP, Ambiguity, DC2A, and the plain TPath single
steps. That array is `[N_aprime,1,N_z]` (or `[N_a1prime,N_a2,N_z]` for 2A), which is small next to the return matrix.

## Variants (one edit template each)

- **A. No e, with d1** (e.g. `ExpAsset_GI1_raw`): lowmemory=1 loops over z. As above.
- **B. nod1 and DC1_GI1**: no repelem; d1 stays an implicit singleton. Same move, without the repelem lines.
- **C. `_e` files**: lowmemory=1 loops over e with z vectorised, so it needs every z at once and cannot be split.
  EV is already integrated over e, so the array has no e dimension. The z loops are lowmemory=2 (and lowmemory=3
  where it exists), and those take the fix.
- **D. SemiExo**: the interp1 is already inside the d2 loop, but for all of bothz. The lowmemory=1 loop over z takes
  a `zind` block of bothz, so interpolate that block inside it. lowmemory=2 likewise for its loop.
- **QH**: the same move for each EV built in the period (naive/sophisticated; Vhat/Vtilde).

The converter refuses a file if the repelem'd `DiscountedEV`/`DiscountedEVinterp` is read anywhere after the
low-memory branch, since moving them inside the branch would then change that read. It also prints any file that
fits no template, to read by hand.

## Testing

- Each family's GPU bank, in the same order as EVmatmul. The lowmemory=1/2 vs lowmemory=0 identities must stay exactly
  where they are now, since the arithmetic is unchanged.
- The model that ran out of memory, rerun with lowmemory=1 and ngridinterp=20. That is the check that the fix does
  what it is for.
- checkcode before/after, and the diff checked to contain only the moved lines.

## Decisions

1. **Scope.** ExpAsset only, as you said, or also RiskyAsset (29 + 5 Ambiguity files, same pattern), the 32 TPath
   FHorz ExpAsset(z) single steps, and the 4 InfHorz TPath SemiExo GI files?
2. **`_e` files.** Fix their lowmemory=2/3 z loops, since lowmemory=1 there loops over e and cannot be split by z?
3. **Leave the 181** asset-only files alone?
4. **Order and commits.** Family by family, one commit each after its bank, TPath last?
5. **Memory test.** Which script ran out of memory, so I can set up the lowmemory=1, ngridinterp=20 rerun?

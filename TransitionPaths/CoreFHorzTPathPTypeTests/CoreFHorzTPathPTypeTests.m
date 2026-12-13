% PType tests for the FHorz TPath commands (ValueFnOnTransPath_Case1_FHorz_PType,
% AgentDistOnTransPath_Case1_FHorz_PType, EvalFnOnTransPath_AggVars_Case1_FHorz_PType,
% TransitionPath_Case1_FHorz_PType).
%
% Tests 1-4 use only z (no e, no semiz) and rely on existing return functions
% from CoreFHorzTPathTests/CoreFHorzTPath_ReturnFns/.
%
% The ShockTests test at the end uses all 4 (z,e) combinations across 4 PTypes
% and must be set up via Names_i + per-type structures, because the n_z,
% z_grid, pi_z and the e pieces of vfoptions/simoptions differ across types.
% (semiz is not yet part of the TPath tests, so it is not included here either.)
%
% The non-PType TPath commands themselves (fastOLG, divide-and-conquer, grid
% interpolation, lowmemory) are tested in CoreFHorzTPathTests; these tests
% focus on the PType layer.
%
% Note: per-type N_j is not allowed for TPath (unlike the core FHorz PType
% commands), so there is no PerTypeNj test here.
%
% Parts 4-9 test the general eqm transition path with permanent types (TransitionPath_Case1_FHorz_PType),
% which solves each ptype with the same single path iteration as TransitionPath_Case1_FHorz and only
% evaluates the general eqm conditions across ptypes. Each runs the shooting algorithm for maxiter=2,
% which returns the price path after one update together with the general eqm conditions on it, and
% each has an exact oracle:
%   4-7: N_i=1, and N_i=2 identical types, against the solver without permanent types, for all 16
%        combinations of d, z, e and semiz, fastOLG 1 and 0; and with two different types, the general
%        eqm conditions the solver returns against those evaluated by hand on the aggregates of the
%        standalone PType commands (so the in-path aggregates must see the period-t parameters).
%   8:   four types that differ in shocks, z_grid, n_a, d, divide-and-conquer, age weights, survival and
%        the age-1 distribution path, with general eqm conditions by ptype (GEptype), against four solo
%        solves (so each ptype must use its own shocks on the path).
%   9:   _tminus1 and _tplus1 (prices, a parameter, an aggregate) with initial values by ptype, GEptype,
%        against two solo solves.
%   10:  age weights (mewj), survival (sj) and the age-1 distribution, constant and as paths, common to all
%        ptypes and differing by ptype, against solo solves (GEptype) and their ptweight-weighted sum; the
%        standalone PType commands with an age-weights path by ptype; and a general eqm path with bequests
%        through a demographic transition that differs by ptype (shooting vs solo, Anderson vs shooting).
%   11:  the ptype weights (PTypeDistParamNames) on the ParamPath, as N_i-by-T, T-by-N_i or a structure:
%        pooled aggregates against the weighted solo ones period by period, GEptype unaffected, the
%        standalone commands, with mewj paths by ptype, a general eqm path, and weights that differ from
%        AgentDist_initial.ptweights.
%   12:  z and e grids (and pi_z, pi_e) that vary over the path, by ptype: one ptype by input grids, the other
%        by ExogShockFn/EiidShockFn with their parameters on the ParamPath; against solo solves, fastOLG 1 vs 0,
%        the stats against the stationary PType commands given each period's grids, and general eqm by ptype.
%   13:  an experience asset (with its aprimeFn parameter on the ParamPath), an experience asset that depends
%        on z (with z varying over the path) and the grid interpolation layer, one ptype each, against solo
%        solves: value fn, agent dist, aggregates, stats and general eqm by ptype.
%   16:  general eqm eqns that depend on age (transpathoptions.GE_by_age), alone and with GEptype, the age weights as a
%        price (common, and by ptype), and transpathoptions.CustomModelStats (one call per period on every ptype): N_i=1
%        and identical types against the solver without permanent types, two different types against solo solves and
%        against the standalone PType commands; and multiple reveal with a reveal that brings no news (initial values
%        for _tminus1, and a price N_j-by-T by ptype, carried across the reveals).
%   17:  _tminus1 in the ReturnFn and _tplus1 in the discount factor, with initial values by ptype and the ReturnFn
%        and discount factor by ptype: ValueFnOnTransPath_Case1_FHorz_PType vs the shifts written by hand and vs solo
%        solves, TransitionPath_Case1_FHorz_PType (GEptype) vs solo solves; refusals by name, including MixHorz.
%
% Anderson acceleration (GEnewprice=2) is in the main bank too. Anderson only mixes once it has a history
% (iteration 1 is a plain shooting step, and by default so is iteration 2, anderson.warmup=2), so at the
% maxiter=2 used for shooting it would be the shooting algorithm. Each Anderson check runs anderson.warmup=0
% and maxiter=3, and prints that Anderson then differs from shooting ('should NOT be zero'). Exact oracles:
% identical types against the solver without permanent types (parts 3-7); where the general eqm condition is
% by ptype (GEptype) Anderson is not separable by ptype, so anderson.memory=0, which is the shooting
% algorithm, against shooting (parts 8-13).
%
% EvalFnOnTransPath_AllStats_Case1_FHorz_PType and LifeCycleProfiles_TransPath_FHorz_Case1_PType are checked
% in parts 3-6 and 9-13: against the commands without permanent types (N_i=1, identical types, and each ptype
% on its own paths), and pooled against the stationary PType commands period by period. In parts 4-7 the
% stats run with fastOLG=1 only (the stats commands take the paths, which are laid out the same either way).
% The algorithms themselves (shooting vs Anderson) are compared in with_CoreFHorzTPathPTypeAlgoTests.
%% Which parts to run
% One entry per part, in the order they appear below. Set an entry to zero to skip that part.
% That is for building and for rerunning: while one tier is being worked on there is no reason to
% rerun the ones that already pass, and a bank that dies partway (out-of-memory, most often) can
% be finished off by running just the parts that never got to run.
% doPart(1): N_i numeric vs Names_i cell
% doPart(2): N_i all types identical vs one solve
% doPart(3): figs 1-2
% doPart(4): GE vs no-PType, without semiz (fastOLG=1)
% doPart(5): GE vs no-PType, without semiz (fastOLG=0)
% doPart(6): GE vs no-PType, with semiz (fastOLG=1)
% doPart(7): GE vs no-PType, with semiz (fastOLG=0)
% doPart(8): GE with decoupled types (GEptype) vs solo solves
% doPart(9): GE with _tminus1/_tplus1 by ptype vs solo solves
% doPart(10): age weights and demographics by ptype (no figures)
% doPart(11): permanent type masses changing over the path (no figures)
% doPart(12): z and e grids varying over the path by ptype (no figures)
% doPart(13): experience assets and grid interpolation by ptype (no figures)
% doPart(14): a ptype with no applicable FnsToEvaluate: AggVars, AllStats, LifeCycleProfiles on the path (no figures)
% doPart(15): constraints on the prices (constrainpositive, constrain0to1, constrainAtoB), shooting and Anderson (no figures)
% doPart(16): GE_by_age (with GEptype), age weights on the PricePath (by ptype), CustomModelStats, and multiple reveal with them (no figures)
% doPart(17): _tminus1 in the ReturnFn and _tplus1 in the discount factor, by ptype; and the MixHorz refusals (no figures)
% doPart(18): _tplus1 of a ParamPath parameter (common and by ptype) in FnsToEvaluate and GeneralEqmEqns vs solo; AllStats and LifeCycleProfiles (no figures)
% doPart(19): _tplus1 of an aggregate (by ptype and pooled) in GeneralEqmEqns and intermediateEqns, vs solo and vs the shifted path (no figures)
% doPart(20): transpathoptions.finaleqm, the final stationary general eqm (by ptype, pooled) solved jointly with the path (no figures)
% doPart(21): vfoptions.localsearch, against the solver without permanent types (shooting and Anderson, to convergence), and four
%             types that differ, each with its own window, against solo solves; the refusals (no figures)
% doPart(22): transpathoptions.fastOLG=2 against fastOLG=1, the full sweeps solved age by age, and lowmemory on them (no figures)
%
% Skipping a part does NOT renumber the figures. figure_c is a literal in every block, so a given
% Fig number is the same test whatever doPart says, and a png from a previous run is never
% overwritten by a different test.
%
% Parts are independent: the setup, the addpaths and the grid/parameter preambles all sit OUTSIDE
% the if-blocks and so always run, and no part reads another part's output. Any subset can be run,
% in any combination. Anything added to this bank later must keep that true.
doPart=[1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1];

%% Diary of the command window output (figures are saved into the same folder as they are created)
if ~exist('./TestOutput','dir')
    mkdir('./TestOutput')
end
if exist('./TestOutput/CoreFHorzTPathPTypeTestsdiary.txt','file')
    delete('./TestOutput/CoreFHorzTPathPTypeTestsdiary.txt') % otherwise diary just appends to the previous run
end
diary ./TestOutput/CoreFHorzTPathPTypeTestsdiary.txt
fprintf('CoreFHorzTPathPTypeTests, run started %s, doPart=[%s] \n',char(datetime('now')),sprintf('%i',doPart))


addpath('../../SharedSubcodes/') % CoreSummary, shared by the Core banks
addpath('./CoreFHorzTPathPTypeTests_subcodes/')
addpath('./CoreFHorzTPathPTypeTests_subcodes/ShockTests/')
addpath('./CoreFHorzTPathPTypeTests_Setup/')
addpath('./CoreFHorzTPathPType_ReturnFns/')

% Reuse return functions and the existing setup from CoreFHorzTPathTests
addpath('../CoreFHorzTPathTests/CoreFHorzTPath_ReturnFns/')
addpath('../CoreFHorzTPathTests/CoreFHorzTPath_ReturnFns/Semiz_ReturnFns/')
addpath('../CoreFHorzTPathTests/CoreFHorzTPathTests_Setup/')
% and the return functions of the experience asset banks (doPart(13))
addpath('../CoreFHorzTPathExpAssetTests/CoreFHorzTPathExpAsset_ReturnFns/')
addpath('../CoreFHorzTPathExpAssetzTests/CoreFHorzTPathExpAssetz_ReturnFns/')
% and the two endogenous state return functions of CoreFHorzTPathTests (doPart(21))
addpath('../CoreFHorzTPathTests/CoreFHorzTPath_ReturnFns/TwoEndo_ReturnFns/')

% Setup: builds on CoreFHorzTPath_setup and adds PType-specific pieces
CoreFHorzTPathPType_setup
% and the two endogenous state grids and parameters of CoreFHorzTPathTests, under _2A names (touches no one-asset variable)
CoreFHorzTPathTwoEndo_setup

%% ===== doPart(1): N_i numeric vs Names_i cell =====
if doPart(1)==1
    fprintf('\n===== doPart(1): N_i numeric vs Names_i cell =====\n')
    %% 1. N_i (numeric) vs Names_i (cell) — should give identical output
    output=CoreFHorzTPathPType_NivsNames(T,PricePath,ParamPath,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,PTypeDistParamNames,N_i,Names_i,transpathoptionsbaseline);
end % doPart(1): N_i numeric vs Names_i cell

%% ===== doPart(2): N_i all types identical vs one solve =====
if doPart(2)==1
    fprintf('\n===== doPart(2): N_i all types identical vs one solve =====\n')
    %% 2. N_i with all types identical ≡ a single no-PType solve
    output=CoreFHorzTPathPType_NiAllIdentical_vsNoPType(T,PricePath,ParamPath,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,PTypeDistParamNames,N_i,transpathoptionsbaseline);
end % doPart(2): N_i all types identical vs one solve

%% ===== doPart(3): figs 1-2 =====
if doPart(3)==1
    fprintf('\n===== doPart(3): figs 1-2 =====\n')
    %% 3. N_i with two distinct types ≡ two no-PType solves stacked
    figure_c=1;
    output=CoreFHorzTPathPType_NiTwoTypes_vsTwoSolves(T,PricePath,ParamPath,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,PTypeDistParamNames,transpathoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzTPathPTypeTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

    %% 4. GE transition path with maxiter=1: identical types ≡ no-PType (fastOLG=1 and 0)
    output=CoreFHorzTPathPType_GETPath_1iter(T,PricePath,ParamPath,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,PTypeDistParamNames,N_i);

    %% 5. Two identical types: single vs per-type FnsToEvaluate — should give identical output
    % (AggVars, AllStats with and without conditionalrestrictions, life-cycle profiles, and one GE iteration
    % with shooting and with Anderson)
    output=CoreFHorzTPathPType_PerTypeFnsToEvaluate(T,PricePath,ParamPath,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,PTypeDistParamNames,N_i,Names_i,transpathoptionsbaseline);

    %% ShockTests: one PType solve with 4 different (z,e) combos
    % Requires Names_i (per-type structures) because n_z/z_grid/pi_z and the e
    % pieces of vfoptions/simoptions differ across types.
    output=CoreFHorzTPathPType_ShockTests_4types(T,PricePath,ParamPath,n_a,n_z,N_j,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,PTypeDistParamNames,transpathoptionsbaseline,vfoptionsbaseline,simoptionsbaseline);

    %% 7. General eqm by ptype (GEptype): bequests left equal bequests received, by ptype
    % Two types differ by a fixed effect fe in earnings; bequests stay within
    % type, so the PType+GEptype solve must equal two independent one-type GE
    % solves. Runs the full GE machinery (stationary endpoints + shooting
    % transition); the transition is run twice, fastOLG=1 then fastOLG=0.
    % This is the slow test of the suite.
    figure_c=2;
    output=CoreFHorzTPathPType_GEptype_Bequests(T,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,PTypeDistParamNames,N_i,Names_i,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzTPathPTypeTests_Fig',num2str(figure_c),'.png'],'Resolution',150)
end % doPart(3): figs 1-2

%% ===== doPart(4): GE vs no-PType, without semiz (fastOLG=1) =====
if doPart(4)==1
    fprintf('\n===== doPart(4): GE vs no-PType, without semiz (fastOLG=1) =====\n')
    output=CoreFHorzTPathPType_GE_vsNoPType(T,PricePath,ParamPath,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,'nod_noz_noe_nosemiz',1);
    output=CoreFHorzTPathPType_GE_vsNoPType(T,PricePath,ParamPath,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,'d_noz_noe_nosemiz',1);
    output=CoreFHorzTPathPType_GE_vsNoPType(T,PricePath,ParamPath,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,'nod_z_noe_nosemiz',1);
    output=CoreFHorzTPathPType_GE_vsNoPType(T,PricePath,ParamPath,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,'d_z_noe_nosemiz',1);
    output=CoreFHorzTPathPType_GE_vsNoPType(T,PricePath,ParamPath,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,'nod_noz_e_nosemiz',1);
    output=CoreFHorzTPathPType_GE_vsNoPType(T,PricePath,ParamPath,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,'d_noz_e_nosemiz',1);
    output=CoreFHorzTPathPType_GE_vsNoPType(T,PricePath,ParamPath,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,'nod_z_e_nosemiz',1);
    output=CoreFHorzTPathPType_GE_vsNoPType(T,PricePath,ParamPath,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,'d_z_e_nosemiz',1);
end % doPart(4): GE vs no-PType, without semiz (fastOLG=1)

%% ===== doPart(5): GE vs no-PType, without semiz (fastOLG=0) =====
if doPart(5)==1
    fprintf('\n===== doPart(5): GE vs no-PType, without semiz (fastOLG=0) =====\n')
    output=CoreFHorzTPathPType_GE_vsNoPType(T,PricePath,ParamPath,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,'nod_noz_noe_nosemiz',0);
    output=CoreFHorzTPathPType_GE_vsNoPType(T,PricePath,ParamPath,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,'d_noz_noe_nosemiz',0);
    output=CoreFHorzTPathPType_GE_vsNoPType(T,PricePath,ParamPath,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,'nod_z_noe_nosemiz',0);
    output=CoreFHorzTPathPType_GE_vsNoPType(T,PricePath,ParamPath,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,'d_z_noe_nosemiz',0);
    output=CoreFHorzTPathPType_GE_vsNoPType(T,PricePath,ParamPath,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,'nod_noz_e_nosemiz',0);
    output=CoreFHorzTPathPType_GE_vsNoPType(T,PricePath,ParamPath,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,'d_noz_e_nosemiz',0);
    output=CoreFHorzTPathPType_GE_vsNoPType(T,PricePath,ParamPath,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,'nod_z_e_nosemiz',0);
    output=CoreFHorzTPathPType_GE_vsNoPType(T,PricePath,ParamPath,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,'d_z_e_nosemiz',0);
end % doPart(5): GE vs no-PType, without semiz (fastOLG=0)

%% ===== doPart(6): GE vs no-PType, with semiz (fastOLG=1) =====
% Models without d1 use n_d2_semiz and d2_grid_semiz, models with d1 use n_d_semiz and d_grid_semiz
if doPart(6)==1
    fprintf('\n===== doPart(6): GE vs no-PType, with semiz (fastOLG=1) =====\n')
    output=CoreFHorzTPathPType_GE_vsNoPType(T,PricePath,ParamPath,n_d2_semiz,n_a,n_z,N_j,d2_grid_semiz,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,'nod1_noz_noe_semiz',1);
    output=CoreFHorzTPathPType_GE_vsNoPType(T,PricePath,ParamPath,n_d_semiz,n_a,n_z,N_j,d_grid_semiz,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,'d1_noz_noe_semiz',1);
    output=CoreFHorzTPathPType_GE_vsNoPType(T,PricePath,ParamPath,n_d2_semiz,n_a,n_z,N_j,d2_grid_semiz,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,'nod1_z_noe_semiz',1);
    output=CoreFHorzTPathPType_GE_vsNoPType(T,PricePath,ParamPath,n_d_semiz,n_a,n_z,N_j,d_grid_semiz,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,'d1_z_noe_semiz',1);
    output=CoreFHorzTPathPType_GE_vsNoPType(T,PricePath,ParamPath,n_d2_semiz,n_a,n_z,N_j,d2_grid_semiz,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,'nod1_noz_e_semiz',1);
    output=CoreFHorzTPathPType_GE_vsNoPType(T,PricePath,ParamPath,n_d_semiz,n_a,n_z,N_j,d_grid_semiz,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,'d1_noz_e_semiz',1);
    output=CoreFHorzTPathPType_GE_vsNoPType(T,PricePath,ParamPath,n_d2_semiz,n_a,n_z,N_j,d2_grid_semiz,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,'nod1_z_e_semiz',1);
    output=CoreFHorzTPathPType_GE_vsNoPType(T,PricePath,ParamPath,n_d_semiz,n_a,n_z,N_j,d_grid_semiz,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,'d1_z_e_semiz',1);
end % doPart(6): GE vs no-PType, with semiz (fastOLG=1)

%% ===== doPart(7): GE vs no-PType, with semiz (fastOLG=0) =====
if doPart(7)==1
    fprintf('\n===== doPart(7): GE vs no-PType, with semiz (fastOLG=0) =====\n')
    output=CoreFHorzTPathPType_GE_vsNoPType(T,PricePath,ParamPath,n_d2_semiz,n_a,n_z,N_j,d2_grid_semiz,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,'nod1_noz_noe_semiz',0);
    output=CoreFHorzTPathPType_GE_vsNoPType(T,PricePath,ParamPath,n_d_semiz,n_a,n_z,N_j,d_grid_semiz,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,'d1_noz_noe_semiz',0);
    output=CoreFHorzTPathPType_GE_vsNoPType(T,PricePath,ParamPath,n_d2_semiz,n_a,n_z,N_j,d2_grid_semiz,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,'nod1_z_noe_semiz',0);
    output=CoreFHorzTPathPType_GE_vsNoPType(T,PricePath,ParamPath,n_d_semiz,n_a,n_z,N_j,d_grid_semiz,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,'d1_z_noe_semiz',0);
    output=CoreFHorzTPathPType_GE_vsNoPType(T,PricePath,ParamPath,n_d2_semiz,n_a,n_z,N_j,d2_grid_semiz,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,'nod1_noz_e_semiz',0);
    output=CoreFHorzTPathPType_GE_vsNoPType(T,PricePath,ParamPath,n_d_semiz,n_a,n_z,N_j,d_grid_semiz,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,'d1_noz_e_semiz',0);
    output=CoreFHorzTPathPType_GE_vsNoPType(T,PricePath,ParamPath,n_d2_semiz,n_a,n_z,N_j,d2_grid_semiz,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,'nod1_z_e_semiz',0);
    output=CoreFHorzTPathPType_GE_vsNoPType(T,PricePath,ParamPath,n_d_semiz,n_a,n_z,N_j,d_grid_semiz,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,'d1_z_e_semiz',0);
end % doPart(7): GE vs no-PType, with semiz (fastOLG=0)

%% ===== doPart(8): GE with decoupled types (GEptype) vs solo solves =====
if doPart(8)==1
    fprintf('\n===== doPart(8): GE with decoupled types (GEptype) vs solo solves =====\n')
    output=CoreFHorzTPathPType_GE_DecoupledTypes(T,PricePath,ParamPath,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,1);
    output=CoreFHorzTPathPType_GE_DecoupledTypes(T,PricePath,ParamPath,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,0);
end % doPart(8): GE with decoupled types (GEptype) vs solo solves

%% ===== doPart(9): GE with _tminus1/_tplus1 by ptype vs solo solves =====
if doPart(9)==1
    fprintf('\n===== doPart(9): GE with _tminus1/_tplus1 by ptype vs solo solves =====\n')
    output=CoreFHorzTPathPType_GE_tminus1tplus1(T,PricePath,ParamPath,n_a,n_z,N_j,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,1);
    output=CoreFHorzTPathPType_GE_tminus1tplus1(T,PricePath,ParamPath,n_a,n_z,N_j,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,0);
end % doPart(9): GE with _tminus1/_tplus1 by ptype vs solo solves

%% ===== doPart(10): age weights and demographics by ptype (no figures) =====
if doPart(10)==1
    fprintf('\n===== doPart(10): age weights and demographics by ptype (no figures) =====\n')
    output=CoreFHorzTPathPType_Demographics(T,PricePath,ParamPath,n_a,n_z,N_j,a_grid,z_grid,pi_z,Params,AgeWeightParamNames,1);
    output=CoreFHorzTPathPType_Demographics(T,PricePath,ParamPath,n_a,n_z,N_j,a_grid,z_grid,pi_z,Params,AgeWeightParamNames,0);
    output=CoreFHorzTPathPType_Demographics_GEbequests(T,PricePath,ParamPath,n_a,n_z,N_j,a_grid,z_grid,pi_z,Params,AgeWeightParamNames,transpathoptionsbaseline);
end % doPart(10): age weights and demographics by ptype (no figures)

%% ===== doPart(11): permanent type masses changing over the path (no figures) =====
if doPart(11)==1
    fprintf('\n===== doPart(11): permanent type masses changing over the path (no figures) =====\n')
    output=CoreFHorzTPathPType_TypeMasses(T,PricePath,ParamPath,n_a,n_z,N_j,a_grid,z_grid,pi_z,Params,AgeWeightParamNames,transpathoptionsbaseline,1);
    output=CoreFHorzTPathPType_TypeMasses(T,PricePath,ParamPath,n_a,n_z,N_j,a_grid,z_grid,pi_z,Params,AgeWeightParamNames,transpathoptionsbaseline,0);
end % doPart(11): permanent type masses changing over the path (no figures)

%% ===== doPart(12): z and e grids varying over the path by ptype (no figures) =====
if doPart(12)==1
    fprintf('\n===== doPart(12): z and e grids varying over the path by ptype (no figures) =====\n')
    output=CoreFHorzTPathPType_timevaryinggrids(T,PricePath,ParamPath,n_a,n_z,N_j,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline);
end % doPart(12): z and e grids varying over the path by ptype (no figures)

%% ===== doPart(13): experience assets and grid interpolation by ptype (no figures) =====
if doPart(13)==1
    fprintf('\n===== doPart(13): experience assets and grid interpolation by ptype (no figures) =====\n')
    output=CoreFHorzTPathPType_ExpAsset(T,PricePath,ParamPath,n_z,N_j,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline);
end % doPart(13): experience assets and grid interpolation by ptype (no figures)

%% ===== doPart(14): a ptype with no applicable FnsToEvaluate (no figures) =====
if doPart(14)==1
    fprintf('\n===== doPart(14): a ptype with no applicable FnsToEvaluate (no figures) =====\n')
    output=CoreFHorzTPathPType_NoApplicableFns(T,PricePath,ParamPath,n_a,n_z,N_j,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,PTypeDistParamNames,transpathoptionsbaseline);
end % doPart(14): a ptype with no applicable FnsToEvaluate (no figures)

%% ===== doPart(15): constraints on the prices (no figures) =====
if doPart(15)==1
    fprintf('\n===== doPart(15): constraints on the prices (no figures) =====\n')
    output=CoreFHorzTPathPType_constraints(T,n_a,n_z,N_j,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,transpathoptionsbaseline);
end % doPart(15): constraints on the prices (no figures)

%% ===== doPart(16): GE_by_age, age weights on the PricePath, CustomModelStats (no figures) =====
if doPart(16)==1
    fprintf('\n===== doPart(16): GE_by_age, age weights on the PricePath, CustomModelStats (no figures) =====\n')
    output=CoreFHorzTPathPType_GEbyage_CustomModelStats(T,PricePath,ParamPath,n_a,n_z,N_j,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,1);
    output=CoreFHorzTPathPType_GEbyage_CustomModelStats(T,PricePath,ParamPath,n_a,n_z,N_j,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,0);
end % doPart(16): GE_by_age, age weights on the PricePath, CustomModelStats (no figures)

%% ===== doPart(17): _tminus1 in the ReturnFn and _tplus1 in the discount factor, by ptype =====
if doPart(17)==1
    fprintf('\n===== doPart(17): _tminus1 in the ReturnFn and _tplus1 in the discount factor, by ptype =====\n')
    % Against the shifts written by hand and against solo solves, initial values by ptype, ReturnFn and discount factor by
    % ptype, fastOLG=0/1 and GI; then the refusals, including the MixHorz ones. See the header of the subcode.
    output=CoreFHorzTPathPType_ReturnFnLags(T,PricePath,ParamPath,n_a,n_z,N_j,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames);
end % doPart(17): _tminus1 in the ReturnFn and _tplus1 in the discount factor, by ptype

%% ===== doPart(18): _tplus1 of a ParamPath parameter =====
if doPart(18)==1
    fprintf('\n===== doPart(18): _tplus1 of a ParamPath parameter in FnsToEvaluate and GeneralEqmEqns, by ptype =====\n')
    output=CoreFHorzTPathPType_ParamPathLeads(T,PricePath,ParamPath,n_a,n_z,N_j,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames);
end % doPart(18): _tplus1 of a ParamPath parameter

%% ===== doPart(19): _tplus1 of an aggregate =====
if doPart(19)==1
    fprintf('\n===== doPart(19): _tplus1 of an aggregate in GeneralEqmEqns and intermediateEqns, by ptype and pooled =====\n')
    output=CoreFHorzTPathPType_AggVarsLeads(T,PricePath,ParamPath,n_a,n_z,N_j,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames);
end % doPart(19): _tplus1 of an aggregate

%% ===== doPart(20): transpathoptions.finaleqm =====
if doPart(20)==1
    fprintf('\n===== doPart(20): transpathoptions.finaleqm, the final stationary general eqm solved jointly with the path, by ptype =====\n')
    % Evaluate-only identities against the standard command given the V_final and finalvalues of the stationary commands
    % with permanent types (fastOLG=0/1), a final eqm with no link against HeteroAgentStationaryEqm_Case1_FHorz_PType, a debt
    % link against an outer loop, and the refusals. See the header of the subcode.
    output=CoreFHorzTPathPType_FinalEqm(T,PricePath,ParamPath,n_a,n_z,N_j,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames);
end % doPart(20): transpathoptions.finaleqm

%% ===== doPart(21): vfoptions.localsearch with permanent types =====
if doPart(21)==1
    fprintf('\n===== doPart(21): vfoptions.localsearch with permanent types (no figures) =====\n')
    % N_i=1 and identical types against the solver without permanent types, both with local search, solved to convergence
    % by shooting and by Anderson, and the local search report (see the header of the subcode)
    output=CoreFHorzTPathPType_LocalSearch(T,PricePath,ParamPath,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,'nod_z_noe_nosemiz',1);
    output=CoreFHorzTPathPType_LocalSearch(T,PricePath,ParamPath,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,'d_z_e_nosemiz',1);
    output=CoreFHorzTPathPType_LocalSearch(T,PricePath,ParamPath,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,'nod_noz_e_nosemiz',1);
    output=CoreFHorzTPathPType_LocalSearch(T,PricePath,ParamPath,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,'d_noz_noe_nosemiz',1);
    output=CoreFHorzTPathPType_LocalSearch(T,PricePath,ParamPath,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,'d_z_noe_nosemiz',0);
    output=CoreFHorzTPathPType_LocalSearch(T,PricePath,ParamPath,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,'nod_z_e_nosemiz',0);
    % semi-exogenous states (the reference conditional on (d1,d2)); models without d1 use n_d2_semiz and d2_grid_semiz
    output=CoreFHorzTPathPType_LocalSearch(T,PricePath,ParamPath,n_d_semiz,n_a,n_z,N_j,d_grid_semiz,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,'d1_z_noe_semiz',1);
    output=CoreFHorzTPathPType_LocalSearch(T,PricePath,ParamPath,n_d2_semiz,n_a,n_z,N_j,d2_grid_semiz,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,'nod1_noz_e_semiz',1);
    output=CoreFHorzTPathPType_LocalSearch(T,PricePath,ParamPath,n_d2_semiz,n_a,n_z,N_j,d2_grid_semiz,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,'nod1_z_noe_semiz',0);
    % Four types that differ (divide-and-conquer, grid interpolation, two endogenous states), each with its own window,
    % against solo solves; and the refusals, as a set (once)
    output=CoreFHorzTPathPType_LocalSearchDecoupled(T,PricePath,ParamPath,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,n_a_2A,a_grid_2A,Params_2A,1,1);
    output=CoreFHorzTPathPType_LocalSearchDecoupled(T,PricePath,ParamPath,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,n_a_2A,a_grid_2A,Params_2A,0,0);
end % doPart(21): vfoptions.localsearch with permanent types

%% ===== doPart(22): transpathoptions.fastOLG=2 with permanent types =====
if doPart(22)==1
    fprintf('\n===== doPart(22): transpathoptions.fastOLG=2 with permanent types (no figures) =====\n')
    % Two different types (and windows): fastOLG=2 against fastOLG=1 by shooting and by Anderson, the count of full sweeps
    % solved age by age, and lowmemory at fastOLG=2 against lowmemory=0 (see the header of the subcode)
    output=CoreFHorzTPathPType_fastOLG2(T,PricePath,ParamPath,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,'nod_z_noe_nosemiz');
    output=CoreFHorzTPathPType_fastOLG2(T,PricePath,ParamPath,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,'d_z_e_nosemiz');
    output=CoreFHorzTPathPType_fastOLG2(T,PricePath,ParamPath,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,'nod_noz_e_nosemiz');
    output=CoreFHorzTPathPType_fastOLG2(T,PricePath,ParamPath,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,'d_noz_noe_nosemiz');
    output=CoreFHorzTPathPType_fastOLG2(T,PricePath,ParamPath,n_d_semiz,n_a,n_z,N_j,d_grid_semiz,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,'d1_z_noe_semiz');
    output=CoreFHorzTPathPType_fastOLG2(T,PricePath,ParamPath,n_d2_semiz,n_a,n_z,N_j,d2_grid_semiz,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,'nod1_noz_e_semiz');
end % doPart(22): transpathoptions.fastOLG=2 with permanent types

% All looks good!

%% One verdict for the whole run
% The bank prints a lot of checks; this reads the diary back and says plainly whether the run
% passed, how many checks it contained, and which parts they came from. See CoreSummary.m.
CoreSummary('./TestOutput/CoreFHorzTPathPTypeTestsdiary.txt')

diary off

% Tests of vfoptions.exoticpreferences='RankDependentEUtility' (rank-dependent expected utility, probability
% weighting) with a residual asset, FHorz.
% with/without d1
% with/without z, with/without e (at least one of them: there has to be a lottery to weight)
% with/without divide-and-conquer
% with/without grid interpolation
% with/without low memory
% nosemiz only (RankDependentEUtility refuses semiz)
%
% Following the exotic-preferences convention, this checks V and Policy only. The agent distribution, stats
% and SimPanel use the objective pi_z/pi_e, so they are the residual-asset code tested in CoreFHorzResidAssetTests.
%
% The residual asset changes how the ranking is done: the lottery the agent faces depends on its choice and on
% this period's exogenous state, through rprime=rprimeFn(d,a1prime,a1,z,e). The toolkit interpolates next
% period V onto rprime for each (zprime,eprime) and THEN ranks and weights (the exact model). doPart(2) pins
% this against a hand-written loop, and checks that the alternative (rank at the r grid points, then
% interpolate) would give a different answer.
% See ../../CoreFHorzResidAssetRankDepTests_proposal.md.
%
% Written test-first (2026-12-10), before the toolkit code it tests.

%% Which parts to run
% doPart(1): figs 1-6 (no figures are drawn; the six variants)
% doPart(2): rank-dependent residual-asset specific tests
doPart=[1,1];

%% Diary of the command window output
if ~exist('../TestOutput','dir')
    mkdir('../TestOutput')
end
if exist('../TestOutput/CoreFHorzResidAssetRankDepTestsdiary.txt','file')
    delete('../TestOutput/CoreFHorzResidAssetRankDepTestsdiary.txt') % otherwise diary just appends to the previous run
end
diary ../TestOutput/CoreFHorzResidAssetRankDepTestsdiary.txt
fprintf('CoreFHorzResidAssetRankDepTests, run started %s, doPart=[%s] \n',char(datetime('now')),sprintf('%i',doPart))

addpath('../../SharedSubcodes/') % CoreSummary, shared by the Core banks
addpath('../CoreFHorzResidAssetTests_Setup/')
addpath('../CoreFHorzResidAsset_ReturnFns/')
addpath('../CoreFHorzResidAsset_ReturnFns/Semiz_ReturnFns/') % only for the semi-exogenous states refusal

addpath('./withRankDependent_subcodes/')

CoreFHorzResidAsset_setup

vfoptionsbaseline.probweightingFn=@(p,pw_gamma) (p.^pw_gamma)./((p.^pw_gamma+(1-p).^pw_gamma).^(1./pw_gamma));
Params.pw_gamma=0.61;


%% ===== doPart(1): the six variants =====
if doPart(1)==1
    fprintf('\n===== doPart(1): the six variants =====\n')
    output=RDEUResidAsset_nod1_z_noe(n_d_withoutd1,n_a,n_z,N_j,d_grid_withoutd1,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,vfoptionsbaseline);
    output=RDEUResidAsset_d1_z_noe(n_d_withd1,n_a,n_z,N_j,d_grid_withd1,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,vfoptionsbaseline);
    output=RDEUResidAsset_nod1_noz_e(n_d_withoutd1,n_a,n_z,N_j,d_grid_withoutd1,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,vfoptionsbaseline);
    output=RDEUResidAsset_d1_noz_e(n_d_withd1,n_a,n_z,N_j,d_grid_withd1,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,vfoptionsbaseline);
    output=RDEUResidAsset_nod1_z_e(n_d_withoutd1,n_a,n_z,N_j,d_grid_withoutd1,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,vfoptionsbaseline);
    output=RDEUResidAsset_d1_z_e(n_d_withd1,n_a,n_z,N_j,d_grid_withd1,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,vfoptionsbaseline);
end % doPart(1): the six variants

%% ===== doPart(2): rank-dependent residual-asset specific tests =====
if doPart(2)==1
    fprintf('\n===== doPart(2): rank-dependent residual-asset specific tests =====\n')
    output=RDEUResidAsset_SpecialTests(n_a,n_z,N_j,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,vfoptionsbaseline,n_d_withoutd1semiz,d_grid_withoutd1semiz);
end % doPart(2): rank-dependent residual-asset specific tests


%% One verdict for the whole run
CoreSummary('../TestOutput/CoreFHorzResidAssetRankDepTestsdiary.txt')

diary off

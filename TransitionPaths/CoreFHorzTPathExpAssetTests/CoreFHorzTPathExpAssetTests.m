% Implement core TPath tests of the VFI Toolkit FHorz commands with ExperienceAsset.
% with/without d1
% with/without z
% with/without e
% with/without divide-and-conquer
% with/without grid interpolation
% with/without low memory (where appropriate)
%
% with/without semiz [NOT YET IMPLEMENTED]
% noa1 [NOT YET IMPLEMENTED]


%% Which parts to run
% One entry per part, in the order they appear below. Set an entry to zero to skip that part.
% That is for building and for rerunning: while one tier is being worked on there is no reason to
% rerun the ones that already pass, and a bank that dies partway (out-of-memory, most often) can
% be finished off by running just the parts that never got to run.
% doPart(1): nosemiz (figs 1-8)
% doPart(2): z and e grids that vary over the path (no figures)
% doPart(3): localsearch, the local-search value fn step, both layouts, z/noz/e/noz_e, with/without d1, GI, DC seeds (no figures, no general eqm)
% doPart(4): localsearch inside a general eqm transition path: shooting, Anderson, fastOLG=2 (no figures)
% doPart(5): refusal set, experience asset with two standard endogenous states and DC and/or GI (TransitionPath_Case1_FHorz and ValueFnOnTransPath_Case1_FHorz; no solving)
%
% Skipping a part does NOT renumber the figures. figure_c is a literal in every block, so a given
% Fig number is the same test whatever doPart says, and a png from a previous run is never
% overwritten by a different test.
%
% Parts are independent: the setup, the addpaths and the grid/parameter preambles all sit OUTSIDE
% the if-blocks and so always run, and no part reads another part's output. Any subset can be run,
% in any combination. Anything added to this bank later must keep that true.
doPart=[1,1,1,1,1];

%% Diary of the command window output (figures are saved into the same folder as they are created)
if ~exist('./TestOutput','dir')
    mkdir('./TestOutput')
end
if exist('./TestOutput/CoreFHorzTPathExpAssetTestsdiary.txt','file')
    delete('./TestOutput/CoreFHorzTPathExpAssetTestsdiary.txt') % otherwise diary just appends to the previous run
end
diary ./TestOutput/CoreFHorzTPathExpAssetTestsdiary.txt
fprintf('CoreFHorzTPathExpAssetTests, run started %s, doPart=[%s] \n',char(datetime('now')),sprintf('%i',doPart))

%%
addpath('../../SharedSubcodes/') % CoreSummary, shared by the Core banks
addpath('./CoreFHorzTPathExpAssetTests_subcodes/')
addpath('./CoreFHorzTPathExpAssetTests_Setup/')
addpath('./CoreFHorzTPathExpAsset_ReturnFns/')
% Setup so that use the same d,a,z,e,semiz in all the models that use them
CoreFHorzTPathExpAsset_setup

%% ===== doPart(1): nosemiz (figs 1-8) =====
if doPart(1)==1
    fprintf('\n===== doPart(1): nosemiz (figs 1-8) =====\n')
    %% without d1, without z, without e, without semiz
    figure_c=1;
    output=CoreFHorzTPathExpAsset_nod1_noz_noe_nosemiz(T,PricePath,ParamPath,n_d_withoutd1,n_a,n_a_big,n_z,N_j,d_grid_withoutd1,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,transpathoptionsbaseline,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzTPathExpAssetTests_Fig',num2str(figure_c),'.png'],'Resolution',150)
    % looks good

    %% with d1, without z, without e, without semiz
    figure_c=2;
    output=CoreFHorzTPathExpAsset_d1_noz_noe_nosemiz(T,PricePath,ParamPath,n_d_withd1,n_a,n_a_big,n_z,N_j,d_grid_withd1,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,transpathoptionsbaseline,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzTPathExpAssetTests_Fig',num2str(figure_c),'.png'],'Resolution',150)
    % RUNS BUT: Policy differs by 2, Claude claims it is just about how DC handles indifferent policies different from without DC

    %% without d1, with z, without e, without semiz
    figure_c=3;
    output=CoreFHorzTPathExpAsset_nod1_z_noe_nosemiz(T,PricePath,ParamPath,n_d_withoutd1,n_a,n_a_big,n_z,N_j,d_grid_withoutd1,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,transpathoptionsbaseline,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzTPathExpAssetTests_Fig',num2str(figure_c),'.png'],'Resolution',150)
    % looks good

    %% with d1, with z, without e, without semiz
    figure_c=4;
    % RAN OUT OF MEMORY, So
    n_a_notsobig=[501,n_a_justexpasset]; % to test Grid Interpolation
    a1_grid_notsobig=5*linspace(0,1,n_a_notsobig(1))'.^3; % to test Grid Interpolation (same grid, just more points)
    a_grid_notsobig=[a1_grid_notsobig;a2_grid];
    output=CoreFHorzTPathExpAsset_d1_z_noe_nosemiz(T,PricePath,ParamPath,n_d_withd1,n_a,n_a_notsobig,n_z,N_j,d_grid_withd1,a_grid,a_grid_notsobig,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,transpathoptionsbaseline,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzTPathExpAssetTests_Fig',num2str(figure_c),'.png'],'Resolution',150)
    % RUNS BUT: Policy differs by 2, Claude claims it is just about how DC handles indifferent policies different from without DC

    %% without d1, without z, with e, without semiz
    figure_c=5;
    output=CoreFHorzTPathExpAsset_nod1_noz_e_nosemiz(T,PricePath,ParamPath,n_d_withoutd1,n_a,n_a_big,n_z,N_j,d_grid_withoutd1,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,transpathoptionsbaseline,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzTPathExpAssetTests_Fig',num2str(figure_c),'.png'],'Resolution',150)
    % looks good

    %% with d1, without z, with e, without semiz
    figure_c=6;
    output=CoreFHorzTPathExpAsset_d1_noz_e_nosemiz(T,PricePath,ParamPath,n_d_withd1,n_a,n_a_big,n_z,N_j,d_grid_withd1,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,transpathoptionsbaseline,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzTPathExpAssetTests_Fig',num2str(figure_c),'.png'],'Resolution',150)
    % looks good

    %% without d1, with z, with e, without semiz
    figure_c=7;
    % RAN OUT OF MEMORY (fastOLG AgentDist path, 2026-12-03), So
    n_a_notsobig=[301,n_a_justexpasset]; % to test Grid Interpolation (301: 501 ran out of GPU memory, 2026-12-03)
    a1_grid_notsobig=5*linspace(0,1,n_a_notsobig(1))'.^3; % to test Grid Interpolation (same grid, just more points)
    a_grid_notsobig=[a1_grid_notsobig;a2_grid];
    output=CoreFHorzTPathExpAsset_nod1_z_e_nosemiz(T,PricePath,ParamPath,n_d_withoutd1,n_a,n_a_notsobig,n_z,N_j,d_grid_withoutd1,a_grid,a_grid_notsobig,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,transpathoptionsbaseline,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzTPathExpAssetTests_Fig',num2str(figure_c),'.png'],'Resolution',150)
    % looks good

    %% with d1, with z, with e, without semiz
    figure_c=8;
    % RAN OUT OF MEMORY, So
    n_a_notsobig=[301,n_a_justexpasset]; % to test Grid Interpolation (301: 501 ran out of GPU memory, 2026-12-03)
    a1_grid_notsobig=5*linspace(0,1,n_a_notsobig(1))'.^3; % to test Grid Interpolation (same grid, just more points)
    a_grid_notsobig=[a1_grid_notsobig;a2_grid];
    output=CoreFHorzTPathExpAsset_d1_z_e_nosemiz(T,PricePath,ParamPath,n_d_withd1,n_a,n_a_notsobig,n_z,N_j,d_grid_withd1,a_grid,a_grid_notsobig,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,transpathoptionsbaseline,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzTPathExpAssetTests_Fig',num2str(figure_c),'.png'],'Resolution',150)
    % looks good
end % doPart(1): nosemiz (figs 1-8)

%% ===== doPart(2): z and e grids that vary over the path =====
if doPart(2)==1
    fprintf('\n===== doPart(2): z and e grids that vary over the path =====\n')
    % Drifting z and e grids vs the same model with the drift as parameters on ParamPath: value fn, agent dist,
    % AggVars and one GE iteration, fastOLG=0 and 1. See the header of the subcode.
    output=CoreFHorzTPathExpAsset_timevaryinggrids(T,PricePath,ParamPath,n_d_withoutd1,n_a,n_z,N_j,d_grid_withoutd1,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,transpathoptionsbaseline,vfoptionsbaseline,simoptionsbaseline);
end % doPart(2): z and e grids that vary over the path

%% ===== doPart(3): localsearch, the local-search value fn step =====
if doPart(3)==1
    fprintf('\n===== doPart(3): localsearch, the local-search value fn step =====\n')
    % The experience asset mirror of CoreFHorzTPathTests doPart(16): the window is over a1prime, the reference is
    % conditional on d=(d1,d2). On a grid of its own, smaller than the setup's (the restricted raws hold several
    % arrays the size of the full return matrix), with n_a(1) odd so the cap is the whole a1 grid. See the header
    % of the subcode.
    n_a_LS=[51,7];
    a_grid_LS=[5*linspace(0,1,n_a_LS(1))'.^3; linspace(0,10,n_a_LS(2))']; % the setup's a1 and a2 grids, fewer points
    output=CoreFHorzTPathExpAsset_localsearch(T,n_d_withd1,n_d_withoutd1,n_a_LS,n_z,n_e,N_j,d_grid_withd1,d_grid_withoutd1,a_grid_LS,z_grid,pi_z,e_grid,pi_e,Params,DiscountFactorParamNames,vfoptionsbaseline);
end % doPart(3): localsearch, the local-search value fn step

%% ===== doPart(4): localsearch inside a general eqm transition path =====
if doPart(4)==1
    fprintf('\n===== doPart(4): localsearch inside a general eqm transition path =====\n')
    % The experience asset mirror of CoreFHorzTPathTests doPart(17): the bank's model closed with a Cobb-Douglas
    % firm (capital a1, efficiency labour kappa_j*d2*a2*shocks*(d1)), a null reform from a bumped guess, plain
    % against local search by shooting and Anderson, fastOLG=2 against fastOLG=1, then ValueFnOnTransPath with
    % localsearch=1 (ignored) and =2 (forced). See the header of the subcode.
    output=CoreFHorzTPathExpAsset_localsearch_shooting(T,n_d_withd1,n_d_withoutd1,n_a,n_z,n_e,N_j,d_grid_withd1,d_grid_withoutd1,a_grid,z_grid,pi_z,e_grid,pi_e,Params,DiscountFactorParamNames,AgeWeightParamNames,transpathoptionsbaseline,vfoptionsbaseline);
end % doPart(4): localsearch inside a general eqm transition path

%% ===== doPart(5): refusal set, experience asset with two standard endogenous states and DC and/or GI =====
if doPart(5)==1
    fprintf('\n===== doPart(5): refusal set, experience asset with two standard endogenous states and DC and/or GI =====\n')
    output=CoreFHorzTPathExpAsset_Refusal_with2A1(T,PricePath,ParamPath,n_d_withoutd1,n_a,n_z,N_j,d_grid_withoutd1,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline);
end % doPart(5): refusal set, experience asset with two standard endogenous states and DC and/or GI

%% One verdict for the whole run
% The bank prints a lot of checks; this reads the diary back and says plainly whether the run
% passed, how many checks it contained, and which parts they came from. See CoreSummary.m.
CoreSummary('./TestOutput/CoreFHorzTPathExpAssetTestsdiary.txt')

diary off

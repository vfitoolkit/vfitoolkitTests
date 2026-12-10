% Implement lots of tests of the core VFI Toolkit FHorz with ResidualAsset commands
% with/without d1
% with/without z
% with/without e
% with/without divide-and-conquer
% with/without grid interpolation
% with/without low memory (where appropriate)
%
% with/without semiz
%
% All sixteen variants are WITH a1. There is no noa1 tier: rprimeFn is a function of
% (d,a1prime,a1,...), so the residual asset is the residual of the standard asset's choice and
% there has to be a standard asset for it to be the residual of. (Same reason CoreFHorzTests has
% no noa1 tier.) The with2A1 tier is not covered yet.
%
% The bank was written test-first (2026-08-25), before most of the residual-asset code existed. The
% solvers, ValueFnFromPolicy, StationaryDist and SimPanel for every combination tested here were written
% against it in 2026-12; each part was green on the GPU on 2026-12-10.

%% Which parts to run
% One entry per part, in the order they appear below. Set an entry to zero to skip that part.
% That is for building and for rerunning: while one tier is being worked on there is no reason to
% rerun the ones that already pass, and a bank that dies partway (out-of-memory, most often) can
% be finished off by running just the parts that never got to run.
% doPart(1): nosemiz, no z, no e, figs 1-2
% doPart(2): nosemiz, with z, no e, figs 3-4
% doPart(3): nosemiz, with e, figs 5-8
% doPart(4): nosemiz cross-tests
% doPart(5): semiz figs 9-16
% doPart(6): semiz cross-tests
%
% Skipping a part does NOT renumber the figures. figure_c is a literal in every block, so a given
% Fig number is the same test whatever doPart says, and a png from a previous run is never
% overwritten by a different test.
%
% Parts are independent: the setup, the addpaths and the grid/parameter preambles all sit OUTSIDE
% the if-blocks and so always run, and no part reads another part's output. Any subset can be run,
% in any combination. Anything added to this bank later must keep that true.
doPart=[1,1,1,1,1,1];

%% Diary of the command window output (figures are saved into the same folder as they are created)
if ~exist('./TestOutput','dir')
    mkdir('./TestOutput')
end
if exist('./TestOutput/CoreFHorzResidAssetTestsdiary.txt','file')
    delete('./TestOutput/CoreFHorzResidAssetTestsdiary.txt') % otherwise diary just appends to the previous run
end
diary ./TestOutput/CoreFHorzResidAssetTestsdiary.txt
fprintf('CoreFHorzResidAssetTests, run started %s, doPart=[%s] \n',char(datetime('now')),sprintf('%i',doPart))

addpath('../SharedSubcodes/') % CoreSummary, shared by the Core banks
addpath('./CoreFHorzResidAssetTests_subcodes/')
addpath('./CoreFHorzResidAssetTests_subcodes/Semiz_subcodes/')
addpath('./CoreFHorzResidAssetTests_Setup/')
addpath('./CoreFHorzResidAsset_ReturnFns/')
addpath('./CoreFHorzResidAsset_ReturnFns/Semiz_ReturnFns/')
addpath('./CoreFHorzResidAssetTests_subcodes/CrossTests/')


%% Setup so that use the same d,a,z,e,semiz in all the models that use them
CoreFHorzResidAsset_setup


%% ================= nosemiz (figs 1-8) =================

%% ===== doPart(1): nosemiz, no z, no e, figs 1-2 =====
if doPart(1)==1
    fprintf('\n===== doPart(1): nosemiz, no z, no e, figs 1-2 =====\n')
    %% without d1, without z, without e, nosemiz
    figure_c=1;
    output=CoreFHorzResidAsset_nod1_noz_noe_nosemiz(n_d_withoutd1,n_a,n_a_big,n_z,N_j,d_grid_withoutd1,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzResidAssetTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

    %% with d1, without z, without e, nosemiz
    figure_c=2;
    output=CoreFHorzResidAsset_d1_noz_noe_nosemiz(n_d_withd1,n_a,n_a_big,n_z,N_j,d_grid_withd1,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzResidAssetTests_Fig',num2str(figure_c),'.png'],'Resolution',150)
end % doPart(1): nosemiz, no z, no e, figs 1-2

%% ===== doPart(2): nosemiz, with z, no e, figs 3-4 =====
if doPart(2)==1
    fprintf('\n===== doPart(2): nosemiz, with z, no e, figs 3-4 =====\n')
    %% without d1, with z, without e, nosemiz
    figure_c=3;
    output=CoreFHorzResidAsset_nod1_z_noe_nosemiz(n_d_withoutd1,n_a,n_a_big,n_z,N_j,d_grid_withoutd1,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzResidAssetTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

    %% with d1, with z, without e, nosemiz
    figure_c=4;
    output=CoreFHorzResidAsset_d1_z_noe_nosemiz(n_d_withd1,n_a,n_a_big,n_z,N_j,d_grid_withd1,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzResidAssetTests_Fig',num2str(figure_c),'.png'],'Resolution',150)
end % doPart(2): nosemiz, with z, no e, figs 3-4

%% ===== doPart(3): nosemiz, with e, figs 5-8 =====
if doPart(3)==1
    fprintf('\n===== doPart(3): nosemiz, with e, figs 5-8 =====\n')
    %% without d1, without z, with e, nosemiz
    figure_c=5;
    output=CoreFHorzResidAsset_nod1_noz_e_nosemiz(n_d_withoutd1,n_a,n_a_big,n_z,N_j,d_grid_withoutd1,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzResidAssetTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

    %% with d1, without z, with e, nosemiz
    figure_c=6;
    output=CoreFHorzResidAsset_d1_noz_e_nosemiz(n_d_withd1,n_a,n_a_big,n_z,N_j,d_grid_withd1,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzResidAssetTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

    %% without d1, with z, with e, nosemiz
    figure_c=7;
    output=CoreFHorzResidAsset_nod1_z_e_nosemiz(n_d_withoutd1,n_a,n_a_big,n_z,N_j,d_grid_withoutd1,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzResidAssetTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

    %% with d1, with z, with e, nosemiz
    figure_c=8;
    output=CoreFHorzResidAsset_d1_z_e_nosemiz(n_d_withd1,n_a,n_a_big,n_z,N_j,d_grid_withd1,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzResidAssetTests_Fig',num2str(figure_c),'.png'],'Resolution',150)
end % doPart(3): nosemiz, with e, figs 5-8

%% ===== doPart(4): nosemiz cross-tests =====
if doPart(4)==1
    fprintf('\n===== doPart(4): nosemiz cross-tests =====\n')
    %% nosemiz cross-tests
    % Cross test 1: z as e
    output=CoreFHorzResidAsset_CrossTests_nod1_nosemiz(n_d_withoutd1,n_a,n_a_big,n_z,N_j,d_grid_withoutd1,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline);
    output=CoreFHorzResidAsset_CrossTests_d1_nosemiz(n_d_withd1,n_a,n_a_big,n_z,N_j,d_grid_withd1,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline);

    % Cross test 3: single-point z vs genuine noz
    output=CoreFHorzResidAsset_CrossTests3_nod1_nosemiz(n_d_withoutd1,n_a,n_a_big,n_z,N_j,d_grid_withoutd1,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline);
    output=CoreFHorzResidAsset_CrossTests3_d1_nosemiz(n_d_withd1,n_a,n_a_big,n_z,N_j,d_grid_withd1,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline);

    % Cross test 4: ResidualAsset vs ExperienceAsset (needs the withd2 n_d)
    output=CoreFHorzResidAsset_CrossTests4_nod1_nosemiz(n_d_withoutd1_withd2,n_a,n_a_big,n_z,N_j,d_grid_withoutd1_withd2,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline);
    output=CoreFHorzResidAsset_CrossTests4_d1_nosemiz(n_d_withd1_withd2,n_a,n_a_big,n_z,N_j,d_grid_withd1_withd2,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline);

    % Cross test 5: plain vs frozen residual asset (and the noz stand-in)
    output=CoreFHorzResidAsset_CrossTests5_nod1_nosemiz(n_d_withoutd1,n_a,n_a_big,n_z,N_j,d_grid_withoutd1,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline);
    output=CoreFHorzResidAsset_CrossTests5_d1_nosemiz(n_d_withd1,n_a,n_a_big,n_z,N_j,d_grid_withd1,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline);

    % Cross test 6: rprime-on-grid vs two-endogenous-state (needs the withd2 n_d; d2 is overridden inside)
    output=CoreFHorzResidAsset_CrossTests6_nod1_nosemiz(n_d_withoutd1_withd2,n_a,n_a_big,n_z,N_j,d_grid_withoutd1_withd2,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline);
    output=CoreFHorzResidAsset_CrossTests6_d1_nosemiz(n_d_withd1_withd2,n_a,n_a_big,n_z,N_j,d_grid_withd1_withd2,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline);
end % doPart(4): nosemiz cross-tests


%% ================= semiz (figs 9-16) =================

%% ===== doPart(5): semiz figs 9-16 =====
if doPart(5)==1
    fprintf('\n===== doPart(5): semiz figs 9-16 =====\n')
    %% without d1, without z, without e, semiz
    figure_c=9;
    output=CoreFHorzResidAsset_nod1_noz_noe_semiz(n_d_withoutd1semiz,n_a,n_a_big,n_z,N_j,d_grid_withoutd1semiz,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzResidAssetTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

    %% with d1, without z, without e, semiz
    figure_c=10;
    output=CoreFHorzResidAsset_d1_noz_noe_semiz(n_d_withd1semiz,n_a,n_a_big,n_z,N_j,d_grid_withd1semiz,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzResidAssetTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

    %% without d1, with z, without e, semiz
    figure_c=11;
    output=CoreFHorzResidAsset_nod1_z_noe_semiz(n_d_withoutd1semiz,n_a,n_a_big,n_z,N_j,d_grid_withoutd1semiz,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzResidAssetTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

    %% with d1, with z, without e, semiz
    figure_c=12;
    output=CoreFHorzResidAsset_d1_z_noe_semiz(n_d_withd1semiz,n_a,n_a_big,n_z,N_j,d_grid_withd1semiz,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzResidAssetTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

    %% without d1, without z, with e, semiz
    figure_c=13;
    output=CoreFHorzResidAsset_nod1_noz_e_semiz(n_d_withoutd1semiz,n_a,n_a_big,n_z,N_j,d_grid_withoutd1semiz,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzResidAssetTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

    %% with d1, without z, with e, semiz
    figure_c=14;
    output=CoreFHorzResidAsset_d1_noz_e_semiz(n_d_withd1semiz,n_a,n_a_big,n_z,N_j,d_grid_withd1semiz,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzResidAssetTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

    %% without d1, with z, with e, semiz
    figure_c=15;
    output=CoreFHorzResidAsset_nod1_z_e_semiz(n_d_withoutd1semiz,n_a,n_a_big,n_z,N_j,d_grid_withoutd1semiz,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzResidAssetTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

    %% with d1, with z, with e, semiz
    % This is the largest variant in the bank, and the likely out-of-memory point: rprime is indexed
    % by (d,a1prime,a1,semiz,z,e), so it scales with n_a(1) squared.
    figure_c=16;
    output=CoreFHorzResidAsset_d1_z_e_semiz(n_d_withd1semiz,n_a,n_a_big,n_z,N_j,d_grid_withd1semiz,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzResidAssetTests_Fig',num2str(figure_c),'.png'],'Resolution',150)
end % doPart(5): semiz figs 9-16

%% ===== doPart(6): semiz cross-tests =====
if doPart(6)==1
    fprintf('\n===== doPart(6): semiz cross-tests =====\n')
    %% semiz cross-tests
    % Cross test 1: z as e
    output=CoreFHorzResidAsset_CrossTests_nod1_semiz(n_d_withoutd1semiz,n_a,n_a_big,n_z,N_j,d_grid_withoutd1semiz,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline);
    output=CoreFHorzResidAsset_CrossTests_d1_semiz(n_d_withd1semiz,n_a,n_a_big,n_z,N_j,d_grid_withd1semiz,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline);

    % Cross test 2: semiz as z
    output=CoreFHorzResidAsset_CrossTests2_nod1_semiz(n_d_withoutd1semiz,n_a,n_a_big,n_z,N_j,d_grid_withoutd1semiz,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline);
    output=CoreFHorzResidAsset_CrossTests2_d1_semiz(n_d_withd1semiz,n_a,n_a_big,n_z,N_j,d_grid_withd1semiz,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline);

    % Cross test 3: single-point z vs genuine noz
    output=CoreFHorzResidAsset_CrossTests3_nod1_semiz(n_d_withoutd1semiz,n_a,n_a_big,n_z,N_j,d_grid_withoutd1semiz,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline);
    output=CoreFHorzResidAsset_CrossTests3_d1_semiz(n_d_withd1semiz,n_a,n_a_big,n_z,N_j,d_grid_withd1semiz,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline);

    % Cross test 4: ResidualAsset vs ExperienceAsset (needs the withd2 n_d)
    output=CoreFHorzResidAsset_CrossTests4_nod1_semiz(n_d_withoutd1semiz_withd2,n_a,n_a_big,n_z,N_j,d_grid_withoutd1semiz_withd2,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline);
    output=CoreFHorzResidAsset_CrossTests4_d1_semiz(n_d_withd1semiz_withd2,n_a,n_a_big,n_z,N_j,d_grid_withd1semiz_withd2,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline);

    % Cross test 5: plain vs frozen residual asset (and the noz stand-in)
    output=CoreFHorzResidAsset_CrossTests5_nod1_semiz(n_d_withoutd1semiz,n_a,n_a_big,n_z,N_j,d_grid_withoutd1semiz,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline);
    output=CoreFHorzResidAsset_CrossTests5_d1_semiz(n_d_withd1semiz,n_a,n_a_big,n_z,N_j,d_grid_withd1semiz,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline);

    % Cross test 7: degenerate single-point semiz vs nosemiz
    output=CoreFHorzResidAsset_CrossTests7_nod1_semiz(n_d_withoutd1semiz,n_a,n_a_big,n_z,N_j,d_grid_withoutd1semiz,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline);
    output=CoreFHorzResidAsset_CrossTests7_d1_semiz(n_d_withd1semiz,n_a,n_a_big,n_z,N_j,d_grid_withd1semiz,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline);
end % doPart(6): semiz cross-tests


%% One verdict for the whole run
% The bank prints a lot of checks; this reads the diary back and says plainly whether the run
% passed, how many checks it contained, and which parts they came from. See CoreSummary.m.
CoreSummary('./TestOutput/CoreFHorzResidAssetTestsdiary.txt')

diary off

%% THINGS NOT CHECKED
% The with2A1 tier (a second standard endogenous asset alongside the residual asset).
% Two residual assets: CreateResidualAssetFnMatrix_Case1 implements only l_r==1, and
%   CreaterprimePolicyResidualAsset_Case1 errors explicitly on l_r==2.
% Using two decision variables inside d1.
% Age-dependent shocks (pi_z_J / pi_e_J) with a residual asset.
% Quasi-hyperbolic discounting and Epstein-Zin: the toolkit has no residual-asset raws for either.

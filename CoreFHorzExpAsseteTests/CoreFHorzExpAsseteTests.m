% Implement tests of the core VFI Toolkit FHorz with ExpAssete commands
% experienceassete: aprime depends on (d2,a2,e), so e is always present
% with/without d1
% with/without z
% with/without semiz
% with/without divide-and-conquer
% with/without grid interpolation
% with/without low memory (where appropriate)
%
% This is all done WITHOUT a1 first (figs 1-8: the experience asset a2 is the only
% endogenous state; divide-and-conquer and grid interpolation layer are not relevant
% there), then WITH a1 (figs 9-16: standard endogenous state alongside the
% experienceassete, where divide-and-conquer and grid interpolation layer also apply),
% then WITH TWO standard endogenous assets (figs 17-24: with2A1, a binary second
% standard asset a1_2 folded alongside the divide-conquered a1_1; triggers the
% DC2A/GI2A/DC2A_GI2A code paths; figs 17-20 nosemiz, figs 21-24 with semiz).

%% Which parts to run
% One entry per part, in the order they appear below. Set an entry to zero to skip that part.
% That is for building and for rerunning: while one tier is being worked on there is no reason to
% rerun the ones that already pass, and a bank that dies partway (out-of-memory, most often) can
% be finished off by running just the parts that never got to run.
% doPart(1):  WITHOUT a1 figs 1-4
% doPart(2):  WITHOUT a1 cross-tests
% doPart(3):  WITHOUT a1 figs 5-8
% doPart(4):  WITHOUT a1 cross-tests 2
% doPart(5):  WITH a1 figs 9-12
% doPart(6):  WITH a1 cross-tests
% doPart(7):  WITH a1 figs 13-16
% doPart(8):  WITH a1 cross-tests 2
% doPart(9):  With TWO standard endogenous figs 17-20
% doPart(10): With TWO standard endogenous cross-tests
% doPart(11): with2A1 + semiz tier figs 21-24
% doPart(12): with2A2 noa1 figs 25-28       (two EXPERIENCE assets, nosemiz)
% doPart(13): with2A2 noa1 figs 29-32       (two EXPERIENCE assets, semiz)
% doPart(14): with2A2 WITH a1 figs 33-36    (a1 + two experience assets, nosemiz)
% doPart(15): with2A2 WITH a1 figs 37-40    (a1 + two experience assets, semiz)
% doPart(16): with2A2 cross-tests           (the machine-precision checks of the tier)
% doPart(17): multi-period statistics, experienceassete option checks (AutoCorrTransProbs, and the M>1 windows of
%             CrossSectionCovarCorr, AgeConditionalStats_CrossSectionCovarCorr and LifeCycleProfiles: runs, two flags, no shock) + PType
% doPart(18): multi-period statistics, experienceassete vs a brute-force transition matrix
%
% Skipping a part does NOT renumber the figures. figure_c is a literal in every block, so a given
% Fig number is the same test whatever doPart says, and a png from a previous run is never
% overwritten by a different test.
%
% Parts are independent: the setup, the addpaths and the grid/parameter preambles all sit OUTSIDE
% the if-blocks and so always run, and no part reads another part's output. Any subset can be run,
% in any combination. Anything added to this bank later must keep that true.
%
% NOTE: fig 24 stays commented out INSIDE part 11 - it out-of-memories on this machine. doPart is for
% whole tiers; an individual call that cannot run stays commented.
% Previous run: parts 12-16 only, the with2A2 tier. Parts 1-11 were all green on the 2026-10-12 run
% (856 checks, nothing above the 1e-7 identity bar, largest 3.725e-09 in the V~1e7 ULP band) --
% that run is the l_a2==1 regression guard for the rewritten n_a peel / aprimeFn arity / corner
% count / a1primeKron construction, so there is no reason to pay for it again. Parts are
% independent (no part reads another's output and nothing is passed through a .mat), so running
% this subset is safe.
doPart=ones(1,18); % 2026-11-12: full run, regression for the EVmatmul conversion of ValueFnIter/FHorz/ExperienceAssete/** (every part solves through the converted raws).

%% Diary of the command window output (figures are saved into the same folder as they are created)
if ~exist('./TestOutput','dir')
    mkdir('./TestOutput')
end
if exist('./TestOutput/CoreFHorzExpAsseteTestsdiary.txt','file')
    delete('./TestOutput/CoreFHorzExpAsseteTestsdiary.txt') % otherwise diary just appends to the previous run
end
diary ./TestOutput/CoreFHorzExpAsseteTestsdiary.txt
fprintf('CoreFHorzExpAsseteTests, run started %s, doPart=[%s] \n',char(datetime('now')),sprintf('%i',doPart))

addpath('../SharedSubcodes/') % CoreSummary, shared by the Core banks
addpath('./CoreFHorzExpAsseteTests_subcodes/')
addpath('./CoreFHorzExpAsseteTests_Setup/')
addpath('./CoreFHorzExpAssete_ReturnFns/')
addpath('./CoreFHorzExpAsseteTests_subcodes/CrossTests/')
% Cross-tests compare against experienceassetz and experienceasset, so need their ReturnFns
addpath('../CoreFHorzExpAssetzTests/CoreFHorzExpAssetz_ReturnFns/')
addpath('../CoreFHorzExpAssetzTests/CoreFHorzExpAssetz_ReturnFns/Noa1_ReturnFns/')


%% Setup so that use the same d,a,z,e in all the models that use them
CoreFHorzExpAssete_setup


%% ================= WITHOUT a1 (figs 1-8): experience asset is the only endogenous state =================
% No DC/GI/DC+GI blocks (irrelevant without a1).
% Pass n_a_justexpasset as n_a, a_grid_justexpasset as a_grid. n_a_big/a_grid_big slots unused.

addpath('./CoreFHorzExpAsseteTests_subcodes/Noa1_subcodes/')
addpath('./CoreFHorzExpAssete_ReturnFns/Noa1_ReturnFns/')

%% noa1 nosemiz (4 variants)

%% ===== doPart(1): WITHOUT a1 figs 1-4 =====
if doPart(1)==1
    fprintf('\n===== doPart(1): WITHOUT a1 figs 1-4 =====\n')
    %% without d1, without z, with e, noa1
    figure_c=1;
    output=CoreFHorzExpAssete_nod1_noz_e_noa1_nosemiz(n_d_withoutd1,n_a_justexpasset,n_a_justexpasset,n_z,N_j,d_grid_withoutd1,a_grid_justexpasset,a_grid_justexpasset,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzExpAsseteTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

    %% with d1, without z, with e, noa1
    figure_c=2;
    output=CoreFHorzExpAssete_d1_noz_e_noa1_nosemiz(n_d_withd1,n_a_justexpasset,n_a_justexpasset,n_z,N_j,d_grid_withd1,a_grid_justexpasset,a_grid_justexpasset,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzExpAsseteTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

    %% without d1, with z, with e, noa1
    figure_c=3;
    output=CoreFHorzExpAssete_nod1_z_e_noa1_nosemiz(n_d_withoutd1,n_a_justexpasset,n_a_justexpasset,n_z,N_j,d_grid_withoutd1,a_grid_justexpasset,a_grid_justexpasset,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzExpAsseteTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

    %% with d1, with z, with e, noa1
    figure_c=4;
    output=CoreFHorzExpAssete_d1_z_e_noa1_nosemiz(n_d_withd1,n_a_justexpasset,n_a_justexpasset,n_z,N_j,d_grid_withd1,a_grid_justexpasset,a_grid_justexpasset,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzExpAsseteTests_Fig',num2str(figure_c),'.png'],'Resolution',150)
end % doPart(1): WITHOUT a1 figs 1-4

%% ===== doPart(2): WITHOUT a1 cross-tests =====
if doPart(2)==1
    fprintf('\n===== doPart(2): WITHOUT a1 cross-tests =====\n')
    %% noa1 nosemiz cross-tests
    % CrossTest3: noa1 vs model with a1 but where it is ignored (a1=1 degenerate)
    output=CoreFHorzExpAssete_CrossTests3_nod1_noa1(n_d_withoutd1,n_a_justexpasset,n_a_justexpasset,n_z,N_j,d_grid_withoutd1,a_grid_justexpasset,a_grid_justexpasset,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline);
    output=CoreFHorzExpAssete_CrossTests3_d1_noa1(n_d_withd1,n_a_justexpasset,n_a_justexpasset,n_z,N_j,d_grid_withd1,a_grid_justexpasset,a_grid_justexpasset,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline);

    % CrossTest 3 at the leaner shock case (e only, no ordinary z)
    output=CoreFHorzExpAssete_CrossTests3_nod1_noz_noa1(n_d_withoutd1,n_a_justexpasset,n_a_justexpasset,0,N_j,d_grid_withoutd1,a_grid_justexpasset,a_grid_justexpasset,[],[],Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline);
    output=CoreFHorzExpAssete_CrossTests3_d1_noz_noa1(n_d_withd1,n_a_justexpasset,n_a_justexpasset,0,N_j,d_grid_withd1,a_grid_justexpasset,a_grid_justexpasset,[],[],Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline);

    % CrossTest 1 at noa1: experienceassete iid-e vs experienceassetz iid-markov-z
    output=CoreFHorzExpAssete_CrossTests_nod1_noa1(n_d_withoutd1,n_a_justexpasset,n_a_justexpasset,0,N_j,d_grid_withoutd1,a_grid_justexpasset,a_grid_justexpasset,[],[],Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline);
    output=CoreFHorzExpAssete_CrossTests_d1_noa1(n_d_withd1,n_a_justexpasset,n_a_justexpasset,0,N_j,d_grid_withd1,a_grid_justexpasset,a_grid_justexpasset,[],[],Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline);

    % CrossTest 2 at noa1: fake-e-ignored experienceassete vs plain experienceasset
    output=CoreFHorzExpAssete_CrossTests2_nod1_noa1(n_d_withoutd1,n_a_justexpasset,n_a_justexpasset,0,N_j,d_grid_withoutd1,a_grid_justexpasset,a_grid_justexpasset,[],[],Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline);
    output=CoreFHorzExpAssete_CrossTests2_d1_noa1(n_d_withd1,n_a_justexpasset,n_a_justexpasset,0,N_j,d_grid_withd1,a_grid_justexpasset,a_grid_justexpasset,[],[],Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline);
end % doPart(2): WITHOUT a1 cross-tests


%% noa1 semiz (4 variants)
% PENDING TOOLKIT SUPPORT: ExpAssete+SemiExo+noa1 raws do not exist yet (being built
% test-first), so these currently error at the ValueFnIter call.
addpath('./CoreFHorzExpAsseteTests_subcodes/Noa1_subcodes/Semiz_subcodes/')
addpath('./CoreFHorzExpAssete_ReturnFns/Noa1_ReturnFns/Semiz_ReturnFns/')

%% ===== doPart(3): WITHOUT a1 figs 5-8 =====
if doPart(3)==1
    fprintf('\n===== doPart(3): WITHOUT a1 figs 5-8 =====\n')
    %% without d1, without z, with e, noa1, semiz
    figure_c=5;
    output=CoreFHorzExpAssete_nod1_noz_e_noa1_semiz(n_d_withoutd1semiz,n_a_justexpasset,n_a_justexpasset,n_z,N_j,d_grid_withoutd1semiz,a_grid_justexpasset,a_grid_justexpasset,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzExpAsseteTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

    %% with d1, without z, with e, noa1, semiz
    figure_c=6;
    output=CoreFHorzExpAssete_d1_noz_e_noa1_semiz(n_d_withd1semiz,n_a_justexpasset,n_a_justexpasset,n_z,N_j,d_grid_withd1semiz,a_grid_justexpasset,a_grid_justexpasset,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzExpAsseteTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

    %% without d1, with z, with e, noa1, semiz
    figure_c=7;
    output=CoreFHorzExpAssete_nod1_z_e_noa1_semiz(n_d_withoutd1semiz,n_a_justexpasset,n_a_justexpasset,n_z,N_j,d_grid_withoutd1semiz,a_grid_justexpasset,a_grid_justexpasset,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzExpAsseteTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

    %% with d1, with z, with e, noa1, semiz
    figure_c=8;
    output=CoreFHorzExpAssete_d1_z_e_noa1_semiz(n_d_withd1semiz,n_a_justexpasset,n_a_justexpasset,n_z,N_j,d_grid_withd1semiz,a_grid_justexpasset,a_grid_justexpasset,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzExpAsseteTests_Fig',num2str(figure_c),'.png'],'Resolution',150)
end % doPart(3): WITHOUT a1 figs 5-8

%% ===== doPart(4): WITHOUT a1 cross-tests 2 =====
if doPart(4)==1
    fprintf('\n===== doPart(4): WITHOUT a1 cross-tests 2 =====\n')
    %% noa1 semiz cross-tests
    % CrossTest3+semiz: noa1 vs model with a1 but where it is ignored (a1=1 degenerate)
    output=CoreFHorzExpAssete_CrossTests3_nod1_noa1_semiz(n_d_withoutd1semiz,n_a_justexpasset,n_a_justexpasset,n_z,N_j,d_grid_withoutd1semiz,a_grid_justexpasset,a_grid_justexpasset,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline);
    output=CoreFHorzExpAssete_CrossTests3_d1_noa1_semiz(n_d_withd1semiz,n_a_justexpasset,n_a_justexpasset,n_z,N_j,d_grid_withd1semiz,a_grid_justexpasset,a_grid_justexpasset,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline);

    % CrossTest 3 at the leaner shock case (e only, no ordinary z)
    output=CoreFHorzExpAssete_CrossTests3_nod1_noz_noa1_semiz(n_d_withoutd1semiz,n_a_justexpasset,n_a_justexpasset,0,N_j,d_grid_withoutd1semiz,a_grid_justexpasset,a_grid_justexpasset,[],[],Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline);
    output=CoreFHorzExpAssete_CrossTests3_d1_noz_noa1_semiz(n_d_withd1semiz,n_a_justexpasset,n_a_justexpasset,0,N_j,d_grid_withd1semiz,a_grid_justexpasset,a_grid_justexpasset,[],[],Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline);

    % CrossTest 1 at noa1: experienceassete iid-e vs experienceassetz iid-markov-z
    output=CoreFHorzExpAssete_CrossTests_nod1_noa1_semiz(n_d_withoutd1semiz,n_a_justexpasset,n_a_justexpasset,0,N_j,d_grid_withoutd1semiz,a_grid_justexpasset,a_grid_justexpasset,[],[],Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline);
    output=CoreFHorzExpAssete_CrossTests_d1_noa1_semiz(n_d_withd1semiz,n_a_justexpasset,n_a_justexpasset,0,N_j,d_grid_withd1semiz,a_grid_justexpasset,a_grid_justexpasset,[],[],Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline);

    % CrossTest 2 at noa1: fake-e-ignored experienceassete vs plain experienceasset
    output=CoreFHorzExpAssete_CrossTests2_nod1_noa1_semiz(n_d_withoutd1semiz,n_a_justexpasset,n_a_justexpasset,0,N_j,d_grid_withoutd1semiz,a_grid_justexpasset,a_grid_justexpasset,[],[],Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline);
    output=CoreFHorzExpAssete_CrossTests2_d1_noa1_semiz(n_d_withd1semiz,n_a_justexpasset,n_a_justexpasset,0,N_j,d_grid_withd1semiz,a_grid_justexpasset,a_grid_justexpasset,[],[],Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline);
end % doPart(4): WITHOUT a1 cross-tests 2


%% ================= WITH a1 (figs 9-16) =================

%% ===== doPart(5): WITH a1 figs 9-12 =====
if doPart(5)==1
    fprintf('\n===== doPart(5): WITH a1 figs 9-12 =====\n')
    %% without d1, without z, with e
    figure_c=9;
    output=CoreFHorzExpAssete_nod1_noz_e_nosemiz(n_d_withoutd1,n_a,n_a_big,n_z,N_j,d_grid_withoutd1,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzExpAsseteTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

    %% with d1, without z, with e
    n_a_notsobig=[301,13]; % To avoid out-of-memory errors
    a1_grid_notsobig=5*linspace(0,1,n_a_notsobig(1))'.^3; % to test Grid Interpolation (same grid, just more points)
    a_grid_notsobig=[a1_grid_notsobig;a2_grid];

    figure_c=10;
    output=CoreFHorzExpAssete_d1_noz_e_nosemiz(n_d_withd1,n_a,n_a_notsobig,n_z,N_j,d_grid_withd1,a_grid,a_grid_notsobig,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzExpAsseteTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

    %% without d1, with z, with e
    n_a_notsobig=[301,13]; % To avoid out-of-memory errors
    a1_grid_notsobig=5*linspace(0,1,n_a_notsobig(1))'.^3; % to test Grid Interpolation (same grid, just more points)
    a_grid_notsobig=[a1_grid_notsobig;a2_grid];

    figure_c=11;
    output=CoreFHorzExpAssete_nod1_z_e_nosemiz(n_d_withoutd1,n_a,n_a_notsobig,n_z,N_j,d_grid_withoutd1,a_grid,a_grid_notsobig,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzExpAsseteTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

    %% with d1, with z, with e
    n_a_notsobig=[201,13]; % To avoid out-of-memory errors
    a1_grid_notsobig=5*linspace(0,1,n_a_notsobig(1))'.^3; % to test Grid Interpolation (same grid, just more points)
    a_grid_notsobig=[a1_grid_notsobig;a2_grid];

    figure_c=12;
    output=CoreFHorzExpAssete_d1_z_e_nosemiz(n_d_withd1,n_a,n_a_notsobig,n_z,N_j,d_grid_withd1,a_grid,a_grid_notsobig,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzExpAsseteTests_Fig',num2str(figure_c),'.png'],'Resolution',150)
end % doPart(5): WITH a1 figs 9-12


%% ===== doPart(6): WITH a1 cross-tests =====
if doPart(6)==1
    fprintf('\n===== doPart(6): WITH a1 cross-tests =====\n')
    %% Cross-tests
    % CrossTest 1: experienceassete with iid e vs experienceassetz with iid-markov z (should match)
    output=CoreFHorzExpAssete_CrossTests_nod1(n_d_withoutd1,n_a,n_a_big,n_z,N_j,d_grid_withoutd1,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline);
    output=CoreFHorzExpAssete_CrossTests_d1(n_d_withd1,n_a,n_a_big,n_z,N_j,d_grid_withd1,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline);

    % CrossTest 2: 'fake' experienceassete that ignores e vs plain experienceasset (should match)
    output=CoreFHorzExpAssete_CrossTests2_nod1(n_d_withoutd1,n_a,n_a_big,n_z,N_j,d_grid_withoutd1,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline);
    output=CoreFHorzExpAssete_CrossTests2_d1(n_d_withd1,n_a,n_a_big,n_z,N_j,d_grid_withd1,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline);
end % doPart(6): WITH a1 cross-tests















%% Semiz variants
addpath('./CoreFHorzExpAsseteTests_subcodes/Semiz_subcodes/')
addpath('./CoreFHorzExpAssete_ReturnFns/Semiz_ReturnFns/')


%% ===== doPart(7): WITH a1 figs 13-16 =====
if doPart(7)==1
    fprintf('\n===== doPart(7): WITH a1 figs 13-16 =====\n')
    %% without d1, without z, with e, with semiz
    figure_c=13;
    output=CoreFHorzExpAssete_nod1_noz_e_semiz(n_d_withoutd1semiz,n_a,n_a_big,n_z,N_j,d_grid_withoutd1semiz,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzExpAsseteTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

    %% with d1, without z, with e, with semiz
    n_a_notsobig=[301,13]; % To avoid out-of-memory errors
    a1_grid_notsobig=5*linspace(0,1,n_a_notsobig(1))'.^3;
    a_grid_notsobig=[a1_grid_notsobig;a2_grid];

    figure_c=14;
    output=CoreFHorzExpAssete_d1_noz_e_semiz(n_d_withd1semiz,n_a,n_a_notsobig,n_z,N_j,d_grid_withd1semiz,a_grid,a_grid_notsobig,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzExpAsseteTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

    %% without d1, with z, with e, with semiz
    n_a_notsobig=[301,13];
    a1_grid_notsobig=5*linspace(0,1,n_a_notsobig(1))'.^3;
    a_grid_notsobig=[a1_grid_notsobig;a2_grid];

    figure_c=15;
    output=CoreFHorzExpAssete_nod1_z_e_semiz(n_d_withoutd1semiz,n_a,n_a_notsobig,n_z,N_j,d_grid_withoutd1semiz,a_grid,a_grid_notsobig,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzExpAsseteTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

    %% with d1, with z, with e, with semiz
    n_a_notsobig=[151,13];
    a1_grid_notsobig=5*linspace(0,1,n_a_notsobig(1))'.^3;
    a_grid_notsobig=[a1_grid_notsobig;a2_grid];

    figure_c=16;
    output=CoreFHorzExpAssete_d1_z_e_semiz(n_d_withd1semiz,n_a,n_a_notsobig,n_z,N_j,d_grid_withd1semiz,a_grid,a_grid_notsobig,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzExpAsseteTests_Fig',num2str(figure_c),'.png'],'Resolution',150)
end % doPart(7): WITH a1 figs 13-16

%% ===== doPart(8): WITH a1 cross-tests 2 =====
if doPart(8)==1
    fprintf('\n===== doPart(8): WITH a1 cross-tests 2 =====\n')
    %% Semiz cross-tests

    % CrossTest1+semiz: experienceassete+semiz iid-e vs experienceassetz+semiz iid-markov-z
    output=CoreFHorzExpAssete_CrossTests_nod1_semiz(n_d_withoutd1semiz,n_a,n_a_big,n_z,N_j,d_grid_withoutd1semiz,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline);
    output=CoreFHorzExpAssete_CrossTests_d1_semiz(n_d_withd1semiz,n_a,n_a_big,n_z,N_j,d_grid_withd1semiz,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline);

    % CrossTest2+semiz: 'fake' experienceassete+semiz that ignores e vs plain experienceasset+semiz
    output=CoreFHorzExpAssete_CrossTests2_nod1_semiz(n_d_withoutd1semiz,n_a,n_a_big,n_z,N_j,d_grid_withoutd1semiz,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline);
    output=CoreFHorzExpAssete_CrossTests2_d1_semiz(n_d_withd1semiz,n_a,n_a_big,n_z,N_j,d_grid_withd1semiz,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline);
end % doPart(8): WITH a1 cross-tests 2


%% ================= With TWO standard endogenous assets: a = [a1_1, a1_2 (binary), a2 (experienceassete)] (figs 17-20) =================
% PENDING TOOLKIT SUPPORT: the ExpAssete 2A raws are being built in parallel
% (test-first), so figs 17-20 error at the ValueFnIter call until they land.
addpath('./CoreFHorzExpAsseteTests_subcodes/With2A1_subcodes/')
addpath('./CoreFHorzExpAssete_ReturnFns/With2A1_ReturnFns/')

% Triggers the DC2A / GI2A / DC2A_GI2A code paths (used whenever length(n_a1)>1: the
% first standard endogenous state is divide-conquered, the rest are folded/brute-forced).
% The second standard endogenous state a1_2 is BINARY (a capped high-return asset).
% a1main is kept modest here because the binary second asset doubles the a-grid.

% n_a_2A1=[a1, a1_2, a2] and a_grid_2A1 come from the setup; a1_2 is a genuine multi-point
% second standard asset, so the subcodes take n_a/a_grid as given and build nothing.
n_a_2A1_notsobig=[151,n_a1_2,n_a_justexpasset];
a1_grid_2A1_notsobig=5*linspace(0,1,n_a_2A1_notsobig(1))'.^3;
a_grid_2A1_notsobig=[a1_grid_2A1_notsobig;a1_2_grid;a2_grid];

%% ===== doPart(9): With TWO standard endogenous figs 17-20 =====
if doPart(9)==1
    fprintf('\n===== doPart(9): With TWO standard endogenous figs 17-20 =====\n')
    %% with2A1, without d1, without z, with e
    figure_c=17;
    output=CoreFHorzExpAssete_nod1_noz_e_with2A1_nosemiz(n_d_withoutd1,n_a_2A1,n_a_2A1_notsobig,n_z,N_j,d_grid_withoutd1,a_grid_2A1,a_grid_2A1_notsobig,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzExpAsseteTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

    %% with2A1, with d1, without z, with e
    figure_c=18;
    output=CoreFHorzExpAssete_d1_noz_e_with2A1_nosemiz(n_d_withd1,n_a_2A1,n_a_2A1_notsobig,n_z,N_j,d_grid_withd1,a_grid_2A1,a_grid_2A1_notsobig,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzExpAsseteTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

    %% with2A1, without d1, with z, with e
    figure_c=19;
    output=CoreFHorzExpAssete_nod1_z_e_with2A1_nosemiz(n_d_withoutd1,n_a_2A1,n_a_2A1_notsobig,n_z,N_j,d_grid_withoutd1,a_grid_2A1,a_grid_2A1_notsobig,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzExpAsseteTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

    %% with2A1, with d1, with z, with e
    figure_c=20;
    output=CoreFHorzExpAssete_d1_z_e_with2A1_nosemiz(n_d_withd1,n_a_2A1,n_a_2A1_notsobig,n_z,N_j,d_grid_withd1,a_grid_2A1,a_grid_2A1_notsobig,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzExpAsseteTests_Fig',num2str(figure_c),'.png'],'Resolution',150)
end % doPart(9): With TWO standard endogenous figs 17-20

%% ===== doPart(10): With TWO standard endogenous cross-tests =====
if doPart(10)==1
    fprintf('\n===== doPart(10): With TWO standard endogenous cross-tests =====\n')
    %% with2A1 cross-tests
    % CrossTest 4: with2A1 with degenerate a1_2 (single grid point {0}) vs plain withA1 (should match)
    output=CoreFHorzExpAssete_CrossTests4_nod1_with2A1(n_d_withoutd1,n_a,n_a_big,n_z,N_j,d_grid_withoutd1,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline);
    output=CoreFHorzExpAssete_CrossTests4_d1_with2A1(n_d_withd1,n_a,n_a_big,n_z,N_j,d_grid_withd1,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline);
end % doPart(10): With TWO standard endogenous cross-tests

%% ================= with2A1 + semiz tier (figs 21-24) =================
% PENDING TOOLKIT SUPPORT: the ExpAsseteSemiExo 2A raws are being built in parallel
% (test-first), so figs 21-24 error at the ValueFnIter call until they land.
addpath('./CoreFHorzExpAsseteTests_subcodes/With2A1_subcodes/Semiz_subcodes/')
addpath('./CoreFHorzExpAssete_ReturnFns/With2A1_ReturnFns/Semiz_ReturnFns/')

% Same 2A1 grids as figs 17-20 (n_a_2A1 etc. defined above), but now with the semiz
% d-grids (d3 search effort drives the semi-exogenous employment state).

%% ===== doPart(11): with2A1 + semiz tier figs 21-24 =====
if doPart(11)==1
    fprintf('\n===== doPart(11): with2A1 + semiz tier figs 21-24 =====\n')
    %% with2A1+semiz, without d1, without z, with e
    figure_c=21;
    output=CoreFHorzExpAssete_nod1_noz_e_with2A1_semiz(n_d_withoutd1semiz,n_a_2A1,n_a_2A1_notsobig,n_z,N_j,d_grid_withoutd1semiz,a_grid_2A1,a_grid_2A1_notsobig,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzExpAsseteTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

    %% with2A1+semiz, with d1, without z, with e
    figure_c=22;
    output=CoreFHorzExpAssete_d1_noz_e_with2A1_semiz(n_d_withd1semiz,n_a_2A1,n_a_2A1_notsobig,n_z,N_j,d_grid_withd1semiz,a_grid_2A1,a_grid_2A1_notsobig,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzExpAsseteTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

    %% with2A1+semiz, without d1, with z, with e
    figure_c=23;
    output=CoreFHorzExpAssete_nod1_z_e_with2A1_semiz(n_d_withoutd1semiz,n_a_2A1,n_a_2A1_notsobig,n_z,N_j,d_grid_withoutd1semiz,a_grid_2A1,a_grid_2A1_notsobig,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzExpAsseteTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

    %% with2A1+semiz, with d1, with z, with e
    figure_c=24;
    % I CANNOT RUN THIS AS IT JUST OUT-OF-MEMORY ERRORS
    % output=CoreFHorzExpAssete_d1_z_e_with2A1_semiz(n_d_withd1semiz,n_a_2A1,n_a_2A1_notsobig,n_z,N_j,d_grid_withd1semiz,a_grid_2A1,a_grid_2A1_notsobig,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    % exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzExpAsseteTests_Fig',num2str(figure_c),'.png'],'Resolution',150)
    % I CANNOT RUN THIS AS IT JUST OUT-OF-MEMORY ERRORS
end % doPart(11): with2A1 + semiz tier figs 21-24

% No semiz-2A1 cross-tests (matches the ExpAsset template's semiz-2A1 tier).

%% ================= with2A2: TWO EXPERIENCE ASSETS =================
% vfoptions.experienceassete is the integer COUNT of a2 dimensions (2 here), not a flag.
% Grid layout a = [a1, a2_1, a2_2], and the noa1 tier is a = [a2_1, a2_2]. n_a_2A2 /
% a_grid_2A2 / n_a_2A2_justexpasset / a_grid_2A2_justexpasset all come from the setup.
% The aprimeFn is vfoptionsbaseline.aprimeFn_2A2, which takes the 'whicha' selector AFTER e:
% aprimeFn(d2,a2_1,a2_2,e,whicha,params...). Each subcode sets experienceassete=2 itself.
addpath('./CoreFHorzExpAsseteTests_subcodes/With2A2_subcodes/Noa1_subcodes/')
addpath('./CoreFHorzExpAsseteTests_subcodes/With2A2_subcodes/Noa1_subcodes/Semiz_subcodes/')
addpath('./CoreFHorzExpAsseteTests_subcodes/With2A2_subcodes/WithA1_subcodes/')
addpath('./CoreFHorzExpAsseteTests_subcodes/With2A2_subcodes/WithA1_subcodes/Semiz_subcodes/')
addpath('./CoreFHorzExpAssete_ReturnFns/With2A2_ReturnFns/')
addpath('./CoreFHorzExpAssete_ReturnFns/With2A2_ReturnFns/Noa1_ReturnFns/')
addpath('./CoreFHorzExpAssete_ReturnFns/With2A2_ReturnFns/Noa1_ReturnFns/Semiz_ReturnFns/')
addpath('./CoreFHorzExpAssete_ReturnFns/With2A2_ReturnFns/Semiz_ReturnFns/')

% The grid-interpolation comparison needs the 'notsobig' a1 grid to be strictly FINER in a1 than
% n_a_2A2 (=[51,n_a2_1,n_a2_2]), otherwise the GI-vs-dense check is vacuous. 151 mirrors
% n_a_2A1_notsobig; the semiz tier uses 101 to stay inside memory.
n_a_2A2_notsobig=[151,n_a2_1,n_a2_2];
a_grid_2A2_notsobig=[5*linspace(0,1,n_a_2A2_notsobig(1))'.^3;a2_1_grid;a2_2_grid];
n_a_2A2_notsobig_semiz=[101,n_a2_1,n_a2_2];
a_grid_2A2_notsobig_semiz=[5*linspace(0,1,n_a_2A2_notsobig_semiz(1))'.^3;a2_1_grid;a2_2_grid];

%% ===== doPart(12): with2A2 noa1 figs 25-28 =====
if doPart(12)==1
fprintf('\n===== doPart(12): with2A2 noa1 figs 25-28 =====\n')
figure_c=25;
output=CoreFHorzExpAssete_nod1_noz_e_noa1_with2A2_nosemiz(n_d_withoutd1,n_a_2A2_justexpasset,n_a_2A2_justexpasset,n_z,N_j,d_grid_withoutd1,a_grid_2A2_justexpasset,a_grid_2A2_justexpasset,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzExpAsseteTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

figure_c=26;
output=CoreFHorzExpAssete_d1_noz_e_noa1_with2A2_nosemiz(n_d_withd1,n_a_2A2_justexpasset,n_a_2A2_justexpasset,n_z,N_j,d_grid_withd1,a_grid_2A2_justexpasset,a_grid_2A2_justexpasset,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzExpAsseteTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

figure_c=27;
output=CoreFHorzExpAssete_nod1_z_e_noa1_with2A2_nosemiz(n_d_withoutd1,n_a_2A2_justexpasset,n_a_2A2_justexpasset,n_z,N_j,d_grid_withoutd1,a_grid_2A2_justexpasset,a_grid_2A2_justexpasset,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzExpAsseteTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

figure_c=28;
output=CoreFHorzExpAssete_d1_z_e_noa1_with2A2_nosemiz(n_d_withd1,n_a_2A2_justexpasset,n_a_2A2_justexpasset,n_z,N_j,d_grid_withd1,a_grid_2A2_justexpasset,a_grid_2A2_justexpasset,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzExpAsseteTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

end % doPart(12): with2A2 noa1 figs 25-28

%% ===== doPart(13): with2A2 noa1 figs 29-32 =====
if doPart(13)==1
fprintf('\n===== doPart(13): with2A2 noa1 figs 29-32 =====\n')
figure_c=29;
output=CoreFHorzExpAssete_nod1_noz_e_noa1_with2A2_semiz(n_d_withoutd1semiz,n_a_2A2_justexpasset,n_a_2A2_justexpasset,n_z,N_j,d_grid_withoutd1semiz,a_grid_2A2_justexpasset,a_grid_2A2_justexpasset,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzExpAsseteTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

figure_c=30;
output=CoreFHorzExpAssete_d1_noz_e_noa1_with2A2_semiz(n_d_withd1semiz,n_a_2A2_justexpasset,n_a_2A2_justexpasset,n_z,N_j,d_grid_withd1semiz,a_grid_2A2_justexpasset,a_grid_2A2_justexpasset,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzExpAsseteTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

figure_c=31;
output=CoreFHorzExpAssete_nod1_z_e_noa1_with2A2_semiz(n_d_withoutd1semiz,n_a_2A2_justexpasset,n_a_2A2_justexpasset,n_z,N_j,d_grid_withoutd1semiz,a_grid_2A2_justexpasset,a_grid_2A2_justexpasset,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzExpAsseteTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

figure_c=32;
output=CoreFHorzExpAssete_d1_z_e_noa1_with2A2_semiz(n_d_withd1semiz,n_a_2A2_justexpasset,n_a_2A2_justexpasset,n_z,N_j,d_grid_withd1semiz,a_grid_2A2_justexpasset,a_grid_2A2_justexpasset,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzExpAsseteTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

end % doPart(13): with2A2 noa1 figs 29-32

%% ===== doPart(14): with2A2 WITH a1 figs 33-36 =====
if doPart(14)==1
fprintf('\n===== doPart(14): with2A2 WITH a1 figs 33-36 =====\n')
figure_c=33;
output=CoreFHorzExpAssete_nod1_noz_e_with2A2_nosemiz(n_d_withoutd1,n_a_2A2,n_a_2A2_notsobig,n_z,N_j,d_grid_withoutd1,a_grid_2A2,a_grid_2A2_notsobig,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzExpAsseteTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

figure_c=34;
output=CoreFHorzExpAssete_d1_noz_e_with2A2_nosemiz(n_d_withd1,n_a_2A2,n_a_2A2_notsobig,n_z,N_j,d_grid_withd1,a_grid_2A2,a_grid_2A2_notsobig,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzExpAsseteTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

figure_c=35;
output=CoreFHorzExpAssete_nod1_z_e_with2A2_nosemiz(n_d_withoutd1,n_a_2A2,n_a_2A2_notsobig,n_z,N_j,d_grid_withoutd1,a_grid_2A2,a_grid_2A2_notsobig,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzExpAsseteTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

figure_c=36;
output=CoreFHorzExpAssete_d1_z_e_with2A2_nosemiz(n_d_withd1,n_a_2A2,n_a_2A2_notsobig,n_z,N_j,d_grid_withd1,a_grid_2A2,a_grid_2A2_notsobig,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzExpAsseteTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

end % doPart(14): with2A2 WITH a1 figs 33-36

%% ===== doPart(15): with2A2 WITH a1 figs 37-40 =====
if doPart(15)==1
fprintf('\n===== doPart(15): with2A2 WITH a1 figs 37-40 =====\n')
figure_c=37;
output=CoreFHorzExpAssete_nod1_noz_e_with2A2_semiz(n_d_withoutd1semiz,n_a_2A2,n_a_2A2_notsobig_semiz,n_z,N_j,d_grid_withoutd1semiz,a_grid_2A2,a_grid_2A2_notsobig_semiz,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzExpAsseteTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

figure_c=38;
output=CoreFHorzExpAssete_d1_noz_e_with2A2_semiz(n_d_withd1semiz,n_a_2A2,n_a_2A2_notsobig_semiz,n_z,N_j,d_grid_withd1semiz,a_grid_2A2,a_grid_2A2_notsobig_semiz,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzExpAsseteTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

figure_c=39;
output=CoreFHorzExpAssete_nod1_z_e_with2A2_semiz(n_d_withoutd1semiz,n_a_2A2,n_a_2A2_notsobig_semiz,n_z,N_j,d_grid_withoutd1semiz,a_grid_2A2,a_grid_2A2_notsobig_semiz,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzExpAsseteTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

figure_c=40;
output=CoreFHorzExpAssete_d1_z_e_with2A2_semiz(n_d_withd1semiz,n_a_2A2,n_a_2A2_notsobig_semiz,n_z,N_j,d_grid_withd1semiz,a_grid_2A2,a_grid_2A2_notsobig_semiz,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
exportgraphics(figure(figure_c),['./TestOutput/CoreFHorzExpAsseteTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

end % doPart(15): with2A2 WITH a1 figs 37-40

%% ===== doPart(16): with2A2 cross-tests =====
if doPart(16)==1
fprintf('\n===== doPart(16): with2A2 cross-tests =====\n')
% These are the machine-precision checks of the with2A2 tier; the figures above are consistency
% checks only. CrossTests5 makes the SECOND experience asset inert, CrossTests6 the FIRST; the two
% together pin down the ordering of the a2 dimensions, which either alone would not. CrossTests7
% keeps BOTH assets alive and checks swap symmetry, which is the only one of the three that
% exercises the nested interpolation where all four corners carry weight.
% Run on the one-experience-asset grids: each test builds its own second a2 dimension.
output=CoreFHorzExpAssete_CrossTests5_nod1_with2A2(n_d_withoutd1,n_a,n_a_big,n_z,N_j,d_grid_withoutd1,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline);
output=CoreFHorzExpAssete_CrossTests5_d1_with2A2(n_d_withd1,n_a,n_a_big,n_z,N_j,d_grid_withd1,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline);
output=CoreFHorzExpAssete_CrossTests6_nod1_with2A2(n_d_withoutd1,n_a,n_a_big,n_z,N_j,d_grid_withoutd1,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline);
output=CoreFHorzExpAssete_CrossTests6_d1_with2A2(n_d_withd1,n_a,n_a_big,n_z,N_j,d_grid_withd1,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline);
output=CoreFHorzExpAssete_CrossTests7_nod1_with2A2(n_d_withoutd1,n_a,n_a_big,n_z,N_j,d_grid_withoutd1,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline);
output=CoreFHorzExpAssete_CrossTests7_d1_with2A2(n_d_withd1,n_a,n_a_big,n_z,N_j,d_grid_withd1,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline);
% noa1 twins of CrossTests5: the noa1 raws are a distinct code path (the aprime index IS the a2
% Kron index, with no a1prime offset), and on the plain-ExpAsset side this is the test that caught
% the first real defect.
output=CoreFHorzExpAssete_CrossTests5_nod1_noa1_with2A2(n_d_withoutd1,n_a_justexpasset,n_a_justexpasset,n_z,N_j,d_grid_withoutd1,a_grid_justexpasset,a_grid_justexpasset,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline);
output=CoreFHorzExpAssete_CrossTests5_d1_noa1_with2A2(n_d_withd1,n_a_justexpasset,n_a_justexpasset,n_z,N_j,d_grid_withd1,a_grid_justexpasset,a_grid_justexpasset,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline);
end %% doPart(16): with2A2 cross-tests

%% ================= Multi-period statistics (AutoCorrTransProbs, and the M>1 windows of the cross-section commands and LifeCycleProfiles) =================
addpath('./CoreFHorzExpAsseteTests_subcodes/MultiPeriodStats_subcodes/')

%% ===== doPart(17): multi-period statistics, experienceassete option checks =====
if doPart(17)==1
    fprintf('\n===== doPart(17): multi-period statistics, experienceassete option checks =====\n')
    output=CoreFHorzExpAssete_MultiPeriodStats_Controls(n_d2,d2_grid,n_d3,d3_grid,n_a,a_grid,n_z,N_j,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline);
end % doPart(17): multi-period statistics, experienceassete option checks

%% ===== doPart(18): multi-period statistics, experienceassete vs brute force =====
if doPart(18)==1
    fprintf('\n===== doPart(18): multi-period statistics, experienceassete vs brute force =====\n')
    output=CoreFHorzExpAssete_MultiPeriodStats_BruteForce(n_d1,n_d2,n_d3,d1_grid,d2_grid,d3_grid,n_a,a1_grid,a2_grid,n_a2_1,n_a2_2,a2_1_grid,a2_2_grid,n_z,z_grid,pi_z,N_j,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline);
end % doPart(18): multi-period statistics, experienceassete vs brute force


%% One verdict for the whole run
% The bank prints a lot of checks; this reads the diary back and says plainly whether the run
% passed, how many checks it contained, and which parts they came from. See CoreSummary.m.
CoreSummary('./TestOutput/CoreFHorzExpAsseteTestsdiary.txt')

diary off

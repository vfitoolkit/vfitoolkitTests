% Implement lots of tests of the core VFI Toolkit InfHorz commands
% with/without d
% with/without z
% with/without grid interpolation
% with/without low memory (where appropriate; z cases only)
%
% NOT tested here:
%   - divide-and-conquer: not usable for InfHorz (too slow); it is tested in
%     the InfHorz-TPath test bank instead
%   - semiz beyond the value function and agent dist (doPart(9) is so far ValueFnIter, ValueFnFromPolicy and
%     StationaryDist with semiz), and semiz with e


%% Which parts to run
% One entry per part, in the order they appear below. Set an entry to zero to skip that part.
% That is for building and for rerunning: while one tier is being worked on there is no reason to
% rerun the ones that already pass, and a bank that dies partway (out-of-memory, most often) can
% be finished off by running just the parts that never got to run.
% doPart(1): one endogenous state (figs 1-8)
% doPart(2): cross-tests
% doPart(3): two endogenous states (figs 17-18)
% doPart(4): two-endo cross-tests: second state ignored
% doPart(5): two-endo cross-tests: first state ignored
% doPart(6): AutoCorrTransProbs brute force (z-only, e-only, z-and-e, semiz-and-z and semiz-z-and-e; horizons and TransitionProbs vs dense kernels; no figures)
% doPart(7): conditional restrictions in CrossSectionCovarCorr, AllStats and AutoCorrTransProbs, every statistic vs brute force (one and two endogenous states; no figures)
% doPart(8): simoptions.whichcombos (and per-combination whichstats) in AllStats, AggVars, AutoCorrTransProbs and CrossSectionCovarCorr (no figures)
% doPart(9): semiz, one endogenous state (figs 9-12)
% doPart(10): semiz cross-tests (trivial z with semiz; semiz that is really a markov == z; and the same with e)
% doPart(11): semiz with e, one endogenous state (figs 13-16)
% doPart(12): refusal set, experience asset with two standard endogenous states and divide-and-conquer and/or grid interpolation
%
% Skipping a part does NOT renumber the figures. figure_c is a literal in every block, so a given
% Fig number is the same test whatever doPart says, and a png from a previous run is never
% overwritten by a different test.
%
% Parts are independent: the setup, the addpaths and the grid/parameter preambles all sit OUTSIDE
% the if-blocks and so always run, and no part reads another part's output. Any subset can be run,
% in any combination. Anything added to this bank later must keep that true.
doPart=[1,1,1,1,1,1,1,1,1,1,1,1];

%% Diary of the command window output (figures are saved into the same folder as they are created)
if ~exist('./TestOutput','dir')
    mkdir('./TestOutput')
end
if exist('./TestOutput/CoreInfHorzTestsdiary.txt','file')
    delete('./TestOutput/CoreInfHorzTestsdiary.txt') % otherwise diary just appends to the previous run
end
diary ./TestOutput/CoreInfHorzTestsdiary.txt
fprintf('CoreInfHorzTests, run started %s, doPart=[%s] \n',char(datetime('now')),sprintf('%i',doPart))


addpath('../SharedSubcodes/') % CoreSummary, shared by the Core banks
addpath('./CoreInfHorzTests_subcodes/')
addpath('./CoreInfHorzTests_Setup/')
addpath('./CoreInfHorz_ReturnFns/')
addpath('./CoreInfHorzTests_subcodes/CrossTests/')
% Setup so that use the same d,a,z in all the models that use them
CoreInfHorz_setup

%% ===== doPart(1): one endogenous state (figs 1-8) =====
if doPart(1)==1
    fprintf('\n===== doPart(1): one endogenous state (figs 1-8) =====\n')
    %% without d, without z
    figure_c=1;
    output=CoreInfHorz_nod_noz_noe_nosemiz(n_d,n_a,n_a_big,n_z,d_grid,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreInfHorzTests_Fig',num2str(figure_c),'.png'],'Resolution',150)
    % Note: no exogenous shock, so the stationary dist is a single mass point and the distribution statistics are degenerate. 
    % Solver/GI/ValueFnFromPolicy tests are the meaningful ones here.

    %% with d, without z
    figure_c=2;
    output=CoreInfHorz_d_noz_noe_nosemiz(n_d,n_a,n_a_big,n_z,d_grid,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreInfHorzTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

    %% without d, with z
    figure_c=3;
    output=CoreInfHorz_nod_z_noe_nosemiz(n_d,n_a,n_a_big,n_z,d_grid,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreInfHorzTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

    %% with d, with z
    figure_c=4;
    output=CoreInfHorz_d_z_noe_nosemiz(n_d,n_a,n_a_big,n_z,d_grid,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreInfHorzTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

    %% without d, with e (iid), without z
    figure_c=5;
    output=CoreInfHorz_nod_noz_e_nosemiz(n_d,n_a,n_a_big,n_z,d_grid,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreInfHorzTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

    %% with d, with e (iid), without z
    figure_c=6;
    output=CoreInfHorz_d_noz_e_nosemiz(n_d,n_a,n_a_big,n_z,d_grid,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreInfHorzTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

    %% without d, with z, with e (iid)
    figure_c=7;
    output=CoreInfHorz_nod_z_e_nosemiz(n_d,n_a,n_a_big,n_z,d_grid,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreInfHorzTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

    %% with d, with z, with e (iid)
    figure_c=8;
    output=CoreInfHorz_d_z_e_nosemiz(n_d,n_a,n_a_big,n_z,d_grid,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreInfHorzTests_Fig',num2str(figure_c),'.png'],'Resolution',150)
end % doPart(1): one endogenous state (figs 1-8)

%% ===== doPart(2): cross-tests =====
if doPart(2)==1
    fprintf('\n===== doPart(2): cross-tests =====\n')
    %% Cross-tests: run things that should give the same answer, disguised different ways, and check they do
    % A: a single trivial z point (value 1, prob 1) reproduces the noz code path
    % B: an iid disguised as a markov (identical rows) => stationary marginal over z equals that row
    % C: relabelling (permuting) the z states leaves all aggregate statistics unchanged
    output=CoreInfHorz_CrossTests_nod_nosemiz(n_d,n_a,n_a_big,n_z,d_grid,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,vfoptionsbaseline,simoptionsbaseline);

    output=CoreInfHorz_CrossTests_d_nosemiz(n_d,n_a,n_a_big,n_z,d_grid,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,vfoptionsbaseline,simoptionsbaseline);

    %% Cross-tests for the iid e models
    % D: an iid e, disguised as a markov z with identical rows, gives the same answer (no z)
    % E: a single trivial e point (value 1, prob 1) reproduces the noe code path (no z)
    % F: relabelling (permuting) the e states leaves all aggregate statistics unchanged (no z)
    % G: with both z and e, (z,e) disguised as a two-dimensional markov z gives the same answer
    output=CoreInfHorz_CrossTests_nod_nosemiz_e(n_d,n_a,n_a_big,n_z,d_grid,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,vfoptionsbaseline,simoptionsbaseline);

    output=CoreInfHorz_CrossTests_d_nosemiz_e(n_d,n_a,n_a_big,n_z,d_grid,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,vfoptionsbaseline,simoptionsbaseline);
end % doPart(2): cross-tests

%% Two endogenous states (mirror figs 3 & 4, but with a second endogenous state)
% Model: fig 17 simplified Kitao (2008), no taxes -- assets + occupation (worker/entrepreneur).
% fig 18 adds Bruggemann (2021) endogenous labor supply as the decision variable d.

%% ===== doPart(3): two endogenous states (figs 17-18) =====
if doPart(3)==1
    fprintf('\n===== doPart(3): two endogenous states (figs 17-18) =====\n')
    %% without d, with z, two endogenous states
    figure_c=17;
    output=CoreInfHorz_nod_z_noe_nosemiz_with2A(Params,DiscountFactorParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreInfHorzTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

    %% with d (endogenous labor), with z, two endogenous states
    figure_c=18;
    output=CoreInfHorz_d_z_noe_nosemiz_with2A(Params,DiscountFactorParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreInfHorzTests_Fig',num2str(figure_c),'.png'],'Resolution',150)
end % doPart(3): two endogenous states (figs 17-18)

%% ===== doPart(4): two-endo cross-tests: second state ignored =====
if doPart(4)==1
    fprintf('\n===== doPart(4): two-endo cross-tests: second state ignored =====\n')
    %% Cross-tests for two endogenous states: make the second endogenous state do nothing (the return fn
    % ignores it), so the model is the same as the one endogenous state model, and check we get the same
    % V, policy, stationary dist and stats. Done both without and with the grid interpolation layer,
    % so this checks the 2A code paths (incl. GI2A) against the one endogenous state code paths.
    output=CoreInfHorz_CrossTests_nod_nosemiz_2Aignored(n_d,n_a,n_a_big,n_z,d_grid,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,vfoptionsbaseline,simoptionsbaseline);

    output=CoreInfHorz_CrossTests_d_nosemiz_2Aignored(n_d,n_a,n_a_big,n_z,d_grid,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,vfoptionsbaseline,simoptionsbaseline);
end % doPart(4): two-endo cross-tests: second state ignored

%% ===== doPart(5): two-endo cross-tests: first state ignored =====
if doPart(5)==1
    fprintf('\n===== doPart(5): two-endo cross-tests: first state ignored =====\n')
    %% Same again, but now it is the FIRST endogenous state that is ignored (and the second is the actual asset)
    % Only done without the grid interpolation layer, as GI interpolates the first endogenous state,
    % which here is the ignored dummy, so a GI version would not test anything meaningful.
    output=CoreInfHorz_CrossTests_nod_nosemiz_1Aignored(n_d,n_a,n_a_big,n_z,d_grid,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,vfoptionsbaseline,simoptionsbaseline);

    output=CoreInfHorz_CrossTests_d_nosemiz_1Aignored(n_d,n_a,n_a_big,n_z,d_grid,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,vfoptionsbaseline,simoptionsbaseline);
end % doPart(5): two-endo cross-tests: first state ignored

%% ===== doPart(6): AutoCorrTransProbs brute force =====
if doPart(6)==1
    fprintf('\n===== doPart(6): AutoCorrTransProbs brute force =====\n')
    %% EvalFnOnAgentDist_AutoCorrTransProbs_InfHorz (which pushes the measures with the Tan two-step and never forms the
    % transition matrix) against dense per-model kernels built here from Policy and pi_z/pi_e: Mean, StdDeviation,
    % AutoCovariance/AutoCorrelation at horizons 1,2,3,5 (the tperiodsK fields) and TransitionProbs (unique values and
    % quintiles) at the same horizons, on z-only, e-only and z-and-e models, with and without the grid interpolation
    % layer, and on semiz-and-z and semiz-z-and-e models with and without it
    output=CoreInfHorz_AutoCorrBruteForce(n_a,n_z,n_e,a_grid,z_grid,pi_z,e_grid,pi_e,Params,DiscountFactorParamNames,n_d2_semiz,d2_grid_semiz,vfoptionsbaseline,simoptionsbaseline);
end % doPart(6): AutoCorrTransProbs brute force

%% ===== doPart(7): conditional restrictions =====
if doPart(7)==1
    fprintf('\n===== doPart(7): conditional restrictions =====\n')
    %% EvalFnOnAgentDist_CrossSectionCovarCorr_InfHorz and EvalFnOnAgentDist_AutoCorrTransProbs_InfHorz (restrictions new 2026-10-07) and EvalFnOnAgentDist_AllStats_InfHorz with
    % simoptions.conditionalrestrictions, on a model with d and z and on the two-endogenous-state model of fig 11: every restricted
    % statistic and RestrictedSampleMass vs a brute force from ValuesOnGrid and the agent distribution; the cross-section command vs
    % AllStats; the always page equals the unrestricted output; a zero-mass restriction is NaN
    output=CoreInfHorz_CondlRest(n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames);
end % doPart(7): conditional restrictions

%% ===== doPart(8): whichcombos =====
if doPart(8)==1
    fprintf('\n===== doPart(8): whichcombos =====\n')
    %% simoptions.whichcombos (new 2026-10-07) in EvalFnOnAgentDist_AllStats_InfHorz (with per-combination whichstats),
    % EvalFnOnAgentDist_AggVars_InfHorz, EvalFnOnAgentDist_AutoCorrTransProbs_InfHorz and EvalFnOnAgentDist_CrossSectionCovarCorr_InfHorz,
    % on the model with d and z: a selective run vs the full run leaf by leaf (selected leaves equal, unselected NaN or absent),
    % broadcast inputs vs their expansions, invalid inputs error. The InfHorz counterpart of CoreFHorzTests part 13.
    output=CoreInfHorz_WhichCombos(n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames);
end % doPart(8): whichcombos

%% ===== doPart(9): semiz (figs 9-12) =====
if doPart(9)==1
    fprintf('\n===== doPart(9): semiz (figs 9-12) =====\n')
    %% The semiz tiers mirror the z tiers, with a semi-exogenous state semiz whose transitions depend on the decision
    % variable d2 (binary search effort), and with or without a d1 (labor supply). Everything, including the grid
    % interpolation layer. (Figs 13-16 are the semiz with e tiers, doPart(11).)

    %% without d1, without z, with semiz
    figure_c=9;
    output=CoreInfHorz_nod1_noz_noe_semiz(n_d2_semiz,n_a,n_a_big,n_z,d2_grid_semiz,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreInfHorzTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

    %% with d1, without z, with semiz
    figure_c=10;
    output=CoreInfHorz_d1_noz_noe_semiz(n_d_semiz,n_a,n_a_big,n_z,d_grid_semiz,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreInfHorzTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

    %% without d1, with z, with semiz
    figure_c=11;
    output=CoreInfHorz_nod1_z_noe_semiz(n_d2_semiz,n_a,n_a_big,n_z,d2_grid_semiz,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreInfHorzTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

    %% with d1, with z, with semiz
    figure_c=12;
    output=CoreInfHorz_d1_z_noe_semiz(n_d_semiz,n_a,n_a_big,n_z,d_grid_semiz,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreInfHorzTests_Fig',num2str(figure_c),'.png'],'Resolution',150)
end % doPart(9): semiz (figs 9-12)

%% ===== doPart(10): semiz cross-tests =====
if doPart(10)==1
    fprintf('\n===== doPart(10): semiz cross-tests =====\n')
    %% Cross-tests: run things that should give the same answer, disguised different ways, and check they do
    % trivial z with semiz: a single trivial z point (value 1, prob 1) with semiz reproduces the noz with semiz code path
    % semiz as z: a semiz whose transitions do not depend on d2 (so really just a markov) gives the same answer as when it
    %   is declared as a markov z, both alone and together with a z (as a two-dimensional markov z)
    % with e: a markov z that is an iid in disguise == the e (with semiz); the z-and-e code with a trivial z or a trivial e;
    %   and the semiz-as-z tests again with the grid interpolation layer, with an iid e, and with both
    output=CoreInfHorz_CrossTests_nod1_semiz(n_d2_semiz,n_a,n_a_big,n_z,d2_grid_semiz,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,vfoptionsbaseline,simoptionsbaseline);
    output=CoreInfHorz_CrossTests_d1_semiz(n_d_semiz,n_a,n_a_big,n_z,d_grid_semiz,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,vfoptionsbaseline,simoptionsbaseline);

    output=CoreInfHorz_CrossTests2_nod1_semiz(n_d2_semiz,n_a,n_a_big,n_z,d2_grid_semiz,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,vfoptionsbaseline,simoptionsbaseline);
    output=CoreInfHorz_CrossTests2_d1_semiz(n_d_semiz,n_a,n_a_big,n_z,d_grid_semiz,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,vfoptionsbaseline,simoptionsbaseline);
end % doPart(10): semiz cross-tests

%% ===== doPart(11): semiz with e (figs 13-16) =====
if doPart(11)==1
    fprintf('\n===== doPart(11): semiz with e (figs 13-16) =====\n')
    %% The semiz tiers of figs 9-12, with an iid e as well. Everything, including the grid interpolation layer.

    %% without d1, without z, with e, with semiz
    figure_c=13;
    output=CoreInfHorz_nod1_noz_e_semiz(n_d2_semiz,n_a,n_a_big,n_z,d2_grid_semiz,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreInfHorzTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

    %% with d1, without z, with e, with semiz
    figure_c=14;
    output=CoreInfHorz_d1_noz_e_semiz(n_d_semiz,n_a,n_a_big,n_z,d_grid_semiz,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreInfHorzTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

    %% without d1, with z, with e, with semiz
    figure_c=15;
    output=CoreInfHorz_nod1_z_e_semiz(n_d2_semiz,n_a,n_a_big,n_z,d2_grid_semiz,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreInfHorzTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

    %% with d1, with z, with e, with semiz
    figure_c=16;
    output=CoreInfHorz_d1_z_e_semiz(n_d_semiz,n_a,n_a_big,n_z,d_grid_semiz,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['./TestOutput/CoreInfHorzTests_Fig',num2str(figure_c),'.png'],'Resolution',150)
end % doPart(11): semiz with e (figs 13-16)

%% ===== doPart(12): refusal set, experience asset with two standard endogenous states and DC and/or GI =====
if doPart(12)==1
    fprintf('\n===== doPart(12): refusal set, experience asset with two standard endogenous states and DC and/or GI =====\n')
    output=CoreInfHorz_ExpAsset_Refusal_with2A1(n_z,z_grid,pi_z,Params,DiscountFactorParamNames);
end % doPart(12): refusal set, experience asset with two standard endogenous states and DC and/or GI

%% Done!

%% One verdict for the whole run
% The bank prints a lot of checks; this reads the diary back and says plainly whether the run
% passed, how many checks it contained, and which parts they came from. See CoreSummary.m.
CoreSummary('./TestOutput/CoreInfHorzTestsdiary.txt')

diary off

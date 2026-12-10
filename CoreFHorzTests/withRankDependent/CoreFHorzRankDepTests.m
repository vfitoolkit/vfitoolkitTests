% Implement lots of tests of the core VFI Toolkit FHorz commands, under RANK-DEPENDENT EXPECTED UTILITY
% (vfoptions.exoticpreferences='RankDependentEUtility': the expectation of next period value uses
% decision weights, from the probability weighting function vfoptions.probweightingFn, instead of
% probabilities; see Appendix B.5.2 of Intro to Life-Cycle Models)
% with/without d
% with z and/or e (rank-dependent utility with no shocks is deliberately an error, so no noz+noe)
% with/without divide-and-conquer
% with/without grid interpolation
% with/without low memory (where appropriate; the z&e models also get lowmemory=2)
%
% This is the RankDependentEUtility mirror of CoreFHorzAmbiguityTests.m. With an iid e the next
% period outcomes are the joint (zprime,eprime), ranked jointly. Only one endogenous state for now
% (with2A is refused, and that refusal is checked). As with the other exotic preferences, only V and
% Policy are checked (plus the with/without grid interpolation moments, and ValueFnFromPolicy):
% everything downstream of Policy is standard code, and the agent distribution uses the objective
% pi_z/pi_e.
%
% What is specific to rank-dependent utility (see the subcodes):
% - every model subcode: w(p)=p reproduces expected utility (all four methods), and the pessimistic
%   w(p)=p^2 lowers V (weakly everywhere, strictly somewhere; the discriminator that shows the
%   rank-dependent code ran at all).
% - RDEUFHorz_SpecialTests: when V is monotone in the shock the ranking is known, and rank-dependent
%   utility equals expected utility under distorted probabilities built by hand; the same with
%   zero probabilities and -Inf; ties (a duplicated z gridpoint); and the refusals, as a set.

%% Which parts to run
% One entry per part, in the order they appear below. Set an entry to zero to skip that part.
% doPart(1): figs 1-6
% doPart(2): rank-dependent specific tests
%
% Skipping a part does NOT renumber the figures. figure_c is a literal in every block, so a given
% Fig number is the same test whatever doPart says.
%
% Parts are independent: the setup, the addpaths and the grid/parameter preambles all sit OUTSIDE
% the if-blocks and so always run, and no part reads another part's output. Any subset can be run,
% in any combination. Anything added to this bank later must keep that true.
doPart=[1,1];

%% Diary of the command window output (figures are saved into the same folder as they are created)
if ~exist('../TestOutput','dir')
    mkdir('../TestOutput')
end
if exist('../TestOutput/CoreFHorzRankDepTestsdiary.txt','file')
    delete('../TestOutput/CoreFHorzRankDepTestsdiary.txt') % otherwise diary just appends to the previous run
end
diary ../TestOutput/CoreFHorzRankDepTestsdiary.txt
fprintf('CoreFHorzRankDepTests, run started %s, doPart=[%s] \n',char(datetime('now')),sprintf('%i',doPart))

addpath('../../SharedSubcodes/') % CoreSummary, shared by the Core banks
addpath('../CoreFHorzTests_Setup/')
addpath('../CoreFHorz_ReturnFns/')
addpath('../CoreFHorz_ReturnFns/With2A_ReturnFns/') % only for the two-endogenous-states refusal
addpath('../CoreFHorz_ReturnFns/Semiz_ReturnFns/') % only for the semi-exogenous states refusal

addpath('./withRankDependent_subcodes/')

% Setup so that use the same d,a,z,e,semiz in all the models that use them
CoreFHorz_setup

%% Rank-Dependent Expected Utility: the probability weighting function
% Tversky and Kahneman (1992), with their estimate of the parameter. Its first input is the
% probability, and the remaining inputs are parameter names.
vfoptionsbaseline.probweightingFn=@(p,pw_gamma) (p.^pw_gamma)./((p.^pw_gamma+(1-p).^pw_gamma).^(1./pw_gamma));
Params.pw_gamma=0.61;

% vfoptions.exoticpreferences='RankDependentEUtility' is set inside each subcode

%% ===== doPart(1): figs 1-6 =====
if doPart(1)==1
    fprintf('\n===== doPart(1): figs 1-6 =====\n')
    %% without d, with z, without e
    figure_c=1;
    output=RDEUFHorz_nod_z_noe_nosemiz(n_d,n_a,n_a_big,n_z,N_j,d_grid,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['../TestOutput/CoreFHorzRankDepTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

    %% with d, with z, without e
    figure_c=2;
    output=RDEUFHorz_d_z_noe_nosemiz(n_d,n_a,n_a_big,n_z,N_j,d_grid,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['../TestOutput/CoreFHorzRankDepTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

    %% without d, without z, with e
    figure_c=3;
    output=RDEUFHorz_nod_noz_e_nosemiz(n_d,n_a,n_a_big,n_z,N_j,d_grid,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['../TestOutput/CoreFHorzRankDepTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

    %% with d, without z, with e
    figure_c=4;
    output=RDEUFHorz_d_noz_e_nosemiz(n_d,n_a,n_a_big,n_z,N_j,d_grid,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['../TestOutput/CoreFHorzRankDepTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

    %% without d, with z, with e
    figure_c=5;
    output=RDEUFHorz_nod_z_e_nosemiz(n_d,n_a,n_a_big,n_z,N_j,d_grid,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['../TestOutput/CoreFHorzRankDepTests_Fig',num2str(figure_c),'.png'],'Resolution',150)

    %% with d, with z, with e
    figure_c=6;
    output=RDEUFHorz_d_z_e_nosemiz(n_d,n_a,n_a_big,n_z,N_j,d_grid,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c);
    exportgraphics(figure(figure_c),['../TestOutput/CoreFHorzRankDepTests_Fig',num2str(figure_c),'.png'],'Resolution',150)
end % doPart(1): figs 1-6

%% ===== doPart(2): rank-dependent specific tests =====
if doPart(2)==1
    fprintf('\n===== doPart(2): rank-dependent specific tests =====\n')
    output=RDEUFHorz_SpecialTests(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,vfoptionsbaseline,n_d2_semiz,d2_grid_semiz);
end % doPart(2): rank-dependent specific tests

%% Done
%% One verdict for the whole run
% The bank prints a lot of checks; this reads the diary back and says plainly whether the run
% passed, how many checks it contained, and which parts they came from. See CoreSummary.m.
CoreSummary('../TestOutput/CoreFHorzRankDepTestsdiary.txt')

diary off

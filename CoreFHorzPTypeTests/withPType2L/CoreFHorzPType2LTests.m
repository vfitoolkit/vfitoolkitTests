% Tests of the two-layer permanent type (PType2L) FHorz commands.
%
% The model is a small version of Intro to Life-Cycle Models Model 25: the top layer is named
% {'patient','impatient'} (the discount factor beta depends on it), the bottom layer is three ability
% types (alpha_i, which depends on both layers), and the distribution over the bottom layer depends
% on the top layer. The two top types also have different age weights (mewj), so their mass in a
% given age group differs.
%
% Every check compares PType2L against independent one-layer PType models of the same thing:
% - the population: a one-layer PType model with the six (top,bottom) types listed explicitly
%   (Names_i={'patient_a1',...}, weights betadist*alphadist);
% - conditional on a top type: a one-layer PType model of that top type alone, with its three
%   bottom types (weights alphadist of that top type).
% The one-layer commands share no statistics code with the PType2L stats commands (since 2026-12-10
% the PType2L AllStats and LifeCycleProfiles do everything themselves), so these are independent oracles.
%
% See PType2L_Stats_proposal.md in the toolkit root for what the PType2L stats commands report.
%
% No figures are drawn, so only the diary is saved (into the parent bank's TestOutput).

%% Which parts to run
% One entry per part, in the order they appear below. Set an entry to zero to skip that part.
% doPart(1): V, Policy, StationaryDist and every statistic at the three levels (population, top type,
%            (top,bottom) type) vs the one-layer oracles: AggVars, AllStats, LifeCycleProfiles (default
%            and coarse age groupings), unrestricted and with a conditional restriction
% doPart(2): options: groupptypesforstats=0, grouptopptypesforstats=0, a whichstats subset, ptypestorecpu=1,
%            a function defined for one top type only, and the refusals (as a set)
%
% Parts are independent: the setup, the addpaths and the parameter preambles all sit OUTSIDE the
% if-blocks and so always run, and no part reads another part's output. Any subset can be run, in
% any combination. Anything added to this bank later must keep that true.
doPart=[1,1];

%% Diary of the command window output
if ~exist('../TestOutput','dir')
    mkdir('../TestOutput')
end
if exist('../TestOutput/CoreFHorzPType2LTestsdiary.txt','file')
    delete('../TestOutput/CoreFHorzPType2LTestsdiary.txt') % otherwise diary just appends to the previous run
end
diary ../TestOutput/CoreFHorzPType2LTestsdiary.txt
fprintf('CoreFHorzPType2LTests, run started %s, doPart=[%s] \n',char(datetime('now')),sprintf('%i',doPart))

addpath('../../SharedSubcodes/') % CoreSummary, shared by the Core banks
addpath('../../CoreFHorzTests/CoreFHorzTests_Setup/')
addpath('../../CoreFHorzTests/CoreFHorz_ReturnFns/')

addpath('./withPType2L_subcodes/')

% Setup so that use the same a, z grids and Params as the other Core FHorz banks
CoreFHorz_setup

%% The two-layer model (as Intro to Life-Cycle Models Model 25, smaller)
Names_i={'patient','impatient'}; % top layer
N_i=3; % bottom layer
% Discount factor depends on the top layer
Params.beta=struct();
Params.beta.patient=0.96;
Params.beta.impatient=0.90;
% Ability depends on both layers: a structure keyed by the top names, whose entries are vectors over the bottom layer
Params.alpha_i=struct();
Params.alpha_i.patient=[0.7,1,1.4];
Params.alpha_i.impatient=[0.6,0.9,1.2];
% Weights: of the top types, and of the bottom types within each top type
Params.betadist=[0.6,0.4];
TopPTypeDistParamNames={'betadist'};
Params.alphadist=struct();
Params.alphadist.patient=[0.2,0.5,0.3];
Params.alphadist.impatient=[0.5,0.3,0.2];
PTypeDistParamNames={'alphadist'};
% Age weights differ by top type (so the mass of a top type in an age group differs from betadist)
Params.mewj=struct();
Params.mewj.patient=ones(1,N_j)/N_j;
Params.mewj.impatient=linspace(2,1,N_j)/sum(linspace(2,1,N_j));
AgeWeightParamNames={'mewj'};

%% ===== doPart(1): three levels vs the one-layer oracles =====
if doPart(1)==1
    fprintf('\n===== doPart(1): three levels vs the one-layer oracles =====\n')
    %% 1. V, Policy and StationaryDist of PType2L equal the six-type one-layer model, type by type; AggVars, AllStats and
    % LifeCycleProfiles (default and coarse age groupings) equal the six-type model (population) and the one-top-type models
    % (top type, and (top,bottom) type), every statistic, unrestricted and with a conditional restriction
    output=CoreFHorzPType2L_ThreeLevels(n_a,n_z,N_j,a_grid,z_grid,pi_z,Params,Names_i,N_i,TopPTypeDistParamNames,PTypeDistParamNames,AgeWeightParamNames);
end % doPart(1): three levels vs the one-layer oracles

%% ===== doPart(2): options and refusals =====
if doPart(2)==1
    fprintf('\n===== doPart(2): options and refusals =====\n')
    %% 2. groupptypesforstats=0 and grouptopptypesforstats=0 (each level on its own), a whichstats subset vs the six-type model,
    % ptypestorecpu=1 vs the default, a function defined for one top type only, and the refused options (as a set)
    output=CoreFHorzPType2L_Options(n_a,n_z,N_j,a_grid,z_grid,pi_z,Params,Names_i,N_i,TopPTypeDistParamNames,PTypeDistParamNames,AgeWeightParamNames);
end % doPart(2): options and refusals

%% One verdict for the whole run
CoreSummary('../TestOutput/CoreFHorzPType2LTestsdiary.txt')

diary off

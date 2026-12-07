% Tests for the general-eqm calibration commands: CalibrateOLGModel (FHorz) and CalibrateBIHAModel (InfHorz), each in its two modes,
% caliboptions.jointoptimization=1 (the GE prices calibrated alongside the parameters, the GE conditions part of the objective) and =0
% (nested: every objective evaluation solves the general eqm with HeteroAgentStationaryEqm and evaluates the targets there).
%
% The model is the CoreStationaryGeneralEqm model (Aiyagari-style, endogenous labour, a government; GE prices r, Tr, tau_c solving
% CapitalMarket, GovBudget, ConsTax; ReturnFns from CoreStationaryGeneralEqm/CoreStationaryGeneralEqm_ReturnFns) on smaller grids. The
% calibrated parameters are beta (identified by aggregate capital) and varphi (by mean hours). Targets are generated from the model at
% the truth and its general eqm, so the truth is known. Where a calibration has to solve many general eqms (nested round trips), a
% one-price version of the model is used: tau=G=Tr=tau_c=0, so only r and CapitalMarket remain.
%
% Checks are identities ("this should be zero") wherever two routes compute the same object: the objective's moment vector against one
% built by hand from full AllStats/LifeCycleProfiles/AutoCorrTransProbs/CrossSectionCovarCorr runs; its GE conditions against
% HeteroAgentStationaryEqm with maxiter=0 at the same prices; the objective forms against their formulas; joint against nested at the
% same prices. Comparisons with an equilibrium, which is only as exact as its tolerance, are "should be near zero", and optimiser
% recoveries from a wrong start are "close to zero".
%
% What the bank pins, 2026-10-07 (all found by reading, fixed in the same change, none seen failing on a GPU run first):
%   both  - target setup was the legacy 3-input SetupTargetMoments call: no whichcombos, and (OLG) none of the AutoCorrTransProbs,
%           CrossSectionCovarCorr and AgeConditionalCrossSectionCovarCorr targets that CalibrateLifeCycleModel has
%         - caliboptions.logmoments: by name read AgeConditionalStats from the AllStats names; the per-name vector form used undefined
%           sizes with an off-by-one (BIHA: referred to acsmomentnames, which InfHorz does not have)
%         - nested mode handed HeteroAgentStationaryEqm a heteroagentoptions whose GE-price constraints had already been turned from
%           names into 0/1 vectors (and the internal grids/options); it now gets the user's own
%         - joint mode: V was only kept for caliboptions.CustomModelStats, so heteroagentoptions.CustomModelStats alone crashed
%         - nested mode did not return the GE prices; both modes now put them in CalibParams, and calibsummary has currentmomentvec,
%           targetmomentvec, logmoments and GeneralEqmConditions
%         - the scalar objective divided the targets part by the number of parameters INCLUDING the GE prices in joint mode; both modes
%           now divide by the number of calibrated (non-GE) parameters
%         - the verbose print of the joint objective had three placeholders and two arguments, and printed the residual VECTORS under
%           lsqnonlin (dozens of lines); the penalty message tested a vector. Print-only (also fixed in the two PType joint and the two
%           PType nested objectives)
%   OLG   - omitcalibparam: a row omit mask was never transposed; heteroagentoptions.multiGEweights as a column made a matrix
%   BIHA  - the nested objective used undefined Params and z_grid and the cell of GE eqns where the structure is needed: it could
%           never have run; CustomModelStats was handed the internal vfoptions/simoptions (alreadygridvals=1); a two-name
%           CrossSectionCovarCorr target read three names
%   both  - joint mode joined the GE prices' constraint flags onto the calibrated parameters' but not their per-parameter softplus
%           flags, so a constrainpositive GE price indexed past the end; joined now, so each GE price also keeps
%           heteroagentoptions.constrainpositivemethod
%   Added the same day (user decisions):
%   both  - under lsqnonlin the residual vector weighted the GE conditions by relativeGEweight and multiGEweights, so its sum of squares
%           weighted them by their SQUARES, and the targets part was not divided as in the scalar form; now the vector carries the
%           square roots, and its sum of squares is exactly the scalar objective (also in the two PType joint objectives)
%   all calibration drivers (LifeCycle, InfHorzAgent, OLG, BIHA, each with PType) - MethodOfMoments under lsqnonlin handed the
%           objective the ELEMENTWISE sqrt of the weighting matrix, right only for a diagonal one; now chol(W,'upper'), as the
%           estimation commands do (parts 2 and 8 check the reported lsqnonlin objective against the formula at the solution)
%   HeteroAgentStationaryEqm_InfHorz handed heteroagentoptions.CustomModelStats its internal vfoptions/simoptions (alreadygridvals=1);
%           now the user's own, as FHorz does (parts 5 and 11, nested)
%   the PType drivers had the same missing concatenation of the softplus flags (not exercised here until the PType parts are added)
%   2026-10-13: CalibrateBIHAModel ported to the rewritten SetupTargetMoments_InfHorz (CalibInfHorzTests, 461873b2): caliboptions.whichcombos
%           (default 1) with its selectors, restricted AutoCorr/CrossSec targets, _horizonK horizons, and an omit mask of any length (was 1-by-1);
%           its objectives take CalibrateInfHorzAgentModel_objectivefn's stats and moment-vector blocks. Part 7 checks whichcombos 1 vs 0.
%
%   2026-10-29: the PType versions, parts 12-21 (parts 1-11 with N_i=2 permanent types). CalibrateOLGModel_PType and
%           CalibrateBIHAModel_PType (with their four objectives) rewritten onto the target and stats machinery of
%           CalibrateLifeCycleModel_PType / CalibrateInfHorzAgentModel_PType and the general eqm structure of CalibrateOLGModel /
%           CalibrateBIHAModel. What the PType parts pin (found by reading, fixed in the same change, none seen failing on a GPU run first):
%         - nested mode could never run: the inner GE solve used variables that do not exist in the objective (OLG: Params, pi_z,
%           z_grid, AgeWeightsParamNames; BIHA: Params, z_grid)
%         - joint mode put the GE price names at CalibParamNames{nCalibParams+pp}, counting (parameter, ptype) blocks instead of names:
%           with a per-type parameter, gaps in the names
%         - the scalar objective divided by length(CalibParamNames), the GE prices included; now by the number of calibrated names (a
%           per-type parameter counts once), as the non-PType commands do
%         - the type masses (PTypeDistParamNames) calibrated directly were split into one scalar per type (taken for a per-type matrix)
%         - no whichcombos, no AutoCorrTransProbs/cross-section targets (OLG), calibsummary without the moment vectors and GE conditions,
%           nested GE prices not returned in CalibParams; logmoments by name read the wrong kind's names (as in the non-PType ones)
%         - a row omit mask was never transposed (OLG); a per-type (struct) ExogShockFn crashed the shock-dependence detection;
%           calibrateshocks=1 left the shock grids undefined (OLG) or empty (BIHA); CalibParams undefined when the first calibrated
%           parameter is a per-type matrix
%
%   2026-11-01: general eqm conditions by ptype (heteroagentoptions.GEptype, and intermediateEqnsptype) in the PType calibrations,
%           parts 22-23: before, the joint objective ignored GEptype and a GE price given per ptype crashed it; now joint evaluates the
%           conditions by ptype as HeteroAgentStationaryEqm does ('_name' AggVars and parameters) and calibrates a per-ptype GE price as one
%           parameter per ptype; nested returns a per-ptype GE price in the form it was given
%
%   2026-12-07: several stationary general equilibria at once (caliboptions.multieqm in CalibrateOLGModel_PType, with the new objectives
%           CalibrateOLGModel_PType_MultiEqm_Joint_objectivefn and _Nested_objectivefn), parts 24-27, on the FHorz PType model with a
%           second equilibrium (tau 0.25, the sigma_z=0.05 shock): exact identities against the one-equilibrium objectives, references
%           between equilibria (<AggVarName>_eqm<j>), round trips, and the refusals. Motivation: Heathcote, Storesletten & Violante
%           (2010) calibrate the parameters common to two steady states to sample-period averages.
%
% Not covered yet: jequaloneDist as a function in the PType parts (StationaryDist_Case1_FHorz_PType, which the calibration objectives use, does
% not take one); the full InfHorz target battery (quantiles, restricted AutoCorr/CrossSec, horizons) is CalibInfHorzTests' job and is not
% repeated here; CMA-ES (fminalgo=4).
%
% No figures are drawn anywhere in this bank, so only the diary is saved.

%% Which parts to run
% One entry per part, in the order they appear below. Set an entry to zero to skip that part.
% doPart(1):  FHorz (OLG): the objective's moment vector and GE conditions vs hand-built (joint), whichcombos 1 and 0; window targets of every kind, joint and nested
% doPart(2):  FHorz (OLG): objective forms vs their formulas, joint and nested scaling, multiGEweights as row/column, logmoments plumbing, verbose prints
% doPart(3):  FHorz (OLG): joint vs nested at the same prices; the inner GE solve; constraints reach the inner solver; GE prices in CalibParams
% doPart(4):  FHorz (OLG): round trips, joint (three prices) and nested (one price), lsqnonlin and fminsearch, constraints, omitcalibparam
% doPart(5):  FHorz (OLG): ExogShockFn with a calibrated parameter, CustomModelStats (caliboptions, both usergrids; heteroagentoptions), intermediateEqns, jequaloneDist as a function
% doPart(6):  FHorz (OLG): runtime of one objective evaluation: joint whichcombos=1 vs =0, nested (informational)
% doPart(7):  InfHorz (BIHA): the objective's moment vector and GE conditions vs hand-built (joint)
% doPart(8):  InfHorz (BIHA): objective forms, joint and nested scaling, multiGEweights as row/column, logmoments plumbing, verbose prints
% doPart(9):  InfHorz (BIHA): joint vs nested at the same prices; the inner GE solve; constraints reach the inner solver; GE prices in CalibParams
% doPart(10): InfHorz (BIHA): round trips, joint (three prices) and nested (one price), lsqnonlin and fminsearch, constraints
% doPart(11): InfHorz (BIHA): ExogShockFn with a calibrated parameter, CustomModelStats (caliboptions, both usergrids; heteroagentoptions), intermediateEqns
% doPart(12): FHorz PType (OLG): the objective's moment vector and GE conditions vs hand-built (grouped, per type, restricted per type), whichcombos 1 and 0
% doPart(13): FHorz PType (OLG): objective forms with a per-type calibrated parameter (divisor = number of names), multiGEweights, logmoments by per-type name, verbose
% doPart(14): FHorz PType (OLG): joint vs nested; the inner GE solve; constraints reach the inner solver; GE prices in CalibParams; the type masses calibrated directly
% doPart(15): FHorz PType (OLG): round trips (one price): varphi per type as a matrix, joint and nested; the type masses through ParametrizeParamsFn; omitcalibparam
% doPart(16): FHorz PType (OLG): ExogShockFn (shared and per type), CustomModelStats (caliboptions, both usergrids; heteroagentoptions), intermediateEqns
% doPart(17): InfHorz PType (BIHA): the objective's moment vector and GE conditions vs hand-built (grouped, per type, restricted per type), whichcombos 1 and 0
% doPart(18): InfHorz PType (BIHA): objective forms with a per-type calibrated parameter, multiGEweights, logmoments by per-type name, verbose
% doPart(19): InfHorz PType (BIHA): joint vs nested; the inner GE solve; constraints reach the inner solver; GE prices in CalibParams; the type masses calibrated directly
% doPart(20): InfHorz PType (BIHA): round trips (one price): varphi per type as a matrix, joint and nested; the type masses through ParametrizeParamsFn
% doPart(21): InfHorz PType (BIHA): ExogShockFn (shared and per type), CustomModelStats (caliboptions, both usergrids; heteroagentoptions), intermediateEqns
% doPart(22): FHorz PType (OLG): general eqm conditions by ptype (GEptype) with Tr per ptype: identical-types equivalence, vs HeteroAgentStationaryEqm with GEptype, per-type intermediateEqn, nested, joint round trip, Tr as a vector, multiGEweights expansion
% doPart(23): InfHorz PType (BIHA): the same
% doPart(24): FHorz PType (OLG) multieqm: the multi-equilibrium objectives vs the one-equilibrium ones, exactly: Neqm=1 (joint, all three
%             output forms; nested), two identical equilibria, two different equilibria with weights 0.3/0.7 (joint, nested), the scalar objective's formula
% doPart(25): FHorz PType (OLG) multieqm: references between equilibria, <AggVarName>_eqm<j>: joint (every equilibrium's conditions read
%             both equilibria's K), nested (equilibrium 2's general eqm uses equilibrium 1's K, vs a hand-built two-step solve), and an
%             unsolved reference with no value errors
% doPart(26): FHorz PType (OLG) multieqm: round trips (beta, varphi recovered from targets averaged over two equilibria), joint and
%             nested, joint vs nested, CalibParams.eqm{k} and calibsummary.eqm{k}; Neqm=1 gives exactly the command without multieqm
% doPart(27): FHorz PType (OLG) multieqm: the refusals, as a set (and a valid two-equilibrium baseline runs)
%
% Parts are independent: the setup, the addpaths and the model preamble all sit OUTSIDE the if-blocks and so always run, and no
% part reads another part's output. Any subset can be run, in any combination. Anything added to this bank later must keep that true.
doPart=[1,1,1,1,1,1,1,1,1,1,1, 1,1,1,1,1, 1,1,1,1,1, 1,1, 1,1,1,1];

%% Diary of the command window output
if ~exist('./TestOutput','dir')
    mkdir('./TestOutput')
end
if exist('./TestOutput/CalibStationaryGeneralEqmTestsdiary.txt','file')
    delete('./TestOutput/CalibStationaryGeneralEqmTestsdiary.txt') % otherwise diary just appends to the previous run
end
diary ./TestOutput/CalibStationaryGeneralEqmTestsdiary.txt
fprintf('CalibStationaryGeneralEqmTests, run started %s, doPart=[%s] \n',char(datetime('now')),sprintf('%i',doPart))

addpath('../../SharedSubcodes/') % CoreSummary, shared by the Core banks
addpath('./CalibStationaryGeneralEqmTests_subcodes/')
addpath('../../CoreStationaryGeneralEqm/CoreStationaryGeneralEqm_ReturnFns/') % the return functions are shared with CoreStationaryGeneralEqm

%% The model: the CoreStationaryGeneralEqm model on smaller grids
n_d=11;    % hours of labor
n_a=201;   % assets
n_z=5;     % productivity shock
[z_grid,pi_z]=discretizeAR1_FarmerToda(0,0.9,0.03,n_z);
z_grid=exp(z_grid);
pi_z_stat=pi_z^1000; pi_z_stat=pi_z_stat(1,:)';
z_grid=z_grid./sum(z_grid.*pi_z_stat); % (the ExogShockFn of parts 5 and 11 does the same normalisation)
d_grid=linspace(0,1,n_d)';
a_grid=30*(linspace(0,1,n_a).^3)';

Params.beta=0.96; % discount factor (calibrated)
DiscountFactorParamNames={'beta'};
Params.sigma=2;   % CRRA on consumption
Params.eta=2;     % curvature of disutility of labor (Frisch=1/eta)
Params.varphi=1;  % weight on disutility of labor (calibrated)
Params.alpha=0.36; % capital share
Params.delta=0.05; % depreciation
Params.A=1;        % TFP
Params.tau=0.2; % labor income tax rate (fixed; the transfer Tr adjusts to balance this budget)
Params.G=0.05;  % exogenous government spending (fixed; the consumption tax tau_c adjusts to fund it)
Params.r=0.04;    % GE price (initial guess; each part solves the general eqm at the truth first)
Params.Tr=0.2;    % GE price
Params.tau_c=0.1; % GE price
Params.rho_z=0.9;    % (only used by the ExogShockFn of parts 5 and 11)
Params.sigma_z=0.03;
GEPriceParamNames={'r','Tr','tau_c'};

% InfHorz (BIHA): 101 hours points, not 11. Hours are a discrete choice (the grid interpolation layer is on assets only), so the
% general eqm conditions move in steps; on 11 points fminsearch stopped the InfHorz truth equilibrium at GE conditions 7.5e-3
% (2026-10-13; the FHorz one reached 1.4e-6), which every near-zero check of parts 8-11 is measured against. On 51
% points it reached 4.8e-4, too close to the 1e-3 bar for the nested inner solves of part 9 (which start 10% off).
n_d_InfHorz=101;
d_grid_InfHorz=linspace(0,1,n_d_InfHorz)';
% and a standard Aiyagari income process, sigma_z=0.2 (the FHorz parts keep 0.03). With sigma_z=0.03 there is almost no precautionary
% saving, so the InfHorz equilibrium r sat 3e-4 below 1/beta-1, on the near-vertical stretch of asset supply: aggregate K went from
% 1.5 to 9.3 as r moved by 5e-4, and to the grid top for r+0.01. Joint mode probes r and beta off the equilibrium (lsqnonlin's
% 0.01 finite-difference step, fminsearch's 5% simplex), so every probe hit that wall (K at the grid top, or beta>1 and no value
% function): all the joint round trips failed while nested worked, and the nested ones were noisy (2026-10-15 verbose diagnostic run).
Params_InfHorz=Params;
Params_InfHorz.sigma_z=0.2; % (the ExogShockFn of part 11 reads it)
[z_grid_InfHorz,pi_z_InfHorz]=discretizeAR1_FarmerToda(0,Params_InfHorz.rho_z,Params_InfHorz.sigma_z,n_z);
z_grid_InfHorz=exp(z_grid_InfHorz);
pi_z_stat_InfHorz=pi_z_InfHorz^1000; pi_z_stat_InfHorz=pi_z_stat_InfHorz(1,:)';
z_grid_InfHorz=z_grid_InfHorz./sum(z_grid_InfHorz.*pi_z_stat_InfHorz); % (the ExogShockFn of part 11 does the same normalisation)

% FHorz (OLG)
N_j=21;
Params.agej=1:1:N_j;
Params.kappa_j=1+0.3*(Params.agej-1)/(N_j-1)-0.4*((Params.agej-1)/(N_j-1)).^2;
Params.kappa_j=Params.kappa_j/mean(Params.kappa_j);
Params.mewj=ones(1,N_j)/N_j;
AgeWeightParamNames={'mewj'};
jequaloneDist=zeros([n_a,n_z],'gpuArray'); % everyone starts with zero assets, z from its stationary distribution
jequaloneDist(1,:)=shiftdim(pi_z_stat,-1);

vfoptions=struct();
vfoptions.gridinterplayer=1; % finite differences (lsqnonlin) need moments that move smoothly with the parameters
vfoptions.ngridinterp=15;
simoptions=struct();
simoptions.gridinterplayer=vfoptions.gridinterplayer;
simoptions.ngridinterp=vfoptions.ngridinterp;

% PType (parts 12-21): the same models with N_i=2 permanent types differing in sigma (2.2 and 1.8, as in CoreStationaryGeneralEqm),
% masses 0.6 and 0.4. Every other parameter is common to both types; the parts that calibrate a per-type parameter (varphi as a column
% over the types: parts 13, 15, 18, 20) set it themselves.
Names_i={'typeA','typeB'};
PTypeDistParamNames={'ptypemass'};
Params_PType=Params;
Params_PType.sigma=[2.2,1.8];
Params_PType.ptypemass=[0.6;0.4];
Params_InfHorz_PType=Params_InfHorz;
Params_InfHorz_PType.sigma=[2.2,1.8];
Params_InfHorz_PType.ptypemass=[0.6;0.4];

% multieqm (parts 24-27): a second stationary general eqm of the FHorz PType model, with tau=0.25 (instead of 0.2) and a productivity
% shock with sigma_z=0.05 (instead of 0.03; same normalisation)
[z_grid2,pi_z2]=discretizeAR1_FarmerToda(0,0.9,0.05,n_z);
z_grid2=exp(z_grid2);
pi_z_stat2=pi_z2^1000; pi_z_stat2=pi_z_stat2(1,:)';
z_grid2=z_grid2./sum(z_grid2.*pi_z_stat2);
jequaloneDist2=zeros([n_a,n_z],'gpuArray');
jequaloneDist2(1,:)=shiftdim(pi_z_stat2,-1);
Params_PType2=Params_PType;
Params_PType2.tau=0.25;

%% ===== doPart(1): FHorz moment vector =====
if doPart(1)==1
    fprintf('\n===== doPart(1): FHorz (OLG) objective moment vector and GE conditions vs hand-built =====\n')
    %% 1. Solve the general eqm at the truth. Targets from full AllStats, LifeCycleProfiles, AutoCorrTransProbs and CrossSectionCovarCorr
    % runs at that equilibrium (every statistic kind, a conditional restriction, NaN-omitted ages). CalibrateOLGModel_Joint_objectivefn,
    % called as CalibrateOLGModel calls it, with vectoroutput=1 at (truth, equilibrium prices): the moment block must equal the hand-built
    % vector and the targets, the GE block must equal HeteroAgentStationaryEqm_Case1_FHorz with maxiter=0 at the same prices; under
    % caliboptions.whichcombos=1 and =0.
    output=CalibSGE_FHorz_MomentVector(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,jequaloneDist,GEPriceParamNames,vfoptions,simoptions);
end % doPart(1)

%% ===== doPart(2): FHorz objective forms =====
if doPart(2)==1
    fprintf('\n===== doPart(2): FHorz (OLG) objective forms, scaling, multiGEweights, logmoments, verbose =====\n')
    %% 2. With perturbed targets and non-trivial multiGEweights and relativeGEweight, the joint objective in each form (sum_squared,
    % sum_logratiosquared, MethodOfMoments with a weight matrix; scalar and lsqnonlin residual vector) against its formula on the
    % objective's own moment and GE vectors; the targets part divided by the number of calibrated (non-GE) parameters, and equal to the
    % nested objective at the same prices. Through CalibrateOLGModel: multiGEweights as a column gives exactly what the row gives; the
    % four forms of caliboptions.logmoments become the expected vector; one evaluation with verbose=1 in each of the scalar and vector
    % forms (the print was broken).
    output=CalibSGE_FHorz_ObjectiveForms(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,jequaloneDist,GEPriceParamNames,vfoptions,simoptions);
end % doPart(2)

%% ===== doPart(3): FHorz joint vs nested =====
if doPart(3)==1
    fprintf('\n===== doPart(3): FHorz (OLG) joint vs nested at the same prices; the inner GE solve; GE prices in CalibParams =====\n')
    %% 3. The nested objective at the truth: its inner GE prices against the equilibrium (near), its moments against hand-built at its
    % own prices (exact), and the joint objective at those prices gives the same moments and the same GE conditions (exact). Constraints
    % on the GE prices reach the inner solver: 'log' and 'softplus' on Tr both find the equilibrium, but not along the same path (should
    % NOT be zero). CalibrateOLGModel in nested mode returns the GE prices in CalibParams. Joint mode with a 'log' constrainpositive GE
    % price alongside 'softplus' calibrated parameters runs (it indexed past the end of the softplus flags).
    output=CalibSGE_FHorz_JointNested(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,jequaloneDist,GEPriceParamNames,vfoptions,simoptions);
end % doPart(3)

%% ===== doPart(4): FHorz round trips =====
if doPart(4)==1
    fprintf('\n===== doPart(4): FHorz (OLG) round trips through CalibrateOLGModel =====\n')
    %% 4. Targets at the truth. Joint (three prices, 51 hours points: on 11 the stepped objective stalls both optimisers) from a wrong
    % start with lsqnonlin; joint with constraints on both the calibrated parameters and the GE prices (constrain0to1, constrainpositive,
    % constrainAtoB); omitcalibparam on part of kappa_j with a row mask. One-price model: nested with lsqnonlin and fminsearch, joint with
    % lsqnonlin and fminsearch, and joint vs nested. Each must recover the truth
    % and its equilibrium (close), and a fresh GE solve at the calibrated parameters must reproduce the reported GE prices (near).
    output=CalibSGE_FHorz_RoundTrips(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,jequaloneDist,GEPriceParamNames,vfoptions,simoptions);
end % doPart(4)

%% ===== doPart(5): FHorz shocks, CustomModelStats, intermediateEqns, jequaloneDist as a function =====
if doPart(5)==1
    fprintf('\n===== doPart(5): FHorz (OLG) ExogShockFn, CustomModelStats, intermediateEqns, jequaloneDist as a function =====\n')
    output=CalibSGE_FHorz_Extras(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,jequaloneDist,GEPriceParamNames,vfoptions,simoptions);
end % doPart(5)

%% ===== doPart(6): FHorz runtime =====
if doPart(6)==1
    fprintf('\n===== doPart(6): FHorz (OLG) runtime of one objective evaluation (informational) =====\n')
    output=CalibSGE_FHorz_Runtime(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,jequaloneDist,GEPriceParamNames,vfoptions,simoptions);
end % doPart(6)

%% ===== doPart(7): InfHorz moment vector =====
if doPart(7)==1
    fprintf('\n===== doPart(7): InfHorz (BIHA) objective moment vector and GE conditions vs hand-built =====\n')
    output=CalibSGE_InfHorz_MomentVector(n_d_InfHorz,n_a,n_z,d_grid_InfHorz,a_grid,z_grid_InfHorz,pi_z_InfHorz,Params_InfHorz,DiscountFactorParamNames,GEPriceParamNames,vfoptions,simoptions);
end % doPart(7)

%% ===== doPart(8): InfHorz objective forms =====
if doPart(8)==1
    fprintf('\n===== doPart(8): InfHorz (BIHA) objective forms, scaling, multiGEweights, logmoments, verbose =====\n')
    output=CalibSGE_InfHorz_ObjectiveForms(n_d_InfHorz,n_a,n_z,d_grid_InfHorz,a_grid,z_grid_InfHorz,pi_z_InfHorz,Params_InfHorz,DiscountFactorParamNames,GEPriceParamNames,vfoptions,simoptions);
end % doPart(8)

%% ===== doPart(9): InfHorz joint vs nested =====
if doPart(9)==1
    fprintf('\n===== doPart(9): InfHorz (BIHA) joint vs nested at the same prices; the inner GE solve; GE prices in CalibParams =====\n')
    output=CalibSGE_InfHorz_JointNested(n_d_InfHorz,n_a,n_z,d_grid_InfHorz,a_grid,z_grid_InfHorz,pi_z_InfHorz,Params_InfHorz,DiscountFactorParamNames,GEPriceParamNames,vfoptions,simoptions);
end % doPart(9)

%% ===== doPart(10): InfHorz round trips =====
if doPart(10)==1
    fprintf('\n===== doPart(10): InfHorz (BIHA) round trips through CalibrateBIHAModel =====\n')
    output=CalibSGE_InfHorz_RoundTrips(n_d_InfHorz,n_a,n_z,d_grid_InfHorz,a_grid,z_grid_InfHorz,pi_z_InfHorz,Params_InfHorz,DiscountFactorParamNames,GEPriceParamNames,vfoptions,simoptions);
end % doPart(10)

%% ===== doPart(11): InfHorz shocks, CustomModelStats, intermediateEqns =====
if doPart(11)==1
    fprintf('\n===== doPart(11): InfHorz (BIHA) ExogShockFn, CustomModelStats, intermediateEqns =====\n')
    output=CalibSGE_InfHorz_Extras(n_d_InfHorz,n_a,n_z,d_grid_InfHorz,a_grid,z_grid_InfHorz,pi_z_InfHorz,Params_InfHorz,DiscountFactorParamNames,GEPriceParamNames,vfoptions,simoptions);
end % doPart(11)

%% ===================== FHorz (OLG) with PType ===================
% Parts 1-5 again, with N_i=2 permanent types differing in sigma (2.2 and 1.8): CalibrateOLGModel_PType.

%% ===== doPart(12): FHorz PType moment vector =====
if doPart(12)==1
    fprintf('\n===== doPart(12): FHorz PType (OLG) objective moment vector and GE conditions vs hand-built =====\n')
    output=CalibSGE_FHorzPType_MomentVector(n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,Params_PType,DiscountFactorParamNames,AgeWeightParamNames,PTypeDistParamNames,jequaloneDist,GEPriceParamNames,vfoptions,simoptions);
end % doPart(12)

%% ===== doPart(13): FHorz PType objective forms =====
if doPart(13)==1
    fprintf('\n===== doPart(13): FHorz PType (OLG) objective forms, divisor, multiGEweights, logmoments, verbose =====\n')
    output=CalibSGE_FHorzPType_ObjectiveForms(n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,Params_PType,DiscountFactorParamNames,AgeWeightParamNames,PTypeDistParamNames,jequaloneDist,GEPriceParamNames,vfoptions,simoptions);
end % doPart(13)

%% ===== doPart(14): FHorz PType joint vs nested =====
if doPart(14)==1
    fprintf('\n===== doPart(14): FHorz PType (OLG) joint vs nested; the inner GE solve; GE prices in CalibParams; type masses =====\n')
    output=CalibSGE_FHorzPType_JointNested(n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,Params_PType,DiscountFactorParamNames,AgeWeightParamNames,PTypeDistParamNames,jequaloneDist,GEPriceParamNames,vfoptions,simoptions);
end % doPart(14)

%% ===== doPart(15): FHorz PType round trips =====
if doPart(15)==1
    fprintf('\n===== doPart(15): FHorz PType (OLG) round trips through CalibrateOLGModel_PType =====\n')
    output=CalibSGE_FHorzPType_RoundTrips(n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,Params_PType,DiscountFactorParamNames,AgeWeightParamNames,PTypeDistParamNames,jequaloneDist,GEPriceParamNames,vfoptions,simoptions);
end % doPart(15)

%% ===== doPart(16): FHorz PType shocks, CustomModelStats, intermediateEqns =====
if doPart(16)==1
    fprintf('\n===== doPart(16): FHorz PType (OLG) ExogShockFn, CustomModelStats, intermediateEqns =====\n')
    output=CalibSGE_FHorzPType_Extras(n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,Params_PType,DiscountFactorParamNames,AgeWeightParamNames,PTypeDistParamNames,jequaloneDist,GEPriceParamNames,vfoptions,simoptions);
end % doPart(16)

%% ===================== InfHorz (BIHA) with PType ===================
% Parts 7-11 again, with N_i=2 permanent types differing in sigma (2.2 and 1.8): CalibrateBIHAModel_PType.

%% ===== doPart(17): InfHorz PType moment vector =====
if doPart(17)==1
    fprintf('\n===== doPart(17): InfHorz PType (BIHA) objective moment vector and GE conditions vs hand-built =====\n')
    output=CalibSGE_InfHorzPType_MomentVector(n_d_InfHorz,n_a,n_z,Names_i,d_grid_InfHorz,a_grid,z_grid_InfHorz,pi_z_InfHorz,Params_InfHorz_PType,DiscountFactorParamNames,PTypeDistParamNames,GEPriceParamNames,vfoptions,simoptions);
end % doPart(17)

%% ===== doPart(18): InfHorz PType objective forms =====
if doPart(18)==1
    fprintf('\n===== doPart(18): InfHorz PType (BIHA) objective forms, divisor, multiGEweights, logmoments, verbose =====\n')
    output=CalibSGE_InfHorzPType_ObjectiveForms(n_d_InfHorz,n_a,n_z,Names_i,d_grid_InfHorz,a_grid,z_grid_InfHorz,pi_z_InfHorz,Params_InfHorz_PType,DiscountFactorParamNames,PTypeDistParamNames,GEPriceParamNames,vfoptions,simoptions);
end % doPart(18)

%% ===== doPart(19): InfHorz PType joint vs nested =====
if doPart(19)==1
    fprintf('\n===== doPart(19): InfHorz PType (BIHA) joint vs nested; the inner GE solve; GE prices in CalibParams; type masses =====\n')
    output=CalibSGE_InfHorzPType_JointNested(n_d_InfHorz,n_a,n_z,Names_i,d_grid_InfHorz,a_grid,z_grid_InfHorz,pi_z_InfHorz,Params_InfHorz_PType,DiscountFactorParamNames,PTypeDistParamNames,GEPriceParamNames,vfoptions,simoptions);
end % doPart(19)

%% ===== doPart(20): InfHorz PType round trips =====
if doPart(20)==1
    fprintf('\n===== doPart(20): InfHorz PType (BIHA) round trips through CalibrateBIHAModel_PType =====\n')
    output=CalibSGE_InfHorzPType_RoundTrips(n_d_InfHorz,n_a,n_z,Names_i,d_grid_InfHorz,a_grid,z_grid_InfHorz,pi_z_InfHorz,Params_InfHorz_PType,DiscountFactorParamNames,PTypeDistParamNames,GEPriceParamNames,vfoptions,simoptions);
end % doPart(20)

%% ===== doPart(21): InfHorz PType shocks, CustomModelStats, intermediateEqns =====
if doPart(21)==1
    fprintf('\n===== doPart(21): InfHorz PType (BIHA) ExogShockFn, CustomModelStats, intermediateEqns =====\n')
    output=CalibSGE_InfHorzPType_Extras(n_d_InfHorz,n_a,n_z,Names_i,d_grid_InfHorz,a_grid,z_grid_InfHorz,pi_z_InfHorz,Params_InfHorz_PType,DiscountFactorParamNames,PTypeDistParamNames,GEPriceParamNames,vfoptions,simoptions);
end % doPart(21)

%% ===================== General eqm conditions by permanent type (GEptype) ===================

%% ===== doPart(22): FHorz PType GEptype =====
if doPart(22)==1
    fprintf('\n===== doPart(22): FHorz PType (OLG) general eqm conditions by ptype (GEptype), GE prices by ptype =====\n')
    output=CalibSGE_FHorzPType_GEptype(n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,Params_PType,DiscountFactorParamNames,AgeWeightParamNames,PTypeDistParamNames,jequaloneDist,GEPriceParamNames,vfoptions,simoptions);
end % doPart(22)

%% ===== doPart(23): InfHorz PType GEptype =====
if doPart(23)==1
    fprintf('\n===== doPart(23): InfHorz PType (BIHA) general eqm conditions by ptype (GEptype), GE prices by ptype =====\n')
    output=CalibSGE_InfHorzPType_GEptype(n_d_InfHorz,n_a,n_z,Names_i,d_grid_InfHorz,a_grid,z_grid_InfHorz,pi_z_InfHorz,Params_InfHorz_PType,DiscountFactorParamNames,PTypeDistParamNames,GEPriceParamNames,vfoptions,simoptions);
end % doPart(23)

%% ===================== Several stationary general equilibria at once (caliboptions.multieqm) ===================

%% ===== doPart(24): FHorz PType multieqm objectives =====
if doPart(24)==1
    fprintf('\n===== doPart(24): FHorz PType (OLG) multieqm objectives vs the one-equilibrium objectives =====\n')
    output=CalibSGE_FHorzPType_MultiEqmObjectives(n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,z_grid2,pi_z2,Params_PType,Params_PType2,DiscountFactorParamNames,AgeWeightParamNames,PTypeDistParamNames,jequaloneDist,jequaloneDist2,GEPriceParamNames,vfoptions,simoptions);
end % doPart(24)

%% ===== doPart(25): FHorz PType multieqm references between equilibria =====
if doPart(25)==1
    fprintf('\n===== doPart(25): FHorz PType (OLG) multieqm references between equilibria (<AggVarName>_eqm<j>) =====\n')
    output=CalibSGE_FHorzPType_MultiEqmCrossEqm(n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,z_grid2,pi_z2,Params_PType,Params_PType2,DiscountFactorParamNames,AgeWeightParamNames,PTypeDistParamNames,jequaloneDist,jequaloneDist2,GEPriceParamNames,vfoptions,simoptions);
end % doPart(25)

%% ===== doPart(26): FHorz PType multieqm round trips =====
if doPart(26)==1
    fprintf('\n===== doPart(26): FHorz PType (OLG) multieqm round trips through CalibrateOLGModel_PType =====\n')
    output=CalibSGE_FHorzPType_MultiEqmRoundTrips(n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,z_grid2,pi_z2,Params_PType,Params_PType2,DiscountFactorParamNames,AgeWeightParamNames,PTypeDistParamNames,jequaloneDist,jequaloneDist2,GEPriceParamNames,vfoptions,simoptions);
end % doPart(26)

%% ===== doPart(27): FHorz PType multieqm refusals =====
if doPart(27)==1
    fprintf('\n===== doPart(27): FHorz PType (OLG) multieqm refusals =====\n')
    output=CalibSGE_FHorzPType_MultiEqmRefusals(n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,Params_PType,DiscountFactorParamNames,AgeWeightParamNames,PTypeDistParamNames,jequaloneDist,GEPriceParamNames,vfoptions,simoptions);
end % doPart(27)

% All looks good!

%% One verdict for the whole run
% The bank prints a lot of checks; this reads the diary back and says plainly whether the run
% passed, how many checks it contained, and which parts they came from. See CoreSummary.m.
CoreSummary('./TestOutput/CalibStationaryGeneralEqmTestsdiary.txt')

diary off

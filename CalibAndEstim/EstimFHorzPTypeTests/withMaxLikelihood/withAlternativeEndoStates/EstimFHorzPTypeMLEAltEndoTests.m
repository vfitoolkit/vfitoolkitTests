% EstimFHorzPTypeMLEAltEndoTests: the maximum-likelihood estimation with permanent types (LogLikelihood_FHorz_PType,
% EstimateLifeCycleModel_PType_MaximumLikelihood) with the alternative endogenous states. (The single-type versions are in
% EstimFHorzTests/withMaxLikelihood/withAlternativeEndoStates/EstimFHorzMLEAltEndoTests.m; the PType MLE with standard endogenous
% states is in ../EstimFHorzPTypeMLETests.m.)
%
% The PType commands call the single-type ones type by type, with each type's options (PType_Options) and parameters. So the checks
% here are that the experience asset options and the aprimeFn parameters reach each type (common, or differing by type), and that the
% mixture, the estimator and its per-type layout work with them.
%
%   doPart(1): experienceassetu, the types differing in an aprimeFn parameter (alpha by type) and in u_grid (by type):
%              (a) the Policy of ValueFnIter_Case1_FHorz_PType vs ValueFnIter_Case1_FHorz called by hand for each type
%              (b) LogLikelihood_FHorz_PType vs LogLikelihood_FHorz called by hand type by type: LogLi by type, the mixture, the
%                  posterior; observed types; the conditional likelihood
%              (c) discriminators: the same alpha for both types, or the same u_grid, changes the likelihood
%   doPart(2): the same (a) and (b), and the alpha discriminator, for experienceasset, experienceassetz and experienceassete
%   doPart(3): EstimateLifeCycleModel_PType_MaximumLikelihood at the truth (skipestimation=1) with experienceassetu, estimating psi
%              (common), alpha (by type) and sigma_u (common): LogL, LogLi, the scores vs direct calls in the per-type layout, OPG,
%              the gradient, at the 1.5% step (eedefault=4); every score is not zero and the OPG is not singular
%   doPart(4): refusals: the estimator with vfoptions and simoptions disagreeing for one type, and with pi_u missing for one type;
%              LogLikelihood_FHorz_PType with pi_u missing for one type, and with two kinds of experience asset for one type
%   doPart(5): EstimateLifeCycleModel_PType_MaximumLikelihood point estimates of psi, alpha by type and sigma_u (CMA-ES from the truth
%              and from away) on a two-type panel simulated by hand: "close to zero" relative errors, distances in standard errors
%   doPart(6): riskyasset, the types differing in an aprimeFn parameter (mu by type): (a) Policy by type vs the single-type
%              command, (b) the mixture and the posterior vs single-type calls by hand, (c) the mu discriminator
%   doPart(7): riskyasset refusals with the bad option for one type only: the estimator with vfoptions and simoptions disagreeing
%              (riskyasset, refine_d) and with refine_d missing; LogLikelihood_FHorz_PType with refine_d missing, and with riskyasset
%              and experienceassetu together
%
% The model: two permanent types (masses 0.6 and 0.4); assets a and human capital H (the experience asset), hours h, productivity z
% (Markov) and e (iid); grid interpolation layer; N_j=5. H'=((1-delta)*H+alpha*h)*exp(sigma_u*u-sigma_u^2/2) for experienceassetu
% (u N(0,1) on three Gauss-Hermite points), and ((1-delta)*H+alpha*h), times z or e, for the other kinds. alpha differs by type.
% The risky-asset model of parts 6 and 7 (names ending in R): the single-type bank's risky-asset model (a safe asset a1 and a risky
% portfolio a2; hours d1, risky share d2, savings d3; z; grid interpolation layer; N_j=5), with the risk premium mu by type.
% No Monte Carlo: the panel of part 5 is simulated by hand in the test bank (a plain loop with a fixed seed), never in the toolkit.
% No figures are drawn anywhere in this bank, so only the diary is saved.
%
% Parts are independent: the setup, the addpaths and the model preamble all sit OUTSIDE the if-blocks and so always run, and no
% part reads another part's output. Any subset can be run, in any combination. Anything added to this bank later must keep that true.
doPart=[1,1,1,1,1,1,1];

%% Diary of the command window output (in the parent bank's TestOutput folder)
if ~exist('../../TestOutput','dir')
    mkdir('../../TestOutput')
end
if exist('../../TestOutput/EstimFHorzPTypeMLEAltEndoTestsdiary.txt','file')
    delete('../../TestOutput/EstimFHorzPTypeMLEAltEndoTestsdiary.txt') % otherwise diary just appends to the previous run
end
diary ../../TestOutput/EstimFHorzPTypeMLEAltEndoTestsdiary.txt
fprintf('EstimFHorzPTypeMLEAltEndoTests, run started %s, doPart=[%s] \n',char(datetime('now')),sprintf('%i',doPart))

addpath('../../../../SharedSubcodes/') % CoreSummary, CoreMaxAbs, shared by the Core banks
addpath('../../../EstimFHorzTests/withMaxLikelihood/withAlternativeEndoStates/withAlternativeEndoStates_subcodes/') % EstimFHorzMLEAltEndo_ReturnFn_ExpAssetze and _RiskyAsset, the return functions
addpath('./withAlternativeEndoStates_subcodes/')

%% The model
Names_i={'low','high'};
PTypeDistParamNames={'ptypeweights'};
N_j=5;
n_d=3; d_grid=[0.3;0.6;1]; % hours (d2, which the experience asset depends on)
n_a=[31,7];
a_grid=[5*linspace(0,1,n_a(1))'.^2; linspace(0.5,3,n_a(2))']; % assets, then human capital
n_z=3;
[z_grid,pi_z]=discretizeAR1_FarmerToda(0,0.8,0.1,n_z);
z_grid=exp(z_grid);
Params.ptypeweights=[0.6;0.4];
Params.r=0.04;
Params.w=1;
Params.beta=0.95;
Params.sigma=2;
Params.psi=1.5;
Params.eta=1;
Params.delta=0.05;
Params.alpha.low=0.3;
Params.alpha.high=0.5;
Params.sigma_u=0.1;
DiscountFactorParamNames={'beta'};
ReturnFn=@(h,aprime,a,H,z,e,r,w,sigma,psi,eta) EstimFHorzMLEAltEndo_ReturnFn_ExpAssetze(h,aprime,a,H,z,e,r,w,sigma,psi,eta);
vfoptions.n_e=2; vfoptions.e_grid=exp([-0.1;0.1]); vfoptions.pi_e=[0.5;0.5];
vfoptions.gridinterplayer=1; vfoptions.ngridinterp=5;
simoptions.n_e=vfoptions.n_e; simoptions.e_grid=vfoptions.e_grid; simoptions.pi_e=vfoptions.pi_e;
simoptions.gridinterplayer=vfoptions.gridinterplayer; simoptions.ngridinterp=vfoptions.ngridinterp;
% (the kind of experience asset and its options are set in each part)
% age 1 (both types): no assets, the two lowest human capital points, z and e spread
jequaloneDist=zeros([n_a,n_z,vfoptions.n_e]);
jequaloneDist(1,1,:,:)=0.6/(n_z*vfoptions.n_e);
jequaloneDist(1,2,:,:)=0.4/(n_z*vfoptions.n_e);

%% The risky-asset model (parts 6 and 7)
N_jR=5;
n_dR=[3,3,9]; d_gridR=[0.3;0.6;1; 0;0.5;1; linspace(0,3,9)']; % hours (d1), risky share (d2), savings into the risky portfolio (d3)
n_aR=[15,11];
a_gridR=[3*linspace(0,1,n_aR(1))'.^2; 4*linspace(0,1,n_aR(2))'.^2]; % the safe asset, then the risky portfolio
ParamsR=Params;
ParamsR.mu=struct(); ParamsR.mu.low=0.02; ParamsR.mu.high=0.06; % the risk premium, by type
ParamsR.sigma_R=0.2;
ReturnFnR=@(h,sav,a1prime,a1,a2,z,r,w,sigma,psi,eta) EstimFHorzMLEAltEndo_ReturnFn_RiskyAsset(h,sav,a1prime,a1,a2,z,r,w,sigma,psi,eta);
vfoptionsR.riskyasset=1;
vfoptionsR.refine_d=[1,1,1];
vfoptionsR.aprimeFn=@(share,sav,u,r,mu,sigma_R) sav*((1-share)*(1+r)+share*(1+r+mu)*exp(sigma_R*u-sigma_R^2/2));
vfoptionsR.n_u=3;
vfoptionsR.u_grid=[-sqrt(3);0;sqrt(3)]; % three-point Gauss-Hermite for N(0,1)
vfoptionsR.pi_u=[1/6;2/3;1/6];
vfoptionsR.gridinterplayer=1; vfoptionsR.ngridinterp=5;
simoptionsR.riskyasset=vfoptionsR.riskyasset;
simoptionsR.refine_d=vfoptionsR.refine_d;
simoptionsR.aprimeFn=vfoptionsR.aprimeFn;
simoptionsR.n_u=vfoptionsR.n_u; simoptionsR.u_grid=vfoptionsR.u_grid; simoptionsR.pi_u=vfoptionsR.pi_u;
simoptionsR.gridinterplayer=vfoptionsR.gridinterplayer; simoptionsR.ngridinterp=vfoptionsR.ngridinterp;
% age 1 (both types): no safe assets, the two lowest risky portfolio points, z spread
jequaloneDistR=zeros([n_aR,n_z]);
jequaloneDistR(1,1,:)=0.6/n_z;
jequaloneDistR(1,2,:)=0.4/n_z;

%% ===== doPart(1): experienceassetu =====
if doPart(1)==1
    fprintf('\n===== doPart(1): experienceassetu with permanent types: Policy and the mixture vs single-type calls by hand, discriminators =====\n')
    EstimFHorzPTypeMLEAltEndo_ExpAssetu_LogLik(n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,PTypeDistParamNames,ReturnFn,jequaloneDist,vfoptions,simoptions);
end % doPart(1)

%% ===== doPart(2): experienceasset, experienceassetz, experienceassete =====
if doPart(2)==1
    fprintf('\n===== doPart(2): experienceasset, experienceassetz, experienceassete with permanent types: Policy and the mixture vs single-type calls by hand =====\n')
    EstimFHorzPTypeMLEAltEndo_ExpAsset_LogLik(n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,PTypeDistParamNames,ReturnFn,jequaloneDist,vfoptions,simoptions);
end % doPart(2)

%% ===== doPart(3): estimator at the truth =====
if doPart(3)==1
    fprintf('\n===== doPart(3): experienceassetu EstimateLifeCycleModel_PType_MaximumLikelihood at the truth (skipestimation=1): LogL, scores, OPG =====\n')
    EstimFHorzPTypeMLEAltEndo_ExpAssetu_Estimator(n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,PTypeDistParamNames,ReturnFn,jequaloneDist,vfoptions,simoptions);
end % doPart(3)

%% ===== doPart(4): refusals =====
if doPart(4)==1
    fprintf('\n===== doPart(4): experience asset refusals with permanent types =====\n')
    EstimFHorzPTypeMLEAltEndo_ExpAsset_Refusals(n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,PTypeDistParamNames,ReturnFn,jequaloneDist,vfoptions,simoptions);
end % doPart(4)

%% ===== doPart(5): point estimates =====
if doPart(5)==1
    fprintf('\n===== doPart(5): experienceassetu EstimateLifeCycleModel_PType_MaximumLikelihood point estimates of psi, alpha by type and sigma_u (CMA-ES), panel simulated by hand =====\n')
    EstimFHorzPTypeMLEAltEndo_ExpAssetu_PointEstimates(n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,PTypeDistParamNames,ReturnFn,jequaloneDist,vfoptions,simoptions);
end % doPart(5)

%% ===== doPart(6): riskyasset =====
if doPart(6)==1
    fprintf('\n===== doPart(6): riskyasset with permanent types: Policy and the mixture vs single-type calls by hand, discriminator =====\n')
    EstimFHorzPTypeMLEAltEndo_RiskyAsset_LogLik(n_dR,n_aR,n_z,N_jR,Names_i,d_gridR,a_gridR,z_grid,pi_z,ParamsR,DiscountFactorParamNames,PTypeDistParamNames,ReturnFnR,jequaloneDistR,vfoptionsR,simoptionsR);
end % doPart(6)

%% ===== doPart(7): riskyasset refusals =====
if doPart(7)==1
    fprintf('\n===== doPart(7): riskyasset refusals with permanent types =====\n')
    EstimFHorzPTypeMLEAltEndo_RiskyAsset_Refusals(n_dR,n_aR,n_z,N_jR,Names_i,d_gridR,a_gridR,z_grid,pi_z,ParamsR,DiscountFactorParamNames,PTypeDistParamNames,ReturnFnR,jequaloneDistR,vfoptionsR,simoptionsR);
end % doPart(7)

%% One verdict for the whole run
CoreSummary('../../TestOutput/EstimFHorzPTypeMLEAltEndoTestsdiary.txt')
diary off

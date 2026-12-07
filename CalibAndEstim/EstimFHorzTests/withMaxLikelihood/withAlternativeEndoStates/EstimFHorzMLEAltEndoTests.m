% EstimFHorzMLEAltEndoTests: the maximum-likelihood estimation (LogLikelihood_FHorz, EstimateLifeCycleModel_MaximumLikelihood) with
% the alternative endogenous states, one block of parts per kind of state. (The standard endogenous states are in the parent bank,
% ../EstimFHorzMLETests.m, which this bank reuses the path enumerator of.)
%
% Experience asset with an iid shock (simoptions.experienceassetu): a2'=aprimeFn(d2,a2,u), u iid; the filter spreads each state
% over the a2 grid corners around each a2' (linear-interpolation weights times pi_u), as the agent distribution does.
%   doPart(1): the forward algorithm against an enumeration of every latent path (never merging paths), on tiny models with a
%              hand-built Policy and the a2' lotteries by hand: no a1; a1 and z; z, e and the grid interpolation layer; two
%              experience assets; the conditional initial condition with Data.agej0 and batches
%   doPart(2): a degenerate u (H' on the grid) against the same model with a standard second endogenous state; u_grid=[1;1] with
%              unequal pi_u is the same model; a genuine u is not
%   doPart(3): the bank's model solved by ValueFnIter: PopDist vs StationaryDist, a cross-section vs its closed form, all missing
%   doPart(4): EstimateLifeCycleModel_MaximumLikelihood at the truth (skipestimation=1) estimating a ReturnFn parameter and the
%              aprimeFn parameter sigma_u: LogL, the scores (vs direct calls), OPG, the gradient
%   doPart(5): refusals: the experienceassetu options, two experience assets together, experienceassetz/e/ze without the shock
%              they use, and the alternative endogenous states not yet implemented (one by one; not the risky asset, see 15)
%   doPart(6): EstimateLifeCycleModel_MaximumLikelihood point estimates of psi and sigma_u (CMA-ES from the truth and from away) on a
%              panel simulated by hand from the model: "close to zero" relative errors, distances in standard errors (informational)
%
% The other experience assets (simoptions.experienceasset, experienceassetz, experienceassete, experienceassetze):
% a2'=aprimeFn(d2,a2), aprimeFn(d2,a2,z), aprimeFn(d2,a2,e), aprimeFn(d2,a2,z,e), with the z and e of the state.
%   doPart(7): the forward algorithm against an enumeration of every latent path, on tiny models with a hand-built Policy: each
%              kind, with and without a1, z, e and the grid interpolation layer, and two experience assets
%   doPart(8): identities between the kinds, each with a discriminator: experienceasset on the grid vs a standard second asset;
%              experienceasset vs experienceassetu with u=1; experienceassetz/e ignoring z/e vs experienceasset; experienceassetze
%              ignoring e vs experienceassetz
%   doPart(9): each kind on the bank's model with z and e solved by ValueFnIter: PopDist vs StationaryDist, cross-section vs
%              its closed form
%   doPart(10): EstimateLifeCycleModel_MaximumLikelihood at the truth (skipestimation=1) with experienceassetz and with
%              experienceassete, estimating a ReturnFn parameter and an aprimeFn parameter: LogL, the scores, OPG, the gradient
%
% The risky asset (simoptions.riskyasset): a2'=aprimeFn(d2,d3,u), u iid, with d2 and d3 from simoptions.refine_d; the filter
% spreads each state over the two a2 grid points around each a2' (linear-interpolation weights times pi_u), as the agent
% distribution does.
%   doPart(11): the forward algorithm against an enumeration of every latent path, on tiny models with a hand-built Policy: no a1;
%              a1, d1 and z; z, e and the grid interpolation layer; two d3 and two u variables; the conditional initial condition
%              with Data.agej0 and batches
%   doPart(12): riskyasset vs experienceassetu with an aprimeFn that ignores a2; a degenerate u vs n_u=1; each with discriminators;
%              an aprimeFn parameter moves the likelihood
%   doPart(13): the bank's risky-asset model solved by ValueFnIter: PopDist vs StationaryDist, cross-section vs its closed form,
%              all missing
%   doPart(14): EstimateLifeCycleModel_MaximumLikelihood at the truth (skipestimation=1, the 1.5% step) estimating a ReturnFn
%              parameter and the aprimeFn parameter sigma_R: LogL, the scores (vs direct calls), OPG, the gradient, rcond
%   doPart(15): refusals: the riskyasset options (LogLikelihood_FHorz and the estimator)
%   doPart(16): EstimateLifeCycleModel_MaximumLikelihood point estimates of psi and sigma_R (CMA-ES from the truth and from away)
%              on a panel simulated by hand from the model
%
% The model of parts 3 to 6 (below): assets a and human capital H (the experience asset), hours h, productivity z; N_j=6;
% H'=((1-delta)*H+alpha*h)*exp(sigma_u*u-sigma_u^2/2), with u N(0,1) on three Gauss-Hermite points, so the shock to H is mean-one
% lognormal with the log s.d. sigma_u a parameter of aprimeFn (that is how a dispersion of u is estimated, u_grid and pi_u being
% fixed inputs).
% The model of parts 9 and 10 (below, names ending in B): the same with z and an iid e, N_j=5; H'=((1-delta)*H+alpha*h), times
% z, e or z*e for the kinds of experience asset that use them.
% The model of parts 13 to 16 (below, names ending in R): a safe asset a1 and a risky portfolio a2 (the risky asset); hours h (d1),
% the risky share (d2) and savings into the risky portfolio (d3), refine_d=[1,1,1]; productivity z; N_j=5;
% a2'=sav*((1-share)*(1+r)+share*(1+r+mu)*exp(sigma_R*u-sigma_R^2/2)), u N(0,1) on three Gauss-Hermite points, so the log s.d.
% of the gross risky return sigma_R is a parameter of aprimeFn.
%
% Parts are independent: the setup, the addpaths and the model preamble all sit OUTSIDE the if-blocks and so always run, and no
% part reads another part's output. Any subset can be run, in any combination. Anything added to this bank later must keep that true.
doPart=[1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1];

%% Diary of the command window output (in the parent bank's TestOutput folder)
if ~exist('../../TestOutput','dir')
    mkdir('../../TestOutput')
end
if exist('../../TestOutput/EstimFHorzMLEAltEndoTestsdiary.txt','file')
    delete('../../TestOutput/EstimFHorzMLEAltEndoTestsdiary.txt') % otherwise diary just appends to the previous run
end
diary ../../TestOutput/EstimFHorzMLEAltEndoTestsdiary.txt
fprintf('EstimFHorzMLEAltEndoTests, run started %s, doPart=[%s] \n',char(datetime('now')),sprintf('%i',doPart))

addpath('../../../../SharedSubcodes/') % CoreSummary, CoreMaxAbs, shared by the Core banks
addpath('../withMaxLikelihood_subcodes/') % EstimFHorzMLE_Enumerate, the path enumerator
addpath('./withAlternativeEndoStates_subcodes/')

%% The experienceassetu model (parts 3 to 6)
N_j=6;
n_d=3; d_grid=[0.3;0.6;1]; % hours (d2, which the experience asset depends on)
n_a=[41,7];
a_grid=[6*linspace(0,1,n_a(1))'.^2; linspace(0.5,3,n_a(2))']; % assets, then human capital
n_z=3;
[z_grid,pi_z]=discretizeAR1_FarmerToda(0,0.8,0.1,n_z);
z_grid=exp(z_grid);
Params.r=0.04;
Params.w=1;
Params.beta=0.95;
Params.sigma=2;
Params.psi=1.5;
Params.eta=1;
Params.delta=0.05;
Params.alpha=0.4;
Params.sigma_u=0.1;
DiscountFactorParamNames={'beta'};
ReturnFn=@(h,aprime,a,H,z,r,w,sigma,psi,eta) EstimFHorzMLEAltEndo_ReturnFn_ExpAssetu(h,aprime,a,H,z,r,w,sigma,psi,eta);
vfoptions.experienceassetu=1;
vfoptions.aprimeFn=@(h,H,u,delta,alpha,sigma_u) ((1-delta)*H+alpha*h)*exp(sigma_u*u-sigma_u^2/2);
vfoptions.n_u=3;
vfoptions.u_grid=[-sqrt(3);0;sqrt(3)]; % three-point Gauss-Hermite for N(0,1)
vfoptions.pi_u=[1/6;2/3;1/6];
vfoptions.gridinterplayer=1; vfoptions.ngridinterp=5;
simoptions.experienceassetu=vfoptions.experienceassetu;
simoptions.aprimeFn=vfoptions.aprimeFn;
simoptions.n_u=vfoptions.n_u; simoptions.u_grid=vfoptions.u_grid; simoptions.pi_u=vfoptions.pi_u;
simoptions.gridinterplayer=vfoptions.gridinterplayer; simoptions.ngridinterp=vfoptions.ngridinterp;
% age 1: no assets, the two lowest human capital points, z spread
jequaloneDist=zeros([n_a,n_z]);
jequaloneDist(1,1,:)=0.6/n_z;
jequaloneDist(1,2,:)=0.4/n_z;

%% The model with z and e (parts 9 and 10); the kind of experience asset and its aprimeFn are set in each part
N_jB=5;
n_dB=3; d_gridB=[0.3;0.6;1]; % hours (d2, which the experience asset depends on)
n_aB=[31,7];
a_gridB=[5*linspace(0,1,n_aB(1))'.^2; linspace(0.5,3,n_aB(2))']; % assets, then human capital
n_zB=3;
[z_gridB,pi_zB]=discretizeAR1_FarmerToda(0,0.8,0.1,n_zB);
z_gridB=exp(z_gridB);
ReturnFnB=@(h,aprime,a,H,z,e,r,w,sigma,psi,eta) EstimFHorzMLEAltEndo_ReturnFn_ExpAssetze(h,aprime,a,H,z,e,r,w,sigma,psi,eta);
vfoptionsB.n_e=2; vfoptionsB.e_grid=exp([-0.1;0.1]); vfoptionsB.pi_e=[0.5;0.5];
vfoptionsB.gridinterplayer=1; vfoptionsB.ngridinterp=5;
simoptionsB.n_e=vfoptionsB.n_e; simoptionsB.e_grid=vfoptionsB.e_grid; simoptionsB.pi_e=vfoptionsB.pi_e;
simoptionsB.gridinterplayer=vfoptionsB.gridinterplayer; simoptionsB.ngridinterp=vfoptionsB.ngridinterp;
% age 1: no assets, the two lowest human capital points, z and e spread
jequaloneDistB=zeros([n_aB,n_zB,vfoptionsB.n_e]);
jequaloneDistB(1,1,:,:)=0.6/(n_zB*vfoptionsB.n_e);
jequaloneDistB(1,2,:,:)=0.4/(n_zB*vfoptionsB.n_e);

%% The risky-asset model (parts 13 to 16)
N_jR=5;
n_dR=[3,3,9]; d_gridR=[0.3;0.6;1; 0;0.5;1; linspace(0,3,9)']; % hours (d1), risky share (d2), savings into the risky portfolio (d3)
n_aR=[15,11];
a_gridR=[3*linspace(0,1,n_aR(1))'.^2; 4*linspace(0,1,n_aR(2))'.^2]; % the safe asset, then the risky portfolio
Params.mu=0.04; % the risk premium
Params.sigma_R=0.2;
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
% age 1: no safe assets, the two lowest risky portfolio points, z spread
jequaloneDistR=zeros([n_aR,n_z]);
jequaloneDistR(1,1,:)=0.6/n_z;
jequaloneDistR(1,2,:)=0.4/n_z;

%% ===== doPart(1): experienceassetu brute force =====
if doPart(1)==1
    fprintf('\n===== doPart(1): experienceassetu brute force: the forward algorithm vs an enumeration of every latent path, five tiny models =====\n')
    EstimFHorzMLEAltEndo_ExpAssetu_BruteForce();
end % doPart(1)

%% ===== doPart(2): experienceassetu degenerate u =====
if doPart(2)==1
    fprintf('\n===== doPart(2): experienceassetu degenerate u vs a standard second endogenous state, and the discriminators =====\n')
    EstimFHorzMLEAltEndo_ExpAssetu_Degenerate();
end % doPart(2)

%% ===== doPart(3): experienceassetu solved model =====
if doPart(3)==1
    fprintf('\n===== doPart(3): experienceassetu solved model: PopDist vs StationaryDist, cross-section vs closed form, all missing =====\n')
    EstimFHorzMLEAltEndo_ExpAssetu_SolvedModel(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,ReturnFn,jequaloneDist,vfoptions,simoptions);
end % doPart(3)

%% ===== doPart(4): experienceassetu estimator at the truth =====
if doPart(4)==1
    fprintf('\n===== doPart(4): experienceassetu EstimateLifeCycleModel_MaximumLikelihood at the truth (skipestimation=1): LogL, scores, OPG =====\n')
    EstimFHorzMLEAltEndo_ExpAssetu_Estimator(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,ReturnFn,jequaloneDist,vfoptions,simoptions);
end % doPart(4)

%% ===== doPart(5): experienceassetu refusals =====
if doPart(5)==1
    fprintf('\n===== doPart(5): experience asset refusals, and the alternative endogenous states not yet implemented =====\n')
    EstimFHorzMLEAltEndo_ExpAssetu_Refusals(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,ReturnFn,jequaloneDist,vfoptions,simoptions);
end % doPart(5)

%% ===== doPart(6): experienceassetu point estimates =====
if doPart(6)==1
    fprintf('\n===== doPart(6): experienceassetu EstimateLifeCycleModel_MaximumLikelihood point estimates of psi and sigma_u (CMA-ES), panel simulated by hand =====\n')
    EstimFHorzMLEAltEndo_ExpAssetu_PointEstimates(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,ReturnFn,jequaloneDist,vfoptions,simoptions);
end % doPart(6)

%% ===== doPart(7): experienceasset, z, e, ze brute force =====
if doPart(7)==1
    fprintf('\n===== doPart(7): experienceasset, experienceassetz, experienceassete, experienceassetze brute force: the forward algorithm vs an enumeration of every latent path =====\n')
    EstimFHorzMLEAltEndo_ExpAsset_BruteForce();
end % doPart(7)

%% ===== doPart(8): identities between the kinds of experience asset =====
if doPart(8)==1
    fprintf('\n===== doPart(8): identities between the kinds of experience asset (and a standard second asset), each with a discriminator =====\n')
    EstimFHorzMLEAltEndo_ExpAsset_CrossType();
end % doPart(8)

%% ===== doPart(9): experienceasset, z, e, ze solved model =====
if doPart(9)==1
    fprintf('\n===== doPart(9): experienceasset, experienceassetz, experienceassete, experienceassetze solved model: PopDist vs StationaryDist, cross-section vs closed form =====\n')
    EstimFHorzMLEAltEndo_ExpAsset_SolvedModel(n_dB,n_aB,n_zB,N_jB,d_gridB,a_gridB,z_gridB,pi_zB,Params,DiscountFactorParamNames,ReturnFnB,jequaloneDistB,vfoptionsB,simoptionsB);
end % doPart(9)

%% ===== doPart(10): experienceassetz and experienceassete estimator at the truth =====
if doPart(10)==1
    fprintf('\n===== doPart(10): experienceassetz and experienceassete EstimateLifeCycleModel_MaximumLikelihood at the truth (skipestimation=1): LogL, scores, OPG =====\n')
    EstimFHorzMLEAltEndo_ExpAsset_Estimator(n_dB,n_aB,n_zB,N_jB,d_gridB,a_gridB,z_gridB,pi_zB,Params,DiscountFactorParamNames,ReturnFnB,jequaloneDistB,vfoptionsB,simoptionsB);
end % doPart(10)

%% ===== doPart(11): riskyasset brute force =====
if doPart(11)==1
    fprintf('\n===== doPart(11): riskyasset brute force: the forward algorithm vs an enumeration of every latent path, five tiny models =====\n')
    EstimFHorzMLEAltEndo_RiskyAsset_BruteForce();
end % doPart(11)

%% ===== doPart(12): riskyasset identities =====
if doPart(12)==1
    fprintf('\n===== doPart(12): riskyasset vs experienceassetu ignoring a2, a degenerate u, each with discriminators =====\n')
    EstimFHorzMLEAltEndo_RiskyAsset_CrossType();
end % doPart(12)

%% ===== doPart(13): riskyasset solved model =====
if doPart(13)==1
    fprintf('\n===== doPart(13): riskyasset solved model: PopDist vs StationaryDist, cross-section vs closed form, all missing =====\n')
    EstimFHorzMLEAltEndo_RiskyAsset_SolvedModel(n_dR,n_aR,n_z,N_jR,d_gridR,a_gridR,z_grid,pi_z,Params,DiscountFactorParamNames,ReturnFnR,jequaloneDistR,vfoptionsR,simoptionsR);
end % doPart(13)

%% ===== doPart(14): riskyasset estimator at the truth =====
if doPart(14)==1
    fprintf('\n===== doPart(14): riskyasset EstimateLifeCycleModel_MaximumLikelihood at the truth (skipestimation=1): LogL, scores, OPG =====\n')
    EstimFHorzMLEAltEndo_RiskyAsset_Estimator(n_dR,n_aR,n_z,N_jR,d_gridR,a_gridR,z_grid,pi_z,Params,DiscountFactorParamNames,ReturnFnR,jequaloneDistR,vfoptionsR,simoptionsR);
end % doPart(14)

%% ===== doPart(15): riskyasset refusals =====
if doPart(15)==1
    fprintf('\n===== doPart(15): riskyasset refusals =====\n')
    EstimFHorzMLEAltEndo_RiskyAsset_Refusals(n_dR,n_aR,n_z,N_jR,d_gridR,a_gridR,z_grid,pi_z,Params,DiscountFactorParamNames,ReturnFnR,jequaloneDistR,vfoptionsR,simoptionsR);
end % doPart(15)

%% ===== doPart(16): riskyasset point estimates =====
if doPart(16)==1
    fprintf('\n===== doPart(16): riskyasset EstimateLifeCycleModel_MaximumLikelihood point estimates of psi and sigma_R (CMA-ES), panel simulated by hand =====\n')
    EstimFHorzMLEAltEndo_RiskyAsset_PointEstimates(n_dR,n_aR,n_z,N_jR,d_gridR,a_gridR,z_grid,pi_z,Params,DiscountFactorParamNames,ReturnFnR,jequaloneDistR,vfoptionsR,simoptionsR);
end % doPart(16)

CoreSummary('../../TestOutput/EstimFHorzMLEAltEndoTestsdiary.txt')
diary off

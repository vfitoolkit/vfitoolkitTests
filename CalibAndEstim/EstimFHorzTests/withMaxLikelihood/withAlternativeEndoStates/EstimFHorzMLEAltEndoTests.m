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
%   doPart(5): refusals: the experienceassetu options, and the alternative endogenous states not yet implemented (one by one)
%   doPart(6): EstimateLifeCycleModel_MaximumLikelihood point estimates of psi and sigma_u (CMA-ES from the truth and from away) on a
%              panel simulated by hand from the model: "close to zero" relative errors, distances in standard errors (informational)
%
% The model of parts 3 to 6 (below): assets a and human capital H (the experience asset), hours h, productivity z; N_j=6;
% H'=((1-delta)*H+alpha*h)*exp(sigma_u*u-sigma_u^2/2), with u N(0,1) on three Gauss-Hermite points, so the shock to H is mean-one
% lognormal with the log s.d. sigma_u a parameter of aprimeFn (that is how a dispersion of u is estimated, u_grid and pi_u being
% fixed inputs).
%
% Parts are independent: the setup, the addpaths and the model preamble all sit OUTSIDE the if-blocks and so always run, and no
% part reads another part's output. Any subset can be run, in any combination. Anything added to this bank later must keep that true.
doPart=[1,1,1,1,1,1];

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
    fprintf('\n===== doPart(5): experienceassetu refusals, and the alternative endogenous states not yet implemented =====\n')
    EstimFHorzMLEAltEndo_ExpAssetu_Refusals(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,ReturnFn,jequaloneDist,vfoptions,simoptions);
end % doPart(5)

%% ===== doPart(6): experienceassetu point estimates =====
if doPart(6)==1
    fprintf('\n===== doPart(6): experienceassetu EstimateLifeCycleModel_MaximumLikelihood point estimates of psi and sigma_u (CMA-ES), panel simulated by hand =====\n')
    EstimFHorzMLEAltEndo_ExpAssetu_PointEstimates(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,ReturnFn,jequaloneDist,vfoptions,simoptions);
end % doPart(6)

CoreSummary('../../TestOutput/EstimFHorzMLEAltEndoTestsdiary.txt')
diary off

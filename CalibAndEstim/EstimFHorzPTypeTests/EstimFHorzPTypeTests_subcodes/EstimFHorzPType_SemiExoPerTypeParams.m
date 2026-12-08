function output=EstimFHorzPType_SemiExoPerTypeParams(n_a,N_j,Names_i,a_grid,Params,DiscountFactorParamNames,AgeWeightParamNames,PTypeDistParamNames)
% EstimFHorzPTypeTests part 12: a semi-exogenous state whose SemiExoStateFn is common to the types but has a parameter that differs
% by type, through EstimateLifeCycleModel_PType_MethodOfMoments.
% Until 2026-12-08 SemiExogShockSetup_FHorz_PType built the transition matrices from the full Parameters, so a per-type parameter of
% the SemiExoStateFn reached CreateVectorFromParams as a structure (error 'Conversion to double from struct is not possible') or as an
% N_i-vector (wrong length), and every PType calibration/estimation with such a model failed before its first evaluation (found by the
% Mahler & Yum (2024) replication, where education and the health type enter the health transition). The plain PType commands slice
% the parameters by type first, so they compute the targets correctly; at the truth the estimator's model moments must then equal them.
% The model is the semi-exogenous employment state of CalibFHorzPTypeTests part 7 (4): search effort d2 in {0,1}, the job-finding
% probability probfindjob, which here differs by type (low 0.7, high 0.5).
%   (a) probfindjob per type as a structure, pension estimated (probfindjob not estimated, so the transitions are built once, before
%       the estimation): at the truth (skipestimation=1) the objective is zero (exact); started at pension 0.3, recovered (close)
%   (b) the same with probfindjob as an N_i-vector over the types: at the truth the objective is zero (exact)
%   (c) probfindjob per type as a structure and estimated (the transitions are rebuilt at every evaluation): at the truth the objective
%       is zero (exact); started at low 0.6, high 0.6, recovered (close)
% Discriminator: the two types' employment profiles must differ (else a setup that used one type's probfindjob for both would pass).
% Each estimation is wrapped so that an error in the plumbing is reported as a failed check rather than ending the bank.

n_d=2; d_grid=[0;1]; % the search-effort decision d2 only (no d1)
n_z=0; z_grid=[]; pi_z=[];
Jr=Params.Jr;
Params.uempbenefit=0.2; Params.searcheffortcost=0.6; Params.problosejob=0.3;
Params.probfindjob=struct(); Params.probfindjob.low=0.7; Params.probfindjob.high=0.5;
vfoptions=struct(); vfoptions.n_semiz=2; vfoptions.semiz_grid=[0;1];
vfoptions.SemiExoStateFn=@(n,nprime,dsemiz,probfindjob,problosejob) CoreFHorzSetup_SemiExoStateFn(n,nprime,dsemiz,probfindjob,problosejob);
simoptions=struct(); simoptions.n_semiz=vfoptions.n_semiz; simoptions.semiz_grid=vfoptions.semiz_grid; simoptions.SemiExoStateFn=vfoptions.SemiExoStateFn; simoptions.d_grid=d_grid;
simoptions_full=simoptions; simoptions_full.whichstats=ones(1,7);
ReturnFn=@(d2,aprime,a,semiz,r,w,kappa_j_pt,sigma,agej,Jr,pension,uempbenefit,searcheffortcost) ReturnFn_nod1_noz_noe_semiz(d2,aprime,a,semiz,r,w,kappa_j_pt,sigma,agej,Jr,pension,uempbenefit,searcheffortcost);
FnsToEvaluate.assets=@(d2,aprime,a,semiz) a;
FnsToEvaluate.employed=@(d2,aprime,a,semiz) semiz;
jequaloneDist=zeros(n_a,2,'gpuArray'); jequaloneDist(1,2)=1; % no assets, employed
estimoptions=struct(); estimoptions.verbose=0;
estimoptions_s=estimoptions; estimoptions_s.skipestimation=1;

%% The targets, from the plain PType commands at the truth
ran=0;
try
    [~,Policy]=ValueFnIter_Case1_FHorz_PType(n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,vfoptions);
    StationaryDist=StationaryDist_Case1_FHorz_PType(jequaloneDist,AgeWeightParamNames,PTypeDistParamNames,Policy,n_d,n_a,n_z,N_j,Names_i,pi_z,Params,simoptions);
    LCPFull=LifeCycleProfiles_FHorz_Case1_PType(StationaryDist,Policy,FnsToEvaluate,Params,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,simoptions_full);
    ran=1;
catch err
    fprintf('SemiExoPerTypeParams PType: the model solve or the stats commands errored with: %s \n',[err.message,' [in ',err.stack(1).name,' line ',num2str(err.stack(1).line),']'])
end
fprintf('SemiExoPerTypeParams PType: the model with a per-type SemiExoStateFn parameter solved and its stats ran, did not run, this should be zero: %.3e \n',1-ran)
if ran==0
    output=struct();
    return
end
TM=struct();
t=gather(LCPFull.employed.low.Mean); t(Jr:end)=NaN; TM.AgeConditionalStats.employed.low.Mean=t;
t=gather(LCPFull.employed.high.Mean); t(Jr:end)=NaN; TM.AgeConditionalStats.employed.high.Mean=t;
TM.AgeConditionalStats.assets.low.Mean=gather(LCPFull.assets.low.Mean);
TM.AgeConditionalStats.assets.high.Mean=gather(LCPFull.assets.high.Mean);
nT=2*(Jr-1)+2*N_j;
W=eye(nT); Omega=diag(0.01*(1+(1:nT)'/nT));
% Discriminator: the types' employment differs
typediff=max(abs(gather(LCPFull.employed.low.Mean(1:Jr-1))-gather(LCPFull.employed.high.Mean(1:Jr-1))));
fprintf('SemiExoPerTypeParams PType: the two types'' employment profiles differ (max abs difference %.3e), identical, this should be zero: %.3e \n',typediff,double(typediff<1e-3))

%% (a) probfindjob per type as a structure, pension estimated
objv=NaN; ran=0;
try
    [~,~,estsummary]=EstimateLifeCycleModel_PType_MethodOfMoments({'pension'},TM,W,Omega,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,jequaloneDist,AgeWeightParamNames,PTypeDistParamNames,[],FnsToEvaluate,estimoptions_s,vfoptions,simoptions);
    ran=1; objv=estsummary.objectivefnval;
catch err
    fprintf('SemiExoPerTypeParams PType (a) probfindjob a structure, pension, skipestimation at the truth: the estimation errored with: %s \n',[err.message,' [in ',err.stack(1).name,' line ',num2str(err.stack(1).line),']'])
end
fprintf('SemiExoPerTypeParams PType (a) probfindjob a structure over the types (not estimated), pension, skipestimation at the truth: did not run, this should be zero: %.3e; objective, this should be zero: %.3e \n',1-ran,objv)
objv=NaN; perr=NaN; tt=NaN; ran=0;
try
    Params_start=Params; Params_start.pension=0.3;
    t0=tic;
    [EstimParams,~,estsummary]=EstimateLifeCycleModel_PType_MethodOfMoments({'pension'},TM,W,Omega,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params_start,DiscountFactorParamNames,jequaloneDist,AgeWeightParamNames,PTypeDistParamNames,[],FnsToEvaluate,estimoptions,vfoptions,simoptions);
    tt=toc(t0); ran=1; objv=estsummary.objectivefnval; perr=abs(EstimParams.pension-Params.pension);
catch err
    fprintf('SemiExoPerTypeParams PType (a) probfindjob a structure, pension started at 0.3: the estimation errored with: %s \n',[err.message,' [in ',err.stack(1).name,' line ',num2str(err.stack(1).line),']'])
end
fprintf('SemiExoPerTypeParams PType (a) probfindjob a structure over the types (not estimated), pension started at 0.3 (truth %.2f) (%.1f s), objective %.3e: did not run, this should be zero: %.3e; pension error, this should be close to zero: %.3e \n',Params.pension,tt,objv,1-ran,perr)

%% (b) probfindjob as an N_i-vector over the types, pension estimated, at the truth
Params_b=Params; Params_b.probfindjob=[0.7;0.5]; % N_i-by-1, in Names_i order (low, high)
objv=NaN; ran=0;
try
    [~,~,estsummary]=EstimateLifeCycleModel_PType_MethodOfMoments({'pension'},TM,W,Omega,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params_b,DiscountFactorParamNames,jequaloneDist,AgeWeightParamNames,PTypeDistParamNames,[],FnsToEvaluate,estimoptions_s,vfoptions,simoptions);
    ran=1; objv=estsummary.objectivefnval;
catch err
    fprintf('SemiExoPerTypeParams PType (b) probfindjob an N_i-vector, pension, skipestimation at the truth: the estimation errored with: %s \n',[err.message,' [in ',err.stack(1).name,' line ',num2str(err.stack(1).line),']'])
end
fprintf('SemiExoPerTypeParams PType (b) probfindjob an N_i-vector over the types (not estimated), pension, skipestimation at the truth: did not run, this should be zero: %.3e; objective, this should be zero: %.3e \n',1-ran,objv)

%% (c) probfindjob per type as a structure, estimated
objv=NaN; ran=0;
try
    [~,~,estsummary]=EstimateLifeCycleModel_PType_MethodOfMoments({'probfindjob'},TM,W,Omega,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,jequaloneDist,AgeWeightParamNames,PTypeDistParamNames,[],FnsToEvaluate,estimoptions_s,vfoptions,simoptions);
    ran=1; objv=estsummary.objectivefnval;
catch err
    fprintf('SemiExoPerTypeParams PType (c) probfindjob a structure, estimated, skipestimation at the truth: the estimation errored with: %s \n',[err.message,' [in ',err.stack(1).name,' line ',num2str(err.stack(1).line),']'])
end
fprintf('SemiExoPerTypeParams PType (c) probfindjob a structure over the types, estimated, skipestimation at the truth: did not run, this should be zero: %.3e; objective, this should be zero: %.3e \n',1-ran,objv)
objv=NaN; perr=NaN; tt=NaN; ran=0;
try
    Params_start=Params; Params_start.probfindjob.low=0.6; Params_start.probfindjob.high=0.6;
    t0=tic;
    [EstimParams,~,estsummary]=EstimateLifeCycleModel_PType_MethodOfMoments({'probfindjob'},TM,W,Omega,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params_start,DiscountFactorParamNames,jequaloneDist,AgeWeightParamNames,PTypeDistParamNames,[],FnsToEvaluate,estimoptions,vfoptions,simoptions);
    tt=toc(t0); ran=1; objv=estsummary.objectivefnval;
    perr=max(abs([EstimParams.probfindjob.low-0.7; EstimParams.probfindjob.high-0.5]));
catch err
    fprintf('SemiExoPerTypeParams PType (c) probfindjob a structure, started at 0.6 and 0.6: the estimation errored with: %s \n',[err.message,' [in ',err.stack(1).name,' line ',num2str(err.stack(1).line),']'])
end
fprintf('SemiExoPerTypeParams PType (c) probfindjob a structure over the types, estimated, started at low 0.6, high 0.6 (truth 0.7, 0.5) (%.1f s), objective %.3e: did not run, this should be zero: %.3e; max probfindjob error, this should be close to zero: %.3e \n',tt,objv,1-ran,perr)

output=struct();
end

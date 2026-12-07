function output=EstimFHorzPTypeMLEAltEndo_ExpAssetu_Estimator(n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,PTypeDistParamNames,ReturnFn,jequaloneDist,vfoptions,simoptions)
% doPart(3): EstimateLifeCycleModel_PType_MaximumLikelihood at the truth with estimoptions.skipestimation=1, with experienceassetu,
% estimating psi (a ReturnFn parameter, common to the types), alpha (an aprimeFn parameter, a structure over the types, so two blocks)
% and sigma_u (an aprimeFn parameter, common). Every reported number recomputed from direct ValueFnIter_Case1_FHorz_PType +
% LogLikelihood_FHorz_PType calls at the parameter vector, in its block order [psi; alpha of the first type; alpha of the second type;
% sigma_u]:
%   (a) LogL, LogLi and PTypePosterior at the estimate vs direct; the parameter vector vs the truth
%   (b) the individual log-likelihoods at the reported up/down parameter vectors vs direct, and the scores vs centered differences
%   (c) OPG=Scores'*Scores, the gradient vs the sum of the scores; the standard errors in the per-type layout vs sqrt(diag(inv(OPG)))
%   (d) the score of every parameter is not zero (psi, each type's alpha, sigma_u all move the likelihood), and the OPG is not
%       singular (rcond)
% The data: a deterministic panel from the two types' mean profiles (individuals alternate between them), not simulated. Hours are
% observed (misclassified).
% The checks are at the epsilon1000000 step (eedefault=4, a 1.5% relative step). The policy is on a grid (hours take three values),
% so the likelihood is a step function of psi: at the epsilon10000 step (1.5e-4 relative) no hours choice flips, psi's score was
% exactly zero and the OPG singular (RCOND 7e-26, s.e. of psi 1e11). The 1.5% step crosses flips, so every score is non-zero.

Params.sig_y=0.1; Params.sig_a=0.3; Params.pmis=0.1;
FnsToEvaluate.earn=@(h,aprime,a,H,z,e,w) w*H*z*e*h;
FnsToEvaluate.assets=@(h,aprime,a,H,z,e) a;
FnsToEvaluate.hours=@(h,aprime,a,H,z,e) h;
MeasurementError.earn.distribution='normal'; MeasurementError.earn.type='log'; MeasurementError.earn.sigma='sig_y';
MeasurementError.assets.distribution='normal'; MeasurementError.assets.sigma='sig_a';
MeasurementError.hours.distribution='misclassified'; MeasurementError.hours.misclassification='uniform'; MeasurementError.hours.misclassprob='pmis'; MeasurementError.hours.values=d_grid;
N_i=length(Names_i);
N_s=prod(n_a)*prod(n_z)*prod(simoptions.n_e);

vfoptions.experienceassetu=1;
vfoptions.aprimeFn=@(h,H,u,delta,alpha,sigma_u) ((1-delta)*H+alpha*h)*exp(sigma_u*u-sigma_u^2/2);
vfoptions.n_u=3;
vfoptions.u_grid=[-sqrt(3);0;sqrt(3)]; % three-point Gauss-Hermite for N(0,1)
vfoptions.pi_u=[1/6;2/3;1/6];
simoptions.experienceassetu=vfoptions.experienceassetu;
simoptions.aprimeFn=vfoptions.aprimeFn;
simoptions.n_u=vfoptions.n_u; simoptions.u_grid=vfoptions.u_grid; simoptions.pi_u=vfoptions.pi_u;

%% The data: from the two types' mean profiles
[~,Policy]=ValueFnIter_Case1_FHorz_PType(n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,vfoptions);
meanearn=zeros(N_i,N_j); meanassets=zeros(N_i,N_j);
for ii=1:N_i
    P=Params; P.alpha=Params.alpha.(Names_i{ii});
    DataP=struct(); DataP.assets=NaN(1,N_j); DataP.agej0=1;
    MEP=struct(); MEP.assets.sigma='sig_a';
    [~,~,~,PopDist]=LogLikelihood_FHorz(DataP,MEP,jequaloneDist,Policy.(Names_i{ii}),FnsToEvaluate,P,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,simoptions);
    ValuesOnGrid=EvalFnOnAgentDist_ValuesOnGrid_FHorz_Case1(Policy.(Names_i{ii}),FnsToEvaluate,P,[],n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,simoptions);
    PD=reshape(gather(PopDist),[N_s,N_j]);
    meanearn(ii,:)=sum(PD.*reshape(gather(ValuesOnGrid.earn),[N_s,N_j]),1);
    meanassets(ii,:)=sum(PD.*reshape(gather(ValuesOnGrid.assets),[N_s,N_j]),1);
end
N=60;
datatype=mod((1:1:N)',2)+1;
Data.agej0=ones(N,1);
Data.earn=zeros(N,N_j); Data.assets=zeros(N,N_j); Data.hours=zeros(N,N_j);
for ii=1:N
    for jj=1:N_j
        Data.earn(ii,jj)=meanearn(datatype(ii),jj)*exp(0.15*sin(3*ii+2*jj));
        Data.assets(ii,jj)=meanassets(datatype(ii),jj)+0.4*sin(ii+3*jj);
        Data.hours(ii,jj)=d_grid(mod(ii+2*jj+datatype(ii),n_d)+1);
    end
end
Data.earn(2,3)=NaN; Data.assets(5,1)=NaN;

%% The estimation command at the truth
EstimParamNames={'psi','alpha','sigma_u'};
estimoptions.verbose=0;
estimoptions.skipestimation=1;
estimoptions.eedefault=4; % the checks below are at the epsilon1000000 step (see the header: at epsilon10000 psi's score is zero)
[EstimParams,~,estsummary]=EstimateLifeCycleModel_PType_MaximumLikelihood(EstimParamNames,Data,MeasurementError,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,jequaloneDist,PTypeDistParamNames,[],FnsToEvaluate,estimoptions,vfoptions,simoptions);
K=4;
x=[Params.psi; Params.alpha.(Names_i{1}); Params.alpha.(Names_i{2}); Params.sigma_u];
dc=estsummary.doublechecks.epsilon1000000;
xe=dc.estimparamsvec;

%% (a)
[~,LogLi0,Post0]=LogLikelihood_FHorz_PType(Data,MeasurementError,jequaloneDist,PTypeDistParamNames,Policy,FnsToEvaluate,Params,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,simoptions);
LogLi0=gather(LogLi0);
fprintf('PTypeExpAssetuEstimator (a) LogL vs direct, this should be zero: %.3e; LogLi, this should be zero: %.3e; PTypePosterior, this should be zero: %.3e \n',abs(estsummary.LogL-sum(LogLi0)),CoreMaxAbs(estsummary.LogLi-LogLi0),CoreMaxAbs(estsummary.PTypePosterior-gather(Post0)))
fprintf('PTypeExpAssetuEstimator (a) the parameter vector of the estimation vs the truth in block order, this should be zero: %.3e; EstimParams.alpha by type vs the truth, this should be zero: %.3e \n',CoreMaxAbs(xe-x),CoreMaxAbs([EstimParams.alpha.(Names_i{1});EstimParams.alpha.(Names_i{2})]-x(2:3)))

%% (b) the scores
LogLi_up=zeros(N,K); LogLi_down=zeros(N,K);
for pp=1:K
    for updown=1:2
        vec=xe;
        if updown==1
            vec(pp)=dc.estimparamsvecup(pp);
        else
            vec(pp)=dc.estimparamsvecdown(pp);
        end
        P=Params; P.psi=vec(1); P.alpha.(Names_i{1})=vec(2); P.alpha.(Names_i{2})=vec(3); P.sigma_u=vec(4);
        [~,Pol]=ValueFnIter_Case1_FHorz_PType(n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,ReturnFn,P,DiscountFactorParamNames,vfoptions);
        [~,temp]=LogLikelihood_FHorz_PType(Data,MeasurementError,jequaloneDist,PTypeDistParamNames,Pol,FnsToEvaluate,P,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,simoptions);
        if updown==1
            LogLi_up(:,pp)=gather(temp);
        else
            LogLi_down(:,pp)=gather(temp);
        end
    end
end
Shand=(LogLi_up-LogLi_down)./((dc.estimparamsvecup-dc.estimparamsvecdown)');
fprintf('PTypeExpAssetuEstimator (b) LogLi at the up steps vs direct, this should be zero: %.3e; at the down steps, this should be zero: %.3e \n',CoreMaxAbs(dc.LogLi_up-LogLi_up),CoreMaxAbs(dc.LogLi_down-LogLi_down))
fprintf('PTypeExpAssetuEstimator (b) Scores vs centered differences of direct calls, this should be zero: %.3e (relative to the largest score %.3e) \n',CoreMaxAbs(estsummary.variousmatrices.Scores-Shand),max(abs(Shand(:))))

%% (c) OPG, the gradient, the per-type layout of the standard errors
S=estsummary.variousmatrices.Scores;
fprintf('PTypeExpAssetuEstimator (c) OPG vs Scores''*Scores, this should be zero: %.3e; gradient vs sum of the scores, this should be zero: %.3e \n',CoreMaxAbs(estsummary.variousmatrices.OPG-S'*S),CoreMaxAbs(estsummary.gradient-sum(S,1)'))
sd=sqrt(diag(inv(S'*S)));
sdrep=[estsummary.EstimParamsStdDev.psi; estsummary.EstimParamsStdDev.alpha.(Names_i{1}); estsummary.EstimParamsStdDev.alpha.(Names_i{2}); estsummary.EstimParamsStdDev.sigma_u];
fprintf('PTypeExpAssetuEstimator (c) EstimParamsStdDev (alpha a structure over the types) vs sqrt(diag(inv(OPG))), this should be zero: %.3e \n',CoreMaxAbs(sdrep-sd))
fprintf('PTypeExpAssetuEstimator (c) standard errors (OPG): psi %.5f, alpha by type %.5f and %.5f, sigma_u %.5f (informational) \n',sd(1),sd(2),sd(3),sd(4))

%% (d) every parameter moves the likelihood; the OPG is not singular
fprintf('PTypeExpAssetuEstimator (d) largest |score| of psi, this should NOT be zero: %.3e; of sigma_u, this should NOT be zero: %.3e \n',max(abs(S(:,1))),max(abs(S(:,4))))
fprintf('PTypeExpAssetuEstimator (d) largest |score| of alpha of the first type, this should NOT be zero: %.3e; of the second type, this should NOT be zero: %.3e \n',max(abs(S(:,2))),max(abs(S(:,3))))
fprintf('PTypeExpAssetuEstimator (d) rcond of the OPG, this should NOT be zero: %.3e \n',rcond(S'*S))

output.Scores=S;
end

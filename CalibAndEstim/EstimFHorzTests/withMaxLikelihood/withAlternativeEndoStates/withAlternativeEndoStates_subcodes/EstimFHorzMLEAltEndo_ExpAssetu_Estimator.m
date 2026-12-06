function output=EstimFHorzMLEAltEndo_ExpAssetu_Estimator(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,ReturnFn,jequaloneDist,vfoptions,simoptions)
% doPart(4): EstimateLifeCycleModel_MaximumLikelihood on the bank's experienceassetu model at the truth with
% estimoptions.skipestimation=1 (no optimizer), estimating a ReturnFn parameter (psi) and a parameter of aprimeFn (sigma_u, the
% s.d. of the log of the multiplicative human capital shock), so that every reported number can be recomputed from direct calls:
%   (a) LogL and LogLi at the estimate vs a direct solve + LogLikelihood_FHorz
%   (b) the individual log-likelihoods at the reported up/down parameter vectors vs direct calls, and the scores vs centered
%       differences of them (the sigma_u steps change the likelihood only through the transition of the experience asset)
%   (c) OPG=Scores'*Scores, the gradient vs the sum of the scores
%   (d) the sigma_u score is not zero (the estimator really does change aprimeFn's parameter)
% The data are a deterministic panel built from the model's mean profiles (not simulated); the identities hold for any data.

Params.sig_y=0.1; Params.sig_a=0.3;
FnsToEvaluate.earn=@(h,aprime,a,H,z,w) w*H*z*h;
FnsToEvaluate.assets=@(h,aprime,a,H,z) a;
MeasurementError.earn.distribution='normal'; MeasurementError.earn.type='log'; MeasurementError.earn.sigma='sig_y';
MeasurementError.assets.distribution='normal'; MeasurementError.assets.sigma='sig_a';

[~,Policy]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptions);
[~,~,~,PopDist]=LogLikelihood_FHorz(struct('assets',NaN(1,N_j),'agej0',1),struct('assets',struct('sigma','sig_a')),jequaloneDist,Policy,FnsToEvaluate,Params,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,simoptions);
ValuesOnGrid=EvalFnOnAgentDist_ValuesOnGrid_FHorz_Case1(Policy,FnsToEvaluate,Params,[],n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,simoptions);
N_s=prod(n_a)*prod(n_z);
PD=reshape(gather(PopDist),[N_s,N_j]);
meanearn=sum(PD.*reshape(gather(ValuesOnGrid.earn),[N_s,N_j]),1);
meanassets=sum(PD.*reshape(gather(ValuesOnGrid.assets),[N_s,N_j]),1);
N=40;
Data.agej0=ones(N,1);
Data.earn=zeros(N,N_j); Data.assets=zeros(N,N_j);
for ii=1:N
    for jj=1:N_j
        Data.earn(ii,jj)=meanearn(jj)*exp(0.15*sin(3*ii+2*jj));
        Data.assets(ii,jj)=meanassets(jj)+0.4*sin(ii+3*jj);
    end
end
Data.earn(2,3)=NaN; Data.assets(5,1)=NaN;

EstimParamNames={'psi','sigma_u'};
estimoptions.verbose=0;
estimoptions.skipestimation=1;
estimoptions.eedefault=3; % the checks below are at the epsilon10000 step
[EstimParams,~,estsummary]=EstimateLifeCycleModel_MaximumLikelihood(EstimParamNames,Data,MeasurementError,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,jequaloneDist,[],FnsToEvaluate,estimoptions,vfoptions,simoptions);
K=2;

%% (a)
[LogLhand,LogLihand]=LogLikelihood_FHorz(Data,MeasurementError,jequaloneDist,Policy,FnsToEvaluate,Params,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,simoptions);
fprintf('Estimator (a) LogL at the estimate vs direct, this should be zero: %.3e; LogLi, this should be zero: %.3e \n',abs(estsummary.LogL-gather(LogLhand)),CoreMaxAbs(estsummary.LogLi-gather(LogLihand)))
fprintf('Estimator (a) EstimParams vs the truth (skipestimation), this should be zero: %.3e \n',CoreMaxAbs([EstimParams.psi-Params.psi; EstimParams.sigma_u-Params.sigma_u]))

%% (b) the scores
dc=estsummary.doublechecks.epsilon10000;
LogLi_up=zeros(N,K); LogLi_down=zeros(N,K);
for pp=1:K
    for updown=1:2
        if updown==1
            vec=dc.estimparamsvec; vec(pp)=dc.estimparamsvecup(pp);
        else
            vec=dc.estimparamsvec; vec(pp)=dc.estimparamsvecdown(pp);
        end
        P=Params; P.psi=vec(1); P.sigma_u=vec(2);
        [~,Pol]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,P,DiscountFactorParamNames,[],vfoptions);
        [~,temp]=LogLikelihood_FHorz(Data,MeasurementError,jequaloneDist,Pol,FnsToEvaluate,P,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,simoptions);
        if updown==1
            LogLi_up(:,pp)=gather(temp);
        else
            LogLi_down(:,pp)=gather(temp);
        end
    end
end
Shand=(LogLi_up-LogLi_down)./((dc.estimparamsvecup-dc.estimparamsvecdown)');
fprintf('Estimator (b) LogLi at the up steps vs direct, this should be zero: %.3e; at the down steps, this should be zero: %.3e \n',CoreMaxAbs(dc.LogLi_up-LogLi_up),CoreMaxAbs(dc.LogLi_down-LogLi_down))
fprintf('Estimator (b) Scores vs centered differences of direct calls, this should be zero: %.3e (relative to the largest score %.3e) \n',CoreMaxAbs(estsummary.variousmatrices.Scores-Shand),max(abs(Shand(:))))

%% (c) OPG and the gradient
S=estsummary.variousmatrices.Scores;
fprintf('Estimator (c) OPG vs Scores''*Scores, this should be zero: %.3e; gradient vs sum of the scores, this should be zero: %.3e \n',CoreMaxAbs(estsummary.variousmatrices.OPG-S'*S),CoreMaxAbs(estsummary.gradient-sum(S,1)'))
fprintf('Estimator (c) standard errors (OPG): psi %.5f, sigma_u %.5f (informational) \n',estsummary.EstimParamsStdDev.psi,estsummary.EstimParamsStdDev.sigma_u)

%% (d) sigma_u moves the likelihood
fprintf('Estimator (d) largest |score| of sigma_u, this should NOT be zero: %.3e \n',max(abs(S(:,2))))

output.Scores=S;
end

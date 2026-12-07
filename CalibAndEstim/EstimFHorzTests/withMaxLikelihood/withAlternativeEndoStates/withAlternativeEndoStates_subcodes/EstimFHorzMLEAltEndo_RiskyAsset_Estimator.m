function output=EstimFHorzMLEAltEndo_RiskyAsset_Estimator(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,ReturnFn,jequaloneDist,vfoptions,simoptions)
% doPart(14): EstimateLifeCycleModel_MaximumLikelihood on the bank's risky-asset model at the truth with
% estimoptions.skipestimation=1 (no optimizer), estimating a ReturnFn parameter (psi) and a parameter of aprimeFn (sigma_R, the s.d.
% of the log of the gross risky return), so that every reported number can be recomputed from direct calls:
%   (a) LogL and LogLi at the estimate vs a direct solve + LogLikelihood_FHorz; the parameters vs the truth
%   (b) the individual log-likelihoods at the reported up/down parameter vectors vs direct calls, and the scores vs centered
%       differences of them
%   (c) OPG=Scores'*Scores, the gradient vs the sum of the scores
%   (d) every score is not zero, and the OPG is not singular (rcond)
% The checks are at the epsilon1000000 step (eedefault=4, a 1.5% relative step): the policy is on a grid, so the likelihood is a
% step function of the parameters, and at the epsilon10000 step no choice may flip (a score of exactly zero).
% The data are a deterministic panel built from the model's mean profiles (not simulated); the identities hold for any data. Hours
% and the risky share are observed (misclassified), earnings and wealth with normal measurement error.

Params.sig_y=0.1; Params.sig_a=0.3; Params.pmis=0.1;
FnsToEvaluate.earn=@(h,share,sav,a1prime,a1,a2,z,w) w*z*h;
FnsToEvaluate.wealth=@(h,share,sav,a1prime,a1,a2,z) a1+a2;
FnsToEvaluate.hours=@(h,share,sav,a1prime,a1,a2,z) h;
FnsToEvaluate.riskyshare=@(h,share,sav,a1prime,a1,a2,z) share;
MeasurementError.earn.distribution='normal'; MeasurementError.earn.type='log'; MeasurementError.earn.sigma='sig_y';
MeasurementError.wealth.distribution='normal'; MeasurementError.wealth.sigma='sig_a';
MeasurementError.hours.distribution='misclassified'; MeasurementError.hours.misclassprob='pmis'; MeasurementError.hours.values=d_grid(1:n_d(1));
MeasurementError.riskyshare.distribution='misclassified'; MeasurementError.riskyshare.misclassprob='pmis'; MeasurementError.riskyshare.values=d_grid(n_d(1)+1:n_d(1)+n_d(2));

[~,Policy]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptions);
[~,~,~,PopDist]=LogLikelihood_FHorz(struct('wealth',NaN(1,N_j),'agej0',1),struct('wealth',struct('sigma','sig_a')),jequaloneDist,Policy,FnsToEvaluate,Params,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,simoptions);
ValuesOnGrid=EvalFnOnAgentDist_ValuesOnGrid_FHorz_Case1(Policy,FnsToEvaluate,Params,[],n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,simoptions);
N_s=prod(n_a)*prod(n_z);
PD=reshape(gather(PopDist),[N_s,N_j]);
meanearn=sum(PD.*reshape(gather(ValuesOnGrid.earn),[N_s,N_j]),1);
meanwealth=sum(PD.*reshape(gather(ValuesOnGrid.wealth),[N_s,N_j]),1);
hgrid=d_grid(1:n_d(1)); sgrid=d_grid(n_d(1)+1:n_d(1)+n_d(2));
N=40;
Data.agej0=ones(N,1);
Data.earn=zeros(N,N_j); Data.wealth=zeros(N,N_j); Data.hours=zeros(N,N_j); Data.riskyshare=zeros(N,N_j);
for ii=1:N
    for jj=1:N_j
        Data.earn(ii,jj)=meanearn(jj)*exp(0.15*sin(3*ii+2*jj));
        Data.wealth(ii,jj)=meanwealth(jj)+0.4*sin(ii+3*jj);
        Data.hours(ii,jj)=hgrid(mod(ii+2*jj,n_d(1))+1);
        Data.riskyshare(ii,jj)=sgrid(mod(2*ii+jj,n_d(2))+1);
    end
end
Data.earn(2,3)=NaN; Data.wealth(5,1)=NaN; Data.riskyshare(7,2)=NaN;

EstimParamNames={'psi','sigma_R'};
estimoptions.verbose=0;
estimoptions.skipestimation=1;
estimoptions.eedefault=4; % the checks below are at the epsilon1000000 step (see the header)
[EstimParams,~,estsummary]=EstimateLifeCycleModel_MaximumLikelihood(EstimParamNames,Data,MeasurementError,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,jequaloneDist,[],FnsToEvaluate,estimoptions,vfoptions,simoptions);
K=2;

%% (a)
[LogLhand,LogLihand]=LogLikelihood_FHorz(Data,MeasurementError,jequaloneDist,Policy,FnsToEvaluate,Params,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,simoptions);
fprintf('RiskyEstimator (a) LogL at the estimate vs direct, this should be zero: %.3e; LogLi, this should be zero: %.3e \n',abs(estsummary.LogL-gather(LogLhand)),CoreMaxAbs(estsummary.LogLi-gather(LogLihand)))
fprintf('RiskyEstimator (a) EstimParams vs the truth (skipestimation), this should be zero: %.3e \n',CoreMaxAbs([EstimParams.psi-Params.psi; EstimParams.sigma_R-Params.sigma_R]))

%% (b) the scores
dc=estsummary.doublechecks.epsilon1000000;
LogLi_up=zeros(N,K); LogLi_down=zeros(N,K);
for pp=1:K
    for updown=1:2
        if updown==1
            vec=dc.estimparamsvec; vec(pp)=dc.estimparamsvecup(pp);
        else
            vec=dc.estimparamsvec; vec(pp)=dc.estimparamsvecdown(pp);
        end
        P=Params; P.psi=vec(1); P.sigma_R=vec(2);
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
fprintf('RiskyEstimator (b) LogLi at the up steps vs direct, this should be zero: %.3e; at the down steps, this should be zero: %.3e \n',CoreMaxAbs(dc.LogLi_up-LogLi_up),CoreMaxAbs(dc.LogLi_down-LogLi_down))
fprintf('RiskyEstimator (b) Scores vs centered differences of direct calls, this should be zero: %.3e (relative to the largest score %.3e) \n',CoreMaxAbs(estsummary.variousmatrices.Scores-Shand),max(abs(Shand(:))))

%% (c) OPG and the gradient
S=estsummary.variousmatrices.Scores;
fprintf('RiskyEstimator (c) OPG vs Scores''*Scores, this should be zero: %.3e; gradient vs sum of the scores, this should be zero: %.3e \n',CoreMaxAbs(estsummary.variousmatrices.OPG-S'*S),CoreMaxAbs(estsummary.gradient-sum(S,1)'))
fprintf('RiskyEstimator (c) standard errors (OPG): psi %.5f, sigma_R %.5f (informational) \n',estsummary.EstimParamsStdDev.psi,estsummary.EstimParamsStdDev.sigma_R)

%% (d) every parameter moves the likelihood; the OPG is not singular
fprintf('RiskyEstimator (d) largest |score| of psi, this should NOT be zero: %.3e; of sigma_R, this should NOT be zero: %.3e \n',max(abs(S(:,1))),max(abs(S(:,2))))
fprintf('RiskyEstimator (d) rcond of the OPG, this should NOT be zero: %.3e \n',rcond(S'*S))

output.Scores=S;
end

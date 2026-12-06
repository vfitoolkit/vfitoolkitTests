function output=EstimFHorzMLEAltEndo_ExpAsset_Estimator(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,ReturnFn,jequaloneDist,vfoptions,simoptions)
% doPart(10): EstimateLifeCycleModel_MaximumLikelihood at the truth (skipestimation=1) on the bank's model with z and e, with
% experienceassetz (H'=((1-delta)*H+alpha*h)*z) and with experienceassete (H'=((1-delta)*H+alpha*h)*e), estimating a ReturnFn
% parameter (psi) and an aprimeFn parameter (alpha). Inside the estimation command LogLikelihood_FHorz gets the shock grids already
% set up (z_gridvals_J, and e_gridvals_J in simoptions), which is a different route to the grids that aprimeFn reads than the one
% the other parts use. As doPart(4):
%   (a) LogL and LogLi at the estimate vs a direct solve + LogLikelihood_FHorz
%   (b) the individual log-likelihoods at the reported up/down parameter vectors vs direct calls, and the scores vs centered
%       differences of them
%   (c) OPG=Scores'*Scores, the gradient vs the sum of the scores
%   (d) the alpha score is not zero
% The data are a deterministic panel built from the model's mean profiles (not simulated); the identities hold for any data.

Params.sig_y=0.1; Params.sig_a=0.3;
FnsToEvaluate.earn=@(h,aprime,a,H,z,e,w) w*H*z*e*h;
FnsToEvaluate.assets=@(h,aprime,a,H,z,e) a;
MeasurementError.earn.distribution='normal'; MeasurementError.earn.type='log'; MeasurementError.earn.sigma='sig_y';
MeasurementError.assets.distribution='normal'; MeasurementError.assets.sigma='sig_a';
N_s=prod(n_a)*prod(n_z)*prod(simoptions.n_e);

exptypes={'experienceassetz','experienceassete'};
aprimeFns={@(h,H,z,delta,alpha) ((1-delta)*H+alpha*h)*z, @(h,H,e,delta,alpha) ((1-delta)*H+alpha*h)*e};
for tt=1:length(exptypes)
    vfoptionsT=vfoptions; vfoptionsT.(exptypes{tt})=1; vfoptionsT.aprimeFn=aprimeFns{tt};
    simoptionsT=simoptions; simoptionsT.(exptypes{tt})=1; simoptionsT.aprimeFn=aprimeFns{tt};
    [~,Policy]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptionsT);
    DataP.assets=NaN(1,N_j); DataP.agej0=1;
    MEP.assets.sigma='sig_a';
    [~,~,~,PopDist]=LogLikelihood_FHorz(DataP,MEP,jequaloneDist,Policy,FnsToEvaluate,Params,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,simoptionsT);
    ValuesOnGrid=EvalFnOnAgentDist_ValuesOnGrid_FHorz_Case1(Policy,FnsToEvaluate,Params,[],n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,simoptionsT);
    PD=reshape(gather(PopDist),[N_s,N_j]);
    meanearn=sum(PD.*reshape(gather(ValuesOnGrid.earn),[N_s,N_j]),1);
    meanassets=sum(PD.*reshape(gather(ValuesOnGrid.assets),[N_s,N_j]),1);
    N=40;
    clear Data
    Data.agej0=ones(N,1);
    Data.earn=zeros(N,N_j); Data.assets=zeros(N,N_j);
    for ii=1:N
        for jj=1:N_j
            Data.earn(ii,jj)=meanearn(jj)*exp(0.15*sin(3*ii+2*jj));
            Data.assets(ii,jj)=meanassets(jj)+0.4*sin(ii+3*jj);
        end
    end
    Data.earn(2,3)=NaN; Data.assets(5,1)=NaN;

    EstimParamNames={'psi','alpha'};
    estimoptions=struct();
    estimoptions.verbose=0;
    estimoptions.skipestimation=1;
    estimoptions.eedefault=3; % the checks below are at the epsilon10000 step
    [EstimParams,~,estsummary]=EstimateLifeCycleModel_MaximumLikelihood(EstimParamNames,Data,MeasurementError,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,jequaloneDist,[],FnsToEvaluate,estimoptions,vfoptionsT,simoptionsT);
    K=2;

    % (a)
    [LogLhand,LogLihand]=LogLikelihood_FHorz(Data,MeasurementError,jequaloneDist,Policy,FnsToEvaluate,Params,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,simoptionsT);
    fprintf('EstimatorExpAsset (%s) (a) LogL at the estimate vs direct, this should be zero: %.3e; LogLi, this should be zero: %.3e \n',exptypes{tt},abs(estsummary.LogL-gather(LogLhand)),CoreMaxAbs(estsummary.LogLi-gather(LogLihand)))
    fprintf('EstimatorExpAsset (%s) (a) EstimParams vs the truth (skipestimation), this should be zero: %.3e \n',exptypes{tt},CoreMaxAbs([EstimParams.psi-Params.psi; EstimParams.alpha-Params.alpha]))

    % (b) the scores
    dc=estsummary.doublechecks.epsilon10000;
    LogLi_up=zeros(N,K); LogLi_down=zeros(N,K);
    for pp=1:K
        for updown=1:2
            if updown==1
                vec=dc.estimparamsvec; vec(pp)=dc.estimparamsvecup(pp);
            else
                vec=dc.estimparamsvec; vec(pp)=dc.estimparamsvecdown(pp);
            end
            P=Params; P.psi=vec(1); P.alpha=vec(2);
            [~,Pol]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,P,DiscountFactorParamNames,[],vfoptionsT);
            [~,temp]=LogLikelihood_FHorz(Data,MeasurementError,jequaloneDist,Pol,FnsToEvaluate,P,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,simoptionsT);
            if updown==1
                LogLi_up(:,pp)=gather(temp);
            else
                LogLi_down(:,pp)=gather(temp);
            end
        end
    end
    Shand=(LogLi_up-LogLi_down)./((dc.estimparamsvecup-dc.estimparamsvecdown)');
    fprintf('EstimatorExpAsset (%s) (b) LogLi at the up steps vs direct, this should be zero: %.3e; at the down steps, this should be zero: %.3e \n',exptypes{tt},CoreMaxAbs(dc.LogLi_up-LogLi_up),CoreMaxAbs(dc.LogLi_down-LogLi_down))
    fprintf('EstimatorExpAsset (%s) (b) Scores vs centered differences of direct calls, this should be zero: %.3e (relative to the largest score %.3e) \n',exptypes{tt},CoreMaxAbs(estsummary.variousmatrices.Scores-Shand),max(abs(Shand(:))))

    % (c) OPG and the gradient
    S=estsummary.variousmatrices.Scores;
    fprintf('EstimatorExpAsset (%s) (c) OPG vs Scores''*Scores, this should be zero: %.3e; gradient vs sum of the scores, this should be zero: %.3e \n',exptypes{tt},CoreMaxAbs(estsummary.variousmatrices.OPG-S'*S),CoreMaxAbs(estsummary.gradient-sum(S,1)'))

    % (d) alpha moves the likelihood
    fprintf('EstimatorExpAsset (%s) (d) largest |score| of alpha, this should NOT be zero: %.3e \n',exptypes{tt},max(abs(S(:,2))))
    output.(exptypes{tt}).Scores=S;
end

end

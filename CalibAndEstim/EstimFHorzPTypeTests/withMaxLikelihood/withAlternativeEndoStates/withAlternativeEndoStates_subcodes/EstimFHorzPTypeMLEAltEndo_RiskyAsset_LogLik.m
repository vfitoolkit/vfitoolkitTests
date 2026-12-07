function output=EstimFHorzPTypeMLEAltEndo_RiskyAsset_LogLik(n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,PTypeDistParamNames,ReturnFn,jequaloneDist,vfoptions,simoptions)
% doPart(6): riskyasset with permanent types, the types differing in an aprimeFn parameter (Params.mu, the risk premium, a
% structure over the types); aprimeFn, refine_d, n_u, u_grid and pi_u are common.
%   (a) the Policy of ValueFnIter_Case1_FHorz_PType vs ValueFnIter_Case1_FHorz called by hand for each type, with that type's mu:
%       identical
%   (b) LogLikelihood_FHorz_PType vs LogLikelihood_FHorz called by hand type by type: LogLi by type, the mixture, LogL, the
%       posterior
%   (c) discriminator: giving the second type the first type's mu changes the likelihood
% The data: a deterministic panel from the two types' mean profiles (individuals alternate between them), not simulated; the
% identities hold for any data.

Params.sig_y=0.1; Params.sig_a=0.3;
FnsToEvaluate.earn=@(h,share,sav,a1prime,a1,a2,z,w) w*z*h;
FnsToEvaluate.wealth=@(h,share,sav,a1prime,a1,a2,z) a1+a2;
MeasurementError.earn.distribution='normal'; MeasurementError.earn.type='log'; MeasurementError.earn.sigma='sig_y';
MeasurementError.wealth.distribution='normal'; MeasurementError.wealth.sigma='sig_a';
N_i=length(Names_i);
N_s=prod(n_a)*prod(n_z);
w=Params.(PTypeDistParamNames{1})(:);

[~,Policy]=ValueFnIter_Case1_FHorz_PType(n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,vfoptions);

%% (a) the Policy of each type vs the single-type command, and the type's mean profiles (for the data)
meanearn=zeros(N_i,N_j); meanwealth=zeros(N_i,N_j);
for ii=1:N_i
    P=Params; P.mu=Params.mu.(Names_i{ii});
    [~,Pol]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,P,DiscountFactorParamNames,[],vfoptions);
    fprintf('PTypeRiskyAsset (a) Policy of type %s vs the single-type command, this should be zero: %i \n',Names_i{ii},CoreMaxAbs(double(gather(Policy.(Names_i{ii})(:)))-double(gather(Pol(:)))))
    DataP=struct(); DataP.wealth=NaN(1,N_j); DataP.agej0=1;
    MEP=struct(); MEP.wealth.sigma='sig_a';
    [~,~,~,PopDist]=LogLikelihood_FHorz(DataP,MEP,jequaloneDist,Pol,FnsToEvaluate,P,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,simoptions);
    ValuesOnGrid=EvalFnOnAgentDist_ValuesOnGrid_FHorz_Case1(Pol,FnsToEvaluate,P,[],n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,simoptions);
    PD=reshape(gather(PopDist),[N_s,N_j]);
    meanearn(ii,:)=sum(PD.*reshape(gather(ValuesOnGrid.earn),[N_s,N_j]),1);
    meanwealth(ii,:)=sum(PD.*reshape(gather(ValuesOnGrid.wealth),[N_s,N_j]),1);
end

%% The data
N=60;
datatype=mod((1:1:N)',2)+1;
Data.agej0=ones(N,1);
Data.earn=zeros(N,N_j); Data.wealth=zeros(N,N_j);
for ii=1:N
    for jj=1:N_j
        Data.earn(ii,jj)=meanearn(datatype(ii),jj)*exp(0.15*sin(3*ii+2*jj));
        Data.wealth(ii,jj)=meanwealth(datatype(ii),jj)+0.4*sin(ii+3*jj);
    end
end
Data.earn(2,3)=NaN; Data.wealth(5,1)=NaN;

%% (b) the mixture vs single-type calls by hand
LogLi_k=zeros(N,N_i);
for ii=1:N_i
    P=Params; P.mu=Params.mu.(Names_i{ii}); P.(PTypeDistParamNames{1})=w(ii);
    [~,temp]=LogLikelihood_FHorz(Data,MeasurementError,jequaloneDist,Policy.(Names_i{ii}),FnsToEvaluate,P,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,simoptions);
    LogLi_k(:,ii)=gather(temp);
end
handmix=log(sum(w'.*exp(LogLi_k-max(LogLi_k,[],2)),2))+max(LogLi_k,[],2);
handpost=w'.*exp(LogLi_k-handmix);
[LogL,LogLi,Post,LogLi_bytype]=LogLikelihood_FHorz_PType(Data,MeasurementError,jequaloneDist,PTypeDistParamNames,Policy,FnsToEvaluate,Params,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,simoptions);
fprintf('PTypeRiskyAsset (b) LogLi_bytype vs single-type calls, this should be zero: %.3e; LogLi vs the mixture by hand, this should be zero: %.3e \n',CoreMaxAbs(gather(LogLi_bytype)-LogLi_k),CoreMaxAbs(gather(LogLi)-handmix))
fprintf('PTypeRiskyAsset (b) LogL vs sum of LogLi, this should be zero: %.3e; posterior vs by hand, this should be zero: %.3e \n',abs(gather(LogL)-sum(handmix)),CoreMaxAbs(gather(Post)-handpost))

%% (c) discriminator
Params_c=Params; Params_c.mu.(Names_i{2})=Params.mu.(Names_i{1});
[~,Policy_c]=ValueFnIter_Case1_FHorz_PType(n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params_c,DiscountFactorParamNames,vfoptions);
LogL_c=LogLikelihood_FHorz_PType(Data,MeasurementError,jequaloneDist,PTypeDistParamNames,Policy_c,FnsToEvaluate,Params_c,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,simoptions);
fprintf('PTypeRiskyAsset (c) the second type given the first type''s mu changes the likelihood, |LogL difference|, this should NOT be zero: %.3e \n',abs(gather(LogL_c-LogL)))

output.LogLi=gather(LogLi);
end

function output=EstimFHorzPTypeMLEAltEndo_ExpAssetu_LogLik(n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,PTypeDistParamNames,ReturnFn,jequaloneDist,vfoptions,simoptions)
% doPart(1): experienceassetu with permanent types. The types differ in an aprimeFn parameter (Params.alpha, a structure over the
% types) and in u_grid (simoptions.u_grid and vfoptions.u_grid, structures over the types); aprimeFn, n_u and pi_u are common.
%   (a) the Policy of ValueFnIter_Case1_FHorz_PType vs ValueFnIter_Case1_FHorz called by hand for each type, with that type's alpha
%       and u_grid: identical
%   (b) LogLikelihood_FHorz_PType vs LogLikelihood_FHorz called by hand type by type (that type's Policy, alpha, u_grid): LogLi by
%       type; LogLi vs the mixture by hand; LogL; the posterior; Data.ptype observed for most individuals; the conditional likelihood
%   (c) discriminators: giving the second type the first type's alpha, or the first type's u_grid, changes the likelihood (so the
%       per-type values are the ones used)
% The data: a deterministic panel from the two types' mean profiles (individuals alternate between them), not simulated; the
% identities hold for any data.

Params.sig_y=0.1; Params.sig_a=0.3;
FnsToEvaluate.earn=@(h,aprime,a,H,z,e,w) w*H*z*e*h;
FnsToEvaluate.assets=@(h,aprime,a,H,z,e) a;
MeasurementError.earn.distribution='normal'; MeasurementError.earn.type='log'; MeasurementError.earn.sigma='sig_y';
MeasurementError.assets.distribution='normal'; MeasurementError.assets.sigma='sig_a';
N_i=length(Names_i);
N_s=prod(n_a)*prod(n_z)*prod(simoptions.n_e);

GHnodes=[-sqrt(3);0;sqrt(3)]; % three-point Gauss-Hermite for N(0,1)
vfoptions.experienceassetu=1;
vfoptions.aprimeFn=@(h,H,u,delta,alpha,sigma_u) ((1-delta)*H+alpha*h)*exp(sigma_u*u-sigma_u^2/2);
vfoptions.n_u=3;
vfoptions.u_grid.(Names_i{1})=GHnodes;
vfoptions.u_grid.(Names_i{2})=1.5*GHnodes; % the second type has a more dispersed shock
vfoptions.pi_u=[1/6;2/3;1/6];
simoptions.experienceassetu=vfoptions.experienceassetu;
simoptions.aprimeFn=vfoptions.aprimeFn;
simoptions.n_u=vfoptions.n_u; simoptions.u_grid=vfoptions.u_grid; simoptions.pi_u=vfoptions.pi_u;

[~,Policy]=ValueFnIter_Case1_FHorz_PType(n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,vfoptions);

%% (a) the Policy of each type vs the single-type command
meanearn=zeros(N_i,N_j); meanassets=zeros(N_i,N_j);
for ii=1:N_i
    P=Params; P.alpha=Params.alpha.(Names_i{ii});
    vfo=vfoptions; vfo.u_grid=vfoptions.u_grid.(Names_i{ii});
    simo=simoptions; simo.u_grid=simoptions.u_grid.(Names_i{ii});
    [~,Pol]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,P,DiscountFactorParamNames,[],vfo);
    fprintf('PTypeExpAssetu (a) Policy of type %s vs the single-type command, this should be zero: %i \n',Names_i{ii},CoreMaxAbs(double(gather(Policy.(Names_i{ii})(:)))-double(gather(Pol(:)))))
    % the type's mean profiles (for the data below)
    DataP.assets=NaN(1,N_j); DataP.agej0=1;
    MEP.assets.sigma='sig_a';
    [~,~,~,PopDist]=LogLikelihood_FHorz(DataP,MEP,jequaloneDist,Pol,FnsToEvaluate,P,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,simo);
    ValuesOnGrid=EvalFnOnAgentDist_ValuesOnGrid_FHorz_Case1(Pol,FnsToEvaluate,P,[],n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,simo);
    PD=reshape(gather(PopDist),[N_s,N_j]);
    meanearn(ii,:)=sum(PD.*reshape(gather(ValuesOnGrid.earn),[N_s,N_j]),1);
    meanassets(ii,:)=sum(PD.*reshape(gather(ValuesOnGrid.assets),[N_s,N_j]),1);
end

%% The data
N=60;
datatype=mod((1:1:N)',2)+1; % the type whose mean profile individual i's data are built from
Data.agej0=ones(N,1);
Data.earn=zeros(N,N_j); Data.assets=zeros(N,N_j);
for ii=1:N
    for jj=1:N_j
        Data.earn(ii,jj)=meanearn(datatype(ii),jj)*exp(0.15*sin(3*ii+2*jj));
        Data.assets(ii,jj)=meanassets(datatype(ii),jj)+0.4*sin(ii+3*jj);
    end
end
Data.earn(2,3)=NaN; Data.assets(5,1)=NaN;

%% (b) the mixture vs single-type calls by hand
w=Params.(PTypeDistParamNames{1})(:);
LogLi_k=zeros(N,N_i);
First_k=zeros(N,N_i);
for ii=1:N_i
    P=Params; P.alpha=Params.alpha.(Names_i{ii}); P.(PTypeDistParamNames{1})=w(ii);
    simo=simoptions; simo.u_grid=simoptions.u_grid.(Names_i{ii});
    [~,temp,tempij]=LogLikelihood_FHorz(Data,MeasurementError,jequaloneDist,Policy.(Names_i{ii}),FnsToEvaluate,P,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,simo);
    LogLi_k(:,ii)=gather(temp);
    First_k(:,ii)=gather(tempij(:,1)); % everyone is observed from age 1
end
handmix=log(sum(w'.*exp(LogLi_k-max(LogLi_k,[],2)),2))+max(LogLi_k,[],2);
handpost=w'.*exp(LogLi_k-handmix);
[LogL,LogLi,Post,LogLi_bytype]=LogLikelihood_FHorz_PType(Data,MeasurementError,jequaloneDist,PTypeDistParamNames,Policy,FnsToEvaluate,Params,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,simoptions);
fprintf('PTypeExpAssetu (b) LogLi_bytype vs single-type calls, this should be zero: %.3e; LogLi vs the mixture by hand, this should be zero: %.3e \n',CoreMaxAbs(gather(LogLi_bytype)-LogLi_k),CoreMaxAbs(gather(LogLi)-handmix))
fprintf('PTypeExpAssetu (b) LogL vs sum of LogLi, this should be zero: %.3e; posterior vs by hand, this should be zero: %.3e \n',abs(gather(LogL)-sum(handmix)),CoreMaxAbs(gather(Post)-handpost))
% observed types
Data_c=Data;
Data_c.ptype=datatype;
Data_c.ptype(1:5:end)=NaN;
[~,LogLi_obs]=LogLikelihood_FHorz_PType(Data_c,MeasurementError,jequaloneDist,PTypeDistParamNames,Policy,FnsToEvaluate,Params,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,simoptions);
hand_obs=handmix;
known=~isnan(Data_c.ptype);
hand_obs(known)=log(w(Data_c.ptype(known)))+LogLi_k(sub2ind([N,N_i],find(known),Data_c.ptype(known)));
fprintf('PTypeExpAssetu (b) observed types: LogLi vs by hand, this should be zero: %.3e \n',CoreMaxAbs(gather(LogLi_obs)-hand_obs))
% conditional on the first age
estimoptions.initialcondition='conditional';
[~,LogLi_cond]=LogLikelihood_FHorz_PType(Data,MeasurementError,jequaloneDist,PTypeDistParamNames,Policy,FnsToEvaluate,Params,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,simoptions,estimoptions);
handfirst=log(sum(w'.*exp(First_k-max(First_k,[],2)),2))+max(First_k,[],2);
fprintf('PTypeExpAssetu (b) conditional: LogLi vs the mixture minus the mixture of the first-age terms, this should be zero: %.3e \n',CoreMaxAbs(gather(LogLi_cond)-(handmix-handfirst)))

%% (c) discriminators
Params_c=Params; Params_c.alpha.(Names_i{2})=Params.alpha.(Names_i{1});
[~,Policy_c]=ValueFnIter_Case1_FHorz_PType(n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params_c,DiscountFactorParamNames,vfoptions);
LogL_c=LogLikelihood_FHorz_PType(Data,MeasurementError,jequaloneDist,PTypeDistParamNames,Policy_c,FnsToEvaluate,Params_c,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,simoptions);
fprintf('PTypeExpAssetu (c) the second type given the first type''s alpha changes the likelihood, |LogL difference|, this should NOT be zero: %.3e \n',abs(gather(LogL_c-LogL)))
vfoptions_c=vfoptions; vfoptions_c.u_grid=GHnodes;
simoptions_c=simoptions; simoptions_c.u_grid=GHnodes;
[~,Policy_c]=ValueFnIter_Case1_FHorz_PType(n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,vfoptions_c);
LogL_c=LogLikelihood_FHorz_PType(Data,MeasurementError,jequaloneDist,PTypeDistParamNames,Policy_c,FnsToEvaluate,Params,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,simoptions_c);
fprintf('PTypeExpAssetu (c) the second type given the first type''s u_grid changes the likelihood, |LogL difference|, this should NOT be zero: %.3e \n',abs(gather(LogL_c-LogL)))

output.LogLi=gather(LogLi);
end

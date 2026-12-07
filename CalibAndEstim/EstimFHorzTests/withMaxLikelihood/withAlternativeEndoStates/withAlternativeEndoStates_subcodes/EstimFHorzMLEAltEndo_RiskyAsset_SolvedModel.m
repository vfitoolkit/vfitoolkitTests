function output=EstimFHorzMLEAltEndo_RiskyAsset_SolvedModel(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,ReturnFn,jequaloneDist,vfoptions,simoptions)
% doPart(13): LogLikelihood_FHorz on the bank's risky-asset model solved by ValueFnIter (so the Policy is the toolkit's own:
% hours, risky share, savings, a1', and the grid interpolation layer rows).
%   (a) PopDist (the filter's population column) vs StationaryDist_FHorz_Case1, age by age (PopDist has mass one at each age, so
%       StationaryDist is divided by the age weights)
%   (b) a cross-section (T=1, one observation per individual, every age): each LogLi vs its closed form,
%       log sum_s StationaryDist_j(s)*f(y_i | model value at s), with the model values from EvalFnOnAgentDist_ValuesOnGrid
%   (c) all observations missing: LogL is zero
%   (d) the risky asset moves: the population reaches risky-asset points it had no mass on at age 1

Params.sig_y=0.1; Params.sig_a=0.3;
FnsToEvaluate.earn=@(h,share,sav,a1prime,a1,a2,z,w) w*z*h;
FnsToEvaluate.wealth=@(h,share,sav,a1prime,a1,a2,z) a1+a2;
MeasurementError.earn.distribution='normal'; MeasurementError.earn.type='log'; MeasurementError.earn.sigma='sig_y';
MeasurementError.wealth.distribution='normal'; MeasurementError.wealth.sigma='sig_a';

[~,Policy]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptions);

simoptionsSD=simoptions;
simoptionsSD.d_grid=d_grid; simoptionsSD.a_grid=a_grid; % the risky asset agent distribution reads these
Params.mewj=ones(1,N_j)/N_j;
StationaryDist=StationaryDist_FHorz_Case1(jequaloneDist,{'mewj'},Policy,n_d,n_a,n_z,N_j,pi_z,Params,simoptionsSD);
N_s=prod(n_a)*prod(n_z);
SD=reshape(gather(StationaryDist),[N_s,N_j])./Params.mewj;

%% (a) and (b): one individual per age, observed once
N=N_j;
Data.age=(1:1:N_j)';
ValuesOnGrid=EvalFnOnAgentDist_ValuesOnGrid_FHorz_Case1(Policy,FnsToEvaluate,Params,[],n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,simoptions);
Vearn=reshape(gather(ValuesOnGrid.earn),[N_s,N_j]);
Vwealth=reshape(gather(ValuesOnGrid.wealth),[N_s,N_j]);
Data.earn=zeros(N,1); Data.wealth=zeros(N,1);
for jj=1:N_j
    Data.earn(jj)=sum(SD(:,jj).*Vearn(:,jj))*exp(0.05*sin(jj));
    Data.wealth(jj)=sum(SD(:,jj).*Vwealth(:,jj))+0.2*sin(2*jj);
end
[~,LogLi,~,PopDist]=LogLikelihood_FHorz(Data,MeasurementError,jequaloneDist,Policy,FnsToEvaluate,Params,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,simoptions);
PD=reshape(gather(PopDist),[N_s,N_j]);
fprintf('RiskySolvedModel (a) PopDist vs StationaryDist (divided by the age weights), every age, this should be zero: %.3e \n',CoreMaxAbs(PD(:)-SD(:)))
LogLihand=zeros(N,1);
for jj=1:N_j
    y=Data.earn(jj); m=Vearn(:,jj);
    fe=zeros(N_s,1);
    fe(m>0)=exp(-0.5*((log(y)-log(m(m>0)))/Params.sig_y).^2)/(Params.sig_y*y*sqrt(2*pi));
    fa=exp(-0.5*((Data.wealth(jj)-Vwealth(:,jj))/Params.sig_a).^2)/(Params.sig_a*sqrt(2*pi));
    LogLihand(jj)=log(sum(SD(:,jj).*fe.*fa));
end
fprintf('RiskySolvedModel (b) cross-section LogLi vs the closed form over StationaryDist, this should be zero: %.3e \n',CoreMaxAbs(gather(LogLi)-LogLihand))

%% (c) all missing
Data.earn(:)=NaN; Data.wealth(:)=NaN;
LogL=LogLikelihood_FHorz(Data,MeasurementError,jequaloneDist,Policy,FnsToEvaluate,Params,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,simoptions);
fprintf('RiskySolvedModel (c) all observations missing, LogL, this should be zero: %.3e \n',abs(gather(LogL)))

%% (d) the risky asset moves: the mass on a2 points with no mass at age 1, at the last age
PDa=reshape(PD,[n_a(1),n_a(2),prod(n_z),N_j]);
mass1=reshape(sum(sum(PDa(:,:,:,1),1),3),[n_a(2),1]);
massJ=reshape(sum(sum(PDa(:,:,:,N_j),1),3),[n_a(2),1]);
fprintf('RiskySolvedModel (d) mass at the last age on risky-asset points that had none at age 1, this should NOT be zero: %.3e \n',sum(massJ(mass1==0)))

output.PopDist=PD;
output.LogLi=gather(LogLi);
end

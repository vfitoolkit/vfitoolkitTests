function output=EstimFHorzMLEAltEndo_ExpAsset_SolvedModel(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,ReturnFn,jequaloneDist,vfoptions,simoptions)
% doPart(9): LogLikelihood_FHorz on the bank's model with z and e, solved by ValueFnIter (the toolkit's own Policy, with the grid
% interpolation layer rows), for each of experienceasset, experienceassetz, experienceassete and experienceassetze:
%   H'=((1-delta)*H+alpha*h), times z, e or z*e for the kinds that use them.
%   (a) PopDist (the filter's population column) vs StationaryDist_FHorz_Case1 divided by the age weights, every age
%   (b) a cross-section (one observation per individual, every age): each LogLi vs its closed form over StationaryDist
%   (c) the experience asset moves: mass at the last age on H points that had none at age 1

Params.sig_y=0.1; Params.sig_a=0.3;
Params.mewj=ones(1,N_j)/N_j;
FnsToEvaluate.earn=@(h,aprime,a,H,z,e,w) w*H*z*e*h;
FnsToEvaluate.assets=@(h,aprime,a,H,z,e) a;
MeasurementError.earn.distribution='normal'; MeasurementError.earn.type='log'; MeasurementError.earn.sigma='sig_y';
MeasurementError.assets.distribution='normal'; MeasurementError.assets.sigma='sig_a';
N_s=prod(n_a)*prod(n_z)*prod(simoptions.n_e);

exptypes={'experienceasset','experienceassetz','experienceassete','experienceassetze'};
aprimeFns={@(h,H,delta,alpha) (1-delta)*H+alpha*h, @(h,H,z,delta,alpha) ((1-delta)*H+alpha*h)*z, ...
    @(h,H,e,delta,alpha) ((1-delta)*H+alpha*h)*e, @(h,H,z,e,delta,alpha) ((1-delta)*H+alpha*h)*z*e};
for tt=1:length(exptypes)
    vfoptionsT=vfoptions; vfoptionsT.(exptypes{tt})=1; vfoptionsT.aprimeFn=aprimeFns{tt};
    simoptionsT=simoptions; simoptionsT.(exptypes{tt})=1; simoptionsT.aprimeFn=aprimeFns{tt};
    [~,Policy]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptionsT);

    simoptionsSD=simoptionsT;
    simoptionsSD.d_grid=d_grid; simoptionsSD.a_grid=a_grid; simoptionsSD.z_grid=z_grid; % the experience asset agent distribution reads these
    StationaryDist=StationaryDist_FHorz_Case1(jequaloneDist,{'mewj'},Policy,n_d,n_a,n_z,N_j,pi_z,Params,simoptionsSD);
    SD=reshape(gather(StationaryDist),[N_s,N_j])./Params.mewj;

    % one individual per age, observed once
    clear Data
    Data.age=(1:1:N_j)';
    ValuesOnGrid=EvalFnOnAgentDist_ValuesOnGrid_FHorz_Case1(Policy,FnsToEvaluate,Params,[],n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,simoptionsT);
    Vearn=reshape(gather(ValuesOnGrid.earn),[N_s,N_j]);
    Vassets=reshape(gather(ValuesOnGrid.assets),[N_s,N_j]);
    Data.earn=zeros(N_j,1); Data.assets=zeros(N_j,1);
    for jj=1:N_j
        Data.earn(jj)=sum(SD(:,jj).*Vearn(:,jj))*exp(0.05*sin(jj));
        Data.assets(jj)=sum(SD(:,jj).*Vassets(:,jj))+0.2*sin(2*jj);
    end
    [~,LogLi,~,PopDist]=LogLikelihood_FHorz(Data,MeasurementError,jequaloneDist,Policy,FnsToEvaluate,Params,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,simoptionsT);
    PD=reshape(gather(PopDist),[N_s,N_j]);
    fprintf('SolvedModelExpAsset (%s) (a) PopDist vs StationaryDist (divided by the age weights), every age, this should be zero: %.3e \n',exptypes{tt},CoreMaxAbs(PD(:)-SD(:)))
    LogLihand=zeros(N_j,1);
    for jj=1:N_j
        y=Data.earn(jj); m=Vearn(:,jj);
        fe=zeros(N_s,1);
        fe(m>0)=exp(-0.5*((log(y)-log(m(m>0)))/Params.sig_y).^2)/(Params.sig_y*y*sqrt(2*pi));
        fa=exp(-0.5*((Data.assets(jj)-Vassets(:,jj))/Params.sig_a).^2)/(Params.sig_a*sqrt(2*pi));
        LogLihand(jj)=log(sum(SD(:,jj).*fe.*fa));
    end
    fprintf('SolvedModelExpAsset (%s) (b) cross-section LogLi vs the closed form over StationaryDist, this should be zero: %.3e \n',exptypes{tt},CoreMaxAbs(gather(LogLi)-LogLihand))
    PDa=reshape(PD,[n_a(1),n_a(2),prod(n_z)*prod(simoptions.n_e),N_j]);
    massH1=reshape(sum(sum(PDa(:,:,:,1),1),3),[n_a(2),1]);
    massHJ=reshape(sum(sum(PDa(:,:,:,N_j),1),3),[n_a(2),1]);
    fprintf('SolvedModelExpAsset (%s) (c) mass at the last age on H points that had none at age 1, this should NOT be zero: %.3e \n',exptypes{tt},sum(massHJ(massH1==0)))
    output.(exptypes{tt}).PopDist=PD;
end

end

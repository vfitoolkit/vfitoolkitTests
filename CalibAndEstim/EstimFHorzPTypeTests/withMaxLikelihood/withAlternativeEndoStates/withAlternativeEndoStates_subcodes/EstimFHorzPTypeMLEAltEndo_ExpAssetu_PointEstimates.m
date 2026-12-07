function output=EstimFHorzPTypeMLEAltEndo_ExpAssetu_PointEstimates(n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,PTypeDistParamNames,ReturnFn,jequaloneDist,vfoptions,simoptions)
% doPart(5): EstimateLifeCycleModel_PType_MaximumLikelihood point estimates with experienceassetu: psi (a ReturnFn parameter, common),
% alpha (an aprimeFn parameter, by type) and sigma_u (an aprimeFn parameter, the log s.d. of the multiplicative human capital shock,
% common), on one two-type panel (N=3000) simulated by hand from the model at the truth (below, fixed seed). The types are not
% observed: the likelihood is the mixture.
% These are NOT identities: the estimate differs from the truth by sampling error (a finite panel), and the optimizer stops at a
% tolerance. So the checks are "close to zero" (relative errors), and the informational lines give the distance in standard errors
% (if a relative error fails, a distance of one or two standard errors says it is sampling error, not a defect).
%   (a) CMA-ES (the default) started at the truth: recovers the truth; the log-likelihood at the estimate is at least that at the truth
%   (b) CMA-ES started away (psi=1.2, alpha 0.2 and 0.7, sigma_u=0.2), all constrained positive: recovers the truth, and the same
%       estimate as (a)
%
% The simulation (test bank only: the toolkit's estimation never simulates) draws the type from the type masses, then follows the
% model exactly as the likelihood describes it: the state at age 1 from jequaloneDist; the type's Policy at the grid state; a1' to
% its lower grid point or the one above with the grid interpolation layer weights (with the L2flag forcing); u from pi_u and
% H'=((1-delta)*H+alpha*h)*exp(sigma_u*u-sigma_u^2/2) to its two neighbouring H grid points with the linear-interpolation weights
% (all weight on the end point outside the grid); z' from pi_z; e' from pi_e. Observed at every age: earnings w*H*z*e*h with
% lognormal measurement error; assets with normal measurement error (a few missing); hours misclassified (uniform, p known).

Params.sig_y=0.1; Params.sig_a=0.3; Params.pmis=0.1;
truth=[Params.psi; Params.alpha.(Names_i{1}); Params.alpha.(Names_i{2}); Params.sigma_u];
FnsToEvaluate.earn=@(h,aprime,a,H,z,e,w) w*H*z*e*h;
FnsToEvaluate.assets=@(h,aprime,a,H,z,e) a;
FnsToEvaluate.hours=@(h,aprime,a,H,z,e) h;
MeasurementError.earn.distribution='normal'; MeasurementError.earn.type='log'; MeasurementError.earn.sigma='sig_y';
MeasurementError.assets.distribution='normal'; MeasurementError.assets.sigma='sig_a';
MeasurementError.hours.distribution='misclassified'; MeasurementError.hours.misclassification='uniform'; MeasurementError.hours.misclassprob='pmis'; MeasurementError.hours.values=d_grid;

vfoptions.experienceassetu=1;
vfoptions.aprimeFn=@(h,H,u,delta,alpha,sigma_u) ((1-delta)*H+alpha*h)*exp(sigma_u*u-sigma_u^2/2);
vfoptions.n_u=3;
vfoptions.u_grid=[-sqrt(3);0;sqrt(3)]; % three-point Gauss-Hermite for N(0,1)
vfoptions.pi_u=[1/6;2/3;1/6];
simoptions.experienceassetu=vfoptions.experienceassetu;
simoptions.aprimeFn=vfoptions.aprimeFn;
simoptions.n_u=vfoptions.n_u; simoptions.u_grid=vfoptions.u_grid; simoptions.pi_u=vfoptions.pi_u;

[~,Policy]=ValueFnIter_Case1_FHorz_PType(n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,vfoptions);

%% The panel, simulated by hand
rng(20261207,'twister');
N_i=length(Names_i);
n_a1=n_a(1); n_H=n_a(2); n_e=simoptions.n_e;
a1_grid=gather(a_grid(1:n_a1));
H_grid=gather(a_grid(n_a1+1:end));
zg=gather(z_grid);
eg=gather(simoptions.e_grid);
cpi_z=cumsum(gather(pi_z),2);
cpi_e=cumsum(simoptions.pi_e(:));
cpi_u=cumsum(simoptions.pi_u(:));
u_grid=simoptions.u_grid(:);
ngi=vfoptions.ngridinterp;
cmu1=cumsum(gather(jequaloneDist(:)));
cw=cumsum(Params.(PTypeDistParamNames{1})(:));
PolicyC=cell(N_i,1);
for ii=1:N_i
    PolicyC{ii}=gather(Policy.(Names_i{ii})); % [4,n_a1,n_H,n_z,n_e,N_j]: hours index, a1' lower grid point, L2 index, L2flag
end
N=3000;
Data.agej0=ones(N,1);
Data.earn=NaN(N,N_j); Data.assets=NaN(N,N_j); Data.hours=NaN(N,N_j);
truetype=zeros(N,1);
for nn=1:N
    kk=find(cw>=rand,1,'first');
    truetype(nn)=kk;
    alphak=Params.alpha.(Names_i{kk});
    s=find(cmu1>=rand,1,'first');
    [ia1,iH,iz,ie]=ind2sub([n_a1,n_H,n_z,n_e],s);
    for jj=1:N_j
        idh=PolicyC{kk}(1,ia1,iH,iz,ie,jj);
        a1low=PolicyC{kk}(2,ia1,iH,iz,ie,jj);
        L2=PolicyC{kk}(3,ia1,iH,iz,ie,jj);
        L2flag=PolicyC{kk}(4,ia1,iH,iz,ie,jj);
        h=d_grid(idh);
        Data.earn(nn,jj)=Params.w*H_grid(iH)*zg(iz)*eg(ie)*h*exp(Params.sig_y*randn);
        Data.assets(nn,jj)=a1_grid(ia1)+Params.sig_a*randn;
        if rand<Params.pmis
            others=setdiff(1:n_d,idh);
            Data.hours(nn,jj)=d_grid(others(randi(n_d-1)));
        else
            Data.hours(nn,jj)=h;
        end
        if jj<N_j
            % a1'
            pup=(L2-1)/(ngi+1);
            if L2flag==1
                pup=0;
            elseif L2flag==3
                pup=1;
            end
            if rand<pup
                ia1=a1low+1;
            else
                ia1=a1low;
            end
            % H'
            iu=find(cpi_u>=rand,1,'first');
            Hp=((1-Params.delta)*H_grid(iH)+alphak*h)*exp(Params.sigma_u*u_grid(iu)-Params.sigma_u^2/2);
            if Hp<=H_grid(1)
                iH=1;
            elseif Hp>=H_grid(end)
                iH=n_H;
            else
                lo=find(H_grid<=Hp,1,'last');
                plo=1-(Hp-H_grid(lo))/(H_grid(lo+1)-H_grid(lo));
                if rand<plo
                    iH=lo;
                else
                    iH=lo+1;
                end
            end
            % z' and e'
            iz=find(cpi_z(iz,:)>=rand,1,'first');
            ie=find(cpi_e>=rand,1,'first');
        end
    end
end
missing=(rand(N,N_j)<0.05);
Data.assets(missing)=NaN;
fprintf('PTypeExpAssetuPointEstimates: the panel has %i individuals of the first type and %i of the second (informational) \n',sum(truetype==1),sum(truetype==2))
LogLtruth=gather(LogLikelihood_FHorz_PType(Data,MeasurementError,jequaloneDist,PTypeDistParamNames,Policy,FnsToEvaluate,Params,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,simoptions));

EstimParamNames={'psi','alpha','sigma_u'};
estimoptions.verbose=0;
estimoptions.constrainpositive={'psi','alpha','sigma_u'};
estimoptions.inopts.TolX=1e-6; % CMA-ES tolerances (on the unconstrained parameters, and on minus the log-likelihood)
estimoptions.inopts.TolFun=1e-3;
estimoptions.inopts.MaxFunEvals=2000;
estimoptions.inopts.DispFinal='off';
estimoptions.inopts.DispModulo=Inf;
estimoptions.inopts.SaveVariables='off';
estimoptions.inopts.LogModulo=0;
estimoptions.inopts.Seed=20261208; % so CMA-ES draws the same candidates every run

%% (a) CMA-ES from the truth
tic;
[EP_a,~,es_a]=EstimateLifeCycleModel_PType_MaximumLikelihood(EstimParamNames,Data,MeasurementError,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,jequaloneDist,PTypeDistParamNames,[],FnsToEvaluate,estimoptions,vfoptions,simoptions);
t_a=toc;
est_a=[EP_a.psi; EP_a.alpha.(Names_i{1}); EP_a.alpha.(Names_i{2}); EP_a.sigma_u];
sd_a=[es_a.EstimParamsStdDev.psi; es_a.EstimParamsStdDev.alpha.(Names_i{1}); es_a.EstimParamsStdDev.alpha.(Names_i{2}); es_a.EstimParamsStdDev.sigma_u];
fprintf('PTypeExpAssetuPointEstimates (a) CMA-ES from the truth (%.1f s, %i evaluations): psi %.5f (truth %.5f), alpha by type %.5f and %.5f (truth %.5f and %.5f), sigma_u %.5f (truth %.5f) (informational) \n',t_a,es_a.cmaesoutputs.counteval,est_a(1),truth(1),est_a(2),est_a(3),truth(2),truth(3),est_a(4),truth(4))
fprintf('PTypeExpAssetuPointEstimates (a) standard errors %s; distance in standard errors %s (informational) \n',mat2str(sd_a',3),mat2str(((est_a-truth)./sd_a)',3))
fprintf('PTypeExpAssetuPointEstimates (a) max relative parameter error, this should be close to zero: %.3e; LogL(truth)-LogL(estimate) if positive, this should be close to zero: %.3e \n',max(abs(est_a-truth)./truth),max(0,LogLtruth-es_a.LogL))
fprintf('PTypeExpAssetuPointEstimates (a) LogL at the estimate %.4f, at the truth %.4f (informational) \n',es_a.LogL,LogLtruth)

%% (b) CMA-ES from away
Params_b=Params; Params_b.psi=1.2; Params_b.alpha.(Names_i{1})=0.2; Params_b.alpha.(Names_i{2})=0.7; Params_b.sigma_u=0.2;
tic;
[EP_b,~,es_b]=EstimateLifeCycleModel_PType_MaximumLikelihood(EstimParamNames,Data,MeasurementError,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params_b,DiscountFactorParamNames,jequaloneDist,PTypeDistParamNames,[],FnsToEvaluate,estimoptions,vfoptions,simoptions);
t_b=toc;
est_b=[EP_b.psi; EP_b.alpha.(Names_i{1}); EP_b.alpha.(Names_i{2}); EP_b.sigma_u];
fprintf('PTypeExpAssetuPointEstimates (b) CMA-ES from away (%.1f s, %i evaluations): psi %.5f, alpha by type %.5f and %.5f, sigma_u %.5f, LogL %.4f (informational) \n',t_b,es_b.cmaesoutputs.counteval,est_b(1),est_b(2),est_b(3),est_b(4),es_b.LogL)
fprintf('PTypeExpAssetuPointEstimates (b) max relative parameter error vs the truth, this should be close to zero: %.3e; vs the estimate of (a), this should be close to zero: %.3e \n',max(abs(est_b-truth)./truth),max(abs(est_b-est_a)./truth))

output.est_a=est_a; output.est_b=est_b; output.sd_a=sd_a;
end

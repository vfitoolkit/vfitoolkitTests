function output=EstimFHorzMLEAltEndo_ExpAssetu_PointEstimates(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,ReturnFn,jequaloneDist,vfoptions,simoptions)
% doPart(6): EstimateLifeCycleModel_MaximumLikelihood point estimates on the bank's experienceassetu model: psi (the weight of the
% disutility of hours, a ReturnFn parameter) and sigma_u (the log s.d. of the multiplicative human capital shock, a parameter of
% aprimeFn), on one panel (N=2000) simulated by hand from the model at the truth (below, fixed seed).
% These are NOT identities: the estimate differs from the truth by sampling error (a finite panel), and the optimizer stops at a
% tolerance. So the checks are "close to zero" (relative errors), and the informational lines give the distance in standard errors
% (if a relative error fails, a distance of one or two standard errors says it is sampling error, not a defect).
%   (a) CMA-ES (the default) started at the truth: recovers the truth; the log-likelihood at the estimate is at least that at the truth
%   (b) CMA-ES started away (psi=1.2, sigma_u=0.2), both constrained positive: recovers the truth, and the same estimate as (a)
%
% The simulation (test bank only: the toolkit's estimation never simulates) follows the model exactly as the likelihood describes
% it: the Policy at the grid state; a1' to its lower grid point or the one above with the grid interpolation layer weights (with
% the L2flag forcing); u drawn from pi_u, H'=aprimeFn(h,H,u) to its two neighbouring H grid points with the linear-interpolation
% weights (all weight on the end point outside the grid); z' from pi_z. Observed: earnings w*H*z*h with lognormal measurement error
% at every age; assets with normal measurement error at every age; hours misclassified (uniform, p known) at every age.

Params.sig_y=0.1; Params.sig_a=0.3; Params.pmis=0.1;
truth=[Params.psi; Params.sigma_u];
FnsToEvaluate.earn=@(h,aprime,a,H,z,w) w*H*z*h;
FnsToEvaluate.assets=@(h,aprime,a,H,z) a;
FnsToEvaluate.hours=@(h,aprime,a,H,z) h;
MeasurementError.earn.distribution='normal'; MeasurementError.earn.type='log'; MeasurementError.earn.sigma='sig_y';
MeasurementError.assets.distribution='normal'; MeasurementError.assets.sigma='sig_a';
MeasurementError.hours.distribution='misclassified'; MeasurementError.hours.misclassification='uniform'; MeasurementError.hours.misclassprob='pmis'; MeasurementError.hours.values=d_grid;

[~,Policy]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptions);

%% The panel, simulated by hand
rng(20261112,'twister');
PolicyC=gather(Policy); % [4,n_a1,n_H,n_z,N_j]: hours index, a1' lower grid point, L2 index, L2flag
n_a1=n_a(1); n_H=n_a(2);
a1_grid=gather(a_grid(1:n_a1));
H_grid=gather(a_grid(n_a1+1:end));
zg=gather(z_grid);
cpi_z=cumsum(gather(pi_z),2);
cpi_u=cumsum(simoptions.pi_u(:));
u_grid=simoptions.u_grid(:);
ngi=vfoptions.ngridinterp;
mu1=gather(jequaloneDist(:));
cmu1=cumsum(mu1);
N=2000;
Data.agej0=ones(N,1);
Data.earn=NaN(N,N_j); Data.assets=NaN(N,N_j); Data.hours=NaN(N,N_j);
for ii=1:N
    s=find(cmu1>=rand,1,'first');
    [ia1,iH,iz]=ind2sub([n_a1,n_H,n_z],s);
    for jj=1:N_j
        idh=PolicyC(1,ia1,iH,iz,jj);
        a1low=PolicyC(2,ia1,iH,iz,jj);
        L2=PolicyC(3,ia1,iH,iz,jj);
        L2flag=PolicyC(4,ia1,iH,iz,jj);
        h=d_grid(idh);
        Data.earn(ii,jj)=Params.w*H_grid(iH)*zg(iz)*h*exp(Params.sig_y*randn);
        Data.assets(ii,jj)=a1_grid(ia1)+Params.sig_a*randn;
        if rand<Params.pmis
            others=setdiff(1:n_d,idh);
            Data.hours(ii,jj)=d_grid(others(randi(n_d-1)));
        else
            Data.hours(ii,jj)=h;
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
            Hp=((1-Params.delta)*H_grid(iH)+Params.alpha*h)*exp(Params.sigma_u*u_grid(iu)-Params.sigma_u^2/2);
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
            % z'
            iz=find(cpi_z(iz,:)>=rand,1,'first');
        end
    end
end
missing=(rand(N,N_j)<0.05);
Data.assets(missing)=NaN;
LogLtruth=gather(LogLikelihood_FHorz(Data,MeasurementError,jequaloneDist,Policy,FnsToEvaluate,Params,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,simoptions));

EstimParamNames={'psi','sigma_u'};
estimoptions.verbose=0;
estimoptions.constrainpositive={'psi','sigma_u'};
estimoptions.inopts.TolX=1e-6; % CMA-ES tolerances (on the unconstrained parameters, and on minus the log-likelihood)
estimoptions.inopts.TolFun=1e-3;
estimoptions.inopts.MaxFunEvals=2000;
estimoptions.inopts.DispFinal='off';
estimoptions.inopts.DispModulo=Inf;
estimoptions.inopts.SaveVariables='off';
estimoptions.inopts.LogModulo=0;
estimoptions.inopts.Seed=20261113; % so CMA-ES draws the same candidates every run

%% (a) CMA-ES from the truth
tic;
[EP_a,~,es_a]=EstimateLifeCycleModel_MaximumLikelihood(EstimParamNames,Data,MeasurementError,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,jequaloneDist,[],FnsToEvaluate,estimoptions,vfoptions,simoptions);
t_a=toc;
est_a=[EP_a.psi; EP_a.sigma_u];
sd_a=[es_a.EstimParamsStdDev.psi; es_a.EstimParamsStdDev.sigma_u];
fprintf('PointEstimates (a) CMA-ES from the truth (%.1f s, %i evaluations): psi %.5f (truth %.5f), sigma_u %.5f (truth %.5f); standard errors %.5f, %.5f; distance in standard errors %.2f, %.2f (informational) \n',t_a,es_a.cmaesoutputs.counteval,est_a(1),truth(1),est_a(2),truth(2),sd_a(1),sd_a(2),(est_a(1)-truth(1))/sd_a(1),(est_a(2)-truth(2))/sd_a(2))
fprintf('PointEstimates (a) max relative parameter error, this should be close to zero: %.3e; LogL(truth)-LogL(estimate) if positive, this should be close to zero: %.3e \n',max(abs(est_a-truth)./truth),max(0,LogLtruth-es_a.LogL))
fprintf('PointEstimates (a) LogL at the estimate %.4f, at the truth %.4f; gradient at the estimate %s (informational) \n',es_a.LogL,LogLtruth,mat2str(es_a.gradient',4))

%% (b) CMA-ES from away
Params_b=Params; Params_b.psi=1.2; Params_b.sigma_u=0.2;
tic;
[EP_b,~,es_b]=EstimateLifeCycleModel_MaximumLikelihood(EstimParamNames,Data,MeasurementError,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params_b,DiscountFactorParamNames,jequaloneDist,[],FnsToEvaluate,estimoptions,vfoptions,simoptions);
t_b=toc;
est_b=[EP_b.psi; EP_b.sigma_u];
fprintf('PointEstimates (b) CMA-ES from psi=1.2, sigma_u=0.2 (%.1f s, %i evaluations): psi %.5f, sigma_u %.5f, LogL %.4f (informational) \n',t_b,es_b.cmaesoutputs.counteval,est_b(1),est_b(2),es_b.LogL)
fprintf('PointEstimates (b) max relative parameter error vs the truth, this should be close to zero: %.3e; vs the estimate of (a), this should be close to zero: %.3e \n',max(abs(est_b-truth)./truth),max(abs(est_b-est_a)./truth))

output.est_a=est_a; output.est_b=est_b; output.sd_a=sd_a;
end

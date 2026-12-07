function output=EstimFHorzMLEAltEndo_RiskyAsset_PointEstimates(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,ReturnFn,jequaloneDist,vfoptions,simoptions)
% doPart(16): EstimateLifeCycleModel_MaximumLikelihood point estimates on the bank's risky-asset model: psi (the weight of the
% disutility of hours, a ReturnFn parameter) and sigma_R (the log s.d. of the gross risky return, a parameter of aprimeFn), on one
% panel (N=2000) simulated by hand from the model at the truth (below, fixed seed).
% These are NOT identities: the estimate differs from the truth by sampling error (a finite panel), and the optimizer stops at a
% tolerance. So the checks are "close to zero" (relative errors), and the informational lines give the distance in standard errors
% (if a relative error fails, a distance of one or two standard errors says it is sampling error, not a defect).
%   (a) CMA-ES (the default) started at the truth: recovers the truth; the log-likelihood at the estimate is at least that at the truth
%   (b) CMA-ES started away (psi=1.2, sigma_R=0.3), both constrained positive: recovers the truth, and the same estimate as (a)
%
% The simulation (test bank only: the toolkit's estimation never simulates) follows the model exactly as the likelihood describes
% it: the Policy at the grid state (hours, risky share, savings, a1'); a1' to its lower grid point or the one above with the grid
% interpolation layer weights (with the L2flag forcing); u drawn from pi_u, a2'=aprimeFn(share,savings,u) to its two neighbouring
% a2 grid points with the linear-interpolation weights (all weight on the end point outside the grid); z' from pi_z. Observed at
% every age: earnings w*z*h with lognormal measurement error; wealth a1+a2 with normal measurement error (a few missing); hours and
% the risky share misclassified (uniform, p known).

Params.sig_y=0.1; Params.sig_a=0.3; Params.pmis=0.1;
truth=[Params.psi; Params.sigma_R];
FnsToEvaluate.earn=@(h,share,sav,a1prime,a1,a2,z,w) w*z*h;
FnsToEvaluate.wealth=@(h,share,sav,a1prime,a1,a2,z) a1+a2;
FnsToEvaluate.hours=@(h,share,sav,a1prime,a1,a2,z) h;
FnsToEvaluate.riskyshare=@(h,share,sav,a1prime,a1,a2,z) share;
hgrid=d_grid(1:n_d(1)); sgrid=d_grid(n_d(1)+1:n_d(1)+n_d(2)); savgrid=d_grid(n_d(1)+n_d(2)+1:end);
MeasurementError.earn.distribution='normal'; MeasurementError.earn.type='log'; MeasurementError.earn.sigma='sig_y';
MeasurementError.wealth.distribution='normal'; MeasurementError.wealth.sigma='sig_a';
MeasurementError.hours.distribution='misclassified'; MeasurementError.hours.misclassprob='pmis'; MeasurementError.hours.values=hgrid;
MeasurementError.riskyshare.distribution='misclassified'; MeasurementError.riskyshare.misclassprob='pmis'; MeasurementError.riskyshare.values=sgrid;

[~,Policy]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptions);

%% The panel, simulated by hand
rng(20261209,'twister');
PolicyC=gather(Policy); % [6,n_a1,n_a2,n_z,N_j]: hours, share and savings indexes, a1' lower grid point, L2 index, L2flag
n_a1=n_a(1); n_a2=n_a(2);
a1_grid=gather(a_grid(1:n_a1));
a2_grid=gather(a_grid(n_a1+1:end));
zg=gather(z_grid);
cpi_z=cumsum(gather(pi_z),2);
cpi_u=cumsum(simoptions.pi_u(:));
u_grid=simoptions.u_grid(:);
ngi=vfoptions.ngridinterp;
cmu1=cumsum(gather(jequaloneDist(:)));
N=2000;
Data.agej0=ones(N,1);
Data.earn=NaN(N,N_j); Data.wealth=NaN(N,N_j); Data.hours=NaN(N,N_j); Data.riskyshare=NaN(N,N_j);
for ii=1:N
    s=find(cmu1>=rand,1,'first');
    [ia1,ia2,iz]=ind2sub([n_a1,n_a2,n_z],s);
    for jj=1:N_j
        idh=PolicyC(1,ia1,ia2,iz,jj);
        ids=PolicyC(2,ia1,ia2,iz,jj);
        idsav=PolicyC(3,ia1,ia2,iz,jj);
        a1low=PolicyC(4,ia1,ia2,iz,jj);
        L2=PolicyC(5,ia1,ia2,iz,jj);
        L2flag=PolicyC(6,ia1,ia2,iz,jj);
        h=hgrid(idh); share=sgrid(ids); sav=savgrid(idsav);
        Data.earn(ii,jj)=Params.w*zg(iz)*h*exp(Params.sig_y*randn);
        Data.wealth(ii,jj)=a1_grid(ia1)+a2_grid(ia2)+Params.sig_a*randn;
        if rand<Params.pmis
            others=setdiff(1:n_d(1),idh);
            Data.hours(ii,jj)=hgrid(others(randi(n_d(1)-1)));
        else
            Data.hours(ii,jj)=h;
        end
        if rand<Params.pmis
            others=setdiff(1:n_d(2),ids);
            Data.riskyshare(ii,jj)=sgrid(others(randi(n_d(2)-1)));
        else
            Data.riskyshare(ii,jj)=share;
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
            % a2'
            iu=find(cpi_u>=rand,1,'first');
            Ap=sav*((1-share)*(1+Params.r)+share*(1+Params.r+Params.mu)*exp(Params.sigma_R*u_grid(iu)-Params.sigma_R^2/2));
            if Ap<=a2_grid(1)
                ia2=1;
            elseif Ap>=a2_grid(end)
                ia2=n_a2;
            else
                lo=find(a2_grid<=Ap,1,'last');
                plo=1-(Ap-a2_grid(lo))/(a2_grid(lo+1)-a2_grid(lo));
                if rand<plo
                    ia2=lo;
                else
                    ia2=lo+1;
                end
            end
            % z'
            iz=find(cpi_z(iz,:)>=rand,1,'first');
        end
    end
end
missing=(rand(N,N_j)<0.05);
Data.wealth(missing)=NaN;
LogLtruth=gather(LogLikelihood_FHorz(Data,MeasurementError,jequaloneDist,Policy,FnsToEvaluate,Params,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,simoptions));

EstimParamNames={'psi','sigma_R'};
estimoptions.verbose=0;
estimoptions.constrainpositive={'psi','sigma_R'};
estimoptions.inopts.TolX=1e-6; % CMA-ES tolerances (on the unconstrained parameters, and on minus the log-likelihood)
estimoptions.inopts.TolFun=1e-3;
estimoptions.inopts.MaxFunEvals=2000;
estimoptions.inopts.DispFinal='off';
estimoptions.inopts.DispModulo=Inf;
estimoptions.inopts.SaveVariables='off';
estimoptions.inopts.LogModulo=0;
estimoptions.inopts.Seed=20261210; % so CMA-ES draws the same candidates every run

%% (a) CMA-ES from the truth
tic;
[EP_a,~,es_a]=EstimateLifeCycleModel_MaximumLikelihood(EstimParamNames,Data,MeasurementError,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,jequaloneDist,[],FnsToEvaluate,estimoptions,vfoptions,simoptions);
t_a=toc;
est_a=[EP_a.psi; EP_a.sigma_R];
sd_a=[es_a.EstimParamsStdDev.psi; es_a.EstimParamsStdDev.sigma_R];
fprintf('RiskyPointEstimates (a) CMA-ES from the truth (%.1f s, %i evaluations): psi %.5f (truth %.5f), sigma_R %.5f (truth %.5f); standard errors %.5f, %.5f; distance in standard errors %.2f, %.2f (informational) \n',t_a,es_a.cmaesoutputs.counteval,est_a(1),truth(1),est_a(2),truth(2),sd_a(1),sd_a(2),(est_a(1)-truth(1))/sd_a(1),(est_a(2)-truth(2))/sd_a(2))
fprintf('RiskyPointEstimates (a) max relative parameter error, this should be close to zero: %.3e; LogL(truth)-LogL(estimate) if positive, this should be close to zero: %.3e \n',max(abs(est_a-truth)./truth),max(0,LogLtruth-es_a.LogL))
fprintf('RiskyPointEstimates (a) LogL at the estimate %.4f, at the truth %.4f (informational) \n',es_a.LogL,LogLtruth)
fprintf('RiskyPointEstimates (a) CMA-ES stopped because: %s; minus the objective at its best-ever point %.4f (after %i evaluations), at the returned point %.4f; best-ever point (unconstrained) %s (informational) \n',strjoin(es_a.cmaesoutputs.stopflag,', '),-es_a.cmaesoutputs.bestever.f,es_a.cmaesoutputs.bestever.evals,es_a.LogL,mat2str(es_a.cmaesoutputs.bestever.x',6))

%% (b) CMA-ES from away
Params_b=Params; Params_b.psi=1.2; Params_b.sigma_R=0.3;
tic;
[EP_b,~,es_b]=EstimateLifeCycleModel_MaximumLikelihood(EstimParamNames,Data,MeasurementError,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params_b,DiscountFactorParamNames,jequaloneDist,[],FnsToEvaluate,estimoptions,vfoptions,simoptions);
t_b=toc;
est_b=[EP_b.psi; EP_b.sigma_R];
fprintf('RiskyPointEstimates (b) CMA-ES from psi=1.2, sigma_R=0.3 (%.1f s, %i evaluations): psi %.5f, sigma_R %.5f, LogL %.4f (informational) \n',t_b,es_b.cmaesoutputs.counteval,est_b(1),est_b(2),es_b.LogL)
fprintf('RiskyPointEstimates (b) CMA-ES stopped because: %s; minus the objective at its best-ever point %.4f (after %i evaluations), at the returned point %.4f; best-ever point (unconstrained) %s (informational) \n',strjoin(es_b.cmaesoutputs.stopflag,', '),-es_b.cmaesoutputs.bestever.f,es_b.cmaesoutputs.bestever.evals,es_b.LogL,mat2str(es_b.cmaesoutputs.bestever.x',6))
fprintf('RiskyPointEstimates (b) max relative parameter error vs the truth, this should be close to zero: %.3e; vs the estimate of (a), this should be close to zero: %.3e \n',max(abs(est_b-truth)./truth),max(abs(est_b-est_a)./truth))

output.est_a=est_a; output.est_b=est_b; output.sd_a=sd_a;
end

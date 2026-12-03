function output=CoreStationaryGE_FHorz_GEbyage()
% FHorz stationary GE with general eqm eqns that depend on age (heteroagentoptions.GE_by_age), general eqm
% prices that are N_j-by-1, the age weights as a general eqm price, and a CustomModelStats that returns an
% age profile (added 2026-12-03, motivated by Okamoto (2026)).
%
% Its own small model (not the bank's baseline), so this part costs minutes:
%   exogenous labor kappa_j*z, no d; budget c=(1+r)a+(1-tau)*w*kappa_j*z+Tr+theta*H_j-aprime; r and w fixed.
% Three general eqm prices, given in a different order to the eqns so the shooting permute is exercised:
%   Tr    (scalar)   GovBudget: Tr-tau*w*N=0                     N=sum_j mewj_j*kappa_j*E[z|j], an AggVar
%   H     (N_j-by-1) HLaw:      H-meanaj=0  (by age)             meanaj = mean assets of age j, a CustomModelStats
%   mewj  (N_j-by-1) PopLaw:    mewj-stablepop=0 (by age)        mewj are the age weights
% stablepop_j is proportional to prod_{k<j} sj_k/(1+popgrowth) (a stable population), normalised to sum to one.
% Shooting replaces each price with its target (add=0, factor=1); HLaw is a contraction (theta is small).
%
% Checks
%  (1) shooting (fminalgo=5): mewj is the stable population (computed here by a loop), identity
%  (2) Tr=tau*w*sum(mewj.*kappa_j), identity: E[z|j]=1 at every age, so this holds only if the distribution
%      used the SOLVED age weights. Discriminator: Tr with uniform weights, tau*w*mean(kappa_j), must differ
%  (3) H is the mean assets by age, recomputed here by hand (ValueFnIter+StationaryDist at the solved prices),
%      near zero (H has a discrete-policy floor of about 1e-4); (3b) the returned HLaw condition is H minus that
%      by-hand mean at the same prices, identity; H is not zero (scale)
%  (4) the shapes: p_eqm.mewj and p_eqm.H are N_j-by-1, GEcondns.HLaw and .PopLaw are 1-by-N_j, flags
%  (5) maxiter=0 at the shooting solution evaluates all N_j+N_j+1 conditions, near zero; (5b) they equal the
%      returned conditions (same prices), identity
%  (6) Anderson (fminalgo=9) and lsqnonlin (fminalgo=8) agree with shooting, near zero
%  (7) refusals, as a set

n_d=0; d_grid=[];
n_a=201;
a_grid=20*(linspace(0,1,n_a).^3)';
n_z=3;
[z_grid,pi_z]=discretizeAR1_FarmerToda(0,0.8,0.1,n_z);
z_grid=exp(z_grid);
pi_z_stat=pi_z^1000; pi_z_stat=pi_z_stat(1,:)';
z_grid=z_grid./sum(z_grid.*pi_z_stat); % E[z]=1 under the stationary distribution
n_p=0;

N_j=20;
Params.agej=1:1:N_j;
Params.kappa_j=1+0.6*(Params.agej-1)/(N_j-1)-0.8*((Params.agej-1)/(N_j-1)).^2;
Params.sj=linspace(0.995,0.85,N_j); % survival (only used by the population law)
Params.popgrowth=0.01;

Params.beta=0.96;
DiscountFactorParamNames={'beta'};
Params.sigma=2;
Params.r=0.03;
Params.w=1;
Params.tau=0.2;
Params.theta=0.05;

% Initial guesses for the general eqm prices
Params.Tr=0.1;
Params.H=ones(N_j,1);
Params.mewj=ones(N_j,1)/N_j;
AgeWeightParamNames={'mewj'};
GEPriceParamNames={'Tr','H','mewj'};

jequaloneDist=zeros([n_a,n_z],'gpuArray');
jequaloneDist(1,:)=shiftdim(pi_z_stat,-1); % newborns: zero assets, z from its stationary dist

ReturnFn=@(aprime,a,z,r,w,tau,Tr,theta,H,kappa_j,sigma) ReturnFn_FHorz_GEbyage(aprime,a,z,r,w,tau,Tr,theta,H,kappa_j,sigma);

FnsToEvaluate.N=@(aprime,a,z,kappa_j) kappa_j*z;

GeneralEqmEqns.PopLaw=@(mewj,sj,popgrowth) mewj-[1,cumprod(sj(1:end-1)/(1+popgrowth))]/sum([1,cumprod(sj(1:end-1)/(1+popgrowth))]);
GeneralEqmEqns.HLaw=@(H,meanaj) H-meanaj;
GeneralEqmEqns.GovBudget=@(Tr,tau,w,N) Tr-tau*w*N;

vfoptions=struct();
simoptions=struct();

heteroagentoptions.verbose=0;
heteroagentoptions.toleranceGEprices=1e-10;
heteroagentoptions.toleranceGEcondns=1e-10;
heteroagentoptions.maxiter=500;
heteroagentoptions.GE_by_age={'PopLaw','HLaw'};
% Mean assets by age, from the (age-weighted) stationary dist
heteroagentoptions.CustomModelStats=@(V,Policy,StationaryDist,Parameters,FnsToEvaluate,n_d,n_a,n_z,N_j,d_grid,a_grid,z_gridvals_J,pi_z_J,heteroagentoptions,vfoptions,simoptions) ...
    struct('meanaj',gather(reshape(sum(sum(a_grid.*reshape(StationaryDist,[n_a,n_z,N_j]),1),2),1,N_j)./reshape(sum(sum(reshape(StationaryDist,[n_a,n_z,N_j]),1),2),1,N_j)));
howtoupdate={'PopLaw','mewj',0,1;...
             'HLaw','H',0,1;...
             'GovBudget','Tr',0,1};

%% Shooting (fminalgo=5)
heteroagentoptions5=heteroagentoptions;
heteroagentoptions5.fminalgo=5;
heteroagentoptions5.fminalgo5.howtoupdate=howtoupdate;
tt=tic;
[p_eqm5,GEcondns5]=HeteroAgentStationaryEqm_Case1_FHorz(jequaloneDist,AgeWeightParamNames, n_d, n_a, n_z, N_j, n_p, pi_z, d_grid, a_grid, z_grid, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params, DiscountFactorParamNames, [], [], [], GEPriceParamNames,heteroagentoptions5, simoptions, vfoptions);
time5=toc(tt);

fprintf('\n=== FHorz GE_by_age: (1) age weights solved as a general eqm price ===\n')
stablepop=zeros(N_j,1);
stablepop(1)=1;
for jj=2:N_j
    stablepop(jj)=stablepop(jj-1)*Params.sj(jj-1)/(1+Params.popgrowth);
end
stablepop=stablepop/sum(stablepop);
fprintf('GE_by_age: (1) solved mewj vs the stable population (loop), this should be zero: %.3e \n',max(abs(p_eqm5.mewj-stablepop)))
fprintf('GE_by_age: (1) stable population vs uniform weights, this should NOT be zero: %.3e \n',max(abs(stablepop-1/N_j)))

fprintf('\n=== FHorz GE_by_age: (2) the stationary dist uses the solved age weights ===\n')
Tr_byhand=Params.tau*Params.w*sum(stablepop.*Params.kappa_j');
Tr_uniform=Params.tau*Params.w*mean(Params.kappa_j);
fprintf('GE_by_age: (2) Tr vs tau*w*sum(mewj.*kappa_j), this should be zero: %.3e \n',abs(p_eqm5.Tr-Tr_byhand))
fprintf('GE_by_age: (2) Tr with the solved vs uniform age weights, this should NOT be zero: %.3e \n',abs(Tr_byhand-Tr_uniform))

fprintf('\n=== FHorz GE_by_age: (3) H is the mean assets by age ===\n')
Params3=Params;
Params3.Tr=p_eqm5.Tr;
Params3.H=p_eqm5.H;
Params3.mewj=p_eqm5.mewj;
[~,Policy3]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params3,DiscountFactorParamNames,[],vfoptions);
StationaryDist3=StationaryDist_FHorz_Case1(jequaloneDist,AgeWeightParamNames,Policy3,n_d,n_a,n_z,N_j,pi_z,Params3,simoptions);
StationaryDist3=reshape(StationaryDist3,[n_a,n_z,N_j]);
meanaj_byhand=zeros(N_j,1);
for jj=1:N_j
    meanaj_byhand(jj)=gather(sum(sum(a_grid.*StationaryDist3(:,:,jj)))/sum(sum(StationaryDist3(:,:,jj))));
end
% H only converges to a floor of about 1e-4: H enters the budget and aprime is chosen on a grid, so mean assets by age
% jump as H moves and the H fixed point is not exact (the 2026-12-04 run: shooting and Anderson both stuck at 1.097e-4,
% lsqnonlin 2.3e-5). So convergence is 'near zero', and the identity is (3b), which holds whether or not H converged:
% the returned HLaw condition is H minus mean assets by age, both at the returned prices.
fprintf('GE_by_age: (3) H vs mean assets by age (by hand), this should be near zero: %.3e \n',max(abs(p_eqm5.H-meanaj_byhand)))
fprintf('GE_by_age: (3b) returned HLaw vs H-meanaj (by hand) at the returned prices, this should be zero: %.3e \n',max(abs(GEcondns5.HLaw'-(p_eqm5.H-meanaj_byhand))))
fprintf('GE_by_age: (3) H, this should NOT be zero: %.3e \n',max(abs(p_eqm5.H)))

fprintf('\n=== FHorz GE_by_age: (4) shapes of the outputs ===\n')
fprintf('GE_by_age: (4) p_eqm.mewj is N_j-by-1, this should be one: %i \n',isequal(size(p_eqm5.mewj),[N_j,1]))
fprintf('GE_by_age: (4) p_eqm.H is N_j-by-1, this should be one: %i \n',isequal(size(p_eqm5.H),[N_j,1]))
fprintf('GE_by_age: (4) p_eqm.Tr is a scalar, this should be one: %i \n',isscalar(p_eqm5.Tr))
fprintf('GE_by_age: (4) GEcondns.PopLaw is 1-by-N_j, this should be one: %i \n',isequal(size(GEcondns5.PopLaw),[1,N_j]))
fprintf('GE_by_age: (4) GEcondns.HLaw is 1-by-N_j, this should be one: %i \n',isequal(size(GEcondns5.HLaw),[1,N_j]))
fprintf('GE_by_age: (4) GEcondns.GovBudget is a scalar, this should be one: %i \n',isscalar(GEcondns5.GovBudget))

fprintf('\n=== FHorz GE_by_age: (5) maxiter=0 at the shooting solution ===\n')
heteroagentoptions0=heteroagentoptions;
heteroagentoptions0.maxiter=0;
[~,GEcondns0]=HeteroAgentStationaryEqm_Case1_FHorz(jequaloneDist,AgeWeightParamNames, n_d, n_a, n_z, N_j, n_p, pi_z, d_grid, a_grid, z_grid, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params3, DiscountFactorParamNames, [], [], [], GEPriceParamNames,heteroagentoptions0, simoptions, vfoptions);
fprintf('GE_by_age: (5) number of conditions evaluated, this should be one: %i \n',(numel(GEcondns0.PopLaw)+numel(GEcondns0.HLaw)+numel(GEcondns0.GovBudget))==2*N_j+1)
fprintf('GE_by_age: (5) largest condition at the shooting solution, this should be near zero: %.3e \n',max(abs([GEcondns0.PopLaw,GEcondns0.HLaw,GEcondns0.GovBudget])))
fprintf('GE_by_age: (5b) maxiter=0 conditions vs the returned conditions (same prices), this should be zero: %.3e \n',max(abs([GEcondns0.PopLaw-GEcondns5.PopLaw,GEcondns0.HLaw-GEcondns5.HLaw,GEcondns0.GovBudget-GEcondns5.GovBudget])))
% and at the initial guess the conditions are not zero (so (5) is not vacuous)
[~,GEcondns0guess]=HeteroAgentStationaryEqm_Case1_FHorz(jequaloneDist,AgeWeightParamNames, n_d, n_a, n_z, N_j, n_p, pi_z, d_grid, a_grid, z_grid, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params, DiscountFactorParamNames, [], [], [], GEPriceParamNames,heteroagentoptions0, simoptions, vfoptions);
fprintf('GE_by_age: (5) largest condition at the initial guess, this should NOT be zero: %.3e \n',max(abs([GEcondns0guess.PopLaw,GEcondns0guess.HLaw,GEcondns0guess.GovBudget])))

%% Anderson (fminalgo=9) and lsqnonlin (fminalgo=8)
heteroagentoptions9=heteroagentoptions;
heteroagentoptions9.fminalgo=9;
heteroagentoptions9.fminalgo9.howtoupdate=howtoupdate;
tt=tic;
p_eqm9=HeteroAgentStationaryEqm_Case1_FHorz(jequaloneDist,AgeWeightParamNames, n_d, n_a, n_z, N_j, n_p, pi_z, d_grid, a_grid, z_grid, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params, DiscountFactorParamNames, [], [], [], GEPriceParamNames,heteroagentoptions9, simoptions, vfoptions);
time9=toc(tt);

heteroagentoptions8=heteroagentoptions;
heteroagentoptions8.fminalgo=8;
tt=tic;
p_eqm8=HeteroAgentStationaryEqm_Case1_FHorz(jequaloneDist,AgeWeightParamNames, n_d, n_a, n_z, N_j, n_p, pi_z, d_grid, a_grid, z_grid, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params, DiscountFactorParamNames, [], [], [], GEPriceParamNames,heteroagentoptions8, simoptions, vfoptions);
time8=toc(tt);

fprintf('\n=== FHorz GE_by_age: (6) Anderson and lsqnonlin agree with shooting ===\n')
d59=max(abs([p_eqm5.Tr-p_eqm9.Tr; p_eqm5.H-p_eqm9.H; p_eqm5.mewj-p_eqm9.mewj]));
d58=max(abs([p_eqm5.Tr-p_eqm8.Tr; p_eqm5.H-p_eqm8.H; p_eqm5.mewj-p_eqm8.mewj]));
fprintf('GE_by_age: (6) Anderson vs shooting, this should be near zero: %.3e \n',d59) % both stop at the H floor, see (3)
fprintf('GE_by_age: (6) lsqnonlin vs shooting, this should be near zero: %.3e \n',d58)
fprintf('GE_by_age: runtimes: shooting %.2fs, Anderson %.2fs, lsqnonlin %.2fs \n',time5,time9,time8)

%% (7) Refusals, as a set
refusalname={}; refusalfired=[];
% (a) a GE_by_age name that is not a GE eqn
heteroagentoptions7=heteroagentoptions5; heteroagentoptions7.GE_by_age={'PopLaw','nothere'}; fired=0;
try
    HeteroAgentStationaryEqm_Case1_FHorz(jequaloneDist,AgeWeightParamNames, n_d, n_a, n_z, N_j, n_p, pi_z, d_grid, a_grid, z_grid, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params, DiscountFactorParamNames, [], [], [], GEPriceParamNames,heteroagentoptions7, simoptions, vfoptions);
catch ME
    fired=contains(ME.message,'is not one of the GeneralEqmEqns');
end
refusalname{end+1}='GE_by_age name that is not a GE eqn'; refusalfired(end+1)=fired;
% (b) a general eqm price that is neither a scalar nor N_j-by-1
Params7=Params; Params7.H=ones(3,1); fired=0;
try
    HeteroAgentStationaryEqm_Case1_FHorz(jequaloneDist,AgeWeightParamNames, n_d, n_a, n_z, N_j, n_p, pi_z, d_grid, a_grid, z_grid, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params7, DiscountFactorParamNames, [], [], [], GEPriceParamNames,heteroagentoptions5, simoptions, vfoptions);
catch ME
    fired=contains(ME.message,'a general eqm price must be a scalar, or N_j-by-1');
end
refusalname{end+1}='price that is neither scalar nor N_j-by-1'; refusalfired(end+1)=fired;
% (c) shooting pairs an eqn that depends on age with a scalar price
heteroagentoptions7=heteroagentoptions5; heteroagentoptions7.fminalgo5.howtoupdate={'PopLaw','Tr',0,1; 'HLaw','H',0,1; 'GovBudget','mewj',0,1}; fired=0;
try
    HeteroAgentStationaryEqm_Case1_FHorz(jequaloneDist,AgeWeightParamNames, n_d, n_a, n_z, N_j, n_p, pi_z, d_grid, a_grid, z_grid, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params, DiscountFactorParamNames, [], [], [], GEPriceParamNames,heteroagentoptions7, simoptions, vfoptions);
catch ME
    fired=contains(ME.message,'which is not N_j-by-1');
end
refusalname{end+1}='by-age eqn paired with a scalar price'; refusalfired(end+1)=fired;
% (d) shooting pairs an eqn that does not depend on age with an N_j-by-1 price (PopLaw left out of GE_by_age)
heteroagentoptions7=heteroagentoptions5; heteroagentoptions7.GE_by_age={'HLaw'}; fired=0;
try
    HeteroAgentStationaryEqm_Case1_FHorz(jequaloneDist,AgeWeightParamNames, n_d, n_a, n_z, N_j, n_p, pi_z, d_grid, a_grid, z_grid, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params, DiscountFactorParamNames, [], [], [], GEPriceParamNames,heteroagentoptions7, simoptions, vfoptions);
catch ME
    fired=contains(ME.message,'which is N_j-by-1 (put');
end
refusalname{end+1}='scalar eqn paired with an N_j-by-1 price'; refusalfired(end+1)=fired;
% (e) the CPU
vfoptions7=vfoptions; vfoptions7.parallel=1; fired=0;
try
    HeteroAgentStationaryEqm_Case1_FHorz(jequaloneDist,AgeWeightParamNames, n_d, n_a, n_z, N_j, n_p, pi_z, d_grid, a_grid, z_grid, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params, DiscountFactorParamNames, [], [], [], GEPriceParamNames,heteroagentoptions5, simoptions, vfoptions7);
catch ME
    fired=contains(ME.message,'are only implemented on the GPU');
end
refusalname{end+1}='on the CPU'; refusalfired(end+1)=fired;
% (f) n_p and p_grid
heteroagentoptions7=heteroagentoptions5; heteroagentoptions7.p_grid=linspace(0,1,3)'; fired=0;
try
    HeteroAgentStationaryEqm_Case1_FHorz(jequaloneDist,AgeWeightParamNames, n_d, n_a, n_z, N_j, 3, pi_z, d_grid, a_grid, z_grid, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params, DiscountFactorParamNames, [], [], [], GEPriceParamNames,heteroagentoptions7, simoptions, vfoptions);
catch ME
    fired=contains(ME.message,'Cannot use n_p and p_grid');
end
refusalname{end+1}='n_p and p_grid'; refusalfired(end+1)=fired;
fprintf('\n=== FHorz GE_by_age: (7) refusals ===\n')
for rr=1:length(refusalname)
    fprintf('GE_by_age: (7) refused: %s, should be one: %i \n',refusalname{rr},refusalfired(rr))
end

output.p_eqm5=p_eqm5;
output.p_eqm9=p_eqm9;
output.p_eqm8=p_eqm8;
output.GEcondns5=GEcondns5;
output.stablepop=stablepop;
output.meanaj_byhand=meanaj_byhand;

end

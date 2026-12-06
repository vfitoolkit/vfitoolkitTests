function output=CoreStationaryGE_FHorz_PType_GEbyage()
% FHorz stationary GE with permanent types (HeteroAgentStationaryEqm_Case1_FHorz_PType) and general eqm eqns that depend
% on age (heteroagentoptions.GE_by_age), alone and together with GEptype; general eqm prices that are N_j-by-1 (common,
% and by ptype as a structure of N_j-by-1); the age weights as a general eqm price (by ptype too); and a CustomModelStats
% (with the PType signature) that returns an age profile pooled across ptypes. Added 2026-12-04, the PType version of
% doPart(19) (CoreStationaryGE_FHorz_GEbyage), on its model:
%   exogenous labor kappa_j*z, no d; budget c=(1+r)a+(1-tau)*w*kappa_j*z+Tr+theta*H_j-aprime; r and w fixed.
%   Tr (scalar) GovBudget: Tr-tau*w*N=0; H (N_j-by-1) HLaw: H-meanaj=0 (by age); mewj (N_j-by-1) PopLaw: mewj-stablepop=0
%   (by age), mewj the age weights. Shooting replaces each price with its target (add=0, factor=1).
%
% Checks
%  (1) two identical types (ptweights 0.6, 0.4), common prices, against the model without permanent types: shooting
%      (fminalgo=5) and Anderson (fminalgo=9), the same number of iterations (maxiter=30), identity; the shapes
%  (2) GEptype and GE_by_age together: two types that differ in kappa_j and popgrowth, Tr and mewj by ptype (a structure,
%      mewj N_j-by-1 for each), H fixed (theta=0), against two solo solves without permanent types, identity; each ptype's
%      mewj is its own stable population, and Tr its own tau*w*sum(mewj.*kappa_j) (the solved age weights by ptype are
%      used by each ptype's stationary dist); the two ptypes' age weights differ; the shapes; GEptype_vectoroutput=1;
%      maxiter=0 at the solution; Anderson agrees with shooting
%  (3) refusals, as a set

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
heteroagentoptions.maxiter=30; % the same number of iterations for the solves being compared (H only converges to a floor of about 1e-4, see doPart(19))
heteroagentoptions.GE_by_age={'PopLaw','HLaw'};
howtoupdate={'PopLaw','mewj',0,1;...
             'HLaw','H',0,1;...
             'GovBudget','Tr',0,1};

% Mean assets by age, from the (age-weighted) stationary dist; without permanent types, and pooled across two ptypes
CMS=@(V,Policy,StationaryDist,Parameters,FnsToEvaluate,n_d,n_a,n_z,N_j,d_grid,a_grid,z_gridvals_J,pi_z_J,heteroagentoptions,vfoptions,simoptions) ...
    struct('meanaj',gather(reshape(sum(sum(a_grid.*reshape(StationaryDist,[n_a,n_z,N_j]),1),2),1,N_j)./reshape(sum(sum(reshape(StationaryDist,[n_a,n_z,N_j]),1),2),1,N_j)));
CMS_PT=@(V,Policy,StationaryDist,Parameters,FnsToEvaluate,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_gridvals_J,pi_z_J,heteroagentoptions,vfoptions,simoptions) ...
    struct('meanaj',gather((StationaryDist.ptweights(1)*reshape(sum(sum(a_grid.*reshape(StationaryDist.(Names_i{1}),[n_a,n_z,N_j]),1),2),1,N_j)+StationaryDist.ptweights(2)*reshape(sum(sum(a_grid.*reshape(StationaryDist.(Names_i{2}),[n_a,n_z,N_j]),1),2),1,N_j)) ...
    ./(StationaryDist.ptweights(1)*reshape(sum(sum(reshape(StationaryDist.(Names_i{1}),[n_a,n_z,N_j]),1),2),1,N_j)+StationaryDist.ptweights(2)*reshape(sum(sum(reshape(StationaryDist.(Names_i{2}),[n_a,n_z,N_j]),1),2),1,N_j))));

Names_i={'low','high'};
N_i=2;
PTypeDistParamNames={'ptweights'};

%% (1) Two identical types vs without permanent types
fprintf('\n=== FHorz PType GE_by_age: (1) two identical types vs without permanent types ===\n')
Params1=Params;
Params1.ptweights=[0.6;0.4];
for algo=[5,9]
    heteroagentoptionsN=heteroagentoptions;
    heteroagentoptionsN.fminalgo=algo;
    heteroagentoptionsN.(['fminalgo',num2str(algo)]).howtoupdate=howtoupdate;
    heteroagentoptionsN.CustomModelStats=CMS;
    [p_eqmN,GEcondnsN]=HeteroAgentStationaryEqm_Case1_FHorz(jequaloneDist,AgeWeightParamNames, n_d, n_a, n_z, N_j, n_p, pi_z, d_grid, a_grid, z_grid, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params, DiscountFactorParamNames, [], [], [], GEPriceParamNames,heteroagentoptionsN, simoptions, vfoptions);
    heteroagentoptionsP=heteroagentoptionsN;
    heteroagentoptionsP.CustomModelStats=CMS_PT;
    [p_eqmP,GEcondnsP]=HeteroAgentStationaryEqm_Case1_FHorz_PType(n_d, n_a, n_z, N_j, Names_i, n_p, pi_z, d_grid, a_grid, z_grid, jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params1, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames, heteroagentoptionsP, simoptions, vfoptions);
    fprintf('PType GE_by_age: (1) fminalgo=%i, identical types vs without permanent types, p_eqm (Tr, H, mewj), this should be zero: %.3e \n',algo,max(abs([p_eqmP.Tr-p_eqmN.Tr; p_eqmP.H-p_eqmN.H; p_eqmP.mewj-p_eqmN.mewj])))
    fprintf('PType GE_by_age: (1) fminalgo=%i, identical types vs without permanent types, the general eqm conditions, this should be zero: %.3e \n',algo,max(abs([GEcondnsP.PopLaw-GEcondnsN.PopLaw, GEcondnsP.HLaw-GEcondnsN.HLaw, GEcondnsP.GovBudget-GEcondnsN.GovBudget])))
    if algo==5
        fprintf('PType GE_by_age: (1) the shapes: p_eqm.H and p_eqm.mewj N_j-by-1, GEcondns.HLaw and .PopLaw 1-by-N_j, this should be one: %i \n',isequal(size(p_eqmP.H),[N_j,1]) && isequal(size(p_eqmP.mewj),[N_j,1]) && isequal(size(GEcondnsP.HLaw),[1,N_j]) && isequal(size(GEcondnsP.PopLaw),[1,N_j]) && isscalar(p_eqmP.Tr))
        fprintf('PType GE_by_age: (1) for scale, H, this should NOT be zero: %.3e \n',max(abs(p_eqmP.H)))
    end
end

%% (2) GEptype and GE_by_age together, two different types, vs two solo solves
fprintf('\n=== FHorz PType GE_by_age: (2) GEptype and GE_by_age, two different types vs solo solves ===\n')
GeneralEqmEqns2=struct();
GeneralEqmEqns2.PopLaw=GeneralEqmEqns.PopLaw;
GeneralEqmEqns2.GovBudget=GeneralEqmEqns.GovBudget;
GEPriceParamNames2={'Tr','mewj'};
howtoupdate2={'GovBudget','Tr',0,1; 'PopLaw','mewj',0,1};
Params2=Params;
Params2.theta=0;
Params2.H=zeros(N_j,1); % not a price here
Params2.kappa_j=struct('low',Params.kappa_j,'high',1.3*Params.kappa_j);
Params2.popgrowth=struct('low',0.01,'high',0.03);
Params2.ptweights=[0.7;0.3];
Params2.Tr=struct('low',0.1,'high',0.1);
Params2.mewj=struct('low',ones(N_j,1)/N_j,'high',ones(N_j,1)/N_j);
heteroagentoptions2=heteroagentoptions;
heteroagentoptions2.maxiter=200;
heteroagentoptions2.GE_by_age={'PopLaw'};
heteroagentoptions2.GEptype={'PopLaw','GovBudget'};
heteroagentoptions2.fminalgo=5;
heteroagentoptions2.fminalgo5.howtoupdate=howtoupdate2;
[p_eqm2,GEcondns2]=HeteroAgentStationaryEqm_Case1_FHorz_PType(n_d, n_a, n_z, N_j, Names_i, n_p, pi_z, d_grid, a_grid, z_grid, jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqns2, Params2, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames2, heteroagentoptions2, simoptions, vfoptions);
for ii=1:N_i
    nm=Names_i{ii};
    Params2S=Params2;
    Params2S.kappa_j=Params2.kappa_j.(nm);
    Params2S.popgrowth=Params2.popgrowth.(nm);
    Params2S.Tr=0.1;
    Params2S.mewj=ones(N_j,1)/N_j;
    heteroagentoptions2S=rmfield(heteroagentoptions2,'GEptype');
    p_eqm2S=HeteroAgentStationaryEqm_Case1_FHorz(jequaloneDist,AgeWeightParamNames, n_d, n_a, n_z, N_j, n_p, pi_z, d_grid, a_grid, z_grid, ReturnFn, FnsToEvaluate, GeneralEqmEqns2, Params2S, DiscountFactorParamNames, [], [], [], GEPriceParamNames2,heteroagentoptions2S, simoptions, vfoptions);
    fprintf('PType GE_by_age: (2) GEptype and GE_by_age, PType vs solo, Tr (type %s), this should be zero: %.3e \n',nm,abs(p_eqm2.Tr.(nm)-p_eqm2S.Tr))
    fprintf('PType GE_by_age: (2) GEptype and GE_by_age, PType vs solo, mewj (type %s), this should be zero: %.3e \n',nm,max(abs(p_eqm2.mewj.(nm)-p_eqm2S.mewj)))
    stablepop=zeros(N_j,1);
    stablepop(1)=1;
    for jj=2:N_j
        stablepop(jj)=stablepop(jj-1)*Params.sj(jj-1)/(1+Params2.popgrowth.(nm));
    end
    stablepop=stablepop/sum(stablepop);
    fprintf('PType GE_by_age: (2) mewj (type %s) vs its own stable population (loop), this should be zero: %.3e \n',nm,max(abs(p_eqm2.mewj.(nm)-stablepop)))
    fprintf('PType GE_by_age: (2) Tr (type %s) vs tau*w*sum(mewj.*kappa_j) of the type, this should be zero: %.3e \n',nm,abs(p_eqm2.Tr.(nm)-Params.tau*Params.w*sum(stablepop.*Params2.kappa_j.(nm)')))
end
fprintf('PType GE_by_age: (2) the two ptypes'' age weights, this should NOT be zero: %.3e \n',max(abs(p_eqm2.mewj.low-p_eqm2.mewj.high)))
fprintf('PType GE_by_age: (2) the shapes: p_eqm.mewj.low N_j-by-1, GEcondns.PopLaw 1-by-(N_i*N_j), GEcondns.GovBudget 1-by-N_i, this should be one: %i \n',isequal(size(p_eqm2.mewj.low),[N_j,1]) && isequal(size(GEcondns2.PopLaw),[1,N_i*N_j]) && isequal(size(GEcondns2.GovBudget),[1,N_i]) && isscalar(p_eqm2.Tr.high))
% GEptype_vectoroutput=1: the price by ptype stacked, (N_i*N_j)-by-1
heteroagentoptions2V=heteroagentoptions2;
heteroagentoptions2V.GEptype_vectoroutput=1;
p_eqm2V=HeteroAgentStationaryEqm_Case1_FHorz_PType(n_d, n_a, n_z, N_j, Names_i, n_p, pi_z, d_grid, a_grid, z_grid, jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqns2, Params2, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames2, heteroagentoptions2V, simoptions, vfoptions);
fprintf('PType GE_by_age: (2) GEptype_vectoroutput=1, mewj is [low;high], this should be zero: %.3e \n',max(abs(p_eqm2V.mewj-[p_eqm2.mewj.low;p_eqm2.mewj.high]))+(~isequal(size(p_eqm2V.mewj),[N_i*N_j,1]))*1e10)
% maxiter=0 at the solution
Params2E=Params2;
Params2E.Tr=p_eqm2.Tr;
Params2E.mewj=p_eqm2.mewj;
heteroagentoptions20=heteroagentoptions2;
heteroagentoptions20.maxiter=0;
[~,GEcondns20]=HeteroAgentStationaryEqm_Case1_FHorz_PType(n_d, n_a, n_z, N_j, Names_i, n_p, pi_z, d_grid, a_grid, z_grid, jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqns2, Params2E, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames2, heteroagentoptions20, simoptions, vfoptions);
fprintf('PType GE_by_age: (2) maxiter=0 at the solution, number of conditions, this should be one: %i \n',(numel(GEcondns20.PopLaw)+numel(GEcondns20.GovBudget))==N_i*N_j+N_i)
fprintf('PType GE_by_age: (2) maxiter=0 at the solution, largest condition, this should be zero: %.3e \n',max(abs([GEcondns20.PopLaw,GEcondns20.GovBudget])))
[~,GEcondns20guess]=HeteroAgentStationaryEqm_Case1_FHorz_PType(n_d, n_a, n_z, N_j, Names_i, n_p, pi_z, d_grid, a_grid, z_grid, jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqns2, Params2, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames2, heteroagentoptions20, simoptions, vfoptions);
fprintf('PType GE_by_age: (2) maxiter=0 at the initial guess, largest condition, this should NOT be zero: %.3e \n',max(abs([GEcondns20guess.PopLaw,GEcondns20guess.GovBudget])))
% Anderson
heteroagentoptions29=rmfield(heteroagentoptions2,'fminalgo5');
heteroagentoptions29.fminalgo=9;
heteroagentoptions29.fminalgo9.howtoupdate=howtoupdate2;
p_eqm29=HeteroAgentStationaryEqm_Case1_FHorz_PType(n_d, n_a, n_z, N_j, Names_i, n_p, pi_z, d_grid, a_grid, z_grid, jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqns2, Params2, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames2, heteroagentoptions29, simoptions, vfoptions);
fprintf('PType GE_by_age: (2) Anderson vs shooting, this should be near zero: %.3e \n',max(abs([p_eqm29.Tr.low-p_eqm2.Tr.low; p_eqm29.Tr.high-p_eqm2.Tr.high; p_eqm29.mewj.low-p_eqm2.mewj.low; p_eqm29.mewj.high-p_eqm2.mewj.high])))

%% (3) Refusals, as a set
refusalname={}; refusalfired=[];
% (a) a GE_by_age name that is not a GE eqn
heteroagentoptions3=heteroagentoptions2; heteroagentoptions3.GE_by_age={'PopLaw','nothere'}; fired=0;
try
    HeteroAgentStationaryEqm_Case1_FHorz_PType(n_d, n_a, n_z, N_j, Names_i, n_p, pi_z, d_grid, a_grid, z_grid, jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqns2, Params2, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames2, heteroagentoptions3, simoptions, vfoptions);
catch ME
    fired=contains(ME.message,'is not one of the GeneralEqmEqns');
end
refusalname{end+1}='GE_by_age name that is not a GE eqn'; refusalfired(end+1)=fired;
% (b) shooting pairs an eqn that depends on age with a price that does not
heteroagentoptions3=heteroagentoptions2; heteroagentoptions3.GE_by_age={'PopLaw','GovBudget'}; fired=0;
try
    HeteroAgentStationaryEqm_Case1_FHorz_PType(n_d, n_a, n_z, N_j, Names_i, n_p, pi_z, d_grid, a_grid, z_grid, jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqns2, Params2, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames2, heteroagentoptions3, simoptions, vfoptions);
catch ME
    fired=contains(ME.message,'but only one of them depends on age');
end
refusalname{end+1}='by-age eqn paired with a price that does not depend on age'; refusalfired(end+1)=fired;
% (c) shooting pairs an eqn that depends on ptype with a price that does not
Params3=Params2; Params3.Tr=0.1; fired=0;
try
    HeteroAgentStationaryEqm_Case1_FHorz_PType(n_d, n_a, n_z, N_j, Names_i, n_p, pi_z, d_grid, a_grid, z_grid, jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqns2, Params3, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames2, heteroagentoptions2, simoptions, vfoptions);
catch ME
    fired=contains(ME.message,'but only one of them depends on permanent type');
end
refusalname{end+1}='GEptype eqn paired with a price that does not depend on ptype'; refusalfired(end+1)=fired;
% (d) a price by ptype whose fields are neither scalars nor N_j-by-1
Params3=Params2; Params3.mewj=struct('low',ones(3,1),'high',ones(3,1)); fired=0;
try
    HeteroAgentStationaryEqm_Case1_FHorz_PType(n_d, n_a, n_z, N_j, Names_i, n_p, pi_z, d_grid, a_grid, z_grid, jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqns2, Params3, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames2, heteroagentoptions2, simoptions, vfoptions);
catch ME
    fired=contains(ME.message,'each of its fields must be a scalar, or N_j-by-1');
end
refusalname{end+1}='price by ptype whose fields are neither scalars nor N_j-by-1'; refusalfired(end+1)=fired;
% (e) the CPU
vfoptions3=vfoptions; vfoptions3.parallel=1; fired=0;
try
    HeteroAgentStationaryEqm_Case1_FHorz_PType(n_d, n_a, n_z, N_j, Names_i, n_p, pi_z, d_grid, a_grid, z_grid, jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqns2, Params2, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames2, heteroagentoptions2, simoptions, vfoptions3);
catch ME
    fired=contains(ME.message,'are only implemented on the GPU');
end
refusalname{end+1}='on the CPU'; refusalfired(end+1)=fired;
% (f) n_p and p_grid
heteroagentoptions3=heteroagentoptions2; heteroagentoptions3.p_grid=linspace(0,1,3)'; fired=0;
try
    HeteroAgentStationaryEqm_Case1_FHorz_PType(n_d, n_a, n_z, N_j, Names_i, 3, pi_z, d_grid, a_grid, z_grid, jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqns2, Params2, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames2, heteroagentoptions3, simoptions, vfoptions);
catch ME
    fired=contains(ME.message,'Cannot use n_p and p_grid');
end
refusalname{end+1}='n_p and p_grid'; refusalfired(end+1)=fired;
% (g) N_j that differs across ptypes
N_j3=struct('low',N_j,'high',N_j-1); fired=0;
try
    HeteroAgentStationaryEqm_Case1_FHorz_PType(n_d, n_a, n_z, N_j3, Names_i, n_p, pi_z, d_grid, a_grid, z_grid, jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqns2, Params2, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames2, heteroagentoptions2, simoptions, vfoptions);
catch ME
    fired=contains(ME.message,'require every permanent type to have the same N_j');
end
refusalname{end+1}='N_j that differs across ptypes'; refusalfired(end+1)=fired;
% (h) N_i=N_j and a price that is a vector of that length (not a structure): ambiguous
Params3=Params; Params3.ptweights=ones(N_j,1)/N_j; fired=0;
heteroagentoptions3=heteroagentoptions; heteroagentoptions3.fminalgo=5; heteroagentoptions3.fminalgo5.howtoupdate=howtoupdate; heteroagentoptions3.CustomModelStats=CMS_PT;
try
    HeteroAgentStationaryEqm_Case1_FHorz_PType(n_d, n_a, n_z, N_j, N_j, n_p, pi_z, d_grid, a_grid, z_grid, jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params3, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames, heteroagentoptions3, simoptions, vfoptions);
catch ME
    fired=contains(ME.message,'so it is not clear if it depends on permanent type or on age');
end
refusalname{end+1}='N_i=N_j and a price that is a vector of that length'; refusalfired(end+1)=fired;
fprintf('\n=== FHorz PType GE_by_age: (3) refusals ===\n')
for rr=1:length(refusalname)
    fprintf('PType GE_by_age: (3) refused: %s, should be one: %i \n',refusalname{rr},refusalfired(rr))
end

output.p_eqm2=p_eqm2;
output.GEcondns2=GEcondns2;

end

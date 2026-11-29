function R=PCS_FHorz()
% FHorz value function iteration through the plain builder families: plain, divide-and-conquer,
% lowmemory, grid interpolation, DC+GI, e, semiz, noz, CPU; plus one StationaryDist + AggVars
% (FnsToEvaluate go through CreateCellFromParams, whose gather/double behaviour changes).
% Model and grids are those of CoreFHorzTests (CoreFHorz_setup.m).

n_d=9;
n_a=101;
n_z=5;
n_e=3;
N_j=20;
d_grid=linspace(0,1,n_d)';
a_grid=5*linspace(0,1,n_a)'.^3;
[z_grid,pi_z]=discretizeAR1_FarmerToda(0,0.9,0.03,n_z);
z_grid=exp(z_grid);
[e_grid,pi_e]=discretizeAR1_FarmerToda(0,0,0.1,n_e);
pi_e=pi_e(1,:)';
e_grid=exp(e_grid);

Params.beta=0.95;
DiscountFactorParamNames={'beta'};
Params.mewj=ones(1,N_j)/N_j;
AgeWeightParamNames={'mewj'};
Params.sigma=2;
Params.eta=1.5;
Params.varphi=0.8;
Params.w=1;
Params.r=0.05;
Params.Jr=16;
Params.pension=0.5;
Params.agej=1:1:N_j;
Params.kappa_j=[0.5:0.1:1,ones(1,9),zeros(1,5)];
Params.uempbenefit=0.2;
Params.searcheffortcost=0.6;
Params.probfindjob=0.7;
Params.problosejob=0.3;

ReturnFn=@(d,aprime,a,z,r,w,kappa_j,sigma,eta,varphi,agej,Jr,pension) PCS_FH_ReturnFn_d_z(d,aprime,a,z,r,w,kappa_j,sigma,eta,varphi,agej,Jr,pension);

%% plain (d,z)
vfoptions=struct();
[V,Policy]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptions);
R.FH_plain.V=gather(V); R.FH_plain.Policy=gather(Policy);
fprintf('FH_plain done \n')

% StationaryDist and AggVars on the plain solution
jequaloneDist=zeros(n_a,n_z,'gpuArray');
jequaloneDist(1,ceil(n_z/2))=1;
simoptions=struct();
StationaryDist=StationaryDist_FHorz_Case1(jequaloneDist,AgeWeightParamNames,Policy,n_d,n_a,n_z,N_j,pi_z,Params,simoptions);
FnsToEvaluate.assets=@(d,aprime,a,z) a;
FnsToEvaluate.earnings=@(d,aprime,a,z,w,kappa_j) w*kappa_j*z*d;
AggVars=EvalFnOnAgentDist_AggVars_FHorz_Case1(StationaryDist,Policy,FnsToEvaluate,Params,[],n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,simoptions);
R.FH_plain_dist.StationaryDist=gather(StationaryDist);
R.FH_plain_dist.assets=gather(AggVars.assets.Mean);
R.FH_plain_dist.earnings=gather(AggVars.earnings.Mean);
fprintf('FH_plain_dist done \n')

%% divide-and-conquer
vfoptions=struct();
vfoptions.divideandconquer=1;
[V,Policy]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptions);
R.FH_DC.V=gather(V); R.FH_DC.Policy=gather(Policy);
fprintf('FH_DC done \n')

%% divide-and-conquer + lowmemory
vfoptions.lowmemory=1;
[V,Policy]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptions);
R.FH_DC_lowmem.V=gather(V); R.FH_DC_lowmem.Policy=gather(Policy);
fprintf('FH_DC_lowmem done \n')

%% lowmemory
vfoptions=struct();
vfoptions.lowmemory=1;
[V,Policy]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptions);
R.FH_lowmem.V=gather(V); R.FH_lowmem.Policy=gather(Policy);
fprintf('FH_lowmem done \n')

%% grid interpolation layer
vfoptions=struct();
vfoptions.gridinterplayer=1;
vfoptions.ngridinterp=5;
[V,Policy]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptions);
R.FH_GI.V=gather(V); R.FH_GI.Policy=gather(Policy);
fprintf('FH_GI done \n')

%% grid interpolation layer + lowmemory
vfoptions.lowmemory=1;
[V,Policy]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptions);
R.FH_GI_lowmem.V=gather(V); R.FH_GI_lowmem.Policy=gather(Policy);
fprintf('FH_GI_lowmem done \n')

%% divide-and-conquer + grid interpolation layer
vfoptions=struct();
vfoptions.divideandconquer=1;
vfoptions.gridinterplayer=1;
vfoptions.ngridinterp=5;
[V,Policy]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptions);
R.FH_DC_GI.V=gather(V); R.FH_DC_GI.Policy=gather(Policy);
fprintf('FH_DC_GI done \n')

%% noz, with and without divide-and-conquer
ReturnFn_noz=@(d,aprime,a,r,w,kappa_j,sigma,eta,varphi,agej,Jr,pension) PCS_FH_ReturnFn_d_z(d,aprime,a,1,r,w,kappa_j,sigma,eta,varphi,agej,Jr,pension);
vfoptions=struct();
[V,Policy]=ValueFnIter_Case1_FHorz(n_d,n_a,0,N_j,d_grid,a_grid,[],[],ReturnFn_noz,Params,DiscountFactorParamNames,[],vfoptions);
R.FH_noz.V=gather(V); R.FH_noz.Policy=gather(Policy);
fprintf('FH_noz done \n')
vfoptions.divideandconquer=1;
[V,Policy]=ValueFnIter_Case1_FHorz(n_d,n_a,0,N_j,d_grid,a_grid,[],[],ReturnFn_noz,Params,DiscountFactorParamNames,[],vfoptions);
R.FH_noz_DC.V=gather(V); R.FH_noz_DC.Policy=gather(Policy);
fprintf('FH_noz_DC done \n')

%% e: plain, DC, GI, lowmemory
ReturnFn_e=@(d,aprime,a,z,e,r,w,kappa_j,sigma,eta,varphi,agej,Jr,pension) PCS_FH_ReturnFn_d_z_e(d,aprime,a,z,e,r,w,kappa_j,sigma,eta,varphi,agej,Jr,pension);
vfoptions=struct();
vfoptions.n_e=n_e;
vfoptions.e_grid=e_grid;
vfoptions.pi_e=pi_e;
[V,Policy]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn_e,Params,DiscountFactorParamNames,[],vfoptions);
R.FH_e.V=gather(V); R.FH_e.Policy=gather(Policy);
fprintf('FH_e done \n')
vfoptionsDC=vfoptions;
vfoptionsDC.divideandconquer=1;
[V,Policy]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn_e,Params,DiscountFactorParamNames,[],vfoptionsDC);
R.FH_e_DC.V=gather(V); R.FH_e_DC.Policy=gather(Policy);
fprintf('FH_e_DC done \n')
vfoptionsGI=vfoptions;
vfoptionsGI.gridinterplayer=1;
vfoptionsGI.ngridinterp=5;
[V,Policy]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn_e,Params,DiscountFactorParamNames,[],vfoptionsGI);
R.FH_e_GI.V=gather(V); R.FH_e_GI.Policy=gather(Policy);
fprintf('FH_e_GI done \n')
vfoptionsLM=vfoptions;
vfoptionsLM.lowmemory=1;
[V,Policy]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn_e,Params,DiscountFactorParamNames,[],vfoptionsLM);
R.FH_e_lowmem.V=gather(V); R.FH_e_lowmem.Policy=gather(Policy);
fprintf('FH_e_lowmem done \n')

%% semiz: plain, DC, GI
ReturnFn_semiz=@(d1,d2,aprime,a,semiz,z,r,w,kappa_j,sigma,agej,Jr,pension,eta,varphi,uempbenefit,searcheffortcost) PCS_FH_ReturnFn_d1_z_semiz(d1,d2,aprime,a,semiz,z,r,w,kappa_j,sigma,agej,Jr,pension,eta,varphi,uempbenefit,searcheffortcost);
n_d_semiz=[n_d,2];
d_grid_semiz=[d_grid; 0; 1];
vfoptions=struct();
vfoptions.n_semiz=2;
vfoptions.semiz_grid=[0; 1];
vfoptions.SemiExoStateFn=@(n,nprime,dsemiz,probfindjob,problosejob) PCS_FH_SemiExoStateFn(n,nprime,dsemiz,probfindjob,problosejob);
[V,Policy]=ValueFnIter_Case1_FHorz(n_d_semiz,n_a,n_z,N_j,d_grid_semiz,a_grid,z_grid,pi_z,ReturnFn_semiz,Params,DiscountFactorParamNames,[],vfoptions);
R.FH_semiz.V=gather(V); R.FH_semiz.Policy=gather(Policy);
fprintf('FH_semiz done \n')
vfoptionsDC=vfoptions;
vfoptionsDC.divideandconquer=1;
[V,Policy]=ValueFnIter_Case1_FHorz(n_d_semiz,n_a,n_z,N_j,d_grid_semiz,a_grid,z_grid,pi_z,ReturnFn_semiz,Params,DiscountFactorParamNames,[],vfoptionsDC);
R.FH_semiz_DC.V=gather(V); R.FH_semiz_DC.Policy=gather(Policy);
fprintf('FH_semiz_DC done \n')
vfoptionsGI=vfoptions;
vfoptionsGI.gridinterplayer=1;
vfoptionsGI.ngridinterp=5;
[V,Policy]=ValueFnIter_Case1_FHorz(n_d_semiz,n_a,n_z,N_j,d_grid_semiz,a_grid,z_grid,pi_z,ReturnFn_semiz,Params,DiscountFactorParamNames,[],vfoptionsGI);
R.FH_semiz_GI.V=gather(V); R.FH_semiz_GI.Policy=gather(Policy);
fprintf('FH_semiz_GI done \n')

%% CPU (parallel=1): ValueFnIter_FHorz_Par1_raw and CreateReturnFnMatrix_Disc_CPU
vfoptions=struct();
vfoptions.parallel=1;
[V,Policy]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptions);
R.FH_CPU.V=gather(V); R.FH_CPU.Policy=gather(Policy);
fprintf('FH_CPU done \n')

end

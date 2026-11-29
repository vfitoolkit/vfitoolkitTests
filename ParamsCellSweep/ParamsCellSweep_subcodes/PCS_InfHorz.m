function R=PCS_InfHorz()
% InfHorz value function iteration through every builder family that ValueFnIter_InfHorz reaches
% with default options: plain, lowmemory, grid interpolation (Refine_postGI), e, semiz, noz, CPU.
% Model and grids are those of CoreInfHorzTests (CoreInfHorz_setup.m), with the return functions
% copied under PCS_ names so that they cannot clash with the same-named FHorz bank functions.

n_d=9;
n_a=101;
n_z=5;
n_e=3;
d_grid=linspace(0,1,n_d)';
a_grid=5*linspace(0,1,n_a)'.^3;
[z_grid,pi_z]=discretizeAR1_FarmerToda(0,0.9,0.03,n_z);
z_grid=exp(z_grid);
[e_grid,pi_e]=discretizeAR1_FarmerToda(0,0,0.1,n_e);
pi_e=pi_e(1,:)';
e_grid=exp(e_grid);

Params.beta=0.95;
DiscountFactorParamNames={'beta'};
Params.sigma=2;
Params.eta=1.5;
Params.varphi=0.8;
Params.w=1;
Params.r=0.05;
Params.uempbenefit=0.2;
Params.searcheffortcost=0.6;
Params.probfindjob=0.7;
Params.problosejob=0.3;

ReturnFn=@(d,aprime,a,z,r,w,sigma,eta,varphi) PCS_IH_ReturnFn_d_z(d,aprime,a,z,r,w,sigma,eta,varphi);

%% plain (d,z)
vfoptions=struct();
[V,Policy]=ValueFnIter_InfHorz(n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptions);
R.IH_plain.V=gather(V); R.IH_plain.Policy=gather(Policy);
fprintf('IH_plain done \n')

%% lowmemory
vfoptions=struct();
vfoptions.lowmemory=1;
[V,Policy]=ValueFnIter_InfHorz(n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptions);
R.IH_lowmem.V=gather(V); R.IH_lowmem.Policy=gather(Policy);
fprintf('IH_lowmem done \n')

%% grid interpolation layer
vfoptions=struct();
vfoptions.gridinterplayer=1;
vfoptions.ngridinterp=5;
[V,Policy]=ValueFnIter_InfHorz(n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptions);
R.IH_GI.V=gather(V); R.IH_GI.Policy=gather(Policy);
fprintf('IH_GI done \n')

%% grid interpolation layer + lowmemory
vfoptions.lowmemory=1;
[V,Policy]=ValueFnIter_InfHorz(n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptions);
R.IH_GI_lowmem.V=gather(V); R.IH_GI_lowmem.Policy=gather(Policy);
fprintf('IH_GI_lowmem done \n')

%% noz (z fixed at 1 inside the return fn; a literal, not a captured variable)
ReturnFn_noz=@(d,aprime,a,r,w,sigma,eta,varphi) PCS_IH_ReturnFn_d_z(d,aprime,a,1,r,w,sigma,eta,varphi);
vfoptions=struct();
[V,Policy]=ValueFnIter_InfHorz(n_d,n_a,0,d_grid,a_grid,[],[],ReturnFn_noz,Params,DiscountFactorParamNames,[],vfoptions);
R.IH_noz.V=gather(V); R.IH_noz.Policy=gather(Policy);
fprintf('IH_noz done \n')

%% e
ReturnFn_e=@(d,aprime,a,z,e,r,w,sigma,eta,varphi) PCS_IH_ReturnFn_d_z_e(d,aprime,a,z,e,r,w,sigma,eta,varphi);
vfoptions=struct();
vfoptions.n_e=n_e;
vfoptions.e_grid=e_grid;
vfoptions.pi_e=pi_e;
[V,Policy]=ValueFnIter_InfHorz(n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z,ReturnFn_e,Params,DiscountFactorParamNames,[],vfoptions);
R.IH_e.V=gather(V); R.IH_e.Policy=gather(Policy);
fprintf('IH_e done \n')

%% e + lowmemory
vfoptions.lowmemory=1;
[V,Policy]=ValueFnIter_InfHorz(n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z,ReturnFn_e,Params,DiscountFactorParamNames,[],vfoptions);
R.IH_e_lowmem.V=gather(V); R.IH_e_lowmem.Policy=gather(Policy);
fprintf('IH_e_lowmem done \n')

%% semiz (d1 labour, d2 search effort)
ReturnFn_semiz=@(d1,d2,aprime,a,semiz,z,r,w,sigma,eta,varphi,uempbenefit,searcheffortcost) PCS_IH_ReturnFn_d1_z_semiz(d1,d2,aprime,a,semiz,z,r,w,sigma,eta,varphi,uempbenefit,searcheffortcost);
n_d_semiz=[n_d,2];
d_grid_semiz=[d_grid; 0; 1];
vfoptions=struct();
vfoptions.n_semiz=2;
vfoptions.semiz_grid=[0; 1];
vfoptions.SemiExoStateFn=@(n,nprime,dsemiz,probfindjob,problosejob) PCS_IH_SemiExoStateFn(n,nprime,dsemiz,probfindjob,problosejob);
[V,Policy]=ValueFnIter_InfHorz(n_d_semiz,n_a,n_z,d_grid_semiz,a_grid,z_grid,pi_z,ReturnFn_semiz,Params,DiscountFactorParamNames,[],vfoptions);
R.IH_semiz.V=gather(V); R.IH_semiz.Policy=gather(Policy);
fprintf('IH_semiz done \n')

%% semiz + grid interpolation layer
vfoptions.gridinterplayer=1;
vfoptions.ngridinterp=5;
[V,Policy]=ValueFnIter_InfHorz(n_d_semiz,n_a,n_z,d_grid_semiz,a_grid,z_grid,pi_z,ReturnFn_semiz,Params,DiscountFactorParamNames,[],vfoptions);
R.IH_semiz_GI.V=gather(V); R.IH_semiz_GI.Policy=gather(Policy);
fprintf('IH_semiz_GI done \n')

%% CPU (parallel=1): CreateReturnFnMatrix_Disc_CPU
vfoptions=struct();
vfoptions.parallel=1;
[V,Policy]=ValueFnIter_InfHorz(n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptions);
R.IH_CPU.V=gather(V); R.IH_CPU.Policy=gather(Policy);
fprintf('IH_CPU done \n')

end

function R=PCS_FHorzFamilies()
% FHorz families whose builders or parameter vectors the sweep touches:
%   ExpAsset (CreateReturnFnMatrix_ExpAsset_*), GulPesendorfer (TemptationFnParamsVec -> Cell),
%   ResidAsset (rprimeFnParamsVec -> Cell, CreaterprimePolicyResidualAsset_Case1 via StationaryDist),
%   two standard endogenous states (DC2A builders), PType (age- and type-dependent parameter matrix).
% Setups follow CoreFHorzExpAssetTests, CoreFHorzGulPesendorferTests, CoreFHorzResidAssetTests,
% the with2A section of CoreFHorzTests, and CoreFHorzPTypeTests.

n_d=9;
n_a=101;
n_z=5;
N_j=20;
d_grid=linspace(0,1,n_d)';
a_grid=5*linspace(0,1,n_a)'.^3;
[z_grid,pi_z]=discretizeAR1_FarmerToda(0,0.9,0.03,n_z);
z_grid=exp(z_grid);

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

%% ExperienceAsset: plain, DC, GI
n_d_EA=[7,3];
d_grid_EA=[linspace(0,1,7)'; linspace(0,1,3)'];
n_a_EA=[101,13];
a_grid_EA=[5*linspace(0,1,101)'.^3; linspace(0,10,13)'];
Params.phi1=0.3;
Params.phi2=0.03;
ReturnFn_EA=@(d1,d2,a1prime,a1,a2,z,r,w,kappa_j,sigma,varphi,eta,agej,Jr,pension) PCS_EA_ReturnFn_d1_z(d1,d2,a1prime,a1,a2,z,r,w,kappa_j,sigma,varphi,eta,agej,Jr,pension);
vfoptions=struct();
vfoptions.experienceasset=1;
vfoptions.aprimeFn=@(d2,a2,phi1,phi2) PCS_EA_aprimeFn(d2,a2,phi1,phi2);
[V,Policy]=ValueFnIter_Case1_FHorz(n_d_EA,n_a_EA,n_z,N_j,d_grid_EA,a_grid_EA,z_grid,pi_z,ReturnFn_EA,Params,DiscountFactorParamNames,[],vfoptions);
R.EA_plain.V=gather(V); R.EA_plain.Policy=gather(Policy);
fprintf('EA_plain done \n')
vfoptionsDC=vfoptions;
vfoptionsDC.divideandconquer=1;
[V,Policy]=ValueFnIter_Case1_FHorz(n_d_EA,n_a_EA,n_z,N_j,d_grid_EA,a_grid_EA,z_grid,pi_z,ReturnFn_EA,Params,DiscountFactorParamNames,[],vfoptionsDC);
R.EA_DC.V=gather(V); R.EA_DC.Policy=gather(Policy);
fprintf('EA_DC done \n')
vfoptionsGI=vfoptions;
vfoptionsGI.gridinterplayer=1;
vfoptionsGI.ngridinterp=5;
[V,Policy]=ValueFnIter_Case1_FHorz(n_d_EA,n_a_EA,n_z,N_j,d_grid_EA,a_grid_EA,z_grid,pi_z,ReturnFn_EA,Params,DiscountFactorParamNames,[],vfoptionsGI);
R.EA_GI.V=gather(V); R.EA_GI.Policy=gather(Policy);
fprintf('EA_GI done \n')

%% GulPesendorfer: plain, DC, GI
Params.lambdaGP=0.1;
Params.shiftGP=0;
ReturnFn=@(d,aprime,a,z,r,w,kappa_j,sigma,eta,varphi,agej,Jr,pension) PCS_FH_ReturnFn_d_z(d,aprime,a,z,r,w,kappa_j,sigma,eta,varphi,agej,Jr,pension);
vfoptions=struct();
vfoptions.exoticpreferences='GulPesendorfer';
vfoptions.temptationFn=@(d,aprime,a,z,lambdaGP,shiftGP,r,w,kappa_j,sigma,agej,Jr,pension) PCS_FH_GPTemptationFn_d_z(d,aprime,a,z,lambdaGP,shiftGP,r,w,kappa_j,sigma,agej,Jr,pension);
[V,Policy]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptions);
R.GP_plain.V=gather(V); R.GP_plain.Policy=gather(Policy);
fprintf('GP_plain done \n')
vfoptionsDC=vfoptions;
vfoptionsDC.divideandconquer=1;
[V,Policy]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptionsDC);
R.GP_DC.V=gather(V); R.GP_DC.Policy=gather(Policy);
fprintf('GP_DC done \n')
vfoptionsGI=vfoptions;
vfoptionsGI.gridinterplayer=1;
vfoptionsGI.ngridinterp=5;
[V,Policy]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptionsGI);
R.GP_GI.V=gather(V); R.GP_GI.Policy=gather(Policy);
fprintf('GP_GI done \n')

%% ResidualAsset (with z; the toolkit has no residual asset without an exogenous state): plain,
% and the StationaryDist that calls CreaterprimePolicyResidualAsset_Case1
n_d_RA=7;
d_grid_RA=linspace(0,1,7)';
n_r=13;
n_a_RA=[101,n_r];
a_grid_RA=[5*linspace(0,1,101)'.^3; linspace(0,2,n_r)'];
Params.habit=0.2;
ReturnFn_RA=@(d1,a1prime,a1,clag,z,r,w,kappa_j,sigma,varphi,eta,agej,Jr,pension,habit) PCS_RA_ReturnFn_d1_z(d1,a1prime,a1,clag,z,r,w,kappa_j,sigma,varphi,eta,agej,Jr,pension,habit);
vfoptions=struct();
vfoptions.residualasset=1;
vfoptions.rprimeFn=@(d1,a1prime,a1,z,r,w,kappa_j,agej,Jr,pension,uempbenefit) PCS_RA_rprimeFn(d1,a1prime,a1,1,z,1,r,w,kappa_j,agej,Jr,pension,uempbenefit);
[V,Policy]=ValueFnIter_Case1_FHorz(n_d_RA,n_a_RA,n_z,N_j,d_grid_RA,a_grid_RA,z_grid,pi_z,ReturnFn_RA,Params,DiscountFactorParamNames,[],vfoptions);
R.RA_plain.V=gather(V); R.RA_plain.Policy=gather(Policy);
fprintf('RA_plain done \n')
simoptions=struct();
simoptions.residualasset=1;
simoptions.rprimeFn=vfoptions.rprimeFn;
simoptions.d_grid=d_grid_RA;
simoptions.a_grid=a_grid_RA;
simoptions.z_grid=z_grid;
jequaloneDist=zeros([n_a_RA,n_z],'gpuArray');
jequaloneDist(1,1,ceil(n_z/2))=1;
StationaryDist=StationaryDist_FHorz_Case1(jequaloneDist,AgeWeightParamNames,Policy,n_d_RA,n_a_RA,n_z,N_j,pi_z,Params,simoptions);
R.RA_plain_dist.StationaryDist=gather(StationaryDist);
fprintf('RA_plain_dist done \n')
% No DC or GI case: ValueFnIter_Case1_FHorz refuses both for residual assets.

%% Two standard endogenous states: plain, DC (DC2A builders), GI
n_a_2A=[n_a,4];
a_grid_2A=[a_grid; [0;1;2;3]];
Params.phi1=3; % note: overwrites the ExpAsset phi1, which is no longer used below
Params.phi2=0.1;
ReturnFn_2A=@(d,a1prime,a2prime,a1,a2,z,r,w,kappa_j,sigma,eta,varphi,agej,Jr,pension,phi1,phi2) PCS_FH_ReturnFn_d_z_2A(d,a1prime,a2prime,a1,a2,z,r,w,kappa_j,sigma,eta,varphi,agej,Jr,pension,phi1,phi2);
vfoptions=struct();
[V,Policy]=ValueFnIter_Case1_FHorz(n_d,n_a_2A,n_z,N_j,d_grid,a_grid_2A,z_grid,pi_z,ReturnFn_2A,Params,DiscountFactorParamNames,[],vfoptions);
R.W2A_plain.V=gather(V); R.W2A_plain.Policy=gather(Policy);
fprintf('W2A_plain done \n')
vfoptions.divideandconquer=1;
[V,Policy]=ValueFnIter_Case1_FHorz(n_d,n_a_2A,n_z,N_j,d_grid,a_grid_2A,z_grid,pi_z,ReturnFn_2A,Params,DiscountFactorParamNames,[],vfoptions);
R.W2A_DC.V=gather(V); R.W2A_DC.Policy=gather(Policy);
fprintf('W2A_DC done \n')
vfoptions.gridinterplayer=1;
vfoptions.ngridinterp=5;
[V,Policy]=ValueFnIter_Case1_FHorz(n_d,n_a_2A,n_z,N_j,d_grid,a_grid_2A,z_grid,pi_z,ReturnFn_2A,Params,DiscountFactorParamNames,[],vfoptions);
R.W2A_DC_GI.V=gather(V); R.W2A_DC_GI.Policy=gather(Policy);
fprintf('W2A_DC_GI done \n')

%% PType: two types, kappa_j_pt is an N_i-by-N_j matrix (one row per type); plain and DC
Names_i={'low','high'};
Params.kappa_j_pt=[Params.kappa_j; 1.2*Params.kappa_j];
ReturnFn_PT=@(d,aprime,a,z,r,w,kappa_j_pt,sigma,eta,varphi,agej,Jr,pension) PCS_FH_ReturnFn_d_z(d,aprime,a,z,r,w,kappa_j_pt,sigma,eta,varphi,agej,Jr,pension);
vfoptions=struct();
[V,Policy]=ValueFnIter_Case1_FHorz_PType(n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,ReturnFn_PT,Params,DiscountFactorParamNames,vfoptions);
for ii=1:length(Names_i)
    R.PT_plain.(['V_',Names_i{ii}])=gather(V.(Names_i{ii}));
    R.PT_plain.(['Policy_',Names_i{ii}])=gather(Policy.(Names_i{ii}));
end
fprintf('PT_plain done \n')
vfoptions.divideandconquer=1;
[V,Policy]=ValueFnIter_Case1_FHorz_PType(n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,ReturnFn_PT,Params,DiscountFactorParamNames,vfoptions);
for ii=1:length(Names_i)
    R.PT_DC.(['V_',Names_i{ii}])=gather(V.(Names_i{ii}));
    R.PT_DC.(['Policy_',Names_i{ii}])=gather(Policy.(Names_i{ii}));
end
fprintf('PT_DC done \n')

end

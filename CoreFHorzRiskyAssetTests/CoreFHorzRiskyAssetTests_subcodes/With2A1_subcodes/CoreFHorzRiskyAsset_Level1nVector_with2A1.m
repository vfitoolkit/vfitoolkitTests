function output=CoreFHorzRiskyAsset_Level1nVector_with2A1(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,vfoptionsbaseline)
% RiskyAsset with two standard endogenous states, divide-and-conquer with a user VECTOR level1n=[5,n_a1_2]
% (the form ValueFnIter_FHorz_DC accepts, the second entry saying 'no DC on the second state').
% The RiskyAsset DC2A branch reduced n_a1 to its first entry before min(level1n,n_a1), so the vector
% reached the raws' linspace(1,n_a1,level1n). DC2A must equal the plain solve, DC2A_GI2A must equal GI2A.
% Variant: nod1 z noe nosemiz, with the binary a1_2 spliced in as in the rest of the with2A1 tier.

n_a1_1=n_a(1); n_a2risky=n_a(2);
a1_1_grid=a_grid(1:n_a1_1);
a2_grid=a_grid(n_a1_1+1:end);
a1_2_grid=[0;1]; % binary second safe asset
n_a=[n_a1_1,2,n_a2risky];
a_grid=[a1_1_grid;a1_2_grid;a2_grid];
Params.r_a1_2=0.08;

vfoptions=struct();
vfoptions.riskyasset=1;
vfoptions.refine_d=[0,1,1];
vfoptions.aprimeFn=vfoptionsbaseline.aprimeFn;
vfoptions.n_u=vfoptionsbaseline.n_u;
vfoptions.u_grid=vfoptionsbaseline.u_grid;
vfoptions.pi_u=vfoptionsbaseline.pi_u;

ReturnFn=@(savings,a1prime,a1_2prime,a1,a1_2,a2,z,r,w,kappa_j,sigma,r_a1,r_a1_2,agej,Jr,pension) ReturnFn_nod1_z_noe_nosemiz_with2A1(savings,a1prime,a1_2prime,a1,a1_2,a2,z,r,w,kappa_j,sigma,r_a1,r_a1_2,agej,Jr,pension);

vfoptions1=vfoptions;
[V1,Policy1]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptions1);
vfoptions2=vfoptions;
vfoptions2.divideandconquer=1;
vfoptions2.level1n=[5,n_a(2)];
[V2,Policy2]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptions2);
fprintf('Level1n vector with2A1 (riskyasset), DC2A level1n=[5,n_a(2)] vs plain, this should be zero: %.3e \n',max(abs(V1(:)-V2(:))))
fprintf('Level1n vector with2A1 (riskyasset), DC2A level1n=[5,n_a(2)] vs plain, this should be zero: %.3e \n',max(abs(Policy1(:)-Policy2(:))))
clear V1 Policy1 V2 Policy2

vfoptions3=vfoptions;
vfoptions3.gridinterplayer=1;
vfoptions3.ngridinterp=5;
[V3,Policy3]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptions3);
vfoptions4=vfoptions3;
vfoptions4.divideandconquer=1;
vfoptions4.level1n=[5,n_a(2)];
[V4,Policy4]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptions4);
fprintf('Level1n vector with2A1 (riskyasset), DC2A_GI2A level1n=[5,n_a(2)] vs GI2A, this should be zero: %.3e \n',max(abs(V3(:)-V4(:))))
fprintf('Level1n vector with2A1 (riskyasset), DC2A_GI2A level1n=[5,n_a(2)] vs GI2A, this should be zero: %.3e \n',max(abs(Policy3(:)-Policy4(:))))

output=struct();
end

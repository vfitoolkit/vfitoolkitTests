function output=CoreFHorzExpAsset_Level1n_with2A1(whichmodel,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,vfoptionsbaseline)
% Divide-and-conquer level1n with two standard endogenous states plus an experience asset, where the
% second standard state has MORE points than floor(sqrt(n_a(1))) (the default level1n).
% The ExpAsset DC dispatchers used to do level1n=min(level1n,n_a1), which with n_a1=[51,11] and the
% default level1n=7 broadcast to [7,7]; as 7<11 they then errored 'can only do divide-and-conquer on
% the first standard endogenous state' (the user never asked for DC on the second). The rest of the
% with2A1 tier uses n_a1_2=4<=floor(sqrt(101)), which is why it never caught this.
% DC must equal the plain solve, and DC+GI must equal GI, for the default level1n, for a user scalar
% level1n, and for a user level1n that already lists the second state.
% whichmodel: 1=nod1 z nosemiz, 2=d1 z nosemiz, 3=nod1 z semiz

vfoptions=struct();
vfoptions.experienceasset=1;
vfoptions.aprimeFn=vfoptionsbaseline.aprimeFn;
if whichmodel==1
    ReturnFn=@(d2,a1prime,a1_2prime,a1,a1_2,a2,z,r,r2,w,kappa_j,sigma,agej,Jr,pension) ReturnFn_nod1_z_noe_nosemiz_with2A1(d2,a1prime,a1_2prime,a1,a1_2,a2,z,r,r2,w,kappa_j,sigma,agej,Jr,pension);
    modelname='nod1 z nosemiz';
elseif whichmodel==2
    ReturnFn=@(d1,d2,a1prime,a1_2prime,a1,a1_2,a2,z,r,r2,w,kappa_j,sigma,varphi,eta,agej,Jr,pension) ReturnFn_d1_z_noe_nosemiz_with2A1(d1,d2,a1prime,a1_2prime,a1,a1_2,a2,z,r,r2,w,kappa_j,sigma,varphi,eta,agej,Jr,pension);
    modelname='d1 z nosemiz';
elseif whichmodel==3
    vfoptions.n_semiz=vfoptionsbaseline.n_semiz;
    vfoptions.semiz_grid=vfoptionsbaseline.semiz_grid;
    vfoptions.SemiExoStateFn=vfoptionsbaseline.SemiExoStateFn;
    ReturnFn=@(d2,d3,a1prime,a1_2prime,a1,a1_2,a2,semiz,z,r,r2,w,kappa_j,sigma,agej,Jr,pension,uempbenefit,searcheffortcost) ReturnFn_nod1_z_noe_semiz_with2A1(d2,d3,a1prime,a1_2prime,a1,a1_2,a2,semiz,z,r,r2,w,kappa_j,sigma,agej,Jr,pension,uempbenefit,searcheffortcost);
    modelname='nod1 z semiz';
end
fprintf('Level1n with2A1 (%s): n_a=[%s], default level1n=floor(sqrt(n_a(1)))=%i < n_a(2)=%i \n',modelname,num2str(n_a),floor(sqrt(n_a(1))),n_a(2))

%% Plain and GI references
vfoptions1=vfoptions;
[V1,Policy1]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptions1);
vfoptions3=vfoptions;
vfoptions3.gridinterplayer=1;
vfoptions3.ngridinterp=5;
[V3,Policy3]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptions3);

%% Default level1n
vfoptions2=vfoptions;
vfoptions2.divideandconquer=1;
[V2,Policy2]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptions2);
fprintf('Level1n with2A1 (%s), DC2A default level1n vs plain, this should be zero: %.3e \n',modelname,max(abs(V1(:)-V2(:))))
fprintf('Level1n with2A1 (%s), DC2A default level1n vs plain, this should be zero: %.3e \n',modelname,max(abs(Policy1(:)-Policy2(:))))
vfoptions4=vfoptions3;
vfoptions4.divideandconquer=1;
[V4,Policy4]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptions4);
fprintf('Level1n with2A1 (%s), DC2A_GI2A default level1n vs GI2A, this should be zero: %.3e \n',modelname,max(abs(V3(:)-V4(:))))
fprintf('Level1n with2A1 (%s), DC2A_GI2A default level1n vs GI2A, this should be zero: %.3e \n',modelname,max(abs(Policy3(:)-Policy4(:))))
clear V2 Policy2 V4 Policy4

%% User scalar level1n (below floor(sqrt(n_a(1))), so also below n_a(2))
vfoptions2.level1n=5;
[V2,Policy2]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptions2);
fprintf('Level1n with2A1 (%s), DC2A level1n=5 vs plain, this should be zero: %.3e \n',modelname,max(abs(V1(:)-V2(:))))
fprintf('Level1n with2A1 (%s), DC2A level1n=5 vs plain, this should be zero: %.3e \n',modelname,max(abs(Policy1(:)-Policy2(:))))
vfoptions4.level1n=5;
[V4,Policy4]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptions4);
fprintf('Level1n with2A1 (%s), DC2A_GI2A level1n=5 vs GI2A, this should be zero: %.3e \n',modelname,max(abs(V3(:)-V4(:))))
fprintf('Level1n with2A1 (%s), DC2A_GI2A level1n=5 vs GI2A, this should be zero: %.3e \n',modelname,max(abs(Policy3(:)-Policy4(:))))
clear V2 Policy2 V4 Policy4

%% User level1n that already lists the second state, [5,n_a(2)] (worked before the fix too)
vfoptions2.level1n=[5,n_a(2)];
[V2,Policy2]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptions2);
fprintf('Level1n with2A1 (%s), DC2A level1n=[5,n_a(2)] vs plain, this should be zero: %.3e \n',modelname,max(abs(V1(:)-V2(:))))
fprintf('Level1n with2A1 (%s), DC2A level1n=[5,n_a(2)] vs plain, this should be zero: %.3e \n',modelname,max(abs(Policy1(:)-Policy2(:))))
vfoptions4.level1n=[5,n_a(2)];
[V4,Policy4]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptions4);
fprintf('Level1n with2A1 (%s), DC2A_GI2A level1n=[5,n_a(2)] vs GI2A, this should be zero: %.3e \n',modelname,max(abs(V3(:)-V4(:))))
fprintf('Level1n with2A1 (%s), DC2A_GI2A level1n=[5,n_a(2)] vs GI2A, this should be zero: %.3e \n',modelname,max(abs(Policy3(:)-Policy4(:))))

output=struct();
end

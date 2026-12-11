function output=CoreFHorzQHExpAssetze_Level1nVector_with2A1(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,vfoptionsbaseline)
% Quasi-hyperbolic experienceassetze with two standard endogenous states, divide-and-conquer with a user
% VECTOR level1n=[5,n_a(2)] (the form ValueFnIter_FHorz_DC accepts, the second entry saying 'no DC on the
% second state'). The QH ExpAssetze DC2A branch reduced n_a1 to its first entry before min(level1n,n_a1), so
% the vector reached the raws. DC2A must equal the plain solve and DC2A_GI2A must equal GI2A (V, Valt, Policy),
% Naive and Sophisticated. Variant: nod1 z e nosemiz.

vfoptions=struct();
vfoptions.n_e=vfoptionsbaseline.n_e;
vfoptions.pi_e=vfoptionsbaseline.pi_e;
vfoptions.e_grid=vfoptionsbaseline.e_grid;
ReturnFn=@(d2,a1prime,a1_2prime,a1,a1_2,a2,z,e,r,r2,w,kappa_j,sigma,agej,Jr,pension) ReturnFn_ExpAssetze_nod1_z_e_with2A1(d2,a1prime,a1_2prime,a1,a1_2,a2,z,e,r,r2,w,kappa_j,sigma,agej,Jr,pension);
vfoptions.experienceassetze=1;
vfoptions.aprimeFn=vfoptionsbaseline.aprimeFn;
vfoptions.exoticpreferences='QuasiHyperbolic';
vfoptions.QHadditionaldiscount=vfoptionsbaseline.QHadditionaldiscount;

for qq=1:2
    if qq==1
        vfoptions.quasi_hyperbolic='Naive'; qh='Naive';
    else
        vfoptions.quasi_hyperbolic='Sophisticated'; qh='Sophisticated';
    end
    vfoptions1=vfoptions;
    [V1,Policy1,V1alt]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptions1);
    vfoptions2=vfoptions;
    vfoptions2.divideandconquer=1;
    vfoptions2.level1n=[5,n_a(2)];
    [V2,Policy2,V2alt]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptions2);
    fprintf('%s Level1n vector with2A1, DC2A level1n=[5,n_a(2)] vs plain, this should be zero: %.3e \n',qh,max(abs(V1(:)-V2(:))))
    fprintf('%s Level1n vector with2A1, DC2A level1n=[5,n_a(2)] vs plain (Valt), this should be zero: %.3e \n',qh,max(abs(V1alt(:)-V2alt(:))))
    fprintf('%s Level1n vector with2A1, DC2A level1n=[5,n_a(2)] vs plain (Policy), this should be zero: %.3e \n',qh,max(abs(Policy1(:)-Policy2(:))))
    clear V1 Policy1 V1alt V2 Policy2 V2alt

    vfoptions3=vfoptions;
    vfoptions3.gridinterplayer=1;
    vfoptions3.ngridinterp=5;
    [V3,Policy3,V3alt]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptions3);
    vfoptions4=vfoptions3;
    vfoptions4.divideandconquer=1;
    vfoptions4.level1n=[5,n_a(2)];
    [V4,Policy4,V4alt]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptions4);
    fprintf('%s Level1n vector with2A1, DC2A_GI2A level1n=[5,n_a(2)] vs GI2A, this should be zero: %.3e \n',qh,max(abs(V3(:)-V4(:))))
    fprintf('%s Level1n vector with2A1, DC2A_GI2A level1n=[5,n_a(2)] vs GI2A (Valt), this should be zero: %.3e \n',qh,max(abs(V3alt(:)-V4alt(:))))
    fprintf('%s Level1n vector with2A1, DC2A_GI2A level1n=[5,n_a(2)] vs GI2A (Policy), this should be zero: %.3e \n',qh,max(abs(Policy3(:)-Policy4(:))))
    clear V3 Policy3 V3alt V4 Policy4 V4alt
end

output=struct();
end

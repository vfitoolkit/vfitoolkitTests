function output=CoreFHorzResidAsset_CrossTests3_d1_nosemiz(n_d,n_a,n_a_big,n_z,N_j,d_grid,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline)
% Cross-test 3: a single-point z with value 1 and probability 1 must reproduce the genuine
% noz raws. This is the workaround the residual-asset code's own error message recommends, so
% it is worth pinning down as an exact check rather than leaving it as advice.

ReturnFn_none=@(d1,a1prime,a1,clag,r,w,kappa_j,sigma,varphi,eta,agej,Jr,pension,habit) ReturnFn_d1_noz_noe_nosemiz(d1,a1prime,a1,clag,r,w,kappa_j,sigma,varphi,eta,agej,Jr,pension,habit);
ReturnFn_z=@(d1,a1prime,a1,clag,z,r,w,kappa_j,sigma,varphi,eta,agej,Jr,pension,habit) ReturnFn_d1_z_noe_nosemiz(d1,a1prime,a1,clag,z,r,w,kappa_j,sigma,varphi,eta,agej,Jr,pension,habit);

rprimeFn_none=@(d1,a1prime,a1,r,w,kappa_j,agej,Jr,pension,uempbenefit) rprimeFn_CoreTestResidAsset(d1,a1prime,a1,1,1,1,r,w,kappa_j,agej,Jr,pension,uempbenefit);
rprimeFn_z=@(d1,a1prime,a1,z,r,w,kappa_j,agej,Jr,pension,uempbenefit) rprimeFn_CoreTestResidAsset(d1,a1prime,a1,1,z,1,r,w,kappa_j,agej,Jr,pension,uempbenefit);

vfoptions=struct();
simoptions=struct();
% Residual asset
vfoptions.residualasset=1;
simoptions.residualasset=1;
simoptions.d_grid=d_grid;
simoptions.a_grid=a_grid;

jequaloneDist_none=zeros([n_a],'gpuArray');
jequaloneDist_none(1,1)=1; % no assets, lowest lag-of-consumption

%% Side A: genuinely no z
vfoptions_none=vfoptions;
vfoptions_none.rprimeFn=rprimeFn_none;
simoptions_none=simoptions;
simoptions_none.rprimeFn=rprimeFn_none;
simoptions_none.z_grid=[];
[V0,Policy0]=ValueFnIter_Case1_FHorz(n_d,n_a,0,N_j,d_grid,a_grid,[],[],ReturnFn_none,Params,DiscountFactorParamNames,[],vfoptions_none);
StationaryDist0=StationaryDist_FHorz_Case1(jequaloneDist_none,AgeWeightParamNames,Policy0,n_d,n_a,0,N_j,[],Params,simoptions_none);

%% Side B: a single z, with value 1 and probability 1
vfoptions_z=vfoptions;
vfoptions_z.rprimeFn=rprimeFn_z;
simoptions_z=simoptions;
simoptions_z.rprimeFn=rprimeFn_z;
simoptions_z.z_grid=1;
[V0z,Policy0z]=ValueFnIter_Case1_FHorz(n_d,n_a,1,N_j,d_grid,a_grid,1,1,ReturnFn_z,Params,DiscountFactorParamNames,[],vfoptions_z);
StationaryDist0z=StationaryDist_FHorz_Case1(jequaloneDist_none,AgeWeightParamNames,Policy0z,n_d,n_a,1,N_j,1,Params,simoptions_z);
V0z=squeeze(V0z);
Policy0z=squeeze(Policy0z);
StationaryDist0z=squeeze(StationaryDist0z);

fprintf('Cross test: single-point z vs noz, this should be zero: %.3e \n',max(abs(V0(:)-V0z(:))))
fprintf('Cross test: single-point z vs noz, this should be zero: %.3e \n',max(abs(Policy0(:)-Policy0z(:))))
fprintf('Cross test: single-point z vs noz, this should be zero: %.3e \n',max(abs(StationaryDist0(:)-StationaryDist0z(:))))

%%
output=struct(); % Not currently used for anything. Maybe will do so later.

end

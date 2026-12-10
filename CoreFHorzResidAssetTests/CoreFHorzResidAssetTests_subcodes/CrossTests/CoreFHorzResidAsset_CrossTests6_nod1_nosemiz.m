function output=CoreFHorzResidAsset_CrossTests6_nod1_nosemiz(n_d,n_a,n_a_big,n_z,N_j,d_grid,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline)
% Cross-test 6: rprime-on-grid vs a two-endogenous-state model.
%
% Choose rprimeFn to be d2, with d2_grid set to r_grid. Then rprime always lands exactly on a
% grid point, the interpolation probabilities are 0/1, and the residual asset is a DETERMINISTIC
% ordinary second endogenous state. The model is then identical to a two-endogenous-asset model
% in which a2prime is chosen directly from the same grid -- the agent picks the same object
% either way, so no -Inf pinning is needed.
%
% This compares the residual-asset code against the plain two-endogenous-state path, which is
% the most-validated code in the toolkit.
%
% n_d for this test must be one of the 'withd2' versions; d2 is then overridden to be r_grid.

n_a1=n_a(1);
n_r=n_a(2);
a1_grid=a_grid(1:n_a1);
r_grid=a_grid(n_a1+1:end);

% Override d2 to be the r_grid (so rprime always lands exactly on a grid point)
n_d_resid=n_r;
d_grid_resid=r_grid;
n_d_twoendo=0;
d_grid_twoendo=[];

ReturnFn_resid=@(d2,a1prime,a1,clag,z,r,w,kappa_j,sigma,agej,Jr,pension,habit) ReturnFn_withd2_nod1_z_noe_nosemiz(d2,a1prime,a1,clag,z,r,w,kappa_j,sigma,agej,Jr,pension,habit);
ReturnFn_twoendo=@(a1prime,a2prime,a1,a2,z,r,w,kappa_j,sigma,agej,Jr,pension,habit) ReturnFn_TwoEndo_nod1_z_noe_nosemiz(a1prime,a2prime,a1,a2,z,r,w,kappa_j,sigma,agej,Jr,pension,habit);

% rprime IS d2, so it is always exactly a point of r_grid
rprimeFn=@(d2,a1prime,a1,z) d2;

jequaloneDist=zeros([n_a,n_z],'gpuArray');
jequaloneDist(1,1,ceil(n_z/2))=1;

%% Side A: the residual asset
vfoptionsA=struct();
simoptionsA=struct();
vfoptionsA.residualasset=1;
simoptionsA.residualasset=1;
vfoptionsA.rprimeFn=rprimeFn;
simoptionsA.rprimeFn=rprimeFn;
simoptionsA.d_grid=d_grid_resid;
simoptionsA.a_grid=a_grid;
simoptionsA.z_grid=z_grid;
[VA,PolicyA]=ValueFnIter_Case1_FHorz(n_d_resid,n_a,n_z,N_j,d_grid_resid,a_grid,z_grid,pi_z,ReturnFn_resid,Params,DiscountFactorParamNames,[],vfoptionsA);
StationaryDistA=StationaryDist_FHorz_Case1(jequaloneDist,AgeWeightParamNames,PolicyA,n_d_resid,n_a,n_z,N_j,pi_z,Params,simoptionsA);

%% Side B: two ordinary endogenous states
vfoptionsB=struct();
simoptionsB=struct();
[VB,PolicyB]=ValueFnIter_Case1_FHorz(n_d_twoendo,n_a,n_z,N_j,d_grid_twoendo,a_grid,z_grid,pi_z,ReturnFn_twoendo,Params,DiscountFactorParamNames,[],vfoptionsB);
StationaryDistB=StationaryDist_FHorz_Case1(jequaloneDist,AgeWeightParamNames,PolicyB,n_d_twoendo,n_a,n_z,N_j,pi_z,Params,simoptionsB);

fprintf('Cross test: rprime-on-grid vs two-endo, this should be zero: %.3e \n',max(abs(VA(:)-VB(:))))
fprintf('Cross test: rprime-on-grid vs two-endo (dist), this should be zero: %.3e \n',max(abs(StationaryDistA(:)-StationaryDistB(:))))
% Policy channels are in a different order on the two sides:
%   Side A (residual asset): (d2, a1prime)
%   Side B (two endo):       (a1prime, a2prime)
% so d2 on side A is a2prime on side B, and the two a1prime channels swap places.
PolicyA_rprime=shiftdim(PolicyA(1,:,:,:,:),1);
PolicyB_rprime=shiftdim(PolicyB(2,:,:,:,:),1);
PolicyA_a1prime=shiftdim(PolicyA(2,:,:,:,:),1);
PolicyB_a1prime=shiftdim(PolicyB(1,:,:,:,:),1);
fprintf('Cross test: rprime-on-grid vs two-endo (a1prime policy), this should be zero: %.3e \n',max(abs(PolicyA_a1prime(:)-PolicyB_a1prime(:))))
fprintf('Cross test: rprime-on-grid vs two-endo (rprime vs a2prime), this should be zero: %.3e \n',max(abs(PolicyA_rprime(:)-PolicyB_rprime(:))))

%%
output=struct(); % Not currently used for anything. Maybe will do so later.

end

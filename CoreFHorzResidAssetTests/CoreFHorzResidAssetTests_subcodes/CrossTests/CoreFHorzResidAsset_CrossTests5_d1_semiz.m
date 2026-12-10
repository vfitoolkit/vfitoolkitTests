function output=CoreFHorzResidAsset_CrossTests5_d1_semiz(n_d,n_a,n_a_big,n_z,N_j,d_grid,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline)
% Cross-test 5: plain FHorz vs a residual asset that has been frozen and made payoff-irrelevant.
%
% rprimeFn returns 0 (=r_grid(1)) always, and the ReturnFn ignores the residual asset. The
% model is then the plain baseline FHorz model carrying a dead dimension. This is the only
% cross-test in the bank that reaches all the way back to CoreFHorzTests.
%
% Note n_r>=2 is still required: with n_r=1 the r_griddiff used to build the interpolation
% weights is empty. So the residual asset is frozen by pinning rprimeFn, not by shrinking r_grid.

n_a1=n_a(1);
a1_grid=a_grid(1:n_a1);

ReturnFn_plain=@(d1,dsemiz,a1prime,a1,semiz,z,r,w,kappa_j,sigma,varphi,eta,agej,Jr,pension,uempbenefit,searcheffortcost) ReturnFn_plain_d1_z_noe_semiz(d1,dsemiz,a1prime,a1,semiz,z,r,w,kappa_j,sigma,varphi,eta,agej,Jr,pension,uempbenefit,searcheffortcost);
% Same payoff, wrapped to take the residual asset and ignore it
ReturnFn_resid=@(d1,dsemiz,a1prime,a1,clag,semiz,z,r,w,kappa_j,sigma,varphi,eta,agej,Jr,pension,uempbenefit,searcheffortcost) ReturnFn_plain_d1_z_noe_semiz(d1,dsemiz,a1prime,a1,semiz,z,r,w,kappa_j,sigma,varphi,eta,agej,Jr,pension,uempbenefit,searcheffortcost);

% rprimeFn is pinned to 0, which is r_grid(1). The 0*a1prime keeps the output the right shape.
rprimeFn_frozen=@(d1,dsemiz,a1prime,a1,semiz,z) 0*a1prime;

vfoptions_plain=struct();
simoptions_plain=struct();
vfoptions_resid=struct();
simoptions_resid=struct();
vfoptions_plain.n_semiz=vfoptionsbaseline.n_semiz;
vfoptions_plain.semiz_grid=vfoptionsbaseline.semiz_grid;
vfoptions_plain.SemiExoStateFn=vfoptionsbaseline.SemiExoStateFn;
simoptions_plain.n_semiz=vfoptions_plain.n_semiz;
simoptions_plain.semiz_grid=vfoptions_plain.semiz_grid;
simoptions_plain.SemiExoStateFn=vfoptions_plain.SemiExoStateFn;
simoptions_plain.d_grid=d_grid; % semiz needs it, to evaluate the SemiExoStateFn on the dsemiz grid
vfoptions_resid.n_semiz=vfoptions_plain.n_semiz;
vfoptions_resid.semiz_grid=vfoptions_plain.semiz_grid;
vfoptions_resid.SemiExoStateFn=vfoptions_plain.SemiExoStateFn;
simoptions_resid.n_semiz=vfoptions_plain.n_semiz;
simoptions_resid.semiz_grid=vfoptions_plain.semiz_grid;
simoptions_resid.SemiExoStateFn=vfoptions_plain.SemiExoStateFn;
vfoptions_resid.residualasset=1;
simoptions_resid.residualasset=1;
vfoptions_resid.rprimeFn=rprimeFn_frozen;
simoptions_resid.rprimeFn=rprimeFn_frozen;
simoptions_resid.d_grid=d_grid;
simoptions_resid.a_grid=a_grid;
simoptions_resid.z_grid=z_grid;

jequaloneDist_plain=zeros([n_a1,vfoptionsbaseline.n_semiz,n_z],'gpuArray');
jequaloneDist_plain(1,ceil(vfoptionsbaseline.n_semiz/2),ceil(n_z/2))=1;
jequaloneDist_resid=zeros([n_a,vfoptionsbaseline.n_semiz,n_z],'gpuArray');
jequaloneDist_resid(1,1,ceil(vfoptionsbaseline.n_semiz/2),ceil(n_z/2))=1;

%% With z
[V1,Policy1]=ValueFnIter_Case1_FHorz(n_d,n_a1,n_z,N_j,d_grid,a1_grid,z_grid,pi_z,ReturnFn_plain,Params,DiscountFactorParamNames,[],vfoptions_plain);
StationaryDist1=StationaryDist_FHorz_Case1(jequaloneDist_plain,AgeWeightParamNames,Policy1,n_d,n_a1,n_z,N_j,pi_z,Params,simoptions_plain);
[V2,Policy2]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn_resid,Params,DiscountFactorParamNames,[],vfoptions_resid);
StationaryDist2=StationaryDist_FHorz_Case1(jequaloneDist_resid,AgeWeightParamNames,Policy2,n_d,n_a,n_z,N_j,pi_z,Params,simoptions_resid);

% The residual asset is inert, so V must not vary along it
temp=V2(:,1,:,:,:)-V2(:,end,:,:,:);
fprintf('Cross test: frozen residual asset is inert, this should be zero: %.3e \n',max(abs(temp(:))))
% ... and the slice at the frozen point must be the plain model
V2slice=reshape(V2(:,1,:,:,:),size(V1));
fprintf('Cross test: plain vs frozen residual asset, this should be zero: %.3e \n',max(abs(V1(:)-V2slice(:))))
% Policy: compare the a1prime channel at the frozen point (it is the last channel on both sides)
Policy1_a1prime=shiftdim(Policy1(end,:,:,:,:),1);
Policy2_a1prime=shiftdim(Policy2(end,:,1,:,:,:),1);
Policy2_a1prime=reshape(Policy2_a1prime,size(Policy1_a1prime));
fprintf('Cross test: plain vs frozen residual asset (a1prime policy), this should be zero: %.3e \n',max(abs(Policy1_a1prime(:)-Policy2_a1prime(:))))
% The dist collapses onto the frozen point
StationaryDist2slice=StationaryDist2(:,1,:,:,:);
StationaryDist2slice=reshape(StationaryDist2slice,size(StationaryDist1));
fprintf('Cross test: plain vs frozen residual asset (dist), this should be zero: %.3e \n',max(abs(StationaryDist1(:)-StationaryDist2slice(:))))
fprintf('Cross test: frozen residual asset holds all the mass, this should be one: %2.8f \n',sum(StationaryDist2slice(:)))

% The single-point-z vs genuine-noz comparison lives in CrossTests3, where it is done on the
% residual asset directly. Repeating it here would compare two single-point-z models.

%%
output=struct(); % Not currently used for anything. Maybe will do so later.

end

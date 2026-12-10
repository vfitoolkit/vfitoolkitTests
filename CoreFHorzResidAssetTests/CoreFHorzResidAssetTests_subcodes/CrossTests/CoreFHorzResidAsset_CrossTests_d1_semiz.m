function output=CoreFHorzResidAsset_CrossTests_d1_semiz(n_d,n_a,n_a_big,n_z,N_j,d_grid,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline)
% Cross-test 1: the same shock read as z and as e must give the same model.
% z & e enter earnings in the same place, in both the ReturnFn and the rprimeFn.

% For crosstests, set up z to just be a copy of e
n_z=vfoptionsbaseline.n_e;
pi_z=repmat(vfoptionsbaseline.pi_e',vfoptionsbaseline.n_e,1);
z_grid=vfoptionsbaseline.e_grid;

ReturnFn_z=@(d1,dsemiz,a1prime,a1,clag,semiz,z,r,w,kappa_j,sigma,varphi,eta,agej,Jr,pension,habit,uempbenefit,searcheffortcost) ReturnFn_d1_z_noe_semiz(d1,dsemiz,a1prime,a1,clag,semiz,z,r,w,kappa_j,sigma,varphi,eta,agej,Jr,pension,habit,uempbenefit,searcheffortcost);
ReturnFn_e=@(d1,dsemiz,a1prime,a1,clag,semiz,e,r,w,kappa_j,sigma,varphi,eta,agej,Jr,pension,habit,uempbenefit,searcheffortcost) ReturnFn_d1_noz_e_semiz(d1,dsemiz,a1prime,a1,clag,semiz,e,r,w,kappa_j,sigma,varphi,eta,agej,Jr,pension,habit,uempbenefit,searcheffortcost);
ReturnFn_ze=@(d1,dsemiz,a1prime,a1,clag,semiz,z,e,r,w,kappa_j,sigma,varphi,eta,agej,Jr,pension,habit,uempbenefit,searcheffortcost) ReturnFn_d1_z_e_semiz(d1,dsemiz,a1prime,a1,clag,semiz,z,e,r,w,kappa_j,sigma,varphi,eta,agej,Jr,pension,habit,uempbenefit,searcheffortcost);

rprimeFn_z=@(d1,dsemiz,a1prime,a1,semiz,z,r,w,kappa_j,agej,Jr,pension,uempbenefit) rprimeFn_CoreTestResidAsset(d1,a1prime,a1,semiz,z,1,r,w,kappa_j,agej,Jr,pension,uempbenefit);
rprimeFn_e=@(d1,dsemiz,a1prime,a1,semiz,e,r,w,kappa_j,agej,Jr,pension,uempbenefit) rprimeFn_CoreTestResidAsset(d1,a1prime,a1,semiz,1,e,r,w,kappa_j,agej,Jr,pension,uempbenefit);
rprimeFn_ze=@(d1,dsemiz,a1prime,a1,semiz,z,e,r,w,kappa_j,agej,Jr,pension,uempbenefit) rprimeFn_CoreTestResidAsset(d1,a1prime,a1,semiz,z,e,r,w,kappa_j,agej,Jr,pension,uempbenefit);

vfoptions=struct();
simoptions=struct();
vfoptions.n_semiz=vfoptionsbaseline.n_semiz;
vfoptions.semiz_grid=vfoptionsbaseline.semiz_grid;
vfoptions.SemiExoStateFn=vfoptionsbaseline.SemiExoStateFn;
simoptions.n_semiz=vfoptions.n_semiz;
simoptions.semiz_grid=vfoptions.semiz_grid;
simoptions.SemiExoStateFn=vfoptions.SemiExoStateFn;
% Residual asset
vfoptions.residualasset=1;
simoptions.residualasset=1;
simoptions.d_grid=d_grid;
simoptions.a_grid=a_grid;
simoptions.z_grid=z_grid;

% The 'with e' options
vfoptions_withe=vfoptions;
vfoptions_withe.n_e=vfoptionsbaseline.n_e;
vfoptions_withe.e_grid=vfoptionsbaseline.e_grid;
vfoptions_withe.pi_e=vfoptionsbaseline.pi_e;
simoptions_withe=simoptions;
simoptions_withe.n_e=simoptionsbaseline.n_e;
simoptions_withe.e_grid=simoptionsbaseline.e_grid;
simoptions_withe.pi_e=simoptionsbaseline.pi_e;

%% Solve using a markov which is just an iid in disguise. Should give same result as the iid
jequaloneDist_z=zeros([n_a,vfoptions.n_semiz,n_z],'gpuArray');
jequaloneDist_z(1,1,ceil(vfoptions.n_semiz/2),ceil(n_z/2))=1; % no assets, lowest lag-of-consumption, midpoint shock

vfoptions_z=vfoptions;
vfoptions_z.rprimeFn=rprimeFn_z;
simoptions_z=simoptions;
simoptions_z.rprimeFn=rprimeFn_z;
[V1,Policy1]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn_z,Params,DiscountFactorParamNames,[],vfoptions_z);
StationaryDist1=StationaryDist_FHorz_Case1(jequaloneDist_z,AgeWeightParamNames,Policy1,n_d,n_a,n_z,N_j,pi_z,Params,simoptions_z);

vfoptions_e=vfoptions_withe;
vfoptions_e.rprimeFn=rprimeFn_e;
simoptions_e=simoptions_withe;
simoptions_e.rprimeFn=rprimeFn_e;
simoptions_e.z_grid=[];
[V2,Policy2]=ValueFnIter_Case1_FHorz(n_d,n_a,0,N_j,d_grid,a_grid,[],[],ReturnFn_e,Params,DiscountFactorParamNames,[],vfoptions_e);
StationaryDist2=StationaryDist_FHorz_Case1(jequaloneDist_z,AgeWeightParamNames,Policy2,n_d,n_a,0,N_j,[],Params,simoptions_e);

fprintf('Cross test: z as e, this should be zero: %.3e \n',max(abs(V1(:)-V2(:))))
fprintf('Cross test: z as e, this should be zero: %.3e \n',max(abs(Policy1(:)-Policy2(:))))
fprintf('Cross test: z as e, this should be zero: %.3e \n',max(abs(StationaryDist1(:)-StationaryDist2(:))))

%% Now use code with z and e, but just set the 'other' to be a single point with value 1 and prob 1
% So it should again give same answer

% First, make z just 1
vfoptions_ze1=vfoptions_withe;
vfoptions_ze1.rprimeFn=rprimeFn_ze;
simoptions_ze1=simoptions_withe;
simoptions_ze1.rprimeFn=rprimeFn_ze;
simoptions_ze1.z_grid=1;
[V3,Policy3]=ValueFnIter_Case1_FHorz(n_d,n_a,1,N_j,d_grid,a_grid,1,1,ReturnFn_ze,Params,DiscountFactorParamNames,[],vfoptions_ze1);
jequaloneDist3=zeros([n_a,vfoptions.n_semiz,1,vfoptions_ze1.n_e],'gpuArray');
jequaloneDist3(1,1,ceil(vfoptions.n_semiz/2),1,ceil(vfoptions_ze1.n_e/2))=1;
StationaryDist3=StationaryDist_FHorz_Case1(jequaloneDist3,AgeWeightParamNames,Policy3,n_d,n_a,1,N_j,1,Params,simoptions_ze1);
V3=squeeze(V3);
Policy3=squeeze(Policy3);
StationaryDist3=squeeze(StationaryDist3);

fprintf('Cross test: z and e 1, this should be zero: %.3e \n',max(abs(V1(:)-V3(:))))
fprintf('Cross test: z and e 1, this should be zero: %.3e \n',max(abs(Policy1(:)-Policy3(:))))
fprintf('Cross test: z and e 1, this should be zero: %.3e \n',max(abs(StationaryDist1(:)-StationaryDist3(:))))

% Second, make e just 1
vfoptions_ze2=vfoptions;
vfoptions_ze2.rprimeFn=rprimeFn_ze;
vfoptions_ze2.n_e=1;
vfoptions_ze2.e_grid=1;
vfoptions_ze2.pi_e=1;
simoptions_ze2=simoptions;
simoptions_ze2.rprimeFn=rprimeFn_ze;
simoptions_ze2.n_e=1;
simoptions_ze2.e_grid=1;
simoptions_ze2.pi_e=1;
[V4,Policy4]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn_ze,Params,DiscountFactorParamNames,[],vfoptions_ze2);
jequaloneDist4=zeros([n_a,vfoptions.n_semiz,n_z,1],'gpuArray');
jequaloneDist4(1,1,ceil(vfoptions.n_semiz/2),ceil(n_z/2),1)=1;
StationaryDist4=StationaryDist_FHorz_Case1(jequaloneDist4,AgeWeightParamNames,Policy4,n_d,n_a,n_z,N_j,pi_z,Params,simoptions_ze2);
V4=squeeze(V4);
Policy4=squeeze(Policy4);
StationaryDist4=squeeze(StationaryDist4);

fprintf('Cross test: z and e 2, this should be zero: %.3e \n',max(abs(V1(:)-V4(:))))
fprintf('Cross test: z and e 2, this should be zero: %.3e \n',max(abs(Policy1(:)-Policy4(:))))
fprintf('Cross test: z and e 2, this should be zero: %.3e \n',max(abs(StationaryDist1(:)-StationaryDist4(:))))


%%
output=struct(); % Not currently used for anything. Maybe will do so later.

end

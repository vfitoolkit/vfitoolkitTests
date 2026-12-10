function output=CoreFHorzResidAsset_CrossTests2_d1_semiz(n_d,n_a,n_a_big,n_z,N_j,d_grid,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline)
% Cross-test 2: a SemiExoStateFn that ignores the decision is just a markov in disguise, so
% the semiz formulation must reproduce the z formulation exactly.
%
% WARNING: THE z and semiz IN HERE ARE PRETTY HARDCODED!
% uempbenefit=0 and searcheffortcost=0 are what make the two return functions the same object:
% with uempbenefit=0 the semiz side's not-employed budget is (1+r)*a1-a1prime, which is exactly
% what the z side gets when z=0. The same holds for rprimeFn, which is the same budget.
Params.uempbenefit=0;
Params.searcheffortcost=0;

n_z=2;
z_grid=[0;1];
pi_z=[1-Params.probfindjob, Params.probfindjob;...
    Params.problosejob, 1-Params.problosejob];
Params.z1=z_grid(1);
Params.z2=z_grid(2);

% n_d on the semiz side is the input n_d (which ends in dsemiz); the z side drops that last d
n_d_z=n_d(1);
d_grid_z=d_grid(1:n_d(1));

ReturnFn_semiz=@(d1,dsemiz,a1prime,a1,clag,semiz,r,w,kappa_j,sigma,varphi,eta,agej,Jr,pension,habit,uempbenefit,searcheffortcost) ReturnFn_d1_z_noe_semiz(d1,dsemiz,a1prime,a1,clag,semiz,1,r,w,kappa_j,sigma,varphi,eta,agej,Jr,pension,habit,uempbenefit,searcheffortcost);
ReturnFn_z=@(d1,a1prime,a1,clag,z,r,w,kappa_j,sigma,varphi,eta,agej,Jr,pension,habit) ReturnFn_d1_z_noe_nosemiz(d1,a1prime,a1,clag,z,r,w,kappa_j,sigma,varphi,eta,agej,Jr,pension,habit);

rprimeFn_semiz=@(d1,dsemiz,a1prime,a1,semiz,r,w,kappa_j,agej,Jr,pension,uempbenefit) rprimeFn_CoreTestResidAsset(d1,a1prime,a1,semiz,1,1,r,w,kappa_j,agej,Jr,pension,uempbenefit);
rprimeFn_z=@(d1,a1prime,a1,z,r,w,kappa_j,agej,Jr,pension,uempbenefit) rprimeFn_CoreTestResidAsset(d1,a1prime,a1,1,z,1,r,w,kappa_j,agej,Jr,pension,uempbenefit);

%% Side A: semiz, using a SemiExoStateFn that is really just a markov
% (there is no z on this side, so the ReturnFn and rprimeFn are given z=1, which is the employed state on side B)
vfoptions=struct();
simoptions=struct();
vfoptions.n_semiz=2;
vfoptions.semiz_grid=z_grid;
vfoptions.SemiExoStateFn=@(n,nprime,dsemiz,probfindjob,problosejob,z1,z2) CoreFHorzResidAssetSetup_SemiExoStateFn_JustAMarkov(n,nprime,dsemiz,probfindjob,problosejob,z1,z2);
simoptions.n_semiz=vfoptions.n_semiz;
simoptions.semiz_grid=vfoptions.semiz_grid;
simoptions.SemiExoStateFn=vfoptions.SemiExoStateFn;
vfoptions.residualasset=1;
simoptions.residualasset=1;
vfoptions.rprimeFn=rprimeFn_semiz;
simoptions.rprimeFn=rprimeFn_semiz;
simoptions.d_grid=d_grid;
simoptions.a_grid=a_grid;
simoptions.z_grid=[];

jequaloneDist_semiz=zeros([n_a,vfoptions.n_semiz],'gpuArray');
jequaloneDist_semiz(1,1,2)=1; % no assets, lowest lag-of-consumption, employed
[V1,Policy1]=ValueFnIter_Case1_FHorz(n_d,n_a,0,N_j,d_grid,a_grid,[],[],ReturnFn_semiz,Params,DiscountFactorParamNames,[],vfoptions);
StationaryDist1=StationaryDist_FHorz_Case1(jequaloneDist_semiz,AgeWeightParamNames,Policy1,n_d,n_a,0,N_j,[],Params,simoptions);

%% Side B: the same markov, but as a z
vfoptions_z=struct();
simoptions_z=struct();
vfoptions_z.residualasset=1;
simoptions_z.residualasset=1;
vfoptions_z.rprimeFn=rprimeFn_z;
simoptions_z.rprimeFn=rprimeFn_z;
simoptions_z.d_grid=d_grid_z;
simoptions_z.a_grid=a_grid;
simoptions_z.z_grid=z_grid;

jequaloneDist_z=zeros([n_a,n_z],'gpuArray');
jequaloneDist_z(1,1,2)=1; % no assets, lowest lag-of-consumption, employed
[V2,Policy2]=ValueFnIter_Case1_FHorz(n_d_z,n_a,n_z,N_j,d_grid_z,a_grid,z_grid,pi_z,ReturnFn_z,Params,DiscountFactorParamNames,[],vfoptions_z);
StationaryDist2=StationaryDist_FHorz_Case1(jequaloneDist_z,AgeWeightParamNames,Policy2,n_d_z,n_a,n_z,N_j,pi_z,Params,simoptions_z);

fprintf('Cross test: semiz as z, this should be zero: %.3e \n',max(abs(V1(:)-V2(:))))
fprintf('Cross test: semiz as z, this should be zero: %.3e \n',max(abs(StationaryDist1(:)-StationaryDist2(:))))
% Policy: the semiz side carries an extra decision (dsemiz) that does nothing here, so only the
% a1prime channel is comparable. It is the last channel on both sides.
Policy1_a1prime=shiftdim(Policy1(end,:,:,:,:),1);
Policy2_a1prime=shiftdim(Policy2(end,:,:,:,:),1);
fprintf('Cross test: semiz as z (a1prime policy), this should be zero: %.3e \n',max(abs(Policy1_a1prime(:)-Policy2_a1prime(:))))

%%
output=struct(); % Not currently used for anything. Maybe will do so later.

end

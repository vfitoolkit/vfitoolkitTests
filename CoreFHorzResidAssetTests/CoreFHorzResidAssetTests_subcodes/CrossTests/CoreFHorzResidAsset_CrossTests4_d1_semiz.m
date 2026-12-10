function output=CoreFHorzResidAsset_CrossTests4_d1_semiz(n_d,n_a,n_a_big,n_z,N_j,d_grid,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline)
% Cross-test 4: ResidualAsset vs ExperienceAsset. THE flagship cross-test of this bank.
%
% rprimeFn cannot see r; aprimeFn(d2,a2) can see a2. So the two families do not nest in
% general -- but they coincide exactly when the transition is MEMORYLESS, i.e. a function of
% d2 alone. Both sides then map d2 to the same next-period value and land it on the same grid
% by the same lower-point-plus-probability scheme, both use the same ReturnFn (r and a2 occupy
% the same argument slot), and both produce the same Policy channels. The two models are
% literally the same model, so V, Policy and StationaryDist must agree bit-exact -- at every
% solver tier.
%
% This is the strongest oracle available to the bank: ExperienceAsset is the most-validated
% family in the suite, and it is transitive -- ExpAsset's own CrossTests3 already validates it
% against an independent two-endogenous-state implementation.
%
% If a check lands at ~1e-16 rather than 0, diff CreateResidualAssetFnMatrix_Case1 against
% CreateExperienceAssetFnMatrix_Case1 before concluding anything about the residual asset:
% they are separate code computing the same interpolation weights.
%
% n_d for this test must be one of the 'withd2' versions (d2 is inserted after d1).

ReturnFn=@(d1,d2,dsemiz,a1prime,a1,clag,semiz,z,r,w,kappa_j,sigma,varphi,eta,agej,Jr,pension,habit,uempbenefit,searcheffortcost) ReturnFn_withd2_d1_z_noe_semiz(d1,d2,dsemiz,a1prime,a1,clag,semiz,z,r,w,kappa_j,sigma,varphi,eta,agej,Jr,pension,habit,uempbenefit,searcheffortcost);

% Memoryless on both sides: the transition depends on d2 and on nothing else
rprimeFn=@(d1,d2,dsemiz,a1prime,a1,semiz,z,phi1) aprimeFn_CoreTestResidAsset(d2,phi1);
aprimeFn=@(d2,a2,phi1) aprimeFn_CoreTestResidAsset(d2,phi1);

jequaloneDist=zeros([n_a,vfoptionsbaseline.n_semiz,n_z],'gpuArray');
jequaloneDist(1,1,ceil(vfoptionsbaseline.n_semiz/2),ceil(n_z/2))=1;

%% Side A: the residual asset
vfoptionsA=struct();
simoptionsA=struct();
vfoptionsA.n_semiz=vfoptionsbaseline.n_semiz;
vfoptionsA.semiz_grid=vfoptionsbaseline.semiz_grid;
vfoptionsA.SemiExoStateFn=vfoptionsbaseline.SemiExoStateFn;
simoptionsA.n_semiz=vfoptionsA.n_semiz;
simoptionsA.semiz_grid=vfoptionsA.semiz_grid;
simoptionsA.SemiExoStateFn=vfoptionsA.SemiExoStateFn;
vfoptionsA.residualasset=1;
simoptionsA.residualasset=1;
vfoptionsA.rprimeFn=rprimeFn;
simoptionsA.rprimeFn=rprimeFn;
simoptionsA.d_grid=d_grid;
simoptionsA.a_grid=a_grid;
simoptionsA.z_grid=z_grid;

%% Side B: the experience asset
vfoptionsB=struct();
simoptionsB=struct();
vfoptionsB.n_semiz=vfoptionsbaseline.n_semiz;
vfoptionsB.semiz_grid=vfoptionsbaseline.semiz_grid;
vfoptionsB.SemiExoStateFn=vfoptionsbaseline.SemiExoStateFn;
simoptionsB.n_semiz=vfoptionsB.n_semiz;
simoptionsB.semiz_grid=vfoptionsB.semiz_grid;
simoptionsB.SemiExoStateFn=vfoptionsB.SemiExoStateFn;
vfoptionsB.experienceasset=1;
simoptionsB.experienceasset=1;
vfoptionsB.aprimeFn=aprimeFn;
simoptionsB.aprimeFn=aprimeFn;
simoptionsB.d_grid=d_grid;
simoptionsB.a_grid=a_grid;
simoptionsB.z_grid=z_grid;

%% Solver tier 1
vfoptionsA1=vfoptionsA;
simoptionsA1=simoptionsA;
vfoptionsB1=vfoptionsB;
simoptionsB1=simoptionsB;
[VA1,PolicyA1]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptionsA1);
StationaryDistA1=StationaryDist_FHorz_Case1(jequaloneDist,AgeWeightParamNames,PolicyA1,n_d,n_a,n_z,N_j,pi_z,Params,simoptionsA1);
[VB1,PolicyB1]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptionsB1);
StationaryDistB1=StationaryDist_FHorz_Case1(jequaloneDist,AgeWeightParamNames,PolicyB1,n_d,n_a,n_z,N_j,pi_z,Params,simoptionsB1);
fprintf('Cross test: ResidAsset vs ExpAsset, this should be zero: %.3e \n',max(abs(VA1(:)-VB1(:))))
fprintf('Cross test: ResidAsset vs ExpAsset, this should be zero: %.3e \n',max(abs(PolicyA1(:)-PolicyB1(:))))
fprintf('Cross test: ResidAsset vs ExpAsset, this should be zero: %.3e \n',max(abs(StationaryDistA1(:)-StationaryDistB1(:))))
clear VA1 VB1 PolicyA1 PolicyB1 StationaryDistA1 StationaryDistB1

%% Solver tier 2
vfoptionsA2=vfoptionsA;
simoptionsA2=simoptionsA;
vfoptionsA2.divideandconquer=1;
vfoptionsB2=vfoptionsB;
simoptionsB2=simoptionsB;
vfoptionsB2.divideandconquer=1;
[VA2,PolicyA2]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptionsA2);
StationaryDistA2=StationaryDist_FHorz_Case1(jequaloneDist,AgeWeightParamNames,PolicyA2,n_d,n_a,n_z,N_j,pi_z,Params,simoptionsA2);
[VB2,PolicyB2]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptionsB2);
StationaryDistB2=StationaryDist_FHorz_Case1(jequaloneDist,AgeWeightParamNames,PolicyB2,n_d,n_a,n_z,N_j,pi_z,Params,simoptionsB2);
fprintf('Cross test: ResidAsset vs ExpAsset, with DC, this should be zero: %.3e \n',max(abs(VA2(:)-VB2(:))))
fprintf('Cross test: ResidAsset vs ExpAsset, with DC, this should be zero: %.3e \n',max(abs(PolicyA2(:)-PolicyB2(:))))
fprintf('Cross test: ResidAsset vs ExpAsset, with DC, this should be zero: %.3e \n',max(abs(StationaryDistA2(:)-StationaryDistB2(:))))
clear VA2 VB2 PolicyA2 PolicyB2 StationaryDistA2 StationaryDistB2

%% Solver tier 3
vfoptionsA3=vfoptionsA;
simoptionsA3=simoptionsA;
vfoptionsA3.gridinterplayer=1;
simoptionsA3.gridinterplayer=1;
vfoptionsA3.ngridinterp=5;
simoptionsA3.ngridinterp=5;
vfoptionsB3=vfoptionsB;
simoptionsB3=simoptionsB;
vfoptionsB3.gridinterplayer=1;
simoptionsB3.gridinterplayer=1;
vfoptionsB3.ngridinterp=5;
simoptionsB3.ngridinterp=5;
[VA3,PolicyA3]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptionsA3);
StationaryDistA3=StationaryDist_FHorz_Case1(jequaloneDist,AgeWeightParamNames,PolicyA3,n_d,n_a,n_z,N_j,pi_z,Params,simoptionsA3);
[VB3,PolicyB3]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptionsB3);
StationaryDistB3=StationaryDist_FHorz_Case1(jequaloneDist,AgeWeightParamNames,PolicyB3,n_d,n_a,n_z,N_j,pi_z,Params,simoptionsB3);
fprintf('Cross test: ResidAsset vs ExpAsset, with GI, this should be zero: %.3e \n',max(abs(VA3(:)-VB3(:))))
fprintf('Cross test: ResidAsset vs ExpAsset, with GI, this should be zero: %.3e \n',max(abs(PolicyA3(:)-PolicyB3(:))))
fprintf('Cross test: ResidAsset vs ExpAsset, with GI, this should be zero: %.3e \n',max(abs(StationaryDistA3(:)-StationaryDistB3(:))))
clear VA3 VB3 PolicyA3 PolicyB3 StationaryDistA3 StationaryDistB3

%% Solver tier 4
vfoptionsA4=vfoptionsA;
simoptionsA4=simoptionsA;
vfoptionsA4.divideandconquer=1;
vfoptionsA4.gridinterplayer=1;
simoptionsA4.gridinterplayer=1;
vfoptionsA4.ngridinterp=5;
simoptionsA4.ngridinterp=5;
vfoptionsB4=vfoptionsB;
simoptionsB4=simoptionsB;
vfoptionsB4.divideandconquer=1;
vfoptionsB4.gridinterplayer=1;
simoptionsB4.gridinterplayer=1;
vfoptionsB4.ngridinterp=5;
simoptionsB4.ngridinterp=5;
[VA4,PolicyA4]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptionsA4);
StationaryDistA4=StationaryDist_FHorz_Case1(jequaloneDist,AgeWeightParamNames,PolicyA4,n_d,n_a,n_z,N_j,pi_z,Params,simoptionsA4);
[VB4,PolicyB4]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptionsB4);
StationaryDistB4=StationaryDist_FHorz_Case1(jequaloneDist,AgeWeightParamNames,PolicyB4,n_d,n_a,n_z,N_j,pi_z,Params,simoptionsB4);
fprintf('Cross test: ResidAsset vs ExpAsset, with DC+GI, this should be zero: %.3e \n',max(abs(VA4(:)-VB4(:))))
fprintf('Cross test: ResidAsset vs ExpAsset, with DC+GI, this should be zero: %.3e \n',max(abs(PolicyA4(:)-PolicyB4(:))))
fprintf('Cross test: ResidAsset vs ExpAsset, with DC+GI, this should be zero: %.3e \n',max(abs(StationaryDistA4(:)-StationaryDistB4(:))))
clear VA4 VB4 PolicyA4 PolicyB4 StationaryDistA4 StationaryDistB4

%%
output=struct(); % Not currently used for anything. Maybe will do so later.

end

function output=CoreFHorzResidAsset_CrossTests7_d1_semiz(n_d,n_a,n_a_big,n_z,N_j,d_grid,a_grid,a_grid_big,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline)
% Cross-test 7: a single-point semiz collapses the semiz model onto the nosemiz model.
%
% This isolates 'the semiz plumbing is wrong' from 'the semiz economics are wrong', which
% CrossTests2 confounds -- there the semiz really moves, so a bug in either could explain a
% failure. Here semiz has one state with value 1, which is the employed state, so the semiz
% ReturnFn and rprimeFn both reduce to their nosemiz counterparts exactly.
%
% searcheffortcost=0 so that the (now useless) dsemiz decision carries no payoff.
Params.searcheffortcost=0;

% n_d on the semiz side is the input n_d (which ends in dsemiz); the nosemiz side drops it
n_d_nosemiz=n_d(1);
d_grid_nosemiz=d_grid(1:n_d(1));

ReturnFn_semiz=@(d1,dsemiz,a1prime,a1,clag,semiz,z,r,w,kappa_j,sigma,varphi,eta,agej,Jr,pension,habit,uempbenefit,searcheffortcost) ReturnFn_d1_z_noe_semiz(d1,dsemiz,a1prime,a1,clag,semiz,z,r,w,kappa_j,sigma,varphi,eta,agej,Jr,pension,habit,uempbenefit,searcheffortcost);
ReturnFn_nosemiz=@(d1,a1prime,a1,clag,z,r,w,kappa_j,sigma,varphi,eta,agej,Jr,pension,habit) ReturnFn_d1_z_noe_nosemiz(d1,a1prime,a1,clag,z,r,w,kappa_j,sigma,varphi,eta,agej,Jr,pension,habit);

rprimeFn_semiz=@(d1,dsemiz,a1prime,a1,semiz,z,r,w,kappa_j,agej,Jr,pension,uempbenefit) rprimeFn_CoreTestResidAsset(d1,a1prime,a1,semiz,z,1,r,w,kappa_j,agej,Jr,pension,uempbenefit);
rprimeFn_nosemiz=@(d1,a1prime,a1,z,r,w,kappa_j,agej,Jr,pension,uempbenefit) rprimeFn_CoreTestResidAsset(d1,a1prime,a1,1,z,1,r,w,kappa_j,agej,Jr,pension,uempbenefit);

%% Side A: a degenerate single-point semiz
vfoptionsA=struct();
simoptionsA=struct();
vfoptionsA.n_semiz=1;
vfoptionsA.semiz_grid=1; % the employed state
vfoptionsA.SemiExoStateFn=@(n,nprime,dsemiz) 1;
simoptionsA.n_semiz=vfoptionsA.n_semiz;
simoptionsA.semiz_grid=vfoptionsA.semiz_grid;
simoptionsA.SemiExoStateFn=vfoptionsA.SemiExoStateFn;
vfoptionsA.residualasset=1;
simoptionsA.residualasset=1;
vfoptionsA.rprimeFn=rprimeFn_semiz;
simoptionsA.rprimeFn=rprimeFn_semiz;
simoptionsA.d_grid=d_grid;
simoptionsA.a_grid=a_grid;
simoptionsA.z_grid=z_grid;

jequaloneDistA=zeros([n_a,1,n_z],'gpuArray');
jequaloneDistA(1,1,1,ceil(n_z/2))=1;
[VA,PolicyA]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn_semiz,Params,DiscountFactorParamNames,[],vfoptionsA);
StationaryDistA=StationaryDist_FHorz_Case1(jequaloneDistA,AgeWeightParamNames,PolicyA,n_d,n_a,n_z,N_j,pi_z,Params,simoptionsA);
VA=squeeze(VA);
StationaryDistA=squeeze(StationaryDistA);

%% Side B: no semiz at all
vfoptionsB=struct();
simoptionsB=struct();
vfoptionsB.residualasset=1;
simoptionsB.residualasset=1;
vfoptionsB.rprimeFn=rprimeFn_nosemiz;
simoptionsB.rprimeFn=rprimeFn_nosemiz;
simoptionsB.d_grid=d_grid_nosemiz;
simoptionsB.a_grid=a_grid;
simoptionsB.z_grid=z_grid;

jequaloneDistB=zeros([n_a,n_z],'gpuArray');
jequaloneDistB(1,1,ceil(n_z/2))=1;
[VB,PolicyB]=ValueFnIter_Case1_FHorz(n_d_nosemiz,n_a,n_z,N_j,d_grid_nosemiz,a_grid,z_grid,pi_z,ReturnFn_nosemiz,Params,DiscountFactorParamNames,[],vfoptionsB);
StationaryDistB=StationaryDist_FHorz_Case1(jequaloneDistB,AgeWeightParamNames,PolicyB,n_d_nosemiz,n_a,n_z,N_j,pi_z,Params,simoptionsB);

fprintf('Cross test: degenerate semiz vs nosemiz, this should be zero: %.3e \n',max(abs(VA(:)-VB(:))))
fprintf('Cross test: degenerate semiz vs nosemiz (dist), this should be zero: %.3e \n',max(abs(StationaryDistA(:)-StationaryDistB(:))))
% Policy: side A carries the extra dsemiz decision, so compare the a1prime channel (last on both)
PolicyA_a1prime=squeeze(PolicyA(end,:,:,:,:));
PolicyB_a1prime=squeeze(PolicyB(end,:,:,:));
fprintf('Cross test: degenerate semiz vs nosemiz (a1prime policy), this should be zero: %.3e \n',max(abs(PolicyA_a1prime(:)-PolicyB_a1prime(:))))

%%
output=struct(); % Not currently used for anything. Maybe will do so later.

end

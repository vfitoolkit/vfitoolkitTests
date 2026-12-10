function output=RDEUResidAsset_d1_z_e(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,vfoptionsbaseline)
% RankDependentEUtility with a residual asset: d1, z, e, nosemiz.
% Checks V and Policy only (exotic-preferences convention). All four solution methods (plain, DC, GI, DC+GI).

vfoptions=struct();
vfoptions.n_e=vfoptionsbaseline.n_e;
vfoptions.e_grid=vfoptionsbaseline.e_grid;
vfoptions.pi_e=vfoptionsbaseline.pi_e;

ReturnFn=@(d1,a1prime,a1,clag,z,e,r,w,kappa_j,sigma,varphi,eta,agej,Jr,pension,habit) ReturnFn_d1_z_e_nosemiz(d1,a1prime,a1,clag,z,e,r,w,kappa_j,sigma,varphi,eta,agej,Jr,pension,habit);

% Residual asset
vfoptions.residualasset=1;
vfoptions.rprimeFn=@(d1,a1prime,a1,z,e,r,w,kappa_j,agej,Jr,pension,uempbenefit) rprimeFn_CoreTestResidAsset(d1,a1prime,a1,1,z,e,r,w,kappa_j,agej,Jr,pension,uempbenefit);

%% Rank-Dependent Expected Utility
vfoptions.exoticpreferences='RankDependentEUtility';
vfoptions.probweightingFn=vfoptionsbaseline.probweightingFn; % Tversky-Kahneman (1992), parameter pw_gamma (in Params)

methodnames={'plain','DC','GI','DC+GI'};
vfoptionsM=cell(1,4);
for method_c=1:4
    vfoptionsM{method_c}=vfoptions;
    vfoptionsM{method_c}.divideandconquer=(method_c==2 || method_c==4);
    vfoptionsM{method_c}.gridinterplayer=(method_c==3 || method_c==4);
    vfoptionsM{method_c}.ngridinterp=5;
end

%% Solve with each method
V=cell(1,4);
Policy=cell(1,4);
for method_c=1:4
    [V{method_c},Policy{method_c}]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptionsM{method_c});
end
fprintf('Divide-and-conquer, this should be zero: %.3e \n',max(abs(V{1}(:)-V{2}(:))))
fprintf('Divide-and-conquer, this should be zero: %.3e \n',max(abs(Policy{1}(:)-Policy{2}(:))))
fprintf('Divide-and-conquer (with Grid Interp Layer), this should be zero: %.3e \n',max(abs(V{3}(:)-V{4}(:))))
fprintf('Divide-and-conquer (with Grid Interp Layer), this should be zero: %.3e \n',max(abs(Policy{3}(:)-Policy{4}(:))))

% Guard against the whole sub-bank being vacuous: the residual asset must enter the value function
temp=V{1}(:,1,:)-V{1}(:,end,:);
temp=temp(isfinite(temp));
fprintf('Residual asset matters, this should be well above zero: %2.8f \n',max(abs(temp)))

%% lowmemory
for method_c=1:4
    vfoptionsLM=vfoptionsM{method_c};
    vfoptionsLM.lowmemory=1;
    [VB,PolicyB]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptionsLM);
    fprintf('lowmemory=1 (%s), this should be zero: %.3e \n',methodnames{method_c},max(abs(V{method_c}(:)-VB(:))))
    fprintf('lowmemory=1 (%s), this should be zero: %.3e \n',methodnames{method_c},max(abs(Policy{method_c}(:)-PolicyB(:))))
end
for method_c=1:4
    vfoptionsLM=vfoptionsM{method_c};
    vfoptionsLM.lowmemory=2;
    [VB,PolicyB]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptionsLM);
    fprintf('lowmemory=2 (%s), this should be zero: %.3e \n',methodnames{method_c},max(abs(V{method_c}(:)-VB(:))))
    fprintf('lowmemory=2 (%s), this should be zero: %.3e \n',methodnames{method_c},max(abs(Policy{method_c}(:)-PolicyB(:))))
end
clear VB PolicyB

%% V from Policy
V1fromPolicy=ValueFnFromPolicy_FHorz(Policy{1},n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,vfoptionsM{1});
fprintf('ValueFnFromPolicy, this should be zero: %.3e \n',max(abs(V1fromPolicy(:)-V{1}(:))))
V3fromPolicy=ValueFnFromPolicy_FHorz(Policy{3},n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,vfoptionsM{3});
fprintf('ValueFnFromPolicy with grid interp, this should be zero: %.3e \n',max(abs(V3fromPolicy(:)-V{3}(:))))
clear V1fromPolicy V3fromPolicy

%% Rank-dependent expected utility specific checks (all four methods)
% (i) Identity: with w(p)=p RankDependentEUtility must reproduce the residual-asset expected utility solution,
% which is a different code path (no sort, and the expectation is taken before interpolating onto rprime).
% (ii) Pessimism: w(p)=p^2 is below p, so V must be weakly lower everywhere, and strictly lower somewhere
% (the discriminator for (i): if RankDependentEUtility were ignored, (i) would pass but (ii) would show nothing).
vfoptionsEU=rmfield(vfoptions,'probweightingFn');
vfoptionsEU.exoticpreferences='None';
for method_c=1:4
    vfoptionsEU.divideandconquer=vfoptionsM{method_c}.divideandconquer;
    vfoptionsEU.gridinterplayer=vfoptionsM{method_c}.gridinterplayer;
    vfoptionsEU.ngridinterp=5;
    vfoptionsId=vfoptionsM{method_c};
    vfoptionsId.probweightingFn=@(p) p;
    vfoptionsPess=vfoptionsM{method_c};
    vfoptionsPess.probweightingFn=@(p) p.^2;
    [V_EU,Policy_EU]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptionsEU);
    [V_Id,Policy_Id]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptionsId);
    [V_Pess,~]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptionsPess);
    finitemask=isfinite(V_EU) & isfinite(V_Id);
    fprintf('Identity w(p)=p vs expected utility (%s), V on finite entries, this should be zero: %.3e \n',methodnames{method_c},max(abs(V_EU(finitemask)-V_Id(finitemask))))
    fprintf('Identity w(p)=p vs expected utility (%s), number of entries where only one V is -Inf, this should be zero: %i \n',methodnames{method_c},nnz(isinf(V_EU)~=isinf(V_Id)))
    fprintf('Identity w(p)=p vs expected utility (%s), Policy, this should be zero: %.3e \n',methodnames{method_c},max(abs(Policy_EU(:)-Policy_Id(:))))
    finitemask=isfinite(V_EU) & isfinite(V_Pess);
    fprintf('Pessimism w(p)=p^2 (%s), max of V_pessimistic-V_EU (must not be positive), this should be zero: %.3e \n',methodnames{method_c},max(0,max(V_Pess(finitemask)-V_EU(finitemask))))
    fprintf('Pessimism w(p)=p^2 (%s), max of V_EU-V_pessimistic, this should be WELL ABOVE zero: %.3e \n',methodnames{method_c},max(V_EU(finitemask)-V_Pess(finitemask)))
end
clear V_EU V_Id V_Pess Policy_EU Policy_Id

%% V_Jplus1: use V of period jstar as the terminal value function of a shorter model, for each method
% (with lowmemory=1 too, as the V_Jplus1 branch of each raw has its own blocks). V and Policy are compared
% in Kron form, as columns per period, so this does not depend on how many state dimensions the variant has.
jstars=[round(3*N_j/4),round(2*N_j/3),round(N_j/2),N_j];
for method_c=1:4
    jstar=jstars(method_c);
    Njs=jstar-1; % the shorter model runs periods 1,...,jstar-1
    Paramsjs=Params;
    Paramsjs.agej=Params.agej(1:Njs);
    Paramsjs.kappa_j=Params.kappa_j(1:Njs);
    Vbase=reshape(V{method_c},[],N_j);
    Policybase=reshape(Policy{method_c},[],N_j);
    vfoptionsjs=vfoptionsM{method_c};
    vfoptionsjs.V_Jplus1=Vbase(:,jstar);
    for lm=0:1
        vfoptionsjs.lowmemory=lm;
        [Vshort,Policyshort]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,Njs,d_grid,a_grid,z_grid,pi_z,ReturnFn,Paramsjs,DiscountFactorParamNames,[],vfoptionsjs);
        Vshort=reshape(Vshort,[],Njs);
        Policyshort=reshape(Policyshort,[],Njs);
        fprintf('V_Jplus1 (jstar=%i, %s, lowmemory=%i), this should be zero: %.3e \n',jstar,methodnames{method_c},lm,max(max(abs(Vbase(:,1:Njs)-Vshort))))
        fprintf('V_Jplus1 (jstar=%i, %s, lowmemory=%i), this should be zero: %.3e \n',jstar,methodnames{method_c},lm,max(max(abs(Policybase(:,1:Njs)-Policyshort))))
    end
end

%%
output=struct(); % Not currently used for anything. Maybe will do so later.

end

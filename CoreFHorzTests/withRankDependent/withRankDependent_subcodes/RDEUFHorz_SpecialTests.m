function output=RDEUFHorz_SpecialTests(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,vfoptionsbaseline,n_d2_semiz,d2_grid_semiz)
% Tests that are specific to rank-dependent expected utility (V and Policy only).
%
% (1) Known ranking. When V is nondecreasing in the shock, the ranking of the next period outcomes
%     is known in advance (higher shock is better), and rank-dependent expected utility is then
%     exactly expected utility under the DISTORTED probabilities pi_tilde(z,k)=w(P_k)-w(P_{k+1}),
%     where P_k is the probability of zprime>=k (Cozzi (2025) uses this with a two-state shock).
%     So solving RankDependentEUtility with pi_z must give the same V and Policy as solving the
%     standard problem with pi_tilde. This checks the ranking, the decumulative probabilities and
%     the decision weights against an answer built by hand. Done for z (all four methods) and for
%     an iid e without z. The monotonicity it relies on is checked and printed.
% (2) Zero probabilities and -Inf. The same comparison with a pi_z that has zeros in it, so that
%     some next period outcomes have zero probability (they must get exactly zero weight) while
%     the poorest asset gridpoint is -Inf (which must stay -Inf, not become NaN or a huge number).
% (3) Ties. Duplicate a z gridpoint (splitting its probability in two): the sort then meets exact
%     ties, and V must be unchanged (rank-dependent utility does not depend on how ties are ordered).
% (4) Refusals, as a set: each must error, with its own message.

w_TK=vfoptionsbaseline.probweightingFn; % Tversky-Kahneman (1992): (p,pw_gamma)
methodnames={'plain','DC','GI','DC+GI'};

ReturnFn_z=@(aprime,a,z,r,w,kappa_j,sigma,agej,Jr,pension) ReturnFn_nod_z_noe_nosemiz(aprime,a,z,r,w,kappa_j,sigma,agej,Jr,pension);
ReturnFn_e=@(aprime,a,e,r,w,kappa_j,sigma,agej,Jr,pension) ReturnFn_nod_noz_e_nosemiz(aprime,a,e,r,w,kappa_j,sigma,agej,Jr,pension);

%% (1) Known ranking, z: RankDependentEUtility with pi_z equals expected utility with pi_tilde
Pdecum=cumsum(pi_z,2,'reverse'); % P_k = probability of zprime>=k (z_grid is increasing, so higher is better)
Pdecum(cumsum(pi_z,2)==pi_z)=1; % nothing of positive probability is worse, so exactly one (same rule as the toolkit)
Wdecum=w_TK(Pdecum,Params.pw_gamma);
pi_tilde=Wdecum-[Wdecum(:,2:end),zeros(n_z,1)];
pi_tilde(pi_z==0)=0;

% Only the model without d: with the labor choice d the value fn is NOT monotone in z everywhere (the
% 2026-12-10 run found 4 violations, all four methods), so there the ranking is not known in advance
% and RDEU (correctly) differs from EU with pi_tilde. Without d it is monotone (checked below).
for method_c=1:4
    vfoptionsRD=struct();
    vfoptionsRD.exoticpreferences='RankDependentEUtility';
    vfoptionsRD.probweightingFn=w_TK;
    vfoptionsRD.divideandconquer=(method_c==2 || method_c==4);
    vfoptionsRD.gridinterplayer=(method_c==3 || method_c==4);
    vfoptionsRD.ngridinterp=5;
    vfoptionsEU=rmfield(vfoptionsRD,'probweightingFn');
    vfoptionsEU.exoticpreferences='None';
    [V_RD,Policy_RD]=ValueFnIter_Case1_FHorz(0,n_a,n_z,N_j,[],a_grid,z_grid,pi_z,ReturnFn_z,Params,DiscountFactorParamNames,[],vfoptionsRD);
    [V_EU,Policy_EU]=ValueFnIter_Case1_FHorz(0,n_a,n_z,N_j,[],a_grid,z_grid,pi_tilde,ReturnFn_z,Params,DiscountFactorParamNames,[],vfoptionsEU);
    V_RD=gather(V_RD); V_EU=gather(V_EU);
    nviolations=nnz(V_RD(:,2:end,:)<V_RD(:,1:end-1,:)-1e-9*max(1,abs(V_RD(:,1:end-1,:))));
    fprintf('Known ranking (z, %s): V nondecreasing in z, number of violations, this should be zero: %i \n',methodnames{method_c},nviolations)
    finitemask=isfinite(V_RD) & isfinite(V_EU);
    fprintf('Known ranking (z, %s): RDEU vs EU with distorted pi_z, V on finite entries, this should be zero: %.3e \n',methodnames{method_c},max(abs(V_RD(finitemask)-V_EU(finitemask))))
    fprintf('Known ranking (z, %s): number of entries where only one V is -Inf, this should be zero: %i \n',methodnames{method_c},nnz(isinf(V_RD)~=isinf(V_EU)))
    fprintf('Known ranking (z, %s): RDEU vs EU with distorted pi_z, Policy, this should be zero: %.3e \n',methodnames{method_c},max(abs(Policy_RD(:)-Policy_EU(:))))
end
% The distortion has to actually change something, or the comparison above could not tell weighting from no weighting
fprintf('Known ranking: max abs(pi_tilde-pi_z), this should be WELL ABOVE zero: %.3e \n',max(abs(pi_tilde(:)-pi_z(:))))

%% (1) Known ranking, iid e without z (the e branch of the raws)
pi_e=vfoptionsbaseline.pi_e;
Pdecum_e=cumsum(pi_e,1,'reverse');
Pdecum_e(cumsum(pi_e,1)==pi_e)=1; % nothing of positive probability is worse, so exactly one (same rule as the toolkit)
Wdecum_e=w_TK(Pdecum_e,Params.pw_gamma);
pi_e_tilde=Wdecum_e-[Wdecum_e(2:end);0];
pi_e_tilde(pi_e==0)=0;
for method_c=1:4
    vfoptionsRD=struct();
    vfoptionsRD.n_e=vfoptionsbaseline.n_e;
    vfoptionsRD.e_grid=vfoptionsbaseline.e_grid;
    vfoptionsRD.pi_e=pi_e;
    vfoptionsRD.exoticpreferences='RankDependentEUtility';
    vfoptionsRD.probweightingFn=w_TK;
    vfoptionsRD.divideandconquer=(method_c==2 || method_c==4);
    vfoptionsRD.gridinterplayer=(method_c==3 || method_c==4);
    vfoptionsRD.ngridinterp=5;
    vfoptionsEU=rmfield(vfoptionsRD,'probweightingFn');
    vfoptionsEU.exoticpreferences='None';
    vfoptionsEU.pi_e=pi_e_tilde;
    [V_RD,Policy_RD]=ValueFnIter_Case1_FHorz(0,n_a,0,N_j,[],a_grid,[],[],ReturnFn_e,Params,DiscountFactorParamNames,[],vfoptionsRD);
    [V_EU,Policy_EU]=ValueFnIter_Case1_FHorz(0,n_a,0,N_j,[],a_grid,[],[],ReturnFn_e,Params,DiscountFactorParamNames,[],vfoptionsEU);
    V_RD=gather(V_RD); V_EU=gather(V_EU);
    nviolations=nnz(V_RD(:,2:end,:)<V_RD(:,1:end-1,:)-1e-9*max(1,abs(V_RD(:,1:end-1,:))));
    fprintf('Known ranking (e, %s): V nondecreasing in e, number of violations, this should be zero: %i \n',methodnames{method_c},nviolations)
    finitemask=isfinite(V_RD) & isfinite(V_EU);
    fprintf('Known ranking (e, %s): RDEU vs EU with distorted pi_e, V on finite entries, this should be zero: %.3e \n',methodnames{method_c},max(abs(V_RD(finitemask)-V_EU(finitemask))))
    fprintf('Known ranking (e, %s): number of entries where only one V is -Inf, this should be zero: %i \n',methodnames{method_c},nnz(isinf(V_RD)~=isinf(V_EU)))
    fprintf('Known ranking (e, %s): RDEU vs EU with distorted pi_e, Policy, this should be zero: %.3e \n',methodnames{method_c},max(abs(Policy_RD(:)-Policy_EU(:))))
end
fprintf('Known ranking: max abs(pi_e_tilde-pi_e), this should be WELL ABOVE zero: %.3e \n',max(abs(pi_e_tilde(:)-pi_e(:))))

%% (2) Zero probabilities and -Inf
pi_z_sparse=pi_z;
pi_z_sparse(pi_z_sparse<0.05)=0;
pi_z_sparse=pi_z_sparse./sum(pi_z_sparse,2);
Pdecum=cumsum(pi_z_sparse,2,'reverse');
Pdecum(cumsum(pi_z_sparse,2)==pi_z_sparse)=1; % nothing of positive probability is worse, so exactly one (same rule as the toolkit)
Wdecum=w_TK(Pdecum,Params.pw_gamma);
pi_tilde_sparse=Wdecum-[Wdecum(:,2:end),zeros(n_z,1)];
pi_tilde_sparse(pi_z_sparse==0)=0;
fprintf('Zero probabilities: number of zeros in pi_z, this should be WELL ABOVE zero: %i \n',nnz(pi_z_sparse==0))
% Having no assets with the lowest z is infeasible (V=-Inf there), so the expectation at aprime=0 meets
% a -Inf outcome: from some current z with positive probability (EV must be -Inf), and from others
% with zero probability (EV must stay finite: the -Inf outcome gets exactly zero weight)
ReturnFn_inf=@(aprime,a,z,r,w,kappa_j,sigma,agej,Jr,pension,zcut) ReturnFn_RDEU_infeasiblelowz(aprime,a,z,r,w,kappa_j,sigma,agej,Jr,pension,zcut);
ParamsInf=Params;
ParamsInf.zcut=(z_grid(1)+z_grid(2))/2; % only the lowest z is below the cut
fprintf('Zero probabilities: number of current z that reach the lowest z with positive probability, this should be WELL ABOVE zero: %i \n',nnz(pi_z_sparse(:,1)>0))
fprintf('Zero probabilities: number of current z that reach the lowest z with zero probability, this should be WELL ABOVE zero: %i \n',nnz(pi_z_sparse(:,1)==0))
for method_c=1:4
    vfoptionsRD=struct();
    vfoptionsRD.exoticpreferences='RankDependentEUtility';
    vfoptionsRD.probweightingFn=w_TK;
    vfoptionsRD.divideandconquer=(method_c==2 || method_c==4);
    vfoptionsRD.gridinterplayer=(method_c==3 || method_c==4);
    vfoptionsRD.ngridinterp=5;
    vfoptionsEU=rmfield(vfoptionsRD,'probweightingFn');
    vfoptionsEU.exoticpreferences='None';
    [V_RD,Policy_RD]=ValueFnIter_Case1_FHorz(0,n_a,n_z,N_j,[],a_grid,z_grid,pi_z_sparse,ReturnFn_inf,ParamsInf,DiscountFactorParamNames,[],vfoptionsRD);
    [V_EU,Policy_EU]=ValueFnIter_Case1_FHorz(0,n_a,n_z,N_j,[],a_grid,z_grid,pi_tilde_sparse,ReturnFn_inf,ParamsInf,DiscountFactorParamNames,[],vfoptionsEU);
    V_RD=gather(V_RD); V_EU=gather(V_EU);
    fprintf('Zero probabilities (%s): number of NaN in V, this should be zero: %i \n',methodnames{method_c},nnz(isnan(V_RD)))
    fprintf('Zero probabilities (%s): number of -Inf in V, this should be WELL ABOVE zero: %i \n',methodnames{method_c},nnz(V_RD==-Inf))
    finitemask=isfinite(V_RD) & isfinite(V_EU);
    fprintf('Zero probabilities (%s): RDEU vs EU with distorted pi_z, V on finite entries, this should be zero: %.3e \n',methodnames{method_c},max(abs(V_RD(finitemask)-V_EU(finitemask))))
    fprintf('Zero probabilities (%s): number of entries where only one V is -Inf, this should be zero: %i \n',methodnames{method_c},nnz(isinf(V_RD)~=isinf(V_EU)))
    fprintf('Zero probabilities (%s): RDEU vs EU with distorted pi_z, Policy, this should be zero: %.3e \n',methodnames{method_c},max(abs(Policy_RD(:)-Policy_EU(:))))
end

%% (3) Ties: duplicate the middle z gridpoint, splitting its probability in two
k_dup=ceil(n_z/2);
keep=[1:k_dup,k_dup+2:n_z+1]; % the original states, in the duplicated grid
z_grid_dup=[z_grid(1:k_dup);z_grid(k_dup);z_grid(k_dup+1:end)];
pi_z_dup=pi_z([1:k_dup,k_dup,k_dup+1:n_z],:); % the duplicate has the same transitions as the original
pi_z_dup=[pi_z_dup(:,1:k_dup-1),pi_z_dup(:,k_dup)/2,pi_z_dup(:,k_dup)/2,pi_z_dup(:,k_dup+1:end)]; % split the probability of going to it
for method_c=1:4
    vfoptionsRD=struct();
    vfoptionsRD.exoticpreferences='RankDependentEUtility';
    vfoptionsRD.probweightingFn=w_TK;
    vfoptionsRD.divideandconquer=(method_c==2 || method_c==4);
    vfoptionsRD.gridinterplayer=(method_c==3 || method_c==4);
    vfoptionsRD.ngridinterp=5;
    [V_RD,Policy_RD]=ValueFnIter_Case1_FHorz(0,n_a,n_z,N_j,[],a_grid,z_grid,pi_z,ReturnFn_z,Params,DiscountFactorParamNames,[],vfoptionsRD);
    [V_dup,Policy_dup]=ValueFnIter_Case1_FHorz(0,n_a,n_z+1,N_j,[],a_grid,z_grid_dup,pi_z_dup,ReturnFn_z,Params,DiscountFactorParamNames,[],vfoptionsRD);
    V_RD=gather(V_RD); V_dup=gather(V_dup(:,keep,:));
    Policy_dup=Policy_dup(:,:,keep,:);
    finitemask=isfinite(V_RD) & isfinite(V_dup);
    fprintf('Ties (%s): duplicated z gridpoint, V on finite entries, this should be zero: %.3e \n',methodnames{method_c},max(abs(V_RD(finitemask)-V_dup(finitemask))))
    fprintf('Ties (%s): number of entries where only one V is -Inf, this should be zero: %i \n',methodnames{method_c},nnz(isinf(V_RD)~=isinf(V_dup)))
    fprintf('Ties (%s): duplicated z gridpoint, Policy, this should be zero: %.3e \n',methodnames{method_c},max(abs(Policy_RD(:)-Policy_dup(:))))
end

%% (4) Refusals, as a set: each must error, with its own message
vfoptionsR=struct();
vfoptionsR.exoticpreferences='RankDependentEUtility';
vfoptionsR.probweightingFn=w_TK;

% No shocks
ReturnFn_none=@(aprime,a,r,w,kappa_j,sigma,agej,Jr,pension) ReturnFn_nod_noz_noe_nosemiz(aprime,a,r,w,kappa_j,sigma,agej,Jr,pension);
refused=0;
try
    ValueFnIter_Case1_FHorz(0,n_a,0,N_j,[],a_grid,[],[],ReturnFn_none,Params,DiscountFactorParamNames,[],vfoptionsR);
catch ME
    refused=contains(ME.message,'Cannot use RankDependentEUtility without any shocks');
end
fprintf('Refusal: no shocks, this should be one: %i \n',refused)

% No probweightingFn
vfoptionsTemp=rmfield(vfoptionsR,'probweightingFn');
refused=0;
try
    ValueFnIter_Case1_FHorz(0,n_a,n_z,N_j,[],a_grid,z_grid,pi_z,ReturnFn_z,Params,DiscountFactorParamNames,[],vfoptionsTemp);
catch ME
    refused=contains(ME.message,'you must declare the probability weighting function vfoptions.probweightingFn');
end
fprintf('Refusal: missing probweightingFn, this should be one: %i \n',refused)

% w(0) is not zero
vfoptionsTemp=vfoptionsR;
vfoptionsTemp.probweightingFn=@(p) 0.1+0.9*p;
refused=0;
try
    ValueFnIter_Case1_FHorz(0,n_a,n_z,N_j,[],a_grid,z_grid,pi_z,ReturnFn_z,Params,DiscountFactorParamNames,[],vfoptionsTemp);
catch ME
    refused=contains(ME.message,'must satisfy w(0)=0');
end
fprintf('Refusal: w(0) not zero, this should be one: %i \n',refused)

% w(1) is not one
vfoptionsTemp=vfoptionsR;
vfoptionsTemp.probweightingFn=@(p) 0.9*p;
refused=0;
try
    ValueFnIter_Case1_FHorz(0,n_a,n_z,N_j,[],a_grid,z_grid,pi_z,ReturnFn_z,Params,DiscountFactorParamNames,[],vfoptionsTemp);
catch ME
    refused=contains(ME.message,'must satisfy w(1)=1');
end
fprintf('Refusal: w(1) not one, this should be one: %i \n',refused)

% w is decreasing somewhere
vfoptionsTemp=vfoptionsR;
vfoptionsTemp.probweightingFn=@(p) p+0.3*sin(2*pi*p);
refused=0;
try
    ValueFnIter_Case1_FHorz(0,n_a,n_z,N_j,[],a_grid,z_grid,pi_z,ReturnFn_z,Params,DiscountFactorParamNames,[],vfoptionsTemp);
catch ME
    refused=contains(ME.message,'must be nondecreasing');
end
fprintf('Refusal: decreasing w, this should be one: %i \n',refused)

% w gives NaN
vfoptionsTemp=vfoptionsR;
vfoptionsTemp.probweightingFn=@(p) p.*(p./p);
refused=0;
try
    ValueFnIter_Case1_FHorz(0,n_a,n_z,N_j,[],a_grid,z_grid,pi_z,ReturnFn_z,Params,DiscountFactorParamNames,[],vfoptionsTemp);
catch ME
    refused=contains(ME.message,'returned a complex or NaN value');
end
fprintf('Refusal: w gives NaN, this should be one: %i \n',refused)

% w is not elementwise
vfoptionsTemp=vfoptionsR;
vfoptionsTemp.probweightingFn=@(p) p(end);
refused=0;
try
    ValueFnIter_Case1_FHorz(0,n_a,n_z,N_j,[],a_grid,z_grid,pi_z,ReturnFn_z,Params,DiscountFactorParamNames,[],vfoptionsTemp);
catch ME
    refused=contains(ME.message,'must be elementwise');
end
fprintf('Refusal: w not elementwise, this should be one: %i \n',refused)

% Two endogenous states
ReturnFn_2A=@(a1prime,a2prime,a1,a2,z,r,w,kappa_j,sigma,agej,Jr,pension,phi1,phi2) ReturnFn_nod_z_noe_nosemiz_with2A(a1prime,a2prime,a1,a2,z,r,w,kappa_j,sigma,agej,Jr,pension,phi1,phi2);
Params2A=Params;
Params2A.phi1=3;
Params2A.phi2=0.1;
refused=0;
try
    ValueFnIter_Case1_FHorz(0,[n_a,4],n_z,N_j,[],[a_grid;0;1;2;3],z_grid,pi_z,ReturnFn_2A,Params2A,DiscountFactorParamNames,[],vfoptionsR);
catch ME
    refused=contains(ME.message,'RankDependentEUtility is not yet implemented for more than one endogenous state');
end
fprintf('Refusal: two endogenous states, this should be one: %i \n',refused)

% Semi-exogenous states
vfoptionsTemp=vfoptionsR;
vfoptionsTemp.n_semiz=vfoptionsbaseline.n_semiz;
vfoptionsTemp.semiz_grid=vfoptionsbaseline.semiz_grid;
vfoptionsTemp.SemiExoStateFn=vfoptionsbaseline.SemiExoStateFn;
ReturnFn_semiz=@(d2,aprime,a,semiz,z,r,w,kappa_j,sigma,agej,Jr,pension,uempbenefit,searcheffortcost) ReturnFn_nod1_z_noe_semiz(d2,aprime,a,semiz,z,r,w,kappa_j,sigma,agej,Jr,pension,uempbenefit,searcheffortcost);
refused=0;
try
    ValueFnIter_Case1_FHorz(n_d2_semiz,n_a,n_z,N_j,d2_grid_semiz,a_grid,z_grid,pi_z,ReturnFn_semiz,Params,DiscountFactorParamNames,[],vfoptionsTemp);
catch ME
    refused=contains(ME.message,'RankDependentEUtility is not implemented for semi-exogenous states');
end
fprintf('Refusal: semi-exogenous states, this should be one: %i \n',refused)

% Infinite horizon (not implemented, so not a recognized exoticpreferences there)
refused=0;
try
    ValueFnIter_InfHorz(0,n_a,n_z,[],a_grid,z_grid,pi_z,@(aprime,a,z,r,w,sigma) ((w*z+(1+r)*a-aprime)>0)*((w*z+(1+r)*a-aprime)^(1-sigma))/(1-sigma),Params,DiscountFactorParamNames,[],vfoptionsR);
catch ME
    refused=contains(ME.message,'is not a recognized option');
end
fprintf('Refusal: infinite horizon, this should be one: %i \n',refused)

% ValueFnFromPolicy without probweightingFn
vfoptionsTemp=vfoptionsR;
[~,Policy_RD]=ValueFnIter_Case1_FHorz(0,n_a,n_z,N_j,[],a_grid,z_grid,pi_z,ReturnFn_z,Params,DiscountFactorParamNames,[],vfoptionsTemp);
vfoptionsTemp=rmfield(vfoptionsTemp,'probweightingFn');
refused=0;
try
    ValueFnFromPolicy_FHorz(Policy_RD,0,n_a,n_z,N_j,[],a_grid,z_grid,pi_z,ReturnFn_z,Params,DiscountFactorParamNames,vfoptionsTemp);
catch ME
    refused=contains(ME.message,'you must declare the probability weighting function vfoptions.probweightingFn');
end
fprintf('Refusal: ValueFnFromPolicy missing probweightingFn, this should be one: %i \n',refused)

%%
output=struct(); % Not currently used for anything. Maybe will do so later.

end

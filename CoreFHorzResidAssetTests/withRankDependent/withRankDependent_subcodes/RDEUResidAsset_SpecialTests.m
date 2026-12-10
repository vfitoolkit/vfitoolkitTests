function output=RDEUResidAsset_SpecialTests(n_a,n_z,N_j,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,vfoptionsbaseline,n_d_semiz,d_grid_semiz)
% RankDependentEUtility with a residual asset: the residual-asset specific checks.
% (1) Frozen residual asset vs plain RankDependentEUtility (a cross-family check, all four methods).
% (2) The order of interpolation and ranking: a hand-written loop computes the exact model (interpolate
%     next period V onto rprime for each zprime, THEN rank and weight) and must match the toolkit; the same
%     loop also computes the approximation (rank and weight at the r grid points, then interpolate), which
%     must differ, so the check discriminates between the two.
% (3) A -Inf next-period state with zero probability does not matter; with positive probability it gives -Inf.
% (4) Refusals, as a set.

w_TK=vfoptionsbaseline.probweightingFn; % Tversky-Kahneman (1992): (p,pw_gamma)
methodnames={'plain','DC','GI','DC+GI'};

n_a1=n_a(1);
n_r=n_a(end);
a1_grid=a_grid(1:n_a1);
r_grid=a_grid(n_a1+1:end);

%% (1) Frozen residual asset vs plain RankDependentEUtility
% rprimeFn is pinned to 0 (=r_grid(1)) and the ReturnFn ignores the residual asset, so the model is plain
% RankDependentEUtility carrying a dead dimension (as in ResidAsset cross-test 5).
ReturnFn_plain=@(a1prime,a1,z,r,w,kappa_j,sigma,agej,Jr,pension) ReturnFn_plain_nod1_z_noe_nosemiz(a1prime,a1,z,r,w,kappa_j,sigma,agej,Jr,pension);
ReturnFn_resid=@(a1prime,a1,clag,z,r,w,kappa_j,sigma,agej,Jr,pension) ReturnFn_plain_nod1_z_noe_nosemiz(a1prime,a1,z,r,w,kappa_j,sigma,agej,Jr,pension);
rprimeFn_frozen=@(a1prime,a1,z) 0*a1prime;
for method_c=1:4
    vfoptions_plain=struct();
    vfoptions_plain.exoticpreferences='RankDependentEUtility';
    vfoptions_plain.probweightingFn=w_TK;
    vfoptions_plain.divideandconquer=(method_c==2 || method_c==4);
    vfoptions_plain.gridinterplayer=(method_c==3 || method_c==4);
    vfoptions_plain.ngridinterp=5;
    vfoptions_resid=vfoptions_plain;
    vfoptions_resid.residualasset=1;
    vfoptions_resid.rprimeFn=rprimeFn_frozen;
    [V1,Policy1]=ValueFnIter_Case1_FHorz(0,n_a1,n_z,N_j,[],a1_grid,z_grid,pi_z,ReturnFn_plain,Params,DiscountFactorParamNames,[],vfoptions_plain);
    [V2,Policy2]=ValueFnIter_Case1_FHorz(0,n_a,n_z,N_j,[],a_grid,z_grid,pi_z,ReturnFn_resid,Params,DiscountFactorParamNames,[],vfoptions_resid);
    temp=V2(:,1,:,:)-V2(:,end,:,:);
    fprintf('Frozen residual asset is inert (%s), this should be zero: %.3e \n',methodnames{method_c},max(abs(temp(:))))
    V2slice=reshape(V2(:,1,:,:),size(V1));
    fprintf('Plain RankDependentEUtility vs frozen residual asset (%s), V, this should be zero: %.3e \n',methodnames{method_c},max(abs(V1(:)-V2slice(:))))
    Policy2slice=reshape(Policy2(:,:,1,:,:),size(Policy1)); % all Policy channels (a1prime, and with GI the L2 index and L2flag)
    fprintf('Plain RankDependentEUtility vs frozen residual asset (%s), Policy, this should be zero: %.3e \n',methodnames{method_c},max(abs(Policy1(:)-Policy2slice(:))))
end
clear V1 V2 Policy1 Policy2 V2slice Policy2slice

%% (2) The order of interpolation and ranking, against a hand-written loop
% One period (N_j=1) with a given V_Jplus1, a small grid, three z points. V_Jplus1 is built so that the
% ranking of the zprime outcomes flips between every pair of adjacent r grid points, so ranking at the r grid points and then
% interpolating (the approximation) is not the same as interpolating and then ranking (the model).
jj=5; % a working age
Params1=Params;
fnames=fieldnames(Params);
for ff=1:length(fnames)
    if numel(Params.(fnames{ff}))==N_j
        Params1.(fnames{ff})=Params.(fnames{ff})(jj);
    end
end
n_a1s=8;
a1_grids=5*linspace(0,1,n_a1s)'.^3;
n_zs=3;
z_grids=[0.5;1;1.5];
pi_zs=[0.5,0.3,0.2; 0.25,0.5,0.25; 0.1,0.3,0.6];
% The ranking of zprime flips between EVERY pair of adjacent r grid points ((-1)^kk). Within one ranking RDEU is linear in
% the outcomes, so if the two endpoints of an r interval rank zprime the same way, interpolate-then-rank and
% rank-then-interpolate agree exactly; they only differ where the ranking changes inside the interval. (The first
% version flipped once, exactly AT a grid point, and the two agreed to 2e-16.)
Vnext=zeros(n_a1s,n_r,n_zs);
for ip=1:n_a1s
    for kk=1:n_r
        for zz=1:n_zs
            Vnext(ip,kk,zz)=log(1+a1_grids(ip))+0.5*(zz-2)*(-1)^kk;
        end
    end
end
ReturnFn_s=@(a1prime,a1,clag,z,r,w,kappa_j,sigma,agej,Jr,pension,habit) ReturnFn_nod1_z_noe_nosemiz(a1prime,a1,clag,z,r,w,kappa_j,sigma,agej,Jr,pension,habit);
rprimeFn_s=@(a1prime,a1,z,r,w,kappa_j,agej,Jr,pension,uempbenefit) rprimeFn_CoreTestResidAsset(1,a1prime,a1,1,z,1,r,w,kappa_j,agej,Jr,pension,uempbenefit);
vfoptions_s=struct();
vfoptions_s.residualasset=1;
vfoptions_s.rprimeFn=rprimeFn_s;
vfoptions_s.exoticpreferences='RankDependentEUtility';
vfoptions_s.probweightingFn=w_TK;
vfoptions_s.V_Jplus1=Vnext;
[V_toolkit,~]=ValueFnIter_Case1_FHorz(0,[n_a1s,n_r],n_zs,1,[],[a1_grids;r_grid],z_grids,pi_zs,ReturnFn_s,Params1,DiscountFactorParamNames,[],vfoptions_s);
V_toolkit=gather(V_toolkit);

beta=prod(cellfun(@(nm) Params1.(nm), DiscountFactorParamNames));
w=@(p) w_TK(p,Params1.pw_gamma);
P=Params1;
V_A=-Inf(n_a1s,n_r,n_zs); % the model: interpolate, then rank
V_B=-Inf(n_a1s,n_r,n_zs); % the approximation: rank at the r grid points, then interpolate
% the approximation's weighted EV at each grid point (aprime, r grid point, z)
EVgrid=zeros(n_a1s,n_r,n_zs);
for ip=1:n_a1s
    for kk=1:n_r
        for zc=1:n_zs
            % rank the zprime outcomes best to worst, weight by w(P_i)-w(P_{i-1}) of the decumulative probability
            Uo=squeeze(Vnext(ip,kk,:))';
            [Us,ord]=sort(Uo,'descend');
            ps=pi_zs(zc,ord);
            Pd=min(cumsum(ps),1);
            Pd(cumsum(ps,'reverse')==ps)=1; % the last outcome with positive probability is exactly one
            Wd=w(Pd);
            EVgrid(ip,kk,zc)=sum([Wd(1),diff(Wd)].*Us);
        end
    end
end
for ia=1:n_a1s
    for kk=1:n_r
        for zc=1:n_zs
            for ip=1:n_a1s
                F=ReturnFn_nod1_z_noe_nosemiz(a1_grids(ip),a1_grids(ia),r_grid(kk),z_grids(zc),P.r,P.w,P.kappa_j,P.sigma,P.agej,P.Jr,P.pension,P.habit);
                if F==-Inf
                    continue
                end
                rp=rprimeFn_CoreTestResidAsset(1,a1_grids(ip),a1_grids(ia),1,z_grids(zc),1,P.r,P.w,P.kappa_j,P.agej,P.Jr,P.pension,P.uempbenefit);
                % lower r grid point and its probability, exactly as CreateResidualAssetFnMatrix_Case1
                uu=find(r_grid>=rp,1,'first');
                if isempty(uu)
                    uu=n_r;
                end
                rl=max(uu-1,1);
                plow=1-(rp-r_grid(rl))/(r_grid(rl+1)-r_grid(rl));
                if rp>=r_grid(end)
                    plow=0;
                end
                if rp<=r_grid(1)
                    plow=1;
                end
                U=plow*squeeze(Vnext(ip,rl,:))'+(1-plow)*squeeze(Vnext(ip,rl+1,:))';
                % rank the interpolated zprime outcomes best to worst, weight by w(P_i)-w(P_{i-1})
                [Us,ord]=sort(U,'descend');
                ps=pi_zs(zc,ord);
                Pd=min(cumsum(ps),1);
                Pd(cumsum(ps,'reverse')==ps)=1; % the last outcome with positive probability is exactly one
                Wd=w(Pd);
                EV_A=sum([Wd(1),diff(Wd)].*Us);
                EV_B=plow*EVgrid(ip,rl,zc)+(1-plow)*EVgrid(ip,rl+1,zc);
                V_A(ia,kk,zc)=max(V_A(ia,kk,zc),F+beta*EV_A);
                V_B(ia,kk,zc)=max(V_B(ia,kk,zc),F+beta*EV_B);
            end
        end
    end
end
finitemask=isfinite(V_A) & isfinite(V_toolkit);
fprintf('Interpolate-then-rank: toolkit vs hand-written loop, V on finite entries, this should be zero: %.3e \n',max(abs(V_A(finitemask)-V_toolkit(finitemask))))
fprintf('Interpolate-then-rank: toolkit vs hand-written loop, number of entries where only one V is -Inf, this should be zero: %i \n',nnz(isinf(V_A)~=isinf(V_toolkit)))
finitemask=isfinite(V_A) & isfinite(V_B);
fprintf('Interpolate-then-rank vs rank-then-interpolate (by hand), this should be WELL ABOVE zero: %.3e \n',max(abs(V_A(finitemask)-V_B(finitemask))))

%% (3) -Inf next-period states, with zero and with positive probability
% z'=3 is -Inf for every (aprime,rprime). From z=1 it has zero probability, so V(:,:,1) must not change when
% those -Inf are replaced by a finite number; from z=2,3 it has positive probability, so V must be -Inf.
pi_zinf=[0.6,0.4,0; 0.25,0.5,0.25; 0.1,0.3,0.6];
Vnext_inf=Vnext;
Vnext_inf(:,:,3)=-Inf;
vfoptions_inf=vfoptions_s;
vfoptions_inf.V_Jplus1=Vnext_inf;
[V_inf,~]=ValueFnIter_Case1_FHorz(0,[n_a1s,n_r],n_zs,1,[],[a1_grids;r_grid],z_grids,pi_zinf,ReturnFn_s,Params1,DiscountFactorParamNames,[],vfoptions_inf);
vfoptions_fin=vfoptions_s;
vfoptions_fin.V_Jplus1=Vnext; % finite everywhere
[V_fin,~]=ValueFnIter_Case1_FHorz(0,[n_a1s,n_r],n_zs,1,[],[a1_grids;r_grid],z_grids,pi_zinf,ReturnFn_s,Params1,DiscountFactorParamNames,[],vfoptions_fin);
V_inf=gather(V_inf); V_fin=gather(V_fin);
temp1=V_inf(:,:,1); temp2=V_fin(:,:,1);
finitemask=isfinite(temp1) & isfinite(temp2);
fprintf('Zero-probability -Inf next state does not matter, V on finite entries, this should be zero: %.3e \n',max(abs(temp1(finitemask)-temp2(finitemask))))
fprintf('Zero-probability -Inf next state does not matter, number of entries where only one V is -Inf, this should be zero: %i \n',nnz(isinf(temp1)~=isinf(temp2)))
temp=V_inf(:,:,2:3);
fprintf('Positive-probability -Inf next state gives -Inf everywhere, this should be one: %i \n',all(temp(:)==-Inf))

%% (4) Refusals, as a set: each must error, with its own message
ReturnFn_z=@(a1prime,a1,clag,z,r,w,kappa_j,sigma,agej,Jr,pension,habit) ReturnFn_nod1_z_noe_nosemiz(a1prime,a1,clag,z,r,w,kappa_j,sigma,agej,Jr,pension,habit);
ReturnFn_noz=@(a1prime,a1,clag,r,w,kappa_j,sigma,agej,Jr,pension,habit) ReturnFn_nod1_noz_noe_nosemiz(a1prime,a1,clag,r,w,kappa_j,sigma,agej,Jr,pension,habit);
vfoptions_r=struct();
vfoptions_r.residualasset=1;
vfoptions_r.exoticpreferences='RankDependentEUtility';
vfoptions_r.probweightingFn=w_TK;

% no shocks
vfoptions_x=vfoptions_r;
vfoptions_x.rprimeFn=@(a1prime,a1,r,w,kappa_j,agej,Jr,pension,uempbenefit) rprimeFn_CoreTestResidAsset(1,a1prime,a1,1,1,1,r,w,kappa_j,agej,Jr,pension,uempbenefit);
refused=0;
try
    ValueFnIter_Case1_FHorz(0,n_a,0,N_j,[],a_grid,[],[],ReturnFn_noz,Params,DiscountFactorParamNames,[],vfoptions_x);
catch ME
    refused=contains(ME.message,'Cannot use RankDependentEUtility without any shocks');
end
fprintf('Refusal: residual asset with no shocks, this should be one: %i \n',refused)

% semiz
vfoptions_x=vfoptions_r;
vfoptions_x.n_semiz=vfoptionsbaseline.n_semiz;
vfoptions_x.semiz_grid=vfoptionsbaseline.semiz_grid;
vfoptions_x.SemiExoStateFn=vfoptionsbaseline.SemiExoStateFn;
vfoptions_x.rprimeFn=@(dsemiz,a1prime,a1,semiz,z,r,w,kappa_j,agej,Jr,pension,uempbenefit) rprimeFn_CoreTestResidAsset(1,a1prime,a1,semiz,z,1,r,w,kappa_j,agej,Jr,pension,uempbenefit);
ReturnFn_semiz=@(dsemiz,a1prime,a1,clag,semiz,z,r,w,kappa_j,sigma,agej,Jr,pension,habit,uempbenefit,searcheffortcost) ReturnFn_nod1_z_noe_semiz(dsemiz,a1prime,a1,clag,semiz,z,r,w,kappa_j,sigma,agej,Jr,pension,habit,uempbenefit,searcheffortcost);
refused=0;
try
    ValueFnIter_Case1_FHorz(n_d_semiz,n_a,n_z,N_j,d_grid_semiz,a_grid,z_grid,pi_z,ReturnFn_semiz,Params,DiscountFactorParamNames,[],vfoptions_x);
catch ME
    refused=contains(ME.message,'RankDependentEUtility is not implemented for semi-exogenous states');
end
fprintf('Refusal: residual asset with semiz, this should be one: %i \n',refused)

% two standard endogenous states (as well as the residual asset)
vfoptions_x=vfoptions_r;
vfoptions_x.rprimeFn=@(a1prime,a2prime,a1,a2,z,r,w,kappa_j,agej,Jr,pension,uempbenefit) rprimeFn_CoreTestResidAsset(1,a1prime,a1,1,z,1,r,w,kappa_j,agej,Jr,pension,uempbenefit);
ReturnFn_2a=@(a1prime,a2prime,a1,a2,clag,z,r,w,kappa_j,sigma,agej,Jr,pension,habit) ReturnFn_nod1_z_noe_nosemiz(a1prime,a1,clag,z,r,w,kappa_j,sigma,agej,Jr,pension,habit);
refused=0;
try
    ValueFnIter_Case1_FHorz(0,[n_a1,3,n_r],n_z,N_j,[],[a1_grid;linspace(0,1,3)';r_grid],z_grid,pi_z,ReturnFn_2a,Params,DiscountFactorParamNames,[],vfoptions_x);
catch ME
    refused=contains(ME.message,'RankDependentEUtility with a residual asset is not yet implemented for more than one standard endogenous state');
end
fprintf('Refusal: residual asset with two standard endogenous states, this should be one: %i \n',refused)

% the weighting function checks still fire with a residual asset
vfoptions_x=vfoptions_r;
vfoptions_x.rprimeFn=@(a1prime,a1,z,r,w,kappa_j,agej,Jr,pension,uempbenefit) rprimeFn_CoreTestResidAsset(1,a1prime,a1,1,z,1,r,w,kappa_j,agej,Jr,pension,uempbenefit);
vfoptions_x.probweightingFn=@(p) 0.9*p;
refused=0;
try
    ValueFnIter_Case1_FHorz(0,n_a,n_z,N_j,[],a_grid,z_grid,pi_z,ReturnFn_z,Params,DiscountFactorParamNames,[],vfoptions_x);
catch ME
    refused=contains(ME.message,'must satisfy w(1)=1');
end
fprintf('Refusal: residual asset with w(1) not one, this should be one: %i \n',refused)
vfoptions_x.probweightingFn=@(p) p-0.5*sin(2*pi*p);
refused=0;
try
    ValueFnIter_Case1_FHorz(0,n_a,n_z,N_j,[],a_grid,z_grid,pi_z,ReturnFn_z,Params,DiscountFactorParamNames,[],vfoptions_x);
catch ME
    refused=contains(ME.message,'must be nondecreasing');
end
fprintf('Refusal: residual asset with decreasing w, this should be one: %i \n',refused)

%%
output=struct(); % Not currently used for anything. Maybe will do so later.

end

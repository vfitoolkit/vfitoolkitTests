function output=CoreStationaryGE_pgrid(jequaloneDist,AgeWeightParamNames,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,GEPriceParamNames,heteroagentoptions,simoptions,vfoptions)
% The price-grid path of the stationary GE commands (n_p and heteroagentoptions.p_grid): instead of
% solving, evaluate the general eqm conditions at every point of a grid of prices and return the point
% where they are closest to zero, with its index. Until 2026-12-08 every dispatcher picked the grid
% point with the LARGEST sum of squared conditions (max instead of min), so it returned the worst
% point. Nothing in the bank used n_p before this part.
%
% Five families, the same check in each: a 3-point grid over r (0.03, 0.04, 0.05), with Tr and tau_c
% held at their initial guesses. The sum of squared conditions at each point is computed separately
% with heteroagentoptions.maxiter=0, and the returned index must be the smallest of them. A second line
% checks the three sums are not all equal, which would make the first check vacuous.
% Families: InfHorz, FHorz, InfHorz PType, FHorz PType, MixHorz PType. The models are those of
% doPart(2), (4), (6), (8) and (21). Each costs 6 model solves, no GE loop.
%
% GE prices: r (capital market), Tr (gov budget), tau_c (consumption-tax budget).

n_p=[3,1,1];
rgrid=[0.03;0.04;0.05];
p_grid=[rgrid; Params.Tr; Params.tau_c]; % stacked: n_p(1) points for r, then one each for Tr and tau_c

heteroagentoptionsP=heteroagentoptions;
heteroagentoptionsP.p_grid=p_grid;
heteroagentoptions0=heteroagentoptions; % just evaluate the GE conditions at the prices in Params
heteroagentoptions0.fminalgo=1;
heteroagentoptions0.maxiter=0;

GeneralEqmEqns.CapitalMarket=@(r,K,N,alpha,delta,A) r-(alpha*A*(K^(alpha-1))*(N^(1-alpha))-delta);
GeneralEqmEqns.GovBudget=@(tau,r,N,Tr,alpha,delta,A) tau*((1-alpha)*A*((r+delta)/(alpha*A))^(alpha/(alpha-1)))*N-Tr;
GeneralEqmEqns.ConsTax=@(tau_c,C,G) tau_c*C-G;

% Each family's model, as in its own part
ReturnFnI=@(d,aprime,a,z,r,tau,Tr,tau_c,alpha,delta,A,sigma,eta,varphi) ...
    ReturnFn_InfHorz(d,aprime,a,z,r,tau,Tr,tau_c,alpha,delta,A,sigma,eta,varphi);
ReturnFnF=@(d,aprime,a,z,r,tau,Tr,tau_c,kappa_j,alpha,delta,A,sigma,eta,varphi) ...
    ReturnFn_FHorz(d,aprime,a,z,r,tau,Tr,tau_c,kappa_j,alpha,delta,A,sigma,eta,varphi);
FnsToEvaluateI.K=@(d,aprime,a,z) a;
FnsToEvaluateI.N=@(d,aprime,a,z) d*z;
FnsToEvaluateI.C=@(d,aprime,a,z,r,tau,Tr,tau_c,alpha,delta,A) ((1+r)*a+(1-tau)*((1-alpha)*A*((r+delta)/(alpha*A))^(alpha/(alpha-1)))*z*d+Tr-aprime)/(1+tau_c);
FnsToEvaluateF.K=@(d,aprime,a,z) a;
FnsToEvaluateF.N=@(d,aprime,a,z,kappa_j) kappa_j*z*d;
FnsToEvaluateF.C=@(d,aprime,a,z,r,tau,Tr,tau_c,kappa_j,alpha,delta,A) ((1+r)*a+(1-tau)*((1-alpha)*A*((r+delta)/(alpha*A))^(alpha/(alpha-1)))*kappa_j*z*d+Tr-aprime)/(1+tau_c);
vfoptionsF=vfoptions;
vfoptionsF.divideandconquer=1;

% PType setup (for the three PType families)
N_i=2;
ParamsPT=Params;
ParamsPT.sigma=[2.2,1.8];
ParamsPT.ptypemass=[0.5,0.5];
PTypeDistParamNames={'ptypemass'};
% MixHorz setup, as in doPart(21)
Names_iM={'infhorz','fhorz'};
N_jM.infhorz=Inf;
N_jM.fhorz=N_j;
ReturnFnM.infhorz=ReturnFnI;
ReturnFnM.fhorz=ReturnFnF;
FnsToEvaluateM.K=FnsToEvaluateI.K;
FnsToEvaluateM.N.infhorz=FnsToEvaluateI.N;
FnsToEvaluateM.N.fhorz=FnsToEvaluateF.N;
FnsToEvaluateM.C.infhorz=FnsToEvaluateI.C;
FnsToEvaluateM.C.fhorz=FnsToEvaluateF.C;
vfoptionsM=vfoptions;
vfoptionsM.fhorz.divideandconquer=1;

familynames={'InfHorz      ','FHorz        ','InfHorz PType','FHorz PType  ','MixHorz PType'};
sumsq=zeros(5,3);
p_eqm=cell(1,5);
p_eqm_index=zeros(1,5);
for ff=1:5
    % The reference: the sum of squared conditions at each grid point, by maxiter=0
    for kk=1:3
        Paramsk=Params;
        if ff>=3
            Paramsk=ParamsPT;
        end
        Paramsk.r=rgrid(kk);
        if ff==1
            [~,GEc]=HeteroAgentStationaryEqm_InfHorz(n_d, n_a, n_z, 0, pi_z, d_grid, a_grid, z_grid, ReturnFnI, FnsToEvaluateI, GeneralEqmEqns, Paramsk, DiscountFactorParamNames, [], [], [], GEPriceParamNames,heteroagentoptions0, simoptions, vfoptions);
        elseif ff==2
            [~,GEc]=HeteroAgentStationaryEqm_Case1_FHorz(jequaloneDist,AgeWeightParamNames, n_d, n_a, n_z, N_j, 0, pi_z, d_grid, a_grid, z_grid, ReturnFnF, FnsToEvaluateF, GeneralEqmEqns, Paramsk, DiscountFactorParamNames, [], [], [], GEPriceParamNames,heteroagentoptions0, simoptions, vfoptionsF);
        elseif ff==3
            [~,GEc]=HeteroAgentStationaryEqm_InfHorz_PType(n_d, n_a, n_z, N_i, 0, pi_z, d_grid, a_grid, z_grid, ReturnFnI, FnsToEvaluateI, GeneralEqmEqns, Paramsk, DiscountFactorParamNames, PTypeDistParamNames, GEPriceParamNames,heteroagentoptions0, simoptions, vfoptions);
        elseif ff==4
            [~,GEc]=HeteroAgentStationaryEqm_Case1_FHorz_PType(n_d, n_a, n_z, N_j, N_i, 0, pi_z, d_grid, a_grid, z_grid, jequaloneDist, ReturnFnF, FnsToEvaluateF, GeneralEqmEqns, Paramsk, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames,heteroagentoptions0, simoptions, vfoptionsF);
        elseif ff==5
            [~,GEc]=HeteroAgentStationaryEqm_MixHorz_PType(n_d, n_a, n_z, N_jM, Names_iM, 0, pi_z, d_grid, a_grid, z_grid, jequaloneDist, ReturnFnM, FnsToEvaluateM, GeneralEqmEqns, Paramsk, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames,heteroagentoptions0, simoptions, vfoptionsM);
        end
        sumsq(ff,kk)=GEc.CapitalMarket^2+GEc.GovBudget^2+GEc.ConsTax^2;
    end

    % The price-grid path
    ParamsF=Params;
    if ff>=3
        ParamsF=ParamsPT;
    end
    if ff==1
        [p_eqm{ff},p_eqm_index(ff),~]=HeteroAgentStationaryEqm_InfHorz(n_d, n_a, n_z, n_p, pi_z, d_grid, a_grid, z_grid, ReturnFnI, FnsToEvaluateI, GeneralEqmEqns, ParamsF, DiscountFactorParamNames, [], [], [], GEPriceParamNames,heteroagentoptionsP, simoptions, vfoptions);
    elseif ff==2
        [p_eqm{ff},p_eqm_index(ff),~]=HeteroAgentStationaryEqm_Case1_FHorz(jequaloneDist,AgeWeightParamNames, n_d, n_a, n_z, N_j, n_p, pi_z, d_grid, a_grid, z_grid, ReturnFnF, FnsToEvaluateF, GeneralEqmEqns, ParamsF, DiscountFactorParamNames, [], [], [], GEPriceParamNames,heteroagentoptionsP, simoptions, vfoptionsF);
    elseif ff==3
        [p_eqm{ff},p_eqm_index(ff),~]=HeteroAgentStationaryEqm_InfHorz_PType(n_d, n_a, n_z, N_i, n_p, pi_z, d_grid, a_grid, z_grid, ReturnFnI, FnsToEvaluateI, GeneralEqmEqns, ParamsF, DiscountFactorParamNames, PTypeDistParamNames, GEPriceParamNames,heteroagentoptionsP, simoptions, vfoptions);
    elseif ff==4
        [p_eqm{ff},p_eqm_index(ff),~]=HeteroAgentStationaryEqm_Case1_FHorz_PType(n_d, n_a, n_z, N_j, N_i, n_p, pi_z, d_grid, a_grid, z_grid, jequaloneDist, ReturnFnF, FnsToEvaluateF, GeneralEqmEqns, ParamsF, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames,heteroagentoptionsP, simoptions, vfoptionsF);
    elseif ff==5
        [p_eqm{ff},p_eqm_index(ff),~]=HeteroAgentStationaryEqm_MixHorz_PType(n_d, n_a, n_z, N_jM, Names_iM, n_p, pi_z, d_grid, a_grid, z_grid, jequaloneDist, ReturnFnM, FnsToEvaluateM, GeneralEqmEqns, ParamsF, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames,heteroagentoptionsP, simoptions, vfoptionsM);
    end
end

%% Compare
fprintf('\n=== Price grid (n_p, heteroagentoptions.p_grid): the grid point returned is where the GE conditions are smallest ===\n')
for ff=1:5
    [~,kmin]=min(sumsq(ff,:));
    fprintf('%s sum of squared GE conditions at r=(0.03, 0.04, 0.05): (%.4e, %.4e, %.4e), returned index %i, r=%.4f \n',familynames{ff},sumsq(ff,1),sumsq(ff,2),sumsq(ff,3),p_eqm_index(ff),gather(p_eqm{ff}.r))
    fprintf('%s returned grid point vs the point with the smallest GE conditions, this should be zero: %i \n',familynames{ff},abs(p_eqm_index(ff)-kmin))
    fprintf('%s returned r vs the r of that grid point, this should be zero: %.3e \n',familynames{ff},abs(gather(p_eqm{ff}.r)-rgrid(kmin)))
    fprintf('%s largest minus smallest of the three sums (so the check above is not vacuous), this should NOT be zero: %.3e \n',familynames{ff},max(sumsq(ff,:))-min(sumsq(ff,:)))
end

output.sumsq=sumsq;
output.p_eqm=p_eqm;
output.p_eqm_index=p_eqm_index;

end

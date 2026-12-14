function output=CoreStationaryGE_MixHorz_PType_GEptype(jequaloneDist,AgeWeightParamNames,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,GEPriceParamNames,heteroagentoptions,simoptions,vfoptions)
% MixHorz stationary GE (one infinite-horizon and one finite-horizon permanent type, the economy of
% CoreStationaryGE_MixHorz_PType_fminalgo) with general eqm conditions that hold CONDITIONAL ON THE
% PERMANENT TYPE (heteroagentoptions.GEptype). This is the first run of
% HeteroAgentStationaryEqm_MixHorz_PType_GEptype_subfn, which was built test-first on 2026-09-23.
%
% As in the FHorz and InfHorz GEptype parts: Tr is handed in as a struct with one field per type,
% which makes it a per-type price, and GovBudget is named in heteroagentoptions.GEptype, which makes
% it a per-type condition (tau*w*N_i=Tr_i). The GE eqn text does not change.
%
% The FHorz/InfHorz G2 (identical types, so the two transfers must coincide) has no counterpart here:
% two types with different horizons are never identical. G1 is reworked to fit. The checks:
%   G1  at the initial prices (maxiter=0): the ptype-mass-weighted sum of the two per-type GovBudget
%       conditions must equal the economy-wide GovBudget (with equal starting transfers that is the
%       same arithmetic), the other two conditions must be untouched, and the two per-type conditions
%       must NOT be equal (the two horizons give different labour supply)
%   G3  solved: conditions satisfied, transfers genuinely different, and all three conditions
%       re-derived INDEPENDENTLY at the answer from two non-PType solves, each type with its own Tr
%   G4  GEptype on all three conditions, so the two types are two separate economies: the answer must
%       equal one InfHorz solve (HeteroAgentStationaryEqm_InfHorz) and one FHorz solve
%       (HeteroAgentStationaryEqm_Case1_FHorz), each a non-PType command on its own
%   G5  the tax base as a per-type INTERMEDIATE eqn (heteroagentoptions.intermediateEqnsptype),
%       against the same thing written inline (the G1 run)
%
% GE prices: r (capital market), Tr (gov budget, BY PTYPE here), tau_c (consumption-tax budget).
% w is hardcoded from r via the firm FOC, so it is NOT a GE price.

n_p=0;

% Permanent types: one infinite-horizon, one finite-horizon, differing in sigma as well
Names_i={'infhorz','fhorz'};
N_jmix.infhorz=Inf;
N_jmix.fhorz=N_j;
sigmabyptype=[2.2,1.8];
Params.sigma=sigmabyptype;    % differs by permanent type
Params.ptypemass=[0.5,0.5];   % mass of each permanent type
PTypeDistParamNames={'ptypemass'};

% Divide-and-conquer for the finite-horizon type only, as in the rest of the bank
vfoptionsmix=vfoptions;
vfoptionsmix.fhorz.divideandconquer=1;
vfoptionsF=vfoptions; % for the non-PType finite-horizon solves
vfoptionsF.divideandconquer=1;

ReturnFn.infhorz=@(d,aprime,a,z,r,tau,Tr,tau_c,alpha,delta,A,sigma,eta,varphi) ...
    ReturnFn_InfHorz(d,aprime,a,z,r,tau,Tr,tau_c,alpha,delta,A,sigma,eta,varphi);
ReturnFn.fhorz=@(d,aprime,a,z,r,tau,Tr,tau_c,kappa_j,alpha,delta,A,sigma,eta,varphi) ...
    ReturnFn_FHorz(d,aprime,a,z,r,tau,Tr,tau_c,kappa_j,alpha,delta,A,sigma,eta,varphi);

FnsToEvaluate.K=@(d,aprime,a,z) a;
FnsToEvaluate.N.infhorz=@(d,aprime,a,z) d*z;
FnsToEvaluate.N.fhorz=@(d,aprime,a,z,kappa_j) kappa_j*z*d;
FnsToEvaluate.C.infhorz=@(d,aprime,a,z,r,tau,Tr,tau_c,alpha,delta,A) ((1+r)*a+(1-tau)*((1-alpha)*A*((r+delta)/(alpha*A))^(alpha/(alpha-1)))*z*d+Tr-aprime)/(1+tau_c);
FnsToEvaluate.C.fhorz=@(d,aprime,a,z,r,tau,Tr,tau_c,kappa_j,alpha,delta,A) ((1+r)*a+(1-tau)*((1-alpha)*A*((r+delta)/(alpha*A))^(alpha/(alpha-1)))*kappa_j*z*d+Tr-aprime)/(1+tau_c);
% The same, one type at a time, for the non-PType commands
FnsToEvaluateI.K=FnsToEvaluate.K;
FnsToEvaluateI.N=FnsToEvaluate.N.infhorz;
FnsToEvaluateI.C=FnsToEvaluate.C.infhorz;
FnsToEvaluateF.K=FnsToEvaluate.K;
FnsToEvaluateF.N=FnsToEvaluate.N.fhorz;
FnsToEvaluateF.C=FnsToEvaluate.C.fhorz;

GeneralEqmEqns.CapitalMarket=@(r,K,N,alpha,delta,A) r-(alpha*A*(K^(alpha-1))*(N^(1-alpha))-delta);
GeneralEqmEqns.GovBudget=@(tau,r,N,Tr,alpha,delta,A) tau*((1-alpha)*A*((r+delta)/(alpha*A))^(alpha/(alpha-1)))*N-Tr;
GeneralEqmEqns.ConsTax=@(tau_c,C,G) tau_c*C-G;

heteroagentoptions0=heteroagentoptions; % just evaluate the GE conditions at the prices in Params
heteroagentoptions0.fminalgo=1;
heteroagentoptions0.maxiter=0;
heteroagentoptionsS=heteroagentoptions; % a real solve
heteroagentoptionsS.fminalgo=1;

% Tr as a per-type price, at the same initial guess for both types
Trbyptype.infhorz=Params.Tr;
Trbyptype.fhorz=Params.Tr;

%% G1: at the initial prices, economy-wide vs by-ptype GovBudget
[~,GEcondnsG1base]=HeteroAgentStationaryEqm_MixHorz_PType(n_d, n_a, n_z, N_jmix, Names_i, n_p, pi_z, d_grid, a_grid, z_grid, jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames,heteroagentoptions0, simoptions, vfoptionsmix);

ParamsG=Params;
ParamsG.Tr=Trbyptype;
heteroagentoptionsG1=heteroagentoptions0;
heteroagentoptionsG1.GEptype={'GovBudget'};
[~,GEcondnsG1]=HeteroAgentStationaryEqm_MixHorz_PType(n_d, n_a, n_z, N_jmix, Names_i, n_p, pi_z, d_grid, a_grid, z_grid, jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqns, ParamsG, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames,heteroagentoptionsG1, simoptions, vfoptionsmix);

%% G3: solved, GovBudget by ptype, so the two transfers differ
heteroagentoptionsG3=heteroagentoptionsS;
heteroagentoptionsG3.GEptype={'GovBudget'};
[p_eqmG3,GEcondnsG3]=HeteroAgentStationaryEqm_MixHorz_PType(n_d, n_a, n_z, N_jmix, Names_i, n_p, pi_z, d_grid, a_grid, z_grid, jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqns, ParamsG, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames,heteroagentoptionsG3, simoptions, vfoptionsmix);

% Independent verification: each type solved by the NON-PType commands at the returned prices, with
% its own scalar sigma and its own Tr, then all three conditions written out by hand
ParamsG3inf=Params; ParamsG3inf=rmfield(ParamsG3inf,'ptypemass');
ParamsG3inf.sigma=sigmabyptype(1);
ParamsG3inf.r=p_eqmG3.r; ParamsG3inf.tau_c=p_eqmG3.tau_c; ParamsG3inf.Tr=p_eqmG3.Tr.infhorz;
ParamsG3fin=Params; ParamsG3fin=rmfield(ParamsG3fin,'ptypemass');
ParamsG3fin.sigma=sigmabyptype(2);
ParamsG3fin.r=p_eqmG3.r; ParamsG3fin.tau_c=p_eqmG3.tau_c; ParamsG3fin.Tr=p_eqmG3.Tr.fhorz;
[~,PolicyG3inf]=ValueFnIter_InfHorz(n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z,ReturnFn.infhorz,ParamsG3inf,DiscountFactorParamNames,[],vfoptions);
StationaryDistG3inf=StationaryDist_InfHorz(PolicyG3inf,n_d,n_a,n_z,pi_z,simoptions,ParamsG3inf,[]);
AggVarsG3inf=EvalFnOnAgentDist_AggVars_InfHorz(StationaryDistG3inf,PolicyG3inf,FnsToEvaluateI,ParamsG3inf,[],n_d,n_a,n_z,d_grid,a_grid,z_grid,simoptions);
[~,PolicyG3fin]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn.fhorz,ParamsG3fin,DiscountFactorParamNames,[],vfoptionsF);
StationaryDistG3fin=StationaryDist_FHorz_Case1(jequaloneDist,AgeWeightParamNames,PolicyG3fin,n_d,n_a,n_z,N_j,pi_z,ParamsG3fin,simoptions);
AggVarsG3fin=EvalFnOnAgentDist_AggVars_FHorz_Case1(StationaryDistG3fin,PolicyG3fin,FnsToEvaluateF,ParamsG3fin,[],n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,simoptions);
wG3=(1-Params.alpha)*Params.A*((p_eqmG3.r+Params.delta)/(Params.alpha*Params.A))^(Params.alpha/(Params.alpha-1));
KG3=Params.ptypemass(1)*AggVarsG3inf.K.Mean+Params.ptypemass(2)*AggVarsG3fin.K.Mean;
NG3=Params.ptypemass(1)*AggVarsG3inf.N.Mean+Params.ptypemass(2)*AggVarsG3fin.N.Mean;
CG3=Params.ptypemass(1)*AggVarsG3inf.C.Mean+Params.ptypemass(2)*AggVarsG3fin.C.Mean;
GEcondnsG3rebuilt=[p_eqmG3.r-(Params.alpha*Params.A*(KG3^(Params.alpha-1))*(NG3^(1-Params.alpha))-Params.delta), ...
                   Params.tau*wG3*AggVarsG3inf.N.Mean-p_eqmG3.Tr.infhorz, ...
                   Params.tau*wG3*AggVarsG3fin.N.Mean-p_eqmG3.Tr.fhorz, ...
                   p_eqmG3.tau_c*CG3-Params.G];

%% G4: GEptype on all three conditions, so the two types are two separate economies
% The reference: two independent one-type solves, by the non-PType commands of each horizon
ParamsSoloInf=Params; ParamsSoloInf=rmfield(ParamsSoloInf,'ptypemass');
ParamsSoloInf.sigma=sigmabyptype(1);
[p_eqmsoloinf,~]=HeteroAgentStationaryEqm_InfHorz(n_d, n_a, n_z, n_p, pi_z, d_grid, a_grid, z_grid, ReturnFn.infhorz, FnsToEvaluateI, GeneralEqmEqns, ParamsSoloInf, DiscountFactorParamNames, [], [], [], GEPriceParamNames,heteroagentoptionsS, simoptions, vfoptions);
ParamsSoloFin=Params; ParamsSoloFin=rmfield(ParamsSoloFin,'ptypemass');
ParamsSoloFin.sigma=sigmabyptype(2);
[p_eqmsolofin,~]=HeteroAgentStationaryEqm_Case1_FHorz(jequaloneDist,AgeWeightParamNames, n_d, n_a, n_z, N_j, n_p, pi_z, d_grid, a_grid, z_grid, ReturnFn.fhorz, FnsToEvaluateF, GeneralEqmEqns, ParamsSoloFin, DiscountFactorParamNames, [], [], [], GEPriceParamNames,heteroagentoptionsS, simoptions, vfoptionsF);

% Now the by-ptype solve, started from those answers: six unknowns, and what is tested is that this
% IS the fixed point. Built in temporaries and assigned whole (Params.r etc. are doubles here).
rG4.infhorz=p_eqmsoloinf.r;         rG4.fhorz=p_eqmsolofin.r;
TrG4.infhorz=p_eqmsoloinf.Tr;       TrG4.fhorz=p_eqmsolofin.Tr;
tau_cG4.infhorz=p_eqmsoloinf.tau_c; tau_cG4.fhorz=p_eqmsolofin.tau_c;
ParamsG4=Params;
ParamsG4.r=rG4;
ParamsG4.Tr=TrG4;
ParamsG4.tau_c=tau_cG4;
heteroagentoptionsG4=heteroagentoptionsS;
heteroagentoptionsG4.GEptype={'CapitalMarket','GovBudget','ConsTax'};
[p_eqmG4,GEcondnsG4]=HeteroAgentStationaryEqm_MixHorz_PType(n_d, n_a, n_z, N_jmix, Names_i, n_p, pi_z, d_grid, a_grid, z_grid, jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqns, ParamsG4, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames,heteroagentoptionsG4, simoptions, vfoptionsmix);

%% G5: the per-type tax base as a per-type intermediate eqn, against G1 (the same thing inline)
GeneralEqmEqnsG5=GeneralEqmEqns;
GeneralEqmEqnsG5.GovBudget=@(taxbase,Tr) taxbase-Tr;
heteroagentoptionsG5=heteroagentoptionsG1; % maxiter=0, GEptype on GovBudget
heteroagentoptionsG5.intermediateEqns.taxbase=@(tau,r,N,alpha,delta,A) tau*((1-alpha)*A*((r+delta)/(alpha*A))^(alpha/(alpha-1)))*N;
heteroagentoptionsG5.intermediateEqnsptype={'taxbase'};
[~,GEcondnsG5]=HeteroAgentStationaryEqm_MixHorz_PType(n_d, n_a, n_z, N_jmix, Names_i, n_p, pi_z, d_grid, a_grid, z_grid, jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqnsG5, ParamsG, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames,heteroagentoptionsG5, simoptions, vfoptionsmix);

%% H1: price history with a condition that depends on ptype
% Until 2026-12-08 the history had one row per GE eqn, while a GEptype eqn writes N_i rows, so this errored.
% Stopped at maxiter=20 (it only has to record, not converge; the not-converged warning is expected).
heteroagentoptionsH1=heteroagentoptionsG3;
heteroagentoptionsH1.pricehistory=1;
heteroagentoptionsH1.maxiter=20;
[~,~,PriceHistoryH1]=HeteroAgentStationaryEqm_MixHorz_PType(n_d, n_a, n_z, N_jmix, Names_i, n_p, pi_z, d_grid, a_grid, z_grid, jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqns, ParamsG, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames,heteroagentoptionsH1, simoptions, vfoptionsmix);

%% R1-R5: refusals in the dispatcher (all at maxiter=0, so each errors before any solve)
% R1 a per-type price with a non-scalar field; R2 a numeric price whose length is neither 1 nor N_i;
% R3 a per-type price with no GEptype eqn to pin it down (it used to reach the economy-wide subfn and be
% indexed as a scalar); R4 GE_by_age (not implemented for MixHorz); R5 PTypeDistParamNames not a cell.
errR=zeros(1,5);
ParamsR1=Params; ParamsR1.Tr=Trbyptype; ParamsR1.Tr.infhorz=[Params.Tr;Params.Tr];
try
    HeteroAgentStationaryEqm_MixHorz_PType(n_d, n_a, n_z, N_jmix, Names_i, n_p, pi_z, d_grid, a_grid, z_grid, jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqns, ParamsR1, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames,heteroagentoptionsG1, simoptions, vfoptionsmix);
catch ME
    errR(1)=contains(ME.message,'so each of its fields must be a scalar');
end
ParamsR2=Params; ParamsR2.Tr=Params.Tr*ones(1,3);
try
    HeteroAgentStationaryEqm_MixHorz_PType(n_d, n_a, n_z, N_jmix, Names_i, n_p, pi_z, d_grid, a_grid, z_grid, jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqns, ParamsR2, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames,heteroagentoptionsG1, simoptions, vfoptionsmix);
catch ME
    errR(2)=contains(ME.message,'a general eqm price must be a scalar, or have one element per permanent type');
end
try
    HeteroAgentStationaryEqm_MixHorz_PType(n_d, n_a, n_z, N_jmix, Names_i, n_p, pi_z, d_grid, a_grid, z_grid, jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqns, ParamsG, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames,heteroagentoptions0, simoptions, vfoptionsmix);
catch ME
    errR(3)=contains(ME.message,'but none of the general eqm eqns do');
end
heteroagentoptionsR4=heteroagentoptions0;
heteroagentoptionsR4.GE_by_age={'GovBudget'};
try
    HeteroAgentStationaryEqm_MixHorz_PType(n_d, n_a, n_z, N_jmix, Names_i, n_p, pi_z, d_grid, a_grid, z_grid, jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames,heteroagentoptionsR4, simoptions, vfoptionsmix);
catch ME
    errR(4)=contains(ME.message,'is not implemented for MixHorz');
end
try
    HeteroAgentStationaryEqm_MixHorz_PType(n_d, n_a, n_z, N_jmix, Names_i, n_p, pi_z, d_grid, a_grid, z_grid, jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params, DiscountFactorParamNames, AgeWeightParamNames, 'ptypemass', GEPriceParamNames,heteroagentoptions0, simoptions, vfoptionsmix);
catch ME
    errR(5)=contains(ME.message,'PTypeDistParamNames should be a cell');
end

%% Compare
% G1: the per-type GovBudget entries are in the order of Names_i
dG1a=max(abs([GEcondnsG1base.CapitalMarket-GEcondnsG1.CapitalMarket, ...
              GEcondnsG1base.ConsTax-GEcondnsG1.ConsTax, ...
              GEcondnsG1base.GovBudget-(Params.ptypemass(1)*GEcondnsG1.GovBudget(1)+Params.ptypemass(2)*GEcondnsG1.GovBudget(2))]));
dG1b=abs(GEcondnsG1.GovBudget(1)-GEcondnsG1.GovBudget(2));
% G3
dG3a=max(abs([GEcondnsG3.CapitalMarket,GEcondnsG3.ConsTax,GEcondnsG3.GovBudget]));
dG3b=abs(p_eqmG3.Tr.infhorz-p_eqmG3.Tr.fhorz);
dG3c=max(abs(GEcondnsG3rebuilt));
% G4
dG4a=max(abs([p_eqmG4.r.infhorz-p_eqmsoloinf.r, p_eqmG4.Tr.infhorz-p_eqmsoloinf.Tr, p_eqmG4.tau_c.infhorz-p_eqmsoloinf.tau_c, ...
              p_eqmG4.r.fhorz-p_eqmsolofin.r,   p_eqmG4.Tr.fhorz-p_eqmsolofin.Tr,   p_eqmG4.tau_c.fhorz-p_eqmsolofin.tau_c]));
dG4b=max(abs([p_eqmsoloinf.r-p_eqmsolofin.r, p_eqmsoloinf.Tr-p_eqmsolofin.Tr, p_eqmsoloinf.tau_c-p_eqmsolofin.tau_c]));
% G5
dG5=max(abs([GEcondnsG1.CapitalMarket-GEcondnsG5.CapitalMarket, ...
             GEcondnsG1.ConsTax-GEcondnsG5.ConsTax, ...
             GEcondnsG1.GovBudget-GEcondnsG5.GovBudget]));

fprintf('\n=== MixHorz PType: general eqm conditions conditional on permanent type (GEptype) ===\n')
fprintf('at the initial prices: per-type GovBudget=(%.6e, %.6e), economy-wide GovBudget=%.6e \n',GEcondnsG1.GovBudget(1),GEcondnsG1.GovBudget(2),GEcondnsG1base.GovBudget)
fprintf('mass-weighted sum of the per-type GovBudgets vs economy-wide, other conditions untouched, this should be zero: %.3e \n',dG1a)
fprintf('the two per-type GovBudgets at the initial prices, this should NOT be zero: %.3e \n',dG1b)
fprintf('solved: r=%.6f tau_c=%.6f Tr=(infhorz %.6f, fhorz %.6f) \n',p_eqmG3.r,p_eqmG3.tau_c,p_eqmG3.Tr.infhorz,p_eqmG3.Tr.fhorz)
fprintf('solved: general eqm conditions at the answer, this should be near zero: %.3e \n',dG3a)
fprintf('solved: the two transfers, this should NOT be zero: %.3e \n',dG3b)
fprintf('solved: all four conditions rebuilt from two non-PType solves, each with its own Tr, this should be near zero: %.3e \n',dG3c)
fprintf('all three conditions by ptype: solo answers r=(%.6f, %.6f) Tr=(%.6f, %.6f) tau_c=(%.6f, %.6f) \n',p_eqmsoloinf.r,p_eqmsolofin.r,p_eqmsoloinf.Tr,p_eqmsolofin.Tr,p_eqmsoloinf.tau_c,p_eqmsolofin.tau_c)
fprintf('all three conditions by ptype vs an InfHorz solve and an FHorz solve, this should be near zero: %.3e \n',dG4a)
fprintf('the InfHorz solo solve vs the FHorz solo solve, this should NOT be zero: %.3e \n',dG4b)
fprintf('per-type intermediate eqn vs the same tax base inline, this should be zero: %.3e \n',dG5)
fprintf('price history (stopped at %i iterations): rows for the per-type GovBudget minus N_i, this should be zero: %i \n',PriceHistoryH1.itercount,abs(size(PriceHistoryH1.GovBudget,1)-2))
fprintf('price history: rows for the economy-wide CapitalMarket minus one, this should be zero: %i \n',abs(size(PriceHistoryH1.CapitalMarket,1)-1))
fprintf('price history: columns of the per-type Tr history minus the iteration count, this should be zero: %i \n',abs(size(PriceHistoryH1.Tr.fhorz,2)-PriceHistoryH1.itercount))
fprintf('price history: the two per-type GovBudget rows, this should NOT be zero: %.3e \n',max(abs(PriceHistoryH1.GovBudget(1,:)-PriceHistoryH1.GovBudget(2,:))))
fprintf('refusal (R1) a per-type price with a non-scalar field, should be one: %i \n',errR(1))
fprintf('refusal (R2) a numeric price with neither 1 nor N_i elements, should be one: %i \n',errR(2))
fprintf('refusal (R3) a per-type price with no general eqm eqn by ptype, should be one: %i \n',errR(3))
fprintf('refusal (R4) heteroagentoptions.GE_by_age, should be one: %i \n',errR(4))
fprintf('refusal (R5) PTypeDistParamNames that is not a cell, should be one: %i \n',errR(5))

output.GEcondnsG1base=GEcondnsG1base;
output.GEcondnsG1=GEcondnsG1;
output.p_eqmG3=p_eqmG3;
output.GEcondnsG3=GEcondnsG3;
output.GEcondnsG3rebuilt=GEcondnsG3rebuilt;
output.p_eqmsoloinf=p_eqmsoloinf;
output.p_eqmsolofin=p_eqmsolofin;
output.p_eqmG4=p_eqmG4;
output.GEcondnsG4=GEcondnsG4;
output.GEcondnsG5=GEcondnsG5;

end

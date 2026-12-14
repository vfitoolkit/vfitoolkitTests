function output=CoreStationaryGE_MixHorz_PType_fminalgo(jequaloneDist,AgeWeightParamNames,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,GEPriceParamNames,heteroagentoptions,simoptions,vfoptions)
% MixHorz stationary GE: permanent types with DIFFERENT HORIZONS (HeteroAgentStationaryEqm_MixHorz_PType),
% which until 2026-12-08 had no test at all. Same 3-price/3-eqn model as the rest of the bank, with
% N_i=2 types: 'infhorz' is the InfHorz household of doPart(2), sigma=2.2, and 'fhorz' is the FHorz
% (N_j-period life-cycle) household of doPart(4), sigma=1.8. Masses 0.5/0.5.
%
% Mixed horizons are declared the way MixHorz expects: N_j as a struct by ptype, Inf for an
% infinite-horizon type. The two types need different ReturnFns (only the FHorz one has kappa_j) and
% different N and C FnsToEvaluate (kappa_j again), so those are structs by ptype too. K is common.
%
% FIRST, AGREEMENT WITH THE ONE-HORIZON FAMILIES (no solves, heteroagentoptions.maxiter=0, which
% just evaluates the GE conditions at the prices in Params):
%   X1  MixHorz with both types finite-horizon must reproduce HeteroAgentStationaryEqm_Case1_FHorz_PType
%   X2  MixHorz with both types infinite-horizon must reproduce HeteroAgentStationaryEqm_InfHorz_PType
%   X3  the genuinely mixed economy, against the GE conditions rebuilt INDEPENDENTLY from two
%       non-PType solves (ValueFnIter/StationaryDist/AggVars for each type on its own), weighted 0.5/0.5
%   X4  the mixed economy against X1 (both finite), which must NOT be zero: the InfHorz type really
%       is solved as infinite-horizon, rather than N_j being read as a scalar
% X1/X2 hold the MixHorz command to the two families that are already tested; X3 is the one that
% checks the mixing itself, and it does not go through any PType command.
%
% THEN fminalgo AGREEMENT on the mixed economy: fminalgo=1, 5, 8, 9 (Type-II) and 9 (Type-I), and at the
% fminalgo=1 answer the GE conditions are rebuilt independently as in X3 (so the answer is checked as an
% equilibrium without trusting the solver's own evaluation of it). fminalgo=9 and
% heteroagentoptions.countGEsolves were added to HeteroAgentStationaryEqm_MixHorz_PType on 2026-12-08,
% so this is their first run.
% fminalgo=8 (lsqnonlin) is known to stop short on InfHorz in this bank (FiniteDifferenceStepSize=1e-2,
% see doPart(2) and (6)). With an InfHorz type in the economy it may do so here too; if the '1 vs 8'
% line fails, that is the first thing to look at.
%
% GE prices: r (capital market), Tr (gov budget), tau_c (consumption-tax budget), all economy-wide.
% w is hardcoded from r via the firm FOC, so it is NOT a GE price.

n_p=0;

% Permanent types: one infinite-horizon, one finite-horizon, differing in sigma as well
N_i=2;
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

ReturnFn.infhorz=@(d,aprime,a,z,r,tau,Tr,tau_c,alpha,delta,A,sigma,eta,varphi) ...
    ReturnFn_InfHorz(d,aprime,a,z,r,tau,Tr,tau_c,alpha,delta,A,sigma,eta,varphi);
ReturnFn.fhorz=@(d,aprime,a,z,r,tau,Tr,tau_c,kappa_j,alpha,delta,A,sigma,eta,varphi) ...
    ReturnFn_FHorz(d,aprime,a,z,r,tau,Tr,tau_c,kappa_j,alpha,delta,A,sigma,eta,varphi);

% Aggregates needed by the GE eqns (economy-wide, aggregated across ptypes)
FnsToEvaluate.K=@(d,aprime,a,z) a; % aggregate capital (assets), same for both types
FnsToEvaluate.N.infhorz=@(d,aprime,a,z) d*z;
FnsToEvaluate.N.fhorz=@(d,aprime,a,z,kappa_j) kappa_j*z*d;
FnsToEvaluate.C.infhorz=@(d,aprime,a,z,r,tau,Tr,tau_c,alpha,delta,A) ((1+r)*a+(1-tau)*((1-alpha)*A*((r+delta)/(alpha*A))^(alpha/(alpha-1)))*z*d+Tr-aprime)/(1+tau_c);
FnsToEvaluate.C.fhorz=@(d,aprime,a,z,r,tau,Tr,tau_c,kappa_j,alpha,delta,A) ((1+r)*a+(1-tau)*((1-alpha)*A*((r+delta)/(alpha*A))^(alpha/(alpha-1)))*kappa_j*z*d+Tr-aprime)/(1+tau_c);

% GE eqns: written as LHS-RHS so that =0 at equilibrium (w hardcoded from r)
GeneralEqmEqns.CapitalMarket=@(r,K,N,alpha,delta,A) r-(alpha*A*(K^(alpha-1))*(N^(1-alpha))-delta);
GeneralEqmEqns.GovBudget=@(tau,r,N,Tr,alpha,delta,A) tau*((1-alpha)*A*((r+delta)/(alpha*A))^(alpha/(alpha-1)))*N-Tr;
GeneralEqmEqns.ConsTax=@(tau_c,C,G) tau_c*C-G;

heteroagentoptions0=heteroagentoptions; % just evaluate the GE conditions at the prices in Params
heteroagentoptions0.fminalgo=1;
heteroagentoptions0.maxiter=0;

%% X1: both types finite-horizon, MixHorz vs FHorz PType
% Exactly the model of doPart(8): one ReturnFn and one set of FnsToEvaluate for both types, scalar N_j.
ReturnFnF=ReturnFn.fhorz;
FnsToEvaluateF.K=FnsToEvaluate.K;
FnsToEvaluateF.N=FnsToEvaluate.N.fhorz;
FnsToEvaluateF.C=FnsToEvaluate.C.fhorz;
vfoptionsF=vfoptions;
vfoptionsF.divideandconquer=1;
[~,GEcondnsX1fhorzptype]=HeteroAgentStationaryEqm_Case1_FHorz_PType(n_d, n_a, n_z, N_j, N_i, n_p, pi_z, d_grid, a_grid, z_grid, jequaloneDist, ReturnFnF, FnsToEvaluateF, GeneralEqmEqns, Params, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames,heteroagentoptions0, simoptions, vfoptionsF);
[~,GEcondnsX1mix]=HeteroAgentStationaryEqm_MixHorz_PType(n_d, n_a, n_z, N_j, N_i, n_p, pi_z, d_grid, a_grid, z_grid, jequaloneDist, ReturnFnF, FnsToEvaluateF, GeneralEqmEqns, Params, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames,heteroagentoptions0, simoptions, vfoptionsF);

%% X2: both types infinite-horizon, MixHorz vs InfHorz PType
% Exactly the model of doPart(6). MixHorz still takes jequaloneDist and AgeWeightParamNames as inputs;
% with no finite-horizon type they are never used.
ReturnFnI=ReturnFn.infhorz;
FnsToEvaluateI.K=FnsToEvaluate.K;
FnsToEvaluateI.N=FnsToEvaluate.N.infhorz;
FnsToEvaluateI.C=FnsToEvaluate.C.infhorz;
[~,GEcondnsX2infhorzptype]=HeteroAgentStationaryEqm_InfHorz_PType(n_d, n_a, n_z, N_i, n_p, pi_z, d_grid, a_grid, z_grid, ReturnFnI, FnsToEvaluateI, GeneralEqmEqns, Params, DiscountFactorParamNames, PTypeDistParamNames, GEPriceParamNames,heteroagentoptions0, simoptions, vfoptions);
[~,GEcondnsX2mix]=HeteroAgentStationaryEqm_MixHorz_PType(n_d, n_a, n_z, Inf, N_i, n_p, pi_z, d_grid, a_grid, z_grid, jequaloneDist, ReturnFnI, FnsToEvaluateI, GeneralEqmEqns, Params, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames,heteroagentoptions0, simoptions, vfoptions);

%% X3: the mixed economy at the initial prices, against an independent rebuild from two solo solves
[~,GEcondnsX3]=HeteroAgentStationaryEqm_MixHorz_PType(n_d, n_a, n_z, N_jmix, Names_i, n_p, pi_z, d_grid, a_grid, z_grid, jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames,heteroagentoptions0, simoptions, vfoptionsmix);

% The rebuild: each type solved by the NON-PType commands with its own scalar sigma, aggregates
% weighted by the type masses, then the three GE eqns written out by hand. Inlined, and repeated
% below at the fminalgo=1 answer.
ParamsX3=Params;
ParamsX3inf=ParamsX3; ParamsX3inf.sigma=sigmabyptype(1); ParamsX3inf=rmfield(ParamsX3inf,'ptypemass');
ParamsX3fin=ParamsX3; ParamsX3fin.sigma=sigmabyptype(2); ParamsX3fin=rmfield(ParamsX3fin,'ptypemass');
[~,PolicyX3inf]=ValueFnIter_InfHorz(n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z,ReturnFn.infhorz,ParamsX3inf,DiscountFactorParamNames,[],vfoptions);
StationaryDistX3inf=StationaryDist_InfHorz(PolicyX3inf,n_d,n_a,n_z,pi_z,simoptions,ParamsX3inf,[]);
AggVarsX3inf=EvalFnOnAgentDist_AggVars_InfHorz(StationaryDistX3inf,PolicyX3inf,FnsToEvaluateI,ParamsX3inf,[],n_d,n_a,n_z,d_grid,a_grid,z_grid,simoptions);
[~,PolicyX3fin]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn.fhorz,ParamsX3fin,DiscountFactorParamNames,[],vfoptionsF);
StationaryDistX3fin=StationaryDist_FHorz_Case1(jequaloneDist,AgeWeightParamNames,PolicyX3fin,n_d,n_a,n_z,N_j,pi_z,ParamsX3fin,simoptions);
AggVarsX3fin=EvalFnOnAgentDist_AggVars_FHorz_Case1(StationaryDistX3fin,PolicyX3fin,FnsToEvaluateF,ParamsX3fin,[],n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,simoptions);
KX3=Params.ptypemass(1)*AggVarsX3inf.K.Mean+Params.ptypemass(2)*AggVarsX3fin.K.Mean;
NX3=Params.ptypemass(1)*AggVarsX3inf.N.Mean+Params.ptypemass(2)*AggVarsX3fin.N.Mean;
CX3=Params.ptypemass(1)*AggVarsX3inf.C.Mean+Params.ptypemass(2)*AggVarsX3fin.C.Mean;
wX3=(1-Params.alpha)*Params.A*((ParamsX3.r+Params.delta)/(Params.alpha*Params.A))^(Params.alpha/(Params.alpha-1));
GEcondnsX3rebuilt=[ParamsX3.r-(Params.alpha*Params.A*(KX3^(Params.alpha-1))*(NX3^(1-Params.alpha))-Params.delta), ...
                   Params.tau*wX3*NX3-ParamsX3.Tr, ...
                   ParamsX3.tau_c*CX3-Params.G];

%% X5: a parameter that shares its name with an AggVar
% Until 2026-12-08 both MixHorz subfns wrote each ptype's own (conditional) AggVars into the Parameters of the
% ptypes solved after it, so a later ptype reading a parameter named like an AggVar got an earlier ptype's
% within-type value. Here Params.K=1 and a FnsToEvaluate Kpar reads that parameter K (K is also an AggVar).
% Kpar must then aggregate to exactly 1, and ConsTax rewritten as tau_c*C-G*Kpar must reproduce X3 exactly.
% Under the old copy, the second ptype saw K = the first ptype's mean assets, so Kpar was not 1.
ParamsX5=Params;
ParamsX5.K=1;
FnsToEvaluateX5=FnsToEvaluate;
FnsToEvaluateX5.Kpar=@(d,aprime,a,z,K) K;
GeneralEqmEqnsX5=GeneralEqmEqns;
GeneralEqmEqnsX5.ConsTax=@(tau_c,C,G,Kpar) tau_c*C-G*Kpar;
[~,GEcondnsX5]=HeteroAgentStationaryEqm_MixHorz_PType(n_d, n_a, n_z, N_jmix, Names_i, n_p, pi_z, d_grid, a_grid, z_grid, jequaloneDist, ReturnFn, FnsToEvaluateX5, GeneralEqmEqnsX5, ParamsX5, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames,heteroagentoptions0, simoptions, vfoptionsmix);

%% fminalgo=1 (fminsearch) on the mixed economy
heteroagentoptions.countGEsolves=1; % record number of model solves (GE-condn evaluations) for each fminalgo
heteroagentoptions1=heteroagentoptions;
heteroagentoptions1.fminalgo=1;
tt=tic;
[p_eqm1,GEcondns1]=HeteroAgentStationaryEqm_MixHorz_PType(n_d, n_a, n_z, N_jmix, Names_i, n_p, pi_z, d_grid, a_grid, z_grid, jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames,heteroagentoptions1, simoptions, vfoptionsmix);
time1=toc(tt); nsolves1=StationaryGeneralEqm_subcode_GEsolvecounter('get');

%% fminalgo=5 (shooting; one row per GE eqn: {GEeqnName, PriceName, add, factor})
% UNTUNED, set by analogy and not yet from a run. The InfHorz household makes K very elastic in r:
% dCapitalMarket/dr was measured at about 1000 for the all-InfHorz model (see the InfHorz PType
% subcode), against 3 to 30 for the all-FHorz one. With half the mass infinite-horizon the slope here
% should sit in between, so the InfHorz PType factor 0.001 keeps r inside stability (multiplier
% 1-0.001*dc/dr stays above -1 for any dc/dr below 2000) at the cost of being slow if the slope is
% nearer the FHorz end. dc/dTr is -1 and dc/dtau_c is C, so those rows are nowhere near the boundary.
% Retune from the first diary, as was done for the other families.
heteroagentoptions5=heteroagentoptions;
heteroagentoptions5.fminalgo=5;
heteroagentoptions5.fminalgo5.howtoupdate={...
    'CapitalMarket','r',0,0.001;   % r_new = r - factor*(r-MPK)
    'GovBudget','Tr',1,0.02;        % Tr_new = Tr + factor*(tau*w*N-Tr)
    'ConsTax','tau_c',0,0.02};      % tau_c_new = tau_c - factor*(tau_c*C-G)
heteroagentoptions5.maxiter=3000; % backstop
tt=tic;
[p_eqm5,GEcondns5]=HeteroAgentStationaryEqm_MixHorz_PType(n_d, n_a, n_z, N_jmix, Names_i, n_p, pi_z, d_grid, a_grid, z_grid, jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames,heteroagentoptions5, simoptions, vfoptionsmix);
time5=toc(tt); nsolves5=StationaryGeneralEqm_subcode_GEsolvecounter('get');

%% fminalgo=8 (lsqnonlin)
heteroagentoptions8=heteroagentoptions;
heteroagentoptions8.fminalgo=8;
tt=tic;
[p_eqm8,GEcondns8]=HeteroAgentStationaryEqm_MixHorz_PType(n_d, n_a, n_z, N_jmix, Names_i, n_p, pi_z, d_grid, a_grid, z_grid, jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames,heteroagentoptions8, simoptions, vfoptionsmix);
time8=toc(tt); nsolves8=StationaryGeneralEqm_subcode_GEsolvecounter('get');

%% fminalgo=9 (Anderson acceleration of the shooting fixed-point map)
% Accelerates the same map as fminalgo=5, using the same howtoupdate rules. memory=3 rather than the
% default 5, as in the InfHorz PType part: with the InfHorz household in the economy a long memory can
% extrapolate r below -delta, where the firm FOC wage is complex and the model throws.
heteroagentoptions9=heteroagentoptions;
heteroagentoptions9.fminalgo=9;
heteroagentoptions9.fminalgo9.howtoupdate=heteroagentoptions5.fminalgo5.howtoupdate;
heteroagentoptions9.anderson.maxiter=3000; % backstop, as for shooting
heteroagentoptions9.anderson.memory=3;
tt=tic;
[p_eqm9,GEcondns9]=HeteroAgentStationaryEqm_MixHorz_PType(n_d, n_a, n_z, N_jmix, Names_i, n_p, pi_z, d_grid, a_grid, z_grid, jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames,heteroagentoptions9, simoptions, vfoptionsmix);
time9=toc(tt); nsolves9=StationaryGeneralEqm_subcode_GEsolvecounter('get');

%% fminalgo=9 with Anderson Type-I (Zhang, O'Donoghue & Boyd 2020; globally convergent)
% The Type-I step is unbounded and on the InfHorz model drove r below -delta (see the InfHorz PType
% subcode); constrainpositive on r keeps it out of that region, as there. The equilibrium r is interior,
% so the constraint is not binding and 9I must still agree with the rest.
heteroagentoptions9I=heteroagentoptions9;   % same fminalgo9.howtoupdate as the Type-II run
heteroagentoptions9I.anderson.type='I';
heteroagentoptions9I.constrainpositive={'r'};
tt=tic;
[p_eqm9I,GEcondns9I]=HeteroAgentStationaryEqm_MixHorz_PType(n_d, n_a, n_z, N_jmix, Names_i, n_p, pi_z, d_grid, a_grid, z_grid, jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames,heteroagentoptions9I, simoptions, vfoptionsmix);
time9I=toc(tt); nsolves9I=StationaryGeneralEqm_subcode_GEsolvecounter('get');

%% The fminalgo=1 answer, checked as an equilibrium by the same independent rebuild as X3
ParamsE=Params;
ParamsE.r=p_eqm1.r; ParamsE.Tr=p_eqm1.Tr; ParamsE.tau_c=p_eqm1.tau_c;
ParamsEinf=ParamsE; ParamsEinf.sigma=sigmabyptype(1); ParamsEinf=rmfield(ParamsEinf,'ptypemass');
ParamsEfin=ParamsE; ParamsEfin.sigma=sigmabyptype(2); ParamsEfin=rmfield(ParamsEfin,'ptypemass');
[~,PolicyEinf]=ValueFnIter_InfHorz(n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z,ReturnFn.infhorz,ParamsEinf,DiscountFactorParamNames,[],vfoptions);
StationaryDistEinf=StationaryDist_InfHorz(PolicyEinf,n_d,n_a,n_z,pi_z,simoptions,ParamsEinf,[]);
AggVarsEinf=EvalFnOnAgentDist_AggVars_InfHorz(StationaryDistEinf,PolicyEinf,FnsToEvaluateI,ParamsEinf,[],n_d,n_a,n_z,d_grid,a_grid,z_grid,simoptions);
[~,PolicyEfin]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn.fhorz,ParamsEfin,DiscountFactorParamNames,[],vfoptionsF);
StationaryDistEfin=StationaryDist_FHorz_Case1(jequaloneDist,AgeWeightParamNames,PolicyEfin,n_d,n_a,n_z,N_j,pi_z,ParamsEfin,simoptions);
AggVarsEfin=EvalFnOnAgentDist_AggVars_FHorz_Case1(StationaryDistEfin,PolicyEfin,FnsToEvaluateF,ParamsEfin,[],n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,simoptions);
KE=Params.ptypemass(1)*AggVarsEinf.K.Mean+Params.ptypemass(2)*AggVarsEfin.K.Mean;
NE=Params.ptypemass(1)*AggVarsEinf.N.Mean+Params.ptypemass(2)*AggVarsEfin.N.Mean;
CE=Params.ptypemass(1)*AggVarsEinf.C.Mean+Params.ptypemass(2)*AggVarsEfin.C.Mean;
wE=(1-Params.alpha)*Params.A*((ParamsE.r+Params.delta)/(Params.alpha*Params.A))^(Params.alpha/(Params.alpha-1));
GEcondnsErebuilt=[ParamsE.r-(Params.alpha*Params.A*(KE^(Params.alpha-1))*(NE^(1-Params.alpha))-Params.delta), ...
                  Params.tau*wE*NE-ParamsE.Tr, ...
                  ParamsE.tau_c*CE-Params.G];

%% Compare
dX1=max(abs([GEcondnsX1fhorzptype.CapitalMarket-GEcondnsX1mix.CapitalMarket,GEcondnsX1fhorzptype.GovBudget-GEcondnsX1mix.GovBudget,GEcondnsX1fhorzptype.ConsTax-GEcondnsX1mix.ConsTax]));
dX2=max(abs([GEcondnsX2infhorzptype.CapitalMarket-GEcondnsX2mix.CapitalMarket,GEcondnsX2infhorzptype.GovBudget-GEcondnsX2mix.GovBudget,GEcondnsX2infhorzptype.ConsTax-GEcondnsX2mix.ConsTax]));
dX3=max(abs([GEcondnsX3.CapitalMarket,GEcondnsX3.GovBudget,GEcondnsX3.ConsTax]-GEcondnsX3rebuilt));
dX4=max(abs([GEcondnsX3.CapitalMarket-GEcondnsX1mix.CapitalMarket,GEcondnsX3.GovBudget-GEcondnsX1mix.GovBudget,GEcondnsX3.ConsTax-GEcondnsX1mix.ConsTax]));
dX5=max(abs([GEcondnsX3.CapitalMarket-GEcondnsX5.CapitalMarket,GEcondnsX3.GovBudget-GEcondnsX5.GovBudget,GEcondnsX3.ConsTax-GEcondnsX5.ConsTax]));
d15=max(abs([p_eqm1.r-p_eqm5.r,p_eqm1.Tr-p_eqm5.Tr,p_eqm1.tau_c-p_eqm5.tau_c]));
d18=max(abs([p_eqm1.r-p_eqm8.r,p_eqm1.Tr-p_eqm8.Tr,p_eqm1.tau_c-p_eqm8.tau_c]));
d19=max(abs([p_eqm1.r-p_eqm9.r,p_eqm1.Tr-p_eqm9.Tr,p_eqm1.tau_c-p_eqm9.tau_c]));
d19I=max(abs([p_eqm1.r-p_eqm9I.r,p_eqm1.Tr-p_eqm9I.Tr,p_eqm1.tau_c-p_eqm9I.tau_c]));
dE=max(abs(GEcondnsErebuilt));

fprintf('\n=== MixHorz PType: agreement with the one-horizon families (GE conditions at the initial prices) ===\n')
fprintf('mixed economy: CapitalMarket=%.6e GovBudget=%.6e ConsTax=%.6e \n',GEcondnsX3.CapitalMarket,GEcondnsX3.GovBudget,GEcondnsX3.ConsTax)
fprintf('MixHorz with both types finite vs FHorz PType, this should be zero: %.3e \n',dX1)
fprintf('MixHorz with both types infinite vs InfHorz PType, this should be zero: %.3e \n',dX2)
fprintf('mixed economy vs the same rebuilt from two non-PType solves, this should be zero: %.3e \n',dX3)
fprintf('mixed economy vs both types finite, this should NOT be zero: %.3e \n',dX4)
fprintf('a parameter named like an AggVar is the user''s value for every ptype (not an earlier ptype''s AggVar), this should be zero: %.3e \n',dX5)

fprintf('\n=== MixHorz PType: fminalgo agreement (r,Tr,tau_c) ===\n')
fprintf('fminalgo=1: r=%.6f Tr=%.6f tau_c=%.6f \n',p_eqm1.r,p_eqm1.Tr,p_eqm1.tau_c)
fprintf('fminalgo=5: r=%.6f Tr=%.6f tau_c=%.6f \n',p_eqm5.r,p_eqm5.Tr,p_eqm5.tau_c)
fprintf('fminalgo=8: r=%.6f Tr=%.6f tau_c=%.6f \n',p_eqm8.r,p_eqm8.Tr,p_eqm8.tau_c)
fprintf('fminalgo=9: r=%.6f Tr=%.6f tau_c=%.6f \n',p_eqm9.r,p_eqm9.Tr,p_eqm9.tau_c)
fprintf('fminalgo=9I (Type-I): r=%.6f Tr=%.6f tau_c=%.6f \n',p_eqm9I.r,p_eqm9I.Tr,p_eqm9I.tau_c)
fprintf('fminalgo 1 vs 5, this should be near zero: %.8f \n',d15)
fprintf('fminalgo 1 vs 8, this should be near zero: %.8f \n',d18)
fprintf('fminalgo 1 vs 9, this should be near zero: %.8f \n',d19)
fprintf('fminalgo 1 vs 9I (Type-I), this should be near zero: %.8f \n',d19I)
fprintf('fminalgo=1 answer, GE conditions rebuilt from two non-PType solves, this should be near zero: %.3e \n',dE)

fprintf('\n=== MixHorz PType: fminalgo runtime & model solves ===\n')
fprintf('fminalgo=1 (fminsearch): time=%7.2fs, model solves=%d \n',time1,nsolves1)
fprintf('fminalgo=5 (shooting):   time=%7.2fs, model solves=%d \n',time5,nsolves5)
fprintf('fminalgo=8 (lsqnonlin):  time=%7.2fs, model solves=%d \n',time8,nsolves8)
fprintf('fminalgo=9 (Anderson):   time=%7.2fs, model solves=%d \n',time9,nsolves9)
fprintf('fminalgo=9 Type-I (Anders.I): time=%7.2fs, model solves=%d \n',time9I,nsolves9I)

output.GEcondnsX1fhorzptype=GEcondnsX1fhorzptype;
output.GEcondnsX1mix=GEcondnsX1mix;
output.GEcondnsX2infhorzptype=GEcondnsX2infhorzptype;
output.GEcondnsX2mix=GEcondnsX2mix;
output.GEcondnsX3=GEcondnsX3;
output.GEcondnsX3rebuilt=GEcondnsX3rebuilt;
output.GEcondnsX5=GEcondnsX5;
output.p_eqm1=p_eqm1;
output.p_eqm5=p_eqm5;
output.p_eqm8=p_eqm8;
output.GEcondns1=GEcondns1;
output.GEcondns5=GEcondns5;
output.GEcondns8=GEcondns8;
output.p_eqm9=p_eqm9;
output.p_eqm9I=p_eqm9I;
output.GEcondns9=GEcondns9;
output.GEcondns9I=GEcondns9I;
output.nsolves1=nsolves1; output.nsolves5=nsolves5; output.nsolves8=nsolves8; output.nsolves9=nsolves9; output.nsolves9I=nsolves9I;
output.time9=time9;
output.time9I=time9I;
output.GEcondnsErebuilt=GEcondnsErebuilt;
output.time1=time1;
output.time5=time5;
output.time8=time8;

end

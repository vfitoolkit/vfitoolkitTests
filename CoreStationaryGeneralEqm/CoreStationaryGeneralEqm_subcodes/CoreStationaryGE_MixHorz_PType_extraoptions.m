function output=CoreStationaryGE_MixHorz_PType_extraoptions(jequaloneDist,AgeWeightParamNames,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,GEPriceParamNames,heteroagentoptions,simoptions,vfoptions)
% MixHorz stationary GE (one infinite-horizon and one finite-horizon permanent type, the economy of
% CoreStationaryGE_MixHorz_PType_fminalgo): the general eqm OPTIONS of
% CoreStationaryGE_FHorz_PType_extraoptions, on HeteroAgentStationaryEqm_MixHorz_PType -
% heteroagentoptions.intermediateEqns, jequaloneDist as a function, and shock grids that are
% themselves determined in general eqm (vfoptions.ExogShockFn taking a GE price).
%
% HOW THESE ARE CHECKED: each option is supposed to leave the model alone, and
% heteroagentoptions.maxiter=0 evaluates the GE conditions at the prices in Params without solving,
% so two runs of the same model must agree BIT-IDENTICALLY. Two checks need a real solve, because
% maxiter=0 cannot see staleness (at the initial prices a grid frozen at the initial guess IS the grid
% rebuilt at the current prices). See CoreStationaryGE_InfHorz_extraoptions for the full argument.
%
% WHAT IS PARTICULAR TO MIXED HORIZONS:
%  - jequaloneDist only means anything for the finite-horizon type, so it can be given as a struct
%    with a field for that type ALONE (J2). The dispatcher only looks for a type's field inside its
%    FHorz branch, so the infinite-horizon type needs none.
%  - gridsinGE is set per type, and the rebuild inside the GE loop has a separate InfHorz branch
%    (ExogShockSetup_InfHorz) and FHorz branch (ExogShockSetup_FHorz). Z4a puts the grids in GE for
%    the infinite-horizon type only, Z4b for the finite-horizon type only, so each branch is reached
%    on its own as well as together (Z1).
% Not repeated from the FHorz PType part: ptype as a dimension of jequaloneDist (J3/J4 there), and the
% age-dependent grids (Z3 there) - an age-dependent sigma_epsz cannot be handed to an InfHorz type.
%
% GE prices: r (capital market), Tr (gov budget), tau_c (consumption-tax budget), all economy-wide.
% w is hardcoded from r via the firm FOC, so it is NOT a GE price.

n_p=0;

% Permanent types: one infinite-horizon, one finite-horizon, differing in sigma as well
Names_i={'infhorz','fhorz'};
N_jmix.infhorz=Inf;
N_jmix.fhorz=N_j;
Params.sigma=[2.2,1.8];       % differs by permanent type
Params.ptypemass=[0.5,0.5];   % mass of each permanent type
PTypeDistParamNames={'ptypemass'};

% Divide-and-conquer for the finite-horizon type only, as in the rest of the bank
vfoptions.fhorz.divideandconquer=1;

ReturnFn.infhorz=@(d,aprime,a,z,r,tau,Tr,tau_c,alpha,delta,A,sigma,eta,varphi) ...
    ReturnFn_InfHorz(d,aprime,a,z,r,tau,Tr,tau_c,alpha,delta,A,sigma,eta,varphi);
ReturnFn.fhorz=@(d,aprime,a,z,r,tau,Tr,tau_c,kappa_j,alpha,delta,A,sigma,eta,varphi) ...
    ReturnFn_FHorz(d,aprime,a,z,r,tau,Tr,tau_c,kappa_j,alpha,delta,A,sigma,eta,varphi);

FnsToEvaluate.K=@(d,aprime,a,z) a;
FnsToEvaluate.N.infhorz=@(d,aprime,a,z) d*z;
FnsToEvaluate.N.fhorz=@(d,aprime,a,z,kappa_j) kappa_j*z*d;
FnsToEvaluate.C.infhorz=@(d,aprime,a,z,r,tau,Tr,tau_c,alpha,delta,A) ((1+r)*a+(1-tau)*((1-alpha)*A*((r+delta)/(alpha*A))^(alpha/(alpha-1)))*z*d+Tr-aprime)/(1+tau_c);
FnsToEvaluate.C.fhorz=@(d,aprime,a,z,r,tau,Tr,tau_c,kappa_j,alpha,delta,A) ((1+r)*a+(1-tau)*((1-alpha)*A*((r+delta)/(alpha*A))^(alpha/(alpha-1)))*kappa_j*z*d+Tr-aprime)/(1+tau_c);

GeneralEqmEqns.CapitalMarket=@(r,K,N,alpha,delta,A) r-(alpha*A*(K^(alpha-1))*(N^(1-alpha))-delta);
GeneralEqmEqns.GovBudget=@(tau,r,N,Tr,alpha,delta,A) tau*((1-alpha)*A*((r+delta)/(alpha*A))^(alpha/(alpha-1)))*N-Tr;
GeneralEqmEqns.ConsTax=@(tau_c,C,G) tau_c*C-G;

% Parameters of the z process, needed because ExogShockFn is given its inputs by name out of
% Parameters (n_z_param, not n_z, so nothing can mistake it for the grid size)
Params.rho_z=0.9;
Params.sigma_epsz=0.03;
Params.n_z_param=n_z;
Params.rgearing=0; % =0 leaves CoreStationaryGE_zgrid returning the baseline grid

% Every evaluation here uses fminalgo=1 and maxiter=0, except the two real solves at the end
heteroagentoptions0=heteroagentoptions;
heteroagentoptions0.fminalgo=1;
heteroagentoptions0.maxiter=0;

%% Reference: the mixed economy, GE conditions evaluated at the initial prices
[~,GEcondnsR]=HeteroAgentStationaryEqm_MixHorz_PType(n_d, n_a, n_z, N_jmix, Names_i, n_p, pi_z, d_grid, a_grid, z_grid, jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames,heteroagentoptions0, simoptions, vfoptions);

%% I1: the wage as an intermediate eqn
GeneralEqmEqnsI1=GeneralEqmEqns;
GeneralEqmEqnsI1.GovBudget=@(tau,w,N,Tr) tau*w*N-Tr;
heteroagentoptionsI1=heteroagentoptions0;
heteroagentoptionsI1.intermediateEqns.w=@(r,alpha,delta,A) (1-alpha)*A*((r+delta)/(alpha*A))^(alpha/(alpha-1));
[~,GEcondnsI1]=HeteroAgentStationaryEqm_MixHorz_PType(n_d, n_a, n_z, N_jmix, Names_i, n_p, pi_z, d_grid, a_grid, z_grid, jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqnsI1, Params, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames,heteroagentoptionsI1, simoptions, vfoptions);

%% I2: two intermediate eqns, the second one consuming the first (w declared first on purpose)
GeneralEqmEqnsI2=GeneralEqmEqns;
GeneralEqmEqnsI2.GovBudget=@(taxbase,Tr) taxbase-Tr;
heteroagentoptionsI2=heteroagentoptions0;
heteroagentoptionsI2.intermediateEqns.w=@(r,alpha,delta,A) (1-alpha)*A*((r+delta)/(alpha*A))^(alpha/(alpha-1));
heteroagentoptionsI2.intermediateEqns.taxbase=@(tau,w,N) tau*w*N;
[~,GEcondnsI2]=HeteroAgentStationaryEqm_MixHorz_PType(n_d, n_a, n_z, N_jmix, Names_i, n_p, pi_z, d_grid, a_grid, z_grid, jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqnsI2, Params, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames,heteroagentoptionsI2, simoptions, vfoptions);

%% I3: an intermediate eqn consuming an aggregate variable
% C is an AggVar summed across the two types (and its FnsToEvaluate differs by type), so this also
% pins that the intermediates are evaluated after the ptype-weighted AggVars are in Parameters.
GeneralEqmEqnsI3=GeneralEqmEqns;
GeneralEqmEqnsI3.ConsTax=@(taxrev_c,G) taxrev_c-G;
heteroagentoptionsI3=heteroagentoptions0;
heteroagentoptionsI3.intermediateEqns.taxrev_c=@(tau_c,C) tau_c*C;
[~,GEcondnsI3]=HeteroAgentStationaryEqm_MixHorz_PType(n_d, n_a, n_z, N_jmix, Names_i, n_p, pi_z, d_grid, a_grid, z_grid, jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqnsI3, Params, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames,heteroagentoptionsI3, simoptions, vfoptions);

%% J1: jequaloneDist as a function, against the same newborn distribution as a matrix
% CoreStationaryGE_j1dist puts weights proportional to z_grid on the lowest asset point (a function is
% never given pi_z), so the reference is that SAME distribution as a matrix: the pair differs only in
% the route. A jequaloneDist function is handed (a_grid,z_grid,n_a,n_z), so simoptions carries them.
simoptionsJ=simoptions;
simoptionsJ.a_grid=a_grid;
simoptionsJ.z_grid=z_grid;
jequaloneDistNum=zeros([n_a,n_z],'gpuArray');
jequaloneDistNum(1,:)=shiftdim(z_grid./sum(z_grid),-1); % must match CoreStationaryGE_j1dist exactly
jequaloneDistFn=@(a_grid,z_grid,n_a,n_z) CoreStationaryGE_j1dist(a_grid,z_grid,n_a,n_z);
[~,GEcondnsJ1num]=HeteroAgentStationaryEqm_MixHorz_PType(n_d, n_a, n_z, N_jmix, Names_i, n_p, pi_z, d_grid, a_grid, z_grid, jequaloneDistNum, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames,heteroagentoptions0, simoptionsJ, vfoptions);
[~,GEcondnsJ1fn]=HeteroAgentStationaryEqm_MixHorz_PType(n_d, n_a, n_z, N_jmix, Names_i, n_p, pi_z, d_grid, a_grid, z_grid, jequaloneDistFn, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames,heteroagentoptions0, simoptionsJ, vfoptions);

%% J2: jequaloneDist as a struct with a field for the finite-horizon type ONLY
% The natural way to write it with mixed horizons: the infinite-horizon type has no newborns. Once as
% a matrix and once as a function; both must agree with J1's matrix run.
jequaloneDistStructNum.fhorz=jequaloneDistNum;
jequaloneDistStructFn.fhorz=jequaloneDistFn;
[~,GEcondnsJ2num]=HeteroAgentStationaryEqm_MixHorz_PType(n_d, n_a, n_z, N_jmix, Names_i, n_p, pi_z, d_grid, a_grid, z_grid, jequaloneDistStructNum, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames,heteroagentoptions0, simoptionsJ, vfoptions);
[~,GEcondnsJ2fn]=HeteroAgentStationaryEqm_MixHorz_PType(n_d, n_a, n_z, N_jmix, Names_i, n_p, pi_z, d_grid, a_grid, z_grid, jequaloneDistStructFn, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames,heteroagentoptions0, simoptionsJ, vfoptions);

%% Z1: shock grids determined in general eqm for BOTH types, rebuilt to exactly the baseline grid
ExogShockFn=@(rho_z,sigma_epsz,n_z_param,r,rgearing) CoreStationaryGE_zgrid(rho_z,sigma_epsz,n_z_param,r,rgearing);
vfoptionsZ1=vfoptions;
vfoptionsZ1.ExogShockFn=ExogShockFn;
simoptionsZ1=simoptions;
simoptionsZ1.ExogShockFn=ExogShockFn; % set in both, as a user would
[~,GEcondnsZ1]=HeteroAgentStationaryEqm_MixHorz_PType(n_d, n_a, n_z, N_jmix, Names_i, n_p, pi_z, d_grid, a_grid, z_grid, jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames,heteroagentoptions0, simoptionsZ1, vfoptionsZ1);

%% Z4a: grids in general eqm for the infinite-horizon type only (gridsinGE=[1 0])
vfoptionsZ4a=vfoptions;
vfoptionsZ4a.infhorz.ExogShockFn=ExogShockFn;
simoptionsZ4a=simoptions;
simoptionsZ4a.infhorz.ExogShockFn=ExogShockFn;
[~,GEcondnsZ4a]=HeteroAgentStationaryEqm_MixHorz_PType(n_d, n_a, n_z, N_jmix, Names_i, n_p, pi_z, d_grid, a_grid, z_grid, jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames,heteroagentoptions0, simoptionsZ4a, vfoptionsZ4a);

%% Z4b: grids in general eqm for the finite-horizon type only (gridsinGE=[0 1])
% vfoptions.fhorz already holds divideandconquer, so ExogShockFn is added alongside it
vfoptionsZ4b=vfoptions;
vfoptionsZ4b.fhorz.ExogShockFn=ExogShockFn;
simoptionsZ4b=simoptions;
simoptionsZ4b.fhorz.ExogShockFn=ExogShockFn;
[~,GEcondnsZ4b]=HeteroAgentStationaryEqm_MixHorz_PType(n_d, n_a, n_z, N_jmix, Names_i, n_p, pi_z, d_grid, a_grid, z_grid, jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames,heteroagentoptions0, simoptionsZ4b, vfoptionsZ4b);

%% Z2a: grids that genuinely move with r - confirm the variant actually bites
ParamsZ=Params;
ParamsZ.rgearing=0.5; % income risk rises with r: sigma_epsz+0.5*r
[~,GEcondnsZ2a]=HeteroAgentStationaryEqm_MixHorz_PType(n_d, n_a, n_z, N_jmix, Names_i, n_p, pi_z, d_grid, a_grid, z_grid, jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqns, ParamsZ, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames,heteroagentoptions0, simoptionsZ1, vfoptionsZ1);

%% Z2b: the staleness check - solve for real, then re-evaluate with the grids frozen at the answer
% Both types have their grids in GE here, so this covers the InfHorz rebuild and the FHorz rebuild
% inside the GE loop at once: if either were frozen at the initial guess, the two disagree.
heteroagentoptionsZ=heteroagentoptions; % a real solve, so NOT maxiter=0
heteroagentoptionsZ.fminalgo=1;
[p_eqmZ,GEcondnsZ]=HeteroAgentStationaryEqm_MixHorz_PType(n_d, n_a, n_z, N_jmix, Names_i, n_p, pi_z, d_grid, a_grid, z_grid, jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqns, ParamsZ, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames,heteroagentoptionsZ, simoptionsZ1, vfoptionsZ1);

ParamsZfrozen=ParamsZ;
ParamsZfrozen.r=p_eqmZ.r; ParamsZfrozen.Tr=p_eqmZ.Tr; ParamsZfrozen.tau_c=p_eqmZ.tau_c;
[z_gridZ,pi_zZ]=CoreStationaryGE_zgrid(ParamsZ.rho_z,ParamsZ.sigma_epsz,n_z,p_eqmZ.r,ParamsZ.rgearing);
[~,GEcondnsZfrozen]=HeteroAgentStationaryEqm_MixHorz_PType(n_d, n_a, n_z, N_jmix, Names_i, n_p, pi_zZ, d_grid, a_grid, z_gridZ, jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqns, ParamsZfrozen, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames,heteroagentoptions0, simoptions, vfoptions);

%% C1: jequaloneDist as a function (finite-horizon type only) AND the grids moving with r, together
% The newborn weights are read off z_grid, and z_grid is being rebuilt at every price, so this reaches
% the line that hands the finite-horizon type its own REBUILT user z_grid. Solve for real, then
% re-evaluate with the grids frozen at the answer.
simoptionsC=simoptionsZ1;
simoptionsC.a_grid=a_grid;
simoptionsC.z_grid=z_grid;
[p_eqmC,GEcondnsC]=HeteroAgentStationaryEqm_MixHorz_PType(n_d, n_a, n_z, N_jmix, Names_i, n_p, pi_z, d_grid, a_grid, z_grid, jequaloneDistStructFn, ReturnFn, FnsToEvaluate, GeneralEqmEqns, ParamsZ, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames,heteroagentoptionsZ, simoptionsC, vfoptionsZ1);

ParamsCfrozen=ParamsZ;
ParamsCfrozen.r=p_eqmC.r; ParamsCfrozen.Tr=p_eqmC.Tr; ParamsCfrozen.tau_c=p_eqmC.tau_c;
[z_gridC,pi_zC]=CoreStationaryGE_zgrid(ParamsZ.rho_z,ParamsZ.sigma_epsz,n_z,p_eqmC.r,ParamsZ.rgearing);
simoptionsCfrozen=simoptions;
simoptionsCfrozen.a_grid=a_grid;
simoptionsCfrozen.z_grid=z_gridC; % the frozen grid, so jequaloneDist reads its weights off that
[~,GEcondnsCfrozen]=HeteroAgentStationaryEqm_MixHorz_PType(n_d, n_a, n_z, N_jmix, Names_i, n_p, pi_zC, d_grid, a_grid, z_gridC, jequaloneDistStructFn, ReturnFn, FnsToEvaluate, GeneralEqmEqns, ParamsCfrozen, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames,heteroagentoptions0, simoptionsCfrozen, vfoptions);

%% Compare
dI1=max(abs([GEcondnsR.CapitalMarket-GEcondnsI1.CapitalMarket,GEcondnsR.GovBudget-GEcondnsI1.GovBudget,GEcondnsR.ConsTax-GEcondnsI1.ConsTax]));
dI2=max(abs([GEcondnsR.CapitalMarket-GEcondnsI2.CapitalMarket,GEcondnsR.GovBudget-GEcondnsI2.GovBudget,GEcondnsR.ConsTax-GEcondnsI2.ConsTax]));
dI3=max(abs([GEcondnsR.CapitalMarket-GEcondnsI3.CapitalMarket,GEcondnsR.GovBudget-GEcondnsI3.GovBudget,GEcondnsR.ConsTax-GEcondnsI3.ConsTax]));
dJ1=max(abs([GEcondnsJ1num.CapitalMarket-GEcondnsJ1fn.CapitalMarket,GEcondnsJ1num.GovBudget-GEcondnsJ1fn.GovBudget,GEcondnsJ1num.ConsTax-GEcondnsJ1fn.ConsTax]));
dJ2num=max(abs([GEcondnsJ1num.CapitalMarket-GEcondnsJ2num.CapitalMarket,GEcondnsJ1num.GovBudget-GEcondnsJ2num.GovBudget,GEcondnsJ1num.ConsTax-GEcondnsJ2num.ConsTax]));
dJ2fn=max(abs([GEcondnsJ1num.CapitalMarket-GEcondnsJ2fn.CapitalMarket,GEcondnsJ1num.GovBudget-GEcondnsJ2fn.GovBudget,GEcondnsJ1num.ConsTax-GEcondnsJ2fn.ConsTax]));
dJR=max(abs([GEcondnsR.CapitalMarket-GEcondnsJ1num.CapitalMarket,GEcondnsR.GovBudget-GEcondnsJ1num.GovBudget,GEcondnsR.ConsTax-GEcondnsJ1num.ConsTax]));
dZ1=max(abs([GEcondnsR.CapitalMarket-GEcondnsZ1.CapitalMarket,GEcondnsR.GovBudget-GEcondnsZ1.GovBudget,GEcondnsR.ConsTax-GEcondnsZ1.ConsTax]));
dZ4a=max(abs([GEcondnsR.CapitalMarket-GEcondnsZ4a.CapitalMarket,GEcondnsR.GovBudget-GEcondnsZ4a.GovBudget,GEcondnsR.ConsTax-GEcondnsZ4a.ConsTax]));
dZ4b=max(abs([GEcondnsR.CapitalMarket-GEcondnsZ4b.CapitalMarket,GEcondnsR.GovBudget-GEcondnsZ4b.GovBudget,GEcondnsR.ConsTax-GEcondnsZ4b.ConsTax]));
dZ2a=max(abs([GEcondnsR.CapitalMarket-GEcondnsZ2a.CapitalMarket,GEcondnsR.GovBudget-GEcondnsZ2a.GovBudget,GEcondnsR.ConsTax-GEcondnsZ2a.ConsTax]));
dZ2b=max(abs([GEcondnsZ.CapitalMarket-GEcondnsZfrozen.CapitalMarket,GEcondnsZ.GovBudget-GEcondnsZfrozen.GovBudget,GEcondnsZ.ConsTax-GEcondnsZfrozen.ConsTax]));
dC1=max(abs([GEcondnsC.CapitalMarket-GEcondnsCfrozen.CapitalMarket,GEcondnsC.GovBudget-GEcondnsCfrozen.GovBudget,GEcondnsC.ConsTax-GEcondnsCfrozen.ConsTax]));

fprintf('\n=== MixHorz PType: intermediateEqns, jequaloneDist forms, shock grids in GE ===\n')
fprintf('GE conditions at the initial prices, mixed economy: CapitalMarket=%.6e GovBudget=%.6e ConsTax=%.6e \n',GEcondnsR.CapitalMarket,GEcondnsR.GovBudget,GEcondnsR.ConsTax)
fprintf('intermediateEqns, wage as an intermediate, this should be zero: %.3e \n',dI1)
fprintf('intermediateEqns, one intermediate consuming another, this should be zero: %.3e \n',dI2)
fprintf('intermediateEqns, an intermediate consuming an AggVar, this should be zero: %.3e \n',dI3)
fprintf('jequaloneDist as a function vs the same distribution as a matrix, this should be zero: %.3e \n',dJ1)
fprintf('jequaloneDist as a struct for the finite-horizon type only, matrix, vs one matrix for all, this should be zero: %.3e \n',dJ2num)
fprintf('jequaloneDist as a struct for the finite-horizon type only, function, vs one matrix for all, this should be zero: %.3e \n',dJ2fn)
fprintf('newborns weighted by z vs by the stationary dist of pi_z, this should NOT be zero: %.3e \n',dJR)
fprintf('pi_z in GE for both ptypes, rebuilt to the same grid, this should be zero: %.3e \n',dZ1)
fprintf('pi_z in GE for the infinite-horizon ptype only (gridsinGE=[1 0]), this should be zero: %.3e \n',dZ4a)
fprintf('pi_z in GE for the finite-horizon ptype only (gridsinGE=[0 1]), this should be zero: %.3e \n',dZ4b)
fprintf('pi_z in GE, grids geared to r, this should NOT be zero: %.3e \n',dZ2a)
fprintf('  (that solve landed at r=%.6f Tr=%.6f tau_c=%.6f) \n',p_eqmZ.r,p_eqmZ.Tr,p_eqmZ.tau_c)
fprintf('pi_z in GE, solver grids vs grids frozen at its own answer, this should be zero: %.3e \n',dZ2b)
fprintf('  (the jequaloneDist-as-a-function solve landed at r=%.6f Tr=%.6f tau_c=%.6f) \n',p_eqmC.r,p_eqmC.Tr,p_eqmC.tau_c)
fprintf('jequaloneDist as a function with the grids geared to r, frozen-grid check, this should be zero: %.3e \n',dC1)

output.GEcondnsR=GEcondnsR;
output.GEcondnsI1=GEcondnsI1;
output.GEcondnsI2=GEcondnsI2;
output.GEcondnsI3=GEcondnsI3;
output.GEcondnsJ1num=GEcondnsJ1num;
output.GEcondnsJ1fn=GEcondnsJ1fn;
output.GEcondnsJ2num=GEcondnsJ2num;
output.GEcondnsJ2fn=GEcondnsJ2fn;
output.GEcondnsZ1=GEcondnsZ1;
output.GEcondnsZ4a=GEcondnsZ4a;
output.GEcondnsZ4b=GEcondnsZ4b;
output.GEcondnsZ2a=GEcondnsZ2a;
output.GEcondnsZ=GEcondnsZ;
output.GEcondnsZfrozen=GEcondnsZfrozen;
output.GEcondnsC=GEcondnsC;
output.GEcondnsCfrozen=GEcondnsCfrozen;
output.p_eqmZ=p_eqmZ;
output.p_eqmC=p_eqmC;

end

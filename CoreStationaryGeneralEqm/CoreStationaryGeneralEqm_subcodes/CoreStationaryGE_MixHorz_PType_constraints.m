function output=CoreStationaryGE_MixHorz_PType_constraints(jequaloneDist,AgeWeightParamNames,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,GEPriceParamNames,heteroagentoptions,simoptions,vfoptions)
% MixHorz stationary GE (one infinite-horizon and one finite-horizon permanent type, the economy of
% CoreStationaryGE_MixHorz_PType_fminalgo): the parameter-constraint sweep of
% CoreStationaryGE_FHorz_PType_constraints, on HeteroAgentStationaryEqm_MixHorz_PType. Solve
% unconstrained, then re-solve with
%   constrainpositive on Tr (three times: constrainpositivemethod left unset, set explicitly to
%                     'softplus', and set to 'log'. Unset IS softplus since 2026-09-12, so the first
%                     two must agree exactly; they are compared on runs stopped by maxiter=20, since
%                     an exact identity holds along the whole path. 'log' must reach the same
%                     equilibrium, less accurately, and must DIFFER from softplus: an exact zero there
%                     means the option never reached this solver)
%   all three at once: constrain0to1 on r, constrainpositive on Tr, constrainAtoB on tau_c in [0,1]
% The equilibrium is interior, so every constrained solve must reproduce the unconstrained answer.
% As in the other families since 2026-10-09, the single constrain0to1 and constrainAtoB solves are
% left out: 'all three at once' puts both transforms through a full solve.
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

% All solves here use fminalgo=1 (so any difference is due to the constraint transform only)
heteroagentoptions.fminalgo=1;

%% Unconstrained reference
[p_eqm0,GEcondns0]=HeteroAgentStationaryEqm_MixHorz_PType(n_d, n_a, n_z, N_jmix, Names_i, n_p, pi_z, d_grid, a_grid, z_grid, jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames,heteroagentoptions, simoptions, vfoptions);

%% constrainpositive on Tr (constrainpositivemethod left unset, so this is the default)
heteroagentoptionsB=heteroagentoptions;
heteroagentoptionsB.constrainpositive={'Tr'};
[p_eqmB,GEcondnsB]=HeteroAgentStationaryEqm_MixHorz_PType(n_d, n_a, n_z, N_jmix, Names_i, n_p, pi_z, d_grid, a_grid, z_grid, jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames,heteroagentoptionsB, simoptions, vfoptions);

%% constrainpositive on Tr: default vs softplus requested explicitly, both stopped by maxiter=20
% Must agree EXACTLY: what this checks is that the default in this solver's own option handling has
% not silently reverted to log. See CoreStationaryGE_FHorz_PType_constraints.
heteroagentoptionsB1=heteroagentoptions;
heteroagentoptionsB1.constrainpositive={'Tr'};
heteroagentoptionsB1.maxiter=20;
[p_eqmB1,~]=HeteroAgentStationaryEqm_MixHorz_PType(n_d, n_a, n_z, N_jmix, Names_i, n_p, pi_z, d_grid, a_grid, z_grid, jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames,heteroagentoptionsB1, simoptions, vfoptions);
heteroagentoptionsB2=heteroagentoptionsB1;
heteroagentoptionsB2.constrainpositivemethod='softplus';
[p_eqmB2,~]=HeteroAgentStationaryEqm_MixHorz_PType(n_d, n_a, n_z, N_jmix, Names_i, n_p, pi_z, d_grid, a_grid, z_grid, jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames,heteroagentoptionsB2, simoptions, vfoptions);

%% constrainpositive on Tr, with log requested explicitly
% log is known to be the worse transform on this model (InfHorz came out at 5.3e-2, FHorz at 4.7e-6),
% so its threshold is deliberately loose and the ratio of the two errors is printed. With an InfHorz
% type in the economy, expect something between those two.
heteroagentoptionsB3=heteroagentoptions;
heteroagentoptionsB3.constrainpositive={'Tr'};
heteroagentoptionsB3.constrainpositivemethod='log';
[p_eqmB3,GEcondnsB3]=HeteroAgentStationaryEqm_MixHorz_PType(n_d, n_a, n_z, N_jmix, Names_i, n_p, pi_z, d_grid, a_grid, z_grid, jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames,heteroagentoptionsB3, simoptions, vfoptions);

%% all three constraints at once
heteroagentoptionsD=heteroagentoptions;
heteroagentoptionsD.constrain0to1={'r'};
heteroagentoptionsD.constrainpositive={'Tr'};
heteroagentoptionsD.constrainAtoB={'tau_c'};
heteroagentoptionsD.constrainAtoBlimits.tau_c=[0,1];
[p_eqmD,GEcondnsD]=HeteroAgentStationaryEqm_MixHorz_PType(n_d, n_a, n_z, N_jmix, Names_i, n_p, pi_z, d_grid, a_grid, z_grid, jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames,heteroagentoptionsD, simoptions, vfoptions);

%% Compare each constrained solve to the unconstrained reference
fprintf('\n=== MixHorz PType: parameter-constraint invariance ===\n')
fprintf('unconstrained:        r=%.6f Tr=%.6f tau_c=%.6f \n',p_eqm0.r,p_eqm0.Tr,p_eqm0.tau_c)
fprintf('constrainpos default: r=%.6f Tr=%.6f tau_c=%.6f \n',p_eqmB.r,p_eqmB.Tr,p_eqmB.tau_c)
fprintf('constrainpos default,  stopped by maxiter=20: r=%.6f Tr=%.6f tau_c=%.6f \n',p_eqmB1.r,p_eqmB1.Tr,p_eqmB1.tau_c)
fprintf('constrainpos softplus, stopped by maxiter=20: r=%.6f Tr=%.6f tau_c=%.6f \n',p_eqmB2.r,p_eqmB2.Tr,p_eqmB2.tau_c)
fprintf('constrainpos log:     r=%.6f Tr=%.6f tau_c=%.6f \n',p_eqmB3.r,p_eqmB3.Tr,p_eqmB3.tau_c)
fprintf('constrain all three:  r=%.6f Tr=%.6f tau_c=%.6f \n',p_eqmD.r,p_eqmD.Tr,p_eqmD.tau_c)
dB=max(abs([p_eqm0.r-p_eqmB.r,p_eqm0.Tr-p_eqmB.Tr,p_eqm0.tau_c-p_eqmB.tau_c]));
dB1B2=max(abs([p_eqmB1.r-p_eqmB2.r,p_eqmB1.Tr-p_eqmB2.Tr,p_eqmB1.tau_c-p_eqmB2.tau_c]));
dB3=max(abs([p_eqm0.r-p_eqmB3.r,p_eqm0.Tr-p_eqmB3.Tr,p_eqm0.tau_c-p_eqmB3.tau_c]));
dBB3=max(abs([p_eqmB.r-p_eqmB3.r,p_eqmB.Tr-p_eqmB3.Tr,p_eqmB.tau_c-p_eqmB3.tau_c]));
dD=max(abs([p_eqm0.r-p_eqmD.r,p_eqm0.Tr-p_eqmD.Tr,p_eqm0.tau_c-p_eqmD.tau_c]));
fprintf('constrainpositive on Tr, default method, this should be near zero: %.8f \n',dB)
fprintf('constrainpositive on Tr, default vs softplus requested explicitly (both stopped by maxiter=20), this should be zero: %.3e \n',dB1B2)
fprintf('constrainpositive on Tr with log, this should be near zero (loose: log is the worse transform on this model): %.8f \n',dB3)
fprintf('  ratio of the log error to the softplus error, log is expected to be the larger: %.1f \n',dB3/dB)
fprintf('log vs softplus (the default), this should NOT be zero: %.3e \n',dBB3)
fprintf('constrain all three, this should be near zero: %.8f \n',dD)

output.p_eqm0=p_eqm0;
output.p_eqmB=p_eqmB;
output.p_eqmB1=p_eqmB1;
output.p_eqmB2=p_eqmB2;
output.p_eqmB3=p_eqmB3;
output.p_eqmD=p_eqmD;

output.GEcondns0=GEcondns0;
output.GEcondnsB=GEcondnsB;
output.GEcondnsB3=GEcondnsB3;
output.GEcondnsD=GEcondnsD;

end

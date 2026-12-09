function output=CoreInfHorzTPath_ReturnFnLags(T,PricePath,ParamPath,n_a,n_a_GE,n_z,a_grid,a_grid_GE,z_grid,pi_z,Params,DiscountFactorParamNames,transpathoptionsbaseline,vfoptionsbaseline,simoptionsbaseline,vfoptionsbaseline_semiz,simoptionsbaseline_semiz,n_d2_semiz,d2_grid_semiz)
% _tminus1 in the ReturnFn, and _tplus1 in the discount factor, on an InfHorz transition path.
% WRITTEN 2026-12-03, TEST-FIRST, against stage 1 of the ReturnFn/discount factor lags (InfHorz without PType).
%
% THE RULES BEING CHECKED
%   ReturnFn: <name>_tminus1 of a price or ParamPath parameter is the value in period t-1, and
%     transpathoptions.initialvalues.<name> in period 1. The ReturnFn can NOT use _tplus1 (refused).
%   Discount factor (DiscountFactorParamNames): <name>_tplus1 of a price or ParamPath parameter is the value
%     in period t+1 (at t=T-1, period T).
%   Neither can use an aggregate variable (refused), and a _tminus1 needs its initial value (refused without).
%
% THE METHOD, as in CoreInfHorzTPath_tminus1tplus1: each lag/lead is checked against an ORACLE that does the
% shift by hand, a ParamPath entry of its own (rlag=[initialvalue, r(1:T-1)]) read by the same function. The
% two must be IDENTICAL. And each check reports, for scale, what the UNLAGGED version gives, which must NOT be
% zero, or the identity compared two things that were never different.
%
% TWO PLACES THE VALUE FN IS SOLVED ON A PATH, both checked:
%   ValueFnOnTransPath_InfHorz: VPath and PolicyPath, directly.
%   Inside TransitionPath_InfHorz (TransitionPath_InfHorz_substeps_Step1_ValueFnIter and its _SemiExo variant):
%     through the evaluate-only probe (factor=0, maxiter=1, so no price moves), whose GE condition is just the
%     aggregate assets path. That path is produced by the policies Step1 computed, so a wrong lag there shows.
%
% Step1 has one backward loop per shock structure, so the lagged ReturnFn is checked in each: (A) no z no e,
% (B) z, (C) e, (D) z and e, (E) semiz (with z), and (F) z and (G) z and e with grid interpolation.
% (H) the discount factor _tplus1, of a ParamPath parameter and of a price, with and without grid interpolation.
% (I) a real general eqm path whose only lag is in the ReturnFn, solved by Anderson; the answer re-evaluated
%     with the oracle built from it must give back exactly the conditions Anderson returned.
% (J) quasi-Newton FullJacobian: the triangular build (which restarts the backward pass at the perturbed
%     period) must give the same answer as the plain loop. With a ReturnFn _tminus1 the period after the
%     perturbed one also reads the perturbed price, so a restart one period too early is a wrong Jacobian.
% (K) the refusals.
% No ExpAsset: the InfHorz ExpAsset transition path is only implemented with z, and this bank has no ExpAsset
% model; its Step1 got the same lines, copied unchanged.

%% The initial values, deliberately not equal to period 1 of anything, so that period 1 tests them
initialvalues.r=0.04;      % PricePath.r(1) is 0.03
initialvalues.w=1.2;       % ParamPath.w(1) is 1.1

%% The oracles: the shifted series, as ParamPath entries of their own
ParamPathO=ParamPath;
ParamPathO.rlag=[initialvalues.r, PricePath.r(1:T-1)];
ParamPathO.wlag=[initialvalues.w, ParamPath.w(1:T-1)];
% A discount factor adjustment on the ParamPath, and a price that is a discount factor adjustment, and their leads
ParamPathO.betaadj=[linspace(0.99,1.01,floor(T/2)),1.01*ones(1,T-floor(T/2))];
ParamPathO.betaadjlead=[ParamPathO.betaadj(2:T), ParamPathO.betaadj(T)]; % the last entry is never read
PricePathQ=PricePath;
PricePathQ.q=[linspace(1.02,0.98,floor(T/2)),0.98*ones(1,T-floor(T/2))];
ParamPathO.qlead=[PricePathQ.q(2:T), PricePathQ.q(T)];

% Every name a ReturnFn or discount factor reads has to be in Params (ReturnFnParamNamesFn checks the ReturnFn
% ones), except a ReturnFn _tminus1 of a price or ParamPath parameter, which the path sets (from
% transpathoptions.initialvalues in period 1); the values are those of period 1. Only the stationary solve for
% V_final reads them, and it uses the unlagged ReturnFn and beta alone.
Params.rlag=ParamPathO.rlag(1);
Params.wlag=ParamPathO.wlag(1);
Params.betaadj=ParamPathO.betaadj(1);
Params.betaadj_tplus1=ParamPathO.betaadj(2);
Params.betaadjlead=ParamPathO.betaadjlead(1);
Params.q=PricePathQ.q(1);
Params.q_tplus1=PricePathQ.q(2);
Params.qlead=ParamPathO.qlead(1);
Params.r_tplus1=PricePath.r(2); % only for the refusal (K1), which has to get past ReturnFnParamNamesFn
Params.assets_tminus1=1;        % only for the refusal (K4)

% ValueFnOnTransPath_InfHorz takes its initial values from transpathoptions
transpathoptionsV=transpathoptionsbaseline;
transpathoptionsV.initialvalues=initialvalues;

% The evaluate-only probe. factor=0, so no price can move and the conditions come back at the path that went in.
transpathoptionsE=transpathoptionsbaseline;
transpathoptionsE.maxiter=1;
transpathoptionsE.GEnewprice=2;
transpathoptionsE.GEnewprice2.howtoupdate={'g','r',0,0};
transpathoptionsE.initialvalues=initialvalues;
transpathoptionsE.verbose=0;
GeneralEqmEqnsP.g=@(assets) assets;
% The same probe with the price q as well (it needs a condition and an update rule of its own)
transpathoptionsEQ=transpathoptionsE;
transpathoptionsEQ.GEnewprice2.howtoupdate={'g','r',0,0; 'g2','q',0,0};
GeneralEqmEqnsPQ.g=@(assets) assets;
GeneralEqmEqnsPQ.g2=@(q) q;

fprintf('NOTE: the probe runs the solver at maxiter=1 purely to evaluate the GE conditions at a given path, so each \n')
fprintf('      call emits an expected "reached maxiter (1) without convergence" warning. \n')

%% (A) no z, no e
n_d=0; d_grid=[];
n_zA=0; z_gridA=[]; pi_zA=[];
vfoptions=struct();
simoptions=struct();
ReturnFnL=@(aprime,a,r_tminus1,w_tminus1,sigma) ReturnFn_nod_noz_noe_nosemiz(aprime,a,r_tminus1,w_tminus1,sigma);
ReturnFnO=@(aprime,a,rlag,wlag,sigma) ReturnFn_nod_noz_noe_nosemiz(aprime,a,rlag,wlag,sigma);
ReturnFnU=@(aprime,a,r,w,sigma) ReturnFn_nod_noz_noe_nosemiz(aprime,a,r,w,sigma);
FnsToEvaluate=struct();
FnsToEvaluate.assets=@(aprime,a) a;
[V_final,Policy_final]=ValueFnIter_InfHorz(n_d,n_a,n_zA,d_grid,a_grid,z_gridA,pi_zA,ReturnFnU,Params,DiscountFactorParamNames,[],vfoptions);
AgentDist_initial=StationaryDist_InfHorz(Policy_final,n_d,n_a,n_zA,pi_zA,simoptions,Params,[]);
[VPathL,PolicyPathL]=ValueFnOnTransPath_InfHorz(PricePath, ParamPathO, T, V_final, Policy_final, Params, n_d,n_a,n_zA, d_grid,a_grid,z_gridA, pi_zA, DiscountFactorParamNames, ReturnFnL, transpathoptionsV, vfoptions);
[VPathO,PolicyPathO]=ValueFnOnTransPath_InfHorz(PricePath, ParamPathO, T, V_final, Policy_final, Params, n_d,n_a,n_zA, d_grid,a_grid,z_gridA, pi_zA, DiscountFactorParamNames, ReturnFnO, transpathoptionsV, vfoptions);
[VPathU,~]=ValueFnOnTransPath_InfHorz(PricePath, ParamPathO, T, V_final, Policy_final, Params, n_d,n_a,n_zA, d_grid,a_grid,z_gridA, pi_zA, DiscountFactorParamNames, ReturnFnU, transpathoptionsV, vfoptions);
fprintf('ReturnFn lags (A) noz noe: ValueFnOnTransPath, r_tminus1 and w_tminus1 vs the shifted paths, this should be zero, V: %.3e, Policy: %.3e \n',max(abs(VPathL(:)-VPathO(:))),max(abs(PolicyPathL(:)-PolicyPathO(:))))
fprintf('ReturnFn lags (A) noz noe: ValueFnOnTransPath, for scale, lagged vs unlagged V, should NOT be zero: %.3e \n',max(abs(VPathL(:)-VPathU(:))))
[~,GEL]=TransitionPath_InfHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, n_d,n_a,n_zA, d_grid,a_grid,z_gridA, pi_zA, ReturnFnL, FnsToEvaluate, GeneralEqmEqnsP, Params, DiscountFactorParamNames, transpathoptionsE, simoptions, vfoptions, []);
[~,GEO]=TransitionPath_InfHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, n_d,n_a,n_zA, d_grid,a_grid,z_gridA, pi_zA, ReturnFnO, FnsToEvaluate, GeneralEqmEqnsP, Params, DiscountFactorParamNames, transpathoptionsE, simoptions, vfoptions, []);
[~,GEU]=TransitionPath_InfHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, n_d,n_a,n_zA, d_grid,a_grid,z_gridA, pi_zA, ReturnFnU, FnsToEvaluate, GeneralEqmEqnsP, Params, DiscountFactorParamNames, transpathoptionsE, simoptions, vfoptions, []);
fprintf('ReturnFn lags (A) noz noe: TransitionPath (Step1), assets path, lagged vs the shifted paths, this should be zero: %.3e \n',max(abs(GEL.g-GEO.g)))
fprintf('ReturnFn lags (A) noz noe: TransitionPath (Step1), for scale, lagged vs unlagged assets path, should NOT be zero: %.3e \n',max(abs(GEL.g-GEU.g)))

%% (B) z
n_d=0; d_grid=[];
vfoptions=struct();
simoptions=struct();
ReturnFnL=@(aprime,a,z,r_tminus1,w_tminus1,sigma) ReturnFn_nod_z_noe_nosemiz(aprime,a,z,r_tminus1,w_tminus1,sigma);
ReturnFnO=@(aprime,a,z,rlag,wlag,sigma) ReturnFn_nod_z_noe_nosemiz(aprime,a,z,rlag,wlag,sigma);
ReturnFnU=@(aprime,a,z,r,w,sigma) ReturnFn_nod_z_noe_nosemiz(aprime,a,z,r,w,sigma);
FnsToEvaluate=struct();
FnsToEvaluate.assets=@(aprime,a,z) a;
[V_final,Policy_final]=ValueFnIter_InfHorz(n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z,ReturnFnU,Params,DiscountFactorParamNames,[],vfoptions);
AgentDist_initial=StationaryDist_InfHorz(Policy_final,n_d,n_a,n_z,pi_z,simoptions,Params,[]);
[VPathL,PolicyPathL]=ValueFnOnTransPath_InfHorz(PricePath, ParamPathO, T, V_final, Policy_final, Params, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFnL, transpathoptionsV, vfoptions);
[VPathO,PolicyPathO]=ValueFnOnTransPath_InfHorz(PricePath, ParamPathO, T, V_final, Policy_final, Params, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFnO, transpathoptionsV, vfoptions);
[VPathU,~]=ValueFnOnTransPath_InfHorz(PricePath, ParamPathO, T, V_final, Policy_final, Params, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFnU, transpathoptionsV, vfoptions);
fprintf('ReturnFn lags (B) z: ValueFnOnTransPath, r_tminus1 and w_tminus1 vs the shifted paths, this should be zero, V: %.3e, Policy: %.3e \n',max(abs(VPathL(:)-VPathO(:))),max(abs(PolicyPathL(:)-PolicyPathO(:))))
fprintf('ReturnFn lags (B) z: ValueFnOnTransPath, for scale, lagged vs unlagged V, should NOT be zero: %.3e \n',max(abs(VPathL(:)-VPathU(:))))
[~,GEL]=TransitionPath_InfHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, ReturnFnL, FnsToEvaluate, GeneralEqmEqnsP, Params, DiscountFactorParamNames, transpathoptionsE, simoptions, vfoptions, []);
[~,GEO]=TransitionPath_InfHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, ReturnFnO, FnsToEvaluate, GeneralEqmEqnsP, Params, DiscountFactorParamNames, transpathoptionsE, simoptions, vfoptions, []);
[~,GEU]=TransitionPath_InfHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, ReturnFnU, FnsToEvaluate, GeneralEqmEqnsP, Params, DiscountFactorParamNames, transpathoptionsE, simoptions, vfoptions, []);
fprintf('ReturnFn lags (B) z: TransitionPath (Step1), assets path, lagged vs the shifted paths, this should be zero: %.3e \n',max(abs(GEL.g-GEO.g)))
fprintf('ReturnFn lags (B) z: TransitionPath (Step1), for scale, lagged vs unlagged assets path, should NOT be zero: %.3e \n',max(abs(GEL.g-GEU.g)))
% Kept for (H), (I) and (J), which are on this model
V_finalB=V_final; Policy_finalB=Policy_final; AgentDist_initialB=AgentDist_initial;
ReturnFnLB=ReturnFnL; ReturnFnUB=ReturnFnU; FnsToEvaluateB=FnsToEvaluate;

%% (C) e
n_d=0; d_grid=[];
n_zC=0; z_gridC=[]; pi_zC=[];
vfoptions=struct();
vfoptions.n_e=vfoptionsbaseline.n_e;
vfoptions.e_grid=vfoptionsbaseline.e_grid;
vfoptions.pi_e=vfoptionsbaseline.pi_e;
simoptions=struct();
simoptions.n_e=simoptionsbaseline.n_e;
simoptions.e_grid=simoptionsbaseline.e_grid;
simoptions.pi_e=simoptionsbaseline.pi_e;
ReturnFnL=@(aprime,a,e,r_tminus1,w_tminus1,sigma) ReturnFn_nod_noz_e_nosemiz(aprime,a,e,r_tminus1,w_tminus1,sigma);
ReturnFnO=@(aprime,a,e,rlag,wlag,sigma) ReturnFn_nod_noz_e_nosemiz(aprime,a,e,rlag,wlag,sigma);
ReturnFnU=@(aprime,a,e,r,w,sigma) ReturnFn_nod_noz_e_nosemiz(aprime,a,e,r,w,sigma);
FnsToEvaluate=struct();
FnsToEvaluate.assets=@(aprime,a,e) a;
[V_final,Policy_final]=ValueFnIter_InfHorz(n_d,n_a,n_zC,d_grid,a_grid,z_gridC,pi_zC,ReturnFnU,Params,DiscountFactorParamNames,[],vfoptions);
AgentDist_initial=StationaryDist_InfHorz(Policy_final,n_d,n_a,n_zC,pi_zC,simoptions,Params,[]);
[VPathL,PolicyPathL]=ValueFnOnTransPath_InfHorz(PricePath, ParamPathO, T, V_final, Policy_final, Params, n_d,n_a,n_zC, d_grid,a_grid,z_gridC, pi_zC, DiscountFactorParamNames, ReturnFnL, transpathoptionsV, vfoptions);
[VPathO,PolicyPathO]=ValueFnOnTransPath_InfHorz(PricePath, ParamPathO, T, V_final, Policy_final, Params, n_d,n_a,n_zC, d_grid,a_grid,z_gridC, pi_zC, DiscountFactorParamNames, ReturnFnO, transpathoptionsV, vfoptions);
[VPathU,~]=ValueFnOnTransPath_InfHorz(PricePath, ParamPathO, T, V_final, Policy_final, Params, n_d,n_a,n_zC, d_grid,a_grid,z_gridC, pi_zC, DiscountFactorParamNames, ReturnFnU, transpathoptionsV, vfoptions);
fprintf('ReturnFn lags (C) e: ValueFnOnTransPath, r_tminus1 and w_tminus1 vs the shifted paths, this should be zero, V: %.3e, Policy: %.3e \n',max(abs(VPathL(:)-VPathO(:))),max(abs(PolicyPathL(:)-PolicyPathO(:))))
fprintf('ReturnFn lags (C) e: ValueFnOnTransPath, for scale, lagged vs unlagged V, should NOT be zero: %.3e \n',max(abs(VPathL(:)-VPathU(:))))
[~,GEL]=TransitionPath_InfHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, n_d,n_a,n_zC, d_grid,a_grid,z_gridC, pi_zC, ReturnFnL, FnsToEvaluate, GeneralEqmEqnsP, Params, DiscountFactorParamNames, transpathoptionsE, simoptions, vfoptions, []);
[~,GEO]=TransitionPath_InfHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, n_d,n_a,n_zC, d_grid,a_grid,z_gridC, pi_zC, ReturnFnO, FnsToEvaluate, GeneralEqmEqnsP, Params, DiscountFactorParamNames, transpathoptionsE, simoptions, vfoptions, []);
[~,GEU]=TransitionPath_InfHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, n_d,n_a,n_zC, d_grid,a_grid,z_gridC, pi_zC, ReturnFnU, FnsToEvaluate, GeneralEqmEqnsP, Params, DiscountFactorParamNames, transpathoptionsE, simoptions, vfoptions, []);
fprintf('ReturnFn lags (C) e: TransitionPath (Step1), assets path, lagged vs the shifted paths, this should be zero: %.3e \n',max(abs(GEL.g-GEO.g)))
fprintf('ReturnFn lags (C) e: TransitionPath (Step1), for scale, lagged vs unlagged assets path, should NOT be zero: %.3e \n',max(abs(GEL.g-GEU.g)))

%% (D) z and e
n_d=0; d_grid=[];
vfoptions=struct();
vfoptions.n_e=vfoptionsbaseline.n_e;
vfoptions.e_grid=vfoptionsbaseline.e_grid;
vfoptions.pi_e=vfoptionsbaseline.pi_e;
simoptions=struct();
simoptions.n_e=simoptionsbaseline.n_e;
simoptions.e_grid=simoptionsbaseline.e_grid;
simoptions.pi_e=simoptionsbaseline.pi_e;
ReturnFnL=@(aprime,a,z,e,r_tminus1,w_tminus1,sigma) ReturnFn_nod_z_e_nosemiz(aprime,a,z,e,r_tminus1,w_tminus1,sigma);
ReturnFnO=@(aprime,a,z,e,rlag,wlag,sigma) ReturnFn_nod_z_e_nosemiz(aprime,a,z,e,rlag,wlag,sigma);
ReturnFnU=@(aprime,a,z,e,r,w,sigma) ReturnFn_nod_z_e_nosemiz(aprime,a,z,e,r,w,sigma);
FnsToEvaluate=struct();
FnsToEvaluate.assets=@(aprime,a,z,e) a;
[V_final,Policy_final]=ValueFnIter_InfHorz(n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z,ReturnFnU,Params,DiscountFactorParamNames,[],vfoptions);
AgentDist_initial=StationaryDist_InfHorz(Policy_final,n_d,n_a,n_z,pi_z,simoptions,Params,[]);
[VPathL,PolicyPathL]=ValueFnOnTransPath_InfHorz(PricePath, ParamPathO, T, V_final, Policy_final, Params, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFnL, transpathoptionsV, vfoptions);
[VPathO,PolicyPathO]=ValueFnOnTransPath_InfHorz(PricePath, ParamPathO, T, V_final, Policy_final, Params, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFnO, transpathoptionsV, vfoptions);
[VPathU,~]=ValueFnOnTransPath_InfHorz(PricePath, ParamPathO, T, V_final, Policy_final, Params, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFnU, transpathoptionsV, vfoptions);
fprintf('ReturnFn lags (D) z and e: ValueFnOnTransPath, r_tminus1 and w_tminus1 vs the shifted paths, this should be zero, V: %.3e, Policy: %.3e \n',max(abs(VPathL(:)-VPathO(:))),max(abs(PolicyPathL(:)-PolicyPathO(:))))
fprintf('ReturnFn lags (D) z and e: ValueFnOnTransPath, for scale, lagged vs unlagged V, should NOT be zero: %.3e \n',max(abs(VPathL(:)-VPathU(:))))
[~,GEL]=TransitionPath_InfHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, ReturnFnL, FnsToEvaluate, GeneralEqmEqnsP, Params, DiscountFactorParamNames, transpathoptionsE, simoptions, vfoptions, []);
[~,GEO]=TransitionPath_InfHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, ReturnFnO, FnsToEvaluate, GeneralEqmEqnsP, Params, DiscountFactorParamNames, transpathoptionsE, simoptions, vfoptions, []);
[~,GEU]=TransitionPath_InfHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, ReturnFnU, FnsToEvaluate, GeneralEqmEqnsP, Params, DiscountFactorParamNames, transpathoptionsE, simoptions, vfoptions, []);
fprintf('ReturnFn lags (D) z and e: TransitionPath (Step1), assets path, lagged vs the shifted paths, this should be zero: %.3e \n',max(abs(GEL.g-GEO.g)))
fprintf('ReturnFn lags (D) z and e: TransitionPath (Step1), for scale, lagged vs unlagged assets path, should NOT be zero: %.3e \n',max(abs(GEL.g-GEU.g)))
% Kept for (G)
vfoptionsD=vfoptions; simoptionsD=simoptions;
V_finalD=V_final; Policy_finalD=Policy_final; AgentDist_initialD=AgentDist_initial;
ReturnFnLD=ReturnFnL; ReturnFnOD=ReturnFnO; ReturnFnUD=ReturnFnU; FnsToEvaluateD=FnsToEvaluate;

%% (E) semiz (with z): TransitionPath_InfHorz_substeps_Step1_ValueFnIter_SemiExo, and the semiz loop of ValueFnOnTransPath_InfHorz
% As CoreInfHorzTPath_nod1_z_noe_semiz: the only decision variable is d2, which drives the semiz transitions.
n_d=n_d2_semiz; d_grid=d2_grid_semiz;
vfoptions=struct();
vfoptions.n_semiz=vfoptionsbaseline_semiz.n_semiz;
vfoptions.semiz_grid=vfoptionsbaseline_semiz.semiz_grid;
vfoptions.SemiExoStateFn=vfoptionsbaseline_semiz.SemiExoStateFn;
vfoptions.l_dsemiz=vfoptionsbaseline_semiz.l_dsemiz;
simoptions=struct();
simoptions.n_semiz=simoptionsbaseline_semiz.n_semiz;
simoptions.semiz_grid=simoptionsbaseline_semiz.semiz_grid;
simoptions.SemiExoStateFn=simoptionsbaseline_semiz.SemiExoStateFn;
simoptions.l_dsemiz=simoptionsbaseline_semiz.l_dsemiz;
simoptions.d_grid=d_grid;
ReturnFnL=@(d2,aprime,a,semiz,z,r_tminus1,w_tminus1,sigma,uempbenefit,searcheffortcost) ReturnFn_nod1_z_noe_semiz(d2,aprime,a,semiz,z,r_tminus1,w_tminus1,sigma,uempbenefit,searcheffortcost);
ReturnFnO=@(d2,aprime,a,semiz,z,rlag,wlag,sigma,uempbenefit,searcheffortcost) ReturnFn_nod1_z_noe_semiz(d2,aprime,a,semiz,z,rlag,wlag,sigma,uempbenefit,searcheffortcost);
ReturnFnU=@(d2,aprime,a,semiz,z,r,w,sigma,uempbenefit,searcheffortcost) ReturnFn_nod1_z_noe_semiz(d2,aprime,a,semiz,z,r,w,sigma,uempbenefit,searcheffortcost);
FnsToEvaluate=struct();
FnsToEvaluate.assets=@(d2,aprime,a,semiz,z) a;
[V_final,Policy_final]=ValueFnIter_InfHorz(n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z,ReturnFnU,Params,DiscountFactorParamNames,[],vfoptions);
AgentDist_initial=StationaryDist_InfHorz(Policy_final,n_d,n_a,n_z,pi_z,simoptions,Params,[]);
[VPathL,PolicyPathL]=ValueFnOnTransPath_InfHorz(PricePath, ParamPathO, T, V_final, Policy_final, Params, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFnL, transpathoptionsV, vfoptions);
[VPathO,PolicyPathO]=ValueFnOnTransPath_InfHorz(PricePath, ParamPathO, T, V_final, Policy_final, Params, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFnO, transpathoptionsV, vfoptions);
[VPathU,~]=ValueFnOnTransPath_InfHorz(PricePath, ParamPathO, T, V_final, Policy_final, Params, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFnU, transpathoptionsV, vfoptions);
fprintf('ReturnFn lags (E) semiz: ValueFnOnTransPath, r_tminus1 and w_tminus1 vs the shifted paths, this should be zero, V: %.3e, Policy: %.3e \n',max(abs(VPathL(:)-VPathO(:))),max(abs(PolicyPathL(:)-PolicyPathO(:))))
fprintf('ReturnFn lags (E) semiz: ValueFnOnTransPath, for scale, lagged vs unlagged V, should NOT be zero: %.3e \n',max(abs(VPathL(:)-VPathU(:))))
[~,GEL]=TransitionPath_InfHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, ReturnFnL, FnsToEvaluate, GeneralEqmEqnsP, Params, DiscountFactorParamNames, transpathoptionsE, simoptions, vfoptions, []);
[~,GEO]=TransitionPath_InfHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, ReturnFnO, FnsToEvaluate, GeneralEqmEqnsP, Params, DiscountFactorParamNames, transpathoptionsE, simoptions, vfoptions, []);
[~,GEU]=TransitionPath_InfHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, ReturnFnU, FnsToEvaluate, GeneralEqmEqnsP, Params, DiscountFactorParamNames, transpathoptionsE, simoptions, vfoptions, []);
fprintf('ReturnFn lags (E) semiz: TransitionPath (Step1 SemiExo), assets path, lagged vs the shifted paths, this should be zero: %.3e \n',max(abs(GEL.g-GEO.g)))
fprintf('ReturnFn lags (E) semiz: TransitionPath (Step1 SemiExo), for scale, lagged vs unlagged assets path, should NOT be zero: %.3e \n',max(abs(GEL.g-GEU.g)))

%% (F) z, with grid interpolation
% The lag lines sit above the call to the single-step dispatcher, so the grid interpolation layer is a
% different raw underneath the same lines: checked so a GI-only code path cannot hide a missing lag.
n_d=0; d_grid=[];
vfoptions=struct();
vfoptions.gridinterplayer=1;
vfoptions.ngridinterp=5;
simoptions=struct();
simoptions.gridinterplayer=vfoptions.gridinterplayer;
simoptions.ngridinterp=vfoptions.ngridinterp;
ReturnFnO=@(aprime,a,z,rlag,wlag,sigma) ReturnFn_nod_z_noe_nosemiz(aprime,a,z,rlag,wlag,sigma);
[V_final,Policy_final]=ValueFnIter_InfHorz(n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z,ReturnFnUB,Params,DiscountFactorParamNames,[],vfoptions);
AgentDist_initial=StationaryDist_InfHorz(Policy_final,n_d,n_a,n_z,pi_z,simoptions,Params,[]);
[VPathL,PolicyPathL]=ValueFnOnTransPath_InfHorz(PricePath, ParamPathO, T, V_final, Policy_final, Params, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFnLB, transpathoptionsV, vfoptions);
[VPathO,PolicyPathO]=ValueFnOnTransPath_InfHorz(PricePath, ParamPathO, T, V_final, Policy_final, Params, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFnO, transpathoptionsV, vfoptions);
[VPathU,~]=ValueFnOnTransPath_InfHorz(PricePath, ParamPathO, T, V_final, Policy_final, Params, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFnUB, transpathoptionsV, vfoptions);
fprintf('ReturnFn lags (F) z, GI: ValueFnOnTransPath, r_tminus1 and w_tminus1 vs the shifted paths, this should be zero, V: %.3e, Policy: %.3e \n',max(abs(VPathL(:)-VPathO(:))),max(abs(PolicyPathL(:)-PolicyPathO(:))))
fprintf('ReturnFn lags (F) z, GI: ValueFnOnTransPath, for scale, lagged vs unlagged V, should NOT be zero: %.3e \n',max(abs(VPathL(:)-VPathU(:))))
[~,GEL]=TransitionPath_InfHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, ReturnFnLB, FnsToEvaluateB, GeneralEqmEqnsP, Params, DiscountFactorParamNames, transpathoptionsE, simoptions, vfoptions, []);
[~,GEO]=TransitionPath_InfHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, ReturnFnO, FnsToEvaluateB, GeneralEqmEqnsP, Params, DiscountFactorParamNames, transpathoptionsE, simoptions, vfoptions, []);
[~,GEU]=TransitionPath_InfHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, ReturnFnUB, FnsToEvaluateB, GeneralEqmEqnsP, Params, DiscountFactorParamNames, transpathoptionsE, simoptions, vfoptions, []);
fprintf('ReturnFn lags (F) z, GI: TransitionPath (Step1), assets path, lagged vs the shifted paths, this should be zero: %.3e \n',max(abs(GEL.g-GEO.g)))
fprintf('ReturnFn lags (F) z, GI: TransitionPath (Step1), for scale, lagged vs unlagged assets path, should NOT be zero: %.3e \n',max(abs(GEL.g-GEU.g)))
vfoptionsF=vfoptions; simoptionsF=simoptions;
V_finalF=V_final; Policy_finalF=Policy_final; AgentDist_initialF=AgentDist_initial;

%% (G) z and e, with grid interpolation
n_d=0; d_grid=[];
vfoptions=vfoptionsD;
vfoptions.gridinterplayer=1;
vfoptions.ngridinterp=5;
simoptions=simoptionsD;
simoptions.gridinterplayer=vfoptions.gridinterplayer;
simoptions.ngridinterp=vfoptions.ngridinterp;
[V_final,Policy_final]=ValueFnIter_InfHorz(n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z,ReturnFnUD,Params,DiscountFactorParamNames,[],vfoptions);
AgentDist_initial=StationaryDist_InfHorz(Policy_final,n_d,n_a,n_z,pi_z,simoptions,Params,[]);
[VPathL,PolicyPathL]=ValueFnOnTransPath_InfHorz(PricePath, ParamPathO, T, V_final, Policy_final, Params, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFnLD, transpathoptionsV, vfoptions);
[VPathO,PolicyPathO]=ValueFnOnTransPath_InfHorz(PricePath, ParamPathO, T, V_final, Policy_final, Params, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFnOD, transpathoptionsV, vfoptions);
[VPathU,~]=ValueFnOnTransPath_InfHorz(PricePath, ParamPathO, T, V_final, Policy_final, Params, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFnUD, transpathoptionsV, vfoptions);
fprintf('ReturnFn lags (G) z and e, GI: ValueFnOnTransPath, r_tminus1 and w_tminus1 vs the shifted paths, this should be zero, V: %.3e, Policy: %.3e \n',max(abs(VPathL(:)-VPathO(:))),max(abs(PolicyPathL(:)-PolicyPathO(:))))
fprintf('ReturnFn lags (G) z and e, GI: ValueFnOnTransPath, for scale, lagged vs unlagged V, should NOT be zero: %.3e \n',max(abs(VPathL(:)-VPathU(:))))
[~,GEL]=TransitionPath_InfHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, ReturnFnLD, FnsToEvaluateD, GeneralEqmEqnsP, Params, DiscountFactorParamNames, transpathoptionsE, simoptions, vfoptions, []);
[~,GEO]=TransitionPath_InfHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, ReturnFnOD, FnsToEvaluateD, GeneralEqmEqnsP, Params, DiscountFactorParamNames, transpathoptionsE, simoptions, vfoptions, []);
[~,GEU]=TransitionPath_InfHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, ReturnFnUD, FnsToEvaluateD, GeneralEqmEqnsP, Params, DiscountFactorParamNames, transpathoptionsE, simoptions, vfoptions, []);
fprintf('ReturnFn lags (G) z and e, GI: TransitionPath (Step1), assets path, lagged vs the shifted paths, this should be zero: %.3e \n',max(abs(GEL.g-GEO.g)))
fprintf('ReturnFn lags (G) z and e, GI: TransitionPath (Step1), for scale, lagged vs unlagged assets path, should NOT be zero: %.3e \n',max(abs(GEL.g-GEU.g)))

%% (H) the discount factor: betaadj_tplus1 (a ParamPath parameter) and q_tplus1 (a price), on model (B), without and with GI
% The discount in period t is beta*betaadj_{t+1}*q_{t+1}. The ReturnFn is the unlagged one, so the only lead is
% in the discount factor. Oracle: the leads written out by hand. For scale: the same names unled.
DFL={'beta','betaadj_tplus1','q_tplus1'};
DFO={'beta','betaadjlead','qlead'};
DFU={'beta','betaadj','q'};
n_d=0; d_grid=[];
vfoptions=struct();
simoptions=struct();
[VPathL,PolicyPathL]=ValueFnOnTransPath_InfHorz(PricePathQ, ParamPathO, T, V_finalB, Policy_finalB, Params, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, DFL, ReturnFnUB, transpathoptionsV, vfoptions);
[VPathO,PolicyPathO]=ValueFnOnTransPath_InfHorz(PricePathQ, ParamPathO, T, V_finalB, Policy_finalB, Params, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, DFO, ReturnFnUB, transpathoptionsV, vfoptions);
[VPathU,~]=ValueFnOnTransPath_InfHorz(PricePathQ, ParamPathO, T, V_finalB, Policy_finalB, Params, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, DFU, ReturnFnUB, transpathoptionsV, vfoptions);
fprintf('Discount factor leads (H) z: ValueFnOnTransPath, betaadj_tplus1 and q_tplus1 vs the shifted paths, this should be zero, V: %.3e, Policy: %.3e \n',max(abs(VPathL(:)-VPathO(:))),max(abs(PolicyPathL(:)-PolicyPathO(:))))
fprintf('Discount factor leads (H) z: ValueFnOnTransPath, for scale, led vs unled V, should NOT be zero: %.3e \n',max(abs(VPathL(:)-VPathU(:))))
[~,GEL]=TransitionPath_InfHorz(PricePathQ, ParamPathO, T, V_finalB, AgentDist_initialB, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, ReturnFnUB, FnsToEvaluateB, GeneralEqmEqnsPQ, Params, DFL, transpathoptionsEQ, simoptions, vfoptions, []);
[~,GEO]=TransitionPath_InfHorz(PricePathQ, ParamPathO, T, V_finalB, AgentDist_initialB, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, ReturnFnUB, FnsToEvaluateB, GeneralEqmEqnsPQ, Params, DFO, transpathoptionsEQ, simoptions, vfoptions, []);
[~,GEU]=TransitionPath_InfHorz(PricePathQ, ParamPathO, T, V_finalB, AgentDist_initialB, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, ReturnFnUB, FnsToEvaluateB, GeneralEqmEqnsPQ, Params, DFU, transpathoptionsEQ, simoptions, vfoptions, []);
fprintf('Discount factor leads (H) z: TransitionPath (Step1), assets path, led vs the shifted paths, this should be zero: %.3e \n',max(abs(GEL.g-GEO.g)))
fprintf('Discount factor leads (H) z: TransitionPath (Step1), for scale, led vs unled assets path, should NOT be zero: %.3e \n',max(abs(GEL.g-GEU.g)))
% with GI
[VPathL,PolicyPathL]=ValueFnOnTransPath_InfHorz(PricePathQ, ParamPathO, T, V_finalF, Policy_finalF, Params, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, DFL, ReturnFnUB, transpathoptionsV, vfoptionsF);
[VPathO,PolicyPathO]=ValueFnOnTransPath_InfHorz(PricePathQ, ParamPathO, T, V_finalF, Policy_finalF, Params, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, DFO, ReturnFnUB, transpathoptionsV, vfoptionsF);
fprintf('Discount factor leads (H) z, GI: ValueFnOnTransPath, betaadj_tplus1 and q_tplus1 vs the shifted paths, this should be zero, V: %.3e, Policy: %.3e \n',max(abs(VPathL(:)-VPathO(:))),max(abs(PolicyPathL(:)-PolicyPathO(:))))
[~,GEL]=TransitionPath_InfHorz(PricePathQ, ParamPathO, T, V_finalF, AgentDist_initialF, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, ReturnFnUB, FnsToEvaluateB, GeneralEqmEqnsPQ, Params, DFL, transpathoptionsEQ, simoptionsF, vfoptionsF, []);
[~,GEO]=TransitionPath_InfHorz(PricePathQ, ParamPathO, T, V_finalF, AgentDist_initialF, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, ReturnFnUB, FnsToEvaluateB, GeneralEqmEqnsPQ, Params, DFO, transpathoptionsEQ, simoptionsF, vfoptionsF, []);
fprintf('Discount factor leads (H) z, GI: TransitionPath (Step1), assets path, led vs the shifted paths, this should be zero: %.3e \n',max(abs(GEL.g-GEO.g)))

%% (I) A real general eqm path whose only lag is in the ReturnFn, solved by Anderson
% Model (B) on the GE grid. The condition itself has no lags: r_t = 0.05*(1+A_t)^(-0.5). So the parser finds
% r_tminus1 and w_tminus1 ONLY in the ReturnFn, which is the case this feature adds. On a moving path the oracle
% cannot be built in advance (it depends on the answer), so: the answer, re-evaluated with the oracle built from
% it, must give back exactly the conditions Anderson returned.
n_d=0; d_grid=[];
vfoptions=struct();
simoptions=struct();
[V_finalGE,Policy_finalGE]=ValueFnIter_InfHorz(n_d,n_a_GE,n_z,d_grid,a_grid_GE,z_grid,pi_z,ReturnFnUB,Params,DiscountFactorParamNames,[],vfoptions);
AgentDist_initialGE=StationaryDist_InfHorz(Policy_finalGE,n_d,n_a_GE,n_z,pi_z,simoptions,Params,[]);
GeneralEqmEqnsI.rmarket=@(r,assets) r-0.05*(1+assets)^(-0.5);
transpathoptionsI=transpathoptionsbaseline;
transpathoptionsI.GEnewprice=2;
transpathoptionsI.GEnewprice2.howtoupdate={'rmarket','r',0,0.5};
transpathoptionsI.maxiter=200;
transpathoptionsI.initialvalues=initialvalues;
transpathoptionsI.verbose=0;
[PricePathI,GEcondnPathI]=TransitionPath_InfHorz(PricePath, ParamPath, T, V_finalGE, AgentDist_initialGE, n_d,n_a_GE,n_z, d_grid,a_grid_GE,z_grid, pi_z, ReturnFnLB, FnsToEvaluateB, GeneralEqmEqnsI, Params, DiscountFactorParamNames, transpathoptionsI, simoptions, vfoptions, []);
fprintf('ReturnFn lags (I) GE path, Anderson, GE condn distance, this should be close to zero: %.3e \n',max(abs(GEcondnPathI.rmarket)))
fprintf('ReturnFn lags (I) GE path: how far Anderson moved r from the starting guess, should NOT be zero: %.3e \n',max(abs(PricePathI.r-PricePath.r)))
% Re-evaluate the answer with the oracle built from it (the probe: factor=0, maxiter=1)
ParamPathIO=ParamPath;
ParamPathIO.rlag=[initialvalues.r, gather(PricePathI.r(1:T-1))];
ParamPathIO.wlag=[initialvalues.w, ParamPath.w(1:T-1)];
ReturnFnOI=@(aprime,a,z,rlag,wlag,sigma) ReturnFn_nod_z_noe_nosemiz(aprime,a,z,rlag,wlag,sigma);
transpathoptionsIE=transpathoptionsE;
transpathoptionsIE.GEnewprice2.howtoupdate={'rmarket','r',0,0};
[~,GEcondnPathIO]=TransitionPath_InfHorz(PricePathI, ParamPathIO, T, V_finalGE, AgentDist_initialGE, n_d,n_a_GE,n_z, d_grid,a_grid_GE,z_grid, pi_z, ReturnFnOI, FnsToEvaluateB, GeneralEqmEqnsI, Params, DiscountFactorParamNames, transpathoptionsIE, simoptions, vfoptions, []);
fprintf('ReturnFn lags (I) GE path: conditions Anderson returned vs its answer re-evaluated with the shifted paths, this should be zero: %.3e \n',max(abs(GEcondnPathI.rmarket-GEcondnPathIO.rmarket)))

%% (J) quasi-Newton FullJacobian: the triangular build vs the plain loop, with a ReturnFn _tminus1
% FullJacobianReuseVpath=1 restarts the backward pass after the perturbed period and reuses the baseline for the
% rest. With r_tminus1 in the ReturnFn, the period after the perturbed one also reads the perturbed price, so the
% restart has to be one period later. The two must agree to machine precision. maxiter=1: one Jacobian, one step.
transpathoptionsJ=transpathoptionsbaseline;
transpathoptionsJ.maxiter=1;
transpathoptionsJ.GEnewprice=1;
transpathoptionsJ.verbose=0;
transpathoptionsJ.initialvalues=initialvalues;
transpathoptionsJ.GEnewprice1.Jacobianmethod='FullJacobian';
transpathoptionsJ.GEnewprice1.BroydenRegularisation='minimumnorm';
transpathoptionsJ.GEnewprice1.FullJacobianReuseVpath=0; % the plain loop
PricePathJ1=TransitionPath_InfHorz(PricePath, ParamPath, T, V_finalGE, AgentDist_initialGE, n_d,n_a_GE,n_z, d_grid,a_grid_GE,z_grid, pi_z, ReturnFnLB, FnsToEvaluateB, GeneralEqmEqnsI, Params, DiscountFactorParamNames, transpathoptionsJ, simoptions, vfoptions, []);
transpathoptionsJ.GEnewprice1.FullJacobianReuseVpath=1; % the triangular build
PricePathJ2=TransitionPath_InfHorz(PricePath, ParamPath, T, V_finalGE, AgentDist_initialGE, n_d,n_a_GE,n_z, d_grid,a_grid_GE,z_grid, pi_z, ReturnFnLB, FnsToEvaluateB, GeneralEqmEqnsI, Params, DiscountFactorParamNames, transpathoptionsJ, simoptions, vfoptions, []);
fprintf('ReturnFn lags (J) FullJacobian plain loop vs triangular, one iteration, this should be zero: %.3e \n',max(abs(PricePathJ2.r-PricePathJ1.r)))
fprintf('ReturnFn lags (J) FullJacobian, for scale, how far the step moved r, should NOT be zero: %.3e \n',max(abs(PricePathJ1.r-PricePath.r)))

%% (K) The refusals, each by its message
err=zeros(1,8);
n_d=0; d_grid=[];
vfoptions=struct();
simoptions=struct();
% (K1) the ReturnFn cannot use _tplus1, in TransitionPath_InfHorz
ReturnFnK=@(aprime,a,z,r_tplus1,w,sigma) ReturnFn_nod_z_noe_nosemiz(aprime,a,z,r_tplus1,w,sigma);
try
    TransitionPath_InfHorz(PricePath, ParamPath, T, V_finalB, AgentDist_initialB, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, ReturnFnK, FnsToEvaluateB, GeneralEqmEqnsP, Params, DiscountFactorParamNames, transpathoptionsE, simoptions, vfoptions, []);
catch ME
    err(1)=contains(ME.message,'ReturnFn cannot use _tplus1 inputs');
end
% (K2) and in ValueFnOnTransPath_InfHorz
try
    ValueFnOnTransPath_InfHorz(PricePath, ParamPath, T, V_finalB, Policy_finalB, Params, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFnK, transpathoptionsV, vfoptions);
catch ME
    err(2)=contains(ME.message,'ReturnFn cannot use _tplus1 inputs');
end
% (K3) a ReturnFn _tminus1 without its initial value
transpathoptionsK=transpathoptionsE;
transpathoptionsK.initialvalues=rmfield(initialvalues,'r');
try
    TransitionPath_InfHorz(PricePath, ParamPath, T, V_finalB, AgentDist_initialB, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, ReturnFnLB, FnsToEvaluateB, GeneralEqmEqnsP, Params, DiscountFactorParamNames, transpathoptionsK, simoptions, vfoptions, []);
catch ME
    err(3)=contains(ME.message,'but it is not in transpathoptions.initialvalues');
end
% (K4) a ReturnFn _tminus1 of an aggregate variable
ReturnFnK=@(aprime,a,z,r,w,sigma,assets_tminus1) ReturnFn_nod_z_noe_nosemiz(aprime,a,z,r,w*assets_tminus1,sigma);
try
    TransitionPath_InfHorz(PricePath, ParamPath, T, V_finalB, AgentDist_initialB, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, ReturnFnK, FnsToEvaluateB, GeneralEqmEqnsP, Params, DiscountFactorParamNames, transpathoptionsE, simoptions, vfoptions, []);
catch ME
    err(4)=contains(ME.message,'is neither in PricePath nor in ParamPath');
end
% (K5) a discount factor _tplus1 of something that is not on the path
try
    ValueFnOnTransPath_InfHorz(PricePath, ParamPath, T, V_finalB, Policy_finalB, Params, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, {'beta','sigma_tplus1'}, ReturnFnUB, transpathoptionsV, vfoptions);
catch ME
    err(5)=contains(ME.message,'is neither in PricePath nor in ParamPath');
end
% (K6) a stockvar cannot be lagged in the ReturnFn (its lag comes from the forward iteration)
transpathoptionsK=transpathoptionsE;
transpathoptionsK.stockvars={'r'};
try
    TransitionPath_InfHorz(PricePath, ParamPath, T, V_finalB, AgentDist_initialB, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, ReturnFnLB, FnsToEvaluateB, GeneralEqmEqnsP, Params, DiscountFactorParamNames, transpathoptionsK, simoptions, vfoptions, []);
catch ME
    err(6)=contains(ME.message,'cannot be used in the ReturnFn or discount factor');
end
% (K7) on an uncertain transition path the ReturnFn can use _tminus1 (the parent node, see CoreInfHorzUncertainTPathTests
% doPart(13)) but, as everywhere, not _tplus1
pi_SK=[0,1;0,1]; T1K=1; T2K=1; % the switch lands in period 2
ReturnFnK=@(aprime,a,z,r_tplus1,w,sigma) ReturnFn_nod_z_noe_nosemiz(aprime,a,z,r_tplus1,w,sigma);
try
    ValueFnOnUncertainTransPath_InfHorz(PricePath, ParamPath, T, T1K, T2K, pi_SK, 1, struct('S1',V_finalB,'S2',V_finalB), struct('S1',Policy_finalB,'S2',Policy_finalB), Params, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFnK, transpathoptionsV, vfoptions);
catch ME
    err(7)=contains(ME.message,'ReturnFn cannot use _tplus1 inputs');
end
fprintf('ReturnFn lags (K1) a ReturnFn _tplus1 is refused by TransitionPath_InfHorz, should be one: %i \n',err(1))
fprintf('ReturnFn lags (K2) a ReturnFn _tplus1 is refused by ValueFnOnTransPath_InfHorz, should be one: %i \n',err(2))
fprintf('ReturnFn lags (K3) a ReturnFn _tminus1 without its initial value is refused, should be one: %i \n',err(3))
fprintf('ReturnFn lags (K4) a ReturnFn _tminus1 of an aggregate variable is refused, should be one: %i \n',err(4))
fprintf('ReturnFn lags (K5) a discount factor _tplus1 of a name not on the path is refused, should be one: %i \n',err(5))
fprintf('ReturnFn lags (K6) a ReturnFn _tminus1 of a stockvar is refused, should be one: %i \n',err(6))
fprintf('ReturnFn lags (K7) a ReturnFn _tplus1 on an uncertain transition path is refused, should be one: %i \n',err(7))
% (K8) quasi-Newton with the LudwigStationary Jacobian (built from stationary solves, which cannot move a _tminus1 with its price)
transpathoptionsK=transpathoptionsE;
transpathoptionsK.GEnewprice=1;
transpathoptionsK.GEnewprice1.Jacobianmethod='LudwigStationary';
try
    TransitionPath_InfHorz(PricePath, ParamPath, T, V_finalB, AgentDist_initialB, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, ReturnFnLB, FnsToEvaluateB, GeneralEqmEqnsP, Params, DiscountFactorParamNames, transpathoptionsK, simoptions, vfoptions, []);
catch ME
    err(8)=contains(ME.message,'''LudwigStationary'' cannot be used when the ReturnFn or discount factor uses _tminus1 or _tplus1');
end
fprintf('ReturnFn lags (K8) a ReturnFn _tminus1 with Jacobianmethod=LudwigStationary is refused, should be one: %i \n',err(8))

output=struct();

end

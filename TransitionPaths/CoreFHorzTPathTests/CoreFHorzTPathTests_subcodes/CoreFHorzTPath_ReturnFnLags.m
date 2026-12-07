function output=CoreFHorzTPath_ReturnFnLags(T,PricePath,ParamPath,n_a,n_z,N_j,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,transpathoptionsbaseline,vfoptionsbaseline,simoptionsbaseline,n_d2_semiz,d2_grid_semiz)
% _tminus1 in the ReturnFn, and _tplus1 in the discount factor, on an FHorz transition path (no permanent types).
% WRITTEN 2026-12-04, stage 3 of the ReturnFn/discount factor lags (stage 1, InfHorz, is CoreInfHorzTPathTests
% doPart(11), CoreInfHorzTPath_ReturnFnLags, which this mirrors).
%
% THE RULES BEING CHECKED
%   ReturnFn: <name>_tminus1 of a price or ParamPath parameter is the value in period t-1, and
%     transpathoptions.initialvalues.<name> in period 1. The ReturnFn can NOT use _tplus1 (refused).
%   Discount factor (DiscountFactorParamNames): <name>_tplus1 of a price or ParamPath parameter is the value
%     in period t+1 (at t=T-1, period T). Age j in period t discounts age j+1 in period t+1.
%   An age-dependent ParamPath parameter (N_j-by-T) lags as a whole age profile: kappa_j_tminus1 for age j in
%     period t is kappa_j of age j in period t-1 (the same age, the previous period), and its initial value is 1-by-N_j.
%
% THE METHOD: each lag/lead is checked against an ORACLE that does the shift by hand, a ParamPath entry of its own
% (rlag=[initialvalue, r(1:T-1)]) read by the same function. The two must be IDENTICAL. And each check reports, for
% scale, what the UNLAGGED version gives, which must NOT be zero, or the identity compared two things that were never
% different.
%
% TWO PLACES THE VALUE FN IS SOLVED ON A PATH, both checked:
%   ValueFnOnTransPath_Case1_FHorz: VPath and PolicyPath, directly.
%   Inside TransitionPath_Case1_FHorz (TransitionPath_FHorz_substeps_Step1_ValueFnIter and its _SemiExo variant):
%     through the evaluate-only probe (shooting, maxiter=1, so the conditions come back at the path that went in),
%     whose GE condition is just the aggregate assets path, produced by the policies Step1 computed.
%
% Step1 has one backward loop per (shock structure, layout), so the lagged ReturnFn is checked in each:
% (A) no z no e, (B) z, (C) e, (D) z and e, each with transpathoptions.fastOLG=0 and =1; (E) semiz (with z), both
% layouts; (F) transpathoptions.fastOLG=2 (its full sweeps are separate slowOLG loops, its local search sweeps the
% fastOLG ones); (G) z with grid interpolation, both layouts.
% (H) the discount factor _tplus1, of a ParamPath parameter and of a price, both layouts and with GI.
% (H2) an age-dependent ParamPath parameter lagged in the ReturnFn (kappa_j_tminus1), both layouts.
% (I) a real general eqm path whose only lag is in the ReturnFn, solved by Anderson; the answer re-evaluated
%     with the oracle built from it must give back exactly the conditions Anderson returned.
% (J) quasi-Newton FullJacobian: the triangular build (which restarts the backward pass at the perturbed period)
%     must give the same answer as the plain loop; with a ReturnFn _tminus1 it has to restart one period later.
% (K) the refusals, each by its message.

n_e=vfoptionsbaseline.n_e;

%% The initial values, deliberately not equal to period 1 of anything, so that period 1 tests them
initialvalues.r=0.04;      % PricePath.r(1) is 0.03
initialvalues.w=1.2;       % ParamPath.w(1) is 1.1
initialvalues.kappa_j=1.2*Params.kappa_j; % 1-by-N_j (only (H2) uses it)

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
% ones); the values are those of period 1, or the initial value. Only the stationary solve for V_final reads
% them, and it uses the unlagged ReturnFn and beta alone.
Params.r_tminus1=initialvalues.r;
Params.w_tminus1=initialvalues.w;
Params.rlag=ParamPathO.rlag(1);
Params.wlag=ParamPathO.wlag(1);
Params.betaadj=ParamPathO.betaadj(1);
Params.betaadj_tplus1=ParamPathO.betaadj(2);
Params.betaadjlead=ParamPathO.betaadjlead(1);
Params.q=PricePathQ.q(1);
Params.q_tplus1=PricePathQ.q(2);
Params.qlead=ParamPathO.qlead(1);
Params.kappa_j_tminus1=initialvalues.kappa_j;
Params.kappalag=initialvalues.kappa_j;
Params.r_tplus1=PricePath.r(2); % only for the refusals (K1, K2), which have to get past ReturnFnParamNamesFn
Params.assets_tminus1=1;        % only for the refusal (K4)
Params.beta0=0.9;               % only for the refusal (K9)

% ValueFnOnTransPath_Case1_FHorz takes its initial values from transpathoptions
transpathoptionsV=transpathoptionsbaseline;
transpathoptionsV.initialvalues=initialvalues;
transpathoptionsV.verbose=0;

% The evaluate-only probe: one shooting iteration returns the conditions at the path it was given
transpathoptionsE=transpathoptionsbaseline;
transpathoptionsE.maxiter=1;
transpathoptionsE.GEnewprice=3;
transpathoptionsE.GEnewprice3.howtoupdate={'g','r',0,0.1};
transpathoptionsE.initialvalues=initialvalues;
transpathoptionsE.verbose=0;
GeneralEqmEqnsP.g=@(assets) assets;
% The same probe with the price q as well (it needs a condition and an update rule of its own)
transpathoptionsEQ=transpathoptionsE;
transpathoptionsEQ.GEnewprice3.howtoupdate={'g','r',0,0.1; 'g2','q',0,0.1};
GeneralEqmEqnsPQ.g=@(assets) assets;
GeneralEqmEqnsPQ.g2=@(q) q;

fastOLGopts=[0,1];

%% (A)-(D) the four shock structures, each with fastOLG=0 and =1
shockname={'noz noe','z','e','z and e'};
for mm=1:4
    n_d=0; d_grid=[];
    vfoptions=struct();
    simoptions=struct();
    if mm==1 % no z, no e
        n_zm=0; z_gridm=[]; pi_zm=[];
        jequaloneDist=zeros(n_a,1,'gpuArray'); jequaloneDist(1)=1;
        ReturnFnL=@(aprime,a,r_tminus1,w_tminus1,kappa_j,sigma,agej,Jr,pension) ReturnFn_nod_noz_noe_nosemiz(aprime,a,r_tminus1,w_tminus1,kappa_j,sigma,agej,Jr,pension);
        ReturnFnO=@(aprime,a,rlag,wlag,kappa_j,sigma,agej,Jr,pension) ReturnFn_nod_noz_noe_nosemiz(aprime,a,rlag,wlag,kappa_j,sigma,agej,Jr,pension);
        ReturnFnU=@(aprime,a,r,w,kappa_j,sigma,agej,Jr,pension) ReturnFn_nod_noz_noe_nosemiz(aprime,a,r,w,kappa_j,sigma,agej,Jr,pension);
        FnsToEvaluate=struct(); FnsToEvaluate.assets=@(aprime,a) a;
    elseif mm==2 % z
        n_zm=n_z; z_gridm=z_grid; pi_zm=pi_z;
        jequaloneDist=zeros([n_a,n_z],'gpuArray'); jequaloneDist(1,ceil(n_z/2))=1;
        ReturnFnL=@(aprime,a,z,r_tminus1,w_tminus1,kappa_j,sigma,agej,Jr,pension) ReturnFn_nod_z_noe_nosemiz(aprime,a,z,r_tminus1,w_tminus1,kappa_j,sigma,agej,Jr,pension);
        ReturnFnO=@(aprime,a,z,rlag,wlag,kappa_j,sigma,agej,Jr,pension) ReturnFn_nod_z_noe_nosemiz(aprime,a,z,rlag,wlag,kappa_j,sigma,agej,Jr,pension);
        ReturnFnU=@(aprime,a,z,r,w,kappa_j,sigma,agej,Jr,pension) ReturnFn_nod_z_noe_nosemiz(aprime,a,z,r,w,kappa_j,sigma,agej,Jr,pension);
        FnsToEvaluate=struct(); FnsToEvaluate.assets=@(aprime,a,z) a;
    elseif mm==3 % e, no z
        n_zm=0; z_gridm=[]; pi_zm=[];
        vfoptions.n_e=n_e; vfoptions.e_grid=vfoptionsbaseline.e_grid; vfoptions.pi_e=vfoptionsbaseline.pi_e;
        simoptions.n_e=n_e; simoptions.e_grid=simoptionsbaseline.e_grid; simoptions.pi_e=simoptionsbaseline.pi_e;
        jequaloneDist=zeros([n_a,n_e],'gpuArray'); jequaloneDist(1,ceil(n_e/2))=1;
        ReturnFnL=@(aprime,a,e,r_tminus1,w_tminus1,kappa_j,sigma,agej,Jr,pension) ReturnFn_nod_noz_e_nosemiz(aprime,a,e,r_tminus1,w_tminus1,kappa_j,sigma,agej,Jr,pension);
        ReturnFnO=@(aprime,a,e,rlag,wlag,kappa_j,sigma,agej,Jr,pension) ReturnFn_nod_noz_e_nosemiz(aprime,a,e,rlag,wlag,kappa_j,sigma,agej,Jr,pension);
        ReturnFnU=@(aprime,a,e,r,w,kappa_j,sigma,agej,Jr,pension) ReturnFn_nod_noz_e_nosemiz(aprime,a,e,r,w,kappa_j,sigma,agej,Jr,pension);
        FnsToEvaluate=struct(); FnsToEvaluate.assets=@(aprime,a,e) a;
    else % z and e
        n_zm=n_z; z_gridm=z_grid; pi_zm=pi_z;
        vfoptions.n_e=n_e; vfoptions.e_grid=vfoptionsbaseline.e_grid; vfoptions.pi_e=vfoptionsbaseline.pi_e;
        simoptions.n_e=n_e; simoptions.e_grid=simoptionsbaseline.e_grid; simoptions.pi_e=simoptionsbaseline.pi_e;
        jequaloneDist=zeros([n_a,n_z,n_e],'gpuArray'); jequaloneDist(1,ceil(n_z/2),ceil(n_e/2))=1;
        ReturnFnL=@(aprime,a,z,e,r_tminus1,w_tminus1,kappa_j,sigma,agej,Jr,pension) ReturnFn_nod_z_e_nosemiz(aprime,a,z,e,r_tminus1,w_tminus1,kappa_j,sigma,agej,Jr,pension);
        ReturnFnO=@(aprime,a,z,e,rlag,wlag,kappa_j,sigma,agej,Jr,pension) ReturnFn_nod_z_e_nosemiz(aprime,a,z,e,rlag,wlag,kappa_j,sigma,agej,Jr,pension);
        ReturnFnU=@(aprime,a,z,e,r,w,kappa_j,sigma,agej,Jr,pension) ReturnFn_nod_z_e_nosemiz(aprime,a,z,e,r,w,kappa_j,sigma,agej,Jr,pension);
        FnsToEvaluate=struct(); FnsToEvaluate.assets=@(aprime,a,z,e) a;
    end
    [V_final,Policy_final]=ValueFnIter_Case1_FHorz(n_d,n_a,n_zm,N_j,d_grid,a_grid,z_gridm,pi_zm,ReturnFnU,Params,DiscountFactorParamNames,[],vfoptions);
    AgentDist_initial=StationaryDist_FHorz_Case1(jequaloneDist,AgeWeightParamNames,Policy_final,n_d,n_a,n_zm,N_j,pi_zm,Params,simoptions);
    for ff=1:length(fastOLGopts)
        transpathoptionsV.fastOLG=fastOLGopts(ff);
        transpathoptionsE.fastOLG=fastOLGopts(ff);
        [VPathL,PolicyPathL]=ValueFnOnTransPath_Case1_FHorz(PricePath, ParamPathO, T, V_final, Policy_final, Params, n_d, n_a, n_zm, N_j, d_grid, a_grid, z_gridm, pi_zm, DiscountFactorParamNames, ReturnFnL, transpathoptionsV, vfoptions);
        [VPathO,PolicyPathO]=ValueFnOnTransPath_Case1_FHorz(PricePath, ParamPathO, T, V_final, Policy_final, Params, n_d, n_a, n_zm, N_j, d_grid, a_grid, z_gridm, pi_zm, DiscountFactorParamNames, ReturnFnO, transpathoptionsV, vfoptions);
        [VPathU,~]=ValueFnOnTransPath_Case1_FHorz(PricePath, ParamPathO, T, V_final, Policy_final, Params, n_d, n_a, n_zm, N_j, d_grid, a_grid, z_gridm, pi_zm, DiscountFactorParamNames, ReturnFnU, transpathoptionsV, vfoptions);
        fprintf('ReturnFn lags (%s, fastOLG=%i): ValueFnOnTransPath, r_tminus1 and w_tminus1 vs the shifted paths, this should be zero, V: %.3e, Policy: %.3e \n',shockname{mm},fastOLGopts(ff),max(abs(VPathL(:)-VPathO(:))),max(abs(PolicyPathL(:)-PolicyPathO(:))))
        fprintf('ReturnFn lags (%s, fastOLG=%i): ValueFnOnTransPath, for scale, lagged vs unlagged V, should NOT be zero: %.3e \n',shockname{mm},fastOLGopts(ff),max(abs(VPathL(:)-VPathU(:))))
        [~,GEL]=TransitionPath_Case1_FHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_zm, N_j, d_grid,a_grid,z_gridm, pi_zm, ReturnFnL, FnsToEvaluate, GeneralEqmEqnsP, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptionsE, simoptions, vfoptions);
        [~,GEO]=TransitionPath_Case1_FHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_zm, N_j, d_grid,a_grid,z_gridm, pi_zm, ReturnFnO, FnsToEvaluate, GeneralEqmEqnsP, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptionsE, simoptions, vfoptions);
        [~,GEU]=TransitionPath_Case1_FHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_zm, N_j, d_grid,a_grid,z_gridm, pi_zm, ReturnFnU, FnsToEvaluate, GeneralEqmEqnsP, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptionsE, simoptions, vfoptions);
        fprintf('ReturnFn lags (%s, fastOLG=%i): TransitionPath (Step1), assets path, lagged vs the shifted paths, this should be zero: %.3e \n',shockname{mm},fastOLGopts(ff),max(abs(GEL.g-GEO.g)))
        fprintf('ReturnFn lags (%s, fastOLG=%i): TransitionPath (Step1), for scale, lagged vs unlagged assets path, should NOT be zero: %.3e \n',shockname{mm},fastOLGopts(ff),max(abs(GEL.g-GEU.g)))
    end
    if mm==2 % kept for (F), (H), (H2), (I), (J) and (K), which are on this model
        V_finalB=V_final; Policy_finalB=Policy_final; AgentDist_initialB=AgentDist_initial; jequaloneDistB=jequaloneDist;
        ReturnFnLB=ReturnFnL; ReturnFnOB=ReturnFnO; ReturnFnUB=ReturnFnU; FnsToEvaluateB=FnsToEvaluate;
    end
end
n_d=0; d_grid=[];

%% (E) semiz (with z): TransitionPath_FHorz_substeps_Step1_ValueFnIter_SemiExo, and ValueFnOnTransPath_FHorz_SemiExo
% As CoreFHorzTPath_demographics_shapes: the only decision variable is d2, which drives the semiz transitions.
vfoptions=struct();
simoptions=struct();
vfoptions.n_semiz=vfoptionsbaseline.n_semiz;
vfoptions.semiz_grid=vfoptionsbaseline.semiz_grid;
vfoptions.SemiExoStateFn=vfoptionsbaseline.SemiExoStateFn;
simoptions.n_semiz=simoptionsbaseline.n_semiz;
simoptions.semiz_grid=simoptionsbaseline.semiz_grid;
simoptions.SemiExoStateFn=simoptionsbaseline.SemiExoStateFn;
simoptions.d_grid=d2_grid_semiz;
n_dS=n_d2_semiz;
d_gridS=d2_grid_semiz;
jequaloneDistS=zeros([n_a,vfoptions.n_semiz,n_z],'gpuArray');
jequaloneDistS(1,ceil(vfoptions.n_semiz/2),ceil(n_z/2))=1;
ReturnFnL=@(d2,aprime,a,semiz,z,r_tminus1,w_tminus1,kappa_j,sigma,agej,Jr,pension,uempbenefit,searcheffortcost) ReturnFn_nod1_z_noe_semiz(d2,aprime,a,semiz,z,r_tminus1,w_tminus1,kappa_j,sigma,agej,Jr,pension,uempbenefit,searcheffortcost);
ReturnFnO=@(d2,aprime,a,semiz,z,rlag,wlag,kappa_j,sigma,agej,Jr,pension,uempbenefit,searcheffortcost) ReturnFn_nod1_z_noe_semiz(d2,aprime,a,semiz,z,rlag,wlag,kappa_j,sigma,agej,Jr,pension,uempbenefit,searcheffortcost);
ReturnFnU=@(d2,aprime,a,semiz,z,r,w,kappa_j,sigma,agej,Jr,pension,uempbenefit,searcheffortcost) ReturnFn_nod1_z_noe_semiz(d2,aprime,a,semiz,z,r,w,kappa_j,sigma,agej,Jr,pension,uempbenefit,searcheffortcost);
FnsToEvaluate=struct();
FnsToEvaluate.assets=@(d2,aprime,a,semiz,z) a;
[V_final,Policy_final]=ValueFnIter_Case1_FHorz(n_dS,n_a,n_z,N_j,d_gridS,a_grid,z_grid,pi_z,ReturnFnU,Params,DiscountFactorParamNames,[],vfoptions);
AgentDist_initial=StationaryDist_FHorz_Case1(jequaloneDistS,AgeWeightParamNames,Policy_final,n_dS,n_a,n_z,N_j,pi_z,Params,simoptions);
for ff=1:length(fastOLGopts)
    transpathoptionsV.fastOLG=fastOLGopts(ff);
    transpathoptionsE.fastOLG=fastOLGopts(ff);
    [VPathL,PolicyPathL]=ValueFnOnTransPath_Case1_FHorz(PricePath, ParamPathO, T, V_final, Policy_final, Params, n_dS, n_a, n_z, N_j, d_gridS, a_grid, z_grid, pi_z, DiscountFactorParamNames, ReturnFnL, transpathoptionsV, vfoptions);
    [VPathO,PolicyPathO]=ValueFnOnTransPath_Case1_FHorz(PricePath, ParamPathO, T, V_final, Policy_final, Params, n_dS, n_a, n_z, N_j, d_gridS, a_grid, z_grid, pi_z, DiscountFactorParamNames, ReturnFnO, transpathoptionsV, vfoptions);
    [VPathU,~]=ValueFnOnTransPath_Case1_FHorz(PricePath, ParamPathO, T, V_final, Policy_final, Params, n_dS, n_a, n_z, N_j, d_gridS, a_grid, z_grid, pi_z, DiscountFactorParamNames, ReturnFnU, transpathoptionsV, vfoptions);
    fprintf('ReturnFn lags (E) semiz, fastOLG=%i: ValueFnOnTransPath, r_tminus1 and w_tminus1 vs the shifted paths, this should be zero, V: %.3e, Policy: %.3e \n',fastOLGopts(ff),max(abs(VPathL(:)-VPathO(:))),max(abs(PolicyPathL(:)-PolicyPathO(:))))
    fprintf('ReturnFn lags (E) semiz, fastOLG=%i: ValueFnOnTransPath, for scale, lagged vs unlagged V, should NOT be zero: %.3e \n',fastOLGopts(ff),max(abs(VPathL(:)-VPathU(:))))
    [~,GEL]=TransitionPath_Case1_FHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, jequaloneDistS, n_dS, n_a, n_z, N_j, d_gridS,a_grid,z_grid, pi_z, ReturnFnL, FnsToEvaluate, GeneralEqmEqnsP, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptionsE, simoptions, vfoptions);
    [~,GEO]=TransitionPath_Case1_FHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, jequaloneDistS, n_dS, n_a, n_z, N_j, d_gridS,a_grid,z_grid, pi_z, ReturnFnO, FnsToEvaluate, GeneralEqmEqnsP, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptionsE, simoptions, vfoptions);
    [~,GEU]=TransitionPath_Case1_FHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, jequaloneDistS, n_dS, n_a, n_z, N_j, d_gridS,a_grid,z_grid, pi_z, ReturnFnU, FnsToEvaluate, GeneralEqmEqnsP, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptionsE, simoptions, vfoptions);
    fprintf('ReturnFn lags (E) semiz, fastOLG=%i: TransitionPath (Step1 SemiExo), assets path, lagged vs the shifted paths, this should be zero: %.3e \n',fastOLGopts(ff),max(abs(GEL.g-GEO.g)))
    fprintf('ReturnFn lags (E) semiz, fastOLG=%i: TransitionPath (Step1 SemiExo), for scale, lagged vs unlagged assets path, should NOT be zero: %.3e \n',fastOLGopts(ff),max(abs(GEL.g-GEU.g)))
end

%% (F) transpathoptions.fastOLG=2, on model (B)
% Its full sweeps (the first of a solve) are their own slowOLG loops in Step1, its local search sweeps are the fastOLG
% loops. maxiter=2 with a zero update factor: the first sweep is a full one, the second a local search one, at the same
% prices. And ValueFnOnTransPath_Case1_FHorz with fastOLG=2, whose single pass is a full sweep.
vfoptions=struct();
vfoptions.localsearch=1;
vfoptions.nlocalsearch=1;
simoptions=struct();
transpathoptionsF=transpathoptionsE;
transpathoptionsF.fastOLG=2;
transpathoptionsF.maxiter=2;
transpathoptionsF.GEnewprice3.howtoupdate={'g','r',0,0};
[~,GEL]=TransitionPath_Case1_FHorz(PricePath, ParamPathO, T, V_finalB, AgentDist_initialB, jequaloneDistB, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFnLB, FnsToEvaluateB, GeneralEqmEqnsP, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptionsF, simoptions, vfoptions);
[~,GEO]=TransitionPath_Case1_FHorz(PricePath, ParamPathO, T, V_finalB, AgentDist_initialB, jequaloneDistB, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFnOB, FnsToEvaluateB, GeneralEqmEqnsP, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptionsF, simoptions, vfoptions);
[~,GEU]=TransitionPath_Case1_FHorz(PricePath, ParamPathO, T, V_finalB, AgentDist_initialB, jequaloneDistB, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFnUB, FnsToEvaluateB, GeneralEqmEqnsP, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptionsF, simoptions, vfoptions);
fprintf('ReturnFn lags (F) z, fastOLG=2: TransitionPath (full sweep, then local search sweep), assets path, lagged vs the shifted paths, this should be zero: %.3e \n',max(abs(GEL.g-GEO.g)))
fprintf('ReturnFn lags (F) z, fastOLG=2: TransitionPath, for scale, lagged vs unlagged assets path, should NOT be zero: %.3e \n',max(abs(GEL.g-GEU.g)))
transpathoptionsV.fastOLG=2;
[VPathL,PolicyPathL]=ValueFnOnTransPath_Case1_FHorz(PricePath, ParamPathO, T, V_finalB, Policy_finalB, Params, n_d, n_a, n_z, N_j, d_grid, a_grid, z_grid, pi_z, DiscountFactorParamNames, ReturnFnLB, transpathoptionsV, vfoptions);
[VPathO,PolicyPathO]=ValueFnOnTransPath_Case1_FHorz(PricePath, ParamPathO, T, V_finalB, Policy_finalB, Params, n_d, n_a, n_z, N_j, d_grid, a_grid, z_grid, pi_z, DiscountFactorParamNames, ReturnFnOB, transpathoptionsV, vfoptions);
fprintf('ReturnFn lags (F) z, fastOLG=2: ValueFnOnTransPath, r_tminus1 and w_tminus1 vs the shifted paths, this should be zero, V: %.3e, Policy: %.3e \n',max(abs(VPathL(:)-VPathO(:))),max(abs(PolicyPathL(:)-PolicyPathO(:))))

%% (G) z, with grid interpolation, both layouts
% The lag lines sit above the call to the single-step dispatcher, so the grid interpolation layer is a different raw
% underneath the same lines: checked so a GI-only code path cannot hide a missing lag.
vfoptions=struct();
vfoptions.gridinterplayer=1;
vfoptions.ngridinterp=5;
simoptions=struct();
simoptions.gridinterplayer=vfoptions.gridinterplayer;
simoptions.ngridinterp=vfoptions.ngridinterp;
[V_finalG,Policy_finalG]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFnUB,Params,DiscountFactorParamNames,[],vfoptions);
AgentDist_initialG=StationaryDist_FHorz_Case1(jequaloneDistB,AgeWeightParamNames,Policy_finalG,n_d,n_a,n_z,N_j,pi_z,Params,simoptions);
for ff=1:length(fastOLGopts)
    transpathoptionsV.fastOLG=fastOLGopts(ff);
    transpathoptionsE.fastOLG=fastOLGopts(ff);
    [VPathL,PolicyPathL]=ValueFnOnTransPath_Case1_FHorz(PricePath, ParamPathO, T, V_finalG, Policy_finalG, Params, n_d, n_a, n_z, N_j, d_grid, a_grid, z_grid, pi_z, DiscountFactorParamNames, ReturnFnLB, transpathoptionsV, vfoptions);
    [VPathO,PolicyPathO]=ValueFnOnTransPath_Case1_FHorz(PricePath, ParamPathO, T, V_finalG, Policy_finalG, Params, n_d, n_a, n_z, N_j, d_grid, a_grid, z_grid, pi_z, DiscountFactorParamNames, ReturnFnOB, transpathoptionsV, vfoptions);
    [VPathU,~]=ValueFnOnTransPath_Case1_FHorz(PricePath, ParamPathO, T, V_finalG, Policy_finalG, Params, n_d, n_a, n_z, N_j, d_grid, a_grid, z_grid, pi_z, DiscountFactorParamNames, ReturnFnUB, transpathoptionsV, vfoptions);
    fprintf('ReturnFn lags (G) z, GI, fastOLG=%i: ValueFnOnTransPath, r_tminus1 and w_tminus1 vs the shifted paths, this should be zero, V: %.3e, Policy: %.3e \n',fastOLGopts(ff),max(abs(VPathL(:)-VPathO(:))),max(abs(PolicyPathL(:)-PolicyPathO(:))))
    fprintf('ReturnFn lags (G) z, GI, fastOLG=%i: ValueFnOnTransPath, for scale, lagged vs unlagged V, should NOT be zero: %.3e \n',fastOLGopts(ff),max(abs(VPathL(:)-VPathU(:))))
    [~,GEL]=TransitionPath_Case1_FHorz(PricePath, ParamPathO, T, V_finalG, AgentDist_initialG, jequaloneDistB, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFnLB, FnsToEvaluateB, GeneralEqmEqnsP, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptionsE, simoptions, vfoptions);
    [~,GEO]=TransitionPath_Case1_FHorz(PricePath, ParamPathO, T, V_finalG, AgentDist_initialG, jequaloneDistB, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFnOB, FnsToEvaluateB, GeneralEqmEqnsP, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptionsE, simoptions, vfoptions);
    fprintf('ReturnFn lags (G) z, GI, fastOLG=%i: TransitionPath (Step1), assets path, lagged vs the shifted paths, this should be zero: %.3e \n',fastOLGopts(ff),max(abs(GEL.g-GEO.g)))
end
vfoptionsG=vfoptions; simoptionsG=simoptions;

%% (H) the discount factor: betaadj_tplus1 (a ParamPath parameter) and q_tplus1 (a price), on model (B), both layouts and with GI
% The discount in period t is beta*betaadj_{t+1}*q_{t+1}. The ReturnFn is the unlagged one, so the only lead is
% in the discount factor. Oracle: the leads written out by hand. For scale: the same names unled.
DFL={'beta','betaadj_tplus1','q_tplus1'};
DFO={'beta','betaadjlead','qlead'};
DFU={'beta','betaadj','q'};
vfoptions=struct();
simoptions=struct();
for ff=1:length(fastOLGopts)
    transpathoptionsV.fastOLG=fastOLGopts(ff);
    transpathoptionsEQ.fastOLG=fastOLGopts(ff);
    [VPathL,PolicyPathL]=ValueFnOnTransPath_Case1_FHorz(PricePathQ, ParamPathO, T, V_finalB, Policy_finalB, Params, n_d, n_a, n_z, N_j, d_grid, a_grid, z_grid, pi_z, DFL, ReturnFnUB, transpathoptionsV, vfoptions);
    [VPathO,PolicyPathO]=ValueFnOnTransPath_Case1_FHorz(PricePathQ, ParamPathO, T, V_finalB, Policy_finalB, Params, n_d, n_a, n_z, N_j, d_grid, a_grid, z_grid, pi_z, DFO, ReturnFnUB, transpathoptionsV, vfoptions);
    [VPathU,~]=ValueFnOnTransPath_Case1_FHorz(PricePathQ, ParamPathO, T, V_finalB, Policy_finalB, Params, n_d, n_a, n_z, N_j, d_grid, a_grid, z_grid, pi_z, DFU, ReturnFnUB, transpathoptionsV, vfoptions);
    fprintf('Discount factor leads (H) z, fastOLG=%i: ValueFnOnTransPath, betaadj_tplus1 and q_tplus1 vs the shifted paths, this should be zero, V: %.3e, Policy: %.3e \n',fastOLGopts(ff),max(abs(VPathL(:)-VPathO(:))),max(abs(PolicyPathL(:)-PolicyPathO(:))))
    fprintf('Discount factor leads (H) z, fastOLG=%i: ValueFnOnTransPath, for scale, led vs unled V, should NOT be zero: %.3e \n',fastOLGopts(ff),max(abs(VPathL(:)-VPathU(:))))
    [~,GEL]=TransitionPath_Case1_FHorz(PricePathQ, ParamPathO, T, V_finalB, AgentDist_initialB, jequaloneDistB, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFnUB, FnsToEvaluateB, GeneralEqmEqnsPQ, Params, DFL, AgeWeightParamNames, transpathoptionsEQ, simoptions, vfoptions);
    [~,GEO]=TransitionPath_Case1_FHorz(PricePathQ, ParamPathO, T, V_finalB, AgentDist_initialB, jequaloneDistB, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFnUB, FnsToEvaluateB, GeneralEqmEqnsPQ, Params, DFO, AgeWeightParamNames, transpathoptionsEQ, simoptions, vfoptions);
    [~,GEU]=TransitionPath_Case1_FHorz(PricePathQ, ParamPathO, T, V_finalB, AgentDist_initialB, jequaloneDistB, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFnUB, FnsToEvaluateB, GeneralEqmEqnsPQ, Params, DFU, AgeWeightParamNames, transpathoptionsEQ, simoptions, vfoptions);
    fprintf('Discount factor leads (H) z, fastOLG=%i: TransitionPath (Step1), assets path, led vs the shifted paths, this should be zero: %.3e \n',fastOLGopts(ff),max(abs(GEL.g-GEO.g)))
    fprintf('Discount factor leads (H) z, fastOLG=%i: TransitionPath (Step1), for scale, led vs unled assets path, should NOT be zero: %.3e \n',fastOLGopts(ff),max(abs(GEL.g-GEU.g)))
end
% with GI (fastOLG=1)
transpathoptionsV.fastOLG=1;
transpathoptionsEQ.fastOLG=1;
[VPathL,PolicyPathL]=ValueFnOnTransPath_Case1_FHorz(PricePathQ, ParamPathO, T, V_finalG, Policy_finalG, Params, n_d, n_a, n_z, N_j, d_grid, a_grid, z_grid, pi_z, DFL, ReturnFnUB, transpathoptionsV, vfoptionsG);
[VPathO,PolicyPathO]=ValueFnOnTransPath_Case1_FHorz(PricePathQ, ParamPathO, T, V_finalG, Policy_finalG, Params, n_d, n_a, n_z, N_j, d_grid, a_grid, z_grid, pi_z, DFO, ReturnFnUB, transpathoptionsV, vfoptionsG);
fprintf('Discount factor leads (H) z, GI: ValueFnOnTransPath, betaadj_tplus1 and q_tplus1 vs the shifted paths, this should be zero, V: %.3e, Policy: %.3e \n',max(abs(VPathL(:)-VPathO(:))),max(abs(PolicyPathL(:)-PolicyPathO(:))))
[~,GEL]=TransitionPath_Case1_FHorz(PricePathQ, ParamPathO, T, V_finalG, AgentDist_initialG, jequaloneDistB, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFnUB, FnsToEvaluateB, GeneralEqmEqnsPQ, Params, DFL, AgeWeightParamNames, transpathoptionsEQ, simoptionsG, vfoptionsG);
[~,GEO]=TransitionPath_Case1_FHorz(PricePathQ, ParamPathO, T, V_finalG, AgentDist_initialG, jequaloneDistB, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFnUB, FnsToEvaluateB, GeneralEqmEqnsPQ, Params, DFO, AgeWeightParamNames, transpathoptionsEQ, simoptionsG, vfoptionsG);
fprintf('Discount factor leads (H) z, GI: TransitionPath (Step1), assets path, led vs the shifted paths, this should be zero: %.3e \n',max(abs(GEL.g-GEO.g)))

%% (H2) an age-dependent ParamPath parameter lagged in the ReturnFn: kappa_j_tminus1, on model (B)
% kappa_j on the ParamPath as N_j-by-T (the age profile moves over the path). kappa_j_tminus1 for age j in period t is
% kappa_j of age j in period t-1 (the whole age profile of the previous period), and initialvalues.kappa_j is 1-by-N_j.
% The oracle is that shift written by hand, kappalag=[initialvalue', kappa_j(:,1:T-1)].
ParamPathK=ParamPath;
ParamPathK.kappa_j=Params.kappa_j'*[linspace(1.1,1,floor(T/2)),ones(1,T-floor(T/2))]; % N_j-by-T
ParamPathK.kappalag=[initialvalues.kappa_j', ParamPathK.kappa_j(:,1:T-1)];
ReturnFnLK=@(aprime,a,z,r,w,kappa_j_tminus1,sigma,agej,Jr,pension) ReturnFn_nod_z_noe_nosemiz(aprime,a,z,r,w,kappa_j_tminus1,sigma,agej,Jr,pension);
ReturnFnOK=@(aprime,a,z,r,w,kappalag,sigma,agej,Jr,pension) ReturnFn_nod_z_noe_nosemiz(aprime,a,z,r,w,kappalag,sigma,agej,Jr,pension);
for ff=1:length(fastOLGopts)
    transpathoptionsV.fastOLG=fastOLGopts(ff);
    transpathoptionsE.fastOLG=fastOLGopts(ff);
    [VPathL,PolicyPathL]=ValueFnOnTransPath_Case1_FHorz(PricePath, ParamPathK, T, V_finalB, Policy_finalB, Params, n_d, n_a, n_z, N_j, d_grid, a_grid, z_grid, pi_z, DiscountFactorParamNames, ReturnFnLK, transpathoptionsV, vfoptions);
    [VPathO,PolicyPathO]=ValueFnOnTransPath_Case1_FHorz(PricePath, ParamPathK, T, V_finalB, Policy_finalB, Params, n_d, n_a, n_z, N_j, d_grid, a_grid, z_grid, pi_z, DiscountFactorParamNames, ReturnFnOK, transpathoptionsV, vfoptions);
    [VPathU,~]=ValueFnOnTransPath_Case1_FHorz(PricePath, ParamPathK, T, V_finalB, Policy_finalB, Params, n_d, n_a, n_z, N_j, d_grid, a_grid, z_grid, pi_z, DiscountFactorParamNames, ReturnFnUB, transpathoptionsV, vfoptions);
    fprintf('ReturnFn lags (H2) age-dependent kappa_j_tminus1, fastOLG=%i: ValueFnOnTransPath vs the shifted path, this should be zero, V: %.3e, Policy: %.3e \n',fastOLGopts(ff),max(abs(VPathL(:)-VPathO(:))),max(abs(PolicyPathL(:)-PolicyPathO(:))))
    fprintf('ReturnFn lags (H2) age-dependent kappa_j_tminus1, fastOLG=%i: for scale, lagged vs unlagged V, should NOT be zero: %.3e \n',fastOLGopts(ff),max(abs(VPathL(:)-VPathU(:))))
    [~,GEL]=TransitionPath_Case1_FHorz(PricePath, ParamPathK, T, V_finalB, AgentDist_initialB, jequaloneDistB, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFnLK, FnsToEvaluateB, GeneralEqmEqnsP, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptionsE, simoptions, vfoptions);
    [~,GEO]=TransitionPath_Case1_FHorz(PricePath, ParamPathK, T, V_finalB, AgentDist_initialB, jequaloneDistB, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFnOK, FnsToEvaluateB, GeneralEqmEqnsP, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptionsE, simoptions, vfoptions);
    fprintf('ReturnFn lags (H2) age-dependent kappa_j_tminus1, fastOLG=%i: TransitionPath (Step1), assets path vs the shifted path, this should be zero: %.3e \n',fastOLGopts(ff),max(abs(GEL.g-GEO.g)))
end

%% (I) A real general eqm path whose only lag is in the ReturnFn, solved by Anderson
% Model (B). The condition itself has no lags: r_t = 0.05*(1+A_t)^(-0.5). So the parser finds r_tminus1 and
% w_tminus1 ONLY in the ReturnFn. On a moving path the oracle cannot be built in advance (it depends on the
% answer), so: the answer, re-evaluated with the oracle built from it, must give back exactly the conditions
% Anderson returned.
GeneralEqmEqnsI.rmarket=@(r,assets) r-0.05*(1+assets)^(-0.5);
transpathoptionsI=transpathoptionsbaseline;
transpathoptionsI.fastOLG=1;
transpathoptionsI.GEnewprice=2;
transpathoptionsI.GEnewprice2.howtoupdate={'rmarket','r',0,0.5};
transpathoptionsI.maxiter=200;
transpathoptionsI.initialvalues=initialvalues;
transpathoptionsI.verbose=0;
[PricePathI,GEcondnPathI]=TransitionPath_Case1_FHorz(PricePath, ParamPath, T, V_finalB, AgentDist_initialB, jequaloneDistB, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFnLB, FnsToEvaluateB, GeneralEqmEqnsI, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptionsI, simoptions, vfoptions);
fprintf('ReturnFn lags (I) GE path, Anderson, GE condn distance, this should be close to zero: %.3e \n',max(abs(GEcondnPathI.rmarket)))
fprintf('ReturnFn lags (I) GE path: how far Anderson moved r from the starting guess, should NOT be zero: %.3e \n',max(abs(gather(PricePathI.r(:))-PricePath.r(:))))
% Re-evaluate the answer with the oracle built from it (the probe: factor=0, maxiter=1)
ParamPathIO=ParamPath;
ParamPathIO.rlag=[initialvalues.r, reshape(gather(PricePathI.r(1:T-1)),1,[])];
ParamPathIO.wlag=[initialvalues.w, ParamPath.w(1:T-1)];
transpathoptionsIE=transpathoptionsE;
transpathoptionsIE.fastOLG=1;
transpathoptionsIE.GEnewprice3.howtoupdate={'rmarket','r',0,0};
PricePathIrow.r=reshape(gather(PricePathI.r),1,[]);
[~,GEcondnPathIO]=TransitionPath_Case1_FHorz(PricePathIrow, ParamPathIO, T, V_finalB, AgentDist_initialB, jequaloneDistB, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFnOB, FnsToEvaluateB, GeneralEqmEqnsI, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptionsIE, simoptions, vfoptions);
fprintf('ReturnFn lags (I) GE path: conditions Anderson returned vs its answer re-evaluated with the shifted paths, this should be zero: %.3e \n',max(abs(GEcondnPathI.rmarket(:)-GEcondnPathIO.rmarket(:))))

%% (J) quasi-Newton FullJacobian: the triangular build vs the plain loop, with a ReturnFn _tminus1
% FullJacobianReuseVpath=1 restarts the backward pass after the perturbed period and reuses the baseline for the
% rest. With r_tminus1 in the ReturnFn, the period after the perturbed one also reads the perturbed price, so the
% restart has to be one period later. The two must agree to machine precision. maxiter=1: one Jacobian, one step.
% A short path (TJ periods) because the plain loop is one full path solve per period.
TJ=20;
PricePathJ.r=PricePath.r(1:TJ);
ParamPathJ.w=ParamPath.w(1:TJ);
for ff=1:length(fastOLGopts)
    transpathoptionsJ=transpathoptionsbaseline;
    transpathoptionsJ.fastOLG=fastOLGopts(ff);
    transpathoptionsJ.maxiter=1;
    transpathoptionsJ.GEnewprice=1;
    transpathoptionsJ.verbose=0;
    transpathoptionsJ.initialvalues=initialvalues;
    transpathoptionsJ.GEnewprice1.Jacobianmethod='FullJacobian';
    transpathoptionsJ.GEnewprice1.BroydenRegularisation='minimumnorm';
    transpathoptionsJ.GEnewprice1.FullJacobianReuseVpath=0; % the plain loop
    PricePathJ1=TransitionPath_Case1_FHorz(PricePathJ, ParamPathJ, TJ, V_finalB, AgentDist_initialB, jequaloneDistB, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFnLB, FnsToEvaluateB, GeneralEqmEqnsI, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptionsJ, simoptions, vfoptions);
    transpathoptionsJ.GEnewprice1.FullJacobianReuseVpath=1; % the triangular build
    PricePathJ2=TransitionPath_Case1_FHorz(PricePathJ, ParamPathJ, TJ, V_finalB, AgentDist_initialB, jequaloneDistB, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFnLB, FnsToEvaluateB, GeneralEqmEqnsI, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptionsJ, simoptions, vfoptions);
    fprintf('ReturnFn lags (J) fastOLG=%i, FullJacobian plain loop vs triangular, one iteration, this should be zero: %.3e \n',fastOLGopts(ff),max(abs(gather(PricePathJ2.r(:))-gather(PricePathJ1.r(:)))))
    fprintf('ReturnFn lags (J) fastOLG=%i, FullJacobian, for scale, how far the step moved r, should NOT be zero: %.3e \n',fastOLGopts(ff),max(abs(gather(PricePathJ1.r(:))-PricePathJ.r(:))))
end

%% (K) The refusals, each by its message
err=zeros(1,10);
vfoptions=struct();
simoptions=struct();
transpathoptionsE.fastOLG=1;
transpathoptionsV.fastOLG=1;
% (K1) the ReturnFn cannot use _tplus1, in TransitionPath_Case1_FHorz
ReturnFnK=@(aprime,a,z,r_tplus1,w,kappa_j,sigma,agej,Jr,pension) ReturnFn_nod_z_noe_nosemiz(aprime,a,z,r_tplus1,w,kappa_j,sigma,agej,Jr,pension);
try
    TransitionPath_Case1_FHorz(PricePath, ParamPath, T, V_finalB, AgentDist_initialB, jequaloneDistB, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFnK, FnsToEvaluateB, GeneralEqmEqnsP, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptionsE, simoptions, vfoptions);
catch ME
    err(1)=contains(ME.message,'ReturnFn cannot use _tplus1 inputs');
end
% (K2) and in ValueFnOnTransPath_Case1_FHorz
try
    ValueFnOnTransPath_Case1_FHorz(PricePath, ParamPath, T, V_finalB, Policy_finalB, Params, n_d, n_a, n_z, N_j, d_grid, a_grid, z_grid, pi_z, DiscountFactorParamNames, ReturnFnK, transpathoptionsV, vfoptions);
catch ME
    err(2)=contains(ME.message,'ReturnFn cannot use _tplus1 inputs');
end
% (K3) a ReturnFn _tminus1 without its initial value
transpathoptionsK=transpathoptionsE;
transpathoptionsK.initialvalues=rmfield(initialvalues,'r');
try
    TransitionPath_Case1_FHorz(PricePath, ParamPath, T, V_finalB, AgentDist_initialB, jequaloneDistB, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFnLB, FnsToEvaluateB, GeneralEqmEqnsP, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptionsK, simoptions, vfoptions);
catch ME
    err(3)=contains(ME.message,'but it is not in transpathoptions.initialvalues');
end
% (K4) a ReturnFn _tminus1 of an aggregate variable
ReturnFnK=@(aprime,a,z,r,w,kappa_j,sigma,agej,Jr,pension,assets_tminus1) ReturnFn_nod_z_noe_nosemiz(aprime,a,z,r,w*assets_tminus1,kappa_j,sigma,agej,Jr,pension);
try
    TransitionPath_Case1_FHorz(PricePath, ParamPath, T, V_finalB, AgentDist_initialB, jequaloneDistB, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFnK, FnsToEvaluateB, GeneralEqmEqnsP, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptionsE, simoptions, vfoptions);
catch ME
    err(4)=contains(ME.message,'is neither in PricePath nor in ParamPath');
end
% (K5) a discount factor _tplus1 of something that is not on the path
try
    ValueFnOnTransPath_Case1_FHorz(PricePath, ParamPath, T, V_finalB, Policy_finalB, Params, n_d, n_a, n_z, N_j, d_grid, a_grid, z_grid, pi_z, {'beta','sigma_tplus1'}, ReturnFnUB, transpathoptionsV, vfoptions);
catch ME
    err(5)=contains(ME.message,'is neither in PricePath nor in ParamPath');
end
% (K6) a stockvar cannot be lagged in the ReturnFn (its lag comes from the forward iteration)
transpathoptionsK=transpathoptionsE;
transpathoptionsK.stockvars={'r'};
try
    TransitionPath_Case1_FHorz(PricePath, ParamPath, T, V_finalB, AgentDist_initialB, jequaloneDistB, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFnLB, FnsToEvaluateB, GeneralEqmEqnsP, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptionsK, simoptions, vfoptions);
catch ME
    err(6)=contains(ME.message,'cannot be used in the ReturnFn or discount factor');
end
% (K7) on an uncertain transition path the ReturnFn can use _tminus1 (the parent node, see CoreFHorzUncertainTPathTests
% doPart(15)) but, as everywhere, not _tplus1
pi_SK=[0.75,0.25;0,1]; T1K=2; T2K=4;
PricePathU.r=[PricePath.r; PricePath.r];
ParamPathU.w=[ParamPath.w; ParamPath.w];
ReturnFnK=@(aprime,a,z,r_tplus1,w,kappa_j,sigma,agej,Jr,pension) ReturnFn_nod_z_noe_nosemiz(aprime,a,z,r_tplus1,w,kappa_j,sigma,agej,Jr,pension);
try
    ValueFnOnUncertainTransPath_FHorz(PricePathU, ParamPathU, T, T1K, T2K, pi_SK, 1, struct('S1',V_finalB,'S2',V_finalB), struct('S1',Policy_finalB,'S2',Policy_finalB), Params, n_d,n_a,n_z,N_j, d_grid,a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFnK, transpathoptionsV, vfoptions);
catch ME
    err(7)=contains(ME.message,'ReturnFn cannot use _tplus1 inputs');
end
% (K8) not yet with an experience asset (its backward loops are its own copies). Refused before the experience asset is solved,
% so V_final and Policy_final only need to exist.
vfoptionsK=struct();
vfoptionsK.experienceasset=1;
vfoptionsK.aprimeFn=@(d,a2) a2;
ReturnFnK=@(d,a1prime,a1,a2,z,r_tminus1,w,kappa_j,sigma,agej,Jr,pension) ReturnFn_nod_z_noe_nosemiz(a1prime,a1,z,r_tminus1,w*a2*d,kappa_j,sigma,agej,Jr,pension);
try
    ValueFnOnTransPath_Case1_FHorz(PricePath, ParamPath, T, V_finalB, Policy_finalB, Params, 2, [n_a,3], n_z, N_j, [0;1], [a_grid;linspace(0,1,3)'], z_grid, pi_z, DiscountFactorParamNames, ReturnFnK, transpathoptionsV, vfoptionsK);
catch ME
    err(8)=contains(ME.message,'is not yet implemented on a transition path with an experience asset');
end
% (K9) not yet with quasi-hyperbolic discounting (its backward loops are its own copies)
vfoptionsK=struct();
vfoptionsK.exoticpreferences='QuasiHyperbolic';
vfoptionsK.QHadditionaldiscount='beta0';
try
    ValueFnOnTransPath_Case1_FHorz(PricePath, ParamPath, T, V_finalB, Policy_finalB, Params, n_d, n_a, n_z, N_j, d_grid, a_grid, z_grid, pi_z, DiscountFactorParamNames, ReturnFnLB, transpathoptionsV, vfoptionsK);
catch ME
    err(9)=contains(ME.message,'is not yet implemented on a transition path with quasi-hyperbolic discounting');
end
% (K10) quasi-Newton with the LudwigStationary Jacobian (built from stationary solves, which cannot move a _tminus1 with its price)
transpathoptionsK=transpathoptionsE;
transpathoptionsK.GEnewprice=1;
transpathoptionsK.GEnewprice1.Jacobianmethod='LudwigStationary';
try
    TransitionPath_Case1_FHorz(PricePath, ParamPath, T, V_finalB, AgentDist_initialB, jequaloneDistB, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFnLB, FnsToEvaluateB, GeneralEqmEqnsP, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptionsK, simoptions, vfoptions);
catch ME
    err(10)=contains(ME.message,'''LudwigStationary'' cannot be used when the ReturnFn or discount factor uses _tminus1 or _tplus1');
end
fprintf('ReturnFn lags (K1) a ReturnFn _tplus1 is refused by TransitionPath_Case1_FHorz, should be one: %i \n',err(1))
fprintf('ReturnFn lags (K2) a ReturnFn _tplus1 is refused by ValueFnOnTransPath_Case1_FHorz, should be one: %i \n',err(2))
fprintf('ReturnFn lags (K3) a ReturnFn _tminus1 without its initial value is refused, should be one: %i \n',err(3))
fprintf('ReturnFn lags (K4) a ReturnFn _tminus1 of an aggregate variable is refused, should be one: %i \n',err(4))
fprintf('ReturnFn lags (K5) a discount factor _tplus1 of a name not on the path is refused, should be one: %i \n',err(5))
fprintf('ReturnFn lags (K6) a ReturnFn _tminus1 of a stockvar is refused, should be one: %i \n',err(6))
fprintf('ReturnFn lags (K7) a ReturnFn _tplus1 on an uncertain transition path is refused, should be one: %i \n',err(7))
fprintf('ReturnFn lags (K8) a ReturnFn _tminus1 with an experience asset is refused, should be one: %i \n',err(8))
fprintf('ReturnFn lags (K9) a ReturnFn _tminus1 with quasi-hyperbolic discounting is refused, should be one: %i \n',err(9))
fprintf('ReturnFn lags (K10) a ReturnFn _tminus1 with Jacobianmethod=LudwigStationary is refused, should be one: %i \n',err(10))

output=struct();

end

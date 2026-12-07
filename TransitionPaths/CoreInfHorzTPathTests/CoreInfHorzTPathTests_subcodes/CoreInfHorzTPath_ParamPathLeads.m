function output=CoreInfHorzTPath_ParamPathLeads(T,PricePath,ParamPath,n_a,n_z,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,transpathoptionsbaseline)
% _tplus1 of a ParamPath parameter in FnsToEvaluate, GeneralEqmEqns and intermediateEqns on an InfHorz transition path
% (stage 6a; before it only prices could be led there). WRITTEN 2026-12-07, before the first run.
%
% THE RULE: w_tplus1 is w in period t+1, and at t=T-1 it is period T (the final stationary eqm), as a price's _tplus1.
% THE METHOD, as CoreInfHorzTPath_tminus1tplus1: the shift written by hand as a ParamPath entry of its own,
% wlead=[w(2:T), w(T)], read by the same function, must give IDENTICAL general eqm conditions; for scale the unled
% version must not. The evaluate-only probe (factor 0, maxiter=1) returns the conditions at the path handed in.
%   (1) w_tplus1 in a GE eqn
%   (2) w_tplus1 in a FnsToEvaluate
%   (3) w_tplus1 in an intermediateEqn
%   (4) a ParamPath lead and a price lead in the same GE eqn, the parameter's name sorting BEFORE the price's (kpar <
%       r): the parser used to index the price leads by the position of the name among all the _tplus1 names, which
%       is only right while every _tplus1 is a price
%   (5) EvalFnOnTransPath_AggVars_InfHorz and EvalFnOnTransPath_AllStats_InfHorz with the FnsToEvaluate of (2): the same
%       aggregate as inside the transition path
%   (6) refusals: a _tplus1 of a name that is neither a price nor a ParamPath parameter; quasi-Newton with the
%       LudwigStationary Jacobian and a ParamPath lead in the GE eqns, without LudwigGeneralEqmEqns

vfoptions=struct();
simoptions=struct();
n_d=0; d_grid=[];
ReturnFn=@(aprime,a,z,r,w,sigma) ReturnFn_nod_z_noe_nosemiz(aprime,a,z,r,w,sigma);
FnsToEvaluate.assets=@(aprime,a,z) a;
FnsToEvaluate.earnings=@(aprime,a,z,w) w*z;

[V_final,Policy_final]=ValueFnIter_InfHorz(n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptions);
AgentDist_initial=StationaryDist_InfHorz(Policy_final,n_d,n_a,n_z,pi_z,simoptions,Params,[]);

%% The oracles: the shifted series, as ParamPath entries of their own
ParamPathO=ParamPath;
ParamPathO.wlead=[ParamPath.w(2:T), ParamPath.w(T)]; % at t=T-1 the lead is period T
ParamPathO.kpar=1+0.1*sin((1:T)/7); % a second ParamPath parameter, whose name sorts before r
ParamPathO.kparlead=[ParamPathO.kpar(2:T), ParamPathO.kpar(T)];
PricePathO=PricePath;
rlead=[PricePath.r(2:T), PricePath.r(T)];
ParamPathO.rlead=rlead;
Params.wlead=ParamPathO.wlead(1);
Params.kpar=ParamPathO.kpar(1);
Params.kparlead=ParamPathO.kparlead(1);
Params.rlead=rlead(1);
Params.x_tplus1=1; % only for the refusal (6)

transpathoptionsE=transpathoptionsbaseline;
transpathoptionsE.maxiter=1;
transpathoptionsE.GEnewprice=2;
transpathoptionsE.GEnewprice2.howtoupdate={'g','r',0,0};
transpathoptionsE.verbose=0;
fprintf('NOTE: the checks below run the solver at maxiter=1 purely to evaluate the GE conditions at a given path, so \n')
fprintf('      each emits an expected "reached maxiter (1) without convergence" warning. \n')

%% (1) w_tplus1 in a GE eqn
GE1.g=@(w_tplus1,earnings) w_tplus1*earnings;
GE1O.g=@(wlead,earnings) wlead*earnings;
GE1U.g=@(w,earnings) w*earnings;
[~,P1]=TransitionPath_InfHorz(PricePathO, ParamPathO, T, V_final, AgentDist_initial, n_d, n_a, n_z, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE1, Params, DiscountFactorParamNames, transpathoptionsE, simoptions, vfoptions, []);
[~,P1O]=TransitionPath_InfHorz(PricePathO, ParamPathO, T, V_final, AgentDist_initial, n_d, n_a, n_z, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE1O, Params, DiscountFactorParamNames, transpathoptionsE, simoptions, vfoptions, []);
[~,P1U]=TransitionPath_InfHorz(PricePathO, ParamPathO, T, V_final, AgentDist_initial, n_d, n_a, n_z, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE1U, Params, DiscountFactorParamNames, transpathoptionsE, simoptions, vfoptions, []);
fprintf('ParamPath _tplus1 (1): w_tplus1 in a GE eqn vs the shifted path, this should be zero: %.3e \n',max(abs(P1.g-P1O.g)))
fprintf('ParamPath _tplus1 (1): for scale, w_tplus1 vs w in the same GE eqn, should NOT be zero: %.3e \n',max(abs(P1.g-P1U.g)))

%% (2) w_tplus1 in a FnsToEvaluate
FnsToEvaluate2=FnsToEvaluate; FnsToEvaluate2.x=@(aprime,a,z,w_tplus1) w_tplus1*z+a;
FnsToEvaluate2O=FnsToEvaluate; FnsToEvaluate2O.x=@(aprime,a,z,wlead) wlead*z+a;
FnsToEvaluate2U=FnsToEvaluate; FnsToEvaluate2U.x=@(aprime,a,z,w) w*z+a;
GE2.g=@(x) x;
[~,P2]=TransitionPath_InfHorz(PricePathO, ParamPathO, T, V_final, AgentDist_initial, n_d, n_a, n_z, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate2, GE2, Params, DiscountFactorParamNames, transpathoptionsE, simoptions, vfoptions, []);
[~,P2O]=TransitionPath_InfHorz(PricePathO, ParamPathO, T, V_final, AgentDist_initial, n_d, n_a, n_z, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate2O, GE2, Params, DiscountFactorParamNames, transpathoptionsE, simoptions, vfoptions, []);
[~,P2U]=TransitionPath_InfHorz(PricePathO, ParamPathO, T, V_final, AgentDist_initial, n_d, n_a, n_z, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate2U, GE2, Params, DiscountFactorParamNames, transpathoptionsE, simoptions, vfoptions, []);
fprintf('ParamPath _tplus1 (2): w_tplus1 in a FnsToEvaluate vs the shifted path, this should be zero: %.3e \n',max(abs(P2.g-P2O.g)))
fprintf('ParamPath _tplus1 (2): for scale, w_tplus1 vs w in the same FnsToEvaluate, should NOT be zero: %.3e \n',max(abs(P2.g-P2U.g)))

%% (3) w_tplus1 in an intermediateEqn
transpathoptions3=transpathoptionsE;
transpathoptions3.intermediateEqns.m=@(w_tplus1,assets) w_tplus1*assets;
GE3.g=@(m) m;
[~,P3]=TransitionPath_InfHorz(PricePathO, ParamPathO, T, V_final, AgentDist_initial, n_d, n_a, n_z, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE3, Params, DiscountFactorParamNames, transpathoptions3, simoptions, vfoptions, []);
transpathoptions3.intermediateEqns.m=@(wlead,assets) wlead*assets;
[~,P3O]=TransitionPath_InfHorz(PricePathO, ParamPathO, T, V_final, AgentDist_initial, n_d, n_a, n_z, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE3, Params, DiscountFactorParamNames, transpathoptions3, simoptions, vfoptions, []);
transpathoptions3.intermediateEqns.m=@(w,assets) w*assets;
[~,P3U]=TransitionPath_InfHorz(PricePathO, ParamPathO, T, V_final, AgentDist_initial, n_d, n_a, n_z, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE3, Params, DiscountFactorParamNames, transpathoptions3, simoptions, vfoptions, []);
fprintf('ParamPath _tplus1 (3): w_tplus1 in an intermediateEqn vs the shifted path, this should be zero: %.3e \n',max(abs(P3.g-P3O.g)))
fprintf('ParamPath _tplus1 (3): for scale, w_tplus1 vs w in the same intermediateEqn, should NOT be zero: %.3e \n',max(abs(P3.g-P3U.g)))

%% (4) a ParamPath lead and a price lead in the same GE eqn, the parameter's name sorting before the price's
GE4.g=@(kpar_tplus1,r_tplus1,assets) kpar_tplus1*assets+10*r_tplus1;
GE4O.g=@(kparlead,rlead,assets) kparlead*assets+10*rlead;
GE4U.g=@(kpar,r,assets) kpar*assets+10*r;
[~,P4]=TransitionPath_InfHorz(PricePathO, ParamPathO, T, V_final, AgentDist_initial, n_d, n_a, n_z, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE4, Params, DiscountFactorParamNames, transpathoptionsE, simoptions, vfoptions, []);
[~,P4O]=TransitionPath_InfHorz(PricePathO, ParamPathO, T, V_final, AgentDist_initial, n_d, n_a, n_z, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE4O, Params, DiscountFactorParamNames, transpathoptionsE, simoptions, vfoptions, []);
[~,P4U]=TransitionPath_InfHorz(PricePathO, ParamPathO, T, V_final, AgentDist_initial, n_d, n_a, n_z, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE4U, Params, DiscountFactorParamNames, transpathoptionsE, simoptions, vfoptions, []);
fprintf('ParamPath _tplus1 (4): kpar_tplus1 and r_tplus1 (kpar sorts first) in one GE eqn vs the shifted paths, this should be zero: %.3e \n',max(abs(P4.g-P4O.g)))
fprintf('ParamPath _tplus1 (4): for scale, led vs unled, should NOT be zero: %.3e \n',max(abs(P4.g-P4U.g)))

%% (5) EvalFnOnTransPath_AggVars_InfHorz and EvalFnOnTransPath_AllStats_InfHorz with w_tplus1 in a FnsToEvaluate
[~,PolicyPath5]=ValueFnOnTransPath_InfHorz(PricePathO, ParamPathO, T, V_final, Policy_final, Params, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFn, transpathoptionsbaseline, vfoptions);
AgentDistPath5=AgentDistOnTransPath_InfHorz(AgentDist_initial, PricePathO, ParamPathO, PolicyPath5, n_d,n_a,n_z, pi_z, T, Params, transpathoptionsbaseline, simoptions);
AggVarsPath5=EvalFnOnTransPath_AggVars_InfHorz(FnsToEvaluate2, AgentDistPath5, PolicyPath5, PricePathO, ParamPathO, Params, T, n_d, n_a, n_z, d_grid, a_grid,z_grid, transpathoptionsbaseline, simoptions);
fprintf('ParamPath _tplus1 (5): EvalFnOnTransPath_AggVars, x with w_tplus1 vs inside the transition path, this should be zero: %.3e \n',max(abs(gather(AggVarsPath5.x.Mean(1:T-1))-gather(P2.g(:)'))))
AllStatsPath5=EvalFnOnTransPath_AllStats_InfHorz(FnsToEvaluate2, AgentDistPath5, PolicyPath5, PricePathO, ParamPathO, Params, T, n_d, n_a, n_z, d_grid, a_grid, z_grid, transpathoptionsbaseline, simoptions);
fprintf('ParamPath _tplus1 (5): EvalFnOnTransPath_AllStats, the Mean of x with w_tplus1 vs inside the transition path, this should be zero: %.3e \n',max(abs(gather(AllStatsPath5.x.Mean(1:T-1))-gather(P2.g(:)'))))
AggVarsPath5O=EvalFnOnTransPath_AggVars_InfHorz(FnsToEvaluate2O, AgentDistPath5, PolicyPath5, PricePathO, ParamPathO, Params, T, n_d, n_a, n_z, d_grid, a_grid,z_grid, transpathoptionsbaseline, simoptions);
fprintf('ParamPath _tplus1 (5): EvalFnOnTransPath_AggVars, x with w_tplus1 vs with the shifted path, over all T periods, this should be zero: %.3e \n',max(abs(gather(AggVarsPath5.x.Mean(:))-gather(AggVarsPath5O.x.Mean(:)))))

%% (6) Refusals, each by its message
err=zeros(1,2);
GE6.g=@(x_tplus1,assets) x_tplus1*assets;
try
    TransitionPath_InfHorz(PricePathO, ParamPathO, T, V_final, AgentDist_initial, n_d, n_a, n_z, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE6, Params, DiscountFactorParamNames, transpathoptionsE, simoptions, vfoptions, []);
catch ME
    err(1)=contains(ME.message,'NEITHER a price, NOR a ParamPath parameter, NOR an aggregate');
end
transpathoptions6=transpathoptionsbaseline;
transpathoptions6.GEnewprice=1;
transpathoptions6.GEnewprice1.Jacobianmethod='LudwigStationary';
transpathoptions6.GEnewprice1.howtoupdate={'g','r',0,0.1};
transpathoptions6.maxiter=1;
transpathoptions6.verbose=0;
try
    TransitionPath_InfHorz(PricePathO, ParamPathO, T, V_final, AgentDist_initial, n_d, n_a, n_z, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE1, Params, DiscountFactorParamNames, transpathoptions6, simoptions, vfoptions, []);
catch ME
    err(2)=contains(ME.message,'LudwigGeneralEqmEqns');
end
fprintf('ParamPath _tplus1 (6): a _tplus1 of a name that is neither a price nor a ParamPath parameter is refused, should be one: %i \n',err(1))
fprintf('ParamPath _tplus1 (6): LudwigStationary with a ParamPath _tplus1 in the GE eqns needs LudwigGeneralEqmEqns, should be one: %i \n',err(2))

output=struct();

end

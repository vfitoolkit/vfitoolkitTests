function output=CoreInfHorzTPath_AggVarsLeads(T,PricePath,ParamPath,n_a,n_a_GE,n_z,a_grid,a_grid_GE,z_grid,pi_z,Params,DiscountFactorParamNames,transpathoptionsbaseline)
% _tplus1 of an aggregate in GeneralEqmEqns and intermediateEqns on an InfHorz transition path (stage 6b).
% WRITTEN 2026-12-07, before the first run.
%
% THE RULE: assets_tplus1 is the aggregate in period t+1, and at t=T-1 it is transpathoptions.finalvalues.assets (the
% final stationary eqm). FnsToEvaluate cannot use it (they are evaluated in the forward iteration, before the next
% period's aggregates exist). With updatepert=0 (the default) every intermediateEqn and general eqm condition is now
% evaluated after the forward iteration, in a loop of its own; the rest of the bank checks that nothing else moved.
% THE METHOD, as CoreInfHorzTPath_ParamPathLeads: the evaluate-only probe (factor 0, maxiter=1) first returns the
% aggregate path itself (a GE condition that is just assets). That path, shifted by hand, is put in ParamPath as an
% entry of its own (Alead), and the same function reading Alead must give IDENTICAL general eqm conditions; for
% scale the unled version must not.
%   (1) assets_tplus1 in a GE eqn
%   (2) assets_tplus1 in an intermediateEqn
%   (3) assets_tminus1 and assets_tplus1 of the same aggregate in one GE eqn (the lag is now also read in the loop after
%       the forward iteration)
%   (4) the workaround for a FnsToEvaluate that would use the lead: an intermediateEqn assets_tplus1*assets vs a
%       FnsToEvaluate Alead*a (the same number, summed in a different order)
%   (5) a real general eqm path with the lead, solved by shooting, Anderson and quasi-Newton FullJacobian (plain loop
%       and triangular build), which must agree
%   (6) refusals, each by its message

vfoptions=struct();
simoptions=struct();
n_d=0; d_grid=[];
ReturnFn=@(aprime,a,z,r,w,sigma) ReturnFn_nod_z_noe_nosemiz(aprime,a,z,r,w,sigma);
FnsToEvaluate.assets=@(aprime,a,z) a;
FnsToEvaluate.earnings=@(aprime,a,z,w) w*z;

[V_final,Policy_final]=ValueFnIter_InfHorz(n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptions);
AgentDist_initial=StationaryDist_InfHorz(Policy_final,n_d,n_a,n_z,pi_z,simoptions,Params,[]);

transpathoptionsE=transpathoptionsbaseline;
transpathoptionsE.maxiter=1;
transpathoptionsE.GEnewprice=2;
transpathoptionsE.GEnewprice2.howtoupdate={'g','r',0,0};
transpathoptionsE.verbose=0;
fprintf('NOTE: the checks below run the solver at maxiter=1 purely to evaluate the GE conditions at a given path, so \n')
fprintf('      each emits an expected "reached maxiter (1) without convergence" warning. \n')

%% (0) The aggregate path itself, and the oracles built from it
GE0.g=@(assets) assets;
[~,P0]=TransitionPath_InfHorz(PricePath, ParamPath, T, V_final, AgentDist_initial, n_d, n_a, n_z, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE0, Params, DiscountFactorParamNames, transpathoptionsE, simoptions, vfoptions, []);
Apath=gather(P0.g(:)'); % 1-by-(T-1)
finalA=1.1*Apath(T-1); % any value will do, it only has to be distinct from Apath(T-1) so that period T-1 is checked
initialA=0.9*Apath(1);
transpathoptionsE.finalvalues.assets=finalA;
transpathoptionsE.initialvalues.assets=initialA;
ParamPathO=ParamPath;
ParamPathO.Alead=[Apath(2:T-1), finalA, finalA]; % period T is never read
ParamPathO.Alag=[initialA, Apath(1:T-2), Apath(T-1)]; % period T is never read
Params.Alead=ParamPathO.Alead(1);
Params.Alag=ParamPathO.Alag(1);
fprintf('Aggregate _tplus1 (0): the probe returned the aggregate path, should NOT be zero: %.3e \n',max(abs(Apath)))

%% (1) assets_tplus1 in a GE eqn
GE1.g=@(assets_tplus1,earnings) assets_tplus1*earnings;
GE1O.g=@(Alead,earnings) Alead*earnings;
GE1U.g=@(assets,earnings) assets*earnings;
[~,P1]=TransitionPath_InfHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, n_d, n_a, n_z, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE1, Params, DiscountFactorParamNames, transpathoptionsE, simoptions, vfoptions, []);
[~,P1O]=TransitionPath_InfHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, n_d, n_a, n_z, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE1O, Params, DiscountFactorParamNames, transpathoptionsE, simoptions, vfoptions, []);
[~,P1U]=TransitionPath_InfHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, n_d, n_a, n_z, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE1U, Params, DiscountFactorParamNames, transpathoptionsE, simoptions, vfoptions, []);
fprintf('Aggregate _tplus1 (1): assets_tplus1 in a GE eqn vs the shifted path, this should be zero: %.3e \n',max(abs(P1.g-P1O.g)))
fprintf('Aggregate _tplus1 (1): assets_tplus1 in a GE eqn vs the shifted path, period T-1 only (finalvalues), this should be zero: %.3e \n',abs(P1.g(T-1)-P1O.g(T-1)))
fprintf('Aggregate _tplus1 (1): for scale, assets_tplus1 vs assets in the same GE eqn, should NOT be zero: %.3e \n',max(abs(P1.g-P1U.g)))

%% (2) assets_tplus1 in an intermediateEqn
transpathoptions2=transpathoptionsE;
transpathoptions2.intermediateEqns.m=@(assets_tplus1,w) assets_tplus1*w;
GE2.g=@(m) m;
[~,P2]=TransitionPath_InfHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, n_d, n_a, n_z, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE2, Params, DiscountFactorParamNames, transpathoptions2, simoptions, vfoptions, []);
transpathoptions2.intermediateEqns.m=@(Alead,w) Alead*w;
[~,P2O]=TransitionPath_InfHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, n_d, n_a, n_z, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE2, Params, DiscountFactorParamNames, transpathoptions2, simoptions, vfoptions, []);
transpathoptions2.intermediateEqns.m=@(assets,w) assets*w;
[~,P2U]=TransitionPath_InfHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, n_d, n_a, n_z, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE2, Params, DiscountFactorParamNames, transpathoptions2, simoptions, vfoptions, []);
fprintf('Aggregate _tplus1 (2): assets_tplus1 in an intermediateEqn vs the shifted path, this should be zero: %.3e \n',max(abs(P2.g-P2O.g)))
fprintf('Aggregate _tplus1 (2): for scale, assets_tplus1 vs assets in the same intermediateEqn, should NOT be zero: %.3e \n',max(abs(P2.g-P2U.g)))

%% (3) assets_tminus1 and assets_tplus1 in one GE eqn
GE3.g=@(assets_tminus1,assets_tplus1,assets) assets_tminus1+2*assets_tplus1-0.5*assets;
GE3O.g=@(Alag,Alead,assets) Alag+2*Alead-0.5*assets;
GE3U.g=@(assets) assets+2*assets-0.5*assets;
[~,P3]=TransitionPath_InfHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, n_d, n_a, n_z, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE3, Params, DiscountFactorParamNames, transpathoptionsE, simoptions, vfoptions, []);
[~,P3O]=TransitionPath_InfHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, n_d, n_a, n_z, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE3O, Params, DiscountFactorParamNames, transpathoptionsE, simoptions, vfoptions, []);
[~,P3U]=TransitionPath_InfHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, n_d, n_a, n_z, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE3U, Params, DiscountFactorParamNames, transpathoptionsE, simoptions, vfoptions, []);
fprintf('Aggregate _tplus1 (3): assets_tminus1 and assets_tplus1 in one GE eqn vs the shifted paths, this should be zero: %.3e \n',max(abs(P3.g-P3O.g)))
fprintf('Aggregate _tplus1 (3): for scale, led and lagged vs neither, should NOT be zero: %.3e \n',max(abs(P3.g-P3U.g)))

%% (4) The workaround for a lead in a FnsToEvaluate: an intermediateEqn multiplying the aggregate by the lead
transpathoptions4=transpathoptionsE;
transpathoptions4.intermediateEqns.xagg=@(assets_tplus1,assets) assets_tplus1*assets;
GE4.g=@(xagg) xagg;
[~,P4]=TransitionPath_InfHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, n_d, n_a, n_z, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE4, Params, DiscountFactorParamNames, transpathoptions4, simoptions, vfoptions, []);
FnsToEvaluate4O=FnsToEvaluate; FnsToEvaluate4O.x=@(aprime,a,z,Alead) Alead*a;
GE4O.g=@(x) x;
[~,P4O]=TransitionPath_InfHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, n_d, n_a, n_z, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate4O, GE4O, Params, DiscountFactorParamNames, transpathoptionsE, simoptions, vfoptions, []);
fprintf('Aggregate _tplus1 (4): intermediateEqn assets_tplus1*assets vs a FnsToEvaluate Alead*a, this should be zero: %.3e \n',max(abs(P4.g-P4O.g)))

%% (5) A real general eqm path with the lead, by three solvers
% As CoreInfHorzTPath_ReturnFnLags (I), with the condition averaging this period's and next period's assets.
[V_finalGE,Policy_finalGE]=ValueFnIter_InfHorz(n_d,n_a_GE,n_z,d_grid,a_grid_GE,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptions);
AgentDist_initialGE=StationaryDist_InfHorz(Policy_finalGE,n_d,n_a_GE,n_z,pi_z,simoptions,Params,[]);
[~,P5A]=TransitionPath_InfHorz(PricePath, ParamPath, T, V_finalGE, AgentDist_initialGE, n_d, n_a_GE, n_z, d_grid,a_grid_GE,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE0, Params, DiscountFactorParamNames, transpathoptionsE, simoptions, vfoptions, []);
GE5.rmarket=@(r,assets,assets_tplus1) r-0.05*(1+0.5*assets+0.5*assets_tplus1)^(-0.5);
transpathoptions5=transpathoptionsbaseline;
transpathoptions5.verbose=0;
transpathoptions5.finalvalues.assets=gather(P5A.g(T-1)); % the aggregate of the final period of the starting path
% Shooting
transpathoptions5S=transpathoptions5;
transpathoptions5S.GEnewprice=3;
transpathoptions5S.GEnewprice3.howtoupdate={'rmarket','r',0,0.5};
transpathoptions5S.maxiter=500;
[PricePath5S,GEcondnPath5S]=TransitionPath_InfHorz(PricePath, ParamPath, T, V_finalGE, AgentDist_initialGE, n_d, n_a_GE, n_z, d_grid,a_grid_GE,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE5, Params, DiscountFactorParamNames, transpathoptions5S, simoptions, vfoptions, []);
% Anderson
transpathoptions5A=transpathoptions5;
transpathoptions5A.GEnewprice=2;
transpathoptions5A.GEnewprice2.howtoupdate={'rmarket','r',0,0.5};
[PricePath5A,GEcondnPath5A]=TransitionPath_InfHorz(PricePath, ParamPath, T, V_finalGE, AgentDist_initialGE, n_d, n_a_GE, n_z, d_grid,a_grid_GE,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE5, Params, DiscountFactorParamNames, transpathoptions5A, simoptions, vfoptions, []);
% quasi-Newton, FullJacobian
transpathoptions5Q=transpathoptions5;
transpathoptions5Q.GEnewprice=1;
transpathoptions5Q.maxiter=100;
transpathoptions5Q.GEnewprice1.Jacobianmethod='FullJacobian';
transpathoptions5Q.GEnewprice1.BroydenRegularisation='minimumnorm';
[PricePath5Q,GEcondnPath5Q]=TransitionPath_InfHorz(PricePath, ParamPath, T, V_finalGE, AgentDist_initialGE, n_d, n_a_GE, n_z, d_grid,a_grid_GE,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE5, Params, DiscountFactorParamNames, transpathoptions5Q, simoptions, vfoptions, []);
fprintf('Aggregate _tplus1 (5) GE path, shooting, GE condn distance, this should be close to zero: %.3e \n',max(abs(GEcondnPath5S.rmarket)))
fprintf('Aggregate _tplus1 (5) GE path, Anderson, GE condn distance, this should be close to zero: %.3e \n',max(abs(GEcondnPath5A.rmarket)))
fprintf('Aggregate _tplus1 (5) GE path, quasi-Newton FullJacobian, GE condn distance, this should be close to zero: %.3e \n',max(abs(GEcondnPath5Q.rmarket)))
fprintf('Aggregate _tplus1 (5) GE path, Anderson vs shooting, r, this should be close to zero: %.3e \n',max(abs(PricePath5A.r-PricePath5S.r)))
fprintf('Aggregate _tplus1 (5) GE path, quasi-Newton vs shooting, r, this should be close to zero: %.3e \n',max(abs(PricePath5Q.r-PricePath5S.r)))
fprintf('Aggregate _tplus1 (5) GE path: how far shooting moved r from the starting guess, should NOT be zero: %.3e \n',max(abs(PricePath5S.r-PricePath.r)))
% The triangular FullJacobian against the plain loop, one iteration: must agree to machine precision
transpathoptions5J=transpathoptions5Q;
transpathoptions5J.maxiter=1;
transpathoptions5J.GEnewprice1.FullJacobianReuseVpath=0;
PricePath5J1=TransitionPath_InfHorz(PricePath, ParamPath, T, V_finalGE, AgentDist_initialGE, n_d, n_a_GE, n_z, d_grid,a_grid_GE,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE5, Params, DiscountFactorParamNames, transpathoptions5J, simoptions, vfoptions, []);
transpathoptions5J.GEnewprice1.FullJacobianReuseVpath=1;
PricePath5J2=TransitionPath_InfHorz(PricePath, ParamPath, T, V_finalGE, AgentDist_initialGE, n_d, n_a_GE, n_z, d_grid,a_grid_GE,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE5, Params, DiscountFactorParamNames, transpathoptions5J, simoptions, vfoptions, []);
fprintf('Aggregate _tplus1 (5) FullJacobian plain loop vs triangular, one iteration, this should be zero: %.3e \n',max(abs(PricePath5J2.r-PricePath5J1.r)))
% The answer re-evaluated by the probe, with the lead written as the shifted aggregate path
[~,P5SA]=TransitionPath_InfHorz(PricePath5S, ParamPath, T, V_finalGE, AgentDist_initialGE, n_d, n_a_GE, n_z, d_grid,a_grid_GE,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE0, Params, DiscountFactorParamNames, transpathoptionsE, simoptions, vfoptions, []);
ApathS=gather(P5SA.g(:)');
ParamPath5O=ParamPath;
ParamPath5O.Alead=[ApathS(2:T-1), transpathoptions5.finalvalues.assets, transpathoptions5.finalvalues.assets];
GE5O.rmarket=@(r,assets,Alead) r-0.05*(1+0.5*assets+0.5*Alead)^(-0.5);
transpathoptions5E=transpathoptionsE;
transpathoptions5E.GEnewprice2.howtoupdate={'rmarket','r',0,0};
[~,GEcondnPath5SO]=TransitionPath_InfHorz(PricePath5S, ParamPath5O, T, V_finalGE, AgentDist_initialGE, n_d, n_a_GE, n_z, d_grid,a_grid_GE,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE5O, Params, DiscountFactorParamNames, transpathoptions5E, simoptions, vfoptions, []);
fprintf('Aggregate _tplus1 (5) GE path: conditions shooting returned vs its answer re-evaluated with the shifted path, this should be zero: %.3e \n',max(abs(GEcondnPath5S.rmarket-GEcondnPath5SO.rmarket)))

%% (6) Refusals, each by its message
err=zeros(1,8);
% (6a) a FnsToEvaluate using the lead of an aggregate
FnsToEvaluate6=FnsToEvaluate; FnsToEvaluate6.x=@(aprime,a,z,assets_tplus1) assets_tplus1*a;
try
    TransitionPath_InfHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, n_d, n_a, n_z, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate6, GE1, Params, DiscountFactorParamNames, transpathoptionsE, simoptions, vfoptions, []);
catch ME
    err(1)=contains(ME.message,'FnsToEvaluate cannot use assets_tplus1');
end
% (6b) and in an EvalFn command
[~,PolicyPath6]=ValueFnOnTransPath_InfHorz(PricePath, ParamPath, T, V_final, Policy_final, Params, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFn, transpathoptionsbaseline, vfoptions);
AgentDistPath6=AgentDistOnTransPath_InfHorz(AgentDist_initial, PricePath, ParamPath, PolicyPath6, n_d,n_a,n_z, pi_z, T, Params, transpathoptionsbaseline, simoptions);
try
    EvalFnOnTransPath_AllStats_InfHorz(FnsToEvaluate6, AgentDistPath6, PolicyPath6, PricePath, ParamPath, Params, T, n_d, n_a, n_z, d_grid, a_grid, z_grid, transpathoptionsbaseline, simoptions);
catch ME
    err(2)=contains(ME.message,'FnsToEvaluate cannot use assets_tplus1');
end
% (6c) the lead without its final value
try
    TransitionPath_InfHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, n_d, n_a, n_z, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE1, Params, DiscountFactorParamNames, rmfield(transpathoptionsE,'finalvalues'), simoptions, vfoptions, []);
catch ME
    err(3)=contains(ME.message,'is not in transpathoptions.finalvalues');
end
% (6d) updatepert=1
transpathoptions6=transpathoptionsE;
transpathoptions6.updatepert=1;
transpathoptions6.GEnewprice=3;
transpathoptions6.GEnewprice3.howtoupdate={'g','r',0,0};
try
    TransitionPath_InfHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, n_d, n_a, n_z, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE1, Params, DiscountFactorParamNames, transpathoptions6, simoptions, vfoptions, []);
catch ME
    err(4)=contains(ME.message,'cannot be used with transpathoptions.updatepert=1 or transpathoptions.stockvars');
end
% (6e) stockvars
transpathoptions6.stockvars={'r'};
transpathoptions6.initialvalues.r=PricePath.r(1);
GE6e.g=@(assets_tplus1,earnings,r,r_tminus1) assets_tplus1*earnings+r-r_tminus1;
try
    TransitionPath_InfHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, n_d, n_a, n_z, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE6e, Params, DiscountFactorParamNames, transpathoptions6, simoptions, vfoptions, []);
catch ME
    err(5)=contains(ME.message,'cannot be used with transpathoptions.updatepert=1 or transpathoptions.stockvars');
end
% (6f) quasi-Newton with the LudwigSSJ Jacobian
transpathoptions6=transpathoptionsE;
transpathoptions6.GEnewprice=1;
transpathoptions6.GEnewprice1.howtoupdate={'g','r',0,0.1};
transpathoptions6.GEnewprice1.Jacobianmethod='LudwigSSJ';
try
    TransitionPath_InfHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, n_d, n_a, n_z, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE1, Params, DiscountFactorParamNames, transpathoptions6, simoptions, vfoptions, []);
catch ME
    err(6)=contains(ME.message,'cannot be used when GeneralEqmEqns or intermediateEqns use _tplus1 of an aggregate');
end
% (6g) quasi-Newton with the LudwigStationary Jacobian, without LudwigGeneralEqmEqns
transpathoptions6.GEnewprice1.Jacobianmethod='LudwigStationary';
try
    TransitionPath_InfHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, n_d, n_a, n_z, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE1, Params, DiscountFactorParamNames, transpathoptions6, simoptions, vfoptions, []);
catch ME
    err(7)=contains(ME.message,'LudwigGeneralEqmEqns');
end
% (6h) a _tplus1 of a name that is neither a price, a ParamPath parameter, nor an aggregate
GE6h.g=@(nothing_tplus1,assets) nothing_tplus1*assets;
Params.nothing_tplus1=1;
try
    TransitionPath_InfHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, n_d, n_a, n_z, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE6h, Params, DiscountFactorParamNames, transpathoptionsE, simoptions, vfoptions, []);
catch ME
    err(8)=contains(ME.message,'NEITHER a price, NOR a ParamPath parameter, NOR an aggregate');
end
fprintf('Aggregate _tplus1 (6a): a FnsToEvaluate using assets_tplus1 is refused, should be one: %i \n',err(1))
fprintf('Aggregate _tplus1 (6b): and by EvalFnOnTransPath_AllStats_InfHorz, should be one: %i \n',err(2))
fprintf('Aggregate _tplus1 (6c): assets_tplus1 without transpathoptions.finalvalues.assets is refused, should be one: %i \n',err(3))
fprintf('Aggregate _tplus1 (6d): assets_tplus1 with updatepert=1 is refused, should be one: %i \n',err(4))
fprintf('Aggregate _tplus1 (6e): assets_tplus1 with stockvars is refused, should be one: %i \n',err(5))
fprintf('Aggregate _tplus1 (6f): assets_tplus1 with Jacobianmethod LudwigSSJ is refused, should be one: %i \n',err(6))
fprintf('Aggregate _tplus1 (6g): LudwigStationary with assets_tplus1 in the GE eqns needs LudwigGeneralEqmEqns, should be one: %i \n',err(7))
fprintf('Aggregate _tplus1 (6h): a _tplus1 of a name that is neither a price, a ParamPath parameter, nor an aggregate is refused, should be one: %i \n',err(8))

output=struct();

end

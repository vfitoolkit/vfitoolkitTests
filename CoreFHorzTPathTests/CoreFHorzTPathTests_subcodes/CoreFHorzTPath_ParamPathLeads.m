function output=CoreFHorzTPath_ParamPathLeads(T,PricePath,ParamPath,n_a,n_z,N_j,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,transpathoptionsbaseline)
% _tplus1 of a ParamPath parameter in FnsToEvaluate, GeneralEqmEqns and intermediateEqns on an FHorz transition path
% (stage 6a). The FHorz counterpart of CoreInfHorzTPath_ParamPathLeads. WRITTEN 2026-12-07, before the first run.
%
% THE RULE: w_tplus1 is w in period t+1, and at t=T-1 it is period T, as a price's _tplus1. An age-dependent ParamPath
% parameter (N_j-by-T) leads as a whole age profile: kappa_j_tplus1 for age j in period t is kappa_j of age j in t+1.
% THE METHOD: the shift written by hand as a ParamPath entry of its own (wlead=[w(2:T), w(T)]) must give IDENTICAL
% general eqm conditions; for scale the unled version must not. The evaluate-only probe (shooting, maxiter=1) returns
% the conditions at the path handed in. With transpathoptions.fastOLG=0 and =1:
%   (1) w_tplus1 in a GE eqn
%   (2) w_tplus1 in a FnsToEvaluate
%   (3) w_tplus1 in an intermediateEqn
%   (4) a ParamPath lead and a price lead in one GE eqn, the parameter's name sorting before the price's (kpar < r)
%   (5) an age-dependent ParamPath parameter led in a FnsToEvaluate (kappa_j_tplus1, kappa_j N_j-by-T)
% Then, once:
%   (6) EvalFnOnTransPath_AggVars_Case1_FHorz, EvalFnOnTransPath_AllStats_Case1_FHorz and LifeCycleProfiles_TransPath_FHorz_Case1
%       with w_tplus1 in a FnsToEvaluate vs the same with the shifted path (and AggVars vs inside the transition path)
%   (7) refusals: a _tplus1 of a name that is neither a price nor a ParamPath parameter; LudwigStationary with a ParamPath
%       lead in the GE eqns and no LudwigGeneralEqmEqns; LudwigSSJ with a ParamPath lead in the GE eqns

vfoptions=struct();
simoptions=struct();
n_d=0; d_grid=[];
jequaloneDist=zeros([n_a,n_z],'gpuArray');
jequaloneDist(1,ceil(n_z/2))=1;
ReturnFn=@(aprime,a,z,r,w,kappa_j,sigma,agej,Jr,pension) ReturnFn_nod_z_noe_nosemiz(aprime,a,z,r,w,kappa_j,sigma,agej,Jr,pension);
FnsToEvaluate.assets=@(aprime,a,z) a;
FnsToEvaluate.earnings=@(aprime,a,z,w,kappa_j) w*kappa_j*z;

[V_final,Policy_final]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptions);
AgentDist_initial=StationaryDist_FHorz_Case1(jequaloneDist,AgeWeightParamNames,Policy_final,n_d,n_a,n_z,N_j,pi_z,Params,simoptions);

%% The oracles: the shifted series, as ParamPath entries of their own
ParamPathO=ParamPath;
ParamPathO.wlead=[ParamPath.w(2:T), ParamPath.w(T)]; % at t=T-1 the lead is period T
ParamPathO.kpar=1+0.1*sin((1:T)/7); % a second ParamPath parameter, whose name sorts before r
ParamPathO.kparlead=[ParamPathO.kpar(2:T), ParamPathO.kpar(T)];
ParamPathO.rlead=[PricePath.r(2:T), PricePath.r(T)];
ParamPathK=ParamPathO;
ParamPathK.kappa_j=Params.kappa_j'*[linspace(1.1,1,floor(T/2)),ones(1,T-floor(T/2))]; % N_j-by-T
ParamPathK.kappalead=[ParamPathK.kappa_j(:,2:T), ParamPathK.kappa_j(:,T)];
Params.wlead=ParamPathO.wlead(1);
Params.kpar=ParamPathO.kpar(1);
Params.kparlead=ParamPathO.kparlead(1);
Params.rlead=ParamPathO.rlead(1);
Params.kappalead=Params.kappa_j;
Params.x_tplus1=1; % only for the refusal (7)

transpathoptionsE=transpathoptionsbaseline;
transpathoptionsE.maxiter=1;
transpathoptionsE.GEnewprice=3;
transpathoptionsE.GEnewprice3.howtoupdate={'g','r',0,0.1};
transpathoptionsE.verbose=0;

fastOLGopts=[0,1];
for ff=1:length(fastOLGopts)
    transpathoptionsE.fastOLG=fastOLGopts(ff);
    lab=sprintf('fastOLG=%i',fastOLGopts(ff));
    %% (1) w_tplus1 in a GE eqn
    GE1.g=@(w_tplus1,earnings) w_tplus1*earnings;
    GE1O.g=@(wlead,earnings) wlead*earnings;
    GE1U.g=@(w,earnings) w*earnings;
    [~,P1]=TransitionPath_Case1_FHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE1, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptionsE, simoptions, vfoptions);
    [~,P1O]=TransitionPath_Case1_FHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE1O, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptionsE, simoptions, vfoptions);
    [~,P1U]=TransitionPath_Case1_FHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE1U, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptionsE, simoptions, vfoptions);
    fprintf('FHorz ParamPath _tplus1 (%s): (1) w_tplus1 in a GE eqn vs the shifted path, this should be zero: %.3e \n',lab,max(abs(P1.g-P1O.g)))
    fprintf('FHorz ParamPath _tplus1 (%s): (1) for scale, w_tplus1 vs w in the same GE eqn, should NOT be zero: %.3e \n',lab,max(abs(P1.g-P1U.g)))

    %% (2) w_tplus1 in a FnsToEvaluate
    FnsToEvaluate2=FnsToEvaluate; FnsToEvaluate2.x=@(aprime,a,z,w_tplus1) w_tplus1*z+a;
    FnsToEvaluate2O=FnsToEvaluate; FnsToEvaluate2O.x=@(aprime,a,z,wlead) wlead*z+a;
    FnsToEvaluate2U=FnsToEvaluate; FnsToEvaluate2U.x=@(aprime,a,z,w) w*z+a;
    GE2.g=@(x) x;
    [~,P2]=TransitionPath_Case1_FHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate2, GE2, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptionsE, simoptions, vfoptions);
    [~,P2O]=TransitionPath_Case1_FHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate2O, GE2, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptionsE, simoptions, vfoptions);
    [~,P2U]=TransitionPath_Case1_FHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate2U, GE2, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptionsE, simoptions, vfoptions);
    fprintf('FHorz ParamPath _tplus1 (%s): (2) w_tplus1 in a FnsToEvaluate vs the shifted path, this should be zero: %.3e \n',lab,max(abs(P2.g-P2O.g)))
    fprintf('FHorz ParamPath _tplus1 (%s): (2) for scale, w_tplus1 vs w in the same FnsToEvaluate, should NOT be zero: %.3e \n',lab,max(abs(P2.g-P2U.g)))
    if ff==2
        P2keep=P2; % for (6), fastOLG=1 being the default
    end

    %% (3) w_tplus1 in an intermediateEqn
    transpathoptions3=transpathoptionsE;
    transpathoptions3.intermediateEqns.m=@(w_tplus1,assets) w_tplus1*assets;
    GE3.g=@(m) m;
    [~,P3]=TransitionPath_Case1_FHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE3, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions3, simoptions, vfoptions);
    transpathoptions3.intermediateEqns.m=@(wlead,assets) wlead*assets;
    [~,P3O]=TransitionPath_Case1_FHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE3, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions3, simoptions, vfoptions);
    transpathoptions3.intermediateEqns.m=@(w,assets) w*assets;
    [~,P3U]=TransitionPath_Case1_FHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE3, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions3, simoptions, vfoptions);
    fprintf('FHorz ParamPath _tplus1 (%s): (3) w_tplus1 in an intermediateEqn vs the shifted path, this should be zero: %.3e \n',lab,max(abs(P3.g-P3O.g)))
    fprintf('FHorz ParamPath _tplus1 (%s): (3) for scale, w_tplus1 vs w in the same intermediateEqn, should NOT be zero: %.3e \n',lab,max(abs(P3.g-P3U.g)))

    %% (4) a ParamPath lead and a price lead in one GE eqn, the parameter's name sorting before the price's
    GE4.g=@(kpar_tplus1,r_tplus1,assets) kpar_tplus1*assets+10*r_tplus1;
    GE4O.g=@(kparlead,rlead,assets) kparlead*assets+10*rlead;
    GE4U.g=@(kpar,r,assets) kpar*assets+10*r;
    [~,P4]=TransitionPath_Case1_FHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE4, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptionsE, simoptions, vfoptions);
    [~,P4O]=TransitionPath_Case1_FHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE4O, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptionsE, simoptions, vfoptions);
    [~,P4U]=TransitionPath_Case1_FHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE4U, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptionsE, simoptions, vfoptions);
    fprintf('FHorz ParamPath _tplus1 (%s): (4) kpar_tplus1 and r_tplus1 (kpar sorts first) in one GE eqn vs the shifted paths, this should be zero: %.3e \n',lab,max(abs(P4.g-P4O.g)))
    fprintf('FHorz ParamPath _tplus1 (%s): (4) for scale, led vs unled, should NOT be zero: %.3e \n',lab,max(abs(P4.g-P4U.g)))

    %% (5) an age-dependent ParamPath parameter led in a FnsToEvaluate
    FnsToEvaluate5=FnsToEvaluate; FnsToEvaluate5.y=@(aprime,a,z,kappa_j_tplus1) kappa_j_tplus1*z;
    FnsToEvaluate5O=FnsToEvaluate; FnsToEvaluate5O.y=@(aprime,a,z,kappalead) kappalead*z;
    FnsToEvaluate5U=FnsToEvaluate; FnsToEvaluate5U.y=@(aprime,a,z,kappa_j) kappa_j*z;
    GE5.g=@(y) y;
    [~,P5]=TransitionPath_Case1_FHorz(PricePath, ParamPathK, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate5, GE5, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptionsE, simoptions, vfoptions);
    [~,P5O]=TransitionPath_Case1_FHorz(PricePath, ParamPathK, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate5O, GE5, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptionsE, simoptions, vfoptions);
    [~,P5U]=TransitionPath_Case1_FHorz(PricePath, ParamPathK, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate5U, GE5, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptionsE, simoptions, vfoptions);
    fprintf('FHorz ParamPath _tplus1 (%s): (5) age-dependent kappa_j_tplus1 in a FnsToEvaluate vs the shifted path, this should be zero: %.3e \n',lab,max(abs(P5.g-P5O.g)))
    fprintf('FHorz ParamPath _tplus1 (%s): (5) for scale, kappa_j_tplus1 vs kappa_j, should NOT be zero: %.3e \n',lab,max(abs(P5.g-P5U.g)))
end

%% (6) The commands that evaluate on a given path, with w_tplus1 in a FnsToEvaluate
transpathoptions6=transpathoptionsbaseline;
[~,PolicyPath6]=ValueFnOnTransPath_Case1_FHorz(PricePath, ParamPathO, T, V_final, Policy_final, Params, n_d, n_a, n_z, N_j, d_grid, a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFn, transpathoptions6, vfoptions);
AgentDistPath6=AgentDistOnTransPath_Case1_FHorz(AgentDist_initial, jequaloneDist, PricePath, ParamPathO, PolicyPath6, AgeWeightParamNames,n_d,n_a,n_z,N_j,pi_z, T,Params, transpathoptions6, simoptions);
AggVarsPath6=EvalFnOnTransPath_AggVars_Case1_FHorz(FnsToEvaluate2, AgentDistPath6, PolicyPath6, PricePath, ParamPathO, Params, T, n_d, n_a, n_z, N_j, d_grid, a_grid,z_grid, transpathoptions6, simoptions);
AggVarsPath6O=EvalFnOnTransPath_AggVars_Case1_FHorz(FnsToEvaluate2O, AgentDistPath6, PolicyPath6, PricePath, ParamPathO, Params, T, n_d, n_a, n_z, N_j, d_grid, a_grid,z_grid, transpathoptions6, simoptions);
fprintf('FHorz ParamPath _tplus1 (6): EvalFnOnTransPath_AggVars, x with w_tplus1 vs inside the transition path, this should be zero: %.3e \n',max(abs(gather(AggVarsPath6.x.Mean(1:T-1))-gather(P2keep.g(:)'))))
fprintf('FHorz ParamPath _tplus1 (6): EvalFnOnTransPath_AggVars, x with w_tplus1 vs with the shifted path, all T periods, this should be zero: %.3e \n',max(abs(gather(AggVarsPath6.x.Mean(:))-gather(AggVarsPath6O.x.Mean(:)))))
AllStatsPath6=EvalFnOnTransPath_AllStats_Case1_FHorz(FnsToEvaluate2, AgentDistPath6, PolicyPath6, PricePath, ParamPathO, Params, T, n_d, n_a, n_z, N_j, d_grid, a_grid,z_grid, transpathoptions6, simoptions);
AllStatsPath6O=EvalFnOnTransPath_AllStats_Case1_FHorz(FnsToEvaluate2O, AgentDistPath6, PolicyPath6, PricePath, ParamPathO, Params, T, n_d, n_a, n_z, N_j, d_grid, a_grid,z_grid, transpathoptions6, simoptions);
fprintf('FHorz ParamPath _tplus1 (6): EvalFnOnTransPath_AllStats, the Mean of x with w_tplus1 vs with the shifted path, this should be zero: %.3e \n',max(abs(gather(AllStatsPath6.x.Mean(:))-gather(AllStatsPath6O.x.Mean(:)))))
LCPPath6=LifeCycleProfiles_TransPath_FHorz_Case1(FnsToEvaluate2, AgentDistPath6, PolicyPath6, PricePath, ParamPathO, Params, T, n_d, n_a, n_z, N_j, d_grid, a_grid, z_grid, transpathoptions6, simoptions);
LCPPath6O=LifeCycleProfiles_TransPath_FHorz_Case1(FnsToEvaluate2O, AgentDistPath6, PolicyPath6, PricePath, ParamPathO, Params, T, n_d, n_a, n_z, N_j, d_grid, a_grid, z_grid, transpathoptions6, simoptions);
fprintf('FHorz ParamPath _tplus1 (6): LifeCycleProfiles_TransPath, the Mean of x with w_tplus1 vs with the shifted path (initial ages and born during), this should be zero: %.3e \n',max([max(abs(gather(LCPPath6.x.initialages.Mean(:))-gather(LCPPath6O.x.initialages.Mean(:)))),max(abs(gather(LCPPath6.x.bornduringtranstion.Mean(:))-gather(LCPPath6O.x.bornduringtranstion.Mean(:))))]))
fprintf('FHorz ParamPath _tplus1 (6): for scale, the Mean of x with w_tplus1 vs with w differs, should NOT be zero: %.3e \n',max(abs(gather(P2keep.g(:))-gather(P2U.g(:)))))

%% (7) Refusals, each by its message
err=zeros(1,3);
transpathoptionsE.fastOLG=1;
GE7.g=@(x_tplus1,assets) x_tplus1*assets;
try
    TransitionPath_Case1_FHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE7, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptionsE, simoptions, vfoptions);
catch ME
    err(1)=contains(ME.message,'NEITHER a price, NOR a ParamPath parameter, NOR an aggregate');
end
transpathoptions7=transpathoptionsbaseline;
transpathoptions7.GEnewprice=1;
transpathoptions7.GEnewprice1.Jacobianmethod='LudwigStationary';
transpathoptions7.maxiter=1;
transpathoptions7.verbose=0;
try
    TransitionPath_Case1_FHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE1, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions7, simoptions, vfoptions);
catch ME
    err(2)=contains(ME.message,'LudwigGeneralEqmEqns');
end
transpathoptions7.GEnewprice1.Jacobianmethod='LudwigSSJ';
try
    TransitionPath_Case1_FHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE1, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions7, simoptions, vfoptions);
catch ME
    err(3)=contains(ME.message,'''LudwigSSJ'' cannot be used when the general eqm eqns');
end
fprintf('FHorz ParamPath _tplus1 (7): a _tplus1 of a name that is neither a price nor a ParamPath parameter is refused, should be one: %i \n',err(1))
fprintf('FHorz ParamPath _tplus1 (7): LudwigStationary with a ParamPath _tplus1 in the GE eqns needs LudwigGeneralEqmEqns, should be one: %i \n',err(2))
fprintf('FHorz ParamPath _tplus1 (7): LudwigSSJ with a ParamPath _tplus1 in the GE eqns is refused, should be one: %i \n',err(3))

output=struct();

end

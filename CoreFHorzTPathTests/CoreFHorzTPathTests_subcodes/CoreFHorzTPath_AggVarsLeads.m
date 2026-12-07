function output=CoreFHorzTPath_AggVarsLeads(T,PricePath,ParamPath,n_a,n_z,N_j,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,transpathoptionsbaseline)
% _tplus1 of an aggregate in GeneralEqmEqns and intermediateEqns on an FHorz transition path (stage 6b). The FHorz
% counterpart of CoreInfHorzTPath_AggVarsLeads. WRITTEN 2026-12-07, before the first run.
%
% THE RULE: assets_tplus1 is the aggregate in period t+1, and at t=T-1 it is transpathoptions.finalvalues.assets (the
% final stationary eqm). The same for an output of transpathoptions.CustomModelStats listed in CustomModelStatsNames.
% FnsToEvaluate cannot use it. With updatepert=0 (the default) every intermediateEqn and general eqm condition is now
% evaluated after the forward iteration, in a loop of its own; the rest of the bank checks that nothing else moved.
% THE METHOD: the evaluate-only probe (shooting, factor 0, maxiter=1) first returns the aggregate path itself (a GE
% condition that is just assets). That path, shifted by hand, is put in ParamPath as an entry of its own (Alead), and the
% same function reading Alead must give IDENTICAL general eqm conditions; for scale the unled version must not.
% With transpathoptions.fastOLG=0 and =1:
%   (1) assets_tplus1 in a GE eqn
%   (2) assets_tplus1 in an intermediateEqn
%   (3) assets_tminus1 and assets_tplus1 in one GE eqn
%   (4) the workaround for a FnsToEvaluate that would use the lead: an intermediateEqn assets_tplus1*assets vs a
%       FnsToEvaluate Alead*a (the same number, summed in a different order)
%   (5) GE_by_age eqns with leads: one using the lead of a CustomModelStats output (meana_tplus1, 1-by-N_j), one using
%       assets_tplus1 times an age-dependent parameter
% Then, once (fastOLG=1):
%   (6) a real general eqm path with the lead, solved by shooting, Anderson and quasi-Newton FullJacobian (plain loop
%       and triangular build), which must agree
%   (7) refusals, each by its message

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

% CustomModelStats: the mean of a conditional on age, from the AgentDist it is given ([n_a,n_z,N_j], with the age weights)
CMS=@(V,Policy,AgentDist,Parameters,FnsToEvaluate,n_d,n_a,n_z,N_j,d_grid,a_grid,z_gridvals_J,pi_z_J,transpathoptions,vfoptions,simoptions) struct( ...
    'meana',reshape(sum(reshape(AgentDist,n_a,[],N_j).*a_grid,[1,2]),1,N_j)./reshape(sum(reshape(AgentDist,n_a,[],N_j),[1,2]),1,N_j));

transpathoptionsE=transpathoptionsbaseline;
transpathoptionsE.maxiter=1;
transpathoptionsE.GEnewprice=3;
transpathoptionsE.GEnewprice3.howtoupdate={'g','r',0,0};
transpathoptionsE.verbose=0;

fastOLGopts=[0,1];
for ff=1:length(fastOLGopts)
    transpathoptionsE.fastOLG=fastOLGopts(ff);
    lab=sprintf('fastOLG=%i',fastOLGopts(ff));
    if isfield(transpathoptionsE,'finalvalues')
        transpathoptionsE=rmfield(transpathoptionsE,{'finalvalues','initialvalues'});
    end

    %% (0) The aggregate path itself, and the oracles built from it
    GE0.g=@(assets) assets;
    [~,P0]=TransitionPath_Case1_FHorz(PricePath, ParamPath, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE0, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptionsE, simoptions, vfoptions);
    Apath=gather(P0.g(:)'); % 1-by-(T-1)
    finalA=1.1*Apath(T-1); % any value will do, it only has to be distinct from Apath(T-1) so that period T-1 is checked
    initialA=0.9*Apath(1);
    transpathoptionsE.finalvalues.assets=finalA;
    transpathoptionsE.initialvalues.assets=initialA;
    ParamPathO=ParamPath;
    ParamPathO.Alead=[Apath(2:T-1), finalA, finalA]; % period T is never read
    ParamPathO.Alag=[initialA, Apath(1:T-2), Apath(T-1)]; % period T is never read
    ParamsO=Params;
    ParamsO.Alead=ParamPathO.Alead(1);
    ParamsO.Alag=ParamPathO.Alag(1);
    fprintf('FHorz aggregate _tplus1 (%s): (0) the probe returned the aggregate path, should NOT be zero: %.3e \n',lab,max(abs(Apath)))

    %% (1) assets_tplus1 in a GE eqn
    GE1.g=@(assets_tplus1,earnings) assets_tplus1*earnings;
    GE1O.g=@(Alead,earnings) Alead*earnings;
    GE1U.g=@(assets,earnings) assets*earnings;
    [~,P1]=TransitionPath_Case1_FHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE1, ParamsO, DiscountFactorParamNames, AgeWeightParamNames, transpathoptionsE, simoptions, vfoptions);
    [~,P1O]=TransitionPath_Case1_FHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE1O, ParamsO, DiscountFactorParamNames, AgeWeightParamNames, transpathoptionsE, simoptions, vfoptions);
    [~,P1U]=TransitionPath_Case1_FHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE1U, ParamsO, DiscountFactorParamNames, AgeWeightParamNames, transpathoptionsE, simoptions, vfoptions);
    fprintf('FHorz aggregate _tplus1 (%s): (1) assets_tplus1 in a GE eqn vs the shifted path, this should be zero: %.3e \n',lab,max(abs(P1.g-P1O.g)))
    fprintf('FHorz aggregate _tplus1 (%s): (1) assets_tplus1 in a GE eqn vs the shifted path, period T-1 only (finalvalues), this should be zero: %.3e \n',lab,abs(P1.g(T-1)-P1O.g(T-1)))
    fprintf('FHorz aggregate _tplus1 (%s): (1) for scale, assets_tplus1 vs assets in the same GE eqn, should NOT be zero: %.3e \n',lab,max(abs(P1.g-P1U.g)))

    %% (2) assets_tplus1 in an intermediateEqn
    transpathoptions2=transpathoptionsE;
    transpathoptions2.intermediateEqns.m=@(assets_tplus1,w) assets_tplus1*w;
    GE2.g=@(m) m;
    [~,P2]=TransitionPath_Case1_FHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE2, ParamsO, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions2, simoptions, vfoptions);
    transpathoptions2.intermediateEqns.m=@(Alead,w) Alead*w;
    [~,P2O]=TransitionPath_Case1_FHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE2, ParamsO, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions2, simoptions, vfoptions);
    transpathoptions2.intermediateEqns.m=@(assets,w) assets*w;
    [~,P2U]=TransitionPath_Case1_FHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE2, ParamsO, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions2, simoptions, vfoptions);
    fprintf('FHorz aggregate _tplus1 (%s): (2) assets_tplus1 in an intermediateEqn vs the shifted path, this should be zero: %.3e \n',lab,max(abs(P2.g-P2O.g)))
    fprintf('FHorz aggregate _tplus1 (%s): (2) for scale, assets_tplus1 vs assets in the same intermediateEqn, should NOT be zero: %.3e \n',lab,max(abs(P2.g-P2U.g)))

    %% (3) assets_tminus1 and assets_tplus1 in one GE eqn
    GE3.g=@(assets_tminus1,assets_tplus1,assets) assets_tminus1+2*assets_tplus1-0.5*assets;
    GE3O.g=@(Alag,Alead,assets) Alag+2*Alead-0.5*assets;
    GE3U.g=@(assets) assets+2*assets-0.5*assets;
    [~,P3]=TransitionPath_Case1_FHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE3, ParamsO, DiscountFactorParamNames, AgeWeightParamNames, transpathoptionsE, simoptions, vfoptions);
    [~,P3O]=TransitionPath_Case1_FHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE3O, ParamsO, DiscountFactorParamNames, AgeWeightParamNames, transpathoptionsE, simoptions, vfoptions);
    [~,P3U]=TransitionPath_Case1_FHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE3U, ParamsO, DiscountFactorParamNames, AgeWeightParamNames, transpathoptionsE, simoptions, vfoptions);
    fprintf('FHorz aggregate _tplus1 (%s): (3) assets_tminus1 and assets_tplus1 in one GE eqn vs the shifted paths, this should be zero: %.3e \n',lab,max(abs(P3.g-P3O.g)))
    fprintf('FHorz aggregate _tplus1 (%s): (3) for scale, led and lagged vs neither, should NOT be zero: %.3e \n',lab,max(abs(P3.g-P3U.g)))

    %% (4) The workaround for a lead in a FnsToEvaluate: an intermediateEqn multiplying the aggregate by the lead
    transpathoptions4=transpathoptionsE;
    transpathoptions4.intermediateEqns.xagg=@(assets_tplus1,assets) assets_tplus1*assets;
    GE4.g=@(xagg) xagg;
    [~,P4]=TransitionPath_Case1_FHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE4, ParamsO, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions4, simoptions, vfoptions);
    FnsToEvaluate4O=FnsToEvaluate; FnsToEvaluate4O.x=@(aprime,a,z,Alead) Alead*a;
    GE4O.g=@(x) x;
    [~,P4O]=TransitionPath_Case1_FHorz(PricePath, ParamPathO, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate4O, GE4O, ParamsO, DiscountFactorParamNames, AgeWeightParamNames, transpathoptionsE, simoptions, vfoptions);
    fprintf('FHorz aggregate _tplus1 (%s): (4) intermediateEqn assets_tplus1*assets vs a FnsToEvaluate Alead*a, this should be zero: %.3e \n',lab,max(abs(P4.g-P4O.g)))

    %% (5) GE_by_age eqns with leads: of a CustomModelStats output, and of a scalar aggregate times an age-dependent parameter
    % Two zero N_j-by-T prices, paired with the two GE_by_age eqns, so that the conditions expose what they read
    PricePath5=PricePath;
    PricePath5.Pa=zeros(N_j,T);
    PricePath5.Pb=zeros(N_j,T);
    transpathoptions5=transpathoptionsE;
    transpathoptions5.GEnewprice3.howtoupdate={'g','r',0,0; 'ga','Pa',0,0; 'gb','Pb',0,0};
    transpathoptions5.GE_by_age={'ga','gb'};
    transpathoptions5.CustomModelStats=CMS;
    transpathoptions5.CustomModelStatsNames={'meana'};
    % The probe: meana itself
    GE5P.g=@(assets) assets;
    GE5P.ga=@(meana) meana;
    GE5P.gb=@(agej) 0*agej;
    [~,P5P]=TransitionPath_Case1_FHorz(PricePath5, ParamPathO, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE5P, ParamsO, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions5, simoptions, vfoptions);
    MApath=gather(P5P.ga); % N_j-by-(T-1)
    finalMA=1.1*MApath(:,T-1)'; % 1-by-N_j, distinct from period T-1
    transpathoptions5.finalvalues.meana=finalMA;
    ParamPath5O=ParamPathO;
    ParamPath5O.MAlead=[MApath(:,2:T-1), finalMA', finalMA']; % N_j-by-T, period T is never read
    Params5O=ParamsO;
    Params5O.MAlead=ParamPath5O.MAlead(:,1)';
    GE5.g=@(assets) assets;
    GE5.ga=@(meana_tplus1) meana_tplus1;
    GE5.gb=@(assets_tplus1,agej) assets_tplus1*agej;
    GE5O.g=@(assets) assets;
    GE5O.ga=@(MAlead) MAlead;
    GE5O.gb=@(Alead,agej) Alead*agej;
    GE5U.g=@(assets) assets;
    GE5U.ga=@(meana) meana;
    GE5U.gb=@(assets,agej) assets*agej;
    [~,P5]=TransitionPath_Case1_FHorz(PricePath5, ParamPath5O, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE5, Params5O, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions5, simoptions, vfoptions);
    [~,P5O]=TransitionPath_Case1_FHorz(PricePath5, ParamPath5O, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE5O, Params5O, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions5, simoptions, vfoptions);
    [~,P5U]=TransitionPath_Case1_FHorz(PricePath5, ParamPath5O, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE5U, Params5O, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions5, simoptions, vfoptions);
    fprintf('FHorz aggregate _tplus1 (%s): (5) GE_by_age meana_tplus1 (CustomModelStats) vs the shifted path, this should be zero: %.3e \n',lab,max(max(abs(gather(P5.ga)-gather(P5O.ga)))))
    fprintf('FHorz aggregate _tplus1 (%s): (5) GE_by_age assets_tplus1*agej vs the shifted path, this should be zero: %.3e \n',lab,max(max(abs(gather(P5.gb)-gather(P5O.gb)))))
    fprintf('FHorz aggregate _tplus1 (%s): (5) a GE_by_age condition with a lead is N_j-by-(T-1), should be one: %i \n',lab,isequal(size(P5.ga),[N_j,T-1]))
    fprintf('FHorz aggregate _tplus1 (%s): (5) for scale, meana_tplus1 vs meana, should NOT be zero: %.3e \n',lab,max(max(abs(gather(P5.ga)-gather(P5U.ga)))))
    fprintf('FHorz aggregate _tplus1 (%s): (5) for scale, assets_tplus1*agej vs assets*agej, should NOT be zero: %.3e \n',lab,max(max(abs(gather(P5.gb)-gather(P5U.gb)))))
end

%% (6) A real general eqm path with the lead, by three solvers (fastOLG=1)
transpathoptionsE.fastOLG=1;
transpathoptionsE=rmfield(transpathoptionsE,{'finalvalues','initialvalues'});
[~,P6A]=TransitionPath_Case1_FHorz(PricePath, ParamPath, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE0, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptionsE, simoptions, vfoptions);
GE6.rmarket=@(r,assets,assets_tplus1) r-0.05*(1+0.5*assets+0.5*assets_tplus1)^(-0.5);
transpathoptions6=transpathoptionsbaseline;
transpathoptions6.fastOLG=1;
transpathoptions6.verbose=0;
transpathoptions6.finalvalues.assets=gather(P6A.g(T-1)); % the aggregate of the final period of the starting path
% Shooting
transpathoptions6S=transpathoptions6;
transpathoptions6S.GEnewprice=3;
transpathoptions6S.GEnewprice3.howtoupdate={'rmarket','r',0,0.5};
transpathoptions6S.maxiter=500;
[PricePath6S,GEcondnPath6S]=TransitionPath_Case1_FHorz(PricePath, ParamPath, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE6, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions6S, simoptions, vfoptions);
% Anderson
transpathoptions6A=transpathoptions6;
transpathoptions6A.GEnewprice=2;
transpathoptions6A.GEnewprice2.howtoupdate={'rmarket','r',0,0.5};
[PricePath6A,GEcondnPath6A]=TransitionPath_Case1_FHorz(PricePath, ParamPath, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE6, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions6A, simoptions, vfoptions);
% quasi-Newton, FullJacobian
transpathoptions6Q=transpathoptions6;
transpathoptions6Q.GEnewprice=1;
transpathoptions6Q.maxiter=100;
transpathoptions6Q.GEnewprice1.Jacobianmethod='FullJacobian';
transpathoptions6Q.GEnewprice1.BroydenRegularisation='minimumnorm';
[PricePath6Q,GEcondnPath6Q]=TransitionPath_Case1_FHorz(PricePath, ParamPath, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE6, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions6Q, simoptions, vfoptions);
fprintf('FHorz aggregate _tplus1 (6) GE path, shooting, GE condn distance, this should be close to zero: %.3e \n',max(abs(GEcondnPath6S.rmarket)))
fprintf('FHorz aggregate _tplus1 (6) GE path, Anderson, GE condn distance, this should be close to zero: %.3e \n',max(abs(GEcondnPath6A.rmarket)))
fprintf('FHorz aggregate _tplus1 (6) GE path, quasi-Newton FullJacobian, GE condn distance, this should be close to zero: %.3e \n',max(abs(GEcondnPath6Q.rmarket)))
fprintf('FHorz aggregate _tplus1 (6) GE path, Anderson vs shooting, r, this should be close to zero: %.3e \n',max(abs(PricePath6A.r-PricePath6S.r)))
fprintf('FHorz aggregate _tplus1 (6) GE path, quasi-Newton vs shooting, r, this should be close to zero: %.3e \n',max(abs(PricePath6Q.r-PricePath6S.r)))
fprintf('FHorz aggregate _tplus1 (6) GE path: how far shooting moved r from the starting guess, should NOT be zero: %.3e \n',max(abs(PricePath6S.r-PricePath.r)))
% The triangular FullJacobian against the plain loop, one iteration: must agree to machine precision
transpathoptions6J=transpathoptions6Q;
transpathoptions6J.maxiter=1;
transpathoptions6J.GEnewprice1.FullJacobianReuseVpath=0;
PricePath6J1=TransitionPath_Case1_FHorz(PricePath, ParamPath, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE6, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions6J, simoptions, vfoptions);
transpathoptions6J.GEnewprice1.FullJacobianReuseVpath=1;
PricePath6J2=TransitionPath_Case1_FHorz(PricePath, ParamPath, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE6, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions6J, simoptions, vfoptions);
fprintf('FHorz aggregate _tplus1 (6) FullJacobian plain loop vs triangular, one iteration, this should be zero: %.3e \n',max(abs(PricePath6J2.r-PricePath6J1.r)))
% The answer re-evaluated by the probe, with the lead written as the shifted aggregate path
[~,P6SA]=TransitionPath_Case1_FHorz(PricePath6S, ParamPath, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE0, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptionsE, simoptions, vfoptions);
ApathS=gather(P6SA.g(:)');
ParamPath6O=ParamPath;
ParamPath6O.Alead=[ApathS(2:T-1), transpathoptions6.finalvalues.assets, transpathoptions6.finalvalues.assets];
Params6O=Params;
Params6O.Alead=ParamPath6O.Alead(1);
GE6O.rmarket=@(r,assets,Alead) r-0.05*(1+0.5*assets+0.5*Alead)^(-0.5);
transpathoptions6E=transpathoptionsE;
transpathoptions6E.GEnewprice3.howtoupdate={'rmarket','r',0,0};
[~,GEcondnPath6SO]=TransitionPath_Case1_FHorz(PricePath6S, ParamPath6O, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE6O, Params6O, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions6E, simoptions, vfoptions);
fprintf('FHorz aggregate _tplus1 (6) GE path: conditions shooting returned vs its answer re-evaluated with the shifted path, this should be zero: %.3e \n',max(abs(GEcondnPath6S.rmarket-GEcondnPath6SO.rmarket)))

%% (7) Refusals, each by its message
err=zeros(1,7);
transpathoptions7=transpathoptionsE;
transpathoptions7.finalvalues.assets=1;
% (7a) a FnsToEvaluate using the lead of an aggregate
FnsToEvaluate7=FnsToEvaluate; FnsToEvaluate7.x=@(aprime,a,z,assets_tplus1) assets_tplus1*a;
try
    TransitionPath_Case1_FHorz(PricePath, ParamPath, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate7, GE1, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions7, simoptions, vfoptions);
catch ME
    err(1)=contains(ME.message,'FnsToEvaluate cannot use assets_tplus1');
end
% (7b) and in an EvalFn command
[~,PolicyPath7]=ValueFnOnTransPath_Case1_FHorz(PricePath, ParamPath, T, V_final, Policy_final, Params, n_d, n_a, n_z, N_j, d_grid, a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFn, transpathoptionsbaseline, vfoptions);
AgentDistPath7=AgentDistOnTransPath_Case1_FHorz(AgentDist_initial, jequaloneDist, PricePath, ParamPath, PolicyPath7, AgeWeightParamNames,n_d,n_a,n_z,N_j,pi_z, T,Params, transpathoptionsbaseline, simoptions);
try
    LifeCycleProfiles_TransPath_FHorz_Case1(FnsToEvaluate7, AgentDistPath7, PolicyPath7, PricePath, ParamPath, Params, T, n_d, n_a, n_z, N_j, d_grid, a_grid, z_grid, transpathoptionsbaseline, simoptions);
catch ME
    err(2)=contains(ME.message,'FnsToEvaluate cannot use assets_tplus1');
end
% (7c) the lead without its final value
try
    TransitionPath_Case1_FHorz(PricePath, ParamPath, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE1, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptionsE, simoptions, vfoptions);
catch ME
    err(3)=contains(ME.message,'is not in transpathoptions.finalvalues');
end
% (7d) a CustomModelStats output led without its final value
transpathoptions7d=transpathoptions7;
transpathoptions7d.CustomModelStats=CMS;
transpathoptions7d.CustomModelStatsNames={'meana'};
GE7d.g=@(assets,meana_tplus1) assets+sum(meana_tplus1);
try
    TransitionPath_Case1_FHorz(PricePath, ParamPath, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE7d, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions7d, simoptions, vfoptions);
catch ME
    err(4)=contains(ME.message,'meana is not in transpathoptions.finalvalues');
end
% (7e) updatepert=1
transpathoptions7e=transpathoptions7;
transpathoptions7e.updatepert=1;
try
    TransitionPath_Case1_FHorz(PricePath, ParamPath, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE1, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions7e, simoptions, vfoptions);
catch ME
    err(5)=contains(ME.message,'cannot be used with transpathoptions.updatepert=1 or transpathoptions.stockvars');
end
% (7f) quasi-Newton with the LudwigSSJ Jacobian
transpathoptions7f=transpathoptions7;
transpathoptions7f.GEnewprice=1;
transpathoptions7f.GEnewprice1.Jacobianmethod='LudwigSSJ';
try
    TransitionPath_Case1_FHorz(PricePath, ParamPath, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE1, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions7f, simoptions, vfoptions);
catch ME
    err(6)=contains(ME.message,'cannot be used when GeneralEqmEqns or intermediateEqns use _tplus1 of an aggregate');
end
% (7g) quasi-Newton with the LudwigStationary Jacobian, without LudwigGeneralEqmEqns
transpathoptions7f.GEnewprice1.Jacobianmethod='LudwigStationary';
try
    TransitionPath_Case1_FHorz(PricePath, ParamPath, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE1, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions7f, simoptions, vfoptions);
catch ME
    err(7)=contains(ME.message,'LudwigGeneralEqmEqns');
end
fprintf('FHorz aggregate _tplus1 (7a): a FnsToEvaluate using assets_tplus1 is refused, should be one: %i \n',err(1))
fprintf('FHorz aggregate _tplus1 (7b): and by LifeCycleProfiles_TransPath_FHorz_Case1, should be one: %i \n',err(2))
fprintf('FHorz aggregate _tplus1 (7c): assets_tplus1 without transpathoptions.finalvalues.assets is refused, should be one: %i \n',err(3))
fprintf('FHorz aggregate _tplus1 (7d): meana_tplus1 (CustomModelStats) without transpathoptions.finalvalues.meana is refused, should be one: %i \n',err(4))
fprintf('FHorz aggregate _tplus1 (7e): assets_tplus1 with updatepert=1 is refused, should be one: %i \n',err(5))
fprintf('FHorz aggregate _tplus1 (7f): assets_tplus1 with Jacobianmethod LudwigSSJ is refused, should be one: %i \n',err(6))
fprintf('FHorz aggregate _tplus1 (7g): LudwigStationary with assets_tplus1 in the GE eqns needs LudwigGeneralEqmEqns, should be one: %i \n',err(7))

output=struct();

end

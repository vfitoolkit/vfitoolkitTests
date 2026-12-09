function output=CoreInfHorzTPath_FinalEqm(T,PricePath,ParamPath,n_a,n_z,n_e,a_grid,z_grid,pi_z,e_grid,pi_e,Params,DiscountFactorParamNames,transpathoptionsbaseline)
% transpathoptions.finaleqm on an InfHorz transition path: the final stationary general eqm solved jointly with the path
% (stage InfHorz, without permanent types; shooting and Anderson). The InfHorz counterpart of CoreFHorzTPathTests doPart(24),
% CoreFHorzTPath_FinalEqm. WRITTEN 2026-12-09, before the first run.
%
% THE FEATURE: period T of the PricePath is the final stationary eqm. Each iteration solves the stationary problem at the
% period-T prices from scratch (ValueFnIter_InfHorz, StationaryDist_InfHorz, EvalFnOnAgentDist_AggVars_InfHorz), which gives
% V_final and the aggregates that _tplus1 of an aggregate reads at T-1, and the final eqm's own general eqm conditions
% (transpathoptions.finaleqm.GeneralEqmEqns, in which name_tminus1 is period T-1 of the path) update period T in the same
% step that updates the rest of the path. The third output is the final eqm.
% THE MODEL: the InfHorz household of the rest of the bank (no d, z, with or without e) and two prices: r, from a capital
% market r=0.05*(1+0.5*(assets-D))^(-0.5) in which government debt D crowds out capital, and D, which accumulates over the
% first Ncut periods (deficit dep, at interest r) and is then held constant (post=1). So the final eqm depends on the path.
% Final eqm conditions: the same capital market, and debtF: D-D_tminus1.
%   (1) Evaluate-only identities (shooting, factor 0, maxiter=1), z and z with e: with finaleqm the path's general eqm
%       conditions are exactly those of the standard command given the V_final and finalvalues of the stationary eqm at the
%       period-T prices (computed here by hand); the final eqm's conditions (one of which reads the aggregate of period T-1,
%       assets_tminus1), V, StationaryDist and aggregates (third output) are those computed by hand. The path uses
%       assets_tplus1, so the lead at T-1 is checked too; for scale, a wrong finalvalues must change the T-1 condition.
%   (2) No link: a final eqm that does not depend on the path (r only). Joint (shooting, Anderson), started with period T
%       10% off, against the standard solve from the stationary eqm (HeteroAgentStationaryEqm_InfHorz). Period T must move
%       to the stationary eqm (near-zero check on the final r).
%   (3) The debt link: joint (shooting, Anderson) against an outer loop with the standard commands (guess final D, solve the
%       final stationary eqm, solve the path, update D with the debt the path reaches). Near-zero checks on the link itself
%       and on the final debt against the outer loop's; for scale, the first pass of the loop (final D=0) must differ from
%       the answer.
%   (4) Refusals, each by its message.

n_d=0; d_grid=[];
Ncut=10;
ParamPathF=ParamPath;
ParamPathF.dep=[0.05*ones(1,Ncut),zeros(1,T-Ncut)]; % deficit in the first Ncut periods
ParamPathF.post=[zeros(1,Ncut),ones(1,T-Ncut)]; % 1 once debt is held constant
ParamsF=Params;
ParamsF.D=0;
ParamsF.dep=0;
ParamsF.post=1;
% The parameters of the final eqm, except the prices
ParamsT=ParamsF;
ParamsT.w=ParamPathF.w(T);
ParamsT.dep=ParamPathF.dep(T);
ParamsT.post=ParamPathF.post(T);

ReturnFnZ=@(aprime,a,z,r,w,sigma) ReturnFn_nod_z_noe_nosemiz(aprime,a,z,r,w,sigma);
ReturnFnE=@(aprime,a,z,e,r,w,sigma) ReturnFn_nod_z_e_nosemiz(aprime,a,z,e,r,w,sigma);
FnsToEvaluateZ.assets=@(aprime,a,z) a;
FnsToEvaluateE.assets=@(aprime,a,z,e) a;
vfoptionsZ=struct();
simoptionsZ=struct();
vfoptionsE=struct();
vfoptionsE.n_e=n_e;
vfoptionsE.e_grid=e_grid;
vfoptionsE.pi_e=pi_e;
simoptionsE=struct();
simoptionsE.n_e=n_e;
simoptionsE.e_grid=e_grid;
simoptionsE.pi_e=pi_e;

% General eqm conditions. The path: the capital market (with the lead of assets in (1)) and the debt recursion
GEP.rmarket=@(r,assets,D) r-0.05*(1+0.5*(assets-D))^(-0.5);
GEP.debt=@(D,D_tminus1,r_tminus1,dep,post) D-(1-post)*((1+r_tminus1)*D_tminus1+dep)-post*D_tminus1;
GEL.rmarket=@(r,assets,assets_tplus1,D) r-0.05*(1+0.25*(assets+assets_tplus1)-0.5*D)^(-0.5);
GEL.debt=GEP.debt;
% The final eqm: the same capital market, and the final debt is the debt reached on the path
GEF.rmarketF=@(r,assets,D) r-0.05*(1+0.5*(assets-D))^(-0.5);
GEF.debtF=@(D,D_tminus1) D-D_tminus1;
% (1) only: a debt condition that also reads the aggregate of period T-1 (so an aggregate _tminus1 of the final eqm is exercised)
GEF1.rmarketF=GEF.rmarketF;
GEF1.debtF=@(D,D_tminus1,assets,assets_tminus1) D-D_tminus1-0.01*(assets-assets_tminus1);

%% (1) Evaluate-only identities
% A price path with period T distinct from T-1 in both prices, so that every period-T read is visible
PricePath1=struct();
PricePath1.r=PricePath.r;
PricePath1.r(T)=0.045;
PricePath1.D=[0.05*(1:Ncut),0.5*ones(1,T-Ncut)];
PricePath1.D(T)=0.6;
transpathoptionsE=transpathoptionsbaseline;
transpathoptionsE.GEnewprice=3;
transpathoptionsE.GEnewprice3.howtoupdate={'rmarket','r',0,0; 'debt','D',0,0};
transpathoptionsE.maxiter=1;
transpathoptionsE.verbose=0;
transpathoptionsE.initialvalues.r=Params.r;
transpathoptionsE.initialvalues.D=0;
fprintf('NOTE: (1) runs the solver at maxiter=1 purely to evaluate the GE conditions at a given path, so each run emits an \n')
fprintf('      expected "reached maxiter (1) without convergence" warning. \n')
casenames={'z','z and e'};
for cc=1:2
    if cc==1
        ReturnFn=ReturnFnZ; FnsToEvaluate=FnsToEvaluateZ; vfoptions=vfoptionsZ; simoptions=simoptionsZ;
    else
        ReturnFn=ReturnFnE; FnsToEvaluate=FnsToEvaluateE; vfoptions=vfoptionsE; simoptions=simoptionsE;
    end
    lab=casenames{cc};
    [~,Policy_init]=ValueFnIter_InfHorz(n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z,ReturnFn,ParamsF,DiscountFactorParamNames,[],vfoptions);
    AgentDist_initial=StationaryDist_InfHorz(Policy_init,n_d,n_a,n_z,pi_z,simoptions,ParamsF,[]);
    % The stationary eqm at the period-T prices, by hand
    Params1T=ParamsT;
    Params1T.r=PricePath1.r(T);
    Params1T.D=PricePath1.D(T);
    [V_T,Policy_T]=ValueFnIter_InfHorz(n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params1T,DiscountFactorParamNames,[],vfoptions);
    StationaryDist_T=StationaryDist_InfHorz(Policy_T,n_d,n_a,n_z,pi_z,simoptions,Params1T,[]);
    AggVars_T=EvalFnOnAgentDist_AggVars_InfHorz(StationaryDist_T,Policy_T,FnsToEvaluate,Params1T,[],n_d,n_a,n_z,d_grid,a_grid,z_grid,simoptions);
    A_T=gather(AggVars_T.assets.Mean);
    % The aggregate of the path at T-1 (an evaluate-only probe with the standard command), for the final eqm's assets_tminus1
    GEA.rmarket=@(assets) assets;
    GEA.debt=@(D) D;
    [~,G_probe]=TransitionPath_InfHorz(PricePath1, ParamPathF, T, V_T, AgentDist_initial, n_d, n_a, n_z, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GEA, ParamsF, DiscountFactorParamNames, transpathoptionsE, simoptions, vfoptions, []);
    A_Tminus1=gather(G_probe.rmarket(T-1));
    % Standard command, given that V_final and finalvalues
    transpathoptionsOff=transpathoptionsE;
    transpathoptionsOff.finalvalues.assets=A_T;
    [~,G_off]=TransitionPath_InfHorz(PricePath1, ParamPathF, T, V_T, AgentDist_initial, n_d, n_a, n_z, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GEL, ParamsF, DiscountFactorParamNames, transpathoptionsOff, simoptions, vfoptions, []);
    % ... and with a wrong final value, for scale
    transpathoptionsOff.finalvalues.assets=1.1*A_T;
    [~,G_offwrong]=TransitionPath_InfHorz(PricePath1, ParamPathF, T, V_T, AgentDist_initial, n_d, n_a, n_z, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GEL, ParamsF, DiscountFactorParamNames, transpathoptionsOff, simoptions, vfoptions, []);
    % finaleqm
    transpathoptionsOn=transpathoptionsE;
    transpathoptionsOn.finaleqm.GeneralEqmEqns=GEF1;
    transpathoptionsOn.finaleqm.howtoupdate={'rmarketF','r',0,0; 'debtF','D',0,0};
    [P_on,G_on,F_on]=TransitionPath_InfHorz(PricePath1, ParamPathF, T, [], AgentDist_initial, n_d, n_a, n_z, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GEL, ParamsF, DiscountFactorParamNames, transpathoptionsOn, simoptions, vfoptions, []);
    fprintf('InfHorz finaleqm (1, %s): path rmarket (with assets_tplus1) vs the standard command given the stationary V_final and finalvalues, this should be zero: %.3e \n',lab,gather(max(abs(G_on.rmarket-G_off.rmarket))));
    fprintf('InfHorz finaleqm (1, %s): path debt vs the standard command, this should be zero: %.3e \n',lab,gather(max(abs(G_on.debt-G_off.debt))));
    fprintf('InfHorz finaleqm (1, %s): for scale, the T-1 condition with a wrong finalvalues, should NOT be zero: %.3e \n',lab,gather(abs(G_on.rmarket(T-1)-G_offwrong.rmarket(T-1))));
    rmarketFbyhand=PricePath1.r(T)-0.05*(1+0.5*(A_T-PricePath1.D(T)))^(-0.5);
    debtFbyhand=(PricePath1.D(T)-PricePath1.D(T-1))-0.01*(A_T-A_Tminus1);
    fprintf('InfHorz finaleqm (1, %s): final eqm rmarketF vs by hand, this should be zero: %.3e \n',lab,abs(F_on.GeneralEqmConditions.rmarketF-rmarketFbyhand));
    fprintf('InfHorz finaleqm (1, %s): final eqm debtF (with assets_tminus1) vs by hand, this should be zero: %.3e \n',lab,abs(F_on.GeneralEqmConditions.debtF-debtFbyhand));
    fprintf('InfHorz finaleqm (1, %s): for scale, the assets_tminus1 term of debtF, should NOT be zero: %.3e \n',lab,abs(0.01*(A_T-A_Tminus1)));
    fprintf('InfHorz finaleqm (1, %s): final eqm aggregate assets vs by hand, this should be zero: %.3e \n',lab,abs(gather(F_on.AggVars.assets.Mean)-A_T));
    V_Tg=gather(V_T);
    V_ong=gather(F_on.V);
    finiteV=isfinite(V_Tg);
    fprintf('InfHorz finaleqm (1, %s): final eqm V vs by hand (finite entries), this should be zero: %.3e \n',lab,max(abs(V_ong(finiteV)-V_Tg(finiteV))));
    fprintf('InfHorz finaleqm (1, %s): final eqm V vs by hand, same -Inf entries, should be one: %i \n',lab,isequal(isfinite(V_ong),finiteV));
    fprintf('InfHorz finaleqm (1, %s): final eqm StationaryDist vs by hand, this should be zero: %.3e \n',lab,max(abs(reshape(gather(F_on.StationaryDist),[],1)-reshape(gather(StationaryDist_T),[],1))));
    fprintf('InfHorz finaleqm (1, %s): factor 0 leaves period T where it was, this should be zero: %.3e \n',lab,gather(abs(P_on.r(T)-PricePath1.r(T))+abs(P_on.D(T)-PricePath1.D(T))));
end

%% (2) No link: the final eqm does not depend on the path (z)
ReturnFn=ReturnFnZ; FnsToEvaluate=FnsToEvaluateZ; vfoptions=vfoptionsZ; simoptions=simoptionsZ;
[~,Policy_init]=ValueFnIter_InfHorz(n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z,ReturnFn,ParamsF,DiscountFactorParamNames,[],vfoptions);
AgentDist_initial=StationaryDist_InfHorz(Policy_init,n_d,n_a,n_z,pi_z,simoptions,ParamsF,[]);
heteroagentoptions=struct();
heteroagentoptions.verbose=0;
GE2.rmarket=@(r,assets) r-0.05*(1+0.5*assets)^(-0.5);
GE2F.rmarketF=@(r,assets) r-0.05*(1+0.5*assets)^(-0.5);
p_eqm2=HeteroAgentStationaryEqm_InfHorz(n_d,n_a,n_z,0,pi_z,d_grid,a_grid,z_grid,ReturnFn,FnsToEvaluate,GE2,ParamsT,DiscountFactorParamNames,[],[],[],{'r'},heteroagentoptions,simoptions,vfoptions);
r_f2=gather(p_eqm2.r);
Params2T=ParamsT;
Params2T.r=r_f2;
V_f2=ValueFnIter_InfHorz(n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params2T,DiscountFactorParamNames,[],vfoptions);
PricePath2=struct();
PricePath2.r=PricePath.r;
PricePath2.r(T)=r_f2;
transpathoptions2=transpathoptionsbaseline;
transpathoptions2.verbose=0;
transpathoptions2A=transpathoptions2;
transpathoptions2A.GEnewprice=2;
transpathoptions2A.GEnewprice2.howtoupdate={'rmarket','r',0,0.5};
[P2O,G2O]=TransitionPath_InfHorz(PricePath2, ParamPathF, T, V_f2, AgentDist_initial, n_d, n_a, n_z, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE2, ParamsF, DiscountFactorParamNames, transpathoptions2A, simoptions, vfoptions, []);
% Joint, started with period T 10% off
PricePath2J=PricePath2;
PricePath2J.r(T)=1.1*r_f2;
transpathoptions2A.finaleqm.GeneralEqmEqns=GE2F;
transpathoptions2A.finaleqm.howtoupdate={'rmarketF','r',0,0.5};
[P2A,G2A,F2A]=TransitionPath_InfHorz(PricePath2J, ParamPathF, T, [], AgentDist_initial, n_d, n_a, n_z, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE2, ParamsF, DiscountFactorParamNames, transpathoptions2A, simoptions, vfoptions, []);
transpathoptions2S=transpathoptions2;
transpathoptions2S.GEnewprice=3;
transpathoptions2S.GEnewprice3.howtoupdate={'rmarket','r',0,0.5};
transpathoptions2S.maxiter=1000;
transpathoptions2S.finaleqm.GeneralEqmEqns=GE2F;
transpathoptions2S.finaleqm.howtoupdate={'rmarketF','r',0,0.5};
[P2S,G2S,F2S]=TransitionPath_InfHorz(PricePath2J, ParamPathF, T, [], AgentDist_initial, n_d, n_a, n_z, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE2, ParamsF, DiscountFactorParamNames, transpathoptions2S, simoptions, vfoptions, []);
fprintf('InfHorz finaleqm (2) no link: standard solve, GE condn distance, this should be close to zero: %.3e \n',gather(max(abs(G2O.rmarket))));
fprintf('InfHorz finaleqm (2) no link: Anderson joint, path GE condn distance, this should be close to zero: %.3e \n',gather(max(abs(G2A.rmarket))));
fprintf('InfHorz finaleqm (2) no link: Anderson joint, final eqm GE condn, this should be close to zero: %.3e \n',abs(F2A.GeneralEqmConditions.rmarketF));
fprintf('InfHorz finaleqm (2) no link: shooting joint, path GE condn distance, this should be close to zero: %.3e \n',gather(max(abs(G2S.rmarket))));
fprintf('InfHorz finaleqm (2) no link: shooting joint, final eqm GE condn, this should be close to zero: %.3e \n',abs(F2S.GeneralEqmConditions.rmarketF));
fprintf('InfHorz finaleqm (2) no link: Anderson joint r path vs the standard solve, this should be close to zero: %.3e \n',gather(max(abs(P2A.r-P2O.r))));
fprintf('InfHorz finaleqm (2) no link: shooting joint r path vs the standard solve, this should be close to zero: %.3e \n',gather(max(abs(P2S.r-P2O.r))));
fprintf('InfHorz finaleqm (2) no link: for scale, how far Anderson moved period T from its start, should NOT be zero: %.3e \n',abs(gather(P2A.r(T))-PricePath2J.r(T)));
fprintf('InfHorz finaleqm (2) no link: for scale, how far shooting moved period T from its start, should NOT be zero: %.3e \n',abs(gather(P2S.r(T))-PricePath2J.r(T)));
% The final r against the stationary eqm's, held to the near-zero bar, would catch a joint solve that left period T near its
% start (10% off is several times that bar here)
fprintf('InfHorz finaleqm (2) no link: Anderson joint final r vs HeteroAgentStationaryEqm_InfHorz, this should be near zero: %.3e \n',abs(gather(P2A.r(T))-r_f2));
fprintf('InfHorz finaleqm (2) no link: shooting joint final r vs HeteroAgentStationaryEqm_InfHorz, this should be near zero: %.3e \n',abs(gather(P2S.r(T))-r_f2));

%% (3) The debt link (z): joint against an outer loop with the standard commands
GE3S.rmarket=@(r,assets,D) r-0.05*(1+0.5*(assets-D))^(-0.5); % the stationary eqm of the outer loop, D a parameter
PricePath3=struct();
PricePath3.r=PricePath.r;
PricePath3.D=[0.05*(1:Ncut),0.5*ones(1,T-Ncut)];
transpathoptions3A=transpathoptions2;
transpathoptions3A.GEnewprice=2;
transpathoptions3A.GEnewprice2.howtoupdate={'rmarket','r',0,0.5; 'debt','D',0,1};
transpathoptions3A.initialvalues.r=Params.r;
transpathoptions3A.initialvalues.D=0;
% The outer loop
Dguess=0;
for kk=1:20
    Params3T=ParamsT;
    Params3T.D=Dguess;
    p_eqm3=HeteroAgentStationaryEqm_InfHorz(n_d,n_a,n_z,0,pi_z,d_grid,a_grid,z_grid,ReturnFn,FnsToEvaluate,GE3S,Params3T,DiscountFactorParamNames,[],[],[],{'r'},heteroagentoptions,simoptions,vfoptions);
    Params3T.r=gather(p_eqm3.r);
    V_f3=ValueFnIter_InfHorz(n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params3T,DiscountFactorParamNames,[],vfoptions);
    PricePath3O=PricePath3;
    PricePath3O.r(T)=Params3T.r;
    PricePath3O.D(T)=Dguess;
    [P3O,G3O]=TransitionPath_InfHorz(PricePath3O, ParamPathF, T, V_f3, AgentDist_initial, n_d, n_a, n_z, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GEP, ParamsF, DiscountFactorParamNames, transpathoptions3A, simoptions, vfoptions, []);
    Dnew=gather(P3O.D(T-1));
    if kk==1
        r_f3first=Params3T.r; % the final r of the first pass, with final debt 0
    end
    fprintf('InfHorz finaleqm (3) outer loop pass %i: final debt guess %.6f, debt the path reaches %.6f, final r %.6f \n',kk,Dguess,Dnew,Params3T.r);
    if abs(Dnew-Dguess)<10^(-4)
        break
    end
    Dguess=Dnew;
end
r_f3=Params3T.r;
D_f3=Dguess;
% Joint
PricePath3J=PricePath3;
PricePath3J.r(T)=0.05;
PricePath3J.D(T)=0.5;
transpathoptions3A.finaleqm.GeneralEqmEqns=GEF;
transpathoptions3A.finaleqm.howtoupdate={'rmarketF','r',0,0.5; 'debtF','D',0,1};
[P3A,G3A,F3A]=TransitionPath_InfHorz(PricePath3J, ParamPathF, T, [], AgentDist_initial, n_d, n_a, n_z, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GEP, ParamsF, DiscountFactorParamNames, transpathoptions3A, simoptions, vfoptions, []);
transpathoptions3S=transpathoptions2;
transpathoptions3S.GEnewprice=3;
transpathoptions3S.GEnewprice3.howtoupdate={'rmarket','r',0,0.5; 'debt','D',0,1};
transpathoptions3S.maxiter=1000;
transpathoptions3S.initialvalues=transpathoptions3A.initialvalues;
transpathoptions3S.finaleqm=transpathoptions3A.finaleqm;
[P3S,G3S,F3S]=TransitionPath_InfHorz(PricePath3J, ParamPathF, T, [], AgentDist_initial, n_d, n_a, n_z, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GEP, ParamsF, DiscountFactorParamNames, transpathoptions3S, simoptions, vfoptions, []);
fprintf('InfHorz finaleqm (3) debt link: outer loop took %i passes (of at most 20), final debt %.6f, final r %.6f \n',kk,D_f3,r_f3);
fprintf('InfHorz finaleqm (3) debt link: outer loop, last path GE condn distance, this should be close to zero: %.3e \n',gather(max([abs(G3O.rmarket),abs(G3O.debt)])));
fprintf('InfHorz finaleqm (3) debt link: Anderson joint, path GE condn distance, this should be close to zero: %.3e \n',gather(max([abs(G3A.rmarket),abs(G3A.debt)])));
fprintf('InfHorz finaleqm (3) debt link: Anderson joint, final eqm GE condns, this should be close to zero: %.3e \n',max(abs(F3A.GeneralEqmConditions.rmarketF),abs(F3A.GeneralEqmConditions.debtF)));
fprintf('InfHorz finaleqm (3) debt link: shooting joint, path GE condn distance, this should be close to zero: %.3e \n',gather(max([abs(G3S.rmarket),abs(G3S.debt)])));
fprintf('InfHorz finaleqm (3) debt link: shooting joint, final eqm GE condns, this should be close to zero: %.3e \n',max(abs(F3S.GeneralEqmConditions.rmarketF),abs(F3S.GeneralEqmConditions.debtF)));
fprintf('InfHorz finaleqm (3) debt link: Anderson joint final r vs the outer loop, this should be close to zero: %.3e \n',abs(gather(P3A.r(T))-r_f3));
fprintf('InfHorz finaleqm (3) debt link: shooting joint final r vs the outer loop, this should be close to zero: %.3e \n',abs(gather(P3S.r(T))-r_f3));
fprintf('InfHorz finaleqm (3) debt link: Anderson joint r path vs the outer loop, this should be close to zero: %.3e \n',gather(max(abs(P3A.r(1:T-1)-P3O.r(1:T-1)))));
fprintf('InfHorz finaleqm (3) debt link: Anderson joint D path vs the outer loop, this should be close to zero: %.3e \n',gather(max(abs(P3A.D(1:T-1)-P3O.D(1:T-1)))));
fprintf('InfHorz finaleqm (3) debt link: Anderson vs shooting, r path including T, this should be close to zero: %.3e \n',gather(max(abs(P3A.r-P3S.r))));
fprintf('InfHorz finaleqm (3) debt link: the final eqm output prices are period T of the path, this should be zero: %.3e \n',abs(F3A.p.r-gather(P3A.r(T)))+abs(F3A.p.D-gather(P3A.D(T))));
% The 'close to zero' comparisons above are across two solvers' tolerance balls, and a joint solve that ignored the link
% (final D stuck at its start, 0.5) could pass them. These would not: the link itself, and the final debt against the outer
% loop's, both held to the near-zero bar
fprintf('InfHorz finaleqm (3) debt link: Anderson joint, final debt minus the debt reached at T-1, this should be near zero: %.3e \n',abs(gather(P3A.D(T)-P3A.D(T-1))));
fprintf('InfHorz finaleqm (3) debt link: shooting joint, final debt minus the debt reached at T-1, this should be near zero: %.3e \n',abs(gather(P3S.D(T)-P3S.D(T-1))));
fprintf('InfHorz finaleqm (3) debt link: Anderson joint final D vs the outer loop, this should be near zero: %.3e \n',abs(gather(P3A.D(T))-D_f3));
fprintf('InfHorz finaleqm (3) debt link: shooting joint final D vs the outer loop, this should be near zero: %.3e \n',abs(gather(P3S.D(T))-D_f3));
fprintf('InfHorz finaleqm (3) debt link: for scale, final r of the outer loop first pass (final debt 0) vs its answer, should NOT be zero: %.3e \n',abs(r_f3first-r_f3));
fprintf('InfHorz finaleqm (3) debt link: for scale, how far Anderson moved the final D from its start, should NOT be zero: %.3e \n',abs(gather(P3A.D(T))-PricePath3J.D(T)));
fprintf('InfHorz finaleqm (3) debt link: for scale, how far shooting moved the final D from its start, should NOT be zero: %.3e \n',abs(gather(P3S.D(T))-PricePath3J.D(T)));
fprintf('InfHorz finaleqm (3) debt link: for scale, how far Anderson moved the final r from its start, should NOT be zero: %.3e \n',abs(gather(P3A.r(T))-PricePath3J.r(T)));

%% (4) Refusals, each by its message
transpathoptions4=transpathoptionsE; % the evaluate-only shooting of (1)
transpathoptions4.finaleqm.GeneralEqmEqns=GEF;
transpathoptions4.finaleqm.howtoupdate={'rmarketF','r',0,0; 'debtF','D',0,0};
nref=11;
err=zeros(1,nref);
refname=cell(1,nref);
for ee=1:nref
    t4=transpathoptions4;
    vf4=vfoptions;
    V4=[];
    nout=2;
    if ee==1
        refname{ee}='quasi-Newton (GEnewprice=1)';
        t4.GEnewprice=1;
        msg='cannot be used with transpathoptions.GEnewprice=1';
    elseif ee==2
        refname{ee}='transpathoptions.finalvalues';
        t4.finalvalues.assets=1;
        msg='transpathoptions.finalvalues cannot be used with transpathoptions.finaleqm';
    elseif ee==3
        refname{ee}='a non-empty V_final';
        V4=zeros(n_a,n_z);
        msg='input V_final as []';
    elseif ee==4
        refname{ee}='no finaleqm.GeneralEqmEqns';
        t4.finaleqm=rmfield(t4.finaleqm,'GeneralEqmEqns');
        msg='transpathoptions.finaleqm.GeneralEqmEqns must be set';
    elseif ee==5
        refname{ee}='no finaleqm.howtoupdate';
        t4.finaleqm=rmfield(t4.finaleqm,'howtoupdate');
        msg='transpathoptions.finaleqm.howtoupdate must be set';
    elseif ee==6
        refname{ee}='fewer final eqm conditions than prices';
        t4.finaleqm.GeneralEqmEqns=rmfield(GEF,'debtF');
        t4.finaleqm.howtoupdate={'rmarketF','r',0,0};
        msg='must have one general eqm condition for each price';
    elseif ee==7
        refname{ee}='updatepert=1';
        t4.updatepert=1;
        msg='cannot be used with transpathoptions.stockvars or transpathoptions.updatepert=1';
    elseif ee==8
        refname{ee}='localsearch';
        vf4.localsearch=1;
        vf4.nlocalsearch=3;
        msg='not yet implemented with vfoptions.localsearch=1';
    elseif ee==9
        refname{ee}='a final eqm _tminus1 of something that is not a price, ParamPath parameter or aggregate';
        t4.finaleqm.GeneralEqmEqns.debtF=@(D,beta_tminus1) D-beta_tminus1;
        msg='is NEITHER a price, NOR a ParamPath parameter, NOR an aggregate';
    elseif ee==10
        refname{ee}='a semi-exogenous state';
        t4.finaleqm.vfoptions=struct('n_semiz',2);
        msg='not yet implemented with semi-exogenous states';
    elseif ee==11
        refname{ee}='a third output without finaleqm';
        t4=rmfield(t4,'finaleqm');
        V4=zeros(n_a,n_z);
        nout=3;
        msg='only exists with transpathoptions.finaleqm';
    end
    try
        if nout==2
            [~,~]=TransitionPath_InfHorz(PricePath1, ParamPathF, T, V4, AgentDist_initial, n_d, n_a, n_z, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GEP, ParamsF, DiscountFactorParamNames, t4, simoptions, vf4, []);
        else
            [~,~,~]=TransitionPath_InfHorz(PricePath1, ParamPathF, T, V4, AgentDist_initial, n_d, n_a, n_z, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GEP, ParamsF, DiscountFactorParamNames, t4, simoptions, vf4, []);
        end
    catch ME
        err(ee)=contains(ME.message,msg);
        if err(ee)==0
            fprintf('InfHorz finaleqm (4): refusal of %s gave a different message: %s \n',refname{ee},ME.message);
        end
    end
end
for ee=1:nref
    fprintf('InfHorz finaleqm (4): %s is refused, should be one: %i \n',refname{ee},err(ee));
end

output=struct();

end

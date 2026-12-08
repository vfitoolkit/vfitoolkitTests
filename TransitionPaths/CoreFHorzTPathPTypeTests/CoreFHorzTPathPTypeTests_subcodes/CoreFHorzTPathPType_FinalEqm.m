function output=CoreFHorzTPathPType_FinalEqm(T,PricePath,ParamPath,n_a,n_z,N_j,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames)
% transpathoptions.finaleqm with permanent types: the final stationary general eqm solved jointly with the transition path
% (stage 2: FHorz with permanent types, shooting and Anderson). The PType counterpart of CoreFHorzTPathTests doPart(24),
% CoreFHorzTPath_FinalEqm. WRITTEN 2026-12-09, before the first run.
%
% THE FEATURE: period T of the PricePath is the final stationary eqm. Each iteration evaluates it at the period-T prices,
% ptype by ptype (V_final, the stationary agent dist and the aggregates of each ptype, as the stationary commands with
% permanent types do it), pools the aggregates with the ptype weights of period T, and evaluates the final eqm's own general
% eqm conditions (transpathoptions.finaleqm.GeneralEqmEqns, in which name_tminus1 is period T-1 of the path and each ptype's
% aggregates are also there as <name>_<ptype name>), which update period T in the same step that updates the rest of the
% path. The third output is the final eqm, in the shapes of the stationary commands with permanent types.
% THE MODEL: that of CoreFHorzTPath_FinalEqm (no d, z, no e; prices r and D, government debt D accumulated over the first
% Ncut periods and then held constant, crowding out capital), with two ptypes, low and high, that differ in kappa_j and
% have ptype weights 0.7 and 0.3. So the final eqm depends on the path.
%   (1) Evaluate-only identities (shooting, factor 0, maxiter=1), fastOLG=0 and 1: with finaleqm the path's general eqm
%       conditions are exactly those of the standard command given the V_final (by ptype) and finalvalues (by ptype) of the
%       stationary eqm at the period-T prices, computed here by hand with ValueFnIter_Case1_FHorz_PType,
%       StationaryDist_Case1_FHorz_PType and EvalFnOnAgentDist_AggVars_FHorz_Case1_PType. The final eqm's conditions use
%       each ptype's aggregate (assets_low, assets_high) and the pooled aggregate of period T-1 (assets_tminus1), and are
%       checked against those computed by hand; so are its V, aggregates (pooled and by ptype) and ptweights (third
%       output). The path uses assets_tplus1, so the lead at T-1 is checked too; for scale, a wrong finalvalues must change
%       the T-1 condition.
%   (2) No link: a final eqm that does not depend on the path (r only). Joint (shooting, Anderson), started with period T
%       10% off, against the standard solve from the stationary eqm (HeteroAgentStationaryEqm_Case1_FHorz_PType). Period T
%       must move to the stationary eqm.
%   (3) The debt link: joint (shooting, Anderson) against an outer loop with the standard commands (guess final D, solve the
%       final stationary eqm with permanent types, solve the path, update D with the debt the path reaches). Near-zero checks
%       on the link itself and on the final debt against the outer loop's; for scale, the first pass of the loop (final D=0)
%       must differ from the answer.
%   (4) Refusals, each by its message: those of the top level that are specific to permanent types (a price that depends
%       on ptype, a final eqm _tminus1 of a ParamPath parameter that depends on ptype), and the shared ones as they read in
%       the PType command. (Semi-exogenous states and experience assets are refused too, but not tested here.)

Names_i={'low','high'};
N_i=2;
n_d=0;
d_grid=[];
vfoptions=struct();
simoptions=struct();
jequaloneDist=zeros([n_a,n_z],'gpuArray');
jequaloneDist(1,ceil(n_z/2))=1;
ptweights=[0.7;0.3]; % low, high
PTypeDistParamNames={'ptweights_FE'};

ReturnFn=@(aprime,a,z,r,w,kappa_j,sigma,agej,Jr,pension) ReturnFn_nod_z_noe_nosemiz(aprime,a,z,r,w,kappa_j,sigma,agej,Jr,pension);
FnsToEvaluate.assets=@(aprime,a,z) a;

Ncut=10;
ParamPathF=ParamPath;
ParamPathF.dep=[0.05*ones(1,Ncut),zeros(1,T-Ncut)]; % deficit in the first Ncut periods
ParamPathF.post=[zeros(1,Ncut),ones(1,T-Ncut)]; % 1 once debt is held constant
ParamsF=Params;
ParamsF.kappa_j=struct();
ParamsF.kappa_j.low=Params.kappa_j;
ParamsF.kappa_j.high=1.4*Params.kappa_j;
ParamsF.ptweights_FE=ptweights;
ParamsF.D=0;
ParamsF.dep=0;
ParamsF.post=1;
% The parameters of the final eqm, except the prices
ParamsT=ParamsF;
ParamsT.w=ParamPathF.w(T);
ParamsT.dep=ParamPathF.dep(T);
ParamsT.post=ParamPathF.post(T);

% The initial agent distribution: the stationary one at the period-1 prices, with no debt
Params_init=ParamsF;
Params_init.r=PricePath.r(1);
Params_init.w=ParamPathF.w(1);
[~,Policy_init]=ValueFnIter_Case1_FHorz_PType(n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params_init,DiscountFactorParamNames,vfoptions);
AgentDist_initial=StationaryDist_Case1_FHorz_PType(jequaloneDist,AgeWeightParamNames,PTypeDistParamNames,Policy_init,n_d,n_a,n_z,N_j,Names_i,pi_z,Params_init,simoptions);

% General eqm conditions. The path: the capital market (with the lead of assets in (1)) and the debt recursion
GEP.rmarket=@(r,assets,D) r-0.05*(1+0.5*(assets-D))^(-0.5);
GEP.debt=@(D,D_tminus1,r_tminus1,dep,post) D-(1-post)*((1+r_tminus1)*D_tminus1+dep)-post*D_tminus1;
GEL.rmarket=@(r,assets,assets_tplus1,D) r-0.05*(1+0.25*(assets+assets_tplus1)-0.5*D)^(-0.5);
GEL.debt=GEP.debt;
% The final eqm: the same capital market, and the final debt is the debt reached on the path
GEF.rmarketF=@(r,assets,D) r-0.05*(1+0.5*(assets-D))^(-0.5);
GEF.debtF=@(D,D_tminus1) D-D_tminus1;
% (1) only: the same capital market written with each ptype's aggregate, and a debt condition that also reads the pooled
% aggregate of period T-1 (so the ptype aggregates and an aggregate _tminus1 of the final eqm are both exercised)
GEF1.rmarketF=@(r,assets_low,assets_high,D) r-0.05*(1+0.5*(0.7*assets_low+0.3*assets_high-D))^(-0.5);
GEF1.debtF=@(D,D_tminus1,assets,assets_tminus1) D-D_tminus1-0.01*(assets-assets_tminus1);

%% (1) Evaluate-only identities
% A price path with period T distinct from T-1 in both prices, so that every period-T read is visible
PricePath1=struct();
PricePath1.r=PricePath.r;
PricePath1.r(T)=0.045;
PricePath1.D=[0.05*(1:Ncut),0.5*ones(1,T-Ncut)];
PricePath1.D(T)=0.6;
transpathoptionsE=struct();
transpathoptionsE.GEnewprice=3;
transpathoptionsE.GEnewprice3.howtoupdate={'rmarket','r',0,0; 'debt','D',0,0};
transpathoptionsE.maxiter=1;
transpathoptionsE.verbose=0;
transpathoptionsE.initialvalues.r=Params.r;
transpathoptionsE.initialvalues.D=0;
% The stationary eqm at the period-T prices, by hand, with the stationary commands with permanent types
Params1T=ParamsT;
Params1T.r=PricePath1.r(T);
Params1T.D=PricePath1.D(T);
[V_T,Policy_T]=ValueFnIter_Case1_FHorz_PType(n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params1T,DiscountFactorParamNames,vfoptions);
StationaryDist_T=StationaryDist_Case1_FHorz_PType(jequaloneDist,AgeWeightParamNames,PTypeDistParamNames,Policy_T,n_d,n_a,n_z,N_j,Names_i,pi_z,Params1T,simoptions);
AggVars_T=EvalFnOnAgentDist_AggVars_FHorz_Case1_PType(StationaryDist_T,Policy_T,FnsToEvaluate,Params1T,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,simoptions);
A_T=gather(AggVars_T.assets.Mean);
A_Tlow=gather(AggVars_T.assets.low.Mean);
A_Thigh=gather(AggVars_T.assets.high.Mean);
fastOLGopts=[0,1];
for ff=1:length(fastOLGopts)
    lab=sprintf('fastOLG=%i',fastOLGopts(ff));
    transpathoptionsE.fastOLG=fastOLGopts(ff);
    % The pooled aggregate of the path at T-1 (an evaluate-only probe with the standard command), for the final eqm's assets_tminus1
    GEA.rmarket=@(assets) assets;
    GEA.debt=@(D) D;
    [~,G_probe]=TransitionPath_Case1_FHorz_PType(PricePath1, ParamPathF, T, V_T, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GEA, ParamsF, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptionsE, simoptions, vfoptions);
    A_Tminus1=gather(G_probe.rmarket(T-1));
    % Standard command, given that V_final and finalvalues (by ptype, so the pooled lead is their ptype-weighted sum)
    transpathoptionsOff=transpathoptionsE;
    transpathoptionsOff.finalvalues.assets=struct('low',A_Tlow,'high',A_Thigh);
    [~,G_off]=TransitionPath_Case1_FHorz_PType(PricePath1, ParamPathF, T, V_T, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GEL, ParamsF, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptionsOff, simoptions, vfoptions);
    % ... and with a wrong final value, for scale
    transpathoptionsOff.finalvalues.assets=1.1*A_T;
    [~,G_offwrong]=TransitionPath_Case1_FHorz_PType(PricePath1, ParamPathF, T, V_T, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GEL, ParamsF, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptionsOff, simoptions, vfoptions);
    % finaleqm
    transpathoptionsOn=transpathoptionsE;
    transpathoptionsOn.finaleqm.GeneralEqmEqns=GEF1;
    transpathoptionsOn.finaleqm.howtoupdate={'rmarketF','r',0,0; 'debtF','D',0,0};
    [P_on,G_on,F_on]=TransitionPath_Case1_FHorz_PType(PricePath1, ParamPathF, T, [], AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GEL, ParamsF, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptionsOn, simoptions, vfoptions);
    fprintf('FHorz PType finaleqm (1, %s): path rmarket (with assets_tplus1) vs the standard command given the stationary V_final and finalvalues, this should be zero: %.3e \n',lab,gather(max(abs(G_on.rmarket-G_off.rmarket))));
    fprintf('FHorz PType finaleqm (1, %s): path debt vs the standard command, this should be zero: %.3e \n',lab,gather(max(abs(G_on.debt-G_off.debt))));
    fprintf('FHorz PType finaleqm (1, %s): for scale, the T-1 condition with a wrong finalvalues, should NOT be zero: %.3e \n',lab,gather(abs(G_on.rmarket(T-1)-G_offwrong.rmarket(T-1))));
    rmarketFbyhand=PricePath1.r(T)-0.05*(1+0.5*(0.7*A_Tlow+0.3*A_Thigh-PricePath1.D(T)))^(-0.5);
    debtFbyhand=(PricePath1.D(T)-PricePath1.D(T-1))-0.01*(A_T-A_Tminus1);
    fprintf('FHorz PType finaleqm (1, %s): final eqm rmarketF (each ptype''s assets) vs by hand, this should be zero: %.3e \n',lab,abs(F_on.GeneralEqmConditions.rmarketF-rmarketFbyhand));
    fprintf('FHorz PType finaleqm (1, %s): final eqm debtF (pooled assets and assets_tminus1) vs by hand, this should be zero: %.3e \n',lab,abs(F_on.GeneralEqmConditions.debtF-debtFbyhand));
    fprintf('FHorz PType finaleqm (1, %s): for scale, the assets_tminus1 term of debtF, should NOT be zero: %.3e \n',lab,abs(0.01*(A_T-A_Tminus1)));
    fprintf('FHorz PType finaleqm (1, %s): final eqm pooled aggregate assets vs by hand, this should be zero: %.3e \n',lab,abs(gather(F_on.AggVars.assets.Mean)-A_T));
    fprintf('FHorz PType finaleqm (1, %s): final eqm aggregate assets of ptype low vs by hand, this should be zero: %.3e \n',lab,abs(gather(F_on.AggVars.assets.low.Mean)-A_Tlow));
    fprintf('FHorz PType finaleqm (1, %s): final eqm aggregate assets of ptype high vs by hand, this should be zero: %.3e \n',lab,abs(gather(F_on.AggVars.assets.high.Mean)-A_Thigh));
    fprintf('FHorz PType finaleqm (1, %s): for scale, the aggregate assets of the two ptypes, should NOT be zero: %.3e \n',lab,abs(A_Tlow-A_Thigh));
    fprintf('FHorz PType finaleqm (1, %s): final eqm ptweights vs those input, this should be zero: %.3e \n',lab,max(abs(gather(F_on.StationaryDist.ptweights)-ptweights)));
    for ii=1:N_i
        V_Tg=gather(V_T.(Names_i{ii}));
        V_ong=gather(F_on.V.(Names_i{ii}));
        finiteV=isfinite(V_Tg);
        fprintf('FHorz PType finaleqm (1, %s): final eqm V of ptype %s vs ValueFnIter_Case1_FHorz_PType (finite entries), this should be zero: %.3e \n',lab,Names_i{ii},max(abs(V_ong(finiteV)-V_Tg(finiteV))));
        fprintf('FHorz PType finaleqm (1, %s): final eqm V of ptype %s vs ValueFnIter_Case1_FHorz_PType, same -Inf entries, should be one: %i \n',lab,Names_i{ii},isequal(isfinite(V_ong),finiteV));
        fprintf('FHorz PType finaleqm (1, %s): final eqm StationaryDist of ptype %s vs StationaryDist_Case1_FHorz_PType, this should be zero: %.3e \n',lab,Names_i{ii},max(abs(reshape(gather(F_on.StationaryDist.(Names_i{ii})),[],1)-reshape(gather(StationaryDist_T.(Names_i{ii})),[],1))));
    end
    fprintf('FHorz PType finaleqm (1, %s): factor 0 leaves period T where it was, this should be zero: %.3e \n',lab,gather(abs(P_on.r(T)-PricePath1.r(T))+abs(P_on.D(T)-PricePath1.D(T))));
end

%% (2) No link: the final eqm does not depend on the path (fastOLG=1)
heteroagentoptions=struct();
heteroagentoptions.verbose=0;
GE2.rmarket=@(r,assets) r-0.05*(1+0.5*assets)^(-0.5);
GE2F.rmarketF=@(r,assets) r-0.05*(1+0.5*assets)^(-0.5);
p_eqm2=HeteroAgentStationaryEqm_Case1_FHorz_PType(n_d,n_a,n_z,N_j,Names_i,0,pi_z,d_grid,a_grid,z_grid,jequaloneDist,ReturnFn,FnsToEvaluate,GE2,ParamsT,DiscountFactorParamNames,AgeWeightParamNames,PTypeDistParamNames,{'r'},heteroagentoptions,simoptions,vfoptions);
r_f2=gather(p_eqm2.r);
Params2T=ParamsT;
Params2T.r=r_f2;
V_f2=ValueFnIter_Case1_FHorz_PType(n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params2T,DiscountFactorParamNames,vfoptions);
PricePath2=struct();
PricePath2.r=PricePath.r;
PricePath2.r(T)=r_f2;
transpathoptions2=struct();
transpathoptions2.fastOLG=1;
transpathoptions2.verbose=0;
transpathoptions2A=transpathoptions2;
transpathoptions2A.GEnewprice=2;
transpathoptions2A.GEnewprice2.howtoupdate={'rmarket','r',0,0.5};
[P2O,G2O]=TransitionPath_Case1_FHorz_PType(PricePath2, ParamPathF, T, V_f2, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE2, ParamsF, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptions2A, simoptions, vfoptions);
% Joint, started with period T 10% off
PricePath2J=PricePath2;
PricePath2J.r(T)=1.1*r_f2;
transpathoptions2A.finaleqm.GeneralEqmEqns=GE2F;
transpathoptions2A.finaleqm.howtoupdate={'rmarketF','r',0,0.5};
[P2A,G2A,F2A]=TransitionPath_Case1_FHorz_PType(PricePath2J, ParamPathF, T, [], AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE2, ParamsF, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptions2A, simoptions, vfoptions);
transpathoptions2S=transpathoptions2;
transpathoptions2S.GEnewprice=3;
transpathoptions2S.GEnewprice3.howtoupdate={'rmarket','r',0,0.5};
transpathoptions2S.maxiter=1000;
transpathoptions2S.finaleqm.GeneralEqmEqns=GE2F;
transpathoptions2S.finaleqm.howtoupdate={'rmarketF','r',0,0.5};
[P2S,G2S,F2S]=TransitionPath_Case1_FHorz_PType(PricePath2J, ParamPathF, T, [], AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE2, ParamsF, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptions2S, simoptions, vfoptions);
fprintf('FHorz PType finaleqm (2) no link: standard solve, GE condn distance, this should be close to zero: %.3e \n',gather(max(abs(G2O.rmarket))));
fprintf('FHorz PType finaleqm (2) no link: Anderson joint, path GE condn distance, this should be close to zero: %.3e \n',gather(max(abs(G2A.rmarket))));
fprintf('FHorz PType finaleqm (2) no link: Anderson joint, final eqm GE condn, this should be close to zero: %.3e \n',abs(F2A.GeneralEqmConditions.rmarketF));
fprintf('FHorz PType finaleqm (2) no link: shooting joint, path GE condn distance, this should be close to zero: %.3e \n',gather(max(abs(G2S.rmarket))));
fprintf('FHorz PType finaleqm (2) no link: shooting joint, final eqm GE condn, this should be close to zero: %.3e \n',abs(F2S.GeneralEqmConditions.rmarketF));
fprintf('FHorz PType finaleqm (2) no link: Anderson joint final r vs HeteroAgentStationaryEqm_Case1_FHorz_PType, this should be close to zero: %.3e \n',abs(gather(P2A.r(T))-r_f2));
fprintf('FHorz PType finaleqm (2) no link: shooting joint final r vs HeteroAgentStationaryEqm_Case1_FHorz_PType, this should be close to zero: %.3e \n',abs(gather(P2S.r(T))-r_f2));
fprintf('FHorz PType finaleqm (2) no link: Anderson joint r path vs the standard solve, this should be close to zero: %.3e \n',gather(max(abs(P2A.r-P2O.r))));
fprintf('FHorz PType finaleqm (2) no link: shooting joint r path vs the standard solve, this should be close to zero: %.3e \n',gather(max(abs(P2S.r-P2O.r))));
fprintf('FHorz PType finaleqm (2) no link: for scale, how far Anderson moved period T from its start, should NOT be zero: %.3e \n',abs(gather(P2A.r(T))-PricePath2J.r(T)));
fprintf('FHorz PType finaleqm (2) no link: for scale, how far shooting moved period T from its start, should NOT be zero: %.3e \n',abs(gather(P2S.r(T))-PricePath2J.r(T)));
% The 'close to zero' bar is wide; the final r against the stationary eqm's, held to the near-zero bar, would catch a joint
% solve that left period T near its start (10% off is about 5e-3 here)
fprintf('FHorz PType finaleqm (2) no link: Anderson joint final r vs HeteroAgentStationaryEqm_Case1_FHorz_PType, this should be near zero: %.3e \n',abs(gather(P2A.r(T))-r_f2));
fprintf('FHorz PType finaleqm (2) no link: shooting joint final r vs HeteroAgentStationaryEqm_Case1_FHorz_PType, this should be near zero: %.3e \n',abs(gather(P2S.r(T))-r_f2));

%% (3) The debt link (fastOLG=1): joint against an outer loop with the standard commands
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
    p_eqm3=HeteroAgentStationaryEqm_Case1_FHorz_PType(n_d,n_a,n_z,N_j,Names_i,0,pi_z,d_grid,a_grid,z_grid,jequaloneDist,ReturnFn,FnsToEvaluate,GE3S,Params3T,DiscountFactorParamNames,AgeWeightParamNames,PTypeDistParamNames,{'r'},heteroagentoptions,simoptions,vfoptions);
    Params3T.r=gather(p_eqm3.r);
    V_f3=ValueFnIter_Case1_FHorz_PType(n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params3T,DiscountFactorParamNames,vfoptions);
    PricePath3O=PricePath3;
    PricePath3O.r(T)=Params3T.r;
    PricePath3O.D(T)=Dguess;
    [P3O,G3O]=TransitionPath_Case1_FHorz_PType(PricePath3O, ParamPathF, T, V_f3, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GEP, ParamsF, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptions3A, simoptions, vfoptions);
    Dnew=gather(P3O.D(T-1));
    if kk==1
        r_f3first=Params3T.r; % the final r of the first pass, with final debt 0
    end
    fprintf('FHorz PType finaleqm (3) outer loop pass %i: final debt guess %.6f, debt the path reaches %.6f, final r %.6f \n',kk,Dguess,Dnew,Params3T.r);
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
[P3A,G3A,F3A]=TransitionPath_Case1_FHorz_PType(PricePath3J, ParamPathF, T, [], AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GEP, ParamsF, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptions3A, simoptions, vfoptions);
transpathoptions3S=transpathoptions2;
transpathoptions3S.GEnewprice=3;
transpathoptions3S.GEnewprice3.howtoupdate={'rmarket','r',0,0.5; 'debt','D',0,1};
transpathoptions3S.maxiter=1000;
transpathoptions3S.initialvalues=transpathoptions3A.initialvalues;
transpathoptions3S.finaleqm=transpathoptions3A.finaleqm;
[P3S,G3S,F3S]=TransitionPath_Case1_FHorz_PType(PricePath3J, ParamPathF, T, [], AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GEP, ParamsF, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptions3S, simoptions, vfoptions);
fprintf('FHorz PType finaleqm (3) debt link: outer loop took %i passes (of at most 20), final debt %.6f, final r %.6f \n',kk,D_f3,r_f3);
fprintf('FHorz PType finaleqm (3) debt link: outer loop, last path GE condn distance, this should be close to zero: %.3e \n',gather(max([abs(G3O.rmarket),abs(G3O.debt)])));
fprintf('FHorz PType finaleqm (3) debt link: Anderson joint, path GE condn distance, this should be close to zero: %.3e \n',gather(max([abs(G3A.rmarket),abs(G3A.debt)])));
fprintf('FHorz PType finaleqm (3) debt link: Anderson joint, final eqm GE condns, this should be close to zero: %.3e \n',max(abs(F3A.GeneralEqmConditions.rmarketF),abs(F3A.GeneralEqmConditions.debtF)));
fprintf('FHorz PType finaleqm (3) debt link: shooting joint, path GE condn distance, this should be close to zero: %.3e \n',gather(max([abs(G3S.rmarket),abs(G3S.debt)])));
fprintf('FHorz PType finaleqm (3) debt link: shooting joint, final eqm GE condns, this should be close to zero: %.3e \n',max(abs(F3S.GeneralEqmConditions.rmarketF),abs(F3S.GeneralEqmConditions.debtF)));
fprintf('FHorz PType finaleqm (3) debt link: Anderson joint final r vs the outer loop, this should be close to zero: %.3e \n',abs(gather(P3A.r(T))-r_f3));
fprintf('FHorz PType finaleqm (3) debt link: shooting joint final r vs the outer loop, this should be close to zero: %.3e \n',abs(gather(P3S.r(T))-r_f3));
fprintf('FHorz PType finaleqm (3) debt link: Anderson joint r path vs the outer loop, this should be close to zero: %.3e \n',gather(max(abs(P3A.r(1:T-1)-P3O.r(1:T-1)))));
fprintf('FHorz PType finaleqm (3) debt link: Anderson joint D path vs the outer loop, this should be close to zero: %.3e \n',gather(max(abs(P3A.D(1:T-1)-P3O.D(1:T-1)))));
fprintf('FHorz PType finaleqm (3) debt link: Anderson vs shooting, r path including T, this should be close to zero: %.3e \n',gather(max(abs(P3A.r-P3S.r))));
fprintf('FHorz PType finaleqm (3) debt link: the final eqm output prices are period T of the path, this should be zero: %.3e \n',abs(F3A.p.r-gather(P3A.r(T)))+abs(F3A.p.D-gather(P3A.D(T))));
% The 'close to zero' comparisons above are across two solvers' tolerance balls, and a joint solve that ignored the link
% (final D stuck at its start, 0.5) could pass them. These would not: the link itself, and the final debt against the outer
% loop's, both held to the near-zero bar
fprintf('FHorz PType finaleqm (3) debt link: Anderson joint, final debt minus the debt reached at T-1, this should be near zero: %.3e \n',abs(gather(P3A.D(T)-P3A.D(T-1))));
fprintf('FHorz PType finaleqm (3) debt link: shooting joint, final debt minus the debt reached at T-1, this should be near zero: %.3e \n',abs(gather(P3S.D(T)-P3S.D(T-1))));
fprintf('FHorz PType finaleqm (3) debt link: Anderson joint final D vs the outer loop, this should be near zero: %.3e \n',abs(gather(P3A.D(T))-D_f3));
fprintf('FHorz PType finaleqm (3) debt link: shooting joint final D vs the outer loop, this should be near zero: %.3e \n',abs(gather(P3S.D(T))-D_f3));
fprintf('FHorz PType finaleqm (3) debt link: for scale, final r of the outer loop first pass (final debt 0) vs its answer, should NOT be zero: %.3e \n',abs(r_f3first-r_f3));
fprintf('FHorz PType finaleqm (3) debt link: for scale, how far Anderson moved the final D from its start, should NOT be zero: %.3e \n',abs(gather(P3A.D(T))-PricePath3J.D(T)));
fprintf('FHorz PType finaleqm (3) debt link: for scale, how far shooting moved the final D from its start, should NOT be zero: %.3e \n',abs(gather(P3S.D(T))-PricePath3J.D(T)));
fprintf('FHorz PType finaleqm (3) debt link: for scale, how far Anderson moved the final r from its start, should NOT be zero: %.3e \n',abs(gather(P3A.r(T))-PricePath3J.r(T)));

%% (4) Refusals, each by its message
transpathoptions4=transpathoptionsE; % the evaluate-only shooting of (1)
transpathoptions4.fastOLG=1;
transpathoptions4.finaleqm.GeneralEqmEqns=GEF;
transpathoptions4.finaleqm.howtoupdate={'rmarketF','r',0,0; 'debtF','D',0,0};
nref=10;
err=zeros(1,nref);
refname=cell(1,nref);
for ee=1:nref
    t4=transpathoptions4;
    V4=[];
    GEP4=GEP;
    PricePath4=PricePath1;
    ParamPath4=ParamPathF;
    Params4=ParamsF;
    nout=2;
    if ee==1
        refname{ee}='transpathoptions.finalvalues';
        t4.finalvalues.assets=1;
        msg='transpathoptions.finalvalues cannot be used with transpathoptions.finaleqm';
    elseif ee==2
        refname{ee}='a non-empty V_final';
        V4=V_T;
        msg='input V_final as []';
    elseif ee==3
        refname{ee}='no finaleqm.GeneralEqmEqns';
        t4.finaleqm=rmfield(t4.finaleqm,'GeneralEqmEqns');
        msg='transpathoptions.finaleqm.GeneralEqmEqns must be set';
    elseif ee==4
        refname{ee}='no finaleqm.howtoupdate';
        t4.finaleqm=rmfield(t4.finaleqm,'howtoupdate');
        msg='transpathoptions.finaleqm.howtoupdate must be set';
    elseif ee==5
        refname{ee}='fewer final eqm conditions than prices';
        t4.finaleqm.GeneralEqmEqns=rmfield(GEF,'debtF');
        t4.finaleqm.howtoupdate={'rmarketF','r',0,0};
        msg='must have one general eqm condition for each price';
    elseif ee==6
        refname{ee}='a price that depends on ptype (GEptype)';
        PricePath4.r=struct('low',PricePath1.r,'high',PricePath1.r);
        t4.GEptype={'rmarket'};
        msg='not yet implemented with prices that depend on permanent type';
    elseif ee==7
        refname{ee}='an N_j-by-T price';
        PricePath4.Pa=zeros(N_j,T);
        GEP4.ga=@(agej) 0*agej;
        t4.GE_by_age={'ga'};
        t4.GEnewprice3.howtoupdate={'rmarket','r',0,0; 'debt','D',0,0; 'ga','Pa',0,0};
        t4.finaleqm.GeneralEqmEqns.gaF=@(agej) 0*agej;
        t4.finaleqm.howtoupdate={'rmarketF','r',0,0; 'debtF','D',0,0; 'gaF','Pa',0,0};
        msg='prices that are N_j-by-T';
    elseif ee==8
        refname{ee}='CustomModelStats';
        t4.CustomModelStats=@(V,Policy,AgentDist,Parameters,FnsToEvaluate,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_gridvals_J,pi_z_J,transpathoptions,vfoptions,simoptions) struct('x',1);
        msg='not yet implemented with transpathoptions.CustomModelStats';
    elseif ee==9
        refname{ee}='a final eqm _tminus1 of a ParamPath parameter that depends on ptype';
        ParamPath4.kz=struct('low',ones(1,T),'high',2*ones(1,T));
        Params4.kz=1;
        t4.finaleqm.GeneralEqmEqns.debtF=@(D,kz_tminus1) D-kz_tminus1;
        msg='NOR a ParamPath parameter (that does not depend on permanent type)';
    elseif ee==10
        refname{ee}='a third output without finaleqm';
        t4=rmfield(t4,'finaleqm');
        V4=V_T;
        nout=3;
        msg='only exists with transpathoptions.finaleqm';
    end
    try
        if nout==2
            [~,~]=TransitionPath_Case1_FHorz_PType(PricePath4, ParamPath4, T, V4, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GEP4, Params4, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, t4, simoptions, vfoptions);
        else
            [~,~,~]=TransitionPath_Case1_FHorz_PType(PricePath4, ParamPath4, T, V4, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GEP4, Params4, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, t4, simoptions, vfoptions);
        end
    catch ME
        err(ee)=contains(ME.message,msg);
        if err(ee)==0
            fprintf('FHorz PType finaleqm (4): refusal of %s gave a different message: %s \n',refname{ee},ME.message);
        end
    end
end
for ee=1:nref
    fprintf('FHorz PType finaleqm (4): %s is refused, should be one: %i \n',refname{ee},err(ee));
end

output=struct();

end

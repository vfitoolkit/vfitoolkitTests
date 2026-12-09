function output=CoreInfHorzTPathPType_ReturnFnLags(T,PricePath,ParamPath,n_a,n_z,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames)
% _tminus1 in the ReturnFn, and _tplus1 in the discount factor, on an InfHorz transition path with permanent
% types. Stage 2 of the ReturnFn/discount factor lags (stage 1, without permanent types, is
% CoreInfHorzTPathTests doPart(11), CoreInfHorzTPath_ReturnFnLags).
%
% THE RULES BEING CHECKED
%   ReturnFn: <name>_tminus1 of a price or ParamPath parameter is the value in period t-1, and
%     transpathoptions.initialvalues.<name> in period 1. The ReturnFn can NOT use _tplus1 (refused).
%   Discount factor: <name>_tplus1 of a price or ParamPath parameter is the value in period t+1.
%   With permanent types: an initial value can depend on ptype (a structure by ptype name, or a vector of
%   length N_i); the ReturnFn and the discount factor can depend on ptype, and a lag used by only one ptype
%   must still be set for it; a ptype can only lag/lead a ParamPath parameter that is on its own path.
%
% THE METHOD: two oracles, both must be IDENTICAL.
%   (i) the shift written by hand, as a ParamPath entry of its own by ptype (rlag=[initialvalue, r(1:T-1)]).
%   (ii) the commands without permanent types, one solo solve per ptype with that ptype's own initial values.
% Each identity is paired with a discriminator that must NOT be zero: the solo solve with the OTHER ptype's
% initial values (so a solver that gave every ptype the same initial value fails), or the unlagged version.
%
%   (A) ValueFnOnTransPath_InfHorz_PType, ReturnFn r_tminus1 (initial value a structure by ptype) and
%       w_tminus1 (initial value a vector of length N_i, w on the ParamPath).
%   (C) ValueFnOnTransPath_InfHorz_PType, discount factor betaadj_tplus1, betaadj on the ParamPath by ptype
%       (an N_i-by-T matrix).
%   (D) TransitionPath_InfHorz_PType, shooting maxiter=2, GE conditional on ptype (GEptype), with the
%       ReturnFn lags of (A) and the discount factor lead of (C), vs two solo TransitionPath_InfHorz.
%   (B) TransitionPath_InfHorz_PType with the ReturnFn and the discount factor by ptype: only 'high' lags
%       r and w in its ReturnFn and leads betaadj in its discount factor, and betaadj is only on the path of
%       'high' (a ParamPath structure with no field for 'low'), vs two solo solves.
%   All of (A)-(D) without and with grid interpolation.
%   (E) the refusals, each by its message.
% Only z (no d, no e).

Names_i={'low','high'};
N_i=2;
n_d=0;
d_grid=[];

ReturnFnU=@(aprime,a,z,r,w,sigma) ReturnFn_nod_z_noe_nosemiz(aprime,a,z,r,w,sigma);
ReturnFnL=@(aprime,a,z,r_tminus1,w_tminus1,sigma) ReturnFn_nod_z_noe_nosemiz(aprime,a,z,r_tminus1,w_tminus1,sigma);
ReturnFnO=@(aprime,a,z,rlag,wlag,sigma) ReturnFn_nod_z_noe_nosemiz(aprime,a,z,rlag,wlag,sigma);
FnsToEvaluate.assets=@(aprime,a,z) a;
GeneralEqmEqns.CapitalMarket=@(r,assets) r-0.02-0.01*assets;

%% The initial values, by ptype, deliberately not equal to period 1 of anything (PricePath.r(1)=0.03, ParamPath.w(1)=1.1)
iv_r=[0.04,0.045];
iv_w=[1.2,1.25];
initialvalues=struct();
initialvalues.r.low=iv_r(1);
initialvalues.r.high=iv_r(2);
initialvalues.w=iv_w'; % one per ptype

%% The paths
% betaadj by ptype, as an N_i-by-T matrix, and its lead written by hand
betaadj=[linspace(0.99,1.01,floor(T/2)),1.01*ones(1,T-floor(T/2)); linspace(1.01,0.99,floor(T/2)),0.99*ones(1,T-floor(T/2))];
ParamPathC=ParamPath;
ParamPathC.betaadj=betaadj;
ParamPathC.betaadjlead=[betaadj(:,2:T), betaadj(:,T)]; % the last entry is never read
% The hand-written lags, by ptype (r as a structure, w as an N_i-by-T matrix)
ParamPathA=ParamPath;
ParamPathA.rlag=struct('low',[iv_r(1), PricePath.r(1:T-1)],'high',[iv_r(2), PricePath.r(1:T-1)]);
ParamPathA.wlag=[iv_w(1), ParamPath.w(1:T-1); iv_w(2), ParamPath.w(1:T-1)];

%% Parameters
% Every name a ReturnFn or discount factor reads has to be in Params (ReturnFnParamNamesFn checks the ReturnFn
% ones), except a ReturnFn _tminus1 of a price or ParamPath parameter, which the path sets (from
% transpathoptions.initialvalues in period 1). Only the stationary solves for V_final and the initial agent
% dist read them, and they use the unlagged ReturnFn and beta alone.
Params.rlag=iv_r(1);
Params.wlag=iv_w(1);
Params.betaadj=1;
Params.betaadj_tplus1=1;
Params.betaadjlead=1;
Params.r_tplus1=PricePath.r(2); % only for the refusals (E1, E6), which have to get past ReturnFnParamNamesFn
Params_PT=Params;
Params_PT.sigma=struct();
Params_PT.sigma.low=2;
Params_PT.sigma.high=3;
PTypeDistParamNames={'ptweights_RFL'};
Params_PT.ptweights_RFL=[0.7;0.3];
Params_solo=cell(N_i,1);
for ii=1:N_i
    Params_solo{ii}=Params;
    Params_solo{ii}.sigma=Params_PT.sigma.(Names_i{ii});
end

% A price that depends on ptype (for the GE conditional on ptype), as a structure with its fields in the
% opposite order to Names_i
PricePath_PT=struct();
PricePath_PT.r=struct('high',PricePath.r,'low',PricePath.r);

% The general eqm path: shooting, maxiter=2 (one update, and the conditions evaluated on it)
transpathoptionsD=struct();
transpathoptionsD.GEnewprice=3;
transpathoptionsD.GEnewprice3.howtoupdate={'CapitalMarket','r',0,0.5};
transpathoptionsD.GEptype={'CapitalMarket'};
transpathoptionsD.maxiter=2;
transpathoptionsD.verbose=0;
transpathoptionsD.initialvalues=initialvalues;

transpathoptionsV=struct();
transpathoptionsV.initialvalues=initialvalues;

for gi=0:1
    vfoptions=struct();
    simoptions=struct();
    if gi==1
        vfoptions.gridinterplayer=1;
        vfoptions.ngridinterp=5;
        simoptions.gridinterplayer=vfoptions.gridinterplayer;
        simoptions.ngridinterp=vfoptions.ngridinterp;
        gistr='GI';
    else
        gistr='noGI';
    end

    %% Per type: the initial agent distribution (stationary at the period-1 prices) and V_final (stationary at the final prices)
    V_final_PT=struct(); Policy_final_PT=struct(); AgentDist_initial_PT=struct();
    for ii=1:N_i
        Params_ii=Params_solo{ii};
        Params_ii.r=PricePath.r(1);
        Params_ii.w=ParamPath.w(1);
        [~,Policy_ii]=ValueFnIter_InfHorz(n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z,ReturnFnU,Params_ii,DiscountFactorParamNames,[],vfoptions);
        AgentDist_initial_PT.(Names_i{ii})=StationaryDist_InfHorz(Policy_ii,n_d,n_a,n_z,pi_z,simoptions,Params_ii,[]);
        Params_ii.r=PricePath.r(end);
        Params_ii.w=ParamPath.w(end);
        [V_final_PT.(Names_i{ii}),Policy_final_PT.(Names_i{ii})]=ValueFnIter_InfHorz(n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z,ReturnFnU,Params_ii,DiscountFactorParamNames,[],vfoptions);
    end
    AgentDist_initial_PT.ptweights=[0.7;0.3];

    %% (A) ValueFnOnTransPath_InfHorz_PType, ReturnFn lags with initial values by ptype
    [VPathL,PolicyPathL]=ValueFnOnTransPath_InfHorz_PType(PricePath, ParamPathA, T, V_final_PT, Policy_final_PT, Params_PT, n_d,n_a,n_z, Names_i, d_grid,a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFnL, transpathoptionsV, vfoptions);
    [VPathO,PolicyPathO]=ValueFnOnTransPath_InfHorz_PType(PricePath, ParamPathA, T, V_final_PT, Policy_final_PT, Params_PT, n_d,n_a,n_z, Names_i, d_grid,a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFnO, transpathoptionsV, vfoptions);
    [VPathU,~]=ValueFnOnTransPath_InfHorz_PType(PricePath, ParamPathA, T, V_final_PT, Policy_final_PT, Params_PT, n_d,n_a,n_z, Names_i, d_grid,a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFnU, transpathoptionsV, vfoptions);
    for ii=1:N_i
        nm=Names_i{ii};
        jj=3-ii; % the other ptype
        transpathoptions_s=struct();
        transpathoptions_s.initialvalues.r=iv_r(ii);
        transpathoptions_s.initialvalues.w=iv_w(ii);
        [VPath_s,PolicyPath_s]=ValueFnOnTransPath_InfHorz(PricePath, ParamPath, T, V_final_PT.(nm), Policy_final_PT.(nm), Params_solo{ii}, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFnL, transpathoptions_s, vfoptions);
        transpathoptions_s.initialvalues.r=iv_r(jj);
        transpathoptions_s.initialvalues.w=iv_w(jj);
        [VPath_x,~]=ValueFnOnTransPath_InfHorz(PricePath, ParamPath, T, V_final_PT.(nm), Policy_final_PT.(nm), Params_solo{ii}, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFnL, transpathoptions_s, vfoptions);
        fprintf('ReturnFn lags PType (A) %s, type %s: ValueFnOnTransPath_PType, r_tminus1 and w_tminus1 vs the shifted paths by ptype, this should be zero, V: %.3e, Policy: %.3e \n',gistr,nm,max(abs(gather(VPathL.(nm)(:))-gather(VPathO.(nm)(:)))),max(abs(gather(PolicyPathL.(nm)(:))-gather(PolicyPathO.(nm)(:)))))
        fprintf('ReturnFn lags PType (A) %s, type %s: ValueFnOnTransPath_PType vs solo with its own initial values, this should be zero, V: %.3e, Policy: %.3e \n',gistr,nm,max(abs(gather(VPathL.(nm)(:))-gather(VPath_s(:)))),max(abs(gather(PolicyPathL.(nm)(:))-gather(PolicyPath_s(:)))))
        fprintf('ReturnFn lags PType (A) %s, type %s: ValueFnOnTransPath_PType vs solo with the OTHER ptype''s initial values, should NOT be zero: %.3e \n',gistr,nm,max(abs(gather(VPathL.(nm)(:))-gather(VPath_x(:)))))
        fprintf('ReturnFn lags PType (A) %s, type %s: for scale, lagged vs unlagged V, should NOT be zero: %.3e \n',gistr,nm,max(abs(gather(VPathL.(nm)(:))-gather(VPathU.(nm)(:)))))
    end

    %% (C) ValueFnOnTransPath_InfHorz_PType, discount factor betaadj_tplus1 with betaadj by ptype
    DFL={'beta','betaadj_tplus1'};
    DFO={'beta','betaadjlead'};
    DFU={'beta','betaadj'};
    [VPathL,PolicyPathL]=ValueFnOnTransPath_InfHorz_PType(PricePath, ParamPathC, T, V_final_PT, Policy_final_PT, Params_PT, n_d,n_a,n_z, Names_i, d_grid,a_grid,z_grid, pi_z, DFL, ReturnFnU, transpathoptionsV, vfoptions);
    [VPathO,PolicyPathO]=ValueFnOnTransPath_InfHorz_PType(PricePath, ParamPathC, T, V_final_PT, Policy_final_PT, Params_PT, n_d,n_a,n_z, Names_i, d_grid,a_grid,z_grid, pi_z, DFO, ReturnFnU, transpathoptionsV, vfoptions);
    [VPathU,~]=ValueFnOnTransPath_InfHorz_PType(PricePath, ParamPathC, T, V_final_PT, Policy_final_PT, Params_PT, n_d,n_a,n_z, Names_i, d_grid,a_grid,z_grid, pi_z, DFU, ReturnFnU, transpathoptionsV, vfoptions);
    for ii=1:N_i
        nm=Names_i{ii};
        fprintf('Discount factor leads PType (C) %s, type %s: ValueFnOnTransPath_PType, betaadj_tplus1 vs the shifted path by ptype, this should be zero, V: %.3e, Policy: %.3e \n',gistr,nm,max(abs(gather(VPathL.(nm)(:))-gather(VPathO.(nm)(:)))),max(abs(gather(PolicyPathL.(nm)(:))-gather(PolicyPathO.(nm)(:)))))
        fprintf('Discount factor leads PType (C) %s, type %s: for scale, led vs unled V, should NOT be zero: %.3e \n',gistr,nm,max(abs(gather(VPathL.(nm)(:))-gather(VPathU.(nm)(:)))))
    end
    % the two ptypes have different betaadj paths, so a solver that read one ptype's path for both would show here
    fprintf('Discount factor leads PType (C) %s: for scale, the betaadj paths of the two ptypes differ, should NOT be zero: %.3e \n',gistr,max(abs(betaadj(1,:)-betaadj(2,:))))

    %% (D) TransitionPath_InfHorz_PType, GE conditional on ptype, ReturnFn lags and discount factor lead, vs solo
    [PricePath_GE,GEcondnPath_GE]=TransitionPath_InfHorz_PType(PricePath_PT, ParamPathC, T, V_final_PT, AgentDist_initial_PT, n_d,n_a,n_z, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFnL, FnsToEvaluate, GeneralEqmEqns, Params_PT, DFL, PTypeDistParamNames, transpathoptionsD, simoptions, vfoptions);
    for ii=1:N_i
        nm=Names_i{ii};
        jj=3-ii;
        ParamPath_s=ParamPath;
        ParamPath_s.betaadj=betaadj(ii,:);
        transpathoptions_s=rmfield(transpathoptionsD,'GEptype');
        transpathoptions_s.initialvalues=struct();
        transpathoptions_s.initialvalues.r=iv_r(ii);
        transpathoptions_s.initialvalues.w=iv_w(ii);
        [PricePath_s,GEcondnPath_s]=TransitionPath_InfHorz(PricePath, ParamPath_s, T, V_final_PT.(nm), AgentDist_initial_PT.(nm), n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, ReturnFnL, FnsToEvaluate, GeneralEqmEqns, Params_solo{ii}, DFL, transpathoptions_s, simoptions, vfoptions, []);
        transpathoptions_s.initialvalues.r=iv_r(jj);
        transpathoptions_s.initialvalues.w=iv_w(jj);
        PricePath_x=TransitionPath_InfHorz(PricePath, ParamPath_s, T, V_final_PT.(nm), AgentDist_initial_PT.(nm), n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, ReturnFnL, FnsToEvaluate, GeneralEqmEqns, Params_solo{ii}, DFL, transpathoptions_s, simoptions, vfoptions, []);
        GEs=gather(GEcondnPath_s.CapitalMarket(:));
        GEp=gather(GEcondnPath_GE.CapitalMarket.(nm)(:));
        fprintf('ReturnFn lags PType (D) %s, type %s: TransitionPath_PType vs solo, PricePath r, this should be zero: %.3e \n',gistr,nm,max(abs(gather(PricePath_GE.r.(nm)(:))-gather(PricePath_s.r(:)))))
        fprintf('ReturnFn lags PType (D) %s, type %s: TransitionPath_PType vs solo, GEcondnPath, this should be zero: %.3e \n',gistr,nm,max(abs(GEp(1:T-1)-GEs(1:T-1))))
        fprintf('ReturnFn lags PType (D) %s, type %s: TransitionPath_PType vs solo with the OTHER ptype''s initial values, PricePath r, should NOT be zero: %.3e \n',gistr,nm,max(abs(gather(PricePath_GE.r.(nm)(:))-gather(PricePath_x.r(:)))))
    end

    %% (B) ReturnFn and discount factor by ptype: only 'high' lags (and leads), betaadj only on the path of 'high'
    ReturnFnB=struct();
    ReturnFnB.low=ReturnFnU;
    ReturnFnB.high=ReturnFnL;
    DFB=struct();
    DFB.low={'beta'};
    DFB.high=DFL;
    ParamPathB=ParamPath;
    ParamPathB.betaadj=struct('high',betaadj(2,:)); % no field for 'low': not on its path (and 'low' does not use it)
    [PricePath_GE,GEcondnPath_GE]=TransitionPath_InfHorz_PType(PricePath_PT, ParamPathB, T, V_final_PT, AgentDist_initial_PT, n_d,n_a,n_z, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFnB, FnsToEvaluate, GeneralEqmEqns, Params_PT, DFB, PTypeDistParamNames, transpathoptionsD, simoptions, vfoptions);
    % low: no lags at all
    transpathoptions_s=rmfield(transpathoptionsD,'GEptype');
    transpathoptions_s.initialvalues=struct(); % low lags nothing, so needs no initial values
    [PricePath_s,GEcondnPath_s]=TransitionPath_InfHorz(PricePath, ParamPath, T, V_final_PT.low, AgentDist_initial_PT.low, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, ReturnFnU, FnsToEvaluate, GeneralEqmEqns, Params_solo{1}, {'beta'}, transpathoptions_s, simoptions, vfoptions, []);
    GEs=gather(GEcondnPath_s.CapitalMarket(:));
    GEp=gather(GEcondnPath_GE.CapitalMarket.low(:));
    fprintf('ReturnFn lags PType (B) %s, type low (no lags): TransitionPath_PType vs solo, PricePath r, this should be zero: %.3e \n',gistr,max(abs(gather(PricePath_GE.r.low(:))-gather(PricePath_s.r(:)))))
    fprintf('ReturnFn lags PType (B) %s, type low (no lags): TransitionPath_PType vs solo, GEcondnPath, this should be zero: %.3e \n',gistr,max(abs(GEp(1:T-1)-GEs(1:T-1))))
    % high: lags r and w, leads betaadj
    ParamPath_s=ParamPath;
    ParamPath_s.betaadj=betaadj(2,:);
    transpathoptions_s=rmfield(transpathoptionsD,'GEptype');
    transpathoptions_s.initialvalues=struct();
    transpathoptions_s.initialvalues.r=iv_r(2);
    transpathoptions_s.initialvalues.w=iv_w(2);
    [PricePath_s,GEcondnPath_s]=TransitionPath_InfHorz(PricePath, ParamPath_s, T, V_final_PT.high, AgentDist_initial_PT.high, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, ReturnFnL, FnsToEvaluate, GeneralEqmEqns, Params_solo{2}, DFL, transpathoptions_s, simoptions, vfoptions, []);
    PricePath_x=TransitionPath_InfHorz(PricePath, ParamPath_s, T, V_final_PT.high, AgentDist_initial_PT.high, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, ReturnFnU, FnsToEvaluate, GeneralEqmEqns, Params_solo{2}, {'beta'}, transpathoptions_s, simoptions, vfoptions, []);
    GEs=gather(GEcondnPath_s.CapitalMarket(:));
    GEp=gather(GEcondnPath_GE.CapitalMarket.high(:));
    fprintf('ReturnFn lags PType (B) %s, type high (lags and lead): TransitionPath_PType vs solo, PricePath r, this should be zero: %.3e \n',gistr,max(abs(gather(PricePath_GE.r.high(:))-gather(PricePath_s.r(:)))))
    fprintf('ReturnFn lags PType (B) %s, type high (lags and lead): TransitionPath_PType vs solo, GEcondnPath, this should be zero: %.3e \n',gistr,max(abs(GEp(1:T-1)-GEs(1:T-1))))
    fprintf('ReturnFn lags PType (B) %s, type high: TransitionPath_PType vs solo without the lags and lead, PricePath r, should NOT be zero: %.3e \n',gistr,max(abs(gather(PricePath_GE.r.high(:))-gather(PricePath_x.r(:)))))

    if gi==0
        %% (E) The refusals, each by its message
        err=zeros(1,6);
        % (E1) the ReturnFn cannot use _tplus1, in TransitionPath_InfHorz_PType
        ReturnFnK=@(aprime,a,z,r_tplus1,w,sigma) ReturnFn_nod_z_noe_nosemiz(aprime,a,z,r_tplus1,w,sigma);
        try
            TransitionPath_InfHorz_PType(PricePath_PT, ParamPath, T, V_final_PT, AgentDist_initial_PT, n_d,n_a,n_z, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFnK, FnsToEvaluate, GeneralEqmEqns, Params_PT, DiscountFactorParamNames, PTypeDistParamNames, transpathoptionsD, simoptions, vfoptions);
        catch ME
            err(1)=contains(ME.message,'ReturnFn cannot use _tplus1 inputs');
        end
        % (E2) a ReturnFn _tminus1 of a ParamPath parameter that is not on the path of one ptype
        ReturnFnK=@(aprime,a,z,r,w,sigma,x_tminus1) ReturnFn_nod_z_noe_nosemiz(aprime,a,z,r,w*x_tminus1,sigma);
        ParamPathK=ParamPath;
        ParamPathK.x=struct('high',ones(1,T));
        transpathoptionsK=transpathoptionsD;
        transpathoptionsK.initialvalues.x=1;
        try
            TransitionPath_InfHorz_PType(PricePath_PT, ParamPathK, T, V_final_PT, AgentDist_initial_PT, n_d,n_a,n_z, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFnK, FnsToEvaluate, GeneralEqmEqns, Params_PT, DiscountFactorParamNames, PTypeDistParamNames, transpathoptionsK, simoptions, vfoptions);
        catch ME
            err(2)=contains(ME.message,'The ReturnFn of permanent type low uses x_tminus1, but ParamPath.x has no path for permanent type low');
        end
        % (E3) a discount factor _tplus1 of a ParamPath parameter that is not on the path of one ptype
        try
            TransitionPath_InfHorz_PType(PricePath_PT, ParamPathB, T, V_final_PT, AgentDist_initial_PT, n_d,n_a,n_z, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFnU, FnsToEvaluate, GeneralEqmEqns, Params_PT, DFL, PTypeDistParamNames, transpathoptionsD, simoptions, vfoptions);
        catch ME
            err(3)=contains(ME.message,'The discount factor of permanent type low uses betaadj_tplus1, but ParamPath.betaadj has no path for permanent type low');
        end
        % (E4) a ReturnFn _tminus1 without its initial value
        transpathoptionsK=transpathoptionsD;
        transpathoptionsK.initialvalues=rmfield(initialvalues,'r');
        try
            TransitionPath_InfHorz_PType(PricePath_PT, ParamPath, T, V_final_PT, AgentDist_initial_PT, n_d,n_a,n_z, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFnL, FnsToEvaluate, GeneralEqmEqns, Params_PT, DiscountFactorParamNames, PTypeDistParamNames, transpathoptionsK, simoptions, vfoptions);
        catch ME
            err(4)=contains(ME.message,'but it is not in transpathoptions.initialvalues');
        end
        % (E5) a ReturnFn _tminus1 whose initial value is a structure missing a ptype
        transpathoptionsK=transpathoptionsD;
        transpathoptionsK.initialvalues.r=struct('low',iv_r(1));
        try
            TransitionPath_InfHorz_PType(PricePath_PT, ParamPath, T, V_final_PT, AgentDist_initial_PT, n_d,n_a,n_z, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFnL, FnsToEvaluate, GeneralEqmEqns, Params_PT, DiscountFactorParamNames, PTypeDistParamNames, transpathoptionsK, simoptions, vfoptions);
        catch ME
            err(5)=contains(ME.message,'must have a field for every permanent type (it has none for high)');
        end
        % (E6) the ReturnFn cannot use _tplus1, in ValueFnOnTransPath_InfHorz_PType
        ReturnFnK=@(aprime,a,z,r_tplus1,w,sigma) ReturnFn_nod_z_noe_nosemiz(aprime,a,z,r_tplus1,w,sigma);
        try
            ValueFnOnTransPath_InfHorz_PType(PricePath, ParamPath, T, V_final_PT, Policy_final_PT, Params_PT, n_d,n_a,n_z, Names_i, d_grid,a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFnK, transpathoptionsV, vfoptions);
        catch ME
            err(6)=contains(ME.message,'ReturnFn cannot use _tplus1 inputs');
        end
        fprintf('ReturnFn lags PType (E1) a ReturnFn _tplus1 is refused by TransitionPath_InfHorz_PType, should be one: %i \n',err(1))
        fprintf('ReturnFn lags PType (E2) a ReturnFn _tminus1 of a ParamPath parameter not on the path of one ptype is refused, should be one: %i \n',err(2))
        fprintf('ReturnFn lags PType (E3) a discount factor _tplus1 of a ParamPath parameter not on the path of one ptype is refused, should be one: %i \n',err(3))
        fprintf('ReturnFn lags PType (E4) a ReturnFn _tminus1 without its initial value is refused, should be one: %i \n',err(4))
        fprintf('ReturnFn lags PType (E5) an initial value structure missing a ptype is refused, should be one: %i \n',err(5))
        fprintf('ReturnFn lags PType (E6) a ReturnFn _tplus1 is refused by ValueFnOnTransPath_InfHorz_PType, should be one: %i \n',err(6))
    end
end

output=struct();

end

function output=CoreInfHorzTPathPType_AggVarsLeads(T,PricePath,ParamPath,n_a,n_z,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames)
% _tplus1 of an aggregate in GeneralEqmEqns and intermediateEqns with permanent types (stage 6c), on the InfHorz
% transition path. WRITTEN 2026-12-08, before the first run.
% THE RULE: in a condition conditional on ptype (GEptype) assets_tplus1 is that ptype's aggregate in t+1, in a pooled
% condition or an intermediateEqn it is the pooled aggregate in t+1. At T-1 it is transpathoptions.finalvalues.assets: a
% number is the pooled value and every ptype's; a structure with a field per ptype gives each ptype's, and the pooled value
% is then their sum weighted by the ptype weights of period T.
%   (1) GEptype condition with assets_tplus1, two types that do not interact: PType vs two solo solves without permanent
%       types (stage 6b), finalvalues a structure; price path and general eqm conditions, by ptype
%   (2) pooled condition with assets_tplus1 vs the pooled aggregate path shifted by hand (the evaluate-only probe),
%       finalvalues a number
%   (3) the same in an intermediateEqn
%   (4) finalvalues a structure: the pooled lead at T-1 is the ptype-weighted sum
%   (5) refusals, each by its message
% Only z (no d, no e).

Names_i={'low','high'};
N_i=2;
n_d=0;
d_grid=[];
vfoptions=struct();
simoptions=struct();
ptweights=[0.7;0.3]; % low, high

ReturnFn=@(aprime,a,z,r,w,sigma) ReturnFn_nod_z_noe_nosemiz(aprime,a,z,r,w,sigma);
FnsToEvaluate.assets=@(aprime,a,z) a;
FnsToEvaluate.earnings=@(aprime,a,z,w) w*z;

Params_PT=Params;
Params_PT.sigma=struct();
Params_PT.sigma.low=2;
Params_PT.sigma.high=3;
PTypeDistParamNames={'ptweights_PPL'};
Params_PT.ptweights_PPL=ptweights;

V_final_PT=struct(); Policy_final_PT=struct(); AgentDist_initial_PT=struct();
Params_solo=cell(N_i,1);
for ii=1:N_i
    Params_solo{ii}=Params_PT;
    Params_solo{ii}.sigma=Params_PT.sigma.(Names_i{ii});
    Params_solo{ii}=rmfield(Params_solo{ii},'ptweights_PPL');
    Params_ii=Params_solo{ii};
    Params_ii.r=PricePath.r(1);
    Params_ii.w=ParamPath.w(1);
    [~,Policy_ii]=ValueFnIter_InfHorz(n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params_ii,DiscountFactorParamNames,[],vfoptions);
    AgentDist_initial_PT.(Names_i{ii})=StationaryDist_InfHorz(Policy_ii,n_d,n_a,n_z,pi_z,simoptions,Params_ii,[]);
    Params_ii.r=PricePath.r(end);
    Params_ii.w=ParamPath.w(end);
    [V_final_PT.(Names_i{ii}),Policy_final_PT.(Names_i{ii})]=ValueFnIter_InfHorz(n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params_ii,DiscountFactorParamNames,[],vfoptions);
end
AgentDist_initial_PT.ptweights=ptweights;

finalA=struct('low',1.3,'high',0.7); % any values will do, they only have to differ from the path's own at T-1

%% (1) GEptype condition with assets_tplus1: PType vs two solo solves
PricePath_PT=struct();
PricePath_PT.r=struct('high',PricePath.r,'low',PricePath.r);
GE1.CapitalMarket=@(r,assets,assets_tplus1) r-0.02-0.005*(assets+assets_tplus1);
GE1U.CapitalMarket=@(r,assets) r-0.02-0.005*(assets+assets);
transpathoptions=struct();
transpathoptions.GEnewprice=3;
transpathoptions.GEnewprice3.howtoupdate={'CapitalMarket','r',0,0.5};
transpathoptions.GEptype={'CapitalMarket'};
transpathoptions.maxiter=2;
transpathoptions.verbose=0;
transpathoptions.finalvalues.assets=finalA;
[PricePath_GE,GEcondnPath_GE]=TransitionPath_InfHorz_PType(PricePath_PT, ParamPath, T, V_final_PT, AgentDist_initial_PT, n_d,n_a,n_z, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE1, Params_PT, DiscountFactorParamNames, PTypeDistParamNames, transpathoptions, simoptions, vfoptions);
[PricePath_U,GEcondnPath_U]=TransitionPath_InfHorz_PType(PricePath_PT, ParamPath, T, V_final_PT, AgentDist_initial_PT, n_d,n_a,n_z, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE1U, Params_PT, DiscountFactorParamNames, PTypeDistParamNames, transpathoptions, simoptions, vfoptions);
transpathoptions_s=rmfield(transpathoptions,'GEptype');
for ii=1:N_i
    nm=Names_i{ii};
    transpathoptions_s.finalvalues.assets=finalA.(nm);
    [PricePath_s,GEcondnPath_s]=TransitionPath_InfHorz(PricePath, ParamPath, T, V_final_PT.(nm), AgentDist_initial_PT.(nm), n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE1, Params_solo{ii}, DiscountFactorParamNames, transpathoptions_s, simoptions, vfoptions, []);
    GEs=gather(GEcondnPath_s.CapitalMarket(:));
    GEp=gather(GEcondnPath_GE.CapitalMarket.(nm)(:));
    fprintf('PType aggregate _tplus1 (1), type %s: assets_tplus1 in a GEptype condition, PType vs solo, PricePath r, this should be zero: %.3e \n',nm,max(abs(gather(PricePath_GE.r.(nm)(:))-gather(PricePath_s.r(:)))))
    fprintf('PType aggregate _tplus1 (1), type %s: assets_tplus1 in a GEptype condition, PType vs solo, GEcondnPath, this should be zero: %.3e \n',nm,max(abs(GEp(1:T-1)-GEs(1:T-1))))
    fprintf('PType aggregate _tplus1 (1), type %s: for scale, led vs unled, GEcondnPath, should NOT be zero: %.3e \n',nm,max(abs(GEp(1:T-1)-reshape(gather(GEcondnPath_U.CapitalMarket.(nm)(1:T-1)),[],1))))
end

%% (2) pooled condition with assets_tplus1, finalvalues a number
% The evaluate-only probe: a pooled condition, one interest rate common to both ptypes, factor 0 and maxiter=1
transpathoptionsE=struct();
transpathoptionsE.GEnewprice=3;
transpathoptionsE.GEnewprice3.howtoupdate={'g','r',0,0};
transpathoptionsE.maxiter=1;
transpathoptionsE.verbose=0;
GE0.g=@(assets) assets;
[~,P0]=TransitionPath_InfHorz_PType(PricePath, ParamPath, T, V_final_PT, AgentDist_initial_PT, n_d,n_a,n_z, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE0, Params_PT, DiscountFactorParamNames, PTypeDistParamNames, transpathoptionsE, simoptions, vfoptions);
Apool=gather(P0.g(:)'); % 1-by-(T-1), the pooled aggregate
finalApool=1.1*Apool(T-1);
transpathoptionsE.finalvalues.assets=finalApool;
ParamPathO=ParamPath;
ParamPathO.Alead=[Apool(2:T-1), finalApool, finalApool]; % period T is never read
Params_O=Params_PT;
Params_O.Alead=ParamPathO.Alead(1);
GE2.g=@(assets_tplus1,earnings) assets_tplus1*earnings;
GE2O.g=@(Alead,earnings) Alead*earnings;
GE2U.g=@(assets,earnings) assets*earnings;
[~,P2]=TransitionPath_InfHorz_PType(PricePath, ParamPathO, T, V_final_PT, AgentDist_initial_PT, n_d,n_a,n_z, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE2, Params_O, DiscountFactorParamNames, PTypeDistParamNames, transpathoptionsE, simoptions, vfoptions);
[~,P2O]=TransitionPath_InfHorz_PType(PricePath, ParamPathO, T, V_final_PT, AgentDist_initial_PT, n_d,n_a,n_z, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE2O, Params_O, DiscountFactorParamNames, PTypeDistParamNames, transpathoptionsE, simoptions, vfoptions);
[~,P2U]=TransitionPath_InfHorz_PType(PricePath, ParamPathO, T, V_final_PT, AgentDist_initial_PT, n_d,n_a,n_z, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE2U, Params_O, DiscountFactorParamNames, PTypeDistParamNames, transpathoptionsE, simoptions, vfoptions);
fprintf('PType aggregate _tplus1 (2): pooled assets_tplus1 in a GE eqn vs the shifted pooled path, this should be zero: %.3e \n',max(abs(gather(P2.g(:))-gather(P2O.g(:)))))
fprintf('PType aggregate _tplus1 (2): the same, period T-1 only (finalvalues a number), this should be zero: %.3e \n',abs(gather(P2.g(T-1))-gather(P2O.g(T-1))))
fprintf('PType aggregate _tplus1 (2): for scale, assets_tplus1 vs assets, should NOT be zero: %.3e \n',max(abs(gather(P2.g(:))-gather(P2U.g(:)))))

%% (3) pooled assets_tplus1 in an intermediateEqn
transpathoptions3=transpathoptionsE;
transpathoptions3.intermediateEqns.m=@(assets_tplus1,w) assets_tplus1*w;
GE3.g=@(m) m;
[~,P3]=TransitionPath_InfHorz_PType(PricePath, ParamPathO, T, V_final_PT, AgentDist_initial_PT, n_d,n_a,n_z, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE3, Params_O, DiscountFactorParamNames, PTypeDistParamNames, transpathoptions3, simoptions, vfoptions);
transpathoptions3.intermediateEqns.m=@(Alead,w) Alead*w;
[~,P3O]=TransitionPath_InfHorz_PType(PricePath, ParamPathO, T, V_final_PT, AgentDist_initial_PT, n_d,n_a,n_z, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE3, Params_O, DiscountFactorParamNames, PTypeDistParamNames, transpathoptions3, simoptions, vfoptions);
fprintf('PType aggregate _tplus1 (3): pooled assets_tplus1 in an intermediateEqn vs the shifted pooled path, this should be zero: %.3e \n',max(abs(gather(P3.g(:))-gather(P3O.g(:)))))

%% (4) finalvalues a structure: the pooled lead at T-1 is the ptype-weighted sum
transpathoptions4=transpathoptionsE;
transpathoptions4.finalvalues.assets=finalA;
GE4.g=@(assets_tplus1) assets_tplus1;
[~,P4]=TransitionPath_InfHorz_PType(PricePath, ParamPathO, T, V_final_PT, AgentDist_initial_PT, n_d,n_a,n_z, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE4, Params_O, DiscountFactorParamNames, PTypeDistParamNames, transpathoptions4, simoptions, vfoptions);
byhand4=ptweights(1)*finalA.low+ptweights(2)*finalA.high;
fprintf('PType aggregate _tplus1 (4): finalvalues a structure, the pooled lead at T-1 vs the ptype-weighted sum by hand, this should be zero: %.3e \n',abs(gather(P4.g(T-1))-byhand4))
fprintf('PType aggregate _tplus1 (4): and before T-1 it is the pooled aggregate of the next period, this should be zero: %.3e \n',max(abs(reshape(gather(P4.g(1:T-2)),1,[])-Apool(2:T-1))))

%% (5) Refusals, each by its message
err=zeros(1,5);
% (5a) the lead without its final value
try
    TransitionPath_InfHorz_PType(PricePath, ParamPathO, T, V_final_PT, AgentDist_initial_PT, n_d,n_a,n_z, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE2, Params_O, DiscountFactorParamNames, PTypeDistParamNames, rmfield(transpathoptionsE,'finalvalues'), simoptions, vfoptions);
catch ME
    err(1)=contains(ME.message,'is not in transpathoptions.finalvalues');
end
% (5b) finalvalues a structure without a field for every ptype
transpathoptions5=transpathoptionsE;
transpathoptions5.finalvalues.assets=struct('low',1);
try
    TransitionPath_InfHorz_PType(PricePath, ParamPathO, T, V_final_PT, AgentDist_initial_PT, n_d,n_a,n_z, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE2, Params_O, DiscountFactorParamNames, PTypeDistParamNames, transpathoptions5, simoptions, vfoptions);
catch ME
    err(2)=contains(ME.message,'needs a field for every permanent type, but it has none for high');
end
% (5c) finalvalues neither a number nor a structure
transpathoptions5.finalvalues.assets=[1,2,3];
try
    TransitionPath_InfHorz_PType(PricePath, ParamPathO, T, V_final_PT, AgentDist_initial_PT, n_d,n_a,n_z, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE2, Params_O, DiscountFactorParamNames, PTypeDistParamNames, transpathoptions5, simoptions, vfoptions);
catch ME
    err(3)=contains(ME.message,'must be a number (the pooled value in the final eqm) or a structure with a field for each permanent type');
end
% (5d) the lead of a per-ptype aggregate by its global name (assets_low)
GE5d.g=@(assets_low_tplus1,earnings) assets_low_tplus1*earnings;
Params_5d=Params_O; Params_5d.assets_low_tplus1=1;
try
    TransitionPath_InfHorz_PType(PricePath, ParamPathO, T, V_final_PT, AgentDist_initial_PT, n_d,n_a,n_z, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE5d, Params_5d, DiscountFactorParamNames, PTypeDistParamNames, transpathoptionsE, simoptions, vfoptions);
catch ME
    err(4)=contains(ME.message,'NEITHER a price, NOR a ParamPath parameter, NOR an aggregate');
end
% (5e) a FnsToEvaluate using the lead of an aggregate, with permanent types
FnsToEvaluate5=FnsToEvaluate; FnsToEvaluate5.x=@(aprime,a,z,assets_tplus1) assets_tplus1*a;
try
    TransitionPath_InfHorz_PType(PricePath, ParamPathO, T, V_final_PT, AgentDist_initial_PT, n_d,n_a,n_z, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate5, GE2, Params_O, DiscountFactorParamNames, PTypeDistParamNames, transpathoptionsE, simoptions, vfoptions);
catch ME
    err(5)=contains(ME.message,'FnsToEvaluate cannot use assets_tplus1');
end
fprintf('PType aggregate _tplus1 (5a): assets_tplus1 without transpathoptions.finalvalues.assets is refused, should be one: %i \n',err(1))
fprintf('PType aggregate _tplus1 (5b): finalvalues a structure without a field for every ptype is refused, should be one: %i \n',err(2))
fprintf('PType aggregate _tplus1 (5c): finalvalues neither a number nor a structure is refused, should be one: %i \n',err(3))
fprintf('PType aggregate _tplus1 (5d): the lead of a per-ptype aggregate by its global name (assets_low_tplus1) is refused, should be one: %i \n',err(4))
fprintf('PType aggregate _tplus1 (5e): a FnsToEvaluate using assets_tplus1 is refused with permanent types, should be one: %i \n',err(5))

output=struct();

end

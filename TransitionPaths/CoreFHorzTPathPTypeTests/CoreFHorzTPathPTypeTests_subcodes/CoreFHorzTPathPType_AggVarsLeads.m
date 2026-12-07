function output=CoreFHorzTPathPType_AggVarsLeads(T,PricePath,ParamPath,n_a,n_z,N_j,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames)
% _tplus1 of an aggregate in GeneralEqmEqns and intermediateEqns with permanent types (stage 6c), on the FHorz
% transition path. The FHorz counterpart of CoreInfHorzTPathPType_AggVarsLeads. WRITTEN 2026-12-08, before the first run.
% THE RULE: in a condition conditional on ptype (GEptype) assets_tplus1 is that ptype's aggregate in t+1, in a pooled
% condition or an intermediateEqn it is the pooled aggregate in t+1. At T-1 it is transpathoptions.finalvalues.assets: a
% number is the pooled value and every ptype's; a structure with a field per ptype gives each ptype's, and the pooled value
% is then their sum weighted by the ptype weights of period T.
% With transpathoptions.fastOLG=1 and =0:
%   (1) GEptype condition with assets_tplus1, two types (kappa_j differs) that do not interact: PType vs two solo solves
%       without permanent types (stage 6b), finalvalues a structure; price path and general eqm conditions, by ptype
%   (2) pooled condition with assets_tplus1 vs the pooled aggregate path shifted by hand (the evaluate-only probe),
%       finalvalues a number
%   (3) the same in an intermediateEqn
%   (4) finalvalues a structure: the pooled lead at T-1 is the ptype-weighted sum
% Then, once:
%   (5) refusals, each by its message
% Only z (no d, no e).

Names_i={'low','high'};
N_i=2;
n_d=0;
d_grid=[];
vfoptions=struct();
simoptions=struct();
jequaloneDist=zeros([n_a,n_z],'gpuArray');
jequaloneDist(1,ceil(n_z/2))=1;
ptweights=[0.7;0.3]; % low, high

ReturnFn=@(aprime,a,z,r,w,kappa_j,sigma,agej,Jr,pension) ReturnFn_nod_z_noe_nosemiz(aprime,a,z,r,w,kappa_j,sigma,agej,Jr,pension);
FnsToEvaluate.assets=@(aprime,a,z) a;
FnsToEvaluate.earnings=@(aprime,a,z,w,kappa_j) w*kappa_j*z;

Params_PT=Params;
Params_PT.kappa_j=struct();
Params_PT.kappa_j.low=Params.kappa_j;
Params_PT.kappa_j.high=1.4*Params.kappa_j;
PTypeDistParamNames={'ptweights_PPL'};
Params_PT.ptweights_PPL=ptweights;

V_final_PT=struct(); Policy_final_PT=struct(); AgentDist_initial_PT=struct();
Params_solo=cell(N_i,1);
for ii=1:N_i
    Params_solo{ii}=Params_PT;
    Params_solo{ii}.kappa_j=Params_PT.kappa_j.(Names_i{ii});
    Params_solo{ii}=rmfield(Params_solo{ii},'ptweights_PPL');
    Params_ii=Params_solo{ii};
    Params_ii.r=PricePath.r(1);
    Params_ii.w=ParamPath.w(1);
    [~,Policy_ii]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params_ii,DiscountFactorParamNames,[],vfoptions);
    AgentDist_initial_PT.(Names_i{ii})=StationaryDist_FHorz_Case1(jequaloneDist,AgeWeightParamNames,Policy_ii,n_d,n_a,n_z,N_j,pi_z,Params_ii,simoptions);
    Params_ii.r=PricePath.r(end);
    Params_ii.w=ParamPath.w(end);
    [V_final_PT.(Names_i{ii}),Policy_final_PT.(Names_i{ii})]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params_ii,DiscountFactorParamNames,[],vfoptions);
end
AgentDist_initial_PT.ptweights=ptweights;

finalA=struct('low',1.3,'high',0.7); % any values will do, they only have to differ from the path's own at T-1

PricePath_PT=struct();
PricePath_PT.r=struct('high',PricePath.r,'low',PricePath.r);
GE1.CapitalMarket=@(r,assets,assets_tplus1) r-0.02-0.005*(assets+assets_tplus1);
GE1U.CapitalMarket=@(r,assets) r-0.02-0.005*(assets+assets);
GE0.g=@(assets) assets;
GE2.g=@(assets_tplus1,earnings) assets_tplus1*earnings;
GE2O.g=@(Alead,earnings) Alead*earnings;
GE2U.g=@(assets,earnings) assets*earnings;
GE3.g=@(m) m;
GE4.g=@(assets_tplus1) assets_tplus1;

fastOLGopts=[1,0];
for ff=1:length(fastOLGopts)
    lab=sprintf('fastOLG=%i',fastOLGopts(ff));
    %% (1) GEptype condition with assets_tplus1: PType vs two solo solves
    transpathoptions=struct();
    transpathoptions.fastOLG=fastOLGopts(ff);
    transpathoptions.GEnewprice=3;
    transpathoptions.GEnewprice3.howtoupdate={'CapitalMarket','r',0,0.5};
    transpathoptions.GEptype={'CapitalMarket'};
    transpathoptions.maxiter=2;
    transpathoptions.verbose=0;
    transpathoptions.finalvalues.assets=finalA;
    [PricePath_GE,GEcondnPath_GE]=TransitionPath_Case1_FHorz_PType(PricePath_PT, ParamPath, T, V_final_PT, AgentDist_initial_PT, jequaloneDist, n_d, n_a, n_z, N_j, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE1, Params_PT, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptions, simoptions, vfoptions);
    [~,GEcondnPath_U]=TransitionPath_Case1_FHorz_PType(PricePath_PT, ParamPath, T, V_final_PT, AgentDist_initial_PT, jequaloneDist, n_d, n_a, n_z, N_j, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE1U, Params_PT, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptions, simoptions, vfoptions);
    transpathoptions_s=rmfield(transpathoptions,'GEptype');
    for ii=1:N_i
        nm=Names_i{ii};
        transpathoptions_s.finalvalues.assets=finalA.(nm);
        [PricePath_s,GEcondnPath_s]=TransitionPath_Case1_FHorz(PricePath, ParamPath, T, V_final_PT.(nm), AgentDist_initial_PT.(nm), jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE1, Params_solo{ii}, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions_s, simoptions, vfoptions);
        GEs=gather(GEcondnPath_s.CapitalMarket(:));
        GEp=gather(GEcondnPath_GE.CapitalMarket.(nm)(:));
        fprintf('FHorz PType aggregate _tplus1 (1) %s, type %s: assets_tplus1 in a GEptype condition, PType vs solo, PricePath r, this should be zero: %.3e \n',lab,nm,max(abs(gather(PricePath_GE.r.(nm)(:))-gather(PricePath_s.r(:)))))
        fprintf('FHorz PType aggregate _tplus1 (1) %s, type %s: assets_tplus1 in a GEptype condition, PType vs solo, GEcondnPath, this should be zero: %.3e \n',lab,nm,max(abs(GEp(1:T-1)-GEs(1:T-1))))
        fprintf('FHorz PType aggregate _tplus1 (1) %s, type %s: for scale, led vs unled, GEcondnPath, should NOT be zero: %.3e \n',lab,nm,max(abs(GEp(1:T-1)-reshape(gather(GEcondnPath_U.CapitalMarket.(nm)(1:T-1)),[],1))))
    end

    %% (2) pooled condition with assets_tplus1, finalvalues a number
    % The evaluate-only probe: a pooled condition, one interest rate common to both ptypes, factor 0 and maxiter=1
    transpathoptionsE=struct();
    transpathoptionsE.fastOLG=fastOLGopts(ff);
    transpathoptionsE.GEnewprice=3;
    transpathoptionsE.GEnewprice3.howtoupdate={'g','r',0,0};
    transpathoptionsE.maxiter=1;
    transpathoptionsE.verbose=0;
    [~,P0]=TransitionPath_Case1_FHorz_PType(PricePath, ParamPath, T, V_final_PT, AgentDist_initial_PT, jequaloneDist, n_d, n_a, n_z, N_j, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE0, Params_PT, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptionsE, simoptions, vfoptions);
    Apool=reshape(gather(P0.g),1,[]); % 1-by-(T-1), the pooled aggregate
    finalApool=1.1*Apool(T-1);
    transpathoptionsE.finalvalues.assets=finalApool;
    ParamPathO=ParamPath;
    ParamPathO.Alead=[Apool(2:T-1), finalApool, finalApool]; % period T is never read
    Params_O=Params_PT;
    Params_O.Alead=ParamPathO.Alead(1);
    [~,P2]=TransitionPath_Case1_FHorz_PType(PricePath, ParamPathO, T, V_final_PT, AgentDist_initial_PT, jequaloneDist, n_d, n_a, n_z, N_j, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE2, Params_O, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptionsE, simoptions, vfoptions);
    [~,P2O]=TransitionPath_Case1_FHorz_PType(PricePath, ParamPathO, T, V_final_PT, AgentDist_initial_PT, jequaloneDist, n_d, n_a, n_z, N_j, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE2O, Params_O, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptionsE, simoptions, vfoptions);
    [~,P2U]=TransitionPath_Case1_FHorz_PType(PricePath, ParamPathO, T, V_final_PT, AgentDist_initial_PT, jequaloneDist, n_d, n_a, n_z, N_j, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE2U, Params_O, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptionsE, simoptions, vfoptions);
    fprintf('FHorz PType aggregate _tplus1 (2) %s: pooled assets_tplus1 in a GE eqn vs the shifted pooled path, this should be zero: %.3e \n',lab,max(abs(gather(P2.g(:))-gather(P2O.g(:)))))
    fprintf('FHorz PType aggregate _tplus1 (2) %s: the same, period T-1 only (finalvalues a number), this should be zero: %.3e \n',lab,abs(gather(P2.g(T-1))-gather(P2O.g(T-1))))
    fprintf('FHorz PType aggregate _tplus1 (2) %s: for scale, assets_tplus1 vs assets, should NOT be zero: %.3e \n',lab,max(abs(gather(P2.g(:))-gather(P2U.g(:)))))

    %% (3) pooled assets_tplus1 in an intermediateEqn
    transpathoptions3=transpathoptionsE;
    transpathoptions3.intermediateEqns.m=@(assets_tplus1,w) assets_tplus1*w;
    [~,P3]=TransitionPath_Case1_FHorz_PType(PricePath, ParamPathO, T, V_final_PT, AgentDist_initial_PT, jequaloneDist, n_d, n_a, n_z, N_j, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE3, Params_O, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptions3, simoptions, vfoptions);
    transpathoptions3.intermediateEqns.m=@(Alead,w) Alead*w;
    [~,P3O]=TransitionPath_Case1_FHorz_PType(PricePath, ParamPathO, T, V_final_PT, AgentDist_initial_PT, jequaloneDist, n_d, n_a, n_z, N_j, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE3, Params_O, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptions3, simoptions, vfoptions);
    fprintf('FHorz PType aggregate _tplus1 (3) %s: pooled assets_tplus1 in an intermediateEqn vs the shifted pooled path, this should be zero: %.3e \n',lab,max(abs(gather(P3.g(:))-gather(P3O.g(:)))))

    %% (4) finalvalues a structure: the pooled lead at T-1 is the ptype-weighted sum
    transpathoptions4=transpathoptionsE;
    transpathoptions4.finalvalues.assets=finalA;
    [~,P4]=TransitionPath_Case1_FHorz_PType(PricePath, ParamPathO, T, V_final_PT, AgentDist_initial_PT, jequaloneDist, n_d, n_a, n_z, N_j, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE4, Params_O, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptions4, simoptions, vfoptions);
    byhand4=ptweights(1)*finalA.low+ptweights(2)*finalA.high;
    fprintf('FHorz PType aggregate _tplus1 (4) %s: finalvalues a structure, the pooled lead at T-1 vs the ptype-weighted sum by hand, this should be zero: %.3e \n',lab,abs(gather(P4.g(T-1))-byhand4))
    fprintf('FHorz PType aggregate _tplus1 (4) %s: and before T-1 it is the pooled aggregate of the next period, this should be zero: %.3e \n',lab,max(abs(reshape(gather(P4.g(1:T-2)),1,[])-Apool(2:T-1))))
end

%% (5) Refusals, each by its message (fastOLG=0, the last of the loop)
err=zeros(1,6);
% (5a) the lead without its final value
try
    TransitionPath_Case1_FHorz_PType(PricePath, ParamPathO, T, V_final_PT, AgentDist_initial_PT, jequaloneDist, n_d, n_a, n_z, N_j, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE2, Params_O, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, rmfield(transpathoptionsE,'finalvalues'), simoptions, vfoptions);
catch ME
    err(1)=contains(ME.message,'is not in transpathoptions.finalvalues');
end
% (5b) finalvalues a structure without a field for every ptype
transpathoptions5=transpathoptionsE;
transpathoptions5.finalvalues.assets=struct('low',1);
try
    TransitionPath_Case1_FHorz_PType(PricePath, ParamPathO, T, V_final_PT, AgentDist_initial_PT, jequaloneDist, n_d, n_a, n_z, N_j, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE2, Params_O, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptions5, simoptions, vfoptions);
catch ME
    err(2)=contains(ME.message,'needs a field for every permanent type, but it has none for high');
end
% (5c) finalvalues neither a number nor a structure
transpathoptions5.finalvalues.assets=[1,2,3];
try
    TransitionPath_Case1_FHorz_PType(PricePath, ParamPathO, T, V_final_PT, AgentDist_initial_PT, jequaloneDist, n_d, n_a, n_z, N_j, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE2, Params_O, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptions5, simoptions, vfoptions);
catch ME
    err(3)=contains(ME.message,'must be a number (the pooled value in the final eqm) or a structure with a field for each permanent type');
end
% (5d) the lead of a per-ptype aggregate by its global name (assets_low)
GE5d.g=@(assets_low_tplus1,earnings) assets_low_tplus1*earnings;
Params_5d=Params_O; Params_5d.assets_low_tplus1=1;
try
    TransitionPath_Case1_FHorz_PType(PricePath, ParamPathO, T, V_final_PT, AgentDist_initial_PT, jequaloneDist, n_d, n_a, n_z, N_j, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE5d, Params_5d, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptionsE, simoptions, vfoptions);
catch ME
    err(4)=contains(ME.message,'NEITHER a price, NOR a ParamPath parameter, NOR an aggregate');
end
% (5e) the lead of a CustomModelStats output, with permanent types
transpathoptions5e=transpathoptionsE;
transpathoptions5e.CustomModelStats=@(V,Policy,AgentDist,Parameters,FnsToEvaluate,n_d,n_a,n_z,N_j,d_grid,a_grid,z_gridvals_J,pi_z_J,transpathoptions,vfoptions,simoptions) struct('meana',0);
transpathoptions5e.CustomModelStatsNames={'meana'};
transpathoptions5e.finalvalues.meana=1;
GE5e.g=@(assets,meana_tplus1) assets+meana_tplus1;
Params_5e=Params_O; Params_5e.meana_tplus1=1;
try
    TransitionPath_Case1_FHorz_PType(PricePath, ParamPathO, T, V_final_PT, AgentDist_initial_PT, jequaloneDist, n_d, n_a, n_z, N_j, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GE5e, Params_5e, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptions5e, simoptions, vfoptions);
catch ME
    err(5)=contains(ME.message,'_tplus1 of a CustomModelStats output is not yet implemented for transition paths with permanent types');
end
% (5f) a FnsToEvaluate using the lead of an aggregate, in LifeCycleProfiles_TransPath_FHorz_Case1_PType
FnsToEvaluate5=FnsToEvaluate; FnsToEvaluate5.x=@(aprime,a,z,assets_tplus1) assets_tplus1*a;
transpathoptions_sa=struct();
[~,PolicyPath_PT]=ValueFnOnTransPath_Case1_FHorz_PType(PricePath_PT, ParamPath, T, V_final_PT, Policy_final_PT, Params_PT, n_d, n_a, n_z, N_j, Names_i, d_grid, a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFn, transpathoptions_sa, vfoptions);
AgentDistPath_PT=AgentDistOnTransPath_Case1_FHorz_PType(AgentDist_initial_PT, jequaloneDist, PricePath_PT, ParamPath, PolicyPath_PT, AgeWeightParamNames, PTypeDistParamNames,n_d,n_a,n_z,N_j,Names_i,pi_z, T,Params_PT, transpathoptions_sa, simoptions);
try
    LifeCycleProfiles_TransPath_FHorz_Case1_PType(FnsToEvaluate5, AgentDistPath_PT, PolicyPath_PT, PricePath_PT, ParamPath, Params_PT, T, n_d, n_a, n_z, N_j, Names_i, d_grid, a_grid,z_grid, transpathoptions_sa, simoptions);
catch ME
    err(6)=contains(ME.message,'FnsToEvaluate cannot use assets_tplus1');
end
fprintf('FHorz PType aggregate _tplus1 (5a): assets_tplus1 without transpathoptions.finalvalues.assets is refused, should be one: %i \n',err(1))
fprintf('FHorz PType aggregate _tplus1 (5b): finalvalues a structure without a field for every ptype is refused, should be one: %i \n',err(2))
fprintf('FHorz PType aggregate _tplus1 (5c): finalvalues neither a number nor a structure is refused, should be one: %i \n',err(3))
fprintf('FHorz PType aggregate _tplus1 (5d): the lead of a per-ptype aggregate by its global name (assets_low_tplus1) is refused, should be one: %i \n',err(4))
fprintf('FHorz PType aggregate _tplus1 (5e): the lead of a CustomModelStats output is refused with permanent types, should be one: %i \n',err(5))
fprintf('FHorz PType aggregate _tplus1 (5f): a FnsToEvaluate using assets_tplus1 is refused by LifeCycleProfiles_TransPath_PType, should be one: %i \n',err(6))

output=struct();

end

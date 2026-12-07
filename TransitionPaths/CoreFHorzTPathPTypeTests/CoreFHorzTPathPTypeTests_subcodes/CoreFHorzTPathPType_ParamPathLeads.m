function output=CoreFHorzTPathPType_ParamPathLeads(T,PricePath,ParamPath,n_a,n_z,N_j,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames)
% _tplus1 of a ParamPath parameter in FnsToEvaluate and GeneralEqmEqns with permanent types (stage 6a), on the FHorz
% transition path. The FHorz counterpart of CoreInfHorzTPathPType_ParamPathLeads. WRITTEN 2026-12-07, before the first run.
% Two types (kappa_j differs), each with its own interest rate and a general eqm condition conditional on ptype
% (GEptype), so the PType solve must equal two solo solves without permanent types.
%   w is a ParamPath parameter common to both types; bX is a ParamPath parameter by ptype (an N_i-by-T matrix).
%   The general eqm condition uses w_tplus1 and bX_tplus1, and a FnsToEvaluate uses bX_tplus1.
%   (1) shooting for maxiter=2, PType vs two solo solves, fastOLG=1 and 0: price path and general eqm conditions
%   (2) for scale, the same PType solve with the leads written as the parameters themselves differs
%   (3) EvalFnOnTransPath_AllStats_Case1_FHorz_PType and LifeCycleProfiles_TransPath_FHorz_Case1_PType with bX_tplus1 in a
%       FnsToEvaluate vs the same with the shift written by hand (bXlead, by ptype), by ptype
% Only z (no d, no e).

Names_i={'low','high'};
N_i=2;
n_d=0;
d_grid=[];
vfoptions=struct();
simoptions=struct();
jequaloneDist=zeros([n_a,n_z],'gpuArray');
jequaloneDist(1,ceil(n_z/2))=1;

ReturnFn=@(aprime,a,z,r,w,kappa_j,sigma,agej,Jr,pension) ReturnFn_nod_z_noe_nosemiz(aprime,a,z,r,w,kappa_j,sigma,agej,Jr,pension);
FnsToEvaluate.assets=@(aprime,a,z) a;
FnsToEvaluate.x=@(aprime,a,z,bX_tplus1) bX_tplus1*a;
GeneralEqmEqns.CapitalMarket=@(r,w_tplus1,bX_tplus1,assets,x) r-0.02-0.01*assets*w_tplus1+0.001*x*bX_tplus1;
FnsToEvaluateU.assets=FnsToEvaluate.assets;
FnsToEvaluateU.x=@(aprime,a,z,bX) bX*a;
GeneralEqmEqnsU.CapitalMarket=@(r,w,bX,assets,x) r-0.02-0.01*assets*w+0.001*x*bX;
FnsToEvaluateO.assets=FnsToEvaluate.assets;
FnsToEvaluateO.x=@(aprime,a,z,bXlead) bXlead*a;

bX=[1+0.1*sin((1:T)/5); 1-0.1*cos((1:T)/6)]; % N_i-by-T
ParamPathP=ParamPath;
ParamPathP.bX=bX;
ParamPathP.bXlead=[bX(:,2:T), bX(:,T)];

Params_PT=Params;
Params_PT.kappa_j=struct();
Params_PT.kappa_j.low=Params.kappa_j;
Params_PT.kappa_j.high=1.4*Params.kappa_j;
Params_PT.bX=1;
Params_PT.bXlead=1;
PTypeDistParamNames={'ptweights_PPL'};
Params_PT.ptweights_PPL=[0.7;0.3];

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
AgentDist_initial_PT.ptweights=[0.7;0.3];

PricePath_PT=struct();
PricePath_PT.r=struct('high',PricePath.r,'low',PricePath.r);

fastOLGopts=[1,0];
for ff=1:length(fastOLGopts)
    transpathoptions=struct();
    transpathoptions.fastOLG=fastOLGopts(ff);
    transpathoptions.GEnewprice=3;
    transpathoptions.GEnewprice3.howtoupdate={'CapitalMarket','r',0,0.5};
    transpathoptions.GEptype={'CapitalMarket'};
    transpathoptions.maxiter=2;
    transpathoptions.verbose=0;

    %% (1) PType vs two solo solves
    [PricePath_GE,GEcondnPath_GE]=TransitionPath_Case1_FHorz_PType(PricePath_PT, ParamPathP, T, V_final_PT, AgentDist_initial_PT, jequaloneDist, n_d, n_a, n_z, N_j, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params_PT, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptions, simoptions, vfoptions);
    transpathoptions_s=rmfield(transpathoptions,'GEptype');
    for ii=1:N_i
        nm=Names_i{ii};
        ParamPath_s=ParamPath;
        ParamPath_s.bX=bX(ii,:);
        [PricePath_s,GEcondnPath_s]=TransitionPath_Case1_FHorz(PricePath, ParamPath_s, T, V_final_PT.(nm), AgentDist_initial_PT.(nm), jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params_solo{ii}, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions_s, simoptions, vfoptions);
        GEs=gather(GEcondnPath_s.CapitalMarket(:));
        GEp=gather(GEcondnPath_GE.CapitalMarket.(nm)(:));
        fprintf('FHorz PType ParamPath _tplus1 (1) fastOLG=%i, type %s: w_tplus1 (common) and bX_tplus1 (by ptype), PType vs solo, PricePath r, this should be zero: %.3e \n',fastOLGopts(ff),nm,max(abs(gather(PricePath_GE.r.(nm)(:))-gather(PricePath_s.r(:)))))
        fprintf('FHorz PType ParamPath _tplus1 (1) fastOLG=%i, type %s: w_tplus1 (common) and bX_tplus1 (by ptype), PType vs solo, GEcondnPath, this should be zero: %.3e \n',fastOLGopts(ff),nm,max(abs(GEp(1:T-1)-GEs(1:T-1))))
    end
end

%% (2) for scale: the same PType solve without the leads (fastOLG=0, the last of the loop)
[PricePath_U,GEcondnPath_U]=TransitionPath_Case1_FHorz_PType(PricePath_PT, ParamPathP, T, V_final_PT, AgentDist_initial_PT, jequaloneDist, n_d, n_a, n_z, N_j, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluateU, GeneralEqmEqnsU, Params_PT, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptions, simoptions, vfoptions);
fprintf('FHorz PType ParamPath _tplus1 (2): for scale, led vs unled, GEcondnPath of both types, should NOT be zero: %.3e \n',max([max(abs(gather(GEcondnPath_GE.CapitalMarket.low(:))-gather(GEcondnPath_U.CapitalMarket.low(:)))),max(abs(gather(GEcondnPath_GE.CapitalMarket.high(:))-gather(GEcondnPath_U.CapitalMarket.high(:))))]))
fprintf('FHorz PType ParamPath _tplus1 (2): for scale, led vs unled, PricePath r of both types, should NOT be zero: %.3e \n',max([max(abs(gather(PricePath_GE.r.low(:))-gather(PricePath_U.r.low(:)))),max(abs(gather(PricePath_GE.r.high(:))-gather(PricePath_U.r.high(:))))]))

%% (3) EvalFnOnTransPath_AllStats_Case1_FHorz_PType and LifeCycleProfiles_TransPath_FHorz_Case1_PType, by ptype
transpathoptions_sa=struct();
[~,PolicyPath_PT]=ValueFnOnTransPath_Case1_FHorz_PType(PricePath_PT, ParamPathP, T, V_final_PT, Policy_final_PT, Params_PT, n_d, n_a, n_z, N_j, Names_i, d_grid, a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFn, transpathoptions_sa, vfoptions);
AgentDistPath_PT=AgentDistOnTransPath_Case1_FHorz_PType(AgentDist_initial_PT, jequaloneDist, PricePath_PT, ParamPathP, PolicyPath_PT, AgeWeightParamNames, PTypeDistParamNames,n_d,n_a,n_z,N_j,Names_i,pi_z, T,Params_PT, transpathoptions_sa, simoptions);
AllStats_L=EvalFnOnTransPath_AllStats_Case1_FHorz_PType(FnsToEvaluate, AgentDistPath_PT, PolicyPath_PT, PricePath_PT, ParamPathP, Params_PT, T, n_d, n_a, n_z, N_j, Names_i, d_grid, a_grid,z_grid, transpathoptions_sa, simoptions);
AllStats_O=EvalFnOnTransPath_AllStats_Case1_FHorz_PType(FnsToEvaluateO, AgentDistPath_PT, PolicyPath_PT, PricePath_PT, ParamPathP, Params_PT, T, n_d, n_a, n_z, N_j, Names_i, d_grid, a_grid,z_grid, transpathoptions_sa, simoptions);
AllStats_U=EvalFnOnTransPath_AllStats_Case1_FHorz_PType(FnsToEvaluateU, AgentDistPath_PT, PolicyPath_PT, PricePath_PT, ParamPathP, Params_PT, T, n_d, n_a, n_z, N_j, Names_i, d_grid, a_grid,z_grid, transpathoptions_sa, simoptions);
LCP_L=LifeCycleProfiles_TransPath_FHorz_Case1_PType(FnsToEvaluate, AgentDistPath_PT, PolicyPath_PT, PricePath_PT, ParamPathP, Params_PT, T, n_d, n_a, n_z, N_j, Names_i, d_grid, a_grid,z_grid, transpathoptions_sa, simoptions);
LCP_O=LifeCycleProfiles_TransPath_FHorz_Case1_PType(FnsToEvaluateO, AgentDistPath_PT, PolicyPath_PT, PricePath_PT, ParamPathP, Params_PT, T, n_d, n_a, n_z, N_j, Names_i, d_grid, a_grid,z_grid, transpathoptions_sa, simoptions);
for ii=1:N_i
    nm=Names_i{ii};
    fprintf('FHorz PType ParamPath _tplus1 (3), type %s: EvalFnOnTransPath_AllStats_PType, the Mean of x with bX_tplus1 vs with the shifted path, this should be zero: %.3e \n',nm,max(abs(gather(AllStats_L.x.(nm).Mean(:))-gather(AllStats_O.x.(nm).Mean(:)))))
    fprintf('FHorz PType ParamPath _tplus1 (3), type %s: for scale, the Mean of x with bX_tplus1 vs with bX, should NOT be zero: %.3e \n',nm,max(abs(gather(AllStats_L.x.(nm).Mean(:))-gather(AllStats_U.x.(nm).Mean(:)))))
    fprintf('FHorz PType ParamPath _tplus1 (3), type %s: LifeCycleProfiles_TransPath_PType, the Mean of x with bX_tplus1 vs with the shifted path, this should be zero: %.3e \n',nm,max([max(abs(gather(LCP_L.x.(nm).initialages.Mean(:))-gather(LCP_O.x.(nm).initialages.Mean(:)))),max(abs(gather(LCP_L.x.(nm).bornduringtranstion.Mean(:))-gather(LCP_O.x.(nm).bornduringtranstion.Mean(:))))]))
end

%% (4) Refusals of _tplus1 of an aggregate with permanent types (GE eqns: until stage 6c; FnsToEvaluate: always)
errR=zeros(1,2);
GeneralEqmEqnsR.CapitalMarket=@(r,assets_tplus1) r-0.02-0.01*assets_tplus1;
transpathoptionsR=transpathoptions;
transpathoptionsR.finalvalues.assets=1;
try
    TransitionPath_Case1_FHorz_PType(PricePath_PT, ParamPathP, T, V_final_PT, AgentDist_initial_PT, jequaloneDist, n_d, n_a, n_z, N_j, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluateU, GeneralEqmEqnsR, Params_PT, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptionsR, simoptions, vfoptions);
catch ME
    errR(1)=contains(ME.message,'_tplus1 of an aggregate is not yet implemented for transition paths with permanent types');
end
FnsToEvaluateR=FnsToEvaluateU;
FnsToEvaluateR.y=@(aprime,a,z,assets_tplus1) assets_tplus1*a;
try
    EvalFnOnTransPath_AllStats_Case1_FHorz_PType(FnsToEvaluateR, AgentDistPath_PT, PolicyPath_PT, PricePath_PT, ParamPathP, Params_PT, T, n_d, n_a, n_z, N_j, Names_i, d_grid, a_grid,z_grid, transpathoptions_sa, simoptions);
catch ME
    errR(2)=contains(ME.message,'FnsToEvaluate cannot use assets_tplus1');
end
fprintf('FHorz PType aggregate _tplus1 (4): assets_tplus1 in the GE eqns is refused with permanent types, should be one: %i \n',errR(1))
fprintf('FHorz PType aggregate _tplus1 (4): a FnsToEvaluate using assets_tplus1 is refused by EvalFnOnTransPath_AllStats_PType, should be one: %i \n',errR(2))

output=struct();

end

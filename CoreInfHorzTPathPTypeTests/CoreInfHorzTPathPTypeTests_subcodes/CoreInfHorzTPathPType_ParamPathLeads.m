function output=CoreInfHorzTPathPType_ParamPathLeads(T,PricePath,ParamPath,n_a,n_z,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames)
% _tplus1 of a ParamPath parameter in FnsToEvaluate and GeneralEqmEqns with permanent types (stage 6a), on the InfHorz
% transition path. WRITTEN 2026-12-07, before the first run.
% Two types (sigma differs), each with its own interest rate and a general eqm condition conditional on ptype
% (GEptype), so the types do not interact and the PType solve must equal two solo solves without permanent types.
%   w is a ParamPath parameter common to both types; bX is a ParamPath parameter by ptype (an N_i-by-T matrix).
%   The general eqm condition uses w_tplus1 and bX_tplus1 (set in the general eqm loop, in Parameters and Parameters_ii),
%   and a FnsToEvaluate uses bX_tplus1 (set in each ptype's own forward iteration).
%   (1) shooting for maxiter=2, PType vs two solo solves: price path and general eqm conditions, by ptype
%   (2) for scale, the same PType solve with the leads written as the parameters themselves differs
% Only z (no d, no e).

Names_i={'low','high'};
N_i=2;
n_d=0;
d_grid=[];
vfoptions=struct();
simoptions=struct();

ReturnFn=@(aprime,a,z,r,w,sigma) ReturnFn_nod_z_noe_nosemiz(aprime,a,z,r,w,sigma);
FnsToEvaluate.assets=@(aprime,a,z) a;
FnsToEvaluate.x=@(aprime,a,z,bX_tplus1) bX_tplus1*a;
GeneralEqmEqns.CapitalMarket=@(r,w_tplus1,bX_tplus1,assets,x) r-0.02-0.01*assets*w_tplus1+0.001*x*bX_tplus1;
FnsToEvaluateU.assets=FnsToEvaluate.assets;
FnsToEvaluateU.x=@(aprime,a,z,bX) bX*a;
GeneralEqmEqnsU.CapitalMarket=@(r,w,bX,assets,x) r-0.02-0.01*assets*w+0.001*x*bX;

bX=[1+0.1*sin((1:T)/5); 1-0.1*cos((1:T)/6)]; % N_i-by-T
ParamPathP=ParamPath;
ParamPathP.bX=bX;

Params_PT=Params;
Params_PT.sigma=struct();
Params_PT.sigma.low=2;
Params_PT.sigma.high=3;
Params_PT.bX=1;
Params_PT.bX_tplus1=1;
Params_PT.w_tplus1=Params.w;
PTypeDistParamNames={'ptweights_PPL'};
Params_PT.ptweights_PPL=[0.7;0.3];

V_final_PT=struct(); AgentDist_initial_PT=struct();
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
    V_final_PT.(Names_i{ii})=ValueFnIter_InfHorz(n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params_ii,DiscountFactorParamNames,[],vfoptions);
end
AgentDist_initial_PT.ptweights=[0.7;0.3];

PricePath_PT=struct();
PricePath_PT.r=struct('high',PricePath.r,'low',PricePath.r);

transpathoptions=struct();
transpathoptions.GEnewprice=3;
transpathoptions.GEnewprice3.howtoupdate={'CapitalMarket','r',0,0.5};
transpathoptions.GEptype={'CapitalMarket'};
transpathoptions.maxiter=2;
transpathoptions.verbose=0;

%% (1) PType vs two solo solves
[PricePath_GE,GEcondnPath_GE]=TransitionPath_InfHorz_PType(PricePath_PT, ParamPathP, T, V_final_PT, AgentDist_initial_PT, n_d,n_a,n_z, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params_PT, DiscountFactorParamNames, PTypeDistParamNames, transpathoptions, simoptions, vfoptions);
transpathoptions_s=rmfield(transpathoptions,'GEptype');
for ii=1:N_i
    nm=Names_i{ii};
    ParamPath_s=ParamPath;
    ParamPath_s.bX=bX(ii,:);
    [PricePath_s,GEcondnPath_s]=TransitionPath_InfHorz(PricePath, ParamPath_s, T, V_final_PT.(nm), AgentDist_initial_PT.(nm), n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params_solo{ii}, DiscountFactorParamNames, transpathoptions_s, simoptions, vfoptions, []);
    GEs=gather(GEcondnPath_s.CapitalMarket(:));
    GEp=gather(GEcondnPath_GE.CapitalMarket.(nm)(:));
    fprintf('PType ParamPath _tplus1 (1), type %s: w_tplus1 (common) and bX_tplus1 (by ptype), PType vs solo, PricePath r, this should be zero: %.3e \n',nm,max(abs(gather(PricePath_GE.r.(nm)(:))-gather(PricePath_s.r(:)))))
    fprintf('PType ParamPath _tplus1 (1), type %s: w_tplus1 (common) and bX_tplus1 (by ptype), PType vs solo, GEcondnPath, this should be zero: %.3e \n',nm,max(abs(GEp(1:T-1)-GEs(1:T-1))))
end

%% (2) for scale: the same PType solve without the leads
[PricePath_U,GEcondnPath_U]=TransitionPath_InfHorz_PType(PricePath_PT, ParamPathP, T, V_final_PT, AgentDist_initial_PT, n_d,n_a,n_z, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluateU, GeneralEqmEqnsU, Params_PT, DiscountFactorParamNames, PTypeDistParamNames, transpathoptions, simoptions, vfoptions);
fprintf('PType ParamPath _tplus1 (2): for scale, led vs unled, GEcondnPath of both types, should NOT be zero: %.3e \n',max([max(abs(gather(GEcondnPath_GE.CapitalMarket.low(:))-gather(GEcondnPath_U.CapitalMarket.low(:)))),max(abs(gather(GEcondnPath_GE.CapitalMarket.high(:))-gather(GEcondnPath_U.CapitalMarket.high(:))))]))
fprintf('PType ParamPath _tplus1 (2): for scale, led vs unled, PricePath r of both types, should NOT be zero: %.3e \n',max([max(abs(gather(PricePath_GE.r.low(:))-gather(PricePath_U.r.low(:)))),max(abs(gather(PricePath_GE.r.high(:))-gather(PricePath_U.r.high(:))))]))

%% (3) Refusal of _tplus1 of an aggregate in the GE eqns with permanent types (until stage 6c)
errR=0;
GeneralEqmEqnsR.CapitalMarket=@(r,assets_tplus1) r-0.02-0.01*assets_tplus1;
transpathoptionsR=transpathoptions;
transpathoptionsR.finalvalues.assets=1;
try
    TransitionPath_InfHorz_PType(PricePath_PT, ParamPathP, T, V_final_PT, AgentDist_initial_PT, n_d,n_a,n_z, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluateU, GeneralEqmEqnsR, Params_PT, DiscountFactorParamNames, PTypeDistParamNames, transpathoptionsR, simoptions, vfoptions);
catch ME
    errR=contains(ME.message,'_tplus1 of an aggregate is not yet implemented for transition paths with permanent types');
end
fprintf('PType aggregate _tplus1 (3): assets_tplus1 in the GE eqns is refused with permanent types, should be one: %i \n',errR)

output=struct();

end

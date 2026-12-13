function output=UncertainTPathFHorz_LocalSearchSemiz(T,PricePath,ParamPath,n_d_semiz,n_d2_semiz,n_a,n_z,N_j,d_grid_semiz,d2_grid_semiz,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,transpathoptionsbaseline,vfoptionsbaseline,simoptionsbaseline)
% Local search with a semi-exogenous state on the FHorz tree. Written 2026-12-02, before the first run.
% The semiz port of UncertainTPathFHorz_LocalSearch (part 12), on the model of UncertainTPathFHorz_Semiz (part 13):
% semiz is employment, the binary d2 is search effort, the Cobb-Douglas firm (N is the labour of the employed), and
% the absorbing fall in the job finding rate (probfindjob halved in S=2, possible from period 3 to 6, probability 1/4
% each period). The reference is CONDITIONAL ON (d1,d2), as in TransitionPath_Case1_FHorz.
%   (a) shooting with local search against shooting without: both converged, the same prices to 10*toleranceGEprices;
%       restricted sweeps were taken and certified; the summary V and Policy are those of ValueFnOnUncertainTransPath_FHorz
%       with no local search at the returned prices, exactly
%   (b) Anderson with local search: the same
%   (c) transpathoptions.fastOLG=2 with local search, shooting: the same, against (a)
%   (d) ValueFnOnUncertainTransPath_FHorz on its own, given prices: localsearch=1 is ignored with a warning (the same V
%       as 0, exactly); localsearch=2 forces a stay-put window, on a single history exactly ValueFnOnTransPath_Case1_FHorz
%       with localsearch=2, and different from the unrestricted V (the restriction has teeth)
%   (e) the INTERNAL reference option of ValueFnOnTransPath_Case1_FHorz with a semi-exogenous state, given prices, for
%       nod1 z (fastOLG 0, 1, 2), d1 z (fastOLG 0, 1: N_dref=N_d1*N_d2) and nod1 noz (fastOLG 0, 1): a seed sweep
%       builds a reference of N_d1*N_d2 rows; a restricted sweep at the same prices centred on it is the unrestricted
%       answer exactly, moves no reference, and hits no window edge. The DISCRIMINATOR for fastOLG=2: the slowOLG seed of
%       fastOLG=0, not converted to the fastOLG layout, moves it
%   (f) fastOLG=2 with lowmemory=1 (refused until 2026-12-09): the same solve as (c), exactly
% Shooting stops at a tolerance, so two solves of the same model are held to 10 times toleranceGEprices.

n_semiz=vfoptionsbaseline.n_semiz;
vfoptions=struct();
vfoptions.n_semiz=vfoptionsbaseline.n_semiz;
vfoptions.semiz_grid=vfoptionsbaseline.semiz_grid;
vfoptions.SemiExoStateFn=vfoptionsbaseline.SemiExoStateFn;
simoptionsS=struct();
simoptionsS.n_semiz=simoptionsbaseline.n_semiz;
simoptionsS.semiz_grid=simoptionsbaseline.semiz_grid;
simoptionsS.SemiExoStateFn=simoptionsbaseline.SemiExoStateFn;

n_d=n_d2_semiz; d_grid=d2_grid_semiz;
simoptions=simoptionsS;
simoptions.d_grid=d_grid;
N_a=prod(n_a); N_z=prod(n_z);
NV=N_a*n_semiz*N_z*N_j;
jequaloneDist=zeros([n_a,n_semiz,n_z]);
jequaloneDist(1,1,ceil(n_z/2))=1;
ReturnFn=@(d2,aprime,a,semiz,z,r,w,kappa_j,sigma,agej,Jr,pension,uempbenefit,searcheffortcost) ReturnFn_nod1_z_noe_semiz(d2,aprime,a,semiz,z,r,w,kappa_j,sigma,agej,Jr,pension,uempbenefit,searcheffortcost);
heteroagentoptions=struct();
heteroagentoptions.verbose=0;
pfS=[Params.probfindjob; 0.5*Params.probfindjob]; % S=2 has a lower job finding rate

%% The general eqm model, as UncertainTPathFHorz_Semiz (d)
ParamsGE=Params;
ParamsGE.firmalpha=0.36;
ParamsGE.firmdelta=0.05;
ParamsGE.firmA=0.5;
FnsToEvaluate.K=@(d2,aprime,a,semiz,z) a;
FnsToEvaluate.N=@(d2,aprime,a,semiz,z,kappa_j) kappa_j*z*semiz;
GeneralEqmEqns.CapitalMarket=@(r,K,N,firmalpha,firmdelta,firmA) r-(firmalpha*firmA*(K^(firmalpha-1))*(N^(1-firmalpha))-firmdelta);
GeneralEqmEqns.LabourMarket=@(w,K,N,firmalpha,firmA) w-((1-firmalpha)*firmA*(K^firmalpha)*(N^(-firmalpha)));
[p_eqm,~,GEcondns]=HeteroAgentStationaryEqm_Case1_FHorz(jequaloneDist,AgeWeightParamNames,n_d,n_a,n_z,N_j,0,pi_z,d_grid,a_grid,z_grid,ReturnFn,FnsToEvaluate,GeneralEqmEqns,ParamsGE,DiscountFactorParamNames,[],[],[],{'r','w'},heteroagentoptions,simoptions,vfoptions);
fprintf('Uncertain FHorz LS semiz: initial stationary eqm r=%2.8f, w=%2.8f, conditions %.3e %.3e \n',p_eqm.r,p_eqm.w,GEcondns.CapitalMarket,GEcondns.LabourMarket)
ParamsGE.r=p_eqm.r;
ParamsGE.w=p_eqm.w;
[~,Policy_init]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,ParamsGE,DiscountFactorParamNames,[],vfoptions);
AgentDist_initial=StationaryDist_FHorz_Case1(jequaloneDist,AgeWeightParamNames,Policy_init,n_d,n_a,n_z,N_j,pi_z,ParamsGE,simoptions);
Params2=ParamsGE; Params2.probfindjob=pfS(2);
[~,~,GEcondns2]=HeteroAgentStationaryEqm_Case1_FHorz(jequaloneDist,AgeWeightParamNames,n_d,n_a,n_z,N_j,0,pi_z,d_grid,a_grid,z_grid,ReturnFn,FnsToEvaluate,GeneralEqmEqns,Params2,DiscountFactorParamNames,[],[],[],{'r','w'},heteroagentoptions,simoptions,vfoptions);
GEfloor=max([abs(GEcondns.CapitalMarket),abs(GEcondns.LabourMarket),abs(GEcondns2.CapitalMarket),abs(GEcondns2.LabourMarket)]);
fprintf('Uncertain FHorz LS semiz: both stationary eqms are solved to 2e-3, so the path tolerance below is meaningful, should be one: %i \n',GEfloor<=2e-3)

howtoupdate={'CapitalMarket','r',0,0.1; 'LabourMarket','w',0,0.1};
transpathoptions=transpathoptionsbaseline;
transpathoptions.GEnewprice=3;
transpathoptions.GEnewprice3.howtoupdate=howtoupdate;
transpathoptions.maxiter=1000;
transpathoptions.verbose=0;
transpathoptions.toleranceGEprices=10^(-4);
transpathoptions.toleranceGEcondns=max(5*GEfloor,10^(-4));
tolP=transpathoptions.toleranceGEprices;
tolC=transpathoptions.toleranceGEcondns;
fprintf('Uncertain FHorz LS semiz: toleranceGEprices %.3e, toleranceGEcondns %.3e \n',tolP,tolC)
PricePathShaper.r=min((1:1:T)/20,1);
PricePathShaper.w=min((1:1:T)/20,1);

clear ParamPathC
ParamPathC.probfindjob=pfS*ones(1,T);
pi_SC=[0.75,0.25;0,1]; T1=2; T2=5;

vfoptionsLS=vfoptions;
vfoptionsLS.localsearch=1;
vfoptionsLS.nlocalsearch=3;

%% (a) Shooting, without and with local search
[PricePathTreeA0,SummaryA0]=UncertainTransitionPath_FHorz(PricePathShaper, ParamPathC, T, T1, T2, pi_SC, 1, AgentDist_initial, jequaloneDist, n_d,n_a,n_z,N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns, GeneralEqmEqns, ParamsGE, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions, simoptions, vfoptions, heteroagentoptions);
[PricePathTreeA,SummaryA]=UncertainTransitionPath_FHorz(PricePathShaper, ParamPathC, T, T1, T2, pi_SC, 1, AgentDist_initial, jequaloneDist, n_d,n_a,n_z,N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns, GeneralEqmEqns, ParamsGE, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions, simoptions, vfoptionsLS, heteroagentoptions);
TreeC=SummaryA.Tree;
nNodesC=TreeC.nNodes;
fprintf('Uncertain FHorz LS semiz (a): %i histories, both converged before maxiter, should be one: %i \n',TreeC.nHist,SummaryA0.iterations<transpathoptions.maxiter && SummaryA.iterations<transpathoptions.maxiter)
diffA=max([max(abs(PricePathTreeA.r-PricePathTreeA0.r)),max(abs(PricePathTreeA.w-PricePathTreeA0.w))]);
fprintf('Uncertain FHorz LS semiz (a): with and without local search, the same prices within 10*toleranceGEprices, should be one: %i \n',diffA<=10*tolP)
fprintf('Uncertain FHorz LS semiz (a): for information, that difference is %.3e; %i iterations without, %i with \n',diffA,SummaryA0.iterations,SummaryA.iterations)
fprintf('Uncertain FHorz LS semiz (a): restricted sweeps were taken, should be one: %i \n',SummaryA.localsearch.nrestricted>0)
fprintf('Uncertain FHorz LS semiz (a): and certified by at least one standard sweep, should be one: %i \n',SummaryA.localsearch.nverify>=1)
fprintf('Uncertain FHorz LS semiz (a): the last sweep was a standard one, should be one: %i \n',SummaryA.localsearch.lastsweeprestricted==0)
V_finalC=struct('S1',SummaryA.finaleqm.S1.V_final,'S2',SummaryA.finaleqm.S2.V_final);
Policy_finalC=struct('S1',SummaryA.finaleqm.S1.Policy_final,'S2',SummaryA.finaleqm.S2.Policy_final);
[VhandA,PhandA]=ValueFnOnUncertainTransPath_FHorz(PricePathTreeA, ParamPathC, T, T1, T2, pi_SC, 1, V_finalC, Policy_finalC, ParamsGE, n_d,n_a,n_z,N_j, d_grid,a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFn, transpathoptions, vfoptions);
VhandA=gather(reshape(VhandA,[NV,nNodesC])); VA=gather(reshape(SummaryA.VPathTree,[NV,nNodesC]));
dd=abs(VhandA-VA); dd(VhandA==VA)=0; dd(isnan(dd))=Inf;
fprintf('Uncertain FHorz LS semiz (a): the summary V is the unrestricted V at the returned prices, this should be zero: %.3e \n',max(dd,[],'all'))
fprintf('Uncertain FHorz LS semiz (a): and the summary Policy, this should be zero: %.3e \n',max(abs(gather(PhandA(:))-gather(SummaryA.PolicyPathTree(:)))))

%% (b) Anderson with local search
transpathoptionsA=rmfield(transpathoptions,'GEnewprice3');
transpathoptionsA.GEnewprice=2;
transpathoptionsA.GEnewprice2.howtoupdate=howtoupdate;
transpathoptionsA.maxiter=200;
[PricePathTreeB,SummaryB]=UncertainTransitionPath_FHorz(PricePathShaper, ParamPathC, T, T1, T2, pi_SC, 1, AgentDist_initial, jequaloneDist, n_d,n_a,n_z,N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns, GeneralEqmEqns, ParamsGE, DiscountFactorParamNames, AgeWeightParamNames, transpathoptionsA, simoptions, vfoptionsLS, heteroagentoptions);
fprintf('Uncertain FHorz LS semiz (b): Anderson with local search converged, should be one: %i \n',SummaryB.GEcondnDist<=tolC)
fprintf('Uncertain FHorz LS semiz (b): and was certified by at least one unrestricted sweep, should be one: %i \n',SummaryB.localsearch.nverify>=1)
[VhandB,PhandB]=ValueFnOnUncertainTransPath_FHorz(PricePathTreeB, ParamPathC, T, T1, T2, pi_SC, 1, V_finalC, Policy_finalC, ParamsGE, n_d,n_a,n_z,N_j, d_grid,a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFn, transpathoptions, vfoptions);
VhandB=gather(reshape(VhandB,[NV,nNodesC])); VB=gather(reshape(SummaryB.VPathTree,[NV,nNodesC]));
dd=abs(VhandB-VB); dd(VhandB==VB)=0; dd(isnan(dd))=Inf;
fprintf('Uncertain FHorz LS semiz (b): the summary V is the unrestricted V at the returned prices, this should be zero: %.3e \n',max(dd,[],'all'))
fprintf('Uncertain FHorz LS semiz (b): and the summary Policy, this should be zero: %.3e \n',max(abs(gather(PhandB(:))-gather(SummaryB.PolicyPathTree(:)))))
fprintf('Uncertain FHorz LS semiz (b): for information, Anderson with local search vs shooting without differ by %.3e, after %i Anderson iterations \n',max([max(abs(PricePathTreeB.r-PricePathTreeA0.r)),max(abs(PricePathTreeB.w-PricePathTreeA0.w))]),SummaryB.iterations)

%% (c) transpathoptions.fastOLG=2 with local search, shooting
transpathoptions2=transpathoptions;
transpathoptions2.fastOLG=2;
[PricePathTreeC2,SummaryC2]=UncertainTransitionPath_FHorz(PricePathShaper, ParamPathC, T, T1, T2, pi_SC, 1, AgentDist_initial, jequaloneDist, n_d,n_a,n_z,N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns, GeneralEqmEqns, ParamsGE, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions2, simoptions, vfoptionsLS, heteroagentoptions);
fprintf('Uncertain FHorz LS semiz (c): fastOLG=2 converged before maxiter, with restricted sweeps certified, should be one: %i \n',SummaryC2.iterations<transpathoptions.maxiter && SummaryC2.localsearch.nrestricted>0 && SummaryC2.localsearch.nverify>=1)
diffC2=max([max(abs(PricePathTreeC2.r-PricePathTreeA.r)),max(abs(PricePathTreeC2.w-PricePathTreeA.w))]);
fprintf('Uncertain FHorz LS semiz (c): fastOLG=2 vs the default layout, both with local search, the same prices within 10*toleranceGEprices, should be one: %i \n',diffC2<=10*tolP)
fprintf('Uncertain FHorz LS semiz (c): for information, that difference is %.3e, after %i iterations \n',diffC2,SummaryC2.iterations)
VhandC2=ValueFnOnUncertainTransPath_FHorz(PricePathTreeC2, ParamPathC, T, T1, T2, pi_SC, 1, V_finalC, Policy_finalC, ParamsGE, n_d,n_a,n_z,N_j, d_grid,a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFn, transpathoptions, vfoptions);
VhandC2=gather(reshape(VhandC2,[NV,nNodesC])); VC2=gather(reshape(SummaryC2.VPathTree,[NV,nNodesC]));
dd=abs(VhandC2-VC2); dd(VhandC2==VC2)=0; dd(isnan(dd))=Inf;
fprintf('Uncertain FHorz LS semiz (c): the summary V is the unrestricted V at the returned prices, this should be zero: %.3e \n',max(dd,[],'all'))

%% Given prices, for (d): the parent bank's path, probfindjob depending on S
V_finalU=struct(); Policy_finalU=struct();
for SS=1:2
    ParamsS=Params; ParamsS.r=PricePath.r(T); ParamsS.w=ParamPath.w(T); ParamsS.probfindjob=pfS(SS);
    [V_finalU.(['S',num2str(SS)]),Policy_finalU.(['S',num2str(SS)])]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,ParamsS,DiscountFactorParamNames,[],vfoptions);
end
clear PricePathU ParamPathU
PricePathU.r=PricePath.r;
ParamPathU.w=ParamPath.w;
ParamPathU.probfindjob=pfS*ones(1,T);

%% (d) ValueFnOnUncertainTransPath_FHorz on its own
VU0=ValueFnOnUncertainTransPath_FHorz(PricePathU, ParamPathU, T, T1, T2, pi_SC, 1, V_finalU, Policy_finalU, Params, n_d,n_a,n_z,N_j, d_grid,a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFn, transpathoptionsbaseline, vfoptions);
vfo1=vfoptions; vfo1.localsearch=1; vfo1.nlocalsearch=1;
lastwarn('');
warning('off','all'); % lastwarn still records it; keeps the diary readable
VU1=ValueFnOnUncertainTransPath_FHorz(PricePathU, ParamPathU, T, T1, T2, pi_SC, 1, V_finalU, Policy_finalU, Params, n_d,n_a,n_z,N_j, d_grid,a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFn, transpathoptionsbaseline, vfo1);
warning('on','all');
warnmsg=lastwarn;
fprintf('Uncertain FHorz LS semiz (d): localsearch=1 is ignored with a warning, should be one: %i \n',contains(warnmsg,'vfoptions.localsearch=1 is IGNORED here'))
fprintf('Uncertain FHorz LS semiz (d): and the V is the unrestricted one, this should be zero: %.3e \n',max(abs(gather(VU1(:))-gather(VU0(:)))))
% localsearch=2, a stay-put window of one point either side, on a single history (a sure switch in period 2)
pi_SA=[0,1;0,1];
vfo2=vfoptions; vfo2.localsearch=2; vfo2.nlocalsearch=1;
VUA2=ValueFnOnUncertainTransPath_FHorz(PricePathU, ParamPathU, T, 1, 1, pi_SA, 1, V_finalU, Policy_finalU, Params, n_d,n_a,n_z,N_j, d_grid,a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFn, transpathoptionsbaseline, vfo2);
VUA0=ValueFnOnUncertainTransPath_FHorz(PricePathU, ParamPathU, T, 1, 1, pi_SA, 1, V_finalU, Policy_finalU, Params, n_d,n_a,n_z,N_j, d_grid,a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFn, transpathoptionsbaseline, vfoptions);
clear ParamPathD
ParamPathD.w=ParamPath.w;
ParamPathD.probfindjob=[pfS(1),pfS(2)*ones(1,T-1)];
VD2=ValueFnOnTransPath_Case1_FHorz(PricePath, ParamPathD, T, V_finalU.S2, Policy_finalU.S2, Params, n_d,n_a,n_z,N_j, d_grid,a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFn, transpathoptionsbaseline, vfo2);
VUA2=gather(reshape(VUA2,[NV,T])); VUA0=gather(reshape(VUA0,[NV,T])); VD2=gather(reshape(VD2,[NV,T]));
dd=abs(VUA2-VD2); dd(VUA2==VD2)=0; dd(isnan(dd))=Inf;
fprintf('Uncertain FHorz LS semiz (d): localsearch=2 on a single history is ValueFnOnTransPath_Case1_FHorz with localsearch=2, this should be zero: %.3e \n',max(dd,[],'all'))
dd=abs(VUA2-VUA0); dd(VUA2==VUA0)=0; dd(isnan(dd))=0;
fprintf('Uncertain FHorz LS semiz (d): for scale, the stay-put window differs from the unrestricted V by, should NOT be zero: %.3e \n',max(dd,[],'all'))

%% (e) The internal reference option of ValueFnOnTransPath_Case1_FHorz with a semi-exogenous state
casenames={'nod1 z','nod1 z','nod1 z','d1 z','d1 z','nod1 noz','nod1 noz'};
fastOLGcases=[0,1,2,0,1,0,1];
nE=length(casenames);
errVE=zeros(1,nE); errPE=zeros(1,nE); okE=zeros(1,nE); rowsE=zeros(1,nE); seedrefs=cell(1,nE);
for cc=1:nE
    n_dE=n_d2_semiz; d_gridE=d2_grid_semiz;
    n_zE=n_z; z_gridE=z_grid; pi_zE=pi_z;
    ReturnFnE=ReturnFn;
    switch casenames{cc}
        case 'd1 z'
            n_dE=n_d_semiz; d_gridE=d_grid_semiz;
            ReturnFnE=@(d1,d2,aprime,a,semiz,z,r,w,kappa_j,sigma,agej,Jr,pension,eta,varphi,uempbenefit,searcheffortcost) ReturnFn_d1_z_noe_semiz(d1,d2,aprime,a,semiz,z,r,w,kappa_j,sigma,agej,Jr,pension,eta,varphi,uempbenefit,searcheffortcost);
        case 'nod1 noz'
            n_zE=0; z_gridE=[]; pi_zE=[];
            ReturnFnE=@(d2,aprime,a,semiz,r,w,kappa_j,sigma,agej,Jr,pension,uempbenefit,searcheffortcost) ReturnFn_nod1_noz_noe_semiz(d2,aprime,a,semiz,r,w,kappa_j,sigma,agej,Jr,pension,uempbenefit,searcheffortcost);
    end
    ParamsT=Params; ParamsT.r=PricePath.r(T); ParamsT.w=ParamPath.w(T);
    [V_finE,Policy_finE]=ValueFnIter_Case1_FHorz(n_dE,n_a,n_zE,N_j,d_gridE,a_grid,z_gridE,pi_zE,ReturnFnE,ParamsT,DiscountFactorParamNames,[],vfoptions);
    tpE=transpathoptionsbaseline; tpE.fastOLG=fastOLGcases(cc);
    vfoS=vfoptions; vfoS.localsearch=0; vfoS.localsearchseed=1;
    [VE0,PE0,refE]=ValueFnOnTransPath_Case1_FHorz(PricePath, ParamPath, T, V_finE, Policy_finE, Params, n_dE,n_a,n_zE,N_j, d_gridE,a_grid,z_gridE, pi_zE, DiscountFactorParamNames, ReturnFnE, tpE, vfoS);
    seedrefs{cc}=refE;
    rowsE(cc)=(size(refE,1)==prod(n_dE)); % one row per (d1,d2)
    vfoR=vfoptions; vfoR.localsearch=2; vfoR.nlocalsearch=3; vfoR.aprimeReferencePath=refE;
    [VE1,PE1,refE1,lsE]=ValueFnOnTransPath_Case1_FHorz(PricePath, ParamPath, T, V_finE, Policy_finE, Params, n_dE,n_a,n_zE,N_j, d_gridE,a_grid,z_gridE, pi_zE, DiscountFactorParamNames, ReturnFnE, tpE, vfoR);
    VE0=gather(VE0(:)); VE1=gather(VE1(:));
    dd=abs(VE1-VE0); dd(VE1==VE0)=0; dd(isnan(dd))=Inf;
    errVE(cc)=max(dd);
    errPE(cc)=max(abs(gather(PE1(:))-gather(PE0(:))));
    okE(cc)=(max(abs(double(gather(refE1(:)))-double(gather(refE(:)))))==0) && (lsE.nedge==0) && (lsE.ntotal==numel(refE));
end
for cc=1:nE
    fprintf('Uncertain FHorz LS semiz (e): %s fastOLG=%i, the seed has one row per (d1,d2), should be one: %i \n',casenames{cc},fastOLGcases(cc),rowsE(cc))
    fprintf('Uncertain FHorz LS semiz (e): %s fastOLG=%i, a restricted sweep centred on the seed at the same prices is the unrestricted V, this should be zero: %.3e \n',casenames{cc},fastOLGcases(cc),errVE(cc))
    fprintf('Uncertain FHorz LS semiz (e): %s fastOLG=%i, and Policy, this should be zero: %.3e \n',casenames{cc},fastOLGcases(cc),errPE(cc))
    fprintf('Uncertain FHorz LS semiz (e): %s fastOLG=%i, it moves no reference, hits no window edge, and counts every slot, should be one: %i \n',casenames{cc},fastOLGcases(cc),okE(cc))
end
% The discriminator: under fastOLG=2 the restricted sweep reads the fastOLG layout, so the unconverted slowOLG seed of
% fastOLG=0 is the wrong reference there
ParamsT=Params; ParamsT.r=PricePath.r(T); ParamsT.w=ParamPath.w(T);
[V_finE,Policy_finE]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,ParamsT,DiscountFactorParamNames,[],vfoptions);
tpE=transpathoptionsbaseline; tpE.fastOLG=2;
vfoR=vfoptions; vfoR.localsearch=2; vfoR.nlocalsearch=3; vfoR.aprimeReferencePath=seedrefs{1};
[~,~,refEbad]=ValueFnOnTransPath_Case1_FHorz(PricePath, ParamPath, T, V_finE, Policy_finE, Params, n_d,n_a,n_z,N_j, d_grid,a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFn, tpE, vfoR);
fprintf('Uncertain FHorz LS semiz (e): for scale, under fastOLG=2 the slowOLG seed, not put in the fastOLG layout, moves the reference by, should NOT be zero: %i \n',max(abs(double(gather(refEbad(:)))-double(gather(seedrefs{1}(:))))))
fprintf('Uncertain FHorz LS semiz (e): and the fastOLG=2 seed is the fastOLG=1 seed, the slowOLG one put in the fastOLG layout, should be one: %i \n',isequal(gather(seedrefs{3}),gather(seedrefs{2})))

%% (f) fastOLG=2 with lowmemory=1: honoured on the full (slowOLG) sweeps, ignored on the restricted ones
% Refused until 2026-12-09 (the slowOLG semiz seed raws had no lowmemory branch). Each lowmemory=1 branch is the
% lowmemory=0 arithmetic slice by slice, so the solve is (c) exactly.
vfoE=vfoptionsLS; vfoE.lowmemory=1;
[PricePathTreeF,SummaryF]=UncertainTransitionPath_FHorz(PricePathShaper, ParamPathC, T, T1, T2, pi_SC, 1, AgentDist_initial, jequaloneDist, n_d,n_a,n_z,N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns, GeneralEqmEqns, ParamsGE, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions2, simoptions, vfoE, heteroagentoptions);
fprintf('Uncertain FHorz LS semiz (f): fastOLG=2 with lowmemory=1 against (c), prices, this should be zero: %.3e \n',max([max(abs(PricePathTreeF.r-PricePathTreeC2.r)),max(abs(PricePathTreeF.w-PricePathTreeC2.w))]))
fprintf('Uncertain FHorz LS semiz (f): fastOLG=2 with lowmemory=1 against (c), the same number of iterations, should be one: %i \n',SummaryF.iterations==SummaryC2.iterations)

output=struct();

end

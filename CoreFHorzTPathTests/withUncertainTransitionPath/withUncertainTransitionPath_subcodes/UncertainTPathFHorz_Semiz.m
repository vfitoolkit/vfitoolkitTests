function output=UncertainTPathFHorz_Semiz(T,PricePath,ParamPath,n_d_semiz,n_d2_semiz,n_a,n_z,N_j,d_grid_semiz,d2_grid_semiz,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,transpathoptionsbaseline,vfoptionsbaseline,simoptionsbaseline)
% A semi-exogenous state on the tree, for the FHorz uncertain commands. Written 2026-11-10, before the first run.
% The semiz model of the parent bank: semiz is employment (0 unemployed, 1 employed), the binary d2 is search effort,
% and the job finding and losing probabilities (probfindjob, problosejob) are parameters of SemiExoStateFn.
%   (a) identical regimes, on a full-support tree: every node's V, Policy, AgentDist and AggVars are those of the
%       deterministic path in its period, as identities (nod1 z with fastOLG=1 and 0, d1 z, nod1 noz)
%   (b) a SURE switch to a lower job finding rate in period 2 (probfindjob on the ParamPath, per S): the single history
%       is the deterministic path with that probfindjob path, as identities
%   (c) local consistency on a full-support tree where only probfindjob depends on S: every branching node is one step
%       from the expectation of its children, the children of a node start from the same distribution (the
%       semi-exogenous transition from a node is the node's), the age weights; for scale, the children differ
%   (d) general eqm, UncertainTransitionPath_FHorz (the Cobb-Douglas firm of part 8, N is the labour of the employed):
%       identical regimes with a temporary TFP boost against TransitionPath_Case1_FHorz; an absorbing fall in the job
%       finding rate converges, period T is the final eqm of each S, and the possibility moves the never-switch prices
%   (e) refusals that remain with a semi-exogenous state, each by its message (top-level; those of
%       ValueFnOnUncertainTransPath_FHorz and AgentDistOnUncertainTransPath_FHorz are in part 7)

n_semiz=vfoptionsbaseline.n_semiz;
vfoptionsS=struct();
vfoptionsS.n_semiz=vfoptionsbaseline.n_semiz;
vfoptionsS.semiz_grid=vfoptionsbaseline.semiz_grid;
vfoptionsS.SemiExoStateFn=vfoptionsbaseline.SemiExoStateFn;
simoptionsS=struct();
simoptionsS.n_semiz=simoptionsbaseline.n_semiz;
simoptionsS.semiz_grid=simoptionsbaseline.semiz_grid;
simoptionsS.SemiExoStateFn=simoptionsbaseline.SemiExoStateFn;

%% (a) Identical regimes
pi_S=[0.5,0.5;0.5,0.5]; T1=3; T2=5;
Tree=UncertainTransPathTree(T,T1,T2,pi_S,1);
fprintf('Uncertain FHorz semiz identical regimes: %i histories, %i nodes \n',Tree.nHist,Tree.nNodes)
casenames={'nod1 z','nod1 z fastOLG=0','d1 z','nod1 noz'};
for cc=1:length(casenames)
    vfoptions=vfoptionsS;
    simoptions=simoptionsS;
    transpathoptions=transpathoptionsbaseline;
    n_d=n_d2_semiz; d_grid=d2_grid_semiz;
    n_z_c=n_z; z_grid_c=z_grid; pi_z_c=pi_z;
    jequaloneDist=zeros([n_a,n_semiz,n_z]);
    jequaloneDist(1,1,ceil(n_z/2))=1;
    ReturnFn=@(d2,aprime,a,semiz,z,r,w,kappa_j,sigma,agej,Jr,pension,uempbenefit,searcheffortcost) ReturnFn_nod1_z_noe_semiz(d2,aprime,a,semiz,z,r,w,kappa_j,sigma,agej,Jr,pension,uempbenefit,searcheffortcost);
    clear FnsToEvaluate
    FnsToEvaluate.assets=@(d2,aprime,a,semiz,z) a;
    FnsToEvaluate.employed=@(d2,aprime,a,semiz,z) semiz;
    FnsToEvaluate.search=@(d2,aprime,a,semiz,z) d2;
    switch casenames{cc}
        case 'nod1 z fastOLG=0'
            transpathoptions.fastOLG=0;
        case 'd1 z'
            n_d=n_d_semiz; d_grid=d_grid_semiz;
            ReturnFn=@(d1,d2,aprime,a,semiz,z,r,w,kappa_j,sigma,agej,Jr,pension,eta,varphi,uempbenefit,searcheffortcost) ReturnFn_d1_z_noe_semiz(d1,d2,aprime,a,semiz,z,r,w,kappa_j,sigma,agej,Jr,pension,eta,varphi,uempbenefit,searcheffortcost);
            clear FnsToEvaluate
            FnsToEvaluate.assets=@(d1,d2,aprime,a,semiz,z) a;
            FnsToEvaluate.hours=@(d1,d2,aprime,a,semiz,z) d1*semiz;
            FnsToEvaluate.employed=@(d1,d2,aprime,a,semiz,z) semiz;
        case 'nod1 noz'
            n_z_c=0; z_grid_c=[]; pi_z_c=[];
            jequaloneDist=zeros([n_a,n_semiz]);
            jequaloneDist(1,1)=1;
            ReturnFn=@(d2,aprime,a,semiz,r,w,kappa_j,sigma,agej,Jr,pension,uempbenefit,searcheffortcost) ReturnFn_nod1_noz_noe_semiz(d2,aprime,a,semiz,r,w,kappa_j,sigma,agej,Jr,pension,uempbenefit,searcheffortcost);
            clear FnsToEvaluate
            FnsToEvaluate.assets=@(d2,aprime,a,semiz) a;
            FnsToEvaluate.employed=@(d2,aprime,a,semiz) semiz;
    end
    simoptions.d_grid=d_grid;
    AggNames=fieldnames(FnsToEvaluate);
    % The deterministic path, and its final eqm and initial dist
    Params_T=Params; Params_T.r=PricePath.r(T); Params_T.w=ParamPath.w(T);
    [V_fin,Policy_fin]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z_c,N_j,d_grid,a_grid,z_grid_c,pi_z_c,ReturnFn,Params_T,DiscountFactorParamNames,[],vfoptions);
    Params_1=Params; Params_1.r=PricePath.r(1); Params_1.w=ParamPath.w(1);
    [~,Policy_1]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z_c,N_j,d_grid,a_grid,z_grid_c,pi_z_c,ReturnFn,Params_1,DiscountFactorParamNames,[],vfoptions);
    AgentDist_initial=StationaryDist_FHorz_Case1(jequaloneDist,AgeWeightParamNames,Policy_1,n_d,n_a,n_z_c,N_j,pi_z_c,Params_1,simoptions);
    [VD,PD]=ValueFnOnTransPath_Case1_FHorz(PricePath, ParamPath, T, V_fin, Policy_fin, Params, n_d, n_a, n_z_c, N_j, d_grid, a_grid,z_grid_c, pi_z_c, DiscountFactorParamNames, ReturnFn, transpathoptions, vfoptions);
    DD=AgentDistOnTransPath_Case1_FHorz(AgentDist_initial, jequaloneDist, PricePath, ParamPath, PD, AgeWeightParamNames,n_d,n_a,n_z_c,N_j,pi_z_c, T,Params, transpathoptions, simoptions);
    AD=EvalFnOnTransPath_AggVars_Case1_FHorz(FnsToEvaluate, DD, PD, PricePath, ParamPath, Params, T, n_d, n_a, n_z_c, N_j, d_grid, a_grid,z_grid_c, transpathoptions, simoptions);
    % The tree, with S=1 and S=2 identical
    clear PricePathU ParamPathU
    PricePathU.r=[PricePath.r; PricePath.r];
    ParamPathU.w=[ParamPath.w; ParamPath.w];
    V_final=struct('S1',V_fin,'S2',V_fin);
    Policy_final=struct('S1',Policy_fin,'S2',Policy_fin);
    [VU,PU]=ValueFnOnUncertainTransPath_FHorz(PricePathU, ParamPathU, T, T1, T2, pi_S, 1, V_final, Policy_final, Params, n_d,n_a,n_z_c,N_j, d_grid,a_grid,z_grid_c, pi_z_c, DiscountFactorParamNames, ReturnFn, transpathoptions, vfoptions);
    DU=AgentDistOnUncertainTransPath_FHorz(AgentDist_initial, jequaloneDist, PricePathU, ParamPathU, PU, AgeWeightParamNames, T, T1, T2, pi_S, 1, n_d,n_a,n_z_c,N_j,pi_z_c, Params, transpathoptions, simoptions);
    AU=EvalFnOnUncertainTransPath_AggVars_FHorz(FnsToEvaluate, DU, PU, PricePathU, ParamPathU, Params, T, T1, T2, pi_S, 1, n_d,n_a,n_z_c,N_j, d_grid,a_grid,z_grid_c, transpathoptions, simoptions);
    fprintf('Uncertain FHorz semiz identical regimes, %s: V on the tree has the semiz dimension, [n_a,n_semiz,n_z,N_j,nNodes], should be one: %i \n',casenames{cc},numel(VU)==numel(V_fin)*Tree.nNodes && size(VU,2)==n_semiz)
    VU=gather(reshape(VU,[],Tree.nNodes)); VD=gather(reshape(VD,[],T)); VD=VD(:,Tree.nodedate);
    PU=gather(reshape(PU,[],Tree.nNodes)); PD=gather(reshape(PD,[],T)); PD=PD(:,Tree.nodedate);
    DU=gather(reshape(DU,[],Tree.nNodes)); DD=gather(reshape(DD,[],T)); DD=DD(:,Tree.nodedate);
    dd=abs(VU-VD); dd(VU==VD)=0; dd(isnan(dd))=Inf;
    fprintf('Uncertain FHorz semiz identical regimes, %s: every node''s V is the deterministic path''s in its period, this should be zero: %.3e \n',casenames{cc},max(dd,[],'all'))
    fprintf('Uncertain FHorz semiz identical regimes, %s: Policy, this should be zero: %.3e \n',casenames{cc},max(abs(PU-PD),[],'all'))
    fprintf('Uncertain FHorz semiz identical regimes, %s: AgentDist, this should be zero: %.3e \n',casenames{cc},max(abs(DU-DD),[],'all'))
    aggerr=0;
    for ff=1:length(AggNames)
        temp=gather(AD.(AggNames{ff}).Mean(:))';
        aggerr=max(aggerr,max(abs(AU.(AggNames{ff}).Mean-temp(Tree.nodedate'))));
    end
    fprintf('Uncertain FHorz semiz identical regimes, %s: AggVars, this should be zero: %.3e \n',casenames{cc},aggerr)
end

%% The nod1 z model, for (b) to (e)
vfoptions=vfoptionsS;
simoptions=simoptionsS;
transpathoptions=transpathoptionsbaseline;
n_d=n_d2_semiz; d_grid=d2_grid_semiz;
simoptions.d_grid=d_grid;
jequaloneDist=zeros([n_a,n_semiz,n_z]);
jequaloneDist(1,1,ceil(n_z/2))=1;
ReturnFn=@(d2,aprime,a,semiz,z,r,w,kappa_j,sigma,agej,Jr,pension,uempbenefit,searcheffortcost) ReturnFn_nod1_z_noe_semiz(d2,aprime,a,semiz,z,r,w,kappa_j,sigma,agej,Jr,pension,uempbenefit,searcheffortcost);
clear FnsToEvaluate
FnsToEvaluate.assets=@(d2,aprime,a,semiz,z) a;
FnsToEvaluate.employed=@(d2,aprime,a,semiz,z) semiz;
AggNames=fieldnames(FnsToEvaluate);
pfS=[Params.probfindjob; 0.5*Params.probfindjob]; % S=2 has a lower job finding rate
V_final=struct(); Policy_final=struct();
for SS=1:2
    ParamsS=Params; ParamsS.r=PricePath.r(T); ParamsS.w=ParamPath.w(T); ParamsS.probfindjob=pfS(SS);
    [V_final.(['S',num2str(SS)]),Policy_final.(['S',num2str(SS)])]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,ParamsS,DiscountFactorParamNames,[],vfoptions);
end
Params1=Params; Params1.r=PricePath.r(1); Params1.w=ParamPath.w(1);
[~,Policy_init]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params1,DiscountFactorParamNames,[],vfoptions);
AgentDist_initial=StationaryDist_FHorz_Case1(jequaloneDist,AgeWeightParamNames,Policy_init,n_d,n_a,n_z,N_j,pi_z,Params1,simoptions);
Policyshape=size(Policy_final.S1);
NV=numel(V_final.S1);
NP=prod(Policyshape);

%% (b) A sure switch to S=2 in period 2
clear PricePathU ParamPathU
PricePathU.r=PricePath.r; % prices that do not depend on S
ParamPathU.w=ParamPath.w;
ParamPathU.probfindjob=pfS*ones(1,T);
pi_SB=[0,1;0,1]; T1=1; T2=1;
[VU,PU]=ValueFnOnUncertainTransPath_FHorz(PricePathU, ParamPathU, T, T1, T2, pi_SB, 1, V_final, Policy_final, Params, n_d,n_a,n_z,N_j, d_grid,a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFn, transpathoptions, vfoptions);
DU=AgentDistOnUncertainTransPath_FHorz(AgentDist_initial, jequaloneDist, PricePathU, ParamPathU, PU, AgeWeightParamNames, T, T1, T2, pi_SB, 1, n_d,n_a,n_z,N_j,pi_z, Params, transpathoptions, simoptions);
AU=EvalFnOnUncertainTransPath_AggVars_FHorz(FnsToEvaluate, DU, PU, PricePathU, ParamPathU, Params, T, T1, T2, pi_SB, 1, n_d,n_a,n_z,N_j, d_grid,a_grid,z_grid, transpathoptions, simoptions);
TreeB=UncertainTransPathTree(T,T1,T2,pi_SB,1);
nodesB=TreeB.histories(1,:);
clear ParamPathD
ParamPathD.w=ParamPath.w;
ParamPathD.probfindjob=[pfS(1),pfS(2)*ones(1,T-1)];
[VD,PD]=ValueFnOnTransPath_Case1_FHorz(PricePath, ParamPathD, T, V_final.S2, Policy_final.S2, Params, n_d, n_a, n_z, N_j, d_grid, a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFn, transpathoptions, vfoptions);
DD=AgentDistOnTransPath_Case1_FHorz(AgentDist_initial, jequaloneDist, PricePath, ParamPathD, PD, AgeWeightParamNames,n_d,n_a,n_z,N_j,pi_z, T,Params, transpathoptions, simoptions);
AD=EvalFnOnTransPath_AggVars_Case1_FHorz(FnsToEvaluate, DD, PD, PricePath, ParamPathD, Params, T, n_d, n_a, n_z, N_j, d_grid, a_grid,z_grid, transpathoptions, simoptions);
VU=gather(reshape(VU,[],TreeB.nNodes)); VD=gather(reshape(VD,[],T));
PU=gather(reshape(PU,[],TreeB.nNodes)); PD=gather(reshape(PD,[],T));
DU=gather(reshape(DU,[],TreeB.nNodes)); DD=gather(reshape(DD,[],T));
fprintf('Uncertain FHorz semiz sure switch: a single history, should be one: %i \n',TreeB.nHist==1)
dd=abs(VU(:,nodesB)-VD); dd(VU(:,nodesB)==VD)=0; dd(isnan(dd))=Inf;
fprintf('Uncertain FHorz semiz sure switch: V is the deterministic path''s with that probfindjob path, this should be zero: %.3e \n',max(dd,[],'all'))
fprintf('Uncertain FHorz semiz sure switch: Policy, this should be zero: %.3e \n',max(abs(PU(:,nodesB)-PD),[],'all'))
fprintf('Uncertain FHorz semiz sure switch: AgentDist, this should be zero: %.3e \n',max(abs(DU(:,nodesB)-DD),[],'all'))
aggerr=0;
for ff=1:length(AggNames)
    temp=gather(AD.(AggNames{ff}).Mean(:))';
    aggerr=max(aggerr,max(abs(AU.(AggNames{ff}).Mean(nodesB)-temp)));
end
fprintf('Uncertain FHorz semiz sure switch: AggVars, this should be zero: %.3e \n',aggerr)
temp=gather(AD.employed.Mean(:))';
fprintf('Uncertain FHorz semiz sure switch: for scale, the lower job finding rate moves employment by, should NOT be zero: %.3e \n',max(abs(temp-temp(1))))

%% (c) Local consistency on a full-support tree where only probfindjob depends on S
pi_SC=[0.75,0.25;0.25,0.75]; T1=3; T2=5;
[VU,PU]=ValueFnOnUncertainTransPath_FHorz(PricePathU, ParamPathU, T, T1, T2, pi_SC, 1, V_final, Policy_final, Params, n_d,n_a,n_z,N_j, d_grid,a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFn, transpathoptions, vfoptions);
DU=AgentDistOnUncertainTransPath_FHorz(AgentDist_initial, jequaloneDist, PricePathU, ParamPathU, PU, AgeWeightParamNames, T, T1, T2, pi_SC, 1, n_d,n_a,n_z,N_j,pi_z, Params, transpathoptions, simoptions);
[TreeC,PriceNodes,ParamNodes]=UncertainTransPathTree(T,T1,T2,pi_SC,1,PricePathU,ParamPathU);
nNodes=TreeC.nNodes;
VU=gather(reshape(VU,[NV,nNodes]));
PU=gather(reshape(PU,[NP,nNodes]));
DU=gather(reshape(DU,[n_a*n_semiz*n_z,N_j,nNodes]));
fprintf('Uncertain FHorz semiz local consistency: %i histories, %i nodes \n',TreeC.nHist,nNodes)
errV=0; errstart=0; scaleV=0;
for kk=find(TreeC.nodenchild>1)'
    children=TreeC.nodefirstchild(kk)+(0:TreeC.nodenchild(kk)-1);
    Vnext=sum(VU(:,children).*reshape(TreeC.nodecondprob(children),1,[]),2); % the command's form
    clear PricePathH ParamPathH
    PricePathH.r=PriceNodes.r([kk,kk]);
    ParamPathH.w=ParamNodes.w([kk,kk]);
    ParamPathH.probfindjob=ParamNodes.probfindjob([kk,kk]);
    Vh=ValueFnOnTransPath_Case1_FHorz(PricePathH, ParamPathH, 2, gpuArray(reshape(Vnext,size(V_final.S1))), reshape(PU(:,children(1)),Policyshape), Params, n_d, n_a, n_z, N_j, d_grid, a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFn, transpathoptions, vfoptions);
    Vh=gather(reshape(Vh,[NV,2]));
    dd=abs(Vh(:,1)-VU(:,kk)); dd(Vh(:,1)==VU(:,kk))=0; dd(isnan(dd))=Inf;
    errV=max(errV,max(dd));
    errstart=max(errstart,max(abs(DU(:,:,children(1))-DU(:,:,children(2))),[],'all'));
    dd=abs(VU(:,children(1))-VU(:,children(2))); dd(isnan(dd))=0;
    scaleV=max(scaleV,max(dd));
end
fprintf('Uncertain FHorz semiz local consistency: every branching node is one step from sum_c p_c V_c (every age), this should be zero: %.3e \n',errV)
fprintf('Uncertain FHorz semiz local consistency: the children of a node start from the same distribution (the semiz transition is the node''s), this should be zero: %.3e \n',errstart)
fprintf('Uncertain FHorz semiz local consistency: for scale, the children of a branching node have V differing by, should NOT be zero: %.3e \n',scaleV)
massU=reshape(sum(DU,1),[N_j,nNodes]);
fprintf('Uncertain FHorz semiz local consistency: at every node the mass of each age is its age weight, this should be zero: %.3e \n',max(abs(massU-Params.mewj(:)),[],'all'))
% The semi-exogenous transition at a node is the node's own probfindjob: two nodes that differ only in S (the children
% of a branching node) pass on different employment to their own children
DUe=reshape(DU,[n_a,n_semiz,n_z,N_j,nNodes]);
emp=reshape(sum(DUe(:,2,:,:,:),[1,3,4]),[1,nNodes]);
scaleE=0;
for kk=find(TreeC.nodenchild>1)'
    children=TreeC.nodefirstchild(kk)+(0:TreeC.nodenchild(kk)-1);
    if TreeC.nodenchild(children(1))>=1 && TreeC.nodenchild(children(2))>=1
        scaleE=max(scaleE,abs(emp(TreeC.nodefirstchild(children(1)))-emp(TreeC.nodefirstchild(children(2)))));
    end
end
fprintf('Uncertain FHorz semiz local consistency: for scale, the grandchildren of a node through S=1 and S=2 have employment differing by, should NOT be zero: %.3e \n',scaleE)

%% (d) General eqm
Params.firmalpha=0.36;
Params.firmdelta=0.05;
Params.firmA=0.5;
clear FnsToEvaluate
FnsToEvaluate.K=@(d2,aprime,a,semiz,z) a;
FnsToEvaluate.N=@(d2,aprime,a,semiz,z,kappa_j) kappa_j*z*semiz;
GeneralEqmEqns.CapitalMarket=@(r,K,N,firmalpha,firmdelta,firmA) r-(firmalpha*firmA*(K^(firmalpha-1))*(N^(1-firmalpha))-firmdelta);
GeneralEqmEqns.LabourMarket=@(w,K,N,firmalpha,firmA) w-((1-firmalpha)*firmA*(K^firmalpha)*(N^(-firmalpha)));
heteroagentoptions=struct();
heteroagentoptions.verbose=0;
[p_eqm,~,GEcondns]=HeteroAgentStationaryEqm_Case1_FHorz(jequaloneDist,AgeWeightParamNames,n_d,n_a,n_z,N_j,0,pi_z,d_grid,a_grid,z_grid,ReturnFn,FnsToEvaluate,GeneralEqmEqns,Params,DiscountFactorParamNames,[],[],[],{'r','w'},heteroagentoptions,simoptions,vfoptions);
fprintf('Uncertain FHorz semiz GE: initial stationary eqm r=%2.8f, w=%2.8f, conditions %.3e %.3e \n',p_eqm.r,p_eqm.w,GEcondns.CapitalMarket,GEcondns.LabourMarket)
Params.r=p_eqm.r;
Params.w=p_eqm.w;
[~,Policy_init]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptions);
AgentDist_initial=StationaryDist_FHorz_Case1(jequaloneDist,AgeWeightParamNames,Policy_init,n_d,n_a,n_z,N_j,pi_z,Params,simoptions);
% The S=2 final eqm (lower job finding rate), solved as UncertainTransitionPath_FHorz will solve it, for the tolerance
Params2=Params; Params2.probfindjob=pfS(2);
[~,~,GEcondns2]=HeteroAgentStationaryEqm_Case1_FHorz(jequaloneDist,AgeWeightParamNames,n_d,n_a,n_z,N_j,0,pi_z,d_grid,a_grid,z_grid,ReturnFn,FnsToEvaluate,GeneralEqmEqns,Params2,DiscountFactorParamNames,[],[],[],{'r','w'},heteroagentoptions,simoptions,vfoptions);
GEfloor=max([abs(GEcondns.CapitalMarket),abs(GEcondns.LabourMarket),abs(GEcondns2.CapitalMarket),abs(GEcondns2.LabourMarket)]);
fprintf('Uncertain FHorz semiz GE: the S=2 stationary eqm has conditions %.3e %.3e \n',GEcondns2.CapitalMarket,GEcondns2.LabourMarket)
fprintf('Uncertain FHorz semiz GE: both stationary eqms are solved to 2e-3, so the path tolerance below is meaningful, should be one: %i \n',GEfloor<=2e-3)

transpathoptions=transpathoptionsbaseline;
transpathoptions.GEnewprice=3;
transpathoptions.GEnewprice3.howtoupdate={'CapitalMarket','r',0,0.1; 'LabourMarket','w',0,0.1};
transpathoptions.maxiter=1000;
transpathoptions.verbose=0;
transpathoptions.toleranceGEprices=10^(-4);
transpathoptions.toleranceGEcondns=max(5*GEfloor,10^(-4));
tolP=transpathoptions.toleranceGEprices;
fprintf('Uncertain FHorz semiz GE: toleranceGEprices %.3e, toleranceGEcondns %.3e \n',transpathoptions.toleranceGEprices,transpathoptions.toleranceGEcondns)
PricePathShaper.r=min((1:1:T)/20,1);
PricePathShaper.w=min((1:1:T)/20,1);

% Identical regimes with a temporary TFP boost, on a full-support tree, against TransitionPath_Case1_FHorz
boost=0.5*(1+0.05*max(0,1-(1:1:T)/20));
clear ParamPathG
ParamPathG.firmA=[boost; boost];
pi_SG=[0.5,0.5;0.5,0.5]; T1=3; T2=5;
[PricePathTreeG,SummaryG]=UncertainTransitionPath_FHorz(PricePathShaper, ParamPathG, T, T1, T2, pi_SG, 1, AgentDist_initial, jequaloneDist, n_d,n_a,n_z,N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns, GeneralEqmEqns, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions, simoptions, vfoptions, heteroagentoptions);
TreeG=SummaryG.Tree;
fprintf('Uncertain FHorz semiz GE identical regimes: converged before maxiter, should be one: %i \n',SummaryG.iterations<transpathoptions.maxiter)
spreadG=0;
for tt=1:T
    nodes_t=find(TreeG.nodedate==tt);
    spreadG=max([spreadG,max(PricePathTreeG.r(nodes_t))-min(PricePathTreeG.r(nodes_t)),max(PricePathTreeG.w(nodes_t))-min(PricePathTreeG.w(nodes_t))]);
end
fprintf('Uncertain FHorz semiz GE identical regimes: %i histories, every node in a period has the same prices, this should be zero: %.3e \n',TreeG.nHist,spreadG)
clear ParamPathGD PricePath0GD
ParamPathGD.firmA=boost;
PricePath0GD.r=Params.r+(SummaryG.finaleqm.S1.p_eqm.r-Params.r)*PricePathShaper.r;
PricePath0GD.w=Params.w+(SummaryG.finaleqm.S1.p_eqm.w-Params.w)*PricePathShaper.w;
PricePathGD=TransitionPath_Case1_FHorz(PricePath0GD, ParamPathGD, T, SummaryG.finaleqm.S1.V_final, AgentDist_initial, jequaloneDist, n_d,n_a,n_z,N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions, simoptions, vfoptions);
rD=gather(PricePathGD.r(:))'; wD=gather(PricePathGD.w(:))';
diffG=max([max(abs(PricePathTreeG.r-rD(TreeG.nodedate')),[],'all'),max(abs(PricePathTreeG.w-wD(TreeG.nodedate')),[],'all')]);
fprintf('Uncertain FHorz semiz GE identical regimes: the tree vs TransitionPath_Case1_FHorz in each period, within 10*toleranceGEprices, should be one: %i \n',diffG<=10*tolP)
fprintf('Uncertain FHorz semiz GE identical regimes: for information, that difference is %.3e; the boost moves r by %.3e from the initial eqm \n',diffG,max(abs(rD-Params.r)))

% An absorbing fall in the job finding rate (S=2 for good, from any period 3 to 6, with probability 1/4 each period)
clear ParamPathA
ParamPathA.probfindjob=pfS*ones(1,T);
pi_SA=[0.75,0.25;0,1]; T1=2; T2=5;
[PricePathTreeA,SummaryA]=UncertainTransitionPath_FHorz(PricePathShaper, ParamPathA, T, T1, T2, pi_SA, 1, AgentDist_initial, jequaloneDist, n_d,n_a,n_z,N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns, GeneralEqmEqns, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions, simoptions, vfoptions, heteroagentoptions);
TreeA=SummaryA.Tree;
fprintf('Uncertain FHorz semiz GE absorbing: %i histories, converged before maxiter, should be one: %i \n',TreeA.nHist,SummaryA.iterations<transpathoptions.maxiter)
notlast=(TreeA.nodedate<T)';
GEA=[SummaryA.GEcondnTree.CapitalMarket;SummaryA.GEcondnTree.LabourMarket];
fprintf('Uncertain FHorz semiz GE absorbing: the general eqm conditions at every node before T are within toleranceGEcondns, should be one: %i \n',max(sqrt(sum(GEA(:,notlast).^2,1)))<=transpathoptions.toleranceGEcondns)
heldT=0;
for kk=find(TreeA.nodedate==T)'
    pfk=SummaryA.finaleqm.(['S',num2str(TreeA.nodeS(kk))]).p_eqm;
    heldT=max([heldT,abs(PricePathTreeA.r(kk)-pfk.r),abs(PricePathTreeA.w(kk)-pfk.w)]);
end
fprintf('Uncertain FHorz semiz GE absorbing: period T is the final eqm of each S, this should be zero: %.3e \n',heldT)
fprintf('Uncertain FHorz semiz GE absorbing: for scale, the two final eqms differ in r by, should NOT be zero: %.3e \n',abs(SummaryA.finaleqm.S1.p_eqm.r-SummaryA.finaleqm.S2.p_eqm.r))
% The never-switch history: the possibility of the fall moves its prices over the whole history (period 1 alone is
% pinned: K is the initial dist's and N is predetermined by employment), by more than the solver's noise
hh0=find(all(TreeA.historyS==1,2));
nodes0=TreeA.histories(hh0,1:T-1);
move0=max(max(abs(PricePathTreeA.r(nodes0)-Params.r)),max(abs(PricePathTreeA.w(nodes0)-Params.w)));
fprintf('Uncertain FHorz semiz GE absorbing: for scale, the possibility of S=2 moves the never-switch prices away from the initial eqm, should NOT be zero: %.3e \n',move0)
fprintf('Uncertain FHorz semiz GE absorbing: and by more than 2*toleranceGEcondns, so it is not solver noise, should be one: %i \n',move0>2*transpathoptions.toleranceGEcondns)
fprintf('Uncertain FHorz semiz GE absorbing: for information, %i iterations, price distance %.3e, general eqm distance %.3e \n',SummaryA.iterations,SummaryA.PricePathDist,SummaryA.GEcondnDist)

%% (e) Refusals that remain with a semi-exogenous state (all before the final eqms are solved)
GEcall=@(tpo,simo,vfo,jeq) UncertainTransitionPath_FHorz(PricePathShaper, ParamPathA, T, T1, T2, pi_SA, 1, AgentDist_initial, jeq, n_d,n_a,n_z,N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns, GeneralEqmEqns, Params, DiscountFactorParamNames, AgeWeightParamNames, tpo, simo, vfo, heteroagentoptions);
nE=4;
err=zeros(1,nE);
msg=cell(1,nE);
vfoE=vfoptions; vfoE.localsearch=1; vfoE.nlocalsearch=3;
try; GEcall(transpathoptions,simoptions,vfoE,jequaloneDist); catch ME; err(1)=contains(ME.message,'vfoptions.localsearch=1 is not implemented with a semi-exogenous state for uncertain transition paths'); end
msg{1}='local search with a semi-exogenous state';
jeqE=struct('S1',jequaloneDist,'S2',jequaloneDist);
try; GEcall(transpathoptions,simoptions,vfoptions,jeqE); catch ME; err(2)=contains(ME.message,'with a semi-exogenous state jequaloneDist must be [n_a,n_semiz,n_z]'); end
msg{2}='a per-S jequaloneDist with a semi-exogenous state';
try; GEcall(transpathoptions,simoptions,vfoptions,repmat(jequaloneDist,1,1,1,T)); catch ME; err(3)=contains(ME.message,'with a semi-exogenous state jequaloneDist must be [n_a,n_semiz,n_z]'); end
msg{3}='a jequaloneDist path with a semi-exogenous state';
try; GEcall(transpathoptions,struct(),vfoptions,jequaloneDist); catch ME; err(4)=contains(ME.message,'so simoptions needs the semi-exogenous state too'); end
msg{4}='a semi-exogenous state in vfoptions but not in simoptions';
for ee=1:nE
    fprintf('Uncertain FHorz semiz refusals: UncertainTransitionPath_FHorz refuses %s, by name, should be one: %i \n',msg{ee},err(ee))
end

output=struct();

end

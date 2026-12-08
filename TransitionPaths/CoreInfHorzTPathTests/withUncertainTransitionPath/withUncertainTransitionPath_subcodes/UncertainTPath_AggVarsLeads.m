function output=UncertainTPath_AggVarsLeads(T,rS,wS,n_a,n_z,a_grid,n_a_GE,a_grid_GE,z_grid,pi_z,Params,DiscountFactorParamNames,transpathoptionsbaseline)
% _tplus1 of an aggregate, and _Etplus1, on the tree of UncertainTransitionPath_InfHorz (stage 6d). WRITTEN 2026-12-08,
% before the first run. The rules (see UncertainTransitionPath_InfHorz):
%   A_tplus1 in GeneralEqmEqns_Transition or an intermediateEqn is the child's aggregate, and the condition holds in
%     expectation over the children, sum_c p_c*condition_c. At a child in period T it is the aggregate of the final
%     stationary eqm of the child's S (UncertainTPathSummary.finaleqm.S<k>.AggVars), not the tree's own period T aggregate.
%   x_Etplus1 (a price, a ParamPath parameter or an aggregate) is known at the node, sum_c p_c*x_c; a condition that uses
%     only _Etplus1 is evaluated once at the node. In the ReturnFn it can be of a price or a ParamPath parameter.
% THE METHOD, as UncertainTPath_tplus1 (d): one evaluation (maxiter=1) of the tree, the model of UncertainTPath_GE with four
% extra "probe" prices whose conditions expose what they read, rebuilt by hand from the tree, the returned aggregates and
% the final eqm aggregates, as identities at every node.
%   (1) LeadK: Kp-Y_tplus1^2 (Y=firmA*a), per child in expectation; at a period T-1 node the children's Y are the final eqm aggregates
%   (2) EK: Ke-K_Etplus1^2-r_Etplus1*firmA_Etplus1, an aggregate, a price and a ParamPath parameter, known at the node
%   (3) the same two through intermediateEqns: m=K_tplus1*w (per child), me=N_Etplus1*w (at the node)
%   (4) the final eqm aggregates in the summary vs a stationary dist and AggVars built by hand from Policy_final
%   (5) DISCRIMINATORS: at a branching node E[Y_tplus1^2] differs from (E[Y_tplus1])^2 (not K: siblings share their parent's dist, so their K); at a period T-1 node the final eqm
%       aggregate differs from the tree's own period T aggregate
%   (6) the ReturnFn with r_Etplus1, given prices on the absorbing tree, vs the ReturnFn reading a price rE that holds the
%       expectation by hand (1-by-nNodes); for scale, vs the ReturnFn with r
%   (7) refusals, each by its message
% The general eqm run uses that ReturnFn (with transpathoptions.ReturnFn_finaleqm for the final eqms).

vfoptions=struct();
simoptions=struct();
n_d=0; d_grid=[];
N_a=prod(n_a); N_z=prod(n_z);
ReturnFnU=@(aprime,a,z,r,w,sigma) ReturnFn_nod_z_noe_nosemiz(aprime,a,z,r,w,sigma);
ReturnFnE=@(aprime,a,z,r,w,sigma,r_Etplus1) ReturnFn_nod_z_noe_nosemiz(aprime,a,z,0.5*(r+r_Etplus1),w,sigma);
ReturnFnO=@(aprime,a,z,r,w,sigma,rE) ReturnFn_nod_z_noe_nosemiz(aprime,a,z,0.5*(r+rE),w,sigma);

%% (6) The ReturnFn with r_Etplus1, given prices, on the absorbing tree
P=0.75;
pi_SC=[P,1-P;0,1]; T1=2; T2=5;
PricePathU.r=rS;
ParamPathU.w=wS;
V_finalC=struct(); Policy_finalC=struct();
for SS=1:2
    ParamsS=Params; ParamsS.r=rS(SS,T); ParamsS.w=wS(SS,T);
    [V_finalC.(['S',num2str(SS)]),Policy_finalC.(['S',num2str(SS)])]=ValueFnIter_InfHorz(n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z,ReturnFnU,ParamsS,DiscountFactorParamNames,[],vfoptions);
end
[TreeC,PriceNodesC]=UncertainTransPathTree(T,T1,T2,pi_SC,1,PricePathU,ParamPathU);
nNodesC=TreeC.nNodes;
rEhand=PriceNodesC.r; % a period T node: its own
for kk=1:nNodesC
    if TreeC.nodenchild(kk)>0
        children=TreeC.nodefirstchild(kk):(TreeC.nodefirstchild(kk)+TreeC.nodenchild(kk)-1);
        rEhand(:,kk)=sum(reshape(TreeC.nodecondprob(children),1,[]).*PriceNodesC.r(:,children),2);
    end
end
PricePathO.r=PriceNodesC.r; % 1-by-nNodes
PricePathO.rE=rEhand;
ParamsO=Params; ParamsO.rE=Params.r; % no r_Etplus1 in ParamsO: the command must supply it
[VE,PolicyE]=ValueFnOnUncertainTransPath_InfHorz(PricePathU, ParamPathU, T, T1, T2, pi_SC, 1, V_finalC, Policy_finalC, ParamsO, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFnE, transpathoptionsbaseline, vfoptions);
[VO,PolicyO]=ValueFnOnUncertainTransPath_InfHorz(PricePathO, ParamPathU, T, T1, T2, pi_SC, 1, V_finalC, Policy_finalC, ParamsO, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFnO, transpathoptionsbaseline, vfoptions);
VU=ValueFnOnUncertainTransPath_InfHorz(PricePathU, ParamPathU, T, T1, T2, pi_SC, 1, V_finalC, Policy_finalC, ParamsO, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFnU, transpathoptionsbaseline, vfoptions);
VE=gather(VE); VO=gather(VO); VU=gather(VU);
dd=abs(VE-VO); dd(VE==VO)=0;
fprintf('Uncertain aggregate leads (6): ReturnFn with r_Etplus1 vs reading rE (the expectation by hand), V, this should be zero: %.3e \n',max(dd,[],'all'))
fprintf('Uncertain aggregate leads (6): the same, Policy, this should be zero: %.3e \n',max(abs(double(gather(PolicyE))-double(gather(PolicyO))),[],'all'))
dd=abs(VE-VU); dd(VE==VU)=0; dd(isnan(dd))=0;
fprintf('Uncertain aggregate leads (6): for scale, ReturnFn with r_Etplus1 vs with r, V differs by, should NOT be zero: %.3e \n',max(dd,[],'all'))
branchingU=find(TreeC.nodenchild>1)';
kbU=branchingU(1);
childrenU=TreeC.nodefirstchild(kbU)+(0:TreeC.nodenchild(kbU)-1);
fprintf('Uncertain aggregate leads (6): for scale, at the first branching node the children''s r differ by, should NOT be zero: %.3e \n',abs(diff(PriceNodesC.r(childrenU))))

%% The general eqm model of UncertainTPath_tplus1, on the GE grid
n_a=n_a_GE; a_grid=a_grid_GE;
Params.firmalpha=0.36;
Params.firmdelta=0.05;
Params.firmA=0.5;
FnsToEvaluate.K=@(aprime,a,z) a;
FnsToEvaluate.N=@(aprime,a,z) z;
FnsToEvaluate.Y=@(aprime,a,z,firmA) firmA*a; % depends on the S of its node through firmA (siblings share their dist, so share K, but not Y)
GeneralEqmEqns0.CapitalMarket=@(r,K,N,firmalpha,firmdelta,firmA) r-(firmalpha*firmA*(K^(firmalpha-1))*(N^(1-firmalpha))-firmdelta);
GeneralEqmEqns0.LabourMarket=@(w,K,N,firmalpha,firmA) w-((1-firmalpha)*firmA*(K^firmalpha)*(N^(-firmalpha)));
heteroagentoptions=struct();
Params.r=0.04; Params.w=1;
p_eqm=HeteroAgentStationaryEqm_InfHorz(n_d, n_a, n_z, 0, pi_z, d_grid, a_grid, z_grid, ReturnFnU, FnsToEvaluate, GeneralEqmEqns0, Params, DiscountFactorParamNames, [], [], [], {'r','w'}, heteroagentoptions, simoptions, vfoptions);
Params.r=p_eqm.r;
Params.w=p_eqm.w;
[~,Policy_init]=ValueFnIter_InfHorz(n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z,ReturnFnU,Params,DiscountFactorParamNames,[],vfoptions);
AgentDist_initial=StationaryDist_InfHorz(Policy_init,n_d,n_a,n_z,pi_z,simoptions,Params,[]);
AggVars0=EvalFnOnAgentDist_AggVars_InfHorz(AgentDist_initial, Policy_init, FnsToEvaluate, Params, [], n_d, n_a, n_z, d_grid, a_grid, z_grid, simoptions);
K0=AggVars0.K.Mean; N0=AggVars0.N.Mean;
% The probe prices, at their stationary values
Params.Kp=(Params.firmA*K0)^2; % =Y0^2
Params.Ke=K0^2+Params.r*Params.firmA;
Params.Mp=K0*Params.w;
Params.Me=N0*Params.w;
% Final (stationary) eqms: every _tplus1 and _Etplus1 is the value itself
GeneralEqmEqns=GeneralEqmEqns0;
GeneralEqmEqns.LeadK=@(Kp,Y) Kp-Y^2;
GeneralEqmEqns.EK=@(Ke,K,r,firmA) Ke-K^2-r*firmA;
GeneralEqmEqns.IntLead=@(Mp,K,w) Mp-K*w;
GeneralEqmEqns.IntE=@(Me,N,w) Me-N*w;
% The path
GeneralEqmEqns_Transition=GeneralEqmEqns0;
GeneralEqmEqns_Transition.LeadK=@(Kp,Y_tplus1) Kp-Y_tplus1^2;
GeneralEqmEqns_Transition.EK=@(Ke,K_Etplus1,r_Etplus1,firmA_Etplus1) Ke-K_Etplus1^2-r_Etplus1*firmA_Etplus1;
GeneralEqmEqns_Transition.IntLead=@(Mp,m) Mp-m;
GeneralEqmEqns_Transition.IntE=@(Me,me) Me-me;
transpathoptions=transpathoptionsbaseline;
transpathoptions.GEnewprice=3;
transpathoptions.GEnewprice3.howtoupdate={'CapitalMarket','r',0,0.1; 'LabourMarket','w',0,0.1; 'LeadK','Kp',0,1; 'EK','Ke',0,1; 'IntLead','Mp',0,1; 'IntE','Me',0,1};
transpathoptions.maxiter=1;
transpathoptions.verbose=0;
transpathoptions.intermediateEqns.m=@(K_tplus1,w) K_tplus1*w;
transpathoptions.intermediateEqns.me=@(N_Etplus1,w) N_Etplus1*w;
transpathoptions.ReturnFn_finaleqm=ReturnFnU;
PricePathShaper.r=min((1:1:T)/30,1);
PricePathShaper.w=min((1:1:T)/30,1);
PricePathShaper.Kp=min((1:1:T)/30,1);
PricePathShaper.Ke=min((1:1:T)/30,1);
PricePathShaper.Mp=min((1:1:T)/30,1);
PricePathShaper.Me=min((1:1:T)/30,1);
ParamPathX.firmA=[0.5*ones(1,T); 0.49*ones(1,T)];
T1=2; T2=9;
fprintf('NOTE: the run below evaluates the tree once (maxiter=1), so it emits an expected "reached maxiter" warning. \n')
[PricePathTreeX,SummaryX]=UncertainTransitionPath_InfHorz(PricePathShaper, ParamPathX, T, T1, T2, pi_SC, 1, AgentDist_initial, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, ReturnFnE, FnsToEvaluate, GeneralEqmEqns, GeneralEqmEqns_Transition, Params, DiscountFactorParamNames, transpathoptions, simoptions, vfoptions, heteroagentoptions);
TreeX=SummaryX.Tree;
nNodesX=TreeX.nNodes;
[~,~,ParamPathNodesX]=UncertainTransPathTree(T,T1,T2,pi_SC,1,[],ParamPathX);
AggX=SummaryX.AggVarsTree;

%% (1)-(3) every condition rebuilt by hand
handLeadK=zeros(1,nNodesX); handEK=zeros(1,nNodesX); handIntLead=zeros(1,nNodesX); handIntE=zeros(1,nNodesX);
for kk=1:nNodesX
    if TreeX.nodenchild(kk)==0
        children=kk; wc=1;
    elseif TreeX.nodenchild(kk)==1
        children=TreeX.nodefirstchild(kk); wc=1;
    else
        children=TreeX.nodefirstchild(kk)+(0:TreeX.nodenchild(kk)-1); wc=TreeX.nodecondprob(children);
    end
    KE=0; NE=0; rE=0; fAE=0;
    for cc=1:length(children)
        ch=children(cc);
        if TreeX.nodedate(ch)==T
            Kc=gather(SummaryX.finaleqm.(['S',num2str(TreeX.nodeS(ch))]).AggVars.K);
            Nc=gather(SummaryX.finaleqm.(['S',num2str(TreeX.nodeS(ch))]).AggVars.N);
            Yc=gather(SummaryX.finaleqm.(['S',num2str(TreeX.nodeS(ch))]).AggVars.Y);
        else
            Kc=gather(AggX.K.Mean(ch));
            Nc=gather(AggX.N.Mean(ch));
            Yc=gather(AggX.Y.Mean(ch));
        end
        KE=KE+wc(cc)*Kc; NE=NE+wc(cc)*Nc; rE=rE+wc(cc)*PricePathTreeX.r(ch); fAE=fAE+wc(cc)*ParamPathNodesX.firmA(ch);
        handLeadK(kk)=handLeadK(kk)+wc(cc)*GeneralEqmEqns_Transition.LeadK(PricePathTreeX.Kp(kk),Yc);
        handIntLead(kk)=handIntLead(kk)+wc(cc)*GeneralEqmEqns_Transition.IntLead(PricePathTreeX.Mp(kk),transpathoptions.intermediateEqns.m(Kc,PricePathTreeX.w(kk)));
    end
    handEK(kk)=GeneralEqmEqns_Transition.EK(PricePathTreeX.Ke(kk),KE,rE,fAE);
    handIntE(kk)=GeneralEqmEqns_Transition.IntE(PricePathTreeX.Me(kk),transpathoptions.intermediateEqns.me(NE,PricePathTreeX.w(kk)));
end
lastX=find(TreeX.nodedate==T-1)';
fprintf('Uncertain aggregate leads (1): LeadK, K_tplus1 per child in expectation, by hand vs reported, this should be zero: %.3e \n',max(abs(handLeadK-SummaryX.GEcondnTree.LeadK)))
fprintf('Uncertain aggregate leads (1): the same at the period T-1 nodes (children are final eqm aggregates), this should be zero: %.3e \n',max(abs(handLeadK(lastX)-SummaryX.GEcondnTree.LeadK(lastX))))
fprintf('Uncertain aggregate leads (2): EK, K_Etplus1, r_Etplus1 and firmA_Etplus1 known at the node, by hand vs reported, this should be zero: %.3e \n',max(abs(handEK-SummaryX.GEcondnTree.EK)))
fprintf('Uncertain aggregate leads (3): intermediateEqn m=K_tplus1*w, per child in expectation, by hand vs reported, this should be zero: %.3e \n',max(abs(handIntLead-SummaryX.GEcondnTree.IntLead)))
fprintf('Uncertain aggregate leads (3): intermediateEqn me=N_Etplus1*w, at the node, by hand vs reported, this should be zero: %.3e \n',max(abs(handIntE-SummaryX.GEcondnTree.IntE)))

%% (4) the final eqm aggregates in the summary, by hand from Policy_final
dd4=0;
for SS=unique(TreeX.nodeS(TreeX.nodedate==T))'
    Sstr=['S',num2str(SS)];
    ParamsS=Params;
    ParamsS.firmA=ParamPathX.firmA(SS,T);
    pnames=fieldnames(SummaryX.finaleqm.(Sstr).p_eqm);
    for pp=1:length(pnames)
        ParamsS.(pnames{pp})=SummaryX.finaleqm.(Sstr).p_eqm.(pnames{pp});
    end
    DistS=StationaryDist_InfHorz(SummaryX.finaleqm.(Sstr).Policy_final,n_d,n_a,n_z,pi_z,simoptions,ParamsS,[]);
    AggS=EvalFnOnAgentDist_AggVars_InfHorz(DistS, SummaryX.finaleqm.(Sstr).Policy_final, FnsToEvaluate, ParamsS, [], n_d, n_a, n_z, d_grid, a_grid, z_grid, simoptions);
    dd4=max([dd4,gather(abs(AggS.K.Mean-SummaryX.finaleqm.(Sstr).AggVars.K)),gather(abs(AggS.N.Mean-SummaryX.finaleqm.(Sstr).AggVars.N)),gather(abs(AggS.Y.Mean-SummaryX.finaleqm.(Sstr).AggVars.Y))]);
end
fprintf('Uncertain aggregate leads (4): finaleqm.S<k>.AggVars vs the stationary dist and AggVars of Policy_final by hand, this should be zero: %.3e \n',dd4)

%% (5) discriminators
branchingX=find(TreeX.nodenchild>1)';
kb=branchingX(1);
childrenkb=TreeX.nodefirstchild(kb)+(0:TreeX.nodenchild(kb)-1);
wkb=reshape(TreeX.nodecondprob(childrenkb),1,[]);
plugLeadK=GeneralEqmEqns_Transition.LeadK(PricePathTreeX.Kp(kb),sum(wkb.*gather(AggX.Y.Mean(childrenkb))));
fprintf('Uncertain aggregate leads (5): at a branching node E[Y_tplus1^2] differs from (E[Y_tplus1])^2 in LeadK by, should NOT be zero: %.3e \n',gather(abs(plugLeadK-SummaryX.GEcondnTree.LeadK(kb))))
lastchild=find(TreeX.nodedate==T & TreeX.nodeS~=1,1); % a node in the switched-to S: in S=1 the final eqm is the initial one and the path is flat (in FHorz its period T dist is then exactly the stationary one)
fprintf('Uncertain aggregate leads (5): at a period T node the final eqm K differs from the tree''s own K by, should NOT be zero: %.3e \n',gather(abs(SummaryX.finaleqm.(['S',num2str(TreeX.nodeS(lastchild))]).AggVars.K-AggX.K.Mean(lastchild))))
fprintf('Uncertain aggregate leads (5): for scale, the children of the first branching node have Y differing by, should NOT be zero: %.3e \n',gather(abs(diff(AggX.Y.Mean(childrenkb)))))

%% (7) Refusals, each by its message
err=zeros(1,6);
transpathoptions7=transpathoptions;
% (7a) r_Etplus1 in the ReturnFn without transpathoptions.ReturnFn_finaleqm
try
    UncertainTransitionPath_InfHorz(PricePathShaper, ParamPathX, T, T1, T2, pi_SC, 1, AgentDist_initial, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, ReturnFnE, FnsToEvaluate, GeneralEqmEqns, GeneralEqmEqns_Transition, Params, DiscountFactorParamNames, rmfield(transpathoptions7,'ReturnFn_finaleqm'), simoptions, vfoptions, heteroagentoptions);
catch ME
    err(1)=contains(ME.message,'the ReturnFn uses _tminus1 or _Etplus1, so you must also give transpathoptions.ReturnFn_finaleqm');
end
% (7b) _Etplus1 of an aggregate in the ReturnFn
ReturnFn7=@(aprime,a,z,r,w,sigma,K_Etplus1) ReturnFn_nod_z_noe_nosemiz(aprime,a,z,r+0*K_Etplus1,w,sigma);
try
    UncertainTransitionPath_InfHorz(PricePathShaper, ParamPathX, T, T1, T2, pi_SC, 1, AgentDist_initial, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, ReturnFn7, FnsToEvaluate, GeneralEqmEqns, GeneralEqmEqns_Transition, Params, DiscountFactorParamNames, transpathoptions7, simoptions, vfoptions, heteroagentoptions);
catch ME
    err(2)=contains(ME.message,'the ReturnFn can only use _Etplus1 of a price or a ParamPath parameter');
end
% (7c) _tplus1 in the ReturnFn
ReturnFn7=@(aprime,a,z,r,w,sigma,r_tplus1) ReturnFn_nod_z_noe_nosemiz(aprime,a,z,r_tplus1,w,sigma);
try
    UncertainTransitionPath_InfHorz(PricePathShaper, ParamPathX, T, T1, T2, pi_SC, 1, AgentDist_initial, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, ReturnFn7, FnsToEvaluate, GeneralEqmEqns, GeneralEqmEqns_Transition, Params, DiscountFactorParamNames, transpathoptions7, simoptions, vfoptions, heteroagentoptions);
catch ME
    err(3)=contains(ME.message,'ReturnFn cannot use _tplus1 inputs');
end
% (7d) _Etplus1 in a FnsToEvaluate, on the tree and in EvalFnOnUncertainTransPath_AggVars_InfHorz
FnsToEvaluate7=FnsToEvaluate; FnsToEvaluate7.x=@(aprime,a,z,r_Etplus1) r_Etplus1*a;
try
    UncertainTransitionPath_InfHorz(PricePathShaper, ParamPathX, T, T1, T2, pi_SC, 1, AgentDist_initial, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, ReturnFnE, FnsToEvaluate7, GeneralEqmEqns, GeneralEqmEqns_Transition, Params, DiscountFactorParamNames, transpathoptions7, simoptions, vfoptions, heteroagentoptions);
catch ME
    err(4)=contains(ME.message,'FnsToEvaluate cannot use r_Etplus1');
end
try
    EvalFnOnUncertainTransPath_AggVars_InfHorz(FnsToEvaluate7, SummaryX.AgentDistPathTree, SummaryX.PolicyPathTree, PricePathTreeX, ParamPathX, Params, T, T1, T2, pi_SC, 1, n_d,n_a,n_z, d_grid,a_grid,z_grid, transpathoptionsbaseline, simoptions);
catch ME
    err(5)=contains(ME.message,'FnsToEvaluate cannot use r_Etplus1');
end
% (7e) _Etplus1 on a deterministic transition path
GE7.CapitalMarket=@(r,K,N,firmalpha,firmdelta,firmA,r_Etplus1) r-(firmalpha*firmA*(K^(firmalpha-1))*(N^(1-firmalpha))-firmdelta)+0*r_Etplus1;
GE7.LabourMarket=GeneralEqmEqns0.LabourMarket;
transpathoptions7e=transpathoptionsbaseline;
transpathoptions7e.GEnewprice=3;
transpathoptions7e.GEnewprice3.howtoupdate={'CapitalMarket','r',0,0.1; 'LabourMarket','w',0,0.1};
transpathoptions7e.maxiter=1;
transpathoptions7e.verbose=0;
PricePath7e.r=Params.r*ones(1,T); PricePath7e.w=Params.w*ones(1,T);
ParamPath7e.firmA=0.5*ones(1,T);
[V_final7e]=ValueFnIter_InfHorz(n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z,ReturnFnU,Params,DiscountFactorParamNames,[],vfoptions);
try
    TransitionPath_InfHorz(PricePath7e, ParamPath7e, T, V_final7e, AgentDist_initial, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, ReturnFnU, FnsToEvaluate, GE7, Params, DiscountFactorParamNames, transpathoptions7e, simoptions, vfoptions, []);
catch ME
    err(6)=contains(ME.message,'only exists on uncertain transition paths');
end
fprintf('Uncertain aggregate leads (7a): r_Etplus1 in the ReturnFn without transpathoptions.ReturnFn_finaleqm is refused, should be one: %i \n',err(1))
fprintf('Uncertain aggregate leads (7b): _Etplus1 of an aggregate in the ReturnFn is refused, should be one: %i \n',err(2))
fprintf('Uncertain aggregate leads (7c): _tplus1 in the ReturnFn is refused, should be one: %i \n',err(3))
fprintf('Uncertain aggregate leads (7d): _Etplus1 in a FnsToEvaluate is refused on the tree, should be one: %i \n',err(4))
fprintf('Uncertain aggregate leads (7d): and by EvalFnOnUncertainTransPath_AggVars_InfHorz, should be one: %i \n',err(5))
fprintf('Uncertain aggregate leads (7e): _Etplus1 on a deterministic transition path (TransitionPath_InfHorz) is refused, should be one: %i \n',err(6))

output=struct();

end

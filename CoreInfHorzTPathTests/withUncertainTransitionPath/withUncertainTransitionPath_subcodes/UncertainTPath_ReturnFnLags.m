function output=UncertainTPath_ReturnFnLags(T,rS,wS,n_a,n_z,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,transpathoptionsbaseline)
% _tminus1 in the ReturnFn, and _Etplus1 in the discount factor, on the tree (stage 5 of the ReturnFn/discount factor lags).
% Written 2026-12-04, before the first run. The rules (see ValueFnOnUncertainTransPath_InfHorz):
%   r_tminus1 in the ReturnFn is r at the PARENT node (transpathoptions.initialvalues.r at the period 1 node). Each segment
%     is solved by ValueFnOnTransPath_InfHorz, so within a segment that is the period before, and in the first period of a
%     segment it is the parent node, which the command hands each segment as its initialvalues.
%   x_Etplus1 in DiscountFactorParamNames is known at the node: E_t[x_{t+1}]=sum_c p_c x_c over the children (at a node with
%     one child the child's x), and it multiplies the expectation, (sum_c p_c x_c)(sum_c p_c V_c). x_tplus1 (the existing
%     stochastic discount factor, UncertainTPath_SDF) is inside it, sum_c p_c x_c V_c.
% THE METHOD, as UncertainTPath_SDF (c): on the absorbing tree (as ABCP2024) every node before T is one step from its
% children, rebuilt by hand with a 2-period ValueFnOnTransPath_InfHorz in which the lag or the expectation is written out
% (rlag=r at the parent node, xlead=sum_c p_c x_c), as an identity at every node, branching or not.
%   (a) r_tminus1 in the ReturnFn, every node vs its one-step rebuild with r at its parent; for scale, lagged vs unlagged;
%       the DISCRIMINATOR: the first node of a segment rebuilt with initialvalues.r in place of the parent's r differs
%   (b) a single history (a sure switch) vs ValueFnOnTransPath_InfHorz with the same ReturnFn on the realised path
%   (c) x_Etplus1 in the discount factor, every node vs its one-step rebuild; the DISCRIMINATOR: x_tplus1 differs
%   (d) general eqm with r_tminus1 in the ReturnFn: a sure switch (one history) vs TransitionPath_InfHorz from the same guess
%       and with the same final eqm (solved with transpathoptions.ReturnFn_finaleqm)
%   (e) refusals, each by its message

vfoptions=struct();
simoptions=struct();
n_d=0; d_grid=[];
N_a=prod(n_a); N_z=prod(n_z);
ReturnFnU=@(aprime,a,z,r,w,sigma) ReturnFn_nod_z_noe_nosemiz(aprime,a,z,r,w,sigma);
ReturnFnL=@(aprime,a,z,r_tminus1,w,sigma) ReturnFn_nod_z_noe_nosemiz(aprime,a,z,r_tminus1,w,sigma);
ReturnFnO=@(aprime,a,z,rlag,w,sigma) ReturnFn_nod_z_noe_nosemiz(aprime,a,z,rlag,w,sigma);

tvec=1:1:T;
iv_r=0.045; % deliberately not r in period 1
transpathoptionsV=transpathoptionsbaseline;
transpathoptionsV.initialvalues.r=iv_r;
Params.r_tminus1=iv_r;
Params.rlag=iv_r;
xS=[1+0.02*sin(tvec/3); 1-0.03*cos(tvec/4)]; % a price that depends on S, used in the discount factor
Params.x=1;
Params.xlead=1;
PricePathU.r=rS;
PricePathU.x=xS;
ParamPathU.w=wS;

%% The absorbing tree, and the final value fns of each S (stationary: r_tminus1 is r, x_Etplus1 is x)
P=0.75;
pi_SC=[P,1-P;0,1]; T1=2; T2=5;
V_finalC=struct(); Policy_finalC=struct(); V_finalX=struct(); Policy_finalX=struct();
for SS=1:2
    ParamsS=Params; ParamsS.r=rS(SS,T); ParamsS.w=wS(SS,T); ParamsS.x=xS(SS,T);
    [V_finalC.(['S',num2str(SS)]),Policy_finalC.(['S',num2str(SS)])]=ValueFnIter_InfHorz(n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z,ReturnFnU,ParamsS,DiscountFactorParamNames,[],vfoptions);
    [V_finalX.(['S',num2str(SS)]),Policy_finalX.(['S',num2str(SS)])]=ValueFnIter_InfHorz(n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z,ReturnFnU,ParamsS,[DiscountFactorParamNames(:)',{'x'}],[],vfoptions);
end
[TreeC,PriceNodesC,ParamNodesC]=UncertainTransPathTree(T,T1,T2,pi_SC,1,PricePathU,ParamPathU);
nNodesC=TreeC.nNodes;

%% (a) r_tminus1 in the ReturnFn: every node is one step from its children, with r at its parent
[VPathL,PolicyPathL]=ValueFnOnUncertainTransPath_InfHorz(PricePathU, ParamPathU, T, T1, T2, pi_SC, 1, V_finalC, Policy_finalC, Params, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFnL, transpathoptionsV, vfoptions);
VPathU=ValueFnOnUncertainTransPath_InfHorz(PricePathU, ParamPathU, T, T1, T2, pi_SC, 1, V_finalC, Policy_finalC, Params, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFnU, transpathoptionsV, vfoptions);
VL=gather(reshape(VPathL,[N_a*N_z,nNodesC]));
PL=gather(reshape(PolicyPathL,[1,N_a*N_z,nNodesC]));
VU=gather(reshape(VPathU,[N_a*N_z,nNodesC]));
errbranch=0; errsingle=0; nbranch=0; nsingle=0;
for kk=find(TreeC.nodedate<T)'
    children=TreeC.nodefirstchild(kk)+(0:TreeC.nodenchild(kk)-1);
    if TreeC.nodeparent(kk)>0
        rlagkk=PriceNodesC.r(TreeC.nodeparent(kk));
    else
        rlagkk=iv_r;
    end
    clear PricePathH ParamPathH
    PricePathH.r=PriceNodesC.r([kk,kk]);
    ParamPathH.w=ParamNodesC.w([kk,kk]);
    ParamPathH.rlag=[rlagkk,rlagkk]; % the second entry is never used (period 2 is given)
    Vnext=sum(VL(:,children).*reshape(TreeC.nodecondprob(children),1,[]),2);
    Vh=ValueFnOnTransPath_InfHorz(PricePathH, ParamPathH, 2, gpuArray(reshape(Vnext,[N_a,N_z])), reshape(PL(:,:,children(1)),[1,N_a,N_z]), Params, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFnO, transpathoptionsbaseline, vfoptions);
    Vh=gather(reshape(Vh,[N_a*N_z,2]));
    dd=abs(Vh(:,1)-VL(:,kk)); dd(Vh(:,1)==VL(:,kk))=0; dd(isnan(dd))=Inf;
    if TreeC.nodenchild(kk)>1
        errbranch=max(errbranch,max(dd)); nbranch=nbranch+1;
    else
        errsingle=max(errsingle,max(dd)); nsingle=nsingle+1;
    end
end
fprintf('Uncertain ReturnFn lags (a): %i histories, %i branching nodes, %i nodes with one child \n',TreeC.nHist,nbranch,nsingle)
fprintf('Uncertain ReturnFn lags (a): r_tminus1, at every branching node V is one step from sum_c p_c V_c with r at the parent, this should be zero: %.3e \n',errbranch)
fprintf('Uncertain ReturnFn lags (a): r_tminus1, at every node with one child V is one step from V_c with r at the parent, this should be zero: %.3e \n',errsingle)
dd=abs(VL-VU); dd(VL==VU)=0; dd(isnan(dd))=0;
fprintf('Uncertain ReturnFn lags (a): for scale, lagged vs unlagged ReturnFn on the tree, V differs by, should NOT be zero: %.3e \n',max(dd,[],'all'))
% The discriminator: the first node of a segment whose parent's r is not initialvalues.r, rebuilt with initialvalues.r
kk0=0;
for ss=1:TreeC.nSeg
    if TreeC.segparent(ss)>0 && PriceNodesC.r(TreeC.segparent(ss))~=iv_r
        kk0=TreeC.segnodes{ss}(1);
        break
    end
end
fprintf('Uncertain ReturnFn lags (a): there is a segment that starts after a branching node, should be one: %i \n',kk0>0)
children=TreeC.nodefirstchild(kk0)+(0:TreeC.nodenchild(kk0)-1);
clear PricePathH ParamPathH
PricePathH.r=PriceNodesC.r([kk0,kk0]);
ParamPathH.w=ParamNodesC.w([kk0,kk0]);
ParamPathH.rlag=[iv_r,iv_r];
Vnext=sum(VL(:,children).*reshape(TreeC.nodecondprob(children),1,[]),2);
Vh=ValueFnOnTransPath_InfHorz(PricePathH, ParamPathH, 2, gpuArray(reshape(Vnext,[N_a,N_z])), reshape(PL(:,:,children(1)),[1,N_a,N_z]), Params, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFnO, transpathoptionsbaseline, vfoptions);
Vh=gather(reshape(Vh,[N_a*N_z,2]));
dd=abs(Vh(:,1)-VL(:,kk0)); dd(isnan(dd))=0;
fprintf('Uncertain ReturnFn lags (a): the first node of a segment with initialvalues.r in place of r at its parent gives a V that differs by more than 1e-8, should be one: %i \n',max(dd)>1e-8)

%% (b) A single history (a sure switch to S=2 in period 2) vs ValueFnOnTransPath_InfHorz on the realised path
pi_SB=[0,1;0,1]; T1B=1; T2B=1;
Spath=[1,2*ones(1,T-1)];
idx=Spath+2*(tvec-1); % linear index of (S_t,t) in an N_S-by-T array
clear PricePathD ParamPathD
PricePathD.r=rS(idx);
ParamPathD.w=wS(idx);
V_finalB.S2=V_finalC.S2; Policy_finalB.S2=Policy_finalC.S2;
VtreeB=ValueFnOnUncertainTransPath_InfHorz(PricePathU, ParamPathU, T, T1B, T2B, pi_SB, 1, V_finalB, Policy_finalB, Params, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFnL, transpathoptionsV, vfoptions);
VD=ValueFnOnTransPath_InfHorz(PricePathD, ParamPathD, T, V_finalB.S2, Policy_finalB.S2, Params, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFnL, transpathoptionsV, vfoptions);
VtreeB=gather(reshape(VtreeB,[N_a*N_z,T])); VD=gather(reshape(VD,[N_a*N_z,T]));
dd=abs(VtreeB-VD); dd(VtreeB==VD)=0; dd(isnan(dd))=Inf;
fprintf('Uncertain ReturnFn lags (b): a single history with r_tminus1 is ValueFnOnTransPath_InfHorz on the realised path, V, this should be zero: %.3e \n',max(dd,[],'all'))

%% (c) x_Etplus1 in the discount factor: every node is one step from its children, discounting with sum_c p_c x_c
DFE=[DiscountFactorParamNames(:)',{'x_Etplus1'}];
DFT=[DiscountFactorParamNames(:)',{'x_tplus1'}];
DFO=[DiscountFactorParamNames(:)',{'xlead'}];
[VPathE,PolicyPathE]=ValueFnOnUncertainTransPath_InfHorz(PricePathU, ParamPathU, T, T1, T2, pi_SC, 1, V_finalX, Policy_finalX, Params, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, DFE, ReturnFnU, transpathoptionsV, vfoptions);
VPathT=ValueFnOnUncertainTransPath_InfHorz(PricePathU, ParamPathU, T, T1, T2, pi_SC, 1, V_finalX, Policy_finalX, Params, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, DFT, ReturnFnU, transpathoptionsV, vfoptions);
VE=gather(reshape(VPathE,[N_a*N_z,nNodesC]));
PE=gather(reshape(PolicyPathE,[1,N_a*N_z,nNodesC]));
VT=gather(reshape(VPathT,[N_a*N_z,nNodesC]));
errbranch=0; errsingle=0;
for kk=find(TreeC.nodedate<T)'
    children=TreeC.nodefirstchild(kk)+(0:TreeC.nodenchild(kk)-1);
    pkk=reshape(TreeC.nodecondprob(children),1,[]);
    clear PricePathH ParamPathH
    PricePathH.r=PriceNodesC.r([kk,kk]);
    ParamPathH.w=ParamNodesC.w([kk,kk]);
    ParamPathH.xlead=[sum(pkk.*PriceNodesC.x(children)),1]; % the second entry is never used
    Vnext=sum(VE(:,children).*pkk,2);
    Vh=ValueFnOnTransPath_InfHorz(PricePathH, ParamPathH, 2, gpuArray(reshape(Vnext,[N_a,N_z])), reshape(PE(:,:,children(1)),[1,N_a,N_z]), Params, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, DFO, ReturnFnU, transpathoptionsbaseline, vfoptions);
    Vh=gather(reshape(Vh,[N_a*N_z,2]));
    dd=abs(Vh(:,1)-VE(:,kk)); dd(Vh(:,1)==VE(:,kk))=0; dd(isnan(dd))=Inf;
    if TreeC.nodenchild(kk)>1
        errbranch=max(errbranch,max(dd));
    else
        errsingle=max(errsingle,max(dd));
    end
end
fprintf('Uncertain ReturnFn lags (c): x_Etplus1, at every branching node V is one step from (sum_c p_c x_c)(sum_c p_c V_c), this should be zero: %.3e \n',errbranch)
fprintf('Uncertain ReturnFn lags (c): x_Etplus1, at every node with one child V is one step from V_c with the discount beta*x_c, this should be zero: %.3e \n',errsingle)
dd=abs(VE-VT); dd(VE==VT)=0; dd(isnan(dd))=0;
fprintf('Uncertain ReturnFn lags (c): x_Etplus1 vs x_tplus1 (inside the expectation) on the tree, V differs by, should NOT be zero: %.3e \n',max(dd,[],'all'))

%% (d) General eqm with r_tminus1 in the ReturnFn: a sure switch vs TransitionPath_InfHorz
% The model of UncertainTPath_GE (a Cobb-Douglas firm, S=2 a 2 percent TFP loss)
Params.firmalpha=0.36;
Params.firmdelta=0.05;
Params.firmA=0.5;
FnsToEvaluate.K=@(aprime,a,z) a;
FnsToEvaluate.N=@(aprime,a,z) z;
GeneralEqmEqns.CapitalMarket=@(r,K,N,firmalpha,firmdelta,firmA) r-(firmalpha*firmA*(K^(firmalpha-1))*(N^(1-firmalpha))-firmdelta);
GeneralEqmEqns.LabourMarket=@(w,K,N,firmalpha,firmA) w-((1-firmalpha)*firmA*(K^firmalpha)*(N^(-firmalpha)));
Params.r=0.04; Params.w=1;
p_eqm=HeteroAgentStationaryEqm_InfHorz(n_d, n_a, n_z, 0, pi_z, d_grid, a_grid, z_grid, ReturnFnU, FnsToEvaluate, GeneralEqmEqns, Params, DiscountFactorParamNames, [], [], [], {'r','w'}, struct(), simoptions, vfoptions);
Params.r=p_eqm.r;
Params.w=p_eqm.w;
Params.r_tminus1=p_eqm.r;
[~,Policy_init]=ValueFnIter_InfHorz(n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z,ReturnFnU,Params,DiscountFactorParamNames,[],vfoptions);
AgentDist_initial=StationaryDist_InfHorz(Policy_init,n_d,n_a,n_z,pi_z,simoptions,Params,[]);
transpathoptions=transpathoptionsbaseline;
transpathoptions.GEnewprice=3;
transpathoptions.GEnewprice3.howtoupdate={'CapitalMarket','r',0,0.1; 'LabourMarket','w',0,0.1};
transpathoptions.maxiter=1000;
transpathoptions.verbose=0;
transpathoptions.toleranceGEprices=10^(-4);
transpathoptions.toleranceGEcondns=10^(-3);
transpathoptions.initialvalues.r=Params.r; % the economy was at its initial stationary eqm
transpathoptions.ReturnFn_finaleqm=ReturnFnU;
tolP=transpathoptions.toleranceGEprices;
PricePathShaper.r=min((1:1:T)/30,1);
PricePathShaper.w=min((1:1:T)/30,1);
ParamPathA.firmA=[0.5*ones(1,T); 0.49*ones(1,T)];
pi_SA=[0,1;0,1]; T1A=1; T2A=1;
[PricePathTreeA,SummaryA]=UncertainTransitionPath_InfHorz(PricePathShaper, ParamPathA, T, T1A, T2A, pi_SA, 1, AgentDist_initial, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, ReturnFnL, FnsToEvaluate, GeneralEqmEqns, GeneralEqmEqns, Params, DiscountFactorParamNames, transpathoptions, simoptions, vfoptions);
fprintf('Uncertain ReturnFn lags (d): converged before maxiter, should be one: %i \n',SummaryA.iterations<transpathoptions.maxiter)
pf2=SummaryA.finaleqm.S2.p_eqm;
PricePath0D.r=[Params.r, Params.r+(pf2.r-Params.r)*PricePathShaper.r(2:T)];
PricePath0D.w=[Params.w, Params.w+(pf2.w-Params.w)*PricePathShaper.w(2:T)];
ParamPathD2.firmA=[0.5, 0.49*ones(1,T-1)];
transpathoptionsD=rmfield(transpathoptions,'ReturnFn_finaleqm');
PricePathD=TransitionPath_InfHorz(PricePath0D, ParamPathD2, T, SummaryA.finaleqm.S2.V_final, AgentDist_initial, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, ReturnFnL, FnsToEvaluate, GeneralEqmEqns, Params, DiscountFactorParamNames, transpathoptionsD, simoptions, vfoptions, []);
diffA=max([max(abs(PricePathTreeA.r-gather(PricePathD.r(:))'),[],'all'),max(abs(PricePathTreeA.w-gather(PricePathD.w(:))'),[],'all')]);
fprintf('Uncertain ReturnFn lags (d): the tree with r_tminus1 vs TransitionPath_InfHorz, prices within 10*toleranceGEprices, should be one: %i \n',diffA<=10*tolP)
fprintf('Uncertain ReturnFn lags (d): for information, that difference is %.3e, after %i tree iterations \n',diffA,SummaryA.iterations)

%% (e) Refusals, each by its message
err=zeros(1,4);
% (e1) UncertainTransitionPath_InfHorz with a ReturnFn that uses _tminus1 and no transpathoptions.ReturnFn_finaleqm
transpathoptionsK=rmfield(transpathoptions,'ReturnFn_finaleqm');
try
    UncertainTransitionPath_InfHorz(PricePathShaper, ParamPathA, T, T1A, T2A, pi_SA, 1, AgentDist_initial, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, ReturnFnL, FnsToEvaluate, GeneralEqmEqns, GeneralEqmEqns, Params, DiscountFactorParamNames, transpathoptionsK, simoptions, vfoptions);
catch ME
    err(1)=contains(ME.message,'you must also give transpathoptions.ReturnFn_finaleqm');
end
% (e2) a ReturnFn _tplus1, in UncertainTransitionPath_InfHorz
Params.r_tplus1=Params.r;
ReturnFnK=@(aprime,a,z,r_tplus1,w,sigma) ReturnFn_nod_z_noe_nosemiz(aprime,a,z,r_tplus1,w,sigma);
try
    UncertainTransitionPath_InfHorz(PricePathShaper, ParamPathA, T, T1A, T2A, pi_SA, 1, AgentDist_initial, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, ReturnFnK, FnsToEvaluate, GeneralEqmEqns, GeneralEqmEqns, Params, DiscountFactorParamNames, transpathoptions, simoptions, vfoptions);
catch ME
    err(2)=contains(ME.message,'ReturnFn cannot use _tplus1 inputs');
end
% (e3) a discount factor name_Etplus1 of a name that is neither a price nor a ParamPath parameter
Params.sigma_Etplus1=1;
try
    ValueFnOnUncertainTransPath_InfHorz(PricePathU, ParamPathU, T, T1, T2, pi_SC, 1, V_finalC, Policy_finalC, Params, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, [DiscountFactorParamNames(:)',{'sigma_Etplus1'}], ReturnFnU, transpathoptionsV, vfoptions);
catch ME
    err(3)=contains(ME.message,'DiscountFactorParamNames contains sigma_Etplus1, but sigma is not in PricePath or ParamPath');
end
% (e4) a ReturnFn _tminus1 on the tree without its initial value
try
    ValueFnOnUncertainTransPath_InfHorz(PricePathU, ParamPathU, T, T1, T2, pi_SC, 1, V_finalC, Policy_finalC, Params, n_d,n_a,n_z, d_grid,a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFnL, transpathoptionsbaseline, vfoptions);
catch ME
    err(4)=contains(ME.message,'but it is not in transpathoptions.initialvalues');
end
fprintf('Uncertain ReturnFn lags (e1) a ReturnFn _tminus1 without transpathoptions.ReturnFn_finaleqm is refused, should be one: %i \n',err(1))
fprintf('Uncertain ReturnFn lags (e2) a ReturnFn _tplus1 is refused by UncertainTransitionPath_InfHorz, should be one: %i \n',err(2))
fprintf('Uncertain ReturnFn lags (e3) a discount factor name_Etplus1 of a name not on the path is refused, should be one: %i \n',err(3))
fprintf('Uncertain ReturnFn lags (e4) a ReturnFn _tminus1 without its initial value is refused, should be one: %i \n',err(4))

output=struct();

end

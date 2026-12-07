function output=CalibSGE_FHorzPType_MultiEqmCrossEqm(n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,z_grid2,pi_z2,Params,Params2,DiscountFactorParamNames,AgeWeightParamNames,PTypeDistParamNames,jequaloneDist,jequaloneDist2,GEPriceParamNames,vfoptions,simoptions)
% CalibStationaryGeneralEqmTests part 25: references between equilibria, <AggVarName>_eqm<j> as an input of the GE eqns.
% (a) joint: two extra GE prices xi, zeta with conditions xi-K_eqm1 and zeta-K_eqm2, in both equilibria: each equilibrium's
%     conditions read both equilibria's aggregate K (vs K built by hand from each equilibrium's agent distribution)
% (b) nested: GovBudget gains phiK*K_eqm1 (phiK=0 in equilibrium 1, which gets the placeholder K_eqm1=0; phiK=0.02 in equilibrium
%     2): equilibrium 2's inner general eqm uses equilibrium 1's K. Against a hand-built two-step solve (equilibrium 1's general eqm
%     and its K, then equilibrium 2's general eqm with K_eqm1 set to it); and the reference moves equilibrium 2's Tr (NOT zero)
% (c) nested: equilibrium 1 names K_eqm1 with no value given in multieqm.Params{1}: the objective errors

ReturnFn=@(d,aprime,a,z,r,tau,Tr,tau_c,kappa_j,alpha,delta,A,sigma,eta,varphi) ReturnFn_FHorz(d,aprime,a,z,r,tau,Tr,tau_c,kappa_j,alpha,delta,A,sigma,eta,varphi);
FnsToEvaluate.K=@(d,aprime,a,z) a;
FnsToEvaluate.N=@(d,aprime,a,z,kappa_j) kappa_j*z*d;
FnsToEvaluate.C=@(d,aprime,a,z,r,tau,Tr,tau_c,kappa_j,alpha,delta,A) ((1+r)*a+(1-tau)*((1-alpha)*A*((r+delta)/(alpha*A))^(alpha/(alpha-1)))*kappa_j*z*d+Tr-aprime)/(1+tau_c);
FnsToEvaluate.H=@(d,aprime,a,z) d;
GeneralEqmEqns.CapitalMarket=@(r,K,N,alpha,delta,A) r-(alpha*A*(K^(alpha-1))*(N^(1-alpha))-delta);
GeneralEqmEqns.GovBudget=@(tau,r,N,Tr,alpha,delta,A) tau*((1-alpha)*A*((r+delta)/(alpha*A))^(alpha/(alpha-1)))*N-Tr;
GeneralEqmEqns.ConsTax=@(tau_c,C,G) tau_c*C-G;

heteroagentoptions=struct();
heteroagentoptions.fminalgo=1;
heteroagentoptions.toleranceGEprices=1e-7;
heteroagentoptions.toleranceGEcondns=1e-7;
heteroagentoptions.verbose=0;
p_eqm=HeteroAgentStationaryEqm_Case1_FHorz_PType(n_d,n_a,n_z,N_j,Names_i,0,pi_z,d_grid,a_grid,z_grid,jequaloneDist,ReturnFn,FnsToEvaluate,GeneralEqmEqns,Params,DiscountFactorParamNames,AgeWeightParamNames,PTypeDistParamNames,GEPriceParamNames,heteroagentoptions,simoptions,vfoptions);
p_eqm2=HeteroAgentStationaryEqm_Case1_FHorz_PType(n_d,n_a,n_z,N_j,Names_i,0,pi_z2,d_grid,a_grid,z_grid2,jequaloneDist2,ReturnFn,FnsToEvaluate,GeneralEqmEqns,Params2,DiscountFactorParamNames,AgeWeightParamNames,PTypeDistParamNames,GEPriceParamNames,heteroagentoptions,simoptions,vfoptions);
for pp=1:length(GEPriceParamNames)
    Params.(GEPriceParamNames{pp})=p_eqm.(GEPriceParamNames{pp});
    Params2.(GEPriceParamNames{pp})=p_eqm2.(GEPriceParamNames{pp});
end
peq=[Params.r;Params.Tr;Params.tau_c];
peq2=[Params2.r;Params2.Tr;Params2.tau_c];

% Shocks and options as CalibrateOLGModel_PType sets them up
[z_gridvals_J,pi_z_J,vfoptionsJ]=ExogShockSetup_FHorz_PType(n_z,z_grid,pi_z,N_j,Names_i,Params,vfoptions,3,0);
simoptionsJ=simoptions;
simoptionsJ.e_gridvals_J=vfoptionsJ.e_gridvals_J;
simoptionsJ.pi_e_J=vfoptionsJ.pi_e_J;
vfoptionsJ.alreadygridvals=1;
simoptionsJ.alreadygridvals=1;
simoptionsJ.warnjequaloneptypeasdim=0;
[z_gridvals_J2,pi_z_J2,vfoptionsJ2]=ExogShockSetup_FHorz_PType(n_z,z_grid2,pi_z2,N_j,Names_i,Params2,vfoptions,3,0);
simoptionsJ2=simoptions;
simoptionsJ2.e_gridvals_J=vfoptionsJ2.e_gridvals_J;
simoptionsJ2.pi_e_J=vfoptionsJ2.pi_e_J;
vfoptionsJ2.alreadygridvals=1;
simoptionsJ2.alreadygridvals=1;
simoptionsJ2.warnjequaloneptypeasdim=0;

% K of each equilibrium, by hand, at its equilibrium prices
[~,Policy]=ValueFnIter_Case1_FHorz_PType(n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_gridvals_J,pi_z_J,ReturnFn,Params,DiscountFactorParamNames,vfoptionsJ);
StationaryDist=StationaryDist_Case1_FHorz_PType(jequaloneDist,AgeWeightParamNames,PTypeDistParamNames,Policy,n_d,n_a,n_z,N_j,Names_i,pi_z_J,Params,simoptionsJ);
AggVars1=EvalFnOnAgentDist_AggVars_FHorz_Case1_PType(StationaryDist,Policy,FnsToEvaluate,Params,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_gridvals_J,simoptionsJ);
[~,Policy2]=ValueFnIter_Case1_FHorz_PType(n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_gridvals_J2,pi_z_J2,ReturnFn,Params2,DiscountFactorParamNames,vfoptionsJ2);
StationaryDist2=StationaryDist_Case1_FHorz_PType(jequaloneDist2,AgeWeightParamNames,PTypeDistParamNames,Policy2,n_d,n_a,n_z,N_j,Names_i,pi_z_J2,Params2,simoptionsJ2);
AggVars2=EvalFnOnAgentDist_AggVars_FHorz_Case1_PType(StationaryDist2,Policy2,FnsToEvaluate,Params2,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_gridvals_J2,simoptionsJ2);
K1=gather(AggVars1.K.Mean); K2=gather(AggVars2.K.Mean);
fprintf('CrossEqm: K of equilibrium 1 %8.5f, of equilibrium 2 %8.5f \n',K1,K2)

%% Common setup of the objectives
TM=struct();
TM.AllStats.K.Mean=1;
TM.AllStats.H.Mean=1;
CalibParamNames={'beta','varphi'};
calibparamsvec0=[Params.beta; Params.varphi];
caliboptionsN=struct();
caliboptionsN.verbose=0;
caliboptionsN.constrainpositive={};
caliboptionsN.constrainpositivemethod='softplus';
caliboptionsN.constrain0to1={};
caliboptionsN.constrainAtoB={};
caliboptionsN.relativeGEweight=10;
caliboptionsN.useCustomModelStats=0;
caliboptionsN.calibrateshocks=0;
caliboptionsN.calibsemiexo=0;
caliboptionsN.whichcombos=1;
caliboptionsN.nCalibParamsNonGE=2;
caliboptionsN.metric='sum_squared';
[calibparamsvec0,caliboptionsN]=ParameterConstraints_PType_TransformParamsToUnconstrained(calibparamsvec0,[0;1;2],CalibParamNames,[1,0;2,0],caliboptionsN,1);
[targetmomentvec,usingallstats,usinglcp,usingcustomstats,allstatmomentnames,allstatcummomentsizes,AllStats_whichstats,FnsToEvaluate_AllStats,acsmomentnames,acscummomentsizes,ACStats_whichstats,FnsToEvaluate_ACStats,cmsmomentnames,cmscummomentsizes,selectors,usingautocorr,autocorrmomentnames,autocorrcummomentsizes,FnsToEvaluate_AutoCorr,autocorrtimehorizons,usingcrosssec,crosssecmomentnames,crossseccummomentsizes,FnsToEvaluate_CrossSec,usingagecrosssec,agecrosssecmomentnames,agecrossseccummomentsizes,FnsToEvaluate_AgeCrossSec]=SetupTargetMoments_FHorz(TM,FnsToEvaluate,1,N_j,simoptions,Names_i);
caliboptionsN.selectors=selectors;
caliboptionsN.logmoments=zeros(length(targetmomentvec),1);
caliboptionsN.weights=ones(length(targetmomentvec),1);
caliboptionsN.vectoroutput=1;
nmom=length(targetmomentvec);
statsargs={usingallstats,usinglcp,usingcustomstats,targetmomentvec,allstatmomentnames,acsmomentnames,cmsmomentnames,allstatcummomentsizes,acscummomentsizes,cmscummomentsizes,AllStats_whichstats,ACStats_whichstats,FnsToEvaluate_AllStats,FnsToEvaluate_ACStats,usingautocorr,autocorrmomentnames,autocorrcummomentsizes,FnsToEvaluate_AutoCorr,autocorrtimehorizons,usingcrosssec,crosssecmomentnames,crossseccummomentsizes,FnsToEvaluate_CrossSec,usingagecrosssec,agecrosssecmomentnames,agecrossseccummomentsizes,FnsToEvaluate_AgeCrossSec};

%% (a) joint: the GE conditions of every equilibrium read both equilibria's K
GEPriceParamNamesA=[GEPriceParamNames,{'xi','zeta'}];
GeneralEqmEqnsA=GeneralEqmEqns;
GeneralEqmEqnsA.RefEqm1=@(xi,K_eqm1) xi-K_eqm1;
GeneralEqmEqnsA.RefEqm2=@(zeta,K_eqm2) zeta-K_eqm2;
ParamsA=Params;
ParamsA.xi=0.5; ParamsA.zeta=0.7;
heteroagentoptionsJ=struct();
heteroagentoptionsJ.outputGEstruct=2;
heteroagentoptionsJ.multiGEweights=ones(1,5);
heteroagentoptionsJ.constrainpositive={};
heteroagentoptionsJ.constrainpositivemethod='softplus';
heteroagentoptionsJ.constrain0to1={};
heteroagentoptionsJ.constrainAtoB={};
heteroagentoptionsJ.useCustomModelStats=0;
heteroagentoptionsJ.useintermediateEqns=0;
heteroagentoptionsJ.GEptype=zeros(1,5);
[~,heteroagentoptionsJ]=ParameterConstraints_TransformParamsToUnconstrained([peq;0.5;0.7],0:1:5,GEPriceParamNamesA,heteroagentoptionsJ,1);
caliboptions=caliboptionsN;
caliboptions.constrainpositive=[caliboptionsN.constrainpositive; heteroagentoptionsJ.constrainpositive];
caliboptions.constrainAtoB=[caliboptionsN.constrainAtoB; heteroagentoptionsJ.constrainAtoB];
caliboptions.constrain0to1=[caliboptionsN.constrain0to1; heteroagentoptionsJ.constrain0to1];
caliboptions.constrainpositivesoftplus=[caliboptionsN.constrainpositivesoftplus; heteroagentoptionsJ.constrainpositivesoftplus];
caliboptions.constrainAtoBlimits=zeros(7,2);
GEeqnNamesA=fieldnames(GeneralEqmEqnsA);
GeneralEqmEqnsCellA=cell(1,5);
for gg=1:5
    GeneralEqmEqnParamNamesA(gg).Names=getAnonymousFnInputNames(GeneralEqmEqnsA.(GEeqnNamesA{gg}));
    GeneralEqmEqnsCellA{gg}=GeneralEqmEqnsA.(GEeqnNamesA{gg});
end
multieqmA=struct('Neqm',2,'weights',[0.5,0.5],'nCommonEntries',2,'nGEEntries',5);
multieqmA.Params={struct(),struct('tau',0.25)};
multijointargs=[{[CalibParamNames,GEPriceParamNamesA],n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,{z_gridvals_J,z_gridvals_J2},{pi_z_J,pi_z_J2},ReturnFn,ParamsA,DiscountFactorParamNames,{jequaloneDist,jequaloneDist2},AgeWeightParamNames,GEPriceParamNamesA,PTypeDistParamNames,[],FnsToEvaluate,GeneralEqmEqnsCellA,GEeqnNamesA,GeneralEqmEqnParamNamesA},statsargs,{7,[1,0;2,0;3,0;4,0;5,0;6,0;7,0],(0:1:7)',ones(7,2),zeros(7,1),zeros(N_j,1)}];
try
    [oM,~]=CalibrateOLGModel_PType_MultiEqm_Joint_objectivefn([calibparamsvec0; peq; 0.5; 0.7; peq2; 0.5; 0.7],multijointargs{:},caliboptions,heteroagentoptionsJ,{vfoptionsJ,vfoptionsJ2},{simoptionsJ,simoptionsJ2},multieqmA);
    oM=gather(oM(:));
    g1=oM(nmom+1:nmom+5); g2=oM(nmom+6:nmom+10);
    % RefEqm1 and RefEqm2 are the 4th and 5th conditions of each equilibrium; both equilibria have xi=0.5, zeta=0.7
    da=max(abs([g1(4)-(0.5-K1); g1(5)-(0.7-K2); g2(4)-(0.5-K1); g2(5)-(0.7-K2)]));
    % the first three conditions are those at the equilibrium prices (near zero)
    dgeq=max(abs([g1(1:3);g2(1:3)]));
    failed=0;
catch err
    fprintf('CrossEqm (a) errored: %s \n',[err.message,' [in ',err.stack(1).name,' line ',num2str(err.stack(1).line),']'])
    da=1; dgeq=1; failed=1;
end
fprintf('CrossEqm (a): joint, both equilibria''s GE conditions read K_eqm1 and K_eqm2 (vs hand-built K), this should be zero: %.3e; did not run, this should be zero: %.3e \n',da,failed)
fprintf('CrossEqm (a): the model''s own GE conditions at the equilibrium prices, should be near zero: %.3e \n',dgeq)

%% (b) nested: equilibrium 2's general eqm uses equilibrium 1's K
GeneralEqmEqnsB=GeneralEqmEqns;
GeneralEqmEqnsB.GovBudget=@(tau,r,N,Tr,alpha,delta,A,phiK,K_eqm1) tau*((1-alpha)*A*((r+delta)/(alpha*A))^(alpha/(alpha-1)))*N+phiK*K_eqm1-Tr;
% By hand: equilibrium 1 (phiK=0) and its K, then equilibrium 2 with K_eqm1 set to it
ParamsB1=Params; ParamsB1.phiK=0; ParamsB1.K_eqm1=0;
p_B1=HeteroAgentStationaryEqm_Case1_FHorz_PType(n_d,n_a,n_z,N_j,Names_i,0,pi_z,d_grid,a_grid,z_grid,jequaloneDist,ReturnFn,FnsToEvaluate,GeneralEqmEqnsB,ParamsB1,DiscountFactorParamNames,AgeWeightParamNames,PTypeDistParamNames,GEPriceParamNames,heteroagentoptions,simoptions,vfoptions);
for pp=1:length(GEPriceParamNames)
    ParamsB1.(GEPriceParamNames{pp})=p_B1.(GEPriceParamNames{pp});
end
[~,PolicyB1]=ValueFnIter_Case1_FHorz_PType(n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_gridvals_J,pi_z_J,ReturnFn,ParamsB1,DiscountFactorParamNames,vfoptionsJ);
StationaryDistB1=StationaryDist_Case1_FHorz_PType(jequaloneDist,AgeWeightParamNames,PTypeDistParamNames,PolicyB1,n_d,n_a,n_z,N_j,Names_i,pi_z_J,ParamsB1,simoptionsJ);
AggVarsB1=EvalFnOnAgentDist_AggVars_FHorz_Case1_PType(StationaryDistB1,PolicyB1,FnsToEvaluate,ParamsB1,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_gridvals_J,simoptionsJ);
ParamsB2=Params2; ParamsB2.phiK=0.02; ParamsB2.K_eqm1=gather(AggVarsB1.K.Mean);
p_B2=HeteroAgentStationaryEqm_Case1_FHorz_PType(n_d,n_a,n_z,N_j,Names_i,0,pi_z2,d_grid,a_grid,z_grid2,jequaloneDist2,ReturnFn,FnsToEvaluate,GeneralEqmEqnsB,ParamsB2,DiscountFactorParamNames,AgeWeightParamNames,PTypeDistParamNames,GEPriceParamNames,heteroagentoptions,simoptions,vfoptions);
pB2=[p_B2.r;p_B2.Tr;p_B2.tau_c];
% The multi-equilibrium nested objective (the inner solves start from the hand-built equilibria's prices)
GEinner.heteroagentoptions=heteroagentoptions;
GEinner.heteroagentoptions.outputGEstruct=2;
GEinner.z_grid=z_grid;
GEinner.pi_z=pi_z;
GEinner.vfoptions=vfoptions;
GEinner.simoptions=simoptions;
GEinner2=GEinner;
GEinner2.z_grid=z_grid2;
GEinner2.pi_z=pi_z2;
multieqmB=struct('Neqm',2,'weights',[0.5,0.5],'nCommonEntries',2,'nGEEntries',0);
multieqmB.Params={struct('phiK',0,'K_eqm1',0),struct('tau',0.25,'phiK',0.02,'r',p_eqm2.r,'Tr',p_eqm2.Tr,'tau_c',p_eqm2.tau_c)};
multinestedargs=[{CalibParamNames,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,{z_gridvals_J,z_gridvals_J2},{pi_z_J,pi_z_J2},ReturnFn,Params,DiscountFactorParamNames,{jequaloneDist,jequaloneDist2},AgeWeightParamNames,GEPriceParamNames,PTypeDistParamNames,[],FnsToEvaluate,GeneralEqmEqnsB},statsargs,{2,[1,0;2,0],[0;1;2],ones(2,2),zeros(2,1),zeros(N_j,1)}];
try
    [~,GEnM]=CalibrateOLGModel_PType_MultiEqm_Nested_objectivefn(calibparamsvec0,multinestedargs{:},caliboptionsN,{GEinner,GEinner2},{vfoptionsJ,vfoptionsJ2},{simoptionsJ,simoptionsJ2},multieqmB);
    db1=max(abs(GEnM.eqm{2}.prices-pB2));
    db2=max(abs(GEnM.eqm{2}.conditions));
    dbmove=abs(pB2(2)-peq2(2));
    failed=0;
catch err
    fprintf('CrossEqm (b) errored: %s \n',[err.message,' [in ',err.stack(1).name,' line ',num2str(err.stack(1).line),']'])
    db1=1; db2=1; dbmove=0; failed=1;
end
fprintf('CrossEqm (b): nested, equilibrium 2''s GE prices vs the hand-built two-step solve, should be near zero: %.3e; its GE conditions, should be near zero: %.3e; did not run, this should be zero: %.3e \n',db1,db2,failed)
fprintf('CrossEqm (b): phiK*K_eqm1 moves equilibrium 2''s Tr, this should NOT be zero: %.3e \n',dbmove)

%% (c) nested: a reference to an equilibrium not yet solved, with no value given, errors
multieqmC=multieqmB;
multieqmC.Params{1}=struct('phiK',0); % no K_eqm1 for equilibrium 1
errored=0;
try
    CalibrateOLGModel_PType_MultiEqm_Nested_objectivefn(calibparamsvec0,multinestedargs{:},caliboptionsN,{GEinner,GEinner2},{vfoptionsJ,vfoptionsJ2},{simoptionsJ,simoptionsJ2},multieqmC);
catch
    errored=1;
end
fprintf('CrossEqm (c): nested, equilibrium 1 names K_eqm1 with no value given: did not error, this should be zero: %i \n',1-errored)

output=struct();
output.K1=K1;
output.K2=K2;

end

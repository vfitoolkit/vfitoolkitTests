function output=CalibSGE_FHorzPType_MultiEqmObjectives(n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,z_grid2,pi_z2,Params,Params2,DiscountFactorParamNames,AgeWeightParamNames,PTypeDistParamNames,jequaloneDist,jequaloneDist2,GEPriceParamNames,vfoptions,simoptions)
% CalibStationaryGeneralEqmTests part 24: the multi-equilibrium objectives against the one-equilibrium objectives, exactly.
% The objectives are set up by hand, as CalibrateOLGModel_PType sets them up (as in CalibStationaryGeneralEqmTests part 14).
% (a) Neqm=1, no overrides, joint: vectoroutput 0, 1 and 2 equal the one-equilibrium joint objective
% (b) Neqm=1, nested, vectoroutput 1: moments and GE prices equal the one-equilibrium nested objective
% (c) Neqm=2 identical equilibria, joint, vectoroutput 1: the moments of one equilibrium, then its GE conditions twice
% (d) Neqm=2 different equilibria (equilibrium 2: tau 0.25, the sigma_z=0.05 shock), weights 0.3/0.7, joint: the weighted average of
%     the one-equilibrium moments, each equilibrium's GE conditions, GEout.eqm{2}.currentmomentvec; the scalar objective against its
%     formula; the averaged moments differ from either equilibrium's (should NOT be zero)
% (e) the same two equilibria, nested (inner GE solves started 10% off): the weighted average of the one-equilibrium nested moments,
%     and each equilibrium's GE prices

ReturnFn=@(d,aprime,a,z,r,tau,Tr,tau_c,kappa_j,alpha,delta,A,sigma,eta,varphi) ReturnFn_FHorz(d,aprime,a,z,r,tau,Tr,tau_c,kappa_j,alpha,delta,A,sigma,eta,varphi);
FnsToEvaluate.K=@(d,aprime,a,z) a;
FnsToEvaluate.N=@(d,aprime,a,z,kappa_j) kappa_j*z*d;
FnsToEvaluate.C=@(d,aprime,a,z,r,tau,Tr,tau_c,kappa_j,alpha,delta,A) ((1+r)*a+(1-tau)*((1-alpha)*A*((r+delta)/(alpha*A))^(alpha/(alpha-1)))*kappa_j*z*d+Tr-aprime)/(1+tau_c);
FnsToEvaluate.H=@(d,aprime,a,z) d;
GeneralEqmEqns.CapitalMarket=@(r,K,N,alpha,delta,A) r-(alpha*A*(K^(alpha-1))*(N^(1-alpha))-delta);
GeneralEqmEqns.GovBudget=@(tau,r,N,Tr,alpha,delta,A) tau*((1-alpha)*A*((r+delta)/(alpha*A))^(alpha/(alpha-1)))*N-Tr;
GeneralEqmEqns.ConsTax=@(tau_c,C,G) tau_c*C-G;

%% The general eqm of each equilibrium at the truth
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
fprintf('ObjectiveEquivalence: equilibrium 1 GE prices %8.5f %8.5f %8.5f; equilibrium 2 %8.5f %8.5f %8.5f \n',peq,peq2)

%% Targets (their values do not matter here, only which moments they name): grouped and per type
TM=struct();
TM.AllStats.K.Mean=1;
TM.AllStats.H.typeA.Mean=1;
TM.AllStats.H.StdDeviation=1;
TM.AgeConditionalStats.K.Mean=ones(1,N_j);

%% Both kinds of objective, set up as CalibrateOLGModel_PType sets them up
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
heteroagentoptionsJ=struct();
heteroagentoptionsJ.outputGEstruct=2;
heteroagentoptionsJ.multiGEweights=ones(1,3);
heteroagentoptionsJ.constrainpositive={};
heteroagentoptionsJ.constrainpositivemethod='softplus';
heteroagentoptionsJ.constrain0to1={};
heteroagentoptionsJ.constrainAtoB={};
heteroagentoptionsJ.useCustomModelStats=0;
heteroagentoptionsJ.useintermediateEqns=0;
heteroagentoptionsJ.GEptype=zeros(1,3);
[~,heteroagentoptionsJ]=ParameterConstraints_TransformParamsToUnconstrained(peq,0:1:3,GEPriceParamNames,heteroagentoptionsJ,1);
caliboptions=caliboptionsN;
caliboptions.constrainpositive=[caliboptionsN.constrainpositive; heteroagentoptionsJ.constrainpositive];
caliboptions.constrainAtoB=[caliboptionsN.constrainAtoB; heteroagentoptionsJ.constrainAtoB];
caliboptions.constrain0to1=[caliboptionsN.constrain0to1; heteroagentoptionsJ.constrain0to1];
caliboptions.constrainpositivesoftplus=[caliboptionsN.constrainpositivesoftplus; heteroagentoptionsJ.constrainpositivesoftplus];
caliboptions.constrainAtoBlimits=zeros(5,2);
GEeqnNames=fieldnames(GeneralEqmEqns);
GeneralEqmEqnsCell=cell(1,3);
for gg=1:3
    GeneralEqmEqnParamNames(gg).Names=getAnonymousFnInputNames(GeneralEqmEqns.(GEeqnNames{gg}));
    GeneralEqmEqnsCell{gg}=GeneralEqmEqns.(GEeqnNames{gg});
end
[targetmomentvec,usingallstats,usinglcp,usingcustomstats,allstatmomentnames,allstatcummomentsizes,AllStats_whichstats,FnsToEvaluate_AllStats,acsmomentnames,acscummomentsizes,ACStats_whichstats,FnsToEvaluate_ACStats,cmsmomentnames,cmscummomentsizes,selectors,usingautocorr,autocorrmomentnames,autocorrcummomentsizes,FnsToEvaluate_AutoCorr,autocorrtimehorizons,usingcrosssec,crosssecmomentnames,crossseccummomentsizes,FnsToEvaluate_CrossSec,usingagecrosssec,agecrosssecmomentnames,agecrossseccummomentsizes,FnsToEvaluate_AgeCrossSec]=SetupTargetMoments_FHorz(TM,FnsToEvaluate,1,N_j,simoptions,Names_i);
caliboptions.selectors=selectors;
caliboptionsN.selectors=selectors;
caliboptions.logmoments=zeros(length(targetmomentvec),1);
caliboptionsN.logmoments=caliboptions.logmoments;
caliboptions.weights=ones(length(targetmomentvec),1);
caliboptionsN.weights=caliboptions.weights;
nmom=length(targetmomentvec);
jointargs={[CalibParamNames,GEPriceParamNames],n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_gridvals_J,pi_z_J,ReturnFn,Params,DiscountFactorParamNames,jequaloneDist,AgeWeightParamNames,GEPriceParamNames,PTypeDistParamNames,[],FnsToEvaluate,GeneralEqmEqnsCell,GEeqnNames,GeneralEqmEqnParamNames,usingallstats,usinglcp,usingcustomstats,targetmomentvec,allstatmomentnames,acsmomentnames,cmsmomentnames,allstatcummomentsizes,acscummomentsizes,cmscummomentsizes,AllStats_whichstats,ACStats_whichstats,FnsToEvaluate_AllStats,FnsToEvaluate_ACStats,usingautocorr,autocorrmomentnames,autocorrcummomentsizes,FnsToEvaluate_AutoCorr,autocorrtimehorizons,usingcrosssec,crosssecmomentnames,crossseccummomentsizes,FnsToEvaluate_CrossSec,usingagecrosssec,agecrosssecmomentnames,agecrossseccummomentsizes,FnsToEvaluate_AgeCrossSec,5,[1,0;2,0;3,0;4,0;5,0],[0;1;2;3;4;5],ones(5,2),zeros(5,1),zeros(N_j,1)};
jointargs2=jointargs; % equilibrium 2 for the one-equilibrium objective
jointargs2{9}=z_gridvals_J2; jointargs2{10}=pi_z_J2; jointargs2{12}=Params2; jointargs2{14}=jequaloneDist2;
ParamsOff=Params; % the inner GE solves start 10% off the equilibrium
ParamsOff.r=1.1*peq(1); ParamsOff.Tr=0.9*peq(2); ParamsOff.tau_c=1.1*peq(3);
ParamsOff2=ParamsOff;
ParamsOff2.tau=0.25;
ParamsOff2.r=1.1*peq2(1); ParamsOff2.Tr=0.9*peq2(2); ParamsOff2.tau_c=1.1*peq2(3);
nestedargs={CalibParamNames,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_gridvals_J,pi_z_J,ReturnFn,ParamsOff,DiscountFactorParamNames,jequaloneDist,AgeWeightParamNames,GEPriceParamNames,PTypeDistParamNames,[],FnsToEvaluate,GeneralEqmEqns,usingallstats,usinglcp,usingcustomstats,targetmomentvec,allstatmomentnames,acsmomentnames,cmsmomentnames,allstatcummomentsizes,acscummomentsizes,cmscummomentsizes,AllStats_whichstats,ACStats_whichstats,FnsToEvaluate_AllStats,FnsToEvaluate_ACStats,usingautocorr,autocorrmomentnames,autocorrcummomentsizes,FnsToEvaluate_AutoCorr,autocorrtimehorizons,usingcrosssec,crosssecmomentnames,crossseccummomentsizes,FnsToEvaluate_CrossSec,usingagecrosssec,agecrosssecmomentnames,agecrossseccummomentsizes,FnsToEvaluate_AgeCrossSec,2,[1,0;2,0],[0;1;2],ones(2,2),zeros(2,1),zeros(N_j,1)};
nestedargs2=nestedargs;
nestedargs2{9}=z_gridvals_J2; nestedargs2{10}=pi_z_J2; nestedargs2{12}=ParamsOff2; nestedargs2{14}=jequaloneDist2;
GEinner.heteroagentoptions=heteroagentoptions;
GEinner.heteroagentoptions.outputGEstruct=2;
GEinner.z_grid=z_grid;
GEinner.pi_z=pi_z;
GEinner.vfoptions=vfoptions;
GEinner.simoptions=simoptions;
GEinner2=GEinner;
GEinner2.z_grid=z_grid2;
GEinner2.pi_z=pi_z2;

% The multi-equilibrium argument lists: the same, with the shocks and the age-one distribution as cells over the equilibria
multijointargs1=jointargs; multijointargs1{9}={z_gridvals_J}; multijointargs1{10}={pi_z_J}; multijointargs1{14}={jequaloneDist};
multijointargs2=jointargs; multijointargs2{9}={z_gridvals_J,z_gridvals_J2}; multijointargs2{10}={pi_z_J,pi_z_J2}; multijointargs2{14}={jequaloneDist,jequaloneDist2};
multijointargs2same=jointargs; multijointargs2same{9}={z_gridvals_J,z_gridvals_J}; multijointargs2same{10}={pi_z_J,pi_z_J}; multijointargs2same{14}={jequaloneDist,jequaloneDist};
multinestedargs1=nestedargs; multinestedargs1{9}={z_gridvals_J}; multinestedargs1{10}={pi_z_J}; multinestedargs1{14}={jequaloneDist};
multinestedargs2=nestedargs; multinestedargs2{9}={z_gridvals_J,z_gridvals_J2}; multinestedargs2{10}={pi_z_J,pi_z_J2}; multinestedargs2{14}={jequaloneDist,jequaloneDist2};
multieqm1=struct('Neqm',1,'weights',1,'nCommonEntries',2,'nGEEntries',3);
multieqm1.Params={struct()};

%% (a) Neqm=1, joint, vectoroutput 0, 1 and 2
calibparamsvecJ=[calibparamsvec0; peq]; % (no constraints on the GE prices, so they enter untransformed)
da=zeros(1,3);
failed=0;
for vo=0:2
    caliboptions.vectoroutput=vo;
    try
        [o1,G1]=CalibrateOLGModel_PType_Joint_objectivefn(calibparamsvecJ,jointargs{:},caliboptions,heteroagentoptionsJ,vfoptionsJ,simoptionsJ);
        [oM,GM]=CalibrateOLGModel_PType_MultiEqm_Joint_objectivefn(calibparamsvecJ,multijointargs1{:},caliboptions,heteroagentoptionsJ,{vfoptionsJ},{simoptionsJ},multieqm1);
        if numel(o1)==numel(oM)
            da(vo+1)=max(abs(gather(o1(:))-gather(oM(:))));
        else
            da(vo+1)=1;
        end
        if vo==1
            dpa=max(abs(G1.prices-GM.prices)); dga=max(abs(G1.conditions-GM.conditions));
        end
    catch err
        fprintf('ObjectiveEquivalence (a) errored: %s \n',[err.message,' [in ',err.stack(1).name,' line ',num2str(err.stack(1).line),']'])
        da(vo+1)=1; dpa=1; dga=1; failed=1;
    end
end
% (one check per output form, each on its own line: a label with digits after the colon would be read as a value by CoreSummary)
fprintf('ObjectiveEquivalence (a): Neqm=1 joint vs the one-equilibrium joint objective, scalar output, this should be zero: %.3e \n',da(1))
fprintf('ObjectiveEquivalence (a): Neqm=1 joint vs the one-equilibrium joint objective, moments and GE conditions output, this should be zero: %.3e \n',da(2))
fprintf('ObjectiveEquivalence (a): Neqm=1 joint vs the one-equilibrium joint objective, least-squares residuals output, this should be zero: %.3e \n',da(3))
fprintf('ObjectiveEquivalence (a): GEout.prices, this should be zero: %.3e; GEout.conditions, this should be zero: %.3e; did not run, this should be zero: %.3e \n',dpa,dga,failed)

%% (b) Neqm=1, nested
caliboptionsN.vectoroutput=1;
try
    [mn,GEn]=CalibrateOLGModel_PType_Nested_objectivefn(calibparamsvec0,nestedargs{:},caliboptionsN,GEinner,vfoptionsJ,simoptionsJ);
    [mnM,GEnM]=CalibrateOLGModel_PType_MultiEqm_Nested_objectivefn(calibparamsvec0,multinestedargs1{:},caliboptionsN,{GEinner},{vfoptionsJ},{simoptionsJ},multieqm1);
    db=max(abs(gather(mn(:))-gather(mnM(:)))); dbp=max(abs(GEn.prices-GEnM.prices)); dbc=max(abs(GEn.conditions-GEnM.conditions));
    failed=0;
catch err
    fprintf('ObjectiveEquivalence (b) errored: %s \n',[err.message,' [in ',err.stack(1).name,' line ',num2str(err.stack(1).line),']'])
    db=1; dbp=1; dbc=1; failed=1;
end
fprintf('ObjectiveEquivalence (b): Neqm=1 nested vs the one-equilibrium nested objective, moments, this should be zero: %.3e; inner GE prices, this should be zero: %.3e; GE conditions, this should be zero: %.3e; did not run, this should be zero: %.3e \n',db,dbp,dbc,failed)

%% (c) Neqm=2 identical equilibria, joint
caliboptions.vectoroutput=1;
multieqm2same=struct('Neqm',2,'weights',[0.5,0.5],'nCommonEntries',2,'nGEEntries',3);
multieqm2same.Params={struct(),struct()};
try
    [o1,~]=CalibrateOLGModel_PType_Joint_objectivefn(calibparamsvecJ,jointargs{:},caliboptions,heteroagentoptionsJ,vfoptionsJ,simoptionsJ);
    [oM,~]=CalibrateOLGModel_PType_MultiEqm_Joint_objectivefn([calibparamsvec0; peq; peq],multijointargs2same{:},caliboptions,heteroagentoptionsJ,{vfoptionsJ,vfoptionsJ},{simoptionsJ,simoptionsJ},multieqm2same);
    o1=gather(o1(:)); oM=gather(oM(:));
    if numel(oM)==nmom+6
        dc=max(abs(oM-[o1(1:nmom); o1(nmom+1:nmom+3); o1(nmom+1:nmom+3)]));
    else
        dc=1;
    end
    failed=0;
catch err
    fprintf('ObjectiveEquivalence (c) errored: %s \n',[err.message,' [in ',err.stack(1).name,' line ',num2str(err.stack(1).line),']'])
    dc=1; failed=1;
end
fprintf('ObjectiveEquivalence (c): Neqm=2 identical equilibria, joint: [moments of one; GE conditions twice], this should be zero: %.3e; did not run, this should be zero: %.3e \n',dc,failed)

%% (d) Neqm=2 different equilibria, weights 0.3/0.7, joint
w=[0.3,0.7];
multieqm2=struct('Neqm',2,'weights',w,'nCommonEntries',2,'nGEEntries',3);
multieqm2.Params={struct(),struct('tau',0.25)};
try
    caliboptions.vectoroutput=1;
    [o1,~]=CalibrateOLGModel_PType_Joint_objectivefn([calibparamsvec0; peq],jointargs{:},caliboptions,heteroagentoptionsJ,vfoptionsJ,simoptionsJ);
    [o2,~]=CalibrateOLGModel_PType_Joint_objectivefn([calibparamsvec0; peq2],jointargs2{:},caliboptions,heteroagentoptionsJ,vfoptionsJ2,simoptionsJ2);
    [oM,GM]=CalibrateOLGModel_PType_MultiEqm_Joint_objectivefn([calibparamsvec0; peq; peq2],multijointargs2{:},caliboptions,heteroagentoptionsJ,{vfoptionsJ,vfoptionsJ2},{simoptionsJ,simoptionsJ2},multieqm2);
    o1=gather(o1(:)); o2=gather(o2(:)); oM=gather(oM(:));
    m1=o1(1:nmom); m2=o2(1:nmom); g1=o1(nmom+1:end); g2=o2(nmom+1:end);
    if numel(oM)==nmom+6
        dd1=max(abs(oM(1:nmom)-(w(1)*m1+w(2)*m2)));
        dd2=max(abs(oM(nmom+1:end)-[g1;g2]));
    else
        dd1=1; dd2=1;
    end
    dd3=max(abs(GM.eqm{2}.currentmomentvec-m2));
    dd4=max(abs(GM.eqm{1}.prices-peq))+max(abs(GM.eqm{2}.prices-peq2));
    moved=min(max(abs(oM(1:nmom)-m1)),max(abs(oM(1:nmom)-m2)));
    caliboptions.vectoroutput=0;
    oS=CalibrateOLGModel_PType_MultiEqm_Joint_objectivefn([calibparamsvec0; peq; peq2],multijointargs2{:},caliboptions,heteroagentoptionsJ,{vfoptionsJ,vfoptionsJ2},{simoptionsJ,simoptionsJ2},multieqm2);
    formula=sum((w(1)*m1+w(2)*m2-targetmomentvec).^2)/2+10*sum([g1;g2].^2);
    dd5=abs(gather(oS)-formula);
    failed=0;
catch err
    fprintf('ObjectiveEquivalence (d) errored: %s \n',[err.message,' [in ',err.stack(1).name,' line ',num2str(err.stack(1).line),']'])
    dd1=1; dd2=1; dd3=1; dd4=1; dd5=1; moved=0; failed=1;
end
fprintf('ObjectiveEquivalence (d): two equilibria, joint: moments vs the weighted average, this should be zero: %.3e; GE conditions vs each equilibrium''s, this should be zero: %.3e \n',dd1,dd2)
fprintf('ObjectiveEquivalence (d): GEout.eqm{2}.currentmomentvec vs equilibrium 2, this should be zero: %.3e; GEout.eqm{k}.prices, this should be zero: %.3e; scalar objective vs its formula, this should be zero: %.3e; did not run, this should be zero: %.3e \n',dd3,dd4,dd5,failed)
fprintf('ObjectiveEquivalence (d): the averaged moments differ from both equilibria''s (the equilibria differ), this should NOT be zero: %.3e \n',moved)

%% (e) the same two equilibria, nested
multieqm2n=struct('Neqm',2,'weights',w,'nCommonEntries',2,'nGEEntries',0);
multieqm2n.Params={struct(),struct('tau',0.25,'r',ParamsOff2.r,'Tr',ParamsOff2.Tr,'tau_c',ParamsOff2.tau_c)}; % (equilibrium 2's inner GE starts 10% off its own equilibrium)
try
    [mn1,GEn1]=CalibrateOLGModel_PType_Nested_objectivefn(calibparamsvec0,nestedargs{:},caliboptionsN,GEinner,vfoptionsJ,simoptionsJ);
    [mn2,GEn2]=CalibrateOLGModel_PType_Nested_objectivefn(calibparamsvec0,nestedargs2{:},caliboptionsN,GEinner2,vfoptionsJ2,simoptionsJ2);
    [mnM,GEnM]=CalibrateOLGModel_PType_MultiEqm_Nested_objectivefn(calibparamsvec0,multinestedargs2{:},caliboptionsN,{GEinner,GEinner2},{vfoptionsJ,vfoptionsJ2},{simoptionsJ,simoptionsJ2},multieqm2n);
    de1=max(abs(gather(mnM(:))-(w(1)*gather(mn1(:))+w(2)*gather(mn2(:)))));
    de2=max(abs(GEnM.eqm{1}.prices-GEn1.prices))+max(abs(GEnM.eqm{2}.prices-GEn2.prices));
    de3=max(abs(GEn2.prices-peq2));
    failed=0;
catch err
    fprintf('ObjectiveEquivalence (e) errored: %s \n',[err.message,' [in ',err.stack(1).name,' line ',num2str(err.stack(1).line),']'])
    de1=1; de2=1; de3=1; failed=1;
end
fprintf('ObjectiveEquivalence (e): two equilibria, nested: moments vs the weighted average of the one-equilibrium nested moments, this should be zero: %.3e; inner GE prices, this should be zero: %.3e; did not run, this should be zero: %.3e \n',de1,de2,failed)
fprintf('ObjectiveEquivalence (e): equilibrium 2''s inner GE prices vs its equilibrium, should be near zero: %.3e \n',de3)

output=struct();
output.peq=peq;
output.peq2=peq2;

end

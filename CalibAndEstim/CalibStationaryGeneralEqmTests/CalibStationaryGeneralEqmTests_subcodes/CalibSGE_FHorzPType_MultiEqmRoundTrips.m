function output=CalibSGE_FHorzPType_MultiEqmRoundTrips(n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,z_grid2,pi_z2,Params,Params2,DiscountFactorParamNames,AgeWeightParamNames,PTypeDistParamNames,jequaloneDist,jequaloneDist2,GEPriceParamNames,vfoptions,simoptions)
% CalibStationaryGeneralEqmTests part 26: round trips through CalibrateOLGModel_PType with caliboptions.multieqm.
% Truth: beta=0.96, varphi=1, common to two equilibria (equilibrium 2: tau 0.25 and the sigma_z=0.05 shock). Targets: aggregate
% capital (AllStats K Mean) and hours (AllStats H Mean), each the equal-weight average of the two equilibria's (built by hand from
% each equilibrium's general eqm and agent distribution). Start 5% off (beta 0.95, varphi 1.05), lsqnonlin.
% (a) joint: beta and varphi recovered; CalibParams.eqm{k} GE prices vs each equilibrium; calibsummary.eqm{k}.currentmomentvec vs
%     each equilibrium's hand-built moments; the calibrated GE conditions near zero
% (b) nested: the same
% (c) joint vs nested calibrated parameters
% (d) Neqm=1 with no overrides gives exactly the same CalibParams as CalibrateOLGModel_PType without multieqm (equilibrium 1's
%     targets, the same start; the two runs go through different objective files, so this is not vacuous)

ReturnFn=@(d,aprime,a,z,r,tau,Tr,tau_c,kappa_j,alpha,delta,A,sigma,eta,varphi) ReturnFn_FHorz(d,aprime,a,z,r,tau,Tr,tau_c,kappa_j,alpha,delta,A,sigma,eta,varphi);
FnsToEvaluate.K=@(d,aprime,a,z) a;
FnsToEvaluate.N=@(d,aprime,a,z,kappa_j) kappa_j*z*d;
FnsToEvaluate.C=@(d,aprime,a,z,r,tau,Tr,tau_c,kappa_j,alpha,delta,A) ((1+r)*a+(1-tau)*((1-alpha)*A*((r+delta)/(alpha*A))^(alpha/(alpha-1)))*kappa_j*z*d+Tr-aprime)/(1+tau_c);
FnsToEvaluate.H=@(d,aprime,a,z) d;
GeneralEqmEqns.CapitalMarket=@(r,K,N,alpha,delta,A) r-(alpha*A*(K^(alpha-1))*(N^(1-alpha))-delta);
GeneralEqmEqns.GovBudget=@(tau,r,N,Tr,alpha,delta,A) tau*((1-alpha)*A*((r+delta)/(alpha*A))^(alpha/(alpha-1)))*N-Tr;
GeneralEqmEqns.ConsTax=@(tau_c,C,G) tau_c*C-G;

%% The truth: each equilibrium's general eqm and moments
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
[~,Policy]=ValueFnIter_Case1_FHorz_PType(n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,vfoptions);
StationaryDist=StationaryDist_Case1_FHorz_PType(jequaloneDist,AgeWeightParamNames,PTypeDistParamNames,Policy,n_d,n_a,n_z,N_j,Names_i,pi_z,Params,simoptions);
AllStats1=EvalFnOnAgentDist_AllStats_FHorz_Case1_PType(StationaryDist,Policy,FnsToEvaluate,Params,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,simoptions);
[~,Policy2]=ValueFnIter_Case1_FHorz_PType(n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid2,pi_z2,ReturnFn,Params2,DiscountFactorParamNames,vfoptions);
StationaryDist2=StationaryDist_Case1_FHorz_PType(jequaloneDist2,AgeWeightParamNames,PTypeDistParamNames,Policy2,n_d,n_a,n_z,N_j,Names_i,pi_z2,Params2,simoptions);
AllStats2=EvalFnOnAgentDist_AllStats_FHorz_Case1_PType(StationaryDist2,Policy2,FnsToEvaluate,Params2,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid2,simoptions);
m1=gather([AllStats1.K.Mean; AllStats1.H.Mean]);
m2=gather([AllStats2.K.Mean; AllStats2.H.Mean]);
fprintf('RoundTrips: equilibrium 1 K %8.5f H %8.5f; equilibrium 2 K %8.5f H %8.5f \n',m1,m2)
TM=struct();
TM.AllStats.K.Mean=0.5*(m1(1)+m2(1));
TM.AllStats.H.Mean=0.5*(m1(2)+m2(2));

CalibParamNames={'beta','varphi'};
ParamsStart=Params;
ParamsStart.beta=0.95;
ParamsStart.varphi=1.05;
caliboptions=struct();
caliboptions.verbose=0;
caliboptions.fminalgo=8; % lsqnonlin
caliboptions.toleranceparams=1e-8;
caliboptions.toleranceobjective=1e-10;
caliboptions.multieqm.Neqm=2;
caliboptions.multieqm.Params={struct(),struct('tau',0.25,'r',peq2(1),'Tr',peq2(2),'tau_c',peq2(3))};
caliboptions.multieqm.z_grid={z_grid,z_grid2};
caliboptions.multieqm.pi_z={pi_z,pi_z2};
caliboptions.multieqm.jequaloneDist={jequaloneDist,jequaloneDist2};
heteroagentoptionsC=struct();
heteroagentoptionsC.verbose=0;

%% (a) joint
caliboptionsA=caliboptions;
caliboptionsA.jointoptimization=1;
try
    [CPa,csa]=CalibrateOLGModel_PType(CalibParamNames,TM,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,ReturnFn,ParamsStart,DiscountFactorParamNames,jequaloneDist,AgeWeightParamNames,GEPriceParamNames,PTypeDistParamNames,[],FnsToEvaluate,GeneralEqmEqns,heteroagentoptionsC,caliboptionsA,vfoptions,simoptions);
    dpa=max(abs([CPa.beta-Params.beta; CPa.varphi-Params.varphi]));
    dGEa=max(abs([CPa.eqm{1}.r;CPa.eqm{1}.Tr;CPa.eqm{1}.tau_c]-peq))+max(abs([CPa.eqm{2}.r;CPa.eqm{2}.Tr;CPa.eqm{2}.tau_c]-peq2));
    dma=max(abs(csa.eqm{1}.currentmomentvec-m1))+max(abs(csa.eqm{2}.currentmomentvec-m2));
    dca=max(abs(csa.GeneralEqmConditions));
    topGE=sum(isfield(CPa,GEPriceParamNames)); % the top-level GE price fields are removed with multieqm
    failed=0;
catch err
    fprintf('RoundTrips (a) errored: %s \n',[err.message,' [in ',err.stack(1).name,' line ',num2str(err.stack(1).line),']'])
    CPa.beta=NaN; CPa.varphi=NaN; dpa=1; dGEa=1; dma=1; dca=1; topGE=1; failed=1;
end
fprintf('RoundTrips (a): joint, beta and varphi recovered, should be near zero: %.3e; CalibParams.eqm{k} GE prices vs the equilibria, should be near zero: %.3e \n',dpa,dGEa)
fprintf('RoundTrips (a): calibsummary.eqm{k}.currentmomentvec vs each equilibrium, should be near zero: %.3e; GE conditions, should be near zero: %.3e; top-level GE price fields left in CalibParams, this should be zero: %i; did not run, this should be zero: %i \n',dma,dca,topGE,failed)

%% (b) nested
caliboptionsB=caliboptions;
caliboptionsB.jointoptimization=0;
heteroagentoptionsB=heteroagentoptions; % the inner general eqm solves
try
    [CPb,csb]=CalibrateOLGModel_PType(CalibParamNames,TM,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,ReturnFn,ParamsStart,DiscountFactorParamNames,jequaloneDist,AgeWeightParamNames,GEPriceParamNames,PTypeDistParamNames,[],FnsToEvaluate,GeneralEqmEqns,heteroagentoptionsB,caliboptionsB,vfoptions,simoptions);
    dpb=max(abs([CPb.beta-Params.beta; CPb.varphi-Params.varphi]));
    dGEb=max(abs([CPb.eqm{1}.r;CPb.eqm{1}.Tr;CPb.eqm{1}.tau_c]-peq))+max(abs([CPb.eqm{2}.r;CPb.eqm{2}.Tr;CPb.eqm{2}.tau_c]-peq2));
    dmb=max(abs(csb.eqm{1}.currentmomentvec-m1))+max(abs(csb.eqm{2}.currentmomentvec-m2));
    dcb=max(abs(csb.GeneralEqmConditions));
    failed=0;
catch err
    fprintf('RoundTrips (b) errored: %s \n',[err.message,' [in ',err.stack(1).name,' line ',num2str(err.stack(1).line),']'])
    CPb.beta=NaN; CPb.varphi=NaN; dpb=1; dGEb=1; dmb=1; dcb=1; failed=1;
end
fprintf('RoundTrips (b): nested, beta and varphi recovered, should be near zero: %.3e; CalibParams.eqm{k} GE prices vs the equilibria, should be near zero: %.3e \n',dpb,dGEb)
fprintf('RoundTrips (b): calibsummary.eqm{k}.currentmomentvec vs each equilibrium, should be near zero: %.3e; GE conditions, should be near zero: %.3e; did not run, this should be zero: %i \n',dmb,dcb,failed)

%% (c) joint vs nested
dc=max(abs([CPa.beta-CPb.beta; CPa.varphi-CPb.varphi]));
fprintf('RoundTrips (c): joint vs nested calibrated beta and varphi, should be near zero: %.3e \n',dc)

%% (d) Neqm=1, no overrides, vs the command without multieqm
TM1=struct();
TM1.AllStats.K.Mean=m1(1);
TM1.AllStats.H.Mean=m1(2);
caliboptionsD=struct();
caliboptionsD.verbose=0;
caliboptionsD.fminalgo=8;
caliboptionsD.toleranceparams=1e-8;
caliboptionsD.toleranceobjective=1e-10;
caliboptionsD.jointoptimization=1;
caliboptionsD1=caliboptionsD;
caliboptionsD1.multieqm.Neqm=1;
try
    [CPd,~]=CalibrateOLGModel_PType(CalibParamNames,TM1,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,ReturnFn,ParamsStart,DiscountFactorParamNames,jequaloneDist,AgeWeightParamNames,GEPriceParamNames,PTypeDistParamNames,[],FnsToEvaluate,GeneralEqmEqns,heteroagentoptionsC,caliboptionsD,vfoptions,simoptions);
    [CPd1,~]=CalibrateOLGModel_PType(CalibParamNames,TM1,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,ReturnFn,ParamsStart,DiscountFactorParamNames,jequaloneDist,AgeWeightParamNames,GEPriceParamNames,PTypeDistParamNames,[],FnsToEvaluate,GeneralEqmEqns,heteroagentoptionsC,caliboptionsD1,vfoptions,simoptions);
    dd=max(abs([CPd.beta-CPd1.beta; CPd.varphi-CPd1.varphi; CPd.r-CPd1.eqm{1}.r; CPd.Tr-CPd1.eqm{1}.Tr; CPd.tau_c-CPd1.eqm{1}.tau_c]));
    ddtruth=max(abs([CPd.beta-Params.beta; CPd.varphi-Params.varphi]));
    failed=0;
catch err
    fprintf('RoundTrips (d) errored: %s \n',[err.message,' [in ',err.stack(1).name,' line ',num2str(err.stack(1).line),']'])
    dd=1; ddtruth=1; failed=1;
end
fprintf('RoundTrips (d): Neqm=1 vs no multieqm, CalibParams (beta, varphi, GE prices), this should be zero: %.3e; did not run, this should be zero: %i \n',dd,failed)
fprintf('RoundTrips (d): the one-equilibrium calibration recovers beta and varphi, should be near zero: %.3e \n',ddtruth)

output=struct();

end

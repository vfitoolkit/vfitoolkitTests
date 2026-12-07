function output=CalibSGE_FHorzPType_MultiEqmRefusals(n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,PTypeDistParamNames,jequaloneDist,GEPriceParamNames,vfoptions,simoptions)
% CalibStationaryGeneralEqmTests part 27: the refusals of CalibrateOLGModel_PType's caliboptions.multieqm checks, as a set. Each case must
% error with a message naming what is wrong (a case that errors for some other reason, e.g. later inside a solve, counts as a
% failure); and the baseline (a valid multieqm) must NOT error before the optimizer, so that the refusals are not vacuous.

ReturnFn=@(d,aprime,a,z,r,tau,Tr,tau_c,kappa_j,alpha,delta,A,sigma,eta,varphi) ReturnFn_FHorz(d,aprime,a,z,r,tau,Tr,tau_c,kappa_j,alpha,delta,A,sigma,eta,varphi);
FnsToEvaluate.K=@(d,aprime,a,z) a;
FnsToEvaluate.N=@(d,aprime,a,z,kappa_j) kappa_j*z*d;
FnsToEvaluate.C=@(d,aprime,a,z,r,tau,Tr,tau_c,kappa_j,alpha,delta,A) ((1+r)*a+(1-tau)*((1-alpha)*A*((r+delta)/(alpha*A))^(alpha/(alpha-1)))*kappa_j*z*d+Tr-aprime)/(1+tau_c);
FnsToEvaluate.H=@(d,aprime,a,z) d;
GeneralEqmEqns.CapitalMarket=@(r,K,N,alpha,delta,A) r-(alpha*A*(K^(alpha-1))*(N^(1-alpha))-delta);
GeneralEqmEqns.GovBudget=@(tau,r,N,Tr,alpha,delta,A) tau*((1-alpha)*A*((r+delta)/(alpha*A))^(alpha/(alpha-1)))*N-Tr;
GeneralEqmEqns.ConsTax=@(tau_c,C,G) tau_c*C-G;

CalibParamNames={'beta','varphi'};
TM=struct();
TM.AllStats.K.Mean=1;
TM.AllStats.H.Mean=0.3;
heteroagentoptions=struct();
heteroagentoptions.verbose=0;
base=struct();
base.verbose=0;
base.fminalgo=1;
base.toleranceparams=1e3; % the baseline stops after fminsearch's initial simplex
base.toleranceobjective=1e3;
base.multieqm.Neqm=2;
base.multieqm.Params={struct(),struct('tau',0.25)};

% Each case: a name, caliboptions, heteroagentoptions, vfoptions, Params, and the text the error message must contain
cases={};
c=base; c.multieqm=rmfield(c.multieqm,'Neqm');
cases(end+1,:)={'Neqm missing',c,heteroagentoptions,vfoptions,Params,'multieqm.Neqm'};
c=base; c.multieqm.Neqm=1.5;
cases(end+1,:)={'Neqm not an integer',c,heteroagentoptions,vfoptions,Params,'positive integer'};
c=base; c.multieqm.Params={struct()};
cases(end+1,:)={'Params of the wrong length',c,heteroagentoptions,vfoptions,Params,'multieqm.Params must be a cell'};
c=base; c.multieqm.z_grid=z_grid;
cases(end+1,:)={'z_grid not a cell',c,heteroagentoptions,vfoptions,Params,'multieqm.z_grid must be a cell'};
c=base; c.multieqm.weights=[0.5,0.6];
cases(end+1,:)={'weights do not sum to one',c,heteroagentoptions,vfoptions,Params,'weights'};
c=base; c.multieqm.weights=[1,0,0];
cases(end+1,:)={'weights of the wrong length',c,heteroagentoptions,vfoptions,Params,'weights'};
c=base; c.multieqm.Params={struct(),struct('beta',0.95)};
cases(end+1,:)={'Params{k} sets a calibrated parameter',c,heteroagentoptions,vfoptions,Params,'is being calibrated'};
c=base; c.multieqm.Params={struct(),5};
cases(end+1,:)={'Params{k} not a structure',c,heteroagentoptions,vfoptions,Params,'must be a structure'};
c=base; c.multieqm.TargetMomentsByEqm={TM,TM};
cases(end+1,:)={'TargetMomentsByEqm',c,heteroagentoptions,vfoptions,Params,'TargetMomentsByEqm'};
c=base; c.multieqm.e_grid={0,0};
cases(end+1,:)={'e_grid without pi_e',c,heteroagentoptions,vfoptions,Params,'both e_grid and pi_e'};
c=base; c.multieqm.e_grid={0,0}; c.multieqm.pi_e={1,1};
cases(end+1,:)={'e_grid with no iid shocks in the model',c,heteroagentoptions,vfoptions,Params,'no iid shocks'};
h=heteroagentoptions; h.GEptype={'GovBudget'};
cases(end+1,:)={'GEptype',base,h,vfoptions,Params,'GEptype'};
h=heteroagentoptions; h.GE_by_age={'GovBudget'};
cases(end+1,:)={'GE_by_age',base,h,vfoptions,Params,'GE_by_age'};
c=base; c.CustomModelStats=@(V,Policy,StationaryDist,Parameters,FnsToEvaluate,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,caliboptions,vfoptions,simoptions) struct('x',1); c.CustomModelStats_usergrids=1;
cases(end+1,:)={'caliboptions.CustomModelStats_usergrids=1',c,heteroagentoptions,vfoptions,Params,'CustomModelStats_usergrids'};
v=vfoptions; v.n_semiz=2;
cases(end+1,:)={'semi-exogenous shocks',base,heteroagentoptions,v,Params,'semi-exogenous'};
P=Params; P.Tr=[0.2;0.2];
cases(end+1,:)={'a GE price that depends on ptype',base,heteroagentoptions,vfoptions,P,'GE prices that depend on ptype'};

notrefused=zeros(size(cases,1),1);
for cc=1:size(cases,1)
    try
        CalibrateOLGModel_PType(CalibParamNames,TM,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,ReturnFn,cases{cc,5},DiscountFactorParamNames,jequaloneDist,AgeWeightParamNames,GEPriceParamNames,PTypeDistParamNames,[],FnsToEvaluate,GeneralEqmEqns,cases{cc,3},cases{cc,2},cases{cc,4},simoptions);
        notrefused(cc)=1;
        fprintf('Refusals: case ''%s'' did not error \n',cases{cc,1})
    catch err
        if ~contains(err.message,cases{cc,6})
            notrefused(cc)=1;
            fprintf('Refusals: case ''%s'' errored with another message: %s \n',cases{cc,1},err.message)
        end
    end
end
for cc=1:size(cases,1)
    fprintf('Refusals: %s, not refused with its message, this should be zero: %i \n',cases{cc,1},notrefused(cc))
end

% The baseline must run (so the refusals above are not refusing everything)
errored=0;
try
    CalibrateOLGModel_PType(CalibParamNames,TM,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,jequaloneDist,AgeWeightParamNames,GEPriceParamNames,PTypeDistParamNames,[],FnsToEvaluate,GeneralEqmEqns,heteroagentoptions,base,vfoptions,simoptions);
catch err
    errored=1;
    fprintf('Refusals: the baseline errored: %s \n',[err.message,' [in ',err.stack(1).name,' line ',num2str(err.stack(1).line),']'])
end
fprintf('Refusals: the valid baseline (two equilibria) errored, this should be zero: %i \n',errored)

output=struct();
output.notrefused=notrefused;

end

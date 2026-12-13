function output=CoreFHorzTPathPType_LocalSearch(T,PricePath,ParamPath,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,combo,fastOLG)
% vfoptions.localsearch=1 on the general eqm transition path with permanent types (TransitionPath_Case1_FHorz_PType),
% against the one without (TransitionPath_Case1_FHorz) with local search, for one of the 16 combinations of d (d1), z, e
% and semiz (the models of CoreFHorzTPathPType_GE_vsNoPType, whose model block is copied here), with
% transpathoptions.fastOLG=fastOLG. Every solve runs to convergence, so the local search sweeps, the ratchet on
% nlocalsearch and the verification sweep that certifies the answer all run.
%   (1) N_i=1 is the model without permanent types: PricePath and GEcondnPath must be identical (shooting).
%   (2) N_i=2 identical types, ptweights 0.6 and 0.4: the same, up to the rounding in 0.6*x+0.4*x (shooting).
%   (3) the local search report of the N_i=2 solve: printed, with the window line of each ptype (so the restricted
%       sweeps ran and the ratchet moved), and at least one verification sweep. Anti-vacuity.
%   (4) N_i=2 with local search against N_i=2 without, both converged: the same path up to the tolerance.
%   (5) Anderson (GEnewprice=2): N_i=1 against the model without permanent types, and N_i=2 identical types, both with
%       local search, and the Anderson local search report.
% The initial agent distribution is the stationary one at the period-1 prices, and V_final the stationary value fn at
% the final prices (which the path ends at), both without local search (they are not path solves).

vfoptions=struct();
simoptions=struct();

usesemiz=contains(combo,'_semiz');
if contains(combo,'_z_')
    % n_z, z_grid and pi_z as given
else
    n_z=0;
    z_grid=[];
    pi_z=[];
end
if contains(combo,'_e_')
    vfoptions.n_e=vfoptionsbaseline.n_e;
    vfoptions.e_grid=vfoptionsbaseline.e_grid;
    vfoptions.pi_e=vfoptionsbaseline.pi_e;
    simoptions.n_e=simoptionsbaseline.n_e;
    simoptions.e_grid=simoptionsbaseline.e_grid;
    simoptions.pi_e=simoptionsbaseline.pi_e;
end
if usesemiz
    vfoptions.n_semiz=vfoptionsbaseline.n_semiz;
    vfoptions.semiz_grid=vfoptionsbaseline.semiz_grid;
    vfoptions.SemiExoStateFn=vfoptionsbaseline.SemiExoStateFn;
    simoptions.n_semiz=simoptionsbaseline.n_semiz;
    simoptions.semiz_grid=simoptionsbaseline.semiz_grid;
    simoptions.SemiExoStateFn=simoptionsbaseline.SemiExoStateFn;
    simoptions.d_grid=d_grid;
end
if strcmp(combo(1:3),'nod')
    if ~usesemiz
        n_d=0;
        d_grid=[];
    end
end

%% The model pieces of this combination
switch combo
    case 'nod_noz_noe_nosemiz'
        ReturnFn=@(aprime,a,r,w,kappa_j,sigma,agej,Jr,pension) ReturnFn_nod_noz_noe_nosemiz(aprime,a,r,w,kappa_j,sigma,agej,Jr,pension);
        FnsToEvaluate.assets=@(aprime,a) a;
        FnsToEvaluate.earnings=@(aprime,a,w,kappa_j) w*kappa_j;
        jequaloneDist=zeros(n_a,1,'gpuArray');
        jequaloneDist(1)=1;
    case 'd_noz_noe_nosemiz'
        ReturnFn=@(d,aprime,a,r,w,kappa_j,sigma,eta,varphi,agej,Jr,pension) ReturnFn_d_noz_noe_nosemiz(d,aprime,a,r,w,kappa_j,sigma,eta,varphi,agej,Jr,pension);
        FnsToEvaluate.assets=@(d,aprime,a) a;
        FnsToEvaluate.earnings=@(d,aprime,a,w,kappa_j) w*kappa_j*d;
        jequaloneDist=zeros(n_a,1,'gpuArray');
        jequaloneDist(1)=1;
    case 'nod_z_noe_nosemiz'
        ReturnFn=@(aprime,a,z,r,w,kappa_j,sigma,agej,Jr,pension) ReturnFn_nod_z_noe_nosemiz(aprime,a,z,r,w,kappa_j,sigma,agej,Jr,pension);
        FnsToEvaluate.assets=@(aprime,a,z) a;
        FnsToEvaluate.earnings=@(aprime,a,z,w,kappa_j) w*kappa_j*z;
        jequaloneDist=zeros([n_a,n_z],'gpuArray');
        jequaloneDist(1,ceil(n_z/2))=1;
    case 'd_z_noe_nosemiz'
        ReturnFn=@(d,aprime,a,z,r,w,kappa_j,sigma,eta,varphi,agej,Jr,pension) ReturnFn_d_z_noe_nosemiz(d,aprime,a,z,r,w,kappa_j,sigma,eta,varphi,agej,Jr,pension);
        FnsToEvaluate.assets=@(d,aprime,a,z) a;
        FnsToEvaluate.earnings=@(d,aprime,a,z,w,kappa_j) w*kappa_j*z*d;
        jequaloneDist=zeros([n_a,n_z],'gpuArray');
        jequaloneDist(1,ceil(n_z/2))=1;
    case 'nod_noz_e_nosemiz'
        ReturnFn=@(aprime,a,e,r,w,kappa_j,sigma,agej,Jr,pension) ReturnFn_nod_noz_e_nosemiz(aprime,a,e,r,w,kappa_j,sigma,agej,Jr,pension);
        FnsToEvaluate.assets=@(aprime,a,e) a;
        FnsToEvaluate.earnings=@(aprime,a,e,w,kappa_j) w*kappa_j*e;
        jequaloneDist=zeros([n_a,vfoptions.n_e],'gpuArray');
        jequaloneDist(1,ceil(vfoptions.n_e/2))=1;
    case 'd_noz_e_nosemiz'
        ReturnFn=@(d,aprime,a,e,r,w,kappa_j,sigma,eta,varphi,agej,Jr,pension) ReturnFn_d_noz_e_nosemiz(d,aprime,a,e,r,w,kappa_j,sigma,eta,varphi,agej,Jr,pension);
        FnsToEvaluate.assets=@(d,aprime,a,e) a;
        FnsToEvaluate.earnings=@(d,aprime,a,e,w,kappa_j) w*kappa_j*d*e;
        jequaloneDist=zeros([n_a,vfoptions.n_e],'gpuArray');
        jequaloneDist(1,ceil(vfoptions.n_e/2))=1;
    case 'nod_z_e_nosemiz'
        ReturnFn=@(aprime,a,z,e,r,w,kappa_j,sigma,agej,Jr,pension) ReturnFn_nod_z_e_nosemiz(aprime,a,z,e,r,w,kappa_j,sigma,agej,Jr,pension);
        FnsToEvaluate.assets=@(aprime,a,z,e) a;
        FnsToEvaluate.earnings=@(aprime,a,z,e,w,kappa_j) w*kappa_j*z*e;
        jequaloneDist=zeros([n_a,n_z,vfoptions.n_e],'gpuArray');
        jequaloneDist(1,ceil(n_z/2),ceil(vfoptions.n_e/2))=1;
    case 'd_z_e_nosemiz'
        ReturnFn=@(d,aprime,a,z,e,r,w,kappa_j,sigma,eta,varphi,agej,Jr,pension) ReturnFn_d_z_e_nosemiz(d,aprime,a,z,e,r,w,kappa_j,sigma,eta,varphi,agej,Jr,pension);
        FnsToEvaluate.assets=@(d,aprime,a,z,e) a;
        FnsToEvaluate.earnings=@(d,aprime,a,z,e,w,kappa_j) w*kappa_j*z*e*d;
        jequaloneDist=zeros([n_a,n_z,vfoptions.n_e],'gpuArray');
        jequaloneDist(1,ceil(n_z/2),ceil(vfoptions.n_e/2))=1;
    case 'nod1_noz_noe_semiz'
        ReturnFn=@(d2,aprime,a,semiz,r,w,kappa_j,sigma,agej,Jr,pension,uempbenefit,searcheffortcost) ReturnFn_nod1_noz_noe_semiz(d2,aprime,a,semiz,r,w,kappa_j,sigma,agej,Jr,pension,uempbenefit,searcheffortcost);
        FnsToEvaluate.assets=@(d2,aprime,a,semiz) a;
        FnsToEvaluate.earnings=@(d2,aprime,a,semiz,w,kappa_j) w*kappa_j*semiz;
        jequaloneDist=zeros([n_a,vfoptions.n_semiz],'gpuArray');
        jequaloneDist(1,ceil(vfoptions.n_semiz/2))=1;
    case 'd1_noz_noe_semiz'
        ReturnFn=@(d1,d2,aprime,a,semiz,r,w,kappa_j,sigma,agej,Jr,pension,eta,varphi,uempbenefit,searcheffortcost) ReturnFn_d1_noz_noe_semiz(d1,d2,aprime,a,semiz,r,w,kappa_j,sigma,agej,Jr,pension,eta,varphi,uempbenefit,searcheffortcost);
        FnsToEvaluate.assets=@(d1,d2,aprime,a,semiz) a;
        FnsToEvaluate.earnings=@(d1,d2,aprime,a,semiz,w,kappa_j) w*kappa_j*d1*semiz;
        jequaloneDist=zeros([n_a,vfoptions.n_semiz],'gpuArray');
        jequaloneDist(1,ceil(vfoptions.n_semiz/2))=1;
    case 'nod1_z_noe_semiz'
        ReturnFn=@(d2,aprime,a,semiz,z,r,w,kappa_j,sigma,agej,Jr,pension,uempbenefit,searcheffortcost) ReturnFn_nod1_z_noe_semiz(d2,aprime,a,semiz,z,r,w,kappa_j,sigma,agej,Jr,pension,uempbenefit,searcheffortcost);
        FnsToEvaluate.assets=@(d2,aprime,a,semiz,z) a;
        FnsToEvaluate.earnings=@(d2,aprime,a,semiz,z,w,kappa_j) w*kappa_j*z*semiz;
        jequaloneDist=zeros([n_a,vfoptions.n_semiz,n_z],'gpuArray');
        jequaloneDist(1,ceil(vfoptions.n_semiz/2),ceil(n_z/2))=1;
    case 'd1_z_noe_semiz'
        ReturnFn=@(d1,d2,aprime,a,semiz,z,r,w,kappa_j,sigma,agej,Jr,pension,eta,varphi,uempbenefit,searcheffortcost) ReturnFn_d1_z_noe_semiz(d1,d2,aprime,a,semiz,z,r,w,kappa_j,sigma,agej,Jr,pension,eta,varphi,uempbenefit,searcheffortcost);
        FnsToEvaluate.assets=@(d1,d2,aprime,a,semiz,z) a;
        FnsToEvaluate.earnings=@(d1,d2,aprime,a,semiz,z,w,kappa_j) w*kappa_j*z*d1*semiz;
        jequaloneDist=zeros([n_a,vfoptions.n_semiz,n_z],'gpuArray');
        jequaloneDist(1,ceil(vfoptions.n_semiz/2),ceil(n_z/2))=1;
    case 'nod1_noz_e_semiz'
        ReturnFn=@(d2,aprime,a,semiz,e,r,w,kappa_j,sigma,agej,Jr,pension,uempbenefit,searcheffortcost) ReturnFn_nod1_noz_e_semiz(d2,aprime,a,semiz,e,r,w,kappa_j,sigma,agej,Jr,pension,uempbenefit,searcheffortcost);
        FnsToEvaluate.assets=@(d2,aprime,a,semiz,e) a;
        FnsToEvaluate.earnings=@(d2,aprime,a,semiz,e,w,kappa_j) w*kappa_j*e*semiz;
        jequaloneDist=zeros([n_a,vfoptions.n_semiz,vfoptions.n_e],'gpuArray');
        jequaloneDist(1,ceil(vfoptions.n_semiz/2),ceil(vfoptions.n_e/2))=1;
    case 'd1_noz_e_semiz'
        ReturnFn=@(d1,d2,aprime,a,semiz,e,r,w,kappa_j,sigma,agej,Jr,pension,eta,varphi,uempbenefit,searcheffortcost) ReturnFn_d1_noz_e_semiz(d1,d2,aprime,a,semiz,e,r,w,kappa_j,sigma,agej,Jr,pension,eta,varphi,uempbenefit,searcheffortcost);
        FnsToEvaluate.assets=@(d1,d2,aprime,a,semiz,e) a;
        FnsToEvaluate.earnings=@(d1,d2,aprime,a,semiz,e,w,kappa_j) w*kappa_j*e*d1*semiz;
        jequaloneDist=zeros([n_a,vfoptions.n_semiz,vfoptions.n_e],'gpuArray');
        jequaloneDist(1,ceil(vfoptions.n_semiz/2),ceil(vfoptions.n_e/2))=1;
    case 'nod1_z_e_semiz'
        ReturnFn=@(d2,aprime,a,semiz,z,e,r,w,kappa_j,sigma,agej,Jr,pension,uempbenefit,searcheffortcost) ReturnFn_nod1_z_e_semiz(d2,aprime,a,semiz,z,e,r,w,kappa_j,sigma,agej,Jr,pension,uempbenefit,searcheffortcost);
        FnsToEvaluate.assets=@(d2,aprime,a,semiz,z,e) a;
        FnsToEvaluate.earnings=@(d2,aprime,a,semiz,z,e,w,kappa_j) w*kappa_j*z*e*semiz;
        jequaloneDist=zeros([n_a,vfoptions.n_semiz,n_z,vfoptions.n_e],'gpuArray');
        jequaloneDist(1,ceil(vfoptions.n_semiz/2),ceil(n_z/2),ceil(vfoptions.n_e/2))=1;
    case 'd1_z_e_semiz'
        ReturnFn=@(d1,d2,aprime,a,semiz,z,e,r,w,kappa_j,sigma,agej,Jr,pension,eta,varphi,uempbenefit,searcheffortcost) ReturnFn_d1_z_e_semiz(d1,d2,aprime,a,semiz,z,e,r,w,kappa_j,sigma,agej,Jr,pension,eta,varphi,uempbenefit,searcheffortcost);
        FnsToEvaluate.assets=@(d1,d2,aprime,a,semiz,z,e) a;
        FnsToEvaluate.earnings=@(d1,d2,aprime,a,semiz,z,e,w,kappa_j) w*kappa_j*z*e*d1*semiz;
        jequaloneDist=zeros([n_a,vfoptions.n_semiz,n_z,vfoptions.n_e],'gpuArray');
        jequaloneDist(1,ceil(vfoptions.n_semiz/2),ceil(n_z/2),ceil(vfoptions.n_e/2))=1;
    otherwise
        error('CoreFHorzTPathPType_LocalSearch: unknown combo %s',combo)
end

lab=sprintf('PType localsearch (%s, fastOLG=%i)',combo,fastOLG);

%% General eqm: one condition, in the interest rate
GeneralEqmEqns.CapitalMarket=@(r,assets,earnings) r-0.02-0.01*assets/(1+earnings);

transpathoptions=struct();
transpathoptions.fastOLG=fastOLG;
transpathoptions.GEnewprice=3; % the shooting algorithm
transpathoptions.GEnewprice3.howtoupdate={'CapitalMarket','r',0,0.5};
transpathoptions.maxiter=200; % solved to convergence
transpathoptions.toleranceGEcondns=1e-4;
transpathoptions.verbose=0;
transpathoptions.graphpricepath=0;
transpathoptions.graphaggvarspath=0;
transpathoptions.graphGEcondns=0;

%% Initial agent distribution (stationary, at the period-1 prices) and V_final (stationary, at the final prices)
Params_init=Params;
Params_init.r=PricePath.r(1);
Params_init.w=ParamPath.w(1);
[~,Policy_init]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params_init,DiscountFactorParamNames,[],vfoptions);
AgentDist_initial=StationaryDist_FHorz_Case1(jequaloneDist,AgeWeightParamNames,Policy_init,n_d,n_a,n_z,N_j,pi_z,Params_init,simoptions);
Params_final=Params;
Params_final.r=PricePath.r(end);
Params_final.w=ParamPath.w(end);
V_final=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params_final,DiscountFactorParamNames,[],vfoptions);

% Local search on the path
vfoptionsL=vfoptions;
vfoptionsL.localsearch=1;
vfoptionsL.nlocalsearch=2;

%% Without permanent types, with local search
[PricePath_NoPT,GEcondnPath_NoPT]=TransitionPath_Case1_FHorz(PricePath, ParamPath, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions, simoptions, vfoptionsL);

%% (1) N_i=1
PTypeDistParamNames={'ptweights_GEtest'};
Params1=Params;
Params1.ptweights_GEtest=1;
V_final_PT1.ptype001=V_final;
AgentDist_initial_PT1.ptype001=AgentDist_initial;
AgentDist_initial_PT1.ptweights=1;
[PricePath_PT1,GEcondnPath_PT1]=TransitionPath_Case1_FHorz_PType(PricePath, ParamPath, T, V_final_PT1, AgentDist_initial_PT1, jequaloneDist, n_d, n_a, n_z, N_j, 1, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params1, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptions, simoptions, vfoptionsL);
fprintf('%s: (1) N_i=1 against without permanent types, PricePath r, this should be zero: %.3e \n',lab,max(abs(PricePath_PT1.r(:)-PricePath_NoPT.r(:))))
fprintf('%s: (1) N_i=1 against without permanent types, GEcondnPath, this should be zero: %.3e \n',lab,max(abs(GEcondnPath_PT1.CapitalMarket(:)-GEcondnPath_NoPT.CapitalMarket(:))))

%% (2) N_i=2 identical types
Params2=Params;
Params2.ptweights_GEtest=[0.6;0.4];
V_final_PT2.ptype001=V_final;
V_final_PT2.ptype002=V_final;
AgentDist_initial_PT2.ptype001=AgentDist_initial;
AgentDist_initial_PT2.ptype002=AgentDist_initial;
AgentDist_initial_PT2.ptweights=[0.6;0.4];
out2=evalc('[PricePath_PT2,GEcondnPath_PT2]=TransitionPath_Case1_FHorz_PType(PricePath, ParamPath, T, V_final_PT2, AgentDist_initial_PT2, jequaloneDist, n_d, n_a, n_z, N_j, 2, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params2, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptions, simoptions, vfoptionsL);');
fprintf('%s: (2) N_i=2 identical types against without permanent types, PricePath r, this should be zero: %.3e \n',lab,max(abs(PricePath_PT2.r(:)-PricePath_NoPT.r(:))))
fprintf('%s: (2) N_i=2 identical types against without permanent types, GEcondnPath, this should be zero: %.3e \n',lab,max(abs(GEcondnPath_PT2.CapitalMarket(:)-GEcondnPath_NoPT.CapitalMarket(:))))

%% (3) The local search report of the N_i=2 solve (whitespace collapsed, as the command window wraps long lines)
out2c=regexprep(out2,'\s+',' ');
fprintf('%s: (3) the local search report is printed, should be one: %i \n',lab,contains(out2c,'Local search: '))
fprintf('%s: (3) the window line of ptype001 is printed (its restricted sweeps ran), should be one: %i \n',lab,contains(out2c,'Local search, permanent type ptype001: nlocalsearch started at 2'))
fprintf('%s: (3) the window line of ptype002 is printed (its restricted sweeps ran), should be one: %i \n',lab,contains(out2c,'Local search, permanent type ptype002: nlocalsearch started at 2'))
temp=regexp(out2c,'of which (\d+) standard verification sweep','tokens','once');
if isempty(temp)
    nverify2=0;
else
    nverify2=str2double(temp{1});
end
fprintf('%s: (3) number of verification sweeps, should NOT be zero: %i \n',lab,nverify2)

%% (4) N_i=2 without local search: both are solved to toleranceGEcondns, so they agree to about that tolerance
PricePath_PT2B=TransitionPath_Case1_FHorz_PType(PricePath, ParamPath, T, V_final_PT2, AgentDist_initial_PT2, jequaloneDist, n_d, n_a, n_z, N_j, 2, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params2, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptions, simoptions, vfoptions);
fprintf('%s: (4) N_i=2, PricePath r with local search against without, should be close to zero: %.3e \n',lab,max(abs(PricePath_PT2.r(:)-PricePath_PT2B.r(:))))
% anti-vacuity: the solve travelled from the starting guess
fprintf('%s: (4) N_i=2 with local search moved the price path off its starting guess, should NOT be zero: %.3e \n',lab,max(abs(PricePath_PT2.r(:)-PricePath.r(:))))

%% (5) Anderson acceleration (GEnewprice=2), with local search, to convergence
transpathoptionsA=rmfield(transpathoptions,'GEnewprice3');
transpathoptionsA.GEnewprice=2;
transpathoptionsA.GEnewprice2.howtoupdate=transpathoptions.GEnewprice3.howtoupdate;
[PricePathA_NoPT,GEcondnPathA_NoPT]=TransitionPath_Case1_FHorz(PricePath, ParamPath, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptionsA, simoptions, vfoptionsL);
[PricePathA_PT1,GEcondnPathA_PT1]=TransitionPath_Case1_FHorz_PType(PricePath, ParamPath, T, V_final_PT1, AgentDist_initial_PT1, jequaloneDist, n_d, n_a, n_z, N_j, 1, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params1, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptionsA, simoptions, vfoptionsL);
outA=evalc('[PricePathA_PT2,GEcondnPathA_PT2]=TransitionPath_Case1_FHorz_PType(PricePath, ParamPath, T, V_final_PT2, AgentDist_initial_PT2, jequaloneDist, n_d, n_a, n_z, N_j, 2, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params2, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptionsA, simoptions, vfoptionsL);');
fprintf('%s: (5) Anderson, N_i=1 against without permanent types, PricePath r, this should be zero: %.3e \n',lab,max(abs(PricePathA_PT1.r(:)-PricePathA_NoPT.r(:))))
fprintf('%s: (5) Anderson, N_i=1 against without permanent types, GEcondnPath, this should be zero: %.3e \n',lab,max(abs(GEcondnPathA_PT1.CapitalMarket(:)-GEcondnPathA_NoPT.CapitalMarket(:))))
fprintf('%s: (5) Anderson, N_i=2 identical types against without permanent types, PricePath r, this should be zero: %.3e \n',lab,max(abs(PricePathA_PT2.r(:)-PricePathA_NoPT.r(:))))
fprintf('%s: (5) Anderson, N_i=2 identical types against without permanent types, GEcondnPath, this should be zero: %.3e \n',lab,max(abs(GEcondnPathA_PT2.CapitalMarket(:)-GEcondnPathA_NoPT.CapitalMarket(:))))
fprintf('%s: (5) Anderson, the local search report is printed, should be one: %i \n',lab,contains(regexprep(outA,'\s+',' '),'Local search (Anderson): '))

output=struct();

end

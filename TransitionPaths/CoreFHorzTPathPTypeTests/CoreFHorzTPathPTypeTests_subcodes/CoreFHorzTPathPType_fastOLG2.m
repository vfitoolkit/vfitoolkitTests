function output=CoreFHorzTPathPType_fastOLG2(T,PricePath,ParamPath,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,combo)
% transpathoptions.fastOLG=2 (fastOLG for the local search sweeps, slowOLG for the full sweeps) on the general eqm
% transition path with permanent types, for one of the 16 combinations of d (d1), z, e and semiz (the models of
% CoreFHorzTPathPType_GE_vsNoPType, whose model block is copied here), with two genuinely different types (kappa_j differs
% by type, given as a structure, and so does nlocalsearch). Every solve runs to convergence.
%   (1) fastOLG=2 against fastOLG=1, both with local search, by shooting: PricePath and GEcondnPath must be identical
%       (the full sweeps solved age by age give exactly what the fastOLG full sweeps give)
%   (2) the discriminator: under verbose each full sweep solved age by age says so, once per ptype. At fastOLG=2 there
%       must be N_i*(1+number of verification sweeps) of them, and at fastOLG=1 none.
%   (3) vfoptions.lowmemory (1, and 2 where the model has both z and e and no semiz) at fastOLG=2 against
%       lowmemory=0: identical (honoured on the full sweeps solved age by age, ignored on the restricted ones)
%   (4) Anderson (GEnewprice=2): fastOLG=2 against fastOLG=1, identical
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
        error('CoreFHorzTPathPType_fastOLG2: unknown combo %s',combo)
end

lab=sprintf('PType fastOLG=2 (%s)',combo);
hasz=contains(combo,'_z_');
hase=contains(combo,'_e_');

%% General eqm: one condition, in the interest rate
GeneralEqmEqns.CapitalMarket=@(r,assets,earnings) r-0.02-0.01*assets/(1+earnings);

transpathoptions=struct();
transpathoptions.GEnewprice=3; % the shooting algorithm
transpathoptions.GEnewprice3.howtoupdate={'CapitalMarket','r',0,0.5};
transpathoptions.maxiter=200; % solved to convergence
transpathoptions.toleranceGEcondns=1e-4;
transpathoptions.verbose=1; % so each full sweep solved age by age says so, see (2) (the output is captured by evalc)
transpathoptions.graphpricepath=0;
transpathoptions.graphaggvarspath=0;
transpathoptions.graphGEcondns=0;

%% Two different types: kappa_j differs by type, and so does the starting window
Names_i={'typeA','typeB'};
Params_PT=Params;
Params_PT.kappa_j=struct();
Params_PT.kappa_j.typeA=Params.kappa_j;
Params_PT.kappa_j.typeB=1.3*Params.kappa_j;
V_final_PT=struct(); AgentDist_initial_PT=struct();
for ii=1:2
    Params_ii=Params;
    Params_ii.kappa_j=Params_PT.kappa_j.(Names_i{ii});
    Params_ii.r=PricePath.r(1);
    Params_ii.w=ParamPath.w(1);
    [~,Policy_ii]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params_ii,DiscountFactorParamNames,[],vfoptions);
    AgentDist_initial_PT.(Names_i{ii})=StationaryDist_FHorz_Case1(jequaloneDist,AgeWeightParamNames,Policy_ii,n_d,n_a,n_z,N_j,pi_z,Params_ii,simoptions);
    Params_ii.r=PricePath.r(end);
    Params_ii.w=ParamPath.w(end);
    V_final_PT.(Names_i{ii})=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params_ii,DiscountFactorParamNames,[],vfoptions);
end
AgentDist_initial_PT.ptweights=[0.6;0.4];
PTypeDistParamNames={'ptweights_GEtest'};
Params_PT.ptweights_GEtest=[0.6;0.4];

% Local search on the path, the window by ptype
vfoptionsL=vfoptions;
vfoptionsL.localsearch=1;
vfoptionsL.nlocalsearch=struct('typeA',2,'typeB',3);

%% (1) fastOLG=2 against fastOLG=1, by shooting
transpathoptions1=transpathoptions;
transpathoptions1.fastOLG=1;
out1=evalc('[PricePath1,GEcondnPath1]=TransitionPath_Case1_FHorz_PType(PricePath, ParamPath, T, V_final_PT, AgentDist_initial_PT, jequaloneDist, n_d, n_a, n_z, N_j, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params_PT, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptions1, simoptions, vfoptionsL);');
transpathoptions2=transpathoptions;
transpathoptions2.fastOLG=2;
out2=evalc('[PricePath2,GEcondnPath2]=TransitionPath_Case1_FHorz_PType(PricePath, ParamPath, T, V_final_PT, AgentDist_initial_PT, jequaloneDist, n_d, n_a, n_z, N_j, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params_PT, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptions2, simoptions, vfoptionsL);');
fprintf('%s: (1) fastOLG=2 against fastOLG=1, PricePath r, this should be zero: %.3e \n',lab,max(abs(PricePath2.r(:)-PricePath1.r(:))))
fprintf('%s: (1) fastOLG=2 against fastOLG=1, GEcondnPath, this should be zero: %.3e \n',lab,max(abs(GEcondnPath2.CapitalMarket(:)-GEcondnPath1.CapitalMarket(:))))
% anti-vacuity: the solve travelled from the starting guess
fprintf('%s: (1) the fastOLG=2 solve moved the price path off its starting guess, should NOT be zero: %.3e \n',lab,max(abs(PricePath2.r(:)-PricePath.r(:))))

%% (2) The discriminator: the full sweeps solved age by age, once per ptype per full sweep (whitespace collapsed, as the
% command window wraps long lines)
out1c=regexprep(out1,'\s+',' ');
out2c=regexprep(out2,'\s+',' ');
nfull1=numel(strfind(out1c,'a full sweep, solved age by age'));
nfull2=numel(strfind(out2c,'a full sweep, solved age by age'));
temp=regexp(out2c,'of which (\d+) standard verification sweep','tokens','once');
if isempty(temp)
    nverify2=-1; % so the check below cannot pass (not NaN, which CoreSummary would not count)
else
    nverify2=str2double(temp{1});
end
fprintf('%s: (2) fastOLG=2, full sweeps solved age by age, should NOT be zero: %i \n',lab,nfull2)
fprintf('%s: (2) fastOLG=2, full sweeps solved age by age minus N_i*(1+verification sweeps), this should be zero: %i \n',lab,nfull2-2*(1+nverify2))
fprintf('%s: (2) fastOLG=1, full sweeps solved age by age, this should be zero: %i \n',lab,nfull1)

%% (3) lowmemory at fastOLG=2 against lowmemory=0
if hasz && hase && ~contains(combo,'_semiz') % lowmemory=2 loops over both z and e (with semiz the transition path raws have only lowmemory 0 and 1)
    lowmemlist=[1,2];
else
    lowmemlist=1;
end
transpathoptions2q=transpathoptions2;
transpathoptions2q.verbose=0;
for lm=lowmemlist
    vfoptionsLM=vfoptionsL;
    vfoptionsLM.lowmemory=lm;
    [PricePath2lm,GEcondnPath2lm]=TransitionPath_Case1_FHorz_PType(PricePath, ParamPath, T, V_final_PT, AgentDist_initial_PT, jequaloneDist, n_d, n_a, n_z, N_j, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params_PT, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptions2q, simoptions, vfoptionsLM);
    fprintf('%s: (3) fastOLG=2, lowmemory=%i against lowmemory=0, PricePath r, this should be zero: %.3e \n',lab,lm,max(abs(PricePath2lm.r(:)-PricePath2.r(:))))
    fprintf('%s: (3) fastOLG=2, lowmemory=%i against lowmemory=0, GEcondnPath, this should be zero: %.3e \n',lab,lm,max(abs(GEcondnPath2lm.CapitalMarket(:)-GEcondnPath2.CapitalMarket(:))))
end

%% (4) Anderson acceleration (GEnewprice=2): fastOLG=2 against fastOLG=1
transpathoptionsA=rmfield(transpathoptions,'GEnewprice3');
transpathoptionsA.GEnewprice=2;
transpathoptionsA.GEnewprice2.howtoupdate=transpathoptions.GEnewprice3.howtoupdate;
transpathoptionsA.verbose=0;
transpathoptionsA.fastOLG=1;
[PricePathA1,GEcondnPathA1]=TransitionPath_Case1_FHorz_PType(PricePath, ParamPath, T, V_final_PT, AgentDist_initial_PT, jequaloneDist, n_d, n_a, n_z, N_j, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params_PT, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptionsA, simoptions, vfoptionsL);
transpathoptionsA.fastOLG=2;
[PricePathA2,GEcondnPathA2]=TransitionPath_Case1_FHorz_PType(PricePath, ParamPath, T, V_final_PT, AgentDist_initial_PT, jequaloneDist, n_d, n_a, n_z, N_j, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params_PT, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptionsA, simoptions, vfoptionsL);
fprintf('%s: (4) Anderson, fastOLG=2 against fastOLG=1, PricePath r, this should be zero: %.3e \n',lab,max(abs(PricePathA2.r(:)-PricePathA1.r(:))))
fprintf('%s: (4) Anderson, fastOLG=2 against fastOLG=1, GEcondnPath, this should be zero: %.3e \n',lab,max(abs(GEcondnPathA2.CapitalMarket(:)-GEcondnPathA1.CapitalMarket(:))))

output=struct();

end

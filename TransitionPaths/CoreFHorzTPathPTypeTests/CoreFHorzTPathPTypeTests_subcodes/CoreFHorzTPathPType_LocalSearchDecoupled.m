function output=CoreFHorzTPathPType_LocalSearchDecoupled(T,PricePath,ParamPath,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline,n_a_2A,a_grid_2A,Params_2A,fastOLG,dorefusals)
% vfoptions.localsearch=1 on the general eqm transition path with permanent types, for four types that differ, each with
% its OWN starting window (vfoptions.nlocalsearch by ptype), and whose general eqm condition is conditional on ptype
% (transpathoptions.GEptype), with an interest rate per ptype. The types then do not interact at all, so the one PType
% solve must give exactly what four separate solves without permanent types give, each with that type's window -- which
% it can only do if each ptype has its own reference, its own window and its own ratchet (driven by its own edge count).
%   none: no z, no e; its own n_a and a_grid; nlocalsearch=3
%   z:    z; divide-and-conquer (honoured on the full sweeps); nlocalsearch=2
%   e:    e; a decision variable d; the grid interpolation layer; nlocalsearch=4
%   twoA: two endogenous states (the window is over a1, conditional on (a2prime,a2)); z; nlocalsearch=2
% Each solve runs the shooting algorithm for maxiter=4 with a tolerance it cannot reach, so every solve is exactly: one
% full sweep (which seeds the references), then three restricted sweeps, the window ratcheting after each. Checked, with
% transpathoptions.fastOLG=fastOLG:
%   (1) PricePath and GEcondnPath of each type against its solo solve
%   (2) the window line of each ptype in the local search report, starting at that ptype's own nlocalsearch
% With dorefusals=1, also:
%   (R) the refusals, AS A SET: each must fire, and with its own message

Names_i={'none','z','e','twoA'};
N_i=length(Names_i);

n_e=vfoptionsbaseline.n_e;
e_grid=vfoptionsbaseline.e_grid;
pi_e=vfoptionsbaseline.pi_e;
n_a_none=61;
a_grid_none=5*linspace(0,1,n_a_none)'.^3;

%% Per-type inputs, as structures
n_d_PT=struct(); d_grid_PT=struct(); n_a_PT=struct(); a_grid_PT=struct();
n_z_PT=struct(); z_grid_PT=struct(); pi_z_PT=struct();
ReturnFn_PT=struct(); jequaloneDist_PT=struct();
vfopt_PT=struct(); simopt_PT=struct();
vfopt_PT.n_e=struct(); vfopt_PT.e_grid=struct(); vfopt_PT.pi_e=struct();
simopt_PT.n_e=struct(); simopt_PT.e_grid=struct(); simopt_PT.pi_e=struct();
vfopt_PT.divideandconquer=struct();
vfopt_PT.gridinterplayer=struct(); vfopt_PT.ngridinterp=struct();
simopt_PT.gridinterplayer=struct(); simopt_PT.ngridinterp=struct();
vfopt_PT.nlocalsearch=struct();
Params_PT=Params;
Params_PT.phi1=Params_2A.phi1; % only the twoA ReturnFn uses them
Params_PT.phi2=Params_2A.phi2;

% type 1: none
nm='none';
n_d_PT.(nm)=0; d_grid_PT.(nm)=[];
n_a_PT.(nm)=n_a_none; a_grid_PT.(nm)=a_grid_none;
n_z_PT.(nm)=0; z_grid_PT.(nm)=[]; pi_z_PT.(nm)=[];
ReturnFn_PT.(nm)=@(aprime,a,r,w,kappa_j,sigma,agej,Jr,pension) ReturnFn_nod_noz_noe_nosemiz(aprime,a,r,w,kappa_j,sigma,agej,Jr,pension);
FnsToEvaluate.assets.(nm)=@(aprime,a) a;
FnsToEvaluate.earnings.(nm)=@(aprime,a,w,kappa_j) w*kappa_j;
jequaloneDist_PT.(nm)=zeros(n_a_none,1,'gpuArray');
jequaloneDist_PT.(nm)(1)=1;
vfopt_PT.nlocalsearch.(nm)=3;

% type 2: z, divide-and-conquer
nm='z';
n_d_PT.(nm)=0; d_grid_PT.(nm)=[];
n_a_PT.(nm)=n_a; a_grid_PT.(nm)=a_grid;
n_z_PT.(nm)=n_z; z_grid_PT.(nm)=z_grid; pi_z_PT.(nm)=pi_z;
ReturnFn_PT.(nm)=@(aprime,a,z,r,w,kappa_j,sigma,agej,Jr,pension) ReturnFn_nod_z_noe_nosemiz(aprime,a,z,r,w,kappa_j,sigma,agej,Jr,pension);
FnsToEvaluate.assets.(nm)=@(aprime,a,z) a;
FnsToEvaluate.earnings.(nm)=@(aprime,a,z,w,kappa_j) w*kappa_j*z;
jequaloneDist_PT.(nm)=zeros(n_a,n_z,'gpuArray');
jequaloneDist_PT.(nm)(1,ceil(n_z/2))=1;
vfopt_PT.divideandconquer.(nm)=1;
vfopt_PT.nlocalsearch.(nm)=2;

% type 3: e, with d, grid interpolation layer
nm='e';
n_d_PT.(nm)=n_d; d_grid_PT.(nm)=d_grid;
n_a_PT.(nm)=n_a; a_grid_PT.(nm)=a_grid;
n_z_PT.(nm)=0; z_grid_PT.(nm)=[]; pi_z_PT.(nm)=[];
ReturnFn_PT.(nm)=@(d,aprime,a,e,r,w,kappa_j,sigma,eta,varphi,agej,Jr,pension) ReturnFn_d_noz_e_nosemiz(d,aprime,a,e,r,w,kappa_j,sigma,eta,varphi,agej,Jr,pension);
FnsToEvaluate.assets.(nm)=@(d,aprime,a,e) a;
FnsToEvaluate.earnings.(nm)=@(d,aprime,a,e,w,kappa_j) w*kappa_j*d*e;
vfopt_PT.n_e.(nm)=n_e; vfopt_PT.e_grid.(nm)=e_grid; vfopt_PT.pi_e.(nm)=pi_e;
simopt_PT.n_e.(nm)=n_e; simopt_PT.e_grid.(nm)=e_grid; simopt_PT.pi_e.(nm)=pi_e;
vfopt_PT.gridinterplayer.(nm)=1; vfopt_PT.ngridinterp.(nm)=5;
simopt_PT.gridinterplayer.(nm)=1; simopt_PT.ngridinterp.(nm)=5;
jequaloneDist_PT.(nm)=zeros(n_a,n_e,'gpuArray');
jequaloneDist_PT.(nm)(1,ceil(n_e/2))=1;
vfopt_PT.nlocalsearch.(nm)=4;

% type 4: two endogenous states, z
nm='twoA';
n_d_PT.(nm)=0; d_grid_PT.(nm)=[];
n_a_PT.(nm)=n_a_2A; a_grid_PT.(nm)=a_grid_2A;
n_z_PT.(nm)=n_z; z_grid_PT.(nm)=z_grid; pi_z_PT.(nm)=pi_z;
ReturnFn_PT.(nm)=@(a1prime,a2prime,a1,a2,z,r,w,kappa_j,sigma,agej,Jr,pension,phi1,phi2) ReturnFn2A_nod_z_noe_nosemiz(a1prime,a2prime,a1,a2,z,r,w,kappa_j,sigma,agej,Jr,pension,phi1,phi2);
FnsToEvaluate.assets.(nm)=@(a1prime,a2prime,a1,a2,z) a1;
FnsToEvaluate.earnings.(nm)=@(a1prime,a2prime,a1,a2,z,w,kappa_j) w*kappa_j*z;
jequaloneDist_PT.(nm)=zeros([n_a_2A,n_z],'gpuArray');
jequaloneDist_PT.(nm)(1,1,ceil(n_z/2))=1;
vfopt_PT.nlocalsearch.(nm)=2;

%% General eqm: one condition per ptype, each with its own interest rate
GeneralEqmEqns.CapitalMarket=@(r,assets,earnings) r-0.02-0.01*assets/(1+earnings);
PricePath_PT=struct();
PricePath_PT.r=repmat(PricePath.r,N_i,1); % N_i-by-T, a price that depends on ptype

transpathoptions=struct();
transpathoptions.fastOLG=fastOLG;
transpathoptions.GEnewprice=3; % the shooting algorithm
transpathoptions.GEnewprice3.howtoupdate={'CapitalMarket','r',0,0.5};
transpathoptions.GEptype={'CapitalMarket'};
transpathoptions.maxiter=4; % one full sweep, then three restricted ones
transpathoptions.toleranceGEcondns=1e-12; % never reached, so every solve runs exactly maxiter iterations
transpathoptions.verbose=0;
transpathoptions.graphpricepath=0;
transpathoptions.graphaggvarspath=0;
transpathoptions.graphGEcondns=0;

%% Each type: the initial agent distribution (stationary at the period-1 prices) and V_final (stationary at the final prices)
V_final_PT=struct(); AgentDist_initial_PT=struct();
vfopt_solo=cell(N_i,1); simopt_solo=cell(N_i,1);
for ii=1:N_i
    nm=Names_i{ii};
    vfopt_solo{ii}=struct();
    simopt_solo{ii}=struct();
    if isfield(vfopt_PT.n_e,nm)
        vfopt_solo{ii}.n_e=vfopt_PT.n_e.(nm);
        vfopt_solo{ii}.e_grid=vfopt_PT.e_grid.(nm);
        vfopt_solo{ii}.pi_e=vfopt_PT.pi_e.(nm);
        simopt_solo{ii}.n_e=vfopt_solo{ii}.n_e;
        simopt_solo{ii}.e_grid=vfopt_solo{ii}.e_grid;
        simopt_solo{ii}.pi_e=vfopt_solo{ii}.pi_e;
    end
    if isfield(vfopt_PT.divideandconquer,nm)
        vfopt_solo{ii}.divideandconquer=vfopt_PT.divideandconquer.(nm);
    end
    if isfield(vfopt_PT.gridinterplayer,nm)
        vfopt_solo{ii}.gridinterplayer=vfopt_PT.gridinterplayer.(nm);
        vfopt_solo{ii}.ngridinterp=vfopt_PT.ngridinterp.(nm);
        simopt_solo{ii}.gridinterplayer=simopt_PT.gridinterplayer.(nm);
        simopt_solo{ii}.ngridinterp=simopt_PT.ngridinterp.(nm);
    end
    Params_ii=Params_PT;
    Params_ii.r=PricePath.r(1);
    Params_ii.w=ParamPath.w(1);
    [~,Policy_ii]=ValueFnIter_Case1_FHorz(n_d_PT.(nm),n_a_PT.(nm),n_z_PT.(nm),N_j,d_grid_PT.(nm),a_grid_PT.(nm),z_grid_PT.(nm),pi_z_PT.(nm),ReturnFn_PT.(nm),Params_ii,DiscountFactorParamNames,[],vfopt_solo{ii});
    AgentDist_initial_PT.(nm)=StationaryDist_FHorz_Case1(jequaloneDist_PT.(nm),AgeWeightParamNames,Policy_ii,n_d_PT.(nm),n_a_PT.(nm),n_z_PT.(nm),N_j,pi_z_PT.(nm),Params_ii,simopt_solo{ii});
    Params_ii.r=PricePath.r(end);
    Params_ii.w=ParamPath.w(end);
    V_final_PT.(nm)=ValueFnIter_Case1_FHorz(n_d_PT.(nm),n_a_PT.(nm),n_z_PT.(nm),N_j,d_grid_PT.(nm),a_grid_PT.(nm),z_grid_PT.(nm),pi_z_PT.(nm),ReturnFn_PT.(nm),Params_ii,DiscountFactorParamNames,[],vfopt_solo{ii});
end
AgentDist_initial_PT.ptweights=[0.1;0.2;0.3;0.4];
PTypeDistParamNames={'ptweights_GEtest'};
Params_PT.ptweights_GEtest=[0.1;0.2;0.3;0.4];

% Local search on the path: the same for every ptype, each with its own window
vfopt_PTL=vfopt_PT;
vfopt_PTL.localsearch=1;

lab=sprintf('PType localsearch decoupled types (fastOLG=%i)',fastOLG);

%% One PType solve
outPT=evalc('[PricePath_GE,GEcondnPath_GE]=TransitionPath_Case1_FHorz_PType(PricePath_PT, ParamPath, T, V_final_PT, AgentDist_initial_PT, jequaloneDist_PT, n_d_PT, n_a_PT, n_z_PT, N_j, Names_i, d_grid_PT,a_grid_PT,z_grid_PT, pi_z_PT, ReturnFn_PT, FnsToEvaluate, GeneralEqmEqns, Params_PT, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptions, simopt_PT, vfopt_PTL);');
outPTc=regexprep(outPT,'\s+',' ');

%% Four solo solves, without permanent types, each with its type's window
transpathoptions_solo=rmfield(transpathoptions,'GEptype');
for ii=1:N_i
    nm=Names_i{ii};
    FnsToEvaluate_solo=struct();
    FnsToEvaluate_solo.assets=FnsToEvaluate.assets.(nm);
    FnsToEvaluate_solo.earnings=FnsToEvaluate.earnings.(nm);
    vfopt_soloL=vfopt_solo{ii};
    vfopt_soloL.localsearch=1;
    vfopt_soloL.nlocalsearch=vfopt_PT.nlocalsearch.(nm);
    [PricePath_solo,GEcondnPath_solo]=TransitionPath_Case1_FHorz(PricePath, ParamPath, T, V_final_PT.(nm), AgentDist_initial_PT.(nm), jequaloneDist_PT.(nm), n_d_PT.(nm), n_a_PT.(nm), n_z_PT.(nm), N_j, d_grid_PT.(nm),a_grid_PT.(nm),z_grid_PT.(nm), pi_z_PT.(nm), ReturnFn_PT.(nm), FnsToEvaluate_solo, GeneralEqmEqns, Params_PT, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions_solo, simopt_solo{ii}, vfopt_soloL);

    fprintf('%s: (1) PType vs solo, PricePath r (type %s), this should be zero: %.3e \n',lab,nm,max(abs(PricePath_GE.r.(nm)(:)-PricePath_solo.r(:))))
    fprintf('%s: (1) PType vs solo, GEcondnPath (type %s), this should be zero: %.3e \n',lab,nm,max(abs(GEcondnPath_GE.CapitalMarket.(nm)(:)-GEcondnPath_solo.CapitalMarket(:))))
    fprintf('%s: (2) the window line of type %s starts at its own nlocalsearch (%i), should be one: %i \n',lab,nm,vfopt_PT.nlocalsearch.(nm),contains(outPTc,sprintf('Local search, permanent type %s: nlocalsearch started at %i,',nm,vfopt_PT.nlocalsearch.(nm))))
end
% anti-vacuity: the solve travelled from the starting guess
fprintf('%s: (1) the PType solve moved the price path off its starting guess (type z), should NOT be zero: %.3e \n',lab,max(abs(PricePath_GE.r.z(:)-PricePath.r(:))))

%% (R) The refusals, as a set: each must fire, and with its own message
if dorefusals==1
    err=zeros(1,8);
    msgs=repmat({'(no error was thrown)'},1,8);
    % (R1) vfoptions.localsearch that differs by ptype
    vfoptR=vfopt_PT;
    vfoptR.localsearch=struct('none',1,'z',1,'e',1); % twoA gets the default, 0
    try
        TransitionPath_Case1_FHorz_PType(PricePath_PT, ParamPath, T, V_final_PT, AgentDist_initial_PT, jequaloneDist_PT, n_d_PT, n_a_PT, n_z_PT, N_j, Names_i, d_grid_PT,a_grid_PT,z_grid_PT, pi_z_PT, ReturnFn_PT, FnsToEvaluate, GeneralEqmEqns, Params_PT, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptions, simopt_PT, vfoptR);
    catch ME
        msgs{1}=ME.message;
        err(1)=contains(ME.message,'vfoptions.localsearch must be the same for every permanent type');
    end
    % (R2) nlocalsearch too large for the grid of one ptype (none has n_a=61, so at most 30)
    vfoptR=vfopt_PTL;
    vfoptR.nlocalsearch.none=31;
    try
        TransitionPath_Case1_FHorz_PType(PricePath_PT, ParamPath, T, V_final_PT, AgentDist_initial_PT, jequaloneDist_PT, n_d_PT, n_a_PT, n_z_PT, N_j, Names_i, d_grid_PT,a_grid_PT,z_grid_PT, pi_z_PT, ReturnFn_PT, FnsToEvaluate, GeneralEqmEqns, Params_PT, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptions, simopt_PT, vfoptR);
    catch ME
        msgs{2}=ME.message;
        err(2)=contains(ME.message,'vfoptions.nlocalsearch is too large for the grid of permanent type none');
    end
    % (R3) transpathoptions.finaleqm with local search
    transpathoptionsR=transpathoptions;
    transpathoptionsR=rmfield(transpathoptionsR,'GEptype');
    transpathoptionsR.finaleqm.GeneralEqmEqns.CapitalMarket=GeneralEqmEqns.CapitalMarket;
    transpathoptionsR.finaleqm.howtoupdate={'CapitalMarket','r',0,0.5};
    try
        TransitionPath_Case1_FHorz_PType(PricePath, ParamPath, T, [], AgentDist_initial_PT, jequaloneDist_PT, n_d_PT, n_a_PT, n_z_PT, N_j, Names_i, d_grid_PT,a_grid_PT,z_grid_PT, pi_z_PT, ReturnFn_PT, FnsToEvaluate, GeneralEqmEqns, Params_PT, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptionsR, simopt_PT, vfopt_PTL);
    catch ME
        msgs{3}=ME.message;
        err(3)=contains(ME.message,'transpathoptions.finaleqm is not yet implemented with vfoptions.localsearch=1');
    end
    % (R4) transpathoptions.fastOLG=2 without local search
    transpathoptionsR=transpathoptions;
    transpathoptionsR.fastOLG=2;
    try
        TransitionPath_Case1_FHorz_PType(PricePath_PT, ParamPath, T, V_final_PT, AgentDist_initial_PT, jequaloneDist_PT, n_d_PT, n_a_PT, n_z_PT, N_j, Names_i, d_grid_PT,a_grid_PT,z_grid_PT, pi_z_PT, ReturnFn_PT, FnsToEvaluate, GeneralEqmEqns, Params_PT, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptionsR, simopt_PT, vfopt_PT);
    catch ME
        msgs{4}=ME.message;
        err(4)=contains(ME.message,'transpathoptions.fastOLG=2 means fastOLG for the local search sweeps and slowOLG for the full sweeps, so it requires vfoptions.localsearch=1');
    end
    % (R5) local search without nlocalsearch
    vfoptR=rmfield(vfopt_PTL,'nlocalsearch');
    try
        TransitionPath_Case1_FHorz_PType(PricePath_PT, ParamPath, T, V_final_PT, AgentDist_initial_PT, jequaloneDist_PT, n_d_PT, n_a_PT, n_z_PT, N_j, Names_i, d_grid_PT,a_grid_PT,z_grid_PT, pi_z_PT, ReturnFn_PT, FnsToEvaluate, GeneralEqmEqns, Params_PT, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptions, simopt_PT, vfoptR);
    catch ME
        msgs{5}=ME.message;
        err(5)=contains(ME.message,'When using vfoptions.localsearch=1 you must set vfoptions.nlocalsearch');
    end
    % (R6) localsearch=2 (only ValueFnOnTransPath's 'force it' value)
    vfoptR=vfopt_PTL;
    vfoptR.localsearch=2;
    try
        TransitionPath_Case1_FHorz_PType(PricePath_PT, ParamPath, T, V_final_PT, AgentDist_initial_PT, jequaloneDist_PT, n_d_PT, n_a_PT, n_z_PT, N_j, Names_i, d_grid_PT,a_grid_PT,z_grid_PT, pi_z_PT, ReturnFn_PT, FnsToEvaluate, GeneralEqmEqns, Params_PT, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptions, simopt_PT, vfoptR);
    catch ME
        msgs{6}=ME.message;
        err(6)=contains(ME.message,'vfoptions.localsearch must be 0 or 1 here');
    end
    % (R7) a ratchet step below one
    vfoptR=vfopt_PTL;
    vfoptR.nlocalsearchup=0;
    try
        TransitionPath_Case1_FHorz_PType(PricePath_PT, ParamPath, T, V_final_PT, AgentDist_initial_PT, jequaloneDist_PT, n_d_PT, n_a_PT, n_z_PT, N_j, Names_i, d_grid_PT,a_grid_PT,z_grid_PT, pi_z_PT, ReturnFn_PT, FnsToEvaluate, GeneralEqmEqns, Params_PT, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptions, simopt_PT, vfoptR);
    catch ME
        msgs{7}=ME.message;
        err(7)=contains(ME.message,'vfoptions.nlocalsearchup and vfoptions.nlocalsearchdown must both be at least 1');
    end
    % (R8) nlocalsearch below one, in one ptype
    vfoptR=vfopt_PTL;
    vfoptR.nlocalsearch.e=0;
    try
        TransitionPath_Case1_FHorz_PType(PricePath_PT, ParamPath, T, V_final_PT, AgentDist_initial_PT, jequaloneDist_PT, n_d_PT, n_a_PT, n_z_PT, N_j, Names_i, d_grid_PT,a_grid_PT,z_grid_PT, pi_z_PT, ReturnFn_PT, FnsToEvaluate, GeneralEqmEqns, Params_PT, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptions, simopt_PT, vfoptR);
    catch ME
        msgs{8}=ME.message;
        err(8)=contains(ME.message,'vfoptions.nlocalsearch must be at least 1');
    end
    fprintf('%s: (R1) vfoptions.localsearch that differs by ptype is refused, should be one: %i \n',lab,err(1))
    fprintf('%s: (R2) nlocalsearch too large for the grid of one ptype is refused, naming it, should be one: %i \n',lab,err(2))
    fprintf('%s: (R3) transpathoptions.finaleqm with local search is refused, should be one: %i \n',lab,err(3))
    fprintf('%s: (R4) transpathoptions.fastOLG=2 without local search is refused, should be one: %i \n',lab,err(4))
    fprintf('%s: (R5) local search without nlocalsearch is refused, should be one: %i \n',lab,err(5))
    fprintf('%s: (R6) vfoptions.localsearch=2 is refused, should be one: %i \n',lab,err(6))
    fprintf('%s: (R7) nlocalsearchup=0 is refused, should be one: %i \n',lab,err(7))
    fprintf('%s: (R8) nlocalsearch=0 in one ptype is refused, should be one: %i \n',lab,err(8))
    % A refusal that did not fire with its own message: what happened instead
    for kk=1:8
        if err(kk)==0
            fprintf('%s: (R%i) what happened instead: %s \n',lab,kk,msgs{kk})
        end
    end
end

output=struct();

end

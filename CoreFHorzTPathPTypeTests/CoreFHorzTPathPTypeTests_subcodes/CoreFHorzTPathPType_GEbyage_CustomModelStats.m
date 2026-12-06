function output=CoreFHorzTPathPType_GEbyage_CustomModelStats(T,PricePath,ParamPath,n_a,n_z,N_j,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,fastOLG)
% The FHorz transition path features that let something other than a scalar price be solved for, with permanent types
% (TransitionPath_Case1_FHorz_PType), as CoreFHorzTPathTests doPart(12) does them without:
%   transpathoptions.GE_by_age: a general eqm eqn that depends on age, paired with an N_j-by-T price (one per ptype if
%     the eqn is also in GEptype). Evaluated with every input passed whole, as a row, it returns N_j conditions.
%   Age weights on the PricePath (common, or one N_j-by-T path per ptype).
%   transpathoptions.CustomModelStats: one call per period with V, Policy and AgentDist as structures by ptype, and
%     AgentDist.ptweights, the signature of heteroagentoptions.CustomModelStats in stationary eqm with permanent types.
%   And MultipleRevealTransitionPath_FHorz_PType carrying transpathoptions.initialvalues across reveals, with an
%     N_j-by-T price by ptype.
% The z model (no d, no e, no semiz), transpathoptions.fastOLG=fastOLG. Exact oracles throughout: the path evaluated
% without moving it (shooting with maxiter=1 returns the conditions at the path it was handed), or one update
% (maxiter=2), against the solver without permanent types.
%   (1)  N_i=1 vs without permanent types: a GE_by_age eqn with a COLUMN age-dependent parameter, listed before a scalar
%        eqn whose price comes first; one shooting update, PricePath and GEcondnPath identical; the shapes
%   (2)  two identical types (ptweights 0.6, 0.4) vs without permanent types, evaluated: the age weights on the PricePath
%        (moving over the path), a GE_by_age eqn, and CustomModelStats (the pooled mass of each age)
%   (3)  GEptype and GE_by_age together: two different types (kappa_j), each with its own interest rate and its own
%        N_j-by-T price H (a cohort recursion with H_tminus1 and w_tminus1, initial values by ptype), one shooting update,
%        against two solo solves; Anderson with memory=0 is shooting, with the default memory it is not
%   (4)  the age weights on the PricePath by ptype (a structure of N_j-by-T) vs on the ParamPath by ptype: aggregates and
%        AgentDistOnTransPath_Case1_FHorz_PType
%   (5)  CustomModelStats, evaluated, two different types: E[a|j,t] of one ptype, E[V|j,t] of the other, the pooled mass
%        of each age, and the ptype weight it is given, against ValueFnOnTransPath_PType and AgentDistOnTransPath_PType
%   (6)  CustomModelStats_usergrids=0 (each ptype's internal z grids, a structure) vs =1 (the user's), by hand
%   (7)  _tminus1 of a CustomModelStats output (CustomModelStatsNames) against (5) shifted by hand
%   (8)  refusals, as a set (fastOLG=1 only)
%   (9)  MultipleRevealTransitionPath_FHorz_PType with a reveal that brings no news: the second reveal starts five periods
%        in, from where the first left off (initial values for H_tminus1 and w_tminus1 carried over, H N_j-by-T by ptype),
%        so its path must be the first's continued; and MultipleRevealEvalFnOnTransPath_AggVars_FHorz_PType with an
%        aggregate of H_tminus1 against the paths inside the reveals (fastOLG=1 only)

n_d=0; d_grid=[];
vfoptions=struct();
simoptions=struct();
simoptions.fastOLG=fastOLG; % simoptions.fastOLG=0 requires transpathoptions.fastOLG=0

ReturnFn=@(aprime,a,z,r,w,kappa_j,sigma,agej,Jr,pension) ReturnFn_nod_z_noe_nosemiz(aprime,a,z,r,w,kappa_j,sigma,agej,Jr,pension);
FnsToEvaluate=struct();
FnsToEvaluate.assets=@(aprime,a,z) a;
FnsToEvaluate.one=@(aprime,a,z) 1;
jequaloneDist=zeros([n_a,n_z],'gpuArray');
jequaloneDist(1,ceil(n_z/2))=1;

% The age weights that move over the path (as in CoreFHorzTPath_GEbyage_CustomModelStats)
sj_initial=[linspace(0.99,0.9,N_j-1),0]';
sj_final=[linspace(0.995,0.95,N_j-1),0]';
ramp=min((0:T-1)/(T/2),1);
sjPath=sj_initial+(sj_final-sj_initial).*ramp;
massPath=zeros(N_j,T);
massPath(1,1)=1;
for jj=2:N_j
    massPath(jj,1)=massPath(jj-1,1)*sj_initial(jj-1)/1.01;
end
for tt=2:T
    massPath(1,tt)=massPath(1,tt-1)*(1+0.01*(1-ramp(tt)));
    massPath(2:N_j,tt)=massPath(1:N_j-1,tt-1).*sjPath(1:N_j-1,tt-1);
end
mewjPath=massPath/sum(massPath(:,1)); % sums to one in period 1 only
mewjPathH=mewjPath.*(1+0.2*((1:N_j)'/N_j).*ramp); % the high type's: the same in period 1, then different
Params.mewj=mewjPath(:,1)'; % so that the initial agent distribution agrees with period 1 of the path
lab0=sprintf('PType GE_by_age/CustomModelStats (fastOLG=%i)',fastOLG);
fprintf('%s: the age weights move by up to %.3e over the path, and the two ptypes'' differ by up to %.3e (must not be zero) \n',lab0,max(max(abs(mewjPath-mewjPath(:,1)))),max(max(abs(mewjPathH-mewjPath))))

% Evaluate-only: one shooting iteration returns the conditions at the path it was given
transpathoptionsE=struct();
transpathoptionsE.fastOLG=fastOLG;
transpathoptionsE.GEnewprice=3;
transpathoptionsE.maxiter=1;
transpathoptionsE.verbose=0;

% Two different types, kappa_j differs (and ptweights 0.7, 0.3)
Names_i={'low','high'};
N_i=2;
PTypeDistParamNames={'ptweights_GEbyage'};
Params_PT=Params;
Params_PT.kappa_j=struct();
Params_PT.kappa_j.low=Params.kappa_j;
Params_PT.kappa_j.high=1.4*Params.kappa_j;
Params_PT.ptweights_GEbyage=[0.7;0.3];
Params_solo=cell(N_i,1);
V_final_PT=struct(); Policy_final_PT=struct(); AgentDist_initial_PT=struct();
for ii=1:N_i
    Params_solo{ii}=Params;
    Params_solo{ii}.kappa_j=Params_PT.kappa_j.(Names_i{ii});
    Params_ii=Params_solo{ii};
    Params_ii.r=PricePath.r(1);
    Params_ii.w=ParamPath.w(1);
    [~,Policy_ii]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params_ii,DiscountFactorParamNames,[],vfoptions);
    AgentDist_initial_PT.(Names_i{ii})=StationaryDist_FHorz_Case1(jequaloneDist,AgeWeightParamNames,Policy_ii,n_d,n_a,n_z,N_j,pi_z,Params_ii,simoptions);
    Params_ii.r=PricePath.r(end);
    Params_ii.w=ParamPath.w(end);
    [V_final_PT.(Names_i{ii}),Policy_final_PT.(Names_i{ii})]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params_ii,DiscountFactorParamNames,[],vfoptions);
end
AgentDist_initial_PT.ptweights=[0.7;0.3];

% The model without permanent types (the low type), for (1) and (2)
V_final=V_final_PT.low; AgentDist_initial=AgentDist_initial_PT.low;

%% (1) N_i=1 vs without permanent types: GE_by_age, one shooting update
HPath=(1:N_j)'*(1:T)/T; % anything known
Params1=Params;
Params1.colones=ones(N_j,1); % a COLUMN age-dependent parameter
Params1.ptweights_one=1;
PricePath1=PricePath;
PricePath1.H=HPath;
GeneralEqmEqns1=struct();
GeneralEqmEqns1.Hcond=@(H,agej,colones,assets) H-agej.*colones-0.01*assets; % listed BEFORE the scalar one, while H is AFTER r in PricePath
GeneralEqmEqns1.g=@(r,assets) r-0.02-0.001*assets;
transpathoptions1=transpathoptionsE;
transpathoptions1.maxiter=2; % one update, and the conditions at the updated path
transpathoptions1.GEnewprice3.howtoupdate={'Hcond','H',0,0.5; 'g','r',0,0.5};
transpathoptions1.GE_by_age={'Hcond'};
[PricePath1N,GEcondnPath1N]=TransitionPath_Case1_FHorz(PricePath1, ParamPath, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns1, Params1, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions1, simoptions, vfoptions);
AgentDist_initial1=struct('only',AgentDist_initial,'ptweights',1);
[PricePath1P,GEcondnPath1P]=TransitionPath_Case1_FHorz_PType(PricePath1, ParamPath, T, struct('only',V_final), AgentDist_initial1, jequaloneDist, n_d, n_a, n_z, N_j, {'only'}, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns1, Params1, DiscountFactorParamNames, AgeWeightParamNames, {'ptweights_one'}, transpathoptions1, simoptions, vfoptions);
fprintf('%s: (1) N_i=1 vs without permanent types, PricePath H after one update, this should be zero: %.3e \n',lab0,max(max(abs(gather(PricePath1P.H)-gather(PricePath1N.H)))))
fprintf('%s: (1) N_i=1 vs without permanent types, PricePath r after one update, this should be zero: %.3e \n',lab0,max(abs(gather(PricePath1P.r)-gather(PricePath1N.r))))
fprintf('%s: (1) N_i=1 vs without permanent types, GEcondnPath Hcond, this should be zero: %.3e \n',lab0,max(max(abs(gather(GEcondnPath1P.Hcond)-gather(GEcondnPath1N.Hcond)))))
fprintf('%s: (1) N_i=1 vs without permanent types, GEcondnPath g, this should be zero: %.3e \n',lab0,max(abs(gather(GEcondnPath1P.g)-gather(GEcondnPath1N.g))))
fprintf('%s: (1) the GE_by_age condition is N_j-by-(T-1), and the price N_j-by-T, should be one: %i \n',lab0,isequal(size(GEcondnPath1P.Hcond),[N_j,T-1]) && isequal(size(PricePath1P.H),[N_j,T]))
fprintf('%s: (1) for scale, the update moved H by %.3e (must not be zero) \n',lab0,max(max(abs(gather(PricePath1P.H(:,1:T-1))-HPath(:,1:T-1)))))

%% (2) two identical types vs without permanent types, evaluated: age weights on the PricePath, GE_by_age, CustomModelStats
Params2=Params;
Params2.ptweights_two=[0.6;0.4];
AgentDist_initial2=struct('low',AgentDist_initial,'high',AgentDist_initial,'ptweights',[0.6;0.4]);
V_final2=struct('low',V_final,'high',V_final);
PricePath2=PricePath;
PricePath2.mewj=mewjPath;
PricePath2.Pm=zeros(N_j,T);
GeneralEqmEqns2=struct();
GeneralEqmEqns2.g=@(assets,one) assets+1000*one;
GeneralEqmEqns2.gmewj=@(mewj) mewj; % the age weights price only needs a condition to be paired with
GeneralEqmEqns2.gm=@(massj) massj; % exposes the CustomModelStats output
transpathoptions2=transpathoptionsE;
transpathoptions2.GEnewprice3.howtoupdate={'g','r',0,0.1; 'gmewj','mewj',0,1; 'gm','Pm',0,1};
transpathoptions2.GE_by_age={'gmewj','gm'};
% the pooled mass of each age, from the structures by ptype (and the same without permanent types)
transpathoptions2N=transpathoptions2;
transpathoptions2N.CustomModelStats=@(V,Policy,AgentDist,Parameters,FnsToEvaluate,n_d,n_a,n_z,N_j,d_grid,a_grid,z_gridvals_J,pi_z_J,transpathoptions,vfoptions,simoptions) struct('massj',reshape(sum(reshape(AgentDist,n_a,[],N_j),[1,2]),1,N_j));
transpathoptions2P=transpathoptions2;
transpathoptions2P.CustomModelStats=@(V,Policy,AgentDist,Parameters,FnsToEvaluate,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_gridvals_J,pi_z_J,transpathoptions,vfoptions,simoptions) struct('massj', ...
    AgentDist.ptweights(1)*reshape(sum(reshape(AgentDist.(Names_i{1}),n_a,[],N_j),[1,2]),1,N_j)+AgentDist.ptweights(2)*reshape(sum(reshape(AgentDist.(Names_i{2}),n_a,[],N_j),[1,2]),1,N_j));
[~,GEcondnPath2N]=TransitionPath_Case1_FHorz(PricePath2, ParamPath, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns2, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions2N, simoptions, vfoptions);
[~,GEcondnPath2P]=TransitionPath_Case1_FHorz_PType(PricePath2, ParamPath, T, V_final2, AgentDist_initial2, jequaloneDist, n_d, n_a, n_z, N_j, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns2, Params2, DiscountFactorParamNames, AgeWeightParamNames, {'ptweights_two'}, transpathoptions2P, simoptions, vfoptions);
fprintf('%s: (2) identical types vs without permanent types, age weights on the PricePath, aggregates, this should be zero: %.3e \n',lab0,max(abs(gather(GEcondnPath2P.g)-gather(GEcondnPath2N.g))))
fprintf('%s: (2) identical types vs without permanent types, CustomModelStats pooled mass of each age, this should be zero: %.3e \n',lab0,max(max(abs(gather(GEcondnPath2P.gm)-gather(GEcondnPath2N.gm)))))
fprintf('%s: (2) CustomModelStats pooled mass of each age vs the age weights path, this should be zero: %.3e \n',lab0,max(max(abs(gather(GEcondnPath2P.gm)-mewjPath(:,1:T-1)))))

%% (3) GEptype and GE_by_age together, two different types, vs two solo solves
% H(1,t)=0 and H(j,t)=H(j-1,t-1)+w(t-1)*kappa_j(j-1) for each ptype (its own kappa_j), with an interest rate by ptype
w0=ParamPath.w(1);
Hinit=struct();
for ii=1:N_i
    kappa_ii=Params_PT.kappa_j.(Names_i{ii});
    Hinit.(Names_i{ii})=[0,cumsum(w0*kappa_ii(1:N_j-1))];
end
GeneralEqmEqns3=struct();
GeneralEqmEqns3.Hcond=@(H,H_tminus1,w_tminus1,kappa_j) H-[0,H_tminus1(1:end-1)+w_tminus1*kappa_j(1:end-1)];
GeneralEqmEqns3.CapitalMarket=@(r,assets) r-0.02-0.001*assets;
PricePath3=struct();
PricePath3.r=struct('high',PricePath.r,'low',PricePath.r); % fields in the opposite order to Names_i
PricePath3.H=struct('low',repmat(Hinit.low',1,T)+0.5,'high',repmat(Hinit.high',1,T)+0.5);
transpathoptions3=struct();
transpathoptions3.fastOLG=fastOLG;
transpathoptions3.GEnewprice=3;
transpathoptions3.GEnewprice3.howtoupdate={'Hcond','H',0,1; 'CapitalMarket','r',0,0.5};
transpathoptions3.GEptype={'Hcond','CapitalMarket'};
transpathoptions3.GE_by_age={'Hcond'};
transpathoptions3.maxiter=2;
transpathoptions3.verbose=0;
transpathoptions3.initialvalues.H=Hinit; % by ptype
transpathoptions3.initialvalues.w=w0;
[PricePath3P,GEcondnPath3P]=TransitionPath_Case1_FHorz_PType(PricePath3, ParamPath, T, V_final_PT, AgentDist_initial_PT, jequaloneDist, n_d, n_a, n_z, N_j, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns3, Params_PT, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptions3, simoptions, vfoptions);
for ii=1:N_i
    nm=Names_i{ii};
    PricePath3S=PricePath;
    PricePath3S.H=PricePath3.H.(nm);
    transpathoptions3S=rmfield(transpathoptions3,'GEptype');
    transpathoptions3S.initialvalues.H=Hinit.(nm);
    [PricePath3Snm,GEcondnPath3Snm]=TransitionPath_Case1_FHorz(PricePath3S, ParamPath, T, V_final_PT.(nm), AgentDist_initial_PT.(nm), jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns3, Params_solo{ii}, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions3S, simoptions, vfoptions);
    fprintf('%s: (3) GEptype and GE_by_age, PType vs solo, PricePath H (type %s), this should be zero: %.3e \n',lab0,nm,max(max(abs(gather(PricePath3P.H.(nm))-gather(PricePath3Snm.H)))))
    fprintf('%s: (3) GEptype and GE_by_age, PType vs solo, PricePath r (type %s), this should be zero: %.3e \n',lab0,nm,max(abs(gather(PricePath3P.r.(nm))-gather(PricePath3Snm.r))))
    fprintf('%s: (3) GEptype and GE_by_age, PType vs solo, GEcondnPath Hcond (type %s), this should be zero: %.3e \n',lab0,nm,max(max(abs(gather(GEcondnPath3P.Hcond.(nm))-gather(GEcondnPath3Snm.Hcond)))))
    fprintf('%s: (3) GEptype and GE_by_age, PType vs solo, GEcondnPath CapitalMarket (type %s), this should be zero: %.3e \n',lab0,nm,max(abs(gather(GEcondnPath3P.CapitalMarket.(nm))-gather(GEcondnPath3Snm.CapitalMarket))))
end
fprintf('%s: (3) the shapes: H by ptype N_j-by-T, Hcond by ptype N_j-by-(T-1), should be one: %i \n',lab0,isequal(size(PricePath3P.H.low),[N_j,T]) && isequal(size(GEcondnPath3P.Hcond.high),[N_j,T-1]))
fprintf('%s: (3) H of the two ptypes, this should NOT be zero: %.3e \n',lab0,max(max(abs(gather(PricePath3P.H.low)-gather(PricePath3P.H.high)))))
% Anderson: memory=0 is shooting, the default memory is not (at maxiter=3)
transpathoptions3A=rmfield(transpathoptions3,'GEnewprice3');
transpathoptions3A.GEnewprice=2;
transpathoptions3A.GEnewprice2.howtoupdate=transpathoptions3.GEnewprice3.howtoupdate;
transpathoptions3A.maxiter=3;
transpathoptions3A.anderson.warmup=0;
transpathoptions3A.anderson.safeguard=0;
transpathoptions3A.anderson.memory=0;
PricePath3A0=TransitionPath_Case1_FHorz_PType(PricePath3, ParamPath, T, V_final_PT, AgentDist_initial_PT, jequaloneDist, n_d, n_a, n_z, N_j, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns3, Params_PT, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptions3A, simoptions, vfoptions);
transpathoptions3A=rmfield(transpathoptions3A,'anderson');
transpathoptions3A.anderson.warmup=0;
transpathoptions3A.anderson.safeguard=0;
PricePath3A5=TransitionPath_Case1_FHorz_PType(PricePath3, ParamPath, T, V_final_PT, AgentDist_initial_PT, jequaloneDist, n_d, n_a, n_z, N_j, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns3, Params_PT, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptions3A, simoptions, vfoptions);
transpathoptions3S3=transpathoptions3;
transpathoptions3S3.maxiter=3;
PricePath3S3=TransitionPath_Case1_FHorz_PType(PricePath3, ParamPath, T, V_final_PT, AgentDist_initial_PT, jequaloneDist, n_d, n_a, n_z, N_j, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns3, Params_PT, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptions3S3, simoptions, vfoptions);
d30=0; d35=0;
for ii=1:N_i
    nm=Names_i{ii};
    d30=max([d30,max(max(abs(gather(PricePath3A0.H.(nm))-gather(PricePath3S3.H.(nm))))),max(abs(gather(PricePath3A0.r.(nm))-gather(PricePath3S3.r.(nm))))]);
    d35=max([d35,max(max(abs(gather(PricePath3A5.H.(nm))-gather(PricePath3S3.H.(nm))))),max(abs(gather(PricePath3A5.r.(nm))-gather(PricePath3S3.r.(nm))))]);
end
fprintf('%s: (3) Anderson with memory=0 vs shooting, both at maxiter=3, H and r of both types, this should be zero: %.3e \n',lab0,d30)
fprintf('%s: (3) Anderson with the default memory vs shooting, both at maxiter=3, this should NOT be zero: %.3e \n',lab0,d35)

%% (4) the age weights on the PricePath by ptype vs on the ParamPath by ptype
Params4=Params_PT;
Params4.mewj=struct('low',mewjPath(:,1)','high',mewjPathH(:,1)');
PricePath4=PricePath;
PricePath4.mewj=struct('low',mewjPath,'high',mewjPathH);
GeneralEqmEqns4=struct();
GeneralEqmEqns4.g=@(assets,one) assets+1000*one;
GeneralEqmEqns4.gmewj=@(mewj) mewj;
transpathoptions4=transpathoptionsE;
transpathoptions4.GEnewprice3.howtoupdate={'g','r',0,0.1; 'gmewj','mewj',0,1};
transpathoptions4.GEptype={'gmewj'};
transpathoptions4.GE_by_age={'gmewj'};
[~,GEcondnPath4]=TransitionPath_Case1_FHorz_PType(PricePath4, ParamPath, T, V_final_PT, AgentDist_initial_PT, jequaloneDist, n_d, n_a, n_z, N_j, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns4, Params4, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptions4, simoptions, vfoptions);
ParamPath4O=ParamPath;
ParamPath4O.mewj=struct('low',mewjPath,'high',mewjPathH);
GeneralEqmEqns4O=struct();
GeneralEqmEqns4O.g=@(assets,one) assets+1000*one;
transpathoptions4O=transpathoptionsE;
transpathoptions4O.GEnewprice3.howtoupdate={'g','r',0,0.1};
[~,GEcondnPath4O]=TransitionPath_Case1_FHorz_PType(PricePath, ParamPath4O, T, V_final_PT, AgentDist_initial_PT, jequaloneDist, n_d, n_a, n_z, N_j, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns4O, Params4, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptions4O, simoptions, vfoptions);
[~,GEcondnPath4C]=TransitionPath_Case1_FHorz_PType(PricePath, ParamPath, T, V_final_PT, AgentDist_initial_PT, jequaloneDist, n_d, n_a, n_z, N_j, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns4O, Params_PT, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptions4O, simoptions, vfoptions);
fprintf('%s: (4) age weights by ptype on the PricePath vs on the ParamPath, aggregates, this should be zero: %.3e \n',lab0,max(abs(gather(GEcondnPath4.g)-gather(GEcondnPath4O.g))))
fprintf('%s: (4) for scale, the aggregates with the age weights paths vs with period-1 age weights differ by %.3e (must not be zero, or (4) is empty) \n',lab0,max(abs(gather(GEcondnPath4.g)-gather(GEcondnPath4C.g))))
fprintf('%s: (4) the GEptype and GE_by_age condition of the age weights is the price, by ptype, this should be zero: %.3e \n',lab0,max(max(abs([gather(GEcondnPath4.gmewj.low)-mewjPath(:,1:T-1); gather(GEcondnPath4.gmewj.high)-mewjPathH(:,1:T-1)]))))
transpathoptionsV=struct();
transpathoptionsV.fastOLG=fastOLG;
[VPath4,PolicyPath4]=ValueFnOnTransPath_Case1_FHorz_PType(PricePath, ParamPath, T, V_final_PT, Policy_final_PT, Params_PT, n_d, n_a, n_z, N_j, Names_i, d_grid, a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFn, transpathoptionsV, vfoptions);
AgentDistPath4P=AgentDistOnTransPath_Case1_FHorz_PType(AgentDist_initial_PT, jequaloneDist, PricePath4, ParamPath, PolicyPath4, AgeWeightParamNames, PTypeDistParamNames,n_d,n_a,n_z,N_j,Names_i,pi_z, T,Params4, transpathoptionsV, simoptions);
AgentDistPath4O=AgentDistOnTransPath_Case1_FHorz_PType(AgentDist_initial_PT, jequaloneDist, PricePath, ParamPath4O, PolicyPath4, AgeWeightParamNames, PTypeDistParamNames,n_d,n_a,n_z,N_j,Names_i,pi_z, T,Params4, transpathoptionsV, simoptions);
fprintf('%s: (4) AgentDistOnTransPath_PType with the age weights by ptype on the PricePath vs on the ParamPath, this should be zero: %.3e \n',lab0,max([max(abs(gather(AgentDistPath4P.low(:))-gather(AgentDistPath4O.low(:)))),max(abs(gather(AgentDistPath4P.high(:))-gather(AgentDistPath4O.high(:))))]))

%% (5) CustomModelStats, evaluated, two different types
CMS_PT=@(V,Policy,AgentDist,Parameters,FnsToEvaluate,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_gridvals_J,pi_z_J,transpathoptions,vfoptions,simoptions) struct( ...
    'meanalow',reshape(sum(reshape(AgentDist.(Names_i{1}),n_a,[],N_j).*a_grid,[1,2]),1,N_j)./reshape(sum(reshape(AgentDist.(Names_i{1}),n_a,[],N_j),[1,2]),1,N_j), ...
    'meanVhigh',reshape(sum(reshape(AgentDist.(Names_i{2}).*max(V.(Names_i{2}),-realmax),n_a,[],N_j),[1,2]),1,N_j)./reshape(sum(reshape(AgentDist.(Names_i{2}),n_a,[],N_j),[1,2]),1,N_j), ...
    'meanaphigh',reshape(sum(reshape(AgentDist.(Names_i{2}),n_a,[],N_j).*reshape(a_grid(Policy.(Names_i{2})(1,:)),n_a,[],N_j),[1,2]),1,N_j)./reshape(sum(reshape(AgentDist.(Names_i{2}),n_a,[],N_j),[1,2]),1,N_j), ...
    'massj',AgentDist.ptweights(1)*reshape(sum(reshape(AgentDist.(Names_i{1}),n_a,[],N_j),[1,2]),1,N_j)+AgentDist.ptweights(2)*reshape(sum(reshape(AgentDist.(Names_i{2}),n_a,[],N_j),[1,2]),1,N_j), ...
    'ptw1',AgentDist.ptweights(1), ...
    'zsum',sum(z_gridvals_J.(Names_i{1})(:))+sum(z_gridvals_J.(Names_i{2})(:)), ...
    'pizsum',sum(pi_z_J.(Names_i{1})(:))+sum(pi_z_J.(Names_i{2})(:)));
PricePath5=PricePath;
PricePath5.Pa=zeros(N_j,T);
PricePath5.PV=zeros(N_j,T);
PricePath5.Pap=zeros(N_j,T);
PricePath5.Pm=zeros(N_j,T);
GeneralEqmEqns5=struct();
GeneralEqmEqns5.g=@(assets,ptw1) assets+1000*ptw1;
GeneralEqmEqns5.ga=@(meanalow) meanalow;
GeneralEqmEqns5.gV=@(meanVhigh) meanVhigh;
GeneralEqmEqns5.gap=@(meanaphigh) meanaphigh;
GeneralEqmEqns5.gm=@(massj) massj;
transpathoptions5=transpathoptionsE;
transpathoptions5.GEnewprice3.howtoupdate={'g','r',0,0.1; 'ga','Pa',0,1; 'gV','PV',0,1; 'gap','Pap',0,1; 'gm','Pm',0,1};
transpathoptions5.GE_by_age={'ga','gV','gap','gm'};
transpathoptions5.CustomModelStats=CMS_PT;
[~,GEcondnPath5]=TransitionPath_Case1_FHorz_PType(PricePath5, ParamPath, T, V_final_PT, AgentDist_initial_PT, jequaloneDist, n_d, n_a, n_z, N_j, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns5, Params_PT, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptions5, simoptions, vfoptions);
% The oracle: the same, by hand, from the paths of the standalone PType commands
AgentDistPath5=AgentDistOnTransPath_Case1_FHorz_PType(AgentDist_initial_PT, jequaloneDist, PricePath, ParamPath, PolicyPath4, AgeWeightParamNames, PTypeDistParamNames,n_d,n_a,n_z,N_j,Names_i,pi_z, T,Params_PT, transpathoptionsV, simoptions);
DistL=reshape(gather(AgentDistPath5.low),n_a,[],N_j,T);
DistH=reshape(gather(AgentDistPath5.high),n_a,[],N_j,T);
VVH=reshape(gather(VPath4.high),n_a,[],N_j,T);
APH=reshape(gather(a_grid(PolicyPath4.high(1,:))),n_a,[],N_j,T);
massL=reshape(sum(DistL,[1,2]),N_j,T);
massH=reshape(sum(DistH,[1,2]),N_j,T);
meanalowbyhand=reshape(sum(DistL.*gather(a_grid),[1,2]),N_j,T)./massL;
meanVhighbyhand=reshape(sum(DistH.*max(VVH,-realmax),[1,2]),N_j,T)./massH;
meanaphighbyhand=reshape(sum(DistH.*APH,[1,2]),N_j,T)./massH;
massjbyhand=0.7*massL+0.3*massH;
lab=sprintf('%s: (5) CustomModelStats',lab0);
fprintf('%s E[a|j,t] of one ptype vs from AgentDistOnTransPath_PType, this should be zero: %.3e \n',lab,max(max(abs(gather(GEcondnPath5.ga)-meanalowbyhand(:,1:T-1)))))
fprintf('%s E[V|j,t] of the other ptype vs from ValueFnOnTransPath_PType and AgentDistOnTransPath_PType, this should be zero: %.3e \n',lab,max(max(abs(gather(GEcondnPath5.gV)-meanVhighbyhand(:,1:T-1)))))
fprintf('%s E[aprime|j,t] of the other ptype vs from ValueFnOnTransPath_PType and AgentDistOnTransPath_PType, this should be zero: %.3e \n',lab,max(max(abs(gather(GEcondnPath5.gap)-meanaphighbyhand(:,1:T-1)))))
fprintf('%s pooled mass of each age vs by hand, this should be zero: %.3e \n',lab,max(max(abs(gather(GEcondnPath5.gm)-massjbyhand(:,1:T-1)))))
GeneralEqmEqns5g=struct('g',@(assets) assets); % the pooled assets alone, to check the ptype weight CustomModelStats is given
transpathoptions5g=transpathoptionsE;
transpathoptions5g.GEnewprice3.howtoupdate={'g','r',0,0.1};
[~,GEcondnPath5g]=TransitionPath_Case1_FHorz_PType(PricePath, ParamPath, T, V_final_PT, AgentDist_initial_PT, jequaloneDist, n_d, n_a, n_z, N_j, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns5g, Params_PT, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptions5g, simoptions, vfoptions);
fprintf('%s AgentDist.ptweights(1) it is given vs 0.7, this should be zero: %.3e \n',lab,max(abs((gather(GEcondnPath5.g)-gather(GEcondnPath5g.g))/1000-0.7)))
fprintf('%s for scale, E[a|j,t] of the two ptypes differ by %.3e (must not be zero) \n',lab,max(max(abs(meanalowbyhand-reshape(sum(DistH.*gather(a_grid),[1,2]),N_j,T)./massH))))
fprintf('%s a GE_by_age condition is N_j-by-(T-1), should be one: %i \n',lab,isequal(size(GEcondnPath5.ga),[N_j,T-1]))

%% (6) CustomModelStats_usergrids
% z_grid and pi_z are the same for both ptypes and do not depend on age, so each ptype's internal z_gridvals_J [N_z,1,N_j]
% sums to N_j times the user's z_grid, and pi_z_J ([N_z,N_z,N_j-1]) to N_j-1 times the user's pi_z
GeneralEqmEqns6=struct();
GeneralEqmEqns6.g=@(zsum,pizsum) zsum+1000*pizsum;
for uu=0:1
    transpathoptions6=transpathoptionsE;
    transpathoptions6.GEnewprice3.howtoupdate={'g','r',0,0.1};
    if uu==0
        transpathoptions6.CustomModelStats=CMS_PT;
    else % the user's z_grid and pi_z are not structures
        transpathoptions6.CustomModelStats=@(V,Policy,AgentDist,Parameters,FnsToEvaluate,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_gridvals_J,pi_z_J,transpathoptions,vfoptions,simoptions) struct('zsum',sum(z_gridvals_J(:)),'pizsum',sum(pi_z_J(:)));
    end
    transpathoptions6.CustomModelStats_usergrids=uu;
    [~,GEcondnPath6]=TransitionPath_Case1_FHorz_PType(PricePath, ParamPath, T, V_final_PT, AgentDist_initial_PT, jequaloneDist, n_d, n_a, n_z, N_j, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns6, Params_PT, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptions6, simoptions, vfoptions);
    byhand=(1+(uu==0)*(2*N_j-1))*sum(gather(z_grid(:)))+1000*(1+(uu==0)*(2*(N_j-1)-1))*sum(gather(pi_z(:)));
    fprintf('%s: (6) CustomModelStats_usergrids=%i, the z grids and transition matrices it is given vs by hand, this should be zero: %.3e \n',lab0,uu,max(abs(gather(GEcondnPath6.g)-byhand)))
end

%% (7) _tminus1 of a CustomModelStats output
PricePath7=PricePath;
PricePath7.Pa=zeros(N_j,T);
GeneralEqmEqns7=struct();
GeneralEqmEqns7.g=@(assets) assets;
GeneralEqmEqns7.ga=@(meanalow_tminus1) meanalow_tminus1;
transpathoptions7=transpathoptionsE;
transpathoptions7.GEnewprice3.howtoupdate={'g','r',0,0.1; 'ga','Pa',0,1};
transpathoptions7.GE_by_age={'ga'};
transpathoptions7.CustomModelStats=CMS_PT;
transpathoptions7.CustomModelStatsNames={'meanalow','meanVhigh','meanaphigh','massj','ptw1','zsum','pizsum'};
transpathoptions7.initialvalues.meanalow=7*ones(1,N_j);
[~,GEcondnPath7]=TransitionPath_Case1_FHorz_PType(PricePath7, ParamPath, T, V_final_PT, AgentDist_initial_PT, jequaloneDist, n_d, n_a, n_z, N_j, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns7, Params_PT, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptions7, simoptions, vfoptions);
byhand7=[7*ones(N_j,1), gather(GEcondnPath5.ga(:,1:T-2))];
fprintf('%s: (7) meanalow_tminus1 vs (5) shifted by hand, this should be zero: %.3e \n',lab0,max(max(abs(gather(GEcondnPath7.ga)-byhand7))))

%% (8) refusals, as a set (fastOLG=1 only)
if fastOLG==1
    refusalname={}; refusalfired=[];
    % (a) a GE_by_age name that is not a GE eqn
    transpathoptions8=transpathoptions3; transpathoptions8.GE_by_age={'Hcond','nothere'}; fired=0;
    try
        TransitionPath_Case1_FHorz_PType(PricePath3, ParamPath, T, V_final_PT, AgentDist_initial_PT, jequaloneDist, n_d, n_a, n_z, N_j, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns3, Params_PT, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptions8, simoptions, vfoptions);
    catch ME
        fired=contains(ME.message,'is not one of the GeneralEqmEqns');
    end
    refusalname{end+1}='GE_by_age name that is not a GE eqn'; refusalfired(end+1)=fired;
    % (b) a GE_by_age eqn paired with a scalar price (by ptype)
    transpathoptions8=transpathoptions3; transpathoptions8.GE_by_age={'Hcond','CapitalMarket'}; fired=0;
    try
        TransitionPath_Case1_FHorz_PType(PricePath3, ParamPath, T, V_final_PT, AgentDist_initial_PT, jequaloneDist, n_d, n_a, n_z, N_j, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns3, Params_PT, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptions8, simoptions, vfoptions);
    catch ME
        fired=contains(ME.message,'is not N_j-by-T (for each permanent type)');
    end
    refusalname{end+1}='GE_by_age eqn paired with a scalar price'; refusalfired(end+1)=fired;
    % (c) an N_j-by-T price (by ptype) whose eqn is not in GE_by_age
    transpathoptions8=transpathoptions3; transpathoptions8.GE_by_age={}; fired=0;
    try
        TransitionPath_Case1_FHorz_PType(PricePath3, ParamPath, T, V_final_PT, AgentDist_initial_PT, jequaloneDist, n_d, n_a, n_z, N_j, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns3, Params_PT, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptions8, simoptions, vfoptions);
    catch ME
        fired=contains(ME.message,'must be in transpathoptions.GE_by_age');
    end
    refusalname{end+1}='N_j-by-T price whose eqn is not in GE_by_age'; refusalfired(end+1)=fired;
    % (d) an eqn in both GEptype and GE_by_age, with a price that is not a structure
    PricePath8=PricePath3; PricePath8.H=repmat(Hinit.low',1,T); fired=0;
    try
        TransitionPath_Case1_FHorz_PType(PricePath8, ParamPath, T, V_final_PT, AgentDist_initial_PT, jequaloneDist, n_d, n_a, n_z, N_j, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns3, Params_PT, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptions3, simoptions, vfoptions);
    catch ME
        fired=contains(ME.message,'depends on both permanent type and age, so it must be a structure');
    end
    refusalname{end+1}='GEptype and GE_by_age eqn with a price that is not a structure'; refusalfired(end+1)=fired;
    % (e) a GEptype eqn whose price does not depend on ptype
    PricePath8=PricePath3; PricePath8.r=PricePath.r; fired=0;
    try
        TransitionPath_Case1_FHorz_PType(PricePath8, ParamPath, T, V_final_PT, AgentDist_initial_PT, jequaloneDist, n_d, n_a, n_z, N_j, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns3, Params_PT, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptions3, simoptions, vfoptions);
    catch ME
        fired=contains(ME.message,'does not depend on permanent type');
    end
    refusalname{end+1}='GEptype eqn with a price that does not depend on ptype'; refusalfired(end+1)=fired;
    % (f) age weights on the PricePath that are not N_j-by-T
    PricePath8=PricePath; PricePath8.mewj=ones(1,T)/N_j;
    GeneralEqmEqns8=struct('g',@(assets) assets,'gmewj',@(mewj) mewj);
    transpathoptions8=transpathoptionsE; transpathoptions8.GEnewprice3.howtoupdate={'g','r',0,0.1; 'gmewj','mewj',0,1}; fired=0;
    try
        TransitionPath_Case1_FHorz_PType(PricePath8, ParamPath, T, V_final_PT, AgentDist_initial_PT, jequaloneDist, n_d, n_a, n_z, N_j, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns8, Params_PT, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptions8, simoptions, vfoptions);
    catch ME
        fired=contains(ME.message,'so they must be N_j-by-T');
    end
    refusalname{end+1}='age weights on the PricePath that are not N_j-by-T'; refusalfired(end+1)=fired;
    % (g) age weights on both the PricePath and the ParamPath
    fired=0;
    try
        TransitionPath_Case1_FHorz_PType(PricePath4, ParamPath4O, T, V_final_PT, AgentDist_initial_PT, jequaloneDist, n_d, n_a, n_z, N_j, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns4, Params4, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptions4, simoptions, vfoptions);
    catch ME
        fired=contains(ME.message,'in both PricePath and ParamPath');
    end
    refusalname{end+1}='age weights on both the PricePath and the ParamPath'; refusalfired(end+1)=fired;
    % (h) GE_by_age with an N_j that differs across ptypes
    N_j8=struct('low',N_j,'high',N_j-1); fired=0;
    try
        TransitionPath_Case1_FHorz_PType(PricePath3, ParamPath, T, V_final_PT, AgentDist_initial_PT, jequaloneDist, n_d, n_a, n_z, N_j8, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns3, Params_PT, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptions3, simoptions, vfoptions);
    catch ME
        fired=contains(ME.message,'requires every permanent type to have the same N_j');
    end
    refusalname{end+1}='GE_by_age with N_j that differs across ptypes'; refusalfired(end+1)=fired;
    % (i) CustomModelStats with an experience asset
    vfoptions8=vfoptions; vfoptions8.experienceasset=1; fired=0;
    try
        TransitionPath_Case1_FHorz_PType(PricePath, ParamPath, T, V_final_PT, AgentDist_initial_PT, jequaloneDist, n_d, n_a, n_z, N_j, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns6, Params_PT, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptions6, simoptions, vfoptions8);
    catch ME
        fired=contains(ME.message,'CustomModelStats is not yet implemented with an experience asset');
    end
    refusalname{end+1}='CustomModelStats with an experience asset'; refusalfired(end+1)=fired;
    % (j) CustomModelStatsNames without CustomModelStats
    transpathoptions8=rmfield(transpathoptions6,'CustomModelStats'); transpathoptions8.CustomModelStatsNames={'zsum'}; fired=0;
    try
        TransitionPath_Case1_FHorz_PType(PricePath, ParamPath, T, V_final_PT, AgentDist_initial_PT, jequaloneDist, n_d, n_a, n_z, N_j, Names_i, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns5g, Params_PT, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptions8, simoptions, vfoptions);
    catch ME
        fired=contains(ME.message,'CustomModelStatsNames is only for use with transpathoptions.CustomModelStats');
    end
    refusalname{end+1}='CustomModelStatsNames without CustomModelStats'; refusalfired(end+1)=fired;
    % (k) multiple reveal with _tminus1 of a CustomModelStats output
    transpathoptions8=transpathoptions7; fired=0;
    try
        MultipleRevealTransitionPath_FHorz_PType(struct('r',ramp), struct('t0001',struct('w',ParamPath.w)), T, AgentDist_initial_PT, jequaloneDist, n_d, n_a, n_z, N_j, Names_i, pi_z, d_grid,a_grid,z_grid, ReturnFn, FnsToEvaluate, GeneralEqmEqns5g, GeneralEqmEqns5g, Params_PT, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptions8, simoptions, vfoptions, struct(), simoptions, vfoptions);
    catch ME
        fired=contains(ME.message,'cannot use _tminus1 of a CustomModelStats');
    end
    refusalname{end+1}='multiple reveal with _tminus1 of a CustomModelStats output'; refusalfired(end+1)=fired;
    for rr=1:length(refusalname)
        fprintf('%s: (8) refused: %s, should be one: %i \n',lab0,refusalname{rr},refusalfired(rr))
    end
end

%% (9) Multiple reveal: a reveal that brings no news (fastOLG=1 only)
if fastOLG==1
    % The model of (3), with a common interest rate (its market pooled across ptypes) and H by ptype (GEptype and
    % GE_by_age), so the stationary general eqm of each reveal (HeteroAgentStationaryEqm_Case1_FHorz_PType) has both too.
    % The second reveal, t0006, has the same w as the first from period 6 on: no news. So its path is the first's,
    % continued, which needs the period-0 values of H_tminus1 (N_j by ptype) and w_tminus1 carried over from the first.
    % An aggregate of H_tminus1 (Hlag, by age) checks the carry-over in MultipleRevealEvalFnOnTransPath_AggVars_FHorz_PType.
    FnsToEvaluate9=FnsToEvaluate;
    FnsToEvaluate9.Hlag=@(aprime,a,z,H_tminus1) H_tminus1;
    GeneralEqmEqns9=struct();
    GeneralEqmEqns9.rmarket=@(r,assets) r-0.05*(1+assets)^(-0.5);
    GeneralEqmEqns9.Hcond=@(H,w,kappa_j) H-[0,cumsum(w*kappa_j(1:end-1))];
    GeneralEqmEqns9T=struct();
    GeneralEqmEqns9T.rmarket=@(r,assets) r-0.05*(1+assets)^(-0.5);
    GeneralEqmEqns9T.Hcond=@(H,H_tminus1,w_tminus1,kappa_j) H-[0,H_tminus1(1:end-1)+w_tminus1*kappa_j(1:end-1)];
    Params9=Params_PT;
    Params9.r=PricePath.r(1);
    Params9.w=w0;
    Params9.H=struct('low',Hinit.low','high',Hinit.high');
    Params9.H_tminus1=Params9.H; % only for the stationary general eqm of each reveal, where Hlag is evaluated too (on the path, transpathoptions.initialvalues.H is used)
    wPath=ParamPath.w;
    ParamPath9=struct();
    ParamPath9.t0001.w=wPath;
    ParamPath9.t0006.w=[wPath(6:T),wPath(T)*ones(1,5)]; % no news
    PricePathShaper9=struct();
    PricePathShaper9.r=ramp;
    PricePathShaper9.H=struct('low',ramp,'high',ramp);
    heteroagentoptions9=struct();
    heteroagentoptions9.fminalgo=5;
    heteroagentoptions9.fminalgo5.howtoupdate={'rmarket','r',0,0.5; 'Hcond','H',0,1};
    heteroagentoptions9.GEptype={'Hcond'};
    heteroagentoptions9.GE_by_age={'Hcond'};
    heteroagentoptions9.toleranceGEprices=1e-8;
    heteroagentoptions9.toleranceGEcondns=1e-8;
    heteroagentoptions9.verbose=0;
    transpathoptions9=struct();
    transpathoptions9.fastOLG=1;
    transpathoptions9.GEnewprice=3;
    transpathoptions9.GEnewprice3.howtoupdate={'rmarket','r',0,0.5; 'Hcond','H',0,1};
    transpathoptions9.GEptype={'Hcond'};
    transpathoptions9.GE_by_age={'Hcond'};
    transpathoptions9.toleranceGEcondns=1e-7;
    transpathoptions9.maxiter=500;
    transpathoptions9.verbose=0;
    transpathoptions9.initialvalues.H=Hinit; % by ptype, rows
    transpathoptions9.initialvalues.w=w0;
    [RealizedPricePath9,~,PricePath9,multirevealsummary9]=MultipleRevealTransitionPath_FHorz_PType(PricePathShaper9, ParamPath9, T, AgentDist_initial_PT, jequaloneDist, n_d, n_a, n_z, N_j, Names_i, pi_z, d_grid,a_grid,z_grid, ReturnFn, FnsToEvaluate9, GeneralEqmEqns9, GeneralEqmEqns9T, Params9, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, transpathoptions9, simoptions, vfoptions, heteroagentoptions9, simoptions, vfoptions);
    lab9=sprintf('%s: (9) multiple reveal, no news',lab0);
    fprintf('%s: r of the second reveal vs the first continued, this should be near zero: %.3e \n',lab9,max(abs(gather(PricePath9.t0006.r(1:T-10))-gather(PricePath9.t0001.r(6:T-5)))))
    for ii=1:N_i
        nm=Names_i{ii};
        fprintf('%s: H (type %s) of the second reveal vs the first continued, this should be near zero: %.3e \n',lab9,nm,max(max(abs(gather(PricePath9.t0006.H.(nm)(:,1:T-10))-gather(PricePath9.t0001.H.(nm)(:,6:T-5))))))
        % without the carry-over, the second reveal's period 1 would be built on the period-0 values of the first
        fprintf('%s: for scale, H (type %s) in period 6 vs period 1 of the first reveal, this should NOT be zero: %.3e \n',lab9,nm,max(abs(gather(PricePath9.t0001.H.(nm)(:,6))-gather(PricePath9.t0001.H.(nm)(:,1)))))
        fprintf('%s: RealizedPricePath H (type %s) is N_j-by-(5+T), and its first 5 periods are the first reveal''s, this should be zero: %.3e \n',lab9,nm,max(max(abs(gather(RealizedPricePath9.H.(nm)(:,1:5))-gather(PricePath9.t0001.H.(nm)(:,1:5)))))+(~isequal(size(RealizedPricePath9.H.(nm)),[N_j,5+T]))*1e10)
    end
    fprintf('%s: Hlag (the aggregate of H_tminus1) of the second reveal vs the first continued, this should be near zero: %.3e \n',lab9,max(abs(gather(multirevealsummary9.AggVarsPath.t0006.Hlag.Mean(1:T-10))-gather(multirevealsummary9.AggVarsPath.t0001.Hlag.Mean(6:T-5)))))
    % MultipleRevealEvalFnOnTransPath_AggVars_FHorz_PType: Hlag, realized, against the reveals spliced by hand
    transpathoptions9E=struct();
    transpathoptions9E.fastOLG=1;
    transpathoptions9E.initialvalues=transpathoptions9.initialvalues;
    RealizedAggVarsPath9=MultipleRevealEvalFnOnTransPath_AggVars_FHorz_PType(FnsToEvaluate9, multirevealsummary9.AgentDistPath, multirevealsummary9.PolicyPath, PricePath9, ParamPath9, Params9, T, n_d, n_a, n_z, N_j, Names_i, d_grid, a_grid,z_grid, transpathoptions9E, simoptions);
    Hlagspliced=[gather(multirevealsummary9.AggVarsPath.t0001.Hlag.Mean(1:5)), gather(multirevealsummary9.AggVarsPath.t0006.Hlag.Mean(1:T))];
    fprintf('%s: MultipleRevealEvalFnOnTransPath_AggVars_PType Hlag vs the reveals spliced, this should be zero: %.3e \n',lab9,max(abs(gather(RealizedAggVarsPath9.Hlag.Mean)-Hlagspliced)))
end

output=struct();

end

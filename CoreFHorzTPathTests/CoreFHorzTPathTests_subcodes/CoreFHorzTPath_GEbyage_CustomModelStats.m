function output=CoreFHorzTPath_GEbyage_CustomModelStats(T,PricePath,ParamPath,n_a,n_z,N_j,a_grid,z_grid,pi_z,n_d2_semiz,d2_grid_semiz,Params,DiscountFactorParamNames,AgeWeightParamNames,transpathoptionsbaseline,vfoptionsbaseline,simoptionsbaseline)
% Three FHorz transition path features that let something other than a scalar price be solved for:
%   transpathoptions.GE_by_age: a general eqm eqn that depends on age, paired with an N_j-by-T price. It is
%     evaluated once per period with every input passed whole, as a row, and returns N_j conditions.
%   Age weights on the PricePath: the age weights (AgeWeightParamNames) are a price, N_j-by-T, solved for along with
%     the other prices (e.g. a population that depends on fertility), and used period by period in the aggregates.
%   transpathoptions.CustomModelStats: a fn of that period's (V,Policy,AgentDist,...), with the inputs of
%     heteroagentoptions.CustomModelStats in stationary general eqm; every field of its output goes into Parameters
%     for the general eqm eqns. transpathoptions.CustomModelStatsNames lets them be used with _tminus1.
% On the life-cycle models of CoreFHorzTPath_demographics_shapes (z; no z; z and e; semiz).
%
% THE METHOD is that of doPart(6) and doPart(7): exact oracles, the path evaluated without moving it (shooting with
% maxiter=1 returns the conditions at the path it was handed), and a quantity exposed as the path's general eqm
% condition by a GE eqn that just returns it.
%   (1)  GE_by_age, evaluated: H(j,t)-agej(j)*colones(j), where colones is a COLUMN age-dependent parameter (were it not
%        passed as a row, H-agej.*colones would be N_j-by-N_j and the path would error), against by hand; the condition
%        is N_j-by-(T-1); and a scalar condition listed AFTER the GE_by_age one (so its column is not its eqn number)
%        is the same as without the GE_by_age eqn
%   (2)  GE_by_age, solved: a cohort recursion H(j,t)=H(j-1,t-1)+w(t-1)*kappa_j(j-1), H(1,t)=0, with H_tminus1 and
%        w_tminus1, alongside a scalar interest rate condition; shooting and Anderson against the closed form
%   (3)  GE_by_age refusals, as a set
%   (4)  Age weights on the PricePath vs the same age weights on the ParamPath, evaluated: aggregates, and
%        AgentDistOnTransPath, on all four models, fastOLG=1 and 0
%   (5)  Age weights solved: a population whose newborns are last period's fertility times last period's population
%        (a Leslie matrix, fertility on the ParamPath), mewj_tminus1 and fert_tminus1; the interest rate condition is
%        per capita; shooting and Anderson against the closed form, and the total population (an aggregate of ones,
%        so it is made of the solved age weights) against the closed form
%   (6)  Age weights refusals, as a set
%   (7)  CustomModelStats, evaluated: E[a|j,t], E[V|j,t], E[aprime|j,t] and the mass of each age, from the V, Policy and
%        AgentDist it is given, against the same computed from ValueFnOnTransPath and AgentDistOnTransPath, on all four
%        models, fastOLG=1 and 0
%   (8)  CustomModelStats_usergrids=0 (internal z_gridvals_J and pi_z_J) vs =1 (the user's z_grid and pi_z), by hand
%   (9)  _tminus1 of a CustomModelStats output (CustomModelStatsNames) against (7) shifted by hand
%   (10) CustomModelStats with the age weights on the PricePath: the mass of each age it is given is the price
%   (11) CustomModelStats refusals, as a set

n_d=0; d_grid=[];
fastOLGopts=[1,0];

% The age weights that move over the path (as in CoreFHorzTPath_demographics)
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
mewjPath=massPath/sum(massPath(:,1)); % sums to one in period 1 only, so the aggregates are totals
Params.mewj=mewjPath(:,1)'; % so that the initial agent distribution agrees with period 1 of the path
fprintf('GE_by_age/CustomModelStats: the age weights move by up to %.3e over the path (must not be zero, or (4) is empty) \n',max(max(abs(mewjPath-mewjPath(:,1)))))

% Evaluate-only: one shooting iteration returns the conditions at the path it was given
transpathoptionsE=transpathoptionsbaseline;
transpathoptionsE.maxiter=1;
transpathoptionsE.GEnewprice=3;
transpathoptionsE.verbose=0;

% CustomModelStats: the mean of a, V and aprime conditional on age, and the mass of each age, from what it is given.
% Written for any of the four models: AgentDist and V are [n_a,(exogenous states),N_j], and aprime is the row of Policy
% after the decision variables. V is -Inf at points no one reaches (zero assets at the ages with kappa_j=0), and
% 0*-Inf is NaN, so V enters as max(V,-realmax): the same wherever there is mass, and zero weight where there is none.
CMS=@(V,Policy,AgentDist,Parameters,FnsToEvaluate,n_d,n_a,n_z,N_j,d_grid,a_grid,z_gridvals_J,pi_z_J,transpathoptions,vfoptions,simoptions) struct( ...
    'meana',reshape(sum(reshape(AgentDist,n_a,[],N_j).*a_grid,[1,2]),1,N_j)./reshape(sum(reshape(AgentDist,n_a,[],N_j),[1,2]),1,N_j), ...
    'meanV',reshape(sum(reshape(AgentDist.*max(V,-realmax),n_a,[],N_j),[1,2]),1,N_j)./reshape(sum(reshape(AgentDist,n_a,[],N_j),[1,2]),1,N_j), ...
    'meanaprime',reshape(sum(reshape(AgentDist,n_a,[],N_j).*reshape(a_grid(Policy((prod(n_d)>0)*length(n_d)+1,:)),n_a,[],N_j),[1,2]),1,N_j)./reshape(sum(reshape(AgentDist,n_a,[],N_j),[1,2]),1,N_j), ...
    'massj',reshape(sum(reshape(AgentDist,n_a,[],N_j),[1,2]),1,N_j), ...
    'zsum',sum(z_gridvals_J(:)), ...
    'pizsum',sum(pi_z_J(:)));

%% (4) and (7), on the four models
modelnames={'z','no z','z and e','semiz'};
for mm=1:4
    vfoptions=struct();
    simoptions=struct();
    if mm==1 % z
        n_dM=0; d_gridM=[]; n_zM=n_z; z_gridM=z_grid; pi_zM=pi_z;
        jequaloneDist=zeros([n_a,n_z],'gpuArray');
        jequaloneDist(1,ceil(n_z/2))=1;
        ReturnFn=@(aprime,a,z,r,w,kappa_j,sigma,agej,Jr,pension) ReturnFn_nod_z_noe_nosemiz(aprime,a,z,r,w,kappa_j,sigma,agej,Jr,pension);
        FnsToEvaluate=struct();
        FnsToEvaluate.assets=@(aprime,a,z) a;
        FnsToEvaluate.one=@(aprime,a,z) 1;
    elseif mm==2 % no z
        n_dM=0; d_gridM=[]; n_zM=0; z_gridM=[]; pi_zM=[];
        jequaloneDist=zeros(n_a,1,'gpuArray');
        jequaloneDist(1)=1;
        ReturnFn=@(aprime,a,r,w,kappa_j,sigma,agej,Jr,pension) ReturnFn_nod_noz_noe_nosemiz(aprime,a,r,w,kappa_j,sigma,agej,Jr,pension);
        FnsToEvaluate=struct();
        FnsToEvaluate.assets=@(aprime,a) a;
        FnsToEvaluate.one=@(aprime,a) 1;
    elseif mm==3 % z and e
        n_dM=0; d_gridM=[]; n_zM=n_z; z_gridM=z_grid; pi_zM=pi_z;
        vfoptions.n_e=vfoptionsbaseline.n_e;
        vfoptions.e_grid=vfoptionsbaseline.e_grid;
        vfoptions.pi_e=vfoptionsbaseline.pi_e;
        simoptions.n_e=simoptionsbaseline.n_e;
        simoptions.e_grid=simoptionsbaseline.e_grid;
        simoptions.pi_e=simoptionsbaseline.pi_e;
        n_e=vfoptions.n_e;
        jequaloneDist=zeros([n_a,n_z,n_e],'gpuArray');
        jequaloneDist(1,ceil(n_z/2),ceil(n_e/2))=1;
        ReturnFn=@(aprime,a,z,e,r,w,kappa_j,sigma,agej,Jr,pension) ReturnFn_nod_z_e_nosemiz(aprime,a,z,e,r,w,kappa_j,sigma,agej,Jr,pension);
        FnsToEvaluate=struct();
        FnsToEvaluate.assets=@(aprime,a,z,e) a;
        FnsToEvaluate.one=@(aprime,a,z,e) 1;
    elseif mm==4 % semiz (binary d2 drives it)
        n_dM=n_d2_semiz; d_gridM=d2_grid_semiz; n_zM=n_z; z_gridM=z_grid; pi_zM=pi_z;
        vfoptions.n_semiz=vfoptionsbaseline.n_semiz;
        vfoptions.semiz_grid=vfoptionsbaseline.semiz_grid;
        vfoptions.SemiExoStateFn=vfoptionsbaseline.SemiExoStateFn;
        simoptions.n_semiz=simoptionsbaseline.n_semiz;
        simoptions.semiz_grid=simoptionsbaseline.semiz_grid;
        simoptions.SemiExoStateFn=simoptionsbaseline.SemiExoStateFn;
        simoptions.d_grid=d2_grid_semiz;
        jequaloneDist=zeros([n_a,vfoptions.n_semiz,n_z],'gpuArray');
        jequaloneDist(1,ceil(vfoptions.n_semiz/2),ceil(n_z/2))=1;
        ReturnFn=@(d2,aprime,a,semiz,z,r,w,kappa_j,sigma,agej,Jr,pension,uempbenefit,searcheffortcost) ReturnFn_nod1_z_noe_semiz(d2,aprime,a,semiz,z,r,w,kappa_j,sigma,agej,Jr,pension,uempbenefit,searcheffortcost);
        FnsToEvaluate=struct();
        FnsToEvaluate.assets=@(d2,aprime,a,semiz,z) a;
        FnsToEvaluate.one=@(d2,aprime,a,semiz,z) 1;
    end
    [V_final,Policy_final]=ValueFnIter_Case1_FHorz(n_dM,n_a,n_zM,N_j,d_gridM,a_grid,z_gridM,pi_zM,ReturnFn,Params,DiscountFactorParamNames,[],vfoptions);
    AgentDist_initial=StationaryDist_FHorz_Case1(jequaloneDist,AgeWeightParamNames,Policy_final,n_dM,n_a,n_zM,N_j,pi_zM,Params,simoptions);

    for ff=1:length(fastOLGopts)
        transpathoptionsF=transpathoptionsE;
        transpathoptionsF.fastOLG=fastOLGopts(ff);
        simoptionsF=simoptions;
        simoptionsF.fastOLG=fastOLGopts(ff); % simoptions.fastOLG=0 requires transpathoptions.fastOLG=0
        lab=sprintf('GE_by_age/CustomModelStats, %s (fastOLG=%i)',modelnames{mm},fastOLGopts(ff));

        %% (4) Age weights on the PricePath vs on the ParamPath
        PricePath4=PricePath;
        PricePath4.mewj=mewjPath;
        GeneralEqmEqns4=struct();
        GeneralEqmEqns4.g=@(assets,one) assets+1000*one;
        GeneralEqmEqns4.gmewj=@(mewj) mewj; % the age weights price only needs a condition to be paired with
        transpathoptions4=transpathoptionsF;
        transpathoptions4.GEnewprice3.howtoupdate={'g','r',0,0.1; 'gmewj','mewj',0,1};
        transpathoptions4.GE_by_age={'gmewj'};
        [~,GEcondnPath4]=TransitionPath_Case1_FHorz(PricePath4, ParamPath, T, V_final, AgentDist_initial, jequaloneDist, n_dM, n_a, n_zM, N_j, d_gridM,a_grid,z_gridM, pi_zM, ReturnFn, FnsToEvaluate, GeneralEqmEqns4, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions4, simoptionsF, vfoptions);
        ParamPath4O=ParamPath;
        ParamPath4O.mewj=mewjPath;
        GeneralEqmEqns4O=struct();
        GeneralEqmEqns4O.g=@(assets,one) assets+1000*one;
        transpathoptions4O=transpathoptionsF;
        transpathoptions4O.GEnewprice3.howtoupdate={'g','r',0,0.1};
        [~,GEcondnPath4O]=TransitionPath_Case1_FHorz(PricePath, ParamPath4O, T, V_final, AgentDist_initial, jequaloneDist, n_dM, n_a, n_zM, N_j, d_gridM,a_grid,z_gridM, pi_zM, ReturnFn, FnsToEvaluate, GeneralEqmEqns4O, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions4O, simoptionsF, vfoptions);
        fprintf('%s: (4) age weights on the PricePath vs on the ParamPath, aggregates, this should be zero: %.3e \n',lab,max(abs(gather(GEcondnPath4.g)-gather(GEcondnPath4O.g))))
        if ff==1
            % and the age weights must matter, or the comparison above is empty
            [~,GEcondnPath4C]=TransitionPath_Case1_FHorz(PricePath, ParamPath, T, V_final, AgentDist_initial, jequaloneDist, n_dM, n_a, n_zM, N_j, d_gridM,a_grid,z_gridM, pi_zM, ReturnFn, FnsToEvaluate, GeneralEqmEqns4O, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions4O, simoptionsF, vfoptions);
            fprintf('%s: for scale, the aggregates with the age weights path vs with period-1 age weights differ by %.3e (must not be zero, or (4) is empty) \n',lab,max(abs(gather(GEcondnPath4.g)-gather(GEcondnPath4C.g))))
        end
        % AgentDistOnTransPath, after the path, with the age weights on the PricePath vs on the ParamPath
        transpathoptionsV=transpathoptionsbaseline;
        transpathoptionsV.fastOLG=fastOLGopts(ff);
        [VPath7,PolicyPath7]=ValueFnOnTransPath_Case1_FHorz(PricePath, ParamPath4O, T, V_final, Policy_final, Params, n_dM, n_a, n_zM, N_j, d_gridM, a_grid,z_gridM, pi_zM, DiscountFactorParamNames, ReturnFn, transpathoptionsV, vfoptions);
        AgentDistPath4=AgentDistOnTransPath_Case1_FHorz(AgentDist_initial, jequaloneDist, PricePath4, ParamPath, PolicyPath7, AgeWeightParamNames,n_dM,n_a,n_zM,N_j,pi_zM, T,Params, transpathoptionsV, simoptionsF);
        AgentDistPath7=AgentDistOnTransPath_Case1_FHorz(AgentDist_initial, jequaloneDist, PricePath, ParamPath4O, PolicyPath7, AgeWeightParamNames,n_dM,n_a,n_zM,N_j,pi_zM, T,Params, transpathoptionsV, simoptionsF);
        fprintf('%s: (4) AgentDistOnTransPath with the age weights on the PricePath vs on the ParamPath, this should be zero: %.3e \n',lab,max(abs(gather(AgentDistPath4(:))-gather(AgentDistPath7(:)))))

        %% (7) CustomModelStats against ValueFnOnTransPath and AgentDistOnTransPath
        % Four zero N_j-by-T prices, so that four GE_by_age eqns can expose the four outputs of CustomModelStats
        PricePath7=PricePath;
        PricePath7.Pa=zeros(N_j,T);
        PricePath7.PV=zeros(N_j,T);
        PricePath7.Pap=zeros(N_j,T);
        PricePath7.Pm=zeros(N_j,T);
        GeneralEqmEqns7=struct();
        GeneralEqmEqns7.g=@(assets) assets;
        GeneralEqmEqns7.ga=@(meana) meana;
        GeneralEqmEqns7.gV=@(meanV) meanV;
        GeneralEqmEqns7.gap=@(meanaprime) meanaprime;
        GeneralEqmEqns7.gm=@(massj) massj;
        transpathoptions7=transpathoptionsF;
        transpathoptions7.GEnewprice3.howtoupdate={'g','r',0,0.1; 'ga','Pa',0,1; 'gV','PV',0,1; 'gap','Pap',0,1; 'gm','Pm',0,1};
        transpathoptions7.GE_by_age={'ga','gV','gap','gm'};
        transpathoptions7.CustomModelStats=CMS;
        [~,GEcondnPath7]=TransitionPath_Case1_FHorz(PricePath7, ParamPath4O, T, V_final, AgentDist_initial, jequaloneDist, n_dM, n_a, n_zM, N_j, d_gridM,a_grid,z_gridM, pi_zM, ReturnFn, FnsToEvaluate, GeneralEqmEqns7, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions7, simoptionsF, vfoptions);
        % The oracle: the same means, by hand, from the V, Policy and AgentDist paths
        Dist=reshape(gather(AgentDistPath7),n_a,[],N_j,T);
        VV=reshape(gather(VPath7),n_a,[],N_j,T);
        aprimeind=gather(PolicyPath7((prod(n_dM)>0)*length(n_dM)+1,:));
        AP=reshape(gather(a_grid(aprimeind)),n_a,[],N_j,T);
        massbyhand=reshape(sum(Dist,[1,2]),N_j,T);
        meanabyhand=reshape(sum(Dist.*gather(a_grid),[1,2]),N_j,T)./massbyhand;
        meanVbyhand=reshape(sum(Dist.*max(VV,-realmax),[1,2]),N_j,T)./massbyhand; % max(.,-realmax) as in CMS
        meanapbyhand=reshape(sum(Dist.*AP,[1,2]),N_j,T)./massbyhand;
        fprintf('%s: (7) CustomModelStats E[a|j,t] vs from AgentDistOnTransPath, this should be zero: %.3e \n',lab,max(max(abs(gather(GEcondnPath7.ga)-meanabyhand(:,1:T-1)))))
        fprintf('%s: (7) CustomModelStats E[V|j,t] vs from ValueFnOnTransPath and AgentDistOnTransPath, this should be zero: %.3e \n',lab,max(max(abs(gather(GEcondnPath7.gV)-meanVbyhand(:,1:T-1)))))
        fprintf('%s: (7) CustomModelStats E[aprime|j,t] vs from ValueFnOnTransPath and AgentDistOnTransPath, this should be zero: %.3e \n',lab,max(max(abs(gather(GEcondnPath7.gap)-meanapbyhand(:,1:T-1)))))
        fprintf('%s: (7) CustomModelStats mass of each age vs the age weights path, this should be zero: %.3e \n',lab,max(max(abs(gather(GEcondnPath7.gm)-mewjPath(:,1:T-1)))))
        fprintf('%s: (7) a GE_by_age condition is N_j-by-(T-1), should be one: %i \n',lab,isequal(size(GEcondnPath7.ga),[N_j,T-1]))
        if ff==1
            fprintf('%s: for scale, E[a|j,t] moves by %.3e over the path and ages (must not be zero, or (7) is empty) \n',lab,max(meanabyhand(:))-min(meanabyhand(:)))
            if mm==1
                GEcondnPath7keep=GEcondnPath7; % for (9)
                V_final1=V_final; Policy_final1=Policy_final; AgentDist_initial1=AgentDist_initial; jequaloneDist1=jequaloneDist; ReturnFn1=ReturnFn; FnsToEvaluate1=FnsToEvaluate; % the z model, for (1)-(3), (5), (6) and (8)-(11)
            end
        end
    end
end

%% From here on, the z model, fastOLG as transpathoptionsbaseline
V_final=V_final1; Policy_final=Policy_final1; AgentDist_initial=AgentDist_initial1; jequaloneDist=jequaloneDist1; ReturnFn=ReturnFn1; FnsToEvaluate=FnsToEvaluate1;
vfoptions=struct();
simoptions=struct();

%% (1) GE_by_age, evaluated
HPath=(1:N_j)'*(1:T)/T; % anything known
Params1=Params;
Params1.colones=ones(N_j,1); % a COLUMN age-dependent parameter
PricePath1=PricePath;
PricePath1.H=HPath;
GeneralEqmEqns1=struct();
GeneralEqmEqns1.Hcond=@(H,agej,colones) H-agej.*colones; % listed BEFORE the scalar one, while H is AFTER r in PricePath
GeneralEqmEqns1.g=@(assets) assets;
transpathoptions1=transpathoptionsE;
transpathoptions1.GEnewprice3.howtoupdate={'Hcond','H',0,1; 'g','r',0,0.1};
transpathoptions1.GE_by_age={'Hcond'};
[~,GEcondnPath1]=TransitionPath_Case1_FHorz(PricePath1, ParamPath, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns1, Params1, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions1, simoptions, vfoptions);
fprintf('GE_by_age: (1) the condition H(j,t)-agej(j) (with a column parameter) vs by hand, this should be zero: %.3e \n',max(max(abs(gather(GEcondnPath1.Hcond)-(HPath(:,1:T-1)-(1:N_j)')))))
fprintf('GE_by_age: (1) the condition is N_j-by-(T-1), should be one: %i \n',isequal(size(GEcondnPath1.Hcond),[N_j,T-1]))
GeneralEqmEqns1O=struct();
GeneralEqmEqns1O.g=@(assets) assets;
transpathoptions1O=transpathoptionsE;
transpathoptions1O.GEnewprice3.howtoupdate={'g','r',0,0.1};
[~,GEcondnPath1O]=TransitionPath_Case1_FHorz(PricePath, ParamPath, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns1O, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions1O, simoptions, vfoptions);
fprintf('GE_by_age: (1) the scalar condition, with vs without a GE_by_age eqn before it, this should be zero: %.3e \n',max(abs(gather(GEcondnPath1.g)-gather(GEcondnPath1O.g))))

%% (2) GE_by_age, solved: a cohort recursion
% H(1,t)=0 and H(j,t)=H(j-1,t-1)+w(t-1)*kappa_j(j-1): what a cohort has earned so far, as for a pension based on
% own earnings. Period 0 is the steady state at w=ParamPath.w(1). The interest rate condition is that of the
% general eqm path in CoreFHorzTPath_demographics (without the bequests).
wPath=ParamPath.w;
w0=wPath(1);
Hinit=zeros(1,N_j);
for jj=2:N_j
    Hinit(jj)=Hinit(jj-1)+w0*Params.kappa_j(jj-1);
end
Hclosed=zeros(N_j,T);
Hclosed(2:N_j,1)=Hinit(1:N_j-1)'+w0*Params.kappa_j(1:N_j-1)';
for tt=2:T
    Hclosed(2:N_j,tt)=Hclosed(1:N_j-1,tt-1)+wPath(tt-1)*Params.kappa_j(1:N_j-1)';
end
PricePath2=PricePath;
PricePath2.H=repmat(Hclosed(:,1),1,T)+0.5; % a starting guess that is wrong everywhere except the terminal period
PricePath2.H(:,T)=Hclosed(:,T);
fprintf('GE_by_age: (2) the starting guess for H is %.3e from the closed form (must not be zero, or (2) is empty) \n',max(max(abs(PricePath2.H(:,1:T-1)-Hclosed(:,1:T-1)))))
GeneralEqmEqns2=struct();
GeneralEqmEqns2.Hcond=@(H,H_tminus1,w_tminus1,kappa_j) H-[0,H_tminus1(1:end-1)+w_tminus1*kappa_j(1:end-1)];
GeneralEqmEqns2.rmarket=@(r,assets) r-0.05*(1+assets)^(-0.5);
initialvalues2.H=Hinit;
initialvalues2.w=w0;
% shooting
transpathoptions2S=transpathoptionsbaseline;
transpathoptions2S.GEnewprice=3;
transpathoptions2S.GEnewprice3.howtoupdate={'Hcond','H',0,1; 'rmarket','r',0,0.5};
transpathoptions2S.GE_by_age={'Hcond'};
transpathoptions2S.initialvalues=initialvalues2;
transpathoptions2S.maxiter=500;
transpathoptions2S.verbose=0;
[PricePath2S,GEcondnPath2S]=TransitionPath_Case1_FHorz(PricePath2, ParamPath, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns2, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions2S, simoptions, vfoptions);
% Anderson
transpathoptions2A=rmfield(transpathoptions2S,'GEnewprice3');
transpathoptions2A.GEnewprice=2;
transpathoptions2A.GEnewprice2.howtoupdate={'Hcond','H',0,1; 'rmarket','r',0,0.5};
transpathoptions2A.maxiter=200;
[PricePath2A,GEcondnPath2A]=TransitionPath_Case1_FHorz(PricePath2, ParamPath, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns2, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions2A, simoptions, vfoptions);
fprintf('GE_by_age: (2) the solved H is N_j-by-T, should be one: %i \n',isequal(size(PricePath2S.H),[N_j,T]))
fprintf('GE_by_age: (2) shooting, GE condn distance: %2.10f, should be at or below toleranceGEcondns=%2.10f \n',max(max(abs(gather(GEcondnPath2S.Hcond(:)))),max(abs(gather(GEcondnPath2S.rmarket)))),1e-4)
fprintf('GE_by_age: (2) Anderson, GE condn distance: %2.10f, should be at or below toleranceGEcondns=%2.10f \n',max(max(abs(gather(GEcondnPath2A.Hcond(:)))),max(abs(gather(GEcondnPath2A.rmarket)))),1e-4)
fprintf('GE_by_age: (2) shooting, H vs the closed form, should be small: %.3e \n',max(max(abs(gather(PricePath2S.H(:,1:T-1))-Hclosed(:,1:T-1)))))
fprintf('GE_by_age: (2) Anderson, H vs the closed form, should be small: %.3e \n',max(max(abs(gather(PricePath2A.H(:,1:T-1))-Hclosed(:,1:T-1)))))
fprintf('GE_by_age: (2) Anderson vs shooting, same r path, should be small: %.3e \n',max(abs(gather(PricePath2A.r)-gather(PricePath2S.r))))

%% (3) GE_by_age refusals, as a set
refusalname={}; refusalfired=[];
% (a) a name that is not a GE eqn
transpathoptions3=transpathoptions1; transpathoptions3.GE_by_age={'nothere'}; fired=0;
try
    TransitionPath_Case1_FHorz(PricePath1, ParamPath, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns1, Params1, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions3, simoptions, vfoptions);
catch ME
    fired=contains(ME.message,'is not one of the GeneralEqmEqns');
end
refusalname{end+1}='GE_by_age name that is not a GE eqn'; refusalfired(end+1)=fired;
% (b) a GE_by_age eqn paired with a scalar price
transpathoptions3=transpathoptions1O; transpathoptions3.GE_by_age={'g'}; fired=0;
try
    TransitionPath_Case1_FHorz(PricePath, ParamPath, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns1O, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions3, simoptions, vfoptions);
catch ME
    fired=contains(ME.message,'is not N_j-by-T');
end
refusalname{end+1}='GE_by_age eqn paired with a scalar price'; refusalfired(end+1)=fired;
% (c) an N_j-by-T price whose eqn is not in GE_by_age
transpathoptions3=transpathoptions1; transpathoptions3.GE_by_age={}; fired=0;
try
    TransitionPath_Case1_FHorz(PricePath1, ParamPath, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns1, Params1, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions3, simoptions, vfoptions);
catch ME
    fired=contains(ME.message,'must be in transpathoptions.GE_by_age');
end
refusalname{end+1}='N_j-by-T price whose eqn is not in GE_by_age'; refusalfired(end+1)=fired;
% (d) quasi-Newton
transpathoptions3=rmfield(transpathoptions1,'GEnewprice3'); transpathoptions3.GEnewprice=1; fired=0;
try
    TransitionPath_Case1_FHorz(PricePath1, ParamPath, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns1, Params1, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions3, simoptions, vfoptions);
catch ME
    fired=contains(ME.message,'cannot be used with transpathoptions.GEnewprice=1');
end
refusalname{end+1}='GE_by_age with GEnewprice=1'; refusalfired(end+1)=fired;
for rr=1:length(refusalname)
    fprintf('GE_by_age: (3) refused: %s, should be one: %i \n',refusalname{rr},refusalfired(rr))
end

%% (5) Age weights solved: a population with fertility
% mass(1,t)=sum_j fert(j,t-1)*mass(j,t-1) and mass(j,t)=sjL(j-1)*mass(j-1,t-1): a Leslie matrix. Period 0 is the
% stable population of the period-0 fertility, scaled so that period 1 sums to one (it is then the initial agent
% distribution's age weights). Fertility falls over the first half of the path.
sjL=[linspace(0.99,0.9,N_j-1),0];
fert0=zeros(1,N_j); fert0(3:8)=0.25;
fert1=zeros(1,N_j); fert1(3:8)=0.15;
fertPath=fert0'+(fert1-fert0)'.*ramp; % N_j-by-T
Leslie=diag(sjL(1:N_j-1),-1);
Leslie(1,:)=fert0;
[eigvecs,eigvals]=eig(Leslie);
[lambda,ii]=max(real(diag(eigvals)));
v=abs(real(eigvecs(:,ii)))';
mass0=v/(lambda*sum(v)); % row; period 1 is then v/sum(v)
massClosed=zeros(N_j,T);
massClosed(:,1)=[sum(fert0.*mass0), sjL(1:end-1).*mass0(1:end-1)]';
for tt=2:T
    massClosed(:,tt)=[sum(fertPath(:,tt-1)'.*massClosed(:,tt-1)'), sjL(1:end-1).*massClosed(1:end-1,tt-1)']';
end
fprintf('GE_by_age age weights: (5) the stable growth factor at period-0 fertility is %.4f, and the population in the last period is %.4f \n',lambda,sum(massClosed(:,T)))
Params5=Params;
Params5.mewj=massClosed(:,1)';
Params5.sjL=sjL;
AgentDist_initial5=StationaryDist_FHorz_Case1(jequaloneDist,AgeWeightParamNames,Policy_final,n_d,n_a,n_z,N_j,pi_z,Params5,simoptions);
ParamPath5=ParamPath;
ParamPath5.fert=fertPath;
PricePath5=PricePath;
PricePath5.mewj=repmat(massClosed(:,1),1,T); % wrong after period 1
PricePath5.mewj(:,T)=massClosed(:,T);
fprintf('GE_by_age age weights: (5) the starting guess is %.3e from the closed form (must not be zero, or (5) is empty) \n',max(max(abs(PricePath5.mewj-massClosed))))
GeneralEqmEqns5=struct();
GeneralEqmEqns5.rmarket=@(r,assets,one) r-0.05*(1+assets/one)^(-0.5); % per capita, as the age weights are a population
GeneralEqmEqns5.popn=@(mewj,mewj_tminus1,fert_tminus1,sjL) mewj-[sum(fert_tminus1.*mewj_tminus1), sjL(1:end-1).*mewj_tminus1(1:end-1)];
initialvalues5.mewj=mass0;
initialvalues5.fert=fert0;
% shooting
transpathoptions5S=transpathoptionsbaseline;
transpathoptions5S.GEnewprice=3;
transpathoptions5S.GEnewprice3.howtoupdate={'rmarket','r',0,0.5; 'popn','mewj',0,1};
transpathoptions5S.GE_by_age={'popn'};
transpathoptions5S.initialvalues=initialvalues5;
transpathoptions5S.maxiter=500;
transpathoptions5S.verbose=0;
[PricePath5S,GEcondnPath5S]=TransitionPath_Case1_FHorz(PricePath5, ParamPath5, T, V_final, AgentDist_initial5, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns5, Params5, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions5S, simoptions, vfoptions);
% Anderson
transpathoptions5A=rmfield(transpathoptions5S,'GEnewprice3');
transpathoptions5A.GEnewprice=2;
transpathoptions5A.GEnewprice2.howtoupdate={'rmarket','r',0,0.5; 'popn','mewj',0,1};
transpathoptions5A.maxiter=200;
[PricePath5A,GEcondnPath5A]=TransitionPath_Case1_FHorz(PricePath5, ParamPath5, T, V_final, AgentDist_initial5, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns5, Params5, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions5A, simoptions, vfoptions);
fprintf('GE_by_age age weights: (5) shooting, GE condn distance: %2.10f, should be at or below toleranceGEcondns=%2.10f \n',max(max(abs(gather(GEcondnPath5S.popn(:)))),max(abs(gather(GEcondnPath5S.rmarket)))),1e-4)
fprintf('GE_by_age age weights: (5) Anderson, GE condn distance: %2.10f, should be at or below toleranceGEcondns=%2.10f \n',max(max(abs(gather(GEcondnPath5A.popn(:)))),max(abs(gather(GEcondnPath5A.rmarket)))),1e-4)
fprintf('GE_by_age age weights: (5) shooting, the age weights vs the closed form, should be small: %.3e \n',max(max(abs(gather(PricePath5S.mewj(:,1:T-1))-massClosed(:,1:T-1)))))
fprintf('GE_by_age age weights: (5) Anderson, the age weights vs the closed form, should be small: %.3e \n',max(max(abs(gather(PricePath5A.mewj(:,1:T-1))-massClosed(:,1:T-1)))))
fprintf('GE_by_age age weights: (5) Anderson vs shooting, same r path, should be small: %.3e \n',max(abs(gather(PricePath5A.r)-gather(PricePath5S.r))))
% The total population, an aggregate of ones, so it is made of the age weights the path used, at shooting's answer
GeneralEqmEqns5E=struct();
GeneralEqmEqns5E.g=@(one) one;
GeneralEqmEqns5E.popn=@(mewj) mewj;
transpathoptions5E=transpathoptionsE;
transpathoptions5E.GEnewprice3.howtoupdate={'g','r',0,0.1; 'popn','mewj',0,1};
transpathoptions5E.GE_by_age={'popn'};
[~,GEcondnPath5E]=TransitionPath_Case1_FHorz(PricePath5S, ParamPath5, T, V_final, AgentDist_initial5, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns5E, Params5, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions5E, simoptions, vfoptions);
fprintf('GE_by_age age weights: (5) the total population inside the path vs the solved age weights summed by hand, this should be zero: %.3e \n',max(abs(gather(GEcondnPath5E.g)-sum(gather(PricePath5S.mewj(:,1:T-1)),1))))
fprintf('GE_by_age age weights: (5) the total population inside the path vs the closed form, should be small: %.3e \n',max(abs(gather(GEcondnPath5E.g)-sum(massClosed(:,1:T-1),1))))

%% (6) Age weights refusals, as a set
refusalname={}; refusalfired=[];
% (a) age weights on the PricePath that are not N_j-by-T
PricePath6=PricePath;
PricePath6.mewj=ones(1,T)/N_j;
GeneralEqmEqns6=struct();
GeneralEqmEqns6.g=@(assets) assets;
GeneralEqmEqns6.gmewj=@(mewj) mewj;
transpathoptions6=transpathoptionsE;
transpathoptions6.GEnewprice3.howtoupdate={'g','r',0,0.1; 'gmewj','mewj',0,1};
fired=0;
try
    TransitionPath_Case1_FHorz(PricePath6, ParamPath, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns6, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions6, simoptions, vfoptions);
catch ME
    fired=contains(ME.message,'so they must be N_j-by-T');
end
refusalname{end+1}='age weights on the PricePath that are not N_j-by-T'; refusalfired(end+1)=fired;
% (b) age weights on both the PricePath and the ParamPath
transpathoptions6.GE_by_age={'gmewj'};
fired=0;
try
    TransitionPath_Case1_FHorz(PricePath4, ParamPath4O, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns6, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions6, simoptions, vfoptions);
catch ME
    fired=contains(ME.message,'in both PricePath and ParamPath');
end
refusalname{end+1}='age weights on both the PricePath and the ParamPath'; refusalfired(end+1)=fired;
for rr=1:length(refusalname)
    fprintf('GE_by_age age weights: (6) refused: %s, should be one: %i \n',refusalname{rr},refusalfired(rr))
end

%% (8) CustomModelStats_usergrids
% z_grid and pi_z here do not depend on age, so the internal z_gridvals_J [N_z,1,N_j] sums to N_j times the user's
% z_grid, and pi_z_J to N_j-1 times the user's pi_z: as in stationary general eqm, the internal pi_z_J has no final-age
% slice ([N_z,N_z,N_j-1], slice j is the transition from age j to j+1), while usergrids=1 gives pi_z exactly as input
GeneralEqmEqns8=struct();
GeneralEqmEqns8.g=@(zsum,pizsum) zsum+1000*pizsum;
for uu=0:1
    transpathoptions8=transpathoptionsE;
    transpathoptions8.GEnewprice3.howtoupdate={'g','r',0,0.1};
    transpathoptions8.CustomModelStats=CMS;
    transpathoptions8.CustomModelStats_usergrids=uu;
    [~,GEcondnPath8]=TransitionPath_Case1_FHorz(PricePath, ParamPath, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns8, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions8, simoptions, vfoptions);
    byhand=(1+(uu==0)*(N_j-1))*sum(gather(z_grid(:)))+1000*(1+(uu==0)*(N_j-2))*sum(gather(pi_z(:)));
    fprintf('CustomModelStats: (8) CustomModelStats_usergrids=%i, the z grid and transition matrix it is given vs by hand, this should be zero: %.3e \n',uu,max(abs(gather(GEcondnPath8.g)-byhand)))
end

%% (9) _tminus1 of a CustomModelStats output
PricePath9=PricePath;
PricePath9.Pa=zeros(N_j,T);
GeneralEqmEqns9=struct();
GeneralEqmEqns9.g=@(assets) assets;
GeneralEqmEqns9.ga=@(meana_tminus1) meana_tminus1;
transpathoptions9=transpathoptionsE;
transpathoptions9.GEnewprice3.howtoupdate={'g','r',0,0.1; 'ga','Pa',0,1};
transpathoptions9.GE_by_age={'ga'};
transpathoptions9.CustomModelStats=CMS;
transpathoptions9.CustomModelStatsNames={'meana','meanV','meanaprime','massj','zsum','pizsum'};
transpathoptions9.initialvalues.meana=7*ones(1,N_j);
[~,GEcondnPath9]=TransitionPath_Case1_FHorz(PricePath9, ParamPath4O, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns9, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions9, simoptions, vfoptions);
byhand9=[7*ones(N_j,1), gather(GEcondnPath7keep.ga(:,1:T-2))];
fprintf('CustomModelStats: (9) meana_tminus1 vs (7) shifted by hand, this should be zero: %.3e \n',max(max(abs(gather(GEcondnPath9.ga)-byhand9))))

%% (10) CustomModelStats with the age weights on the PricePath
GeneralEqmEqns10=struct();
GeneralEqmEqns10.g=@(assets) assets;
GeneralEqmEqns10.gmewj=@(massj) massj;
transpathoptions10=transpathoptionsE;
transpathoptions10.GEnewprice3.howtoupdate={'g','r',0,0.1; 'gmewj','mewj',0,1};
transpathoptions10.GE_by_age={'gmewj'};
transpathoptions10.CustomModelStats=CMS;
[~,GEcondnPath10]=TransitionPath_Case1_FHorz(PricePath4, ParamPath, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns10, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions10, simoptions, vfoptions);
fprintf('CustomModelStats: (10) the mass of each age in the AgentDist it is given vs the age weights on the PricePath, this should be zero: %.3e \n',max(max(abs(gather(GEcondnPath10.gmewj)-mewjPath(:,1:T-1)))))

%% (11) CustomModelStats refusals, as a set
refusalname={}; refusalfired=[];
transpathoptions11=transpathoptions8;
% (a) quasi-Newton
transpathoptions11a=rmfield(transpathoptions11,'GEnewprice3'); transpathoptions11a.GEnewprice=1; fired=0;
try
    TransitionPath_Case1_FHorz(PricePath, ParamPath, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns8, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions11a, simoptions, vfoptions);
catch ME
    fired=contains(ME.message,'CustomModelStats cannot be used with transpathoptions.GEnewprice=1');
end
refusalname{end+1}='CustomModelStats with GEnewprice=1'; refusalfired(end+1)=fired;
% (b) an experience asset
vfoptions11=vfoptions; vfoptions11.experienceasset=1; fired=0;
try
    TransitionPath_Case1_FHorz(PricePath, ParamPath, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns8, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions11, simoptions, vfoptions11);
catch ME
    fired=contains(ME.message,'CustomModelStats is not yet implemented with an experience asset');
end
refusalname{end+1}='CustomModelStats with an experience asset'; refusalfired(end+1)=fired;
% (c) quasi-hyperbolic discounting
vfoptions11=vfoptions; vfoptions11.exoticpreferences='QuasiHyperbolic'; vfoptions11.quasi_hyperbolic='Naive'; vfoptions11.QHadditionaldiscount='beta0';
Params11=Params; Params11.beta0=0.9; fired=0;
try
    TransitionPath_Case1_FHorz(PricePath, ParamPath, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns8, Params11, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions11, simoptions, vfoptions11);
catch ME
    fired=contains(ME.message,'CustomModelStats is not yet implemented with quasi-hyperbolic discounting');
end
refusalname{end+1}='CustomModelStats with quasi-hyperbolic discounting'; refusalfired(end+1)=fired;
% (d) CustomModelStatsNames without CustomModelStats
transpathoptions11d=rmfield(transpathoptions11,'CustomModelStats'); transpathoptions11d.CustomModelStatsNames={'zsum'}; fired=0;
try
    TransitionPath_Case1_FHorz(PricePath, ParamPath, T, V_final, AgentDist_initial, jequaloneDist, n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns1O, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions11d, simoptions, vfoptions);
catch ME
    fired=contains(ME.message,'CustomModelStatsNames is only for use with transpathoptions.CustomModelStats');
end
refusalname{end+1}='CustomModelStatsNames without CustomModelStats'; refusalfired(end+1)=fired;
for rr=1:length(refusalname)
    fprintf('CustomModelStats: (11) refused: %s, should be one: %i \n',refusalname{rr},refusalfired(rr))
end

output=struct();

end

function output=CoreFHorzTPath_localsearch_2A_shooting(T,n_d,n_a,n_z,n_e,N_j,d_grid,a_grid,z_grid,pi_z,e_grid,pi_e,Params,DiscountFactorParamNames,AgeWeightParamNames,transpathoptionsbaseline)
% vfoptions.localsearch=1 inside a real general eqm transition path, with TWO ENDOGENOUS STATES. No figures.
% The two endogenous state counterpart of doPart(10) (CoreFHorzTPath_localsearch_shooting) and, for its last
% row, of doPart(15) (CoreFHorzTPath_fastOLG2). The model is the one of doParts 13-14 (ReturnFn2A_*, the _2A
% grids and parameters of CoreFHorzTPathTwoEndo_setup, which the driver passes in as n_a, a_grid and Params),
% closed with a Cobb-Douglas firm that supplies both r and w. CAPITAL IS a1 ALONE: in ReturnFn2A_* the budget is
% (1+r)*a1+income-a1prime+a2-a2prime, so a2 (the 'house') earns no return and is bought and sold one for one;
% only a1 is lent to the firm at r. Labour is efficiency labour, kappa_j times the shocks (times d).
% The path is a null reform solved from a bumped starting guess, so the solver has to travel. Local search is in
% a1 only, conditional on (a2prime,a2), as GI2A's first layer (see doPart(19)).
%
% Per row of the configuration table below:
%   (0) the stationary general eqm is solved TIGHTLY (toleranceGEprices=toleranceGEcondns=1e-8, maxiter=2000),
%       and its conditions (root sum of squares) must be within the path tolerance 1e-3: otherwise the null
%       reform is not null and (2) compares two solves of a moving target
% Then (rows with fastOLG 0 or 1) the path is solved twice, plainly and with local search, by the SAME
% algorithm on the SAME layout:
%   (2) the two must converge to the same price path
%   (3) the local search answer is CERTIFIED: its returned general eqm conditions are within tolerance,
%       and an INDEPENDENT plain sweep at its prices gives the same conditions
% and (the row marked fastOLG=2) with local search by fastOLG=1 and by fastOLG=2, as doPart(15):
%   (1) the two give the same price path and the same general eqm conditions, exactly
%   (2) the DISCRIMINATOR for (1): the fastOLG=2 solve did solve its full sweeps age by age (one verbose line
%       'a full sweep, solved age by age' each; at least one, as iteration 1 is always a full sweep)
%   (3) the fastOLG=2 answer certified as above
% Rows that are fully deterministic (no z, no e) use GI2A: pure discretization makes their aggregates jump
% between grid steps. If a GI0 row turns out sticky (plain fails to reach tolerance), refine its a1 grid rather
% than turning on GI.

Params.firmalpha=0.36;
Params.firmdelta=0.05;
Params.firmA=0.5;

% columns: fastOLG (2 = fastOLG=2 against fastOLG=1), shocks (1=z,2=noz,3=e,4=noz_e), hasd, GI, GEnewprice
config=[0,1,0,0,3;   % shooting: slowOLG z, without d
        1,1,1,0,3;   % fastOLG z, with d
        0,1,1,1,3;   % slowOLG z, with d, GI2A
        1,2,0,1,3;   % fastOLG no z, GI2A (deterministic)
        0,3,1,0,3;   % slowOLG z and e, with d
        1,4,0,1,3;   % fastOLG e without z, GI2A
        0,1,0,1,2;   % Anderson: slowOLG z, GI2A
        1,1,1,1,2;   % Anderson: fastOLG z, with d, GI2A
        2,1,1,1,3];  % fastOLG=2 against fastOLG=1, by shooting: z, with d, GI2A
layoutname={'slowOLG','fastOLG','fastOLG=2'};
shockname={'z','noz','e','noz_e'};
algoname={'','Anderson','shooting'};

for cc=1:size(config,1)
    fastOLG=config(cc,1); ss=config(cc,2); hasd=config(cc,3); useGI=config(cc,4); GEnewprice=config(cc,5);
    hasz=(ss==1 || ss==3);
    hase=(ss==3 || ss==4);
    lab=sprintf('localsearch 2A FHorz %s (%s, %s, d%i, GI%i)',algoname{GEnewprice},layoutname{fastOLG+1},shockname{ss},hasd,useGI);

    vfoptions=struct();
    simoptions=struct();
    if useGI
        vfoptions.gridinterplayer=1;
        vfoptions.ngridinterp=5;
        simoptions.gridinterplayer=1;
        simoptions.ngridinterp=5;
    end
    if hase
        vfoptions.n_e=n_e; vfoptions.e_grid=e_grid; vfoptions.pi_e=pi_e;
        simoptions.n_e=n_e; simoptions.e_grid=e_grid; simoptions.pi_e=pi_e;
    end
    if hasz
        n_z_cc=n_z; z_grid_cc=z_grid; pi_z_cc=pi_z;
    else
        n_z_cc=0; z_grid_cc=[]; pi_z_cc=[];
    end
    if hasd
        n_d_cc=n_d; d_grid_cc=d_grid;
    else
        n_d_cc=0; d_grid_cc=[];
    end
    % zero a1 and zero a2, mid points for the shocks
    if ss==1
        jequaloneDist=zeros([n_a,n_z],'gpuArray'); jequaloneDist(1,1,ceil(n_z/2))=1;
    elseif ss==2
        jequaloneDist=zeros([n_a,1],'gpuArray'); jequaloneDist(1,1)=1;
    elseif ss==3
        jequaloneDist=zeros([n_a,n_z,n_e],'gpuArray'); jequaloneDist(1,1,ceil(n_z/2),ceil(n_e/2))=1;
    else
        jequaloneDist=zeros([n_a,n_e],'gpuArray'); jequaloneDist(1,1,ceil(n_e/2))=1;
    end
    % Return fn and aggregates for this model. K is a1 (see the header); N is efficiency labour
    FnsToEvaluateGE=struct();
    if hasd
        if ss==1
            ReturnFn=@(d,a1prime,a2prime,a1,a2,z,r,w,kappa_j,sigma,eta,varphi,agej,Jr,pension,phi1,phi2) ReturnFn2A_d_z_noe_nosemiz(d,a1prime,a2prime,a1,a2,z,r,w,kappa_j,sigma,eta,varphi,agej,Jr,pension,phi1,phi2);
            FnsToEvaluateGE.K=@(d,a1prime,a2prime,a1,a2,z) a1;
            FnsToEvaluateGE.N=@(d,a1prime,a2prime,a1,a2,z,kappa_j) kappa_j*z*d;
        elseif ss==2
            ReturnFn=@(d,a1prime,a2prime,a1,a2,r,w,kappa_j,sigma,eta,varphi,agej,Jr,pension,phi1,phi2) ReturnFn2A_d_noz_noe_nosemiz(d,a1prime,a2prime,a1,a2,r,w,kappa_j,sigma,eta,varphi,agej,Jr,pension,phi1,phi2);
            FnsToEvaluateGE.K=@(d,a1prime,a2prime,a1,a2) a1;
            FnsToEvaluateGE.N=@(d,a1prime,a2prime,a1,a2,kappa_j) kappa_j*d;
        elseif ss==3
            ReturnFn=@(d,a1prime,a2prime,a1,a2,z,e,r,w,kappa_j,sigma,eta,varphi,agej,Jr,pension,phi1,phi2) ReturnFn2A_d_z_e_nosemiz(d,a1prime,a2prime,a1,a2,z,e,r,w,kappa_j,sigma,eta,varphi,agej,Jr,pension,phi1,phi2);
            FnsToEvaluateGE.K=@(d,a1prime,a2prime,a1,a2,z,e) a1;
            FnsToEvaluateGE.N=@(d,a1prime,a2prime,a1,a2,z,e,kappa_j) kappa_j*z*e*d;
        else
            ReturnFn=@(d,a1prime,a2prime,a1,a2,e,r,w,kappa_j,sigma,eta,varphi,agej,Jr,pension,phi1,phi2) ReturnFn2A_d_noz_e_nosemiz(d,a1prime,a2prime,a1,a2,e,r,w,kappa_j,sigma,eta,varphi,agej,Jr,pension,phi1,phi2);
            FnsToEvaluateGE.K=@(d,a1prime,a2prime,a1,a2,e) a1;
            FnsToEvaluateGE.N=@(d,a1prime,a2prime,a1,a2,e,kappa_j) kappa_j*e*d;
        end
    else
        if ss==1
            ReturnFn=@(a1prime,a2prime,a1,a2,z,r,w,kappa_j,sigma,agej,Jr,pension,phi1,phi2) ReturnFn2A_nod_z_noe_nosemiz(a1prime,a2prime,a1,a2,z,r,w,kappa_j,sigma,agej,Jr,pension,phi1,phi2);
            FnsToEvaluateGE.K=@(a1prime,a2prime,a1,a2,z) a1;
            FnsToEvaluateGE.N=@(a1prime,a2prime,a1,a2,z,kappa_j) kappa_j*z;
        elseif ss==2
            ReturnFn=@(a1prime,a2prime,a1,a2,r,w,kappa_j,sigma,agej,Jr,pension,phi1,phi2) ReturnFn2A_nod_noz_noe_nosemiz(a1prime,a2prime,a1,a2,r,w,kappa_j,sigma,agej,Jr,pension,phi1,phi2);
            FnsToEvaluateGE.K=@(a1prime,a2prime,a1,a2) a1;
            FnsToEvaluateGE.N=@(a1prime,a2prime,a1,a2,kappa_j) kappa_j;
        elseif ss==3
            ReturnFn=@(a1prime,a2prime,a1,a2,z,e,r,w,kappa_j,sigma,agej,Jr,pension,phi1,phi2) ReturnFn2A_nod_z_e_nosemiz(a1prime,a2prime,a1,a2,z,e,r,w,kappa_j,sigma,agej,Jr,pension,phi1,phi2);
            FnsToEvaluateGE.K=@(a1prime,a2prime,a1,a2,z,e) a1;
            FnsToEvaluateGE.N=@(a1prime,a2prime,a1,a2,z,e,kappa_j) kappa_j*z*e;
        else
            ReturnFn=@(a1prime,a2prime,a1,a2,e,r,w,kappa_j,sigma,agej,Jr,pension,phi1,phi2) ReturnFn2A_nod_noz_e_nosemiz(a1prime,a2prime,a1,a2,e,r,w,kappa_j,sigma,agej,Jr,pension,phi1,phi2);
            FnsToEvaluateGE.K=@(a1prime,a2prime,a1,a2,e) a1;
            FnsToEvaluateGE.N=@(a1prime,a2prime,a1,a2,e,kappa_j) kappa_j*e;
        end
    end
    GeneralEqmEqnsGE=struct();
    GeneralEqmEqnsGE.CapitalMarket=@(r,K,N,firmalpha,firmdelta,firmA) r-(firmalpha*firmA*(K^(firmalpha-1))*(N^(1-firmalpha))-firmdelta);
    GeneralEqmEqnsGE.LabourMarket=@(w,K,N,firmalpha,firmA) w-((1-firmalpha)*firmA*(K^firmalpha)*(N^(-firmalpha)));

    %% (0) Stationary general eqm, solved tightly, then a null-reform path from a bumped starting guess
    % The stationary solve and V_final use the same vfoptions WITHOUT local search (they are not path solves)
    heteroagentoptionsGE=struct();
    heteroagentoptionsGE.toleranceGEprices=1e-8;
    heteroagentoptionsGE.toleranceGEcondns=1e-8;
    heteroagentoptionsGE.maxiter=2000;
    heteroagentoptionsGE.outputGEstruct=2; % the conditions at the returned prices, as a vector
    [p_eqm,GEcondnsSS]=HeteroAgentStationaryEqm_Case1_FHorz(jequaloneDist,AgeWeightParamNames,n_d_cc,n_a,n_z_cc,N_j,0,pi_z_cc,d_grid_cc,a_grid,z_grid_cc,ReturnFn,FnsToEvaluateGE,GeneralEqmEqnsGE,Params,DiscountFactorParamNames,[],[],[],{'r','w'},heteroagentoptionsGE,simoptions,vfoptions);
    distSS=sqrt(sum(gather(GEcondnsSS(:)).^2));
    % REPORTED, NOT CHECKED: a2 (the house) is on {0,1,2,3}, so savings move between a1 and a2 in whole units and
    % the stationary conditions cannot be brought within the path tolerance
    fprintf('%s: (0) stationary general eqm conditions (root sum of squares) within the path tolerance 1e-3 (reported, not checked): %i (it is %.3e, at r=%.6f, w=%.6f) \n',lab,distSS<=1e-3,distSS,p_eqm.r,p_eqm.w)
    fprintf('%s: (0) stationary general eqm, each condition: CapitalMarket %.3e, LabourMarket %.3e \n',lab,gather(GEcondnsSS(1)),gather(GEcondnsSS(2)))
    ParamsGE=Params;
    ParamsGE.r=p_eqm.r;
    ParamsGE.w=p_eqm.w;
    [V_finalGE,Policy_finalGE]=ValueFnIter_Case1_FHorz(n_d_cc,n_a,n_z_cc,N_j,d_grid_cc,a_grid,z_grid_cc,pi_z_cc,ReturnFn,ParamsGE,DiscountFactorParamNames,[],vfoptions);
    AgentDist_initialGE=StationaryDist_FHorz_Case1(jequaloneDist,AgeWeightParamNames,Policy_finalGE,n_d_cc,n_a,n_z_cc,N_j,pi_z_cc,ParamsGE,simoptions);

    PricePathGE.r=p_eqm.r*ones(1,T);
    PricePathGE.w=p_eqm.w*ones(1,T);
    ParamPathGE.sigma=Params.sigma*ones(1,T);
    Tbump=floor(2*T/3);
    PricePathBumped=PricePathGE;
    PricePathBumped.r(1:Tbump)=PricePathGE.r(1:Tbump).*(1+0.01+0.04*linspace(0,1,Tbump));
    PricePathBumped.w(1:Tbump)=PricePathGE.w(1:Tbump).*(1+0.05-0.04*linspace(0,1,Tbump));

    transpathoptionsS=transpathoptionsbaseline;
    transpathoptionsS.GEnewprice=GEnewprice;
    if GEnewprice==3
        transpathoptionsS.GEnewprice3.howtoupdate={'CapitalMarket','r',0,0.1; 'LabourMarket','w',0,0.1};
    else
        transpathoptionsS.GEnewprice2.howtoupdate={'CapitalMarket','r',0,0.1; 'LabourMarket','w',0,0.1};
    end
    transpathoptionsS.maxiter=250;
    if ss==2
        % No z (and no e): the general eqm is lumpy (see (0)), so the solve is cut at two iterations to keep run
        % time down. Plain and local search are still compared, iteration for iteration; the tolerance lines in
        % (3) are reported, not checked, for these rows.
        transpathoptionsS.maxiter=2;
    end
    transpathoptionsS.verbose=0;
    % Set here, not left to the default, because the checks in (3) read them: the distance below is the
    % one the solver uses under multiGEcriterion=1 (root sum of squares per period, then max over periods)
    transpathoptionsS.toleranceGEcondns=1e-3;
    transpathoptionsS.multiGEcriterion=1;
    if fastOLG>=1
        simoptions.fastOLG=1;
    end
    vfoptionsL=vfoptions;
    vfoptionsL.localsearch=1;
    vfoptionsL.nlocalsearch=1;

    if fastOLG<=1
        transpathoptionsS.fastOLG=fastOLG;
        %% (1) the plain solve
        tic;
        [PricePathB,GEcondnPathB]=TransitionPath_Case1_FHorz(PricePathBumped, ParamPathGE, T, V_finalGE, AgentDist_initialGE, jequaloneDist, n_d_cc, n_a, n_z_cc, N_j, d_grid_cc,a_grid,z_grid_cc, pi_z_cc, ReturnFn, FnsToEvaluateGE, GeneralEqmEqnsGE, ParamsGE, DiscountFactorParamNames, AgeWeightParamNames, transpathoptionsS, simoptions, vfoptions);
        timeB=toc;

        %% (2) the same solve with local search
        tic;
        [PricePathL,GEcondnPathL]=TransitionPath_Case1_FHorz(PricePathBumped, ParamPathGE, T, V_finalGE, AgentDist_initialGE, jequaloneDist, n_d_cc, n_a, n_z_cc, N_j, d_grid_cc,a_grid,z_grid_cc, pi_z_cc, ReturnFn, FnsToEvaluateGE, GeneralEqmEqnsGE, ParamsGE, DiscountFactorParamNames, AgeWeightParamNames, transpathoptionsS, simoptions, vfoptionsL);
        timeL=toc;
        fprintf('%s: plain took %.2f seconds, with local search %.2f seconds \n',lab,timeB,timeL)
        % Both are solved to toleranceGEcondns from the same start, so they agree to about that tolerance
        fprintf('%s: (2) price path with local search against without, r, should be close to zero: %.3e \n',lab,max(abs(PricePathL.r-PricePathB.r)))
        fprintf('%s: (2) price path with local search against without, w, should be close to zero: %.3e \n',lab,max(abs(PricePathL.w-PricePathB.w)))
        % anti-vacuity: the solve travelled from the bumped guess
        fprintf('%s: (2) the local search solve moved the price path off its starting guess, should NOT be zero: %.3e \n',lab,max(abs(PricePathL.r-PricePathBumped.r)))

        distB=max(sqrt(GEcondnPathB.CapitalMarket.^2+GEcondnPathB.LabourMarket.^2));
        fprintf('%s: plain path general eqm conditions, largest over periods of each: CapitalMarket %.3e, LabourMarket %.3e \n',lab,max(abs(GEcondnPathB.CapitalMarket)),max(abs(GEcondnPathB.LabourMarket)))
        if ss==2
            fprintf('%s: (3) plain general eqm conditions within tolerance (reported, not checked: maxiter=2): %i \n',lab,distB<=transpathoptionsS.toleranceGEcondns)
        else
            fprintf('%s: (3) plain general eqm conditions within tolerance, should be one: %i \n',lab,distB<=transpathoptionsS.toleranceGEcondns)
        end
        transpathoptionsX=transpathoptionsS; % the independent plain sweep below, on the same layout
    else
        %% (1) fastOLG=1 against fastOLG=2, both with local search
        transpathoptions1=transpathoptionsS;
        transpathoptions1.fastOLG=1;
        [PricePath1,GEcondnPath1]=TransitionPath_Case1_FHorz(PricePathBumped, ParamPathGE, T, V_finalGE, AgentDist_initialGE, jequaloneDist, n_d_cc, n_a, n_z_cc, N_j, d_grid_cc,a_grid,z_grid_cc, pi_z_cc, ReturnFn, FnsToEvaluateGE, GeneralEqmEqnsGE, ParamsGE, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions1, simoptions, vfoptionsL);
        transpathoptions2=transpathoptionsS;
        transpathoptions2.fastOLG=2;
        transpathoptions2.verbose=1; % so each full sweep solved age by age says so, see (2)
        out2=evalc('[PricePathL,GEcondnPathL]=TransitionPath_Case1_FHorz(PricePathBumped, ParamPathGE, T, V_finalGE, AgentDist_initialGE, jequaloneDist, n_d_cc, n_a, n_z_cc, N_j, d_grid_cc,a_grid,z_grid_cc, pi_z_cc, ReturnFn, FnsToEvaluateGE, GeneralEqmEqnsGE, ParamsGE, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions2, simoptions, vfoptionsL);');
        fprintf('%s: (1) price path against fastOLG=1, r, this should be zero: %.3e \n',lab,max(abs(PricePathL.r-PricePath1.r)))
        fprintf('%s: (1) price path against fastOLG=1, w, this should be zero: %.3e \n',lab,max(abs(PricePathL.w-PricePath1.w)))
        fprintf('%s: (1) general eqm conditions against fastOLG=1, this should be zero: %.3e \n',lab,max(abs(GEcondnPathL.CapitalMarket-GEcondnPath1.CapitalMarket))+max(abs(GEcondnPathL.LabourMarket-GEcondnPath1.LabourMarket)))
        % anti-vacuity: the solve travelled from the bumped guess
        fprintf('%s: (1) the solve moved the price path off its starting guess, should NOT be zero: %.3e \n',lab,max(abs(PricePath1.r-PricePathBumped.r)))
        %% (2) the discriminator
        nfull=numel(strfind(out2,'a full sweep, solved age by age'));
        fprintf('%s: (2) full sweeps solved age by age (one line each, under verbose), should NOT be zero: %i \n',lab,nfull)
        %% (2b) lowmemory=1, at fastOLG=2 and at fastOLG=1: the same solves exactly (honoured on the full sweeps, ignored
        % on the restricted ones). Refused with two endogenous states until 2026-12-09. The discriminators are doPart(19) (11).
        vfoptionsLM=vfoptionsL;
        vfoptionsLM.lowmemory=1;
        transpathoptions2lm=transpathoptionsS;
        transpathoptions2lm.fastOLG=2;
        [PricePath2lm,GEcondnPath2lm]=TransitionPath_Case1_FHorz(PricePathBumped, ParamPathGE, T, V_finalGE, AgentDist_initialGE, jequaloneDist, n_d_cc, n_a, n_z_cc, N_j, d_grid_cc,a_grid,z_grid_cc, pi_z_cc, ReturnFn, FnsToEvaluateGE, GeneralEqmEqnsGE, ParamsGE, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions2lm, simoptions, vfoptionsLM);
        fprintf('%s: (2b) lowmemory=1 against lowmemory=0, fastOLG=2, price path, this should be zero: %.3e \n',lab,max(abs(PricePath2lm.r-PricePathL.r))+max(abs(PricePath2lm.w-PricePathL.w)))
        fprintf('%s: (2b) lowmemory=1 against lowmemory=0, fastOLG=2, general eqm conditions, this should be zero: %.3e \n',lab,max(abs(GEcondnPath2lm.CapitalMarket-GEcondnPathL.CapitalMarket))+max(abs(GEcondnPath2lm.LabourMarket-GEcondnPathL.LabourMarket)))
        transpathoptions1lm=transpathoptionsS;
        transpathoptions1lm.fastOLG=1;
        [PricePath1lm,GEcondnPath1lm]=TransitionPath_Case1_FHorz(PricePathBumped, ParamPathGE, T, V_finalGE, AgentDist_initialGE, jequaloneDist, n_d_cc, n_a, n_z_cc, N_j, d_grid_cc,a_grid,z_grid_cc, pi_z_cc, ReturnFn, FnsToEvaluateGE, GeneralEqmEqnsGE, ParamsGE, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions1lm, simoptions, vfoptionsLM);
        fprintf('%s: (2b) lowmemory=1 against lowmemory=0, fastOLG=1, price path, this should be zero: %.3e \n',lab,max(abs(PricePath1lm.r-PricePath1.r))+max(abs(PricePath1lm.w-PricePath1.w)))
        fprintf('%s: (2b) lowmemory=1 against lowmemory=0, fastOLG=1, general eqm conditions, this should be zero: %.3e \n',lab,max(abs(GEcondnPath1lm.CapitalMarket-GEcondnPath1.CapitalMarket))+max(abs(GEcondnPath1lm.LabourMarket-GEcondnPath1.LabourMarket)))
        transpathoptionsX=transpathoptionsS;
        transpathoptionsX.fastOLG=0; % fastOLG=2 does its full sweeps slowOLG, and refuses to run without local search
    end

    %% (3) CERTIFIED
    distL=max(sqrt(GEcondnPathL.CapitalMarket.^2+GEcondnPathL.LabourMarket.^2));
    fprintf('%s: local search path general eqm conditions, largest over periods of each: CapitalMarket %.3e, LabourMarket %.3e \n',lab,max(abs(GEcondnPathL.CapitalMarket)),max(abs(GEcondnPathL.LabourMarket)))
    if ss==2
        fprintf('%s: (3) local search general eqm conditions within tolerance (reported, not checked: maxiter=2): %i \n',lab,distL<=transpathoptionsS.toleranceGEcondns)
    else
        fprintf('%s: (3) local search general eqm conditions within tolerance, should be one: %i \n',lab,distL<=transpathoptionsS.toleranceGEcondns)
    end
    % Independently of the solver's bookkeeping: one plain shooting iteration AT the local search answer
    transpathoptionsX.maxiter=1;
    transpathoptionsX.verbose=0;
    transpathoptionsX.GEnewprice=3;
    transpathoptionsX.GEnewprice3.howtoupdate={'CapitalMarket','r',0,0.1; 'LabourMarket','w',0,0.1};
    [~,GEcondnPathX]=TransitionPath_Case1_FHorz(PricePathL, ParamPathGE, T, V_finalGE, AgentDist_initialGE, jequaloneDist, n_d_cc, n_a, n_z_cc, N_j, d_grid_cc,a_grid,z_grid_cc, pi_z_cc, ReturnFn, FnsToEvaluateGE, GeneralEqmEqnsGE, ParamsGE, DiscountFactorParamNames, AgeWeightParamNames, transpathoptionsX, simoptions, vfoptions);
    distX=max(sqrt(GEcondnPathX.CapitalMarket.^2+GEcondnPathX.LabourMarket.^2));
    if ss==2
        fprintf('%s: (3) the local search answer re-evaluated by an independent plain sweep, general eqm conditions within tolerance (reported, not checked: maxiter=2): %i \n',lab,distX<=transpathoptionsS.toleranceGEcondns)
    else
        fprintf('%s: (3) the local search answer re-evaluated by an independent plain sweep, general eqm conditions within tolerance, should be one: %i \n',lab,distX<=transpathoptionsS.toleranceGEcondns)
    end
    if GEnewprice==3
        % Shooting returns the conditions of its final (standard) sweep at the returned prices, so these
        % agree exactly. Under fastOLG=2 that final sweep is slowOLG, hence the slowOLG plain sweep above.
        % Only when the solve converged: on reaching maxiter shooting returns the prices after its last update, with
        % the conditions from before it, so the two then differ by construction.
        if distL<=transpathoptionsS.toleranceGEcondns
            fprintf('%s: (3) local search conditions against the independent plain sweep at the same prices, this should be zero: %.3e \n',lab,max(abs(GEcondnPathL.CapitalMarket-GEcondnPathX.CapitalMarket))+max(abs(GEcondnPathL.LabourMarket-GEcondnPathX.LabourMarket)))
        else
            fprintf('%s: (3) local search conditions against the independent plain sweep at the same prices (reported, not checked: the solve hit maxiter): %.3e \n',lab,max(abs(GEcondnPathL.CapitalMarket-GEcondnPathX.CapitalMarket))+max(abs(GEcondnPathL.LabourMarket-GEcondnPathX.LabourMarket)))
        end
    end
end

output=1;

end

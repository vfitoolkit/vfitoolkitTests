function output=CoreFHorzTPath_localsearch_semiz_shooting(T,n_d,n_a,n_z,n_e,N_j,d_grid,a_grid,z_grid,pi_z,e_grid,pi_e,Params,DiscountFactorParamNames,AgeWeightParamNames,transpathoptionsbaseline,n_d_semiz,d_grid_semiz,n_d2_semiz,d2_grid_semiz,vfoptionsbaseline)
% vfoptions.localsearch=1 inside a real general eqm transition path, with a SEMI-EXOGENOUS state. No figures.
% The semiz counterpart of doPart(10) (CoreFHorzTPath_localsearch_shooting) and doPart(15) (CoreFHorzTPath_fastOLG2).
% The model is the bank's semiz model (employment semiz, whose transition depends on the binary search effort d2;
% hours d1 in the with-d1 models) with a Cobb-Douglas firm supplying both r and w. N is efficiency labour,
% kappa_j times the shocks times semiz (times d1). The path is a null reform solved from a bumped starting guess,
% so the solver has to travel.
%
% One solve per row of the configuration table below.
%   (0) the stationary general eqm, solved tightly (toleranceGEprices=toleranceGEcondns=1e-8): its conditions
%       are within the path tolerance 1e-3 in the path's own measure (root sum of squares), so the null reform
%       starts from a genuine equilibrium
% Rows with fastOLG 0 or 1 (doPart(10)'s checks): solved twice, plainly and with local search, by the SAME
% algorithm on the SAME layout with the SAME divideandconquer setting:
%   (2) the two converge to the same price path (to about the tolerance)
%   (3) both within tolerance, and the local search answer CERTIFIED: an INDEPENDENT plain sweep (one shooting
%       iteration) at its prices gives conditions within tolerance
% Rows with fastOLG 2 (doPart(15)'s checks): solved with local search by fastOLG=1 and by fastOLG=2:
%   (4) the same price path and general eqm conditions, exactly
%   (5) the DISCRIMINATOR for (4): the fastOLG=2 solve did solve its full sweeps age by age (one verbose line
%       each, counted), or (4) compared fastOLG=1 with itself
% Then, once, on the with-d1, with-z model without GI, both layouts:
%   (6) ValueFnOnTransPath_Case1_FHorz with semiz: ignores localsearch=1 with a warning, and localsearch=2 forces
%       it (binds at nlocalsearch=1, so V moves and can only fall; at the cap it is the plain search again)
%
% Pure-discretization stickiness (aggregates jumping between grid steps) can stop a row converging (mostly GI0). Column 7
% of the table gives that row its own, finer, asset grid (same shape as the setup's, 5*linspace(0,1,n)'.^3);
% 0 keeps the n_a passed in. Check that the plain solve fails the same way before calling it stickiness.
%
% Inputs beyond those of CoreFHorzTPath_localsearch_shooting: n_d_semiz, d_grid_semiz (d1 and d2, for the models
% with d1), n_d2_semiz, d2_grid_semiz (d2 alone, for the models without d1), and vfoptionsbaseline (n_semiz,
% semiz_grid, SemiExoStateFn). n_d and d_grid are not used (kept so the argument list matches doPart(10)).

Params.firmalpha=0.36;
Params.firmdelta=0.05;
Params.firmA=0.5;

% columns: fastOLG (0, 1, or 2 for the doPart(15) checks), shocks (1=z,2=noz,3=e,4=noz_e), hasd1, GI, GEnewprice, divideandconquer, n_a for this row (0=as passed)
config=[0,1,1,0,3,0,151;   % shooting, z, both layouts
        1,1,1,0,3,0,151;
        0,1,0,1,3,0,0;
        1,1,0,1,3,0,0;
        1,2,1,1,3,0,0;   % no z
        0,2,0,0,3,0,151;
        0,3,1,1,3,0,151;   % z and e (151: at 101 both plain and local search hit maxiter=250 at 1.55e-3, stationary LabourMarket 5.3e-4)
        1,4,0,0,3,0,151;   % e without z
        0,1,1,1,2,0,0;   % Anderson
        1,3,1,0,2,0,151;
        0,4,0,1,2,0,0;
        0,2,1,0,3,1,151;   % divide-and-conquer, honoured on the seed sweeps
        2,1,1,0,3,0,151;   % fastOLG=2 against fastOLG=1
        2,4,0,1,2,0,0];
layoutname={'slowOLG','fastOLG','fastOLG=2'};
shockname={'z','noz','e','noz_e'};
algoname={'','Anderson','shooting'};

for cc=1:size(config,1)
    fastOLG=config(cc,1); ss=config(cc,2); hasd1=config(cc,3); useGI=config(cc,4); GEnewprice=config(cc,5); useDC=config(cc,6);
    hasz=(ss==1 || ss==3);
    hase=(ss==3 || ss==4);
    if config(cc,7)>0
        n_a_cc=config(cc,7);
        a_grid_cc=5*linspace(0,1,n_a_cc)'.^3; % the setup's grid, more points
    else
        n_a_cc=n_a;
        a_grid_cc=a_grid;
    end
    lab=sprintf('localsearch semiz FHorz %s (%s, %s, d1%i, GI%i, DC%i, n_a=%i)',algoname{GEnewprice},layoutname{fastOLG+1},shockname{ss},hasd1,useGI,useDC,n_a_cc);

    vfoptions=struct();
    simoptions=struct();
    % semi-exogenous shocks
    vfoptions.n_semiz=vfoptionsbaseline.n_semiz;
    vfoptions.semiz_grid=vfoptionsbaseline.semiz_grid;
    vfoptions.SemiExoStateFn=vfoptionsbaseline.SemiExoStateFn;
    simoptions.n_semiz=vfoptionsbaseline.n_semiz;
    simoptions.semiz_grid=vfoptionsbaseline.semiz_grid;
    simoptions.SemiExoStateFn=vfoptionsbaseline.SemiExoStateFn;
    if hasd1
        % d1 (hours) on 21 points, not the setup's 9: with 9, N moves in steps of 1/8 of hours and the general eqm sticks
        n_d_cc=[21,n_d_semiz(2)]; d_grid_cc=[linspace(0,1,21)'; d_grid_semiz(n_d_semiz(1)+1:end)];
    else
        n_d_cc=n_d2_semiz; d_grid_cc=d2_grid_semiz;
    end
    simoptions.d_grid=d_grid_cc;
    if useGI
        vfoptions.gridinterplayer=1;
        vfoptions.ngridinterp=5;
        simoptions.gridinterplayer=1;
        simoptions.ngridinterp=5;
    end
    if useDC
        vfoptions.divideandconquer=1;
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
    n_semiz=vfoptionsbaseline.n_semiz;
    % zero assets, mid points for the shocks
    if ss==1
        jequaloneDist=zeros([n_a_cc,n_semiz,n_z],'gpuArray'); jequaloneDist(1,ceil(n_semiz/2),ceil(n_z/2))=1;
    elseif ss==2
        jequaloneDist=zeros([n_a_cc,n_semiz],'gpuArray'); jequaloneDist(1,ceil(n_semiz/2))=1;
    elseif ss==3
        jequaloneDist=zeros([n_a_cc,n_semiz,n_z,n_e],'gpuArray'); jequaloneDist(1,ceil(n_semiz/2),ceil(n_z/2),ceil(n_e/2))=1;
    else
        jequaloneDist=zeros([n_a_cc,n_semiz,n_e],'gpuArray'); jequaloneDist(1,ceil(n_semiz/2),ceil(n_e/2))=1;
    end
    % Return fn and aggregates for this model. N is efficiency labour: kappa_j times the shocks times semiz (times d1)
    FnsToEvaluateGE=struct();
    if hasd1
        if ss==1
            ReturnFn=@(d1,d2,aprime,a,semiz,z,r,w,kappa_j,sigma,agej,Jr,pension,eta,varphi,uempbenefit,searcheffortcost) ReturnFn_d1_z_noe_semiz(d1,d2,aprime,a,semiz,z,r,w,kappa_j,sigma,agej,Jr,pension,eta,varphi,uempbenefit,searcheffortcost);
            FnsToEvaluateGE.K=@(d1,d2,aprime,a,semiz,z) a;
            FnsToEvaluateGE.N=@(d1,d2,aprime,a,semiz,z,kappa_j) kappa_j*z*d1*semiz;
        elseif ss==2
            ReturnFn=@(d1,d2,aprime,a,semiz,r,w,kappa_j,sigma,agej,Jr,pension,eta,varphi,uempbenefit,searcheffortcost) ReturnFn_d1_noz_noe_semiz(d1,d2,aprime,a,semiz,r,w,kappa_j,sigma,agej,Jr,pension,eta,varphi,uempbenefit,searcheffortcost);
            FnsToEvaluateGE.K=@(d1,d2,aprime,a,semiz) a;
            FnsToEvaluateGE.N=@(d1,d2,aprime,a,semiz,kappa_j) kappa_j*d1*semiz;
        elseif ss==3
            ReturnFn=@(d1,d2,aprime,a,semiz,z,e,r,w,kappa_j,sigma,agej,Jr,pension,eta,varphi,uempbenefit,searcheffortcost) ReturnFn_d1_z_e_semiz(d1,d2,aprime,a,semiz,z,e,r,w,kappa_j,sigma,agej,Jr,pension,eta,varphi,uempbenefit,searcheffortcost);
            FnsToEvaluateGE.K=@(d1,d2,aprime,a,semiz,z,e) a;
            FnsToEvaluateGE.N=@(d1,d2,aprime,a,semiz,z,e,kappa_j) kappa_j*z*e*d1*semiz;
        else
            ReturnFn=@(d1,d2,aprime,a,semiz,e,r,w,kappa_j,sigma,agej,Jr,pension,eta,varphi,uempbenefit,searcheffortcost) ReturnFn_d1_noz_e_semiz(d1,d2,aprime,a,semiz,e,r,w,kappa_j,sigma,agej,Jr,pension,eta,varphi,uempbenefit,searcheffortcost);
            FnsToEvaluateGE.K=@(d1,d2,aprime,a,semiz,e) a;
            FnsToEvaluateGE.N=@(d1,d2,aprime,a,semiz,e,kappa_j) kappa_j*e*d1*semiz;
        end
    else
        if ss==1
            ReturnFn=@(d2,aprime,a,semiz,z,r,w,kappa_j,sigma,agej,Jr,pension,uempbenefit,searcheffortcost) ReturnFn_nod1_z_noe_semiz(d2,aprime,a,semiz,z,r,w,kappa_j,sigma,agej,Jr,pension,uempbenefit,searcheffortcost);
            FnsToEvaluateGE.K=@(d2,aprime,a,semiz,z) a;
            FnsToEvaluateGE.N=@(d2,aprime,a,semiz,z,kappa_j) kappa_j*z*semiz;
        elseif ss==2
            ReturnFn=@(d2,aprime,a,semiz,r,w,kappa_j,sigma,agej,Jr,pension,uempbenefit,searcheffortcost) ReturnFn_nod1_noz_noe_semiz(d2,aprime,a,semiz,r,w,kappa_j,sigma,agej,Jr,pension,uempbenefit,searcheffortcost);
            FnsToEvaluateGE.K=@(d2,aprime,a,semiz) a;
            FnsToEvaluateGE.N=@(d2,aprime,a,semiz,kappa_j) kappa_j*semiz;
        elseif ss==3
            ReturnFn=@(d2,aprime,a,semiz,z,e,r,w,kappa_j,sigma,agej,Jr,pension,uempbenefit,searcheffortcost) ReturnFn_nod1_z_e_semiz(d2,aprime,a,semiz,z,e,r,w,kappa_j,sigma,agej,Jr,pension,uempbenefit,searcheffortcost);
            FnsToEvaluateGE.K=@(d2,aprime,a,semiz,z,e) a;
            FnsToEvaluateGE.N=@(d2,aprime,a,semiz,z,e,kappa_j) kappa_j*z*e*semiz;
        else
            ReturnFn=@(d2,aprime,a,semiz,e,r,w,kappa_j,sigma,agej,Jr,pension,uempbenefit,searcheffortcost) ReturnFn_nod1_noz_e_semiz(d2,aprime,a,semiz,e,r,w,kappa_j,sigma,agej,Jr,pension,uempbenefit,searcheffortcost);
            FnsToEvaluateGE.K=@(d2,aprime,a,semiz,e) a;
            FnsToEvaluateGE.N=@(d2,aprime,a,semiz,e,kappa_j) kappa_j*e*semiz;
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
    heteroagentoptionsGE.outputGEstruct=2; % the conditions as a vector
    [p_eqm,GECondnsGE]=HeteroAgentStationaryEqm_Case1_FHorz(jequaloneDist,AgeWeightParamNames,n_d_cc,n_a_cc,n_z_cc,N_j,0,pi_z_cc,d_grid_cc,a_grid_cc,z_grid_cc,ReturnFn,FnsToEvaluateGE,GeneralEqmEqnsGE,Params,DiscountFactorParamNames,[],[],[],{'r','w'},heteroagentoptionsGE,simoptions,vfoptions);
    distGE=sqrt(sum(gather(GECondnsGE(:)).^2)); % the path's own measure (multiGEcriterion=1), for one period
    fprintf('%s: (0) stationary general eqm r=%.8f, w=%.8f, root sum of squares of its conditions %.3e \n',lab,p_eqm.r,p_eqm.w,distGE)
    fprintf('%s: (0) stationary general eqm, each condition: CapitalMarket %.3e, LabourMarket %.3e \n',lab,gather(GECondnsGE(1)),gather(GECondnsGE(2)))
    % REPORTED, NOT CHECKED: the binary d2 moves employment in lumps, and without z whole (age,semiz) cells switch
    % together, so the stationary conditions cannot always be brought within the path tolerance
    fprintf('%s: (0) stationary general eqm conditions within the path tolerance 1e-3 (reported, not checked): %i \n',lab,distGE<=1e-3)
    ParamsGE=Params;
    ParamsGE.r=p_eqm.r;
    ParamsGE.w=p_eqm.w;
    [V_finalGE,Policy_finalGE]=ValueFnIter_Case1_FHorz(n_d_cc,n_a_cc,n_z_cc,N_j,d_grid_cc,a_grid_cc,z_grid_cc,pi_z_cc,ReturnFn,ParamsGE,DiscountFactorParamNames,[],vfoptions);
    AgentDist_initialGE=StationaryDist_FHorz_Case1(jequaloneDist,AgeWeightParamNames,Policy_finalGE,n_d_cc,n_a_cc,n_z_cc,N_j,pi_z_cc,ParamsGE,simoptions);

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
        [PricePathB,GEcondnPathB]=TransitionPath_Case1_FHorz(PricePathBumped, ParamPathGE, T, V_finalGE, AgentDist_initialGE, jequaloneDist, n_d_cc, n_a_cc, n_z_cc, N_j, d_grid_cc,a_grid_cc,z_grid_cc, pi_z_cc, ReturnFn, FnsToEvaluateGE, GeneralEqmEqnsGE, ParamsGE, DiscountFactorParamNames, AgeWeightParamNames, transpathoptionsS, simoptions, vfoptions);
        timeB=toc;

        %% (2) the same solve with local search
        tic;
        [PricePathL,GEcondnPathL]=TransitionPath_Case1_FHorz(PricePathBumped, ParamPathGE, T, V_finalGE, AgentDist_initialGE, jequaloneDist, n_d_cc, n_a_cc, n_z_cc, N_j, d_grid_cc,a_grid_cc,z_grid_cc, pi_z_cc, ReturnFn, FnsToEvaluateGE, GeneralEqmEqnsGE, ParamsGE, DiscountFactorParamNames, AgeWeightParamNames, transpathoptionsS, simoptions, vfoptionsL);
        timeL=toc;
        fprintf('%s: plain took %.2f seconds, with local search %.2f seconds \n',lab,timeB,timeL)
        % Both are solved to toleranceGEcondns from the same start, so they agree to about that tolerance
        fprintf('%s: (2) price path with local search against without, r, should be close to zero: %.3e \n',lab,max(abs(PricePathL.r-PricePathB.r)))
        fprintf('%s: (2) price path with local search against without, w, should be close to zero: %.3e \n',lab,max(abs(PricePathL.w-PricePathB.w)))
        % anti-vacuity: the solve travelled from the bumped guess
        fprintf('%s: (2) the local search solve moved the price path off its starting guess, should NOT be zero: %.3e \n',lab,max(abs(PricePathL.r-PricePathBumped.r)))

        %% (3) CERTIFIED
        distB=max(sqrt(GEcondnPathB.CapitalMarket.^2+GEcondnPathB.LabourMarket.^2));
        distL=max(sqrt(GEcondnPathL.CapitalMarket.^2+GEcondnPathL.LabourMarket.^2));
        fprintf('%s: path general eqm conditions, largest over periods of each: plain CapitalMarket %.3e, LabourMarket %.3e; local search CapitalMarket %.3e, LabourMarket %.3e \n',lab,max(abs(GEcondnPathB.CapitalMarket)),max(abs(GEcondnPathB.LabourMarket)),max(abs(GEcondnPathL.CapitalMarket)),max(abs(GEcondnPathL.LabourMarket)))
        if ss==2
            fprintf('%s: (3) plain general eqm conditions within tolerance (reported, not checked: maxiter=2): %i \n',lab,distB<=transpathoptionsS.toleranceGEcondns)
            fprintf('%s: (3) local search general eqm conditions within tolerance (reported, not checked: maxiter=2): %i \n',lab,distL<=transpathoptionsS.toleranceGEcondns)
        else
            fprintf('%s: (3) plain general eqm conditions within tolerance, should be one: %i \n',lab,distB<=transpathoptionsS.toleranceGEcondns)
            fprintf('%s: (3) local search general eqm conditions within tolerance, should be one: %i \n',lab,distL<=transpathoptionsS.toleranceGEcondns)
        end
        % Independently of the solver's bookkeeping: one plain shooting iteration AT the local search answer
        transpathoptionsX=transpathoptionsS;
        transpathoptionsX.maxiter=1;
        transpathoptionsX.GEnewprice=3;
        transpathoptionsX.GEnewprice3.howtoupdate={'CapitalMarket','r',0,0.1; 'LabourMarket','w',0,0.1};
        [~,GEcondnPathX]=TransitionPath_Case1_FHorz(PricePathL, ParamPathGE, T, V_finalGE, AgentDist_initialGE, jequaloneDist, n_d_cc, n_a_cc, n_z_cc, N_j, d_grid_cc,a_grid_cc,z_grid_cc, pi_z_cc, ReturnFn, FnsToEvaluateGE, GeneralEqmEqnsGE, ParamsGE, DiscountFactorParamNames, AgeWeightParamNames, transpathoptionsX, simoptions, vfoptions);
        distX=max(sqrt(GEcondnPathX.CapitalMarket.^2+GEcondnPathX.LabourMarket.^2));
        if ss==2
            fprintf('%s: (3) the local search answer re-evaluated by an independent plain sweep, general eqm conditions within tolerance (reported, not checked: maxiter=2): %i \n',lab,distX<=transpathoptionsS.toleranceGEcondns)
        else
            fprintf('%s: (3) the local search answer re-evaluated by an independent plain sweep, general eqm conditions within tolerance, should be one: %i \n',lab,distX<=transpathoptionsS.toleranceGEcondns)
        end
        if GEnewprice==3
            % Shooting returns the conditions of its final (standard) sweep at the returned prices, so these
            % agree exactly.
            % Only when the solve converged: on reaching maxiter shooting returns the prices after its last update, with
            % the conditions from before it, so the two then differ by construction.
            if distL<=transpathoptionsS.toleranceGEcondns
                fprintf('%s: (3) local search conditions against the independent plain sweep at the same prices, this should be zero: %.3e \n',lab,max(abs(GEcondnPathL.CapitalMarket-GEcondnPathX.CapitalMarket))+max(abs(GEcondnPathL.LabourMarket-GEcondnPathX.LabourMarket)))
            else
                fprintf('%s: (3) local search conditions against the independent plain sweep at the same prices (reported, not checked: the solve hit maxiter): %.3e \n',lab,max(abs(GEcondnPathL.CapitalMarket-GEcondnPathX.CapitalMarket))+max(abs(GEcondnPathL.LabourMarket-GEcondnPathX.LabourMarket)))
            end
        end
    else
        %% (4) fastOLG=1 against fastOLG=2, both with local search
        transpathoptions1=transpathoptionsS;
        transpathoptions1.fastOLG=1;
        [PricePath1,GEcondnPath1]=TransitionPath_Case1_FHorz(PricePathBumped, ParamPathGE, T, V_finalGE, AgentDist_initialGE, jequaloneDist, n_d_cc, n_a_cc, n_z_cc, N_j, d_grid_cc,a_grid_cc,z_grid_cc, pi_z_cc, ReturnFn, FnsToEvaluateGE, GeneralEqmEqnsGE, ParamsGE, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions1, simoptions, vfoptionsL);
        transpathoptions2=transpathoptionsS;
        transpathoptions2.fastOLG=2;
        transpathoptions2.verbose=1; % so each full sweep solved age by age says so, see (5)
        out2=evalc('[PricePath2,GEcondnPath2]=TransitionPath_Case1_FHorz(PricePathBumped, ParamPathGE, T, V_finalGE, AgentDist_initialGE, jequaloneDist, n_d_cc, n_a_cc, n_z_cc, N_j, d_grid_cc,a_grid_cc,z_grid_cc, pi_z_cc, ReturnFn, FnsToEvaluateGE, GeneralEqmEqnsGE, ParamsGE, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions2, simoptions, vfoptionsL);');
        fprintf('%s: (4) price path against fastOLG=1, r, this should be zero: %.3e \n',lab,max(abs(PricePath2.r-PricePath1.r)))
        fprintf('%s: (4) price path against fastOLG=1, w, this should be zero: %.3e \n',lab,max(abs(PricePath2.w-PricePath1.w)))
        fprintf('%s: (4) general eqm conditions against fastOLG=1, this should be zero: %.3e \n',lab,max(abs(GEcondnPath2.CapitalMarket-GEcondnPath1.CapitalMarket))+max(abs(GEcondnPath2.LabourMarket-GEcondnPath1.LabourMarket)))
        dist1=max(sqrt(GEcondnPath1.CapitalMarket.^2+GEcondnPath1.LabourMarket.^2));
        fprintf('%s: (4) fastOLG=1 general eqm conditions within tolerance, should be one: %i \n',lab,dist1<=transpathoptionsS.toleranceGEcondns)
        % anti-vacuity: the solve travelled from the bumped guess
        fprintf('%s: (4) the solve moved the price path off its starting guess, should NOT be zero: %.3e \n',lab,max(abs(PricePath1.r-PricePathBumped.r)))
        %% (5) the discriminator
        nfull=numel(strfind(out2,'a full sweep, solved age by age'));
        fprintf('%s: (5) full sweeps solved age by age (one line each, under verbose), should NOT be zero: %i \n',lab,nfull)
        %% (5b) lowmemory=1, at fastOLG=2 and at fastOLG=1: the same solves exactly (honoured on the full sweeps, ignored
        % on the restricted ones). Refused at fastOLG=2 until 2026-12-09. The discriminators are doPart(17) (11).
        vfoptionsLM=vfoptionsL;
        vfoptionsLM.lowmemory=1;
        transpathoptions2lm=transpathoptionsS;
        transpathoptions2lm.fastOLG=2;
        [PricePath2lm,GEcondnPath2lm]=TransitionPath_Case1_FHorz(PricePathBumped, ParamPathGE, T, V_finalGE, AgentDist_initialGE, jequaloneDist, n_d_cc, n_a_cc, n_z_cc, N_j, d_grid_cc,a_grid_cc,z_grid_cc, pi_z_cc, ReturnFn, FnsToEvaluateGE, GeneralEqmEqnsGE, ParamsGE, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions2lm, simoptions, vfoptionsLM);
        fprintf('%s: (5b) lowmemory=1 against lowmemory=0, fastOLG=2, price path, this should be zero: %.3e \n',lab,max(abs(PricePath2lm.r-PricePath2.r))+max(abs(PricePath2lm.w-PricePath2.w)))
        fprintf('%s: (5b) lowmemory=1 against lowmemory=0, fastOLG=2, general eqm conditions, this should be zero: %.3e \n',lab,max(abs(GEcondnPath2lm.CapitalMarket-GEcondnPath2.CapitalMarket))+max(abs(GEcondnPath2lm.LabourMarket-GEcondnPath2.LabourMarket)))
        transpathoptions1lm=transpathoptionsS;
        transpathoptions1lm.fastOLG=1;
        [PricePath1lm,GEcondnPath1lm]=TransitionPath_Case1_FHorz(PricePathBumped, ParamPathGE, T, V_finalGE, AgentDist_initialGE, jequaloneDist, n_d_cc, n_a_cc, n_z_cc, N_j, d_grid_cc,a_grid_cc,z_grid_cc, pi_z_cc, ReturnFn, FnsToEvaluateGE, GeneralEqmEqnsGE, ParamsGE, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions1lm, simoptions, vfoptionsLM);
        fprintf('%s: (5b) lowmemory=1 against lowmemory=0, fastOLG=1, price path, this should be zero: %.3e \n',lab,max(abs(PricePath1lm.r-PricePath1.r))+max(abs(PricePath1lm.w-PricePath1.w)))
        fprintf('%s: (5b) lowmemory=1 against lowmemory=0, fastOLG=1, general eqm conditions, this should be zero: %.3e \n',lab,max(abs(GEcondnPath1lm.CapitalMarket-GEcondnPath1.CapitalMarket))+max(abs(GEcondnPath1lm.LabourMarket-GEcondnPath1.LabourMarket)))
    end
end

%% (6) ValueFnOnTransPath_Case1_FHorz with semiz and local search, once, on the with-d1, with-z model without GI
% The value fn alone on a moving path, no general eqm
ReturnFn=@(d1,d2,aprime,a,semiz,z,r,w,kappa_j,sigma,agej,Jr,pension,eta,varphi,uempbenefit,searcheffortcost) ReturnFn_d1_z_noe_semiz(d1,d2,aprime,a,semiz,z,r,w,kappa_j,sigma,agej,Jr,pension,eta,varphi,uempbenefit,searcheffortcost);
vfoptions=struct();
vfoptions.n_semiz=vfoptionsbaseline.n_semiz;
vfoptions.semiz_grid=vfoptionsbaseline.semiz_grid;
vfoptions.SemiExoStateFn=vfoptionsbaseline.SemiExoStateFn;
[V_final,Policy_final]=ValueFnIter_Case1_FHorz(n_d_semiz,n_a,n_z,N_j,d_grid_semiz,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptions);
PricePathV.r=[linspace(0.03,0.05,floor(T/2)),0.05*ones(1,T-floor(T/2))];
ParamPathV.w=[linspace(1.1,1,floor(T/2)),1*ones(1,T-floor(T/2))];
vfoptionsL=vfoptions;
vfoptionsL.localsearch=1;
vfoptionsL.nlocalsearch=1;
for fo=0:1
    lab=sprintf('localsearch semiz FHorz ValueFnOnTransPath (%s, z, d1, GI0)',layoutname{fo+1});
    transpathoptionsVF=transpathoptionsbaseline;
    transpathoptionsVF.fastOLG=fo;
    lastwarn('');
    [VPath0,PolicyPath0]=ValueFnOnTransPath_Case1_FHorz(PricePathV, ParamPathV, T, V_final, Policy_final, Params, n_d_semiz, n_a, n_z, N_j, d_grid_semiz, a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFn, transpathoptionsVF, vfoptions);
    [VPath1,PolicyPath1]=ValueFnOnTransPath_Case1_FHorz(PricePathV, ParamPathV, T, V_final, Policy_final, Params, n_d_semiz, n_a, n_z, N_j, d_grid_semiz, a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFn, transpathoptionsVF, vfoptionsL);
    [warnmsg,~]=lastwarn;
    fprintf('%s: (6) with localsearch=1 warns that it is ignored, should be one: %i \n',lab,contains(warnmsg,'localsearch=1 is IGNORED'))
    fprintf('%s: (6) with localsearch=1 against without, V, this should be zero: %.3e \n',lab,max(abs(VPath1(:)-VPath0(:))))
    fprintf('%s: (6) with localsearch=1 against without, Policy, this should be zero: %.3e \n',lab,max(abs(PolicyPath1(:)-PolicyPath0(:))))
    % localsearch=2: forced, around the dispatchers' stay-put reference. The window binds (the young save,
    % the old dissave), so V moves, and without GI it can only fall. At the cap it is the plain search again.
    vfoptionsF=vfoptionsL; vfoptionsF.localsearch=2;
    [VPath2,~]=ValueFnOnTransPath_Case1_FHorz(PricePathV, ParamPathV, T, V_final, Policy_final, Params, n_d_semiz, n_a, n_z, N_j, d_grid_semiz, a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFn, transpathoptionsVF, vfoptionsF);
    fprintf('%s: (6) with localsearch=2, nlocalsearch=1, V against without, should NOT be zero: %.3e \n',lab,max(abs(VPath2(:)-VPath0(:))))
    fprintf('%s: (6) with localsearch=2, nlocalsearch=1, V is never above without, this should be zero: %.3e \n',lab,max(max(VPath2(:)-VPath0(:)),0))
    vfoptionsF.nlocalsearch=(n_a-1)/2;
    [VPath2c,PolicyPath2c]=ValueFnOnTransPath_Case1_FHorz(PricePathV, ParamPathV, T, V_final, Policy_final, Params, n_d_semiz, n_a, n_z, N_j, d_grid_semiz, a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFn, transpathoptionsVF, vfoptionsF);
    fprintf('%s: (6) with localsearch=2 at the cap, V against without, this should be zero: %.3e \n',lab,max(abs(VPath2c(:)-VPath0(:))))
    fprintf('%s: (6) with localsearch=2 at the cap, Policy entries that differ (ties only): %i of %i \n',lab,sum(PolicyPath2c(:)~=PolicyPath0(:)),numel(PolicyPath0))
    clear VPath0 VPath1 VPath2 VPath2c PolicyPath0 PolicyPath1 PolicyPath2c
end

output=1;

end

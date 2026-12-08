function output=CoreFHorzTPathExpAsset_localsearch_shooting(T,n_d_withd1,n_d_withoutd1,n_a,n_z,n_e,N_j,d_grid_withd1,d_grid_withoutd1,a_grid,z_grid,pi_z,e_grid,pi_e,Params,DiscountFactorParamNames,AgeWeightParamNames,transpathoptionsbaseline,vfoptionsbaseline)
% vfoptions.localsearch=1 inside a real general eqm transition path, with an EXPERIENCE ASSET. No figures.
% The experience asset counterpart of CoreFHorzTPathTests doPart(17) (CoreFHorzTPath_localsearch_semiz_shooting).
% The model is the bank's experience asset model (a1 assets; a2 the experience asset, a2prime=phi1*(1-d2)+(1-phi2)*a2;
% earnings w*kappa_j*(d1)*d2*a2*(z)*(e), d1 hours in the with-d1 models), closed with a Cobb-Douglas firm
% supplying both r and w. CAPITAL IS a1 ALONE (a2 is human capital, it earns no interest); N is efficiency
% labour, kappa_j times d2*a2 times the shocks (times d1), so that w*N is earnings. The path is a null reform
% solved from a bumped starting guess, so the solver has to travel. Local search is over a1prime only,
% conditional on d=(d1,d2) (see doPart(3)).
%
% One solve per row of the configuration table below.
%   (0) the stationary general eqm, solved tightly (toleranceGEprices=toleranceGEcondns=1e-8): its conditions
%       are REPORTED in the path's own measure (root sum of squares) against the path tolerance 1e-3, not checked
% Rows with fastOLG 0 or 1: solved twice, plainly and with local search, by the SAME algorithm on the SAME layout:
%   (2) the two converge to the same price path (to about the tolerance)
%   (3) both within tolerance, and the local search answer CERTIFIED: an INDEPENDENT plain sweep (one shooting
%       iteration) at its prices gives conditions within tolerance; and, for shooting and only when the solve
%       converged, the same conditions exactly
% Rows with fastOLG 2: solved with local search by fastOLG=1 and by fastOLG=2:
%   (4) the same price path and general eqm conditions, exactly
%   (5) the DISCRIMINATOR for (4): the fastOLG=2 solve did solve its full sweeps age by age (one verbose line
%       each, counted), or (4) compared fastOLG=1 with itself
% Then, once, on the with-d1, with-z model without GI, both layouts:
%   (6) ValueFnOnTransPath_Case1_FHorz with an experience asset: ignores localsearch=1 with a warning, and
%       localsearch=2 forces it (binds at nlocalsearch=1, so V moves and can only fall; at the cap it is the plain
%       search again)
%
% Pure-discretization stickiness (aggregates jumping between grid steps) can stop a row converging (mostly GI0).
% Column 6 of the table gives that row its own, finer, a1 grid (same shape as the setup's, 5*linspace(0,1,n)'.^3);
% 0 keeps the n_a passed in. Check that the plain solve fails the same way before calling it stickiness. The
% deterministic row (no z, no e) uses GI for the same reason.
% Column 7 likewise gives a with-d1 row its own, finer, d1 grid (same shape as the setup's, linspace(0,1,n)');
% 0 keeps the n_d passed in. GI does not interpolate d, so when d1 is the coarse choice only this helps.
% Column 8 gives the row its own path maxiter; 0 keeps 250.
% History of the d1 shooting rows (with d1, z, GI0): on the setup's grids (n_a1=101, n_d1=7) they stalled at
% CapitalMarket 9.2e-3 after 250 iterations, plain and local search on the same path, and the stationary general
% eqm only reached 8.3e-4 (2026-12-03); with n_d1=21 they stalled at 7.8e-3 and the stationary eqm reached
% 2.5e-3, at three times the run time (2026-12-04), so d1 was not the coarse choice. Now n_a1=201 and n_d1=21
% together (run on the server; the fastOLG row uses n_d1=11, as 21 exceeded the GPU array size limit, 2026-12-05), with maxiter 100 to cap the run time. The stationary line (0) prints first: if its
% conditions are above 1e-3 the row will not converge either.

Params.firmalpha=0.36;
Params.firmdelta=0.05;
Params.firmA=0.5;

% columns: fastOLG (0, 1, or 2 for fastOLG=2 against fastOLG=1), shocks (1=z,2=noz,3=e,4=noz_e), hasd1, GI, GEnewprice, n_a1 for this row (0=as passed), n_d1 for this row (0=as passed), path maxiter for this row (0=250)
config=[0,1,1,0,3,201,21,100;  % shooting, z, with d1, both layouts (finer a1 and d1 grids: stuck on 101 x 7, see above)
        1,1,1,0,3,201,11,100;  % fastOLG: n_d1=11, as at 21 the return matrix for all ages and z at once is 63*201*201*13*15*5=2.48e9 elements, over the GPU array limit (2^31-1)
        0,1,0,1,3,0,0,0;       % GI
        1,3,0,0,3,0,0,0;       % z and e
        1,2,0,1,3,0,0,0;       % no z (deterministic, so GI)
        0,1,0,0,2,0,0,0;       % Anderson
        2,1,0,0,3,0,0,0];      % fastOLG=2 against fastOLG=1
layoutname={'slowOLG','fastOLG','fastOLG=2'};
shockname={'z','noz','e','noz_e'};
algoname={'','Anderson','shooting'};
n_a2=n_a(2);
a2_grid=a_grid(n_a(1)+1:end);

for cc=1:size(config,1)
    fastOLG=config(cc,1); ss=config(cc,2); hasd1=config(cc,3); useGI=config(cc,4); GEnewprice=config(cc,5);
    hasz=(ss==1 || ss==3);
    hase=(ss==3 || ss==4);
    if config(cc,6)>0
        n_a_cc=[config(cc,6),n_a2];
        a_grid_cc=[5*linspace(0,1,config(cc,6))'.^3; a2_grid]; % the setup's a1 grid, more points; the same a2 grid
    else
        n_a_cc=n_a;
        a_grid_cc=a_grid;
    end
    if hasd1
        if config(cc,7)>0
            n_d_cc=[config(cc,7),n_d_withd1(2)];
            d_grid_cc=[linspace(0,1,config(cc,7))'; d_grid_withd1(n_d_withd1(1)+1:end)]; % the setup's d1 grid, more points; the same d2 grid
        else
            n_d_cc=n_d_withd1; d_grid_cc=d_grid_withd1;
        end
        lab=sprintf('localsearch ExpAsset FHorz %s (%s, %s, d1%i, GI%i, n_a1=%i, n_d1=%i)',algoname{GEnewprice},layoutname{fastOLG+1},shockname{ss},hasd1,useGI,n_a_cc(1),n_d_cc(1));
    else
        lab=sprintf('localsearch ExpAsset FHorz %s (%s, %s, d1%i, GI%i, n_a1=%i)',algoname{GEnewprice},layoutname{fastOLG+1},shockname{ss},hasd1,useGI,n_a_cc(1));
        n_d_cc=n_d_withoutd1; d_grid_cc=d_grid_withoutd1;
    end
    vfoptions=struct();
    simoptions=struct();
    % the experience asset
    vfoptions.experienceasset=1;
    vfoptions.aprimeFn=vfoptionsbaseline.aprimeFn;
    simoptions.experienceasset=1;
    simoptions.aprimeFn=vfoptionsbaseline.aprimeFn;
    simoptions.d_grid=d_grid_cc;
    simoptions.a_grid=a_grid_cc;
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
    % zero assets (a1 and a2), mid points for the shocks
    if ss==1
        jequaloneDist=zeros([n_a_cc,n_z],'gpuArray'); jequaloneDist(1,1,ceil(n_z/2))=1;
    elseif ss==2
        jequaloneDist=zeros(n_a_cc,'gpuArray'); jequaloneDist(1,1)=1;
    elseif ss==3
        jequaloneDist=zeros([n_a_cc,n_z,n_e],'gpuArray'); jequaloneDist(1,1,ceil(n_z/2),ceil(n_e/2))=1;
    else
        jequaloneDist=zeros([n_a_cc,n_e],'gpuArray'); jequaloneDist(1,1,ceil(n_e/2))=1;
    end
    % Return fn and aggregates for this model. K is a1. N is efficiency labour: kappa_j*d2*a2 times the shocks (times d1)
    FnsToEvaluateGE=struct();
    if hasd1
        if ss==1
            ReturnFn=@(d1,d2,a1prime,a1,a2,z,r,w,kappa_j,sigma,varphi,eta,agej,Jr,pension) ReturnFn_d1_z_noe_nosemiz(d1,d2,a1prime,a1,a2,z,r,w,kappa_j,sigma,varphi,eta,agej,Jr,pension);
            FnsToEvaluateGE.K=@(d1,d2,a1prime,a1,a2,z) a1;
            FnsToEvaluateGE.N=@(d1,d2,a1prime,a1,a2,z,kappa_j) kappa_j*d1*d2*a2*z;
        elseif ss==2
            ReturnFn=@(d1,d2,a1prime,a1,a2,r,w,kappa_j,sigma,varphi,eta,agej,Jr,pension) ReturnFn_d1_noz_noe_nosemiz(d1,d2,a1prime,a1,a2,r,w,kappa_j,sigma,varphi,eta,agej,Jr,pension);
            FnsToEvaluateGE.K=@(d1,d2,a1prime,a1,a2) a1;
            FnsToEvaluateGE.N=@(d1,d2,a1prime,a1,a2,kappa_j) kappa_j*d1*d2*a2;
        elseif ss==3
            ReturnFn=@(d1,d2,a1prime,a1,a2,z,e,r,w,kappa_j,sigma,varphi,eta,agej,Jr,pension) ReturnFn_d1_z_e_nosemiz(d1,d2,a1prime,a1,a2,z,e,r,w,kappa_j,sigma,varphi,eta,agej,Jr,pension);
            FnsToEvaluateGE.K=@(d1,d2,a1prime,a1,a2,z,e) a1;
            FnsToEvaluateGE.N=@(d1,d2,a1prime,a1,a2,z,e,kappa_j) kappa_j*d1*d2*a2*z*e;
        else
            ReturnFn=@(d1,d2,a1prime,a1,a2,e,r,w,kappa_j,sigma,varphi,eta,agej,Jr,pension) ReturnFn_d1_noz_e_nosemiz(d1,d2,a1prime,a1,a2,e,r,w,kappa_j,sigma,varphi,eta,agej,Jr,pension);
            FnsToEvaluateGE.K=@(d1,d2,a1prime,a1,a2,e) a1;
            FnsToEvaluateGE.N=@(d1,d2,a1prime,a1,a2,e,kappa_j) kappa_j*d1*d2*a2*e;
        end
    else
        if ss==1
            ReturnFn=@(d2,a1prime,a1,a2,z,r,w,kappa_j,sigma,agej,Jr,pension) ReturnFn_nod1_z_noe_nosemiz(d2,a1prime,a1,a2,z,r,w,kappa_j,sigma,agej,Jr,pension);
            FnsToEvaluateGE.K=@(d2,a1prime,a1,a2,z) a1;
            FnsToEvaluateGE.N=@(d2,a1prime,a1,a2,z,kappa_j) kappa_j*d2*a2*z;
        elseif ss==2
            ReturnFn=@(d2,a1prime,a1,a2,r,w,kappa_j,sigma,agej,Jr,pension) ReturnFn_nod1_noz_noe_nosemiz(d2,a1prime,a1,a2,r,w,kappa_j,sigma,agej,Jr,pension);
            FnsToEvaluateGE.K=@(d2,a1prime,a1,a2) a1;
            FnsToEvaluateGE.N=@(d2,a1prime,a1,a2,kappa_j) kappa_j*d2*a2;
        elseif ss==3
            ReturnFn=@(d2,a1prime,a1,a2,z,e,r,w,kappa_j,sigma,agej,Jr,pension) ReturnFn_nod1_z_e_nosemiz(d2,a1prime,a1,a2,z,e,r,w,kappa_j,sigma,agej,Jr,pension);
            FnsToEvaluateGE.K=@(d2,a1prime,a1,a2,z,e) a1;
            FnsToEvaluateGE.N=@(d2,a1prime,a1,a2,z,e,kappa_j) kappa_j*d2*a2*z*e;
        else
            ReturnFn=@(d2,a1prime,a1,a2,e,r,w,kappa_j,sigma,agej,Jr,pension) ReturnFn_nod1_noz_e_nosemiz(d2,a1prime,a1,a2,e,r,w,kappa_j,sigma,agej,Jr,pension);
            FnsToEvaluateGE.K=@(d2,a1prime,a1,a2,e) a1;
            FnsToEvaluateGE.N=@(d2,a1prime,a1,a2,e,kappa_j) kappa_j*d2*a2*e;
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
    % The starting guess for the stationary solve: the setup has r=0.05, w=1, far from this model's equilibrium, and from
    % there the d1 rows stalled near r=0.095 with conditions about 0.3 (2026-12-06); the 201x21 ExpAsset row converged
    % to r=0.325, w=0.212, so the d1 rows start next to that
    ParamsStart=Params;
    if hasd1
        ParamsStart.r=0.33;
        ParamsStart.w=0.21;
    end
    [p_eqm,GECondnsGE]=HeteroAgentStationaryEqm_Case1_FHorz(jequaloneDist,AgeWeightParamNames,n_d_cc,n_a_cc,n_z_cc,N_j,0,pi_z_cc,d_grid_cc,a_grid_cc,z_grid_cc,ReturnFn,FnsToEvaluateGE,GeneralEqmEqnsGE,ParamsStart,DiscountFactorParamNames,[],[],[],{'r','w'},heteroagentoptionsGE,simoptions,vfoptions);
    distGE=sqrt(sum(gather(GECondnsGE(:)).^2)); % the path's own measure (multiGEcriterion=1), for one period
    fprintf('%s: (0) stationary general eqm r=%.8f, w=%.8f, root sum of squares of its conditions %.3e \n',lab,p_eqm.r,p_eqm.w,distGE)
    fprintf('%s: (0) stationary general eqm, each condition: CapitalMarket %.3e, LabourMarket %.3e \n',lab,gather(GECondnsGE(1)),gather(GECondnsGE(2)))
    % REPORTED, NOT CHECKED: discrete choices can stop the stationary conditions reaching the path tolerance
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
    if config(cc,8)>0
        transpathoptionsS.maxiter=config(cc,8);
    else
        transpathoptionsS.maxiter=250;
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
        fprintf('%s: (3) plain general eqm conditions within tolerance, should be one: %i \n',lab,distB<=transpathoptionsS.toleranceGEcondns)
        fprintf('%s: (3) local search general eqm conditions within tolerance, should be one: %i \n',lab,distL<=transpathoptionsS.toleranceGEcondns)
        % Independently of the solver's bookkeeping: one plain shooting iteration AT the local search answer
        transpathoptionsX=transpathoptionsS;
        transpathoptionsX.maxiter=1;
        transpathoptionsX.GEnewprice=3;
        transpathoptionsX.GEnewprice3.howtoupdate={'CapitalMarket','r',0,0.1; 'LabourMarket','w',0,0.1};
        [~,GEcondnPathX]=TransitionPath_Case1_FHorz(PricePathL, ParamPathGE, T, V_finalGE, AgentDist_initialGE, jequaloneDist, n_d_cc, n_a_cc, n_z_cc, N_j, d_grid_cc,a_grid_cc,z_grid_cc, pi_z_cc, ReturnFn, FnsToEvaluateGE, GeneralEqmEqnsGE, ParamsGE, DiscountFactorParamNames, AgeWeightParamNames, transpathoptionsX, simoptions, vfoptions);
        distX=max(sqrt(GEcondnPathX.CapitalMarket.^2+GEcondnPathX.LabourMarket.^2));
        fprintf('%s: (3) the local search answer re-evaluated by an independent plain sweep, general eqm conditions within tolerance, should be one: %i \n',lab,distX<=transpathoptionsS.toleranceGEcondns)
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
    end
end

%% (6) ValueFnOnTransPath_Case1_FHorz with an experience asset and local search, once, on the with-d1, with-z model without GI
% The value fn alone on a moving path, no general eqm. On its own, smaller, a1 grid (51 points, the setup's shape):
% the cap sweep below holds several arrays the size of the full return matrix, for all ages at once on fastOLG.
n_a6=[51,n_a2];
a_grid6=[5*linspace(0,1,51)'.^3; a2_grid];
ReturnFn=@(d1,d2,a1prime,a1,a2,z,r,w,kappa_j,sigma,varphi,eta,agej,Jr,pension) ReturnFn_d1_z_noe_nosemiz(d1,d2,a1prime,a1,a2,z,r,w,kappa_j,sigma,varphi,eta,agej,Jr,pension);
vfoptions=struct();
vfoptions.experienceasset=1;
vfoptions.aprimeFn=vfoptionsbaseline.aprimeFn;
[V_final,Policy_final]=ValueFnIter_Case1_FHorz(n_d_withd1,n_a6,n_z,N_j,d_grid_withd1,a_grid6,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptions);
PricePathV.r=[linspace(0.03,0.05,floor(T/2)),0.05*ones(1,T-floor(T/2))];
ParamPathV.w=[linspace(1.1,1,floor(T/2)),1*ones(1,T-floor(T/2))];
vfoptionsL=vfoptions;
vfoptionsL.localsearch=1;
vfoptionsL.nlocalsearch=1;
for fo=0:1
    lab=sprintf('localsearch ExpAsset FHorz ValueFnOnTransPath (%s, z, d1, GI0)',layoutname{fo+1});
    transpathoptionsVF=transpathoptionsbaseline;
    transpathoptionsVF.fastOLG=fo;
    lastwarn('');
    [VPath0,PolicyPath0]=ValueFnOnTransPath_Case1_FHorz(PricePathV, ParamPathV, T, V_final, Policy_final, Params, n_d_withd1, n_a6, n_z, N_j, d_grid_withd1, a_grid6,z_grid, pi_z, DiscountFactorParamNames, ReturnFn, transpathoptionsVF, vfoptions);
    [VPath1,PolicyPath1]=ValueFnOnTransPath_Case1_FHorz(PricePathV, ParamPathV, T, V_final, Policy_final, Params, n_d_withd1, n_a6, n_z, N_j, d_grid_withd1, a_grid6,z_grid, pi_z, DiscountFactorParamNames, ReturnFn, transpathoptionsVF, vfoptionsL);
    [warnmsg,~]=lastwarn;
    fprintf('%s: (6) with localsearch=1 warns that it is ignored, should be one: %i \n',lab,contains(warnmsg,'localsearch=1 is IGNORED'))
    fprintf('%s: (6) with localsearch=1 against without, V, this should be zero: %.3e \n',lab,max(abs(VPath1(:)-VPath0(:))))
    fprintf('%s: (6) with localsearch=1 against without, Policy, this should be zero: %.3e \n',lab,max(abs(PolicyPath1(:)-PolicyPath0(:))))
    % localsearch=2: forced, around the dispatchers' stay-put reference (the current a1 index). The window binds
    % (the young save, the old dissave), so V moves, and without GI it can only fall. At the cap it is the plain
    % search again.
    vfoptionsF=vfoptionsL; vfoptionsF.localsearch=2;
    [VPath2,~]=ValueFnOnTransPath_Case1_FHorz(PricePathV, ParamPathV, T, V_final, Policy_final, Params, n_d_withd1, n_a6, n_z, N_j, d_grid_withd1, a_grid6,z_grid, pi_z, DiscountFactorParamNames, ReturnFn, transpathoptionsVF, vfoptionsF);
    fprintf('%s: (6) with localsearch=2, nlocalsearch=1, V against without, should NOT be zero: %.3e \n',lab,max(abs(VPath2(:)-VPath0(:))))
    fprintf('%s: (6) with localsearch=2, nlocalsearch=1, V is never above without, this should be zero: %.3e \n',lab,max(max(VPath2(:)-VPath0(:)),0))
    vfoptionsF.nlocalsearch=(n_a6(1)-1)/2;
    [VPath2c,PolicyPath2c]=ValueFnOnTransPath_Case1_FHorz(PricePathV, ParamPathV, T, V_final, Policy_final, Params, n_d_withd1, n_a6, n_z, N_j, d_grid_withd1, a_grid6,z_grid, pi_z, DiscountFactorParamNames, ReturnFn, transpathoptionsVF, vfoptionsF);
    fprintf('%s: (6) with localsearch=2 at the cap, V against without, this should be zero: %.3e \n',lab,max(abs(VPath2c(:)-VPath0(:))))
    fprintf('%s: (6) with localsearch=2 at the cap, Policy entries that differ (ties only): %i of %i \n',lab,sum(PolicyPath2c(:)~=PolicyPath0(:)),numel(PolicyPath0))
    clear VPath0 VPath1 VPath2 VPath2c PolicyPath0 PolicyPath1 PolicyPath2c
end

output=1;

end

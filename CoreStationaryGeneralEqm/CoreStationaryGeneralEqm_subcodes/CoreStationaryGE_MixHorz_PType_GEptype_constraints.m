function output=CoreStationaryGE_MixHorz_PType_GEptype_constraints(jequaloneDist,AgeWeightParamNames,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,GEPriceParamNames,heteroagentoptions,simoptions,vfoptions)
% MixHorz PType (one infinite-horizon and one finite-horizon permanent type): the parameter-constraint
% sweep run on a model whose GovBudget condition holds CONDITIONAL ON THE PERMANENT TYPE
% (heteroagentoptions.GEptype), so that Tr is a per-type price. Same model as G3 of
% CoreStationaryGE_MixHorz_PType_GEptype: tau*w*N_i=Tr_i, with r and tau_c economy-wide.
%
% See CoreStationaryGE_FHorz_PType_GEptype_constraints for why this is not just the constraint sweep
% again: under GEptype the price vector is no longer one entry per price (Tr occupies N_i of them), so
% this is the sweep that catches a transform applied to the wrong slots. It is also the only place the
% MixHorz shooting path (fminalgo=5, StationaryGeneralEqm_subcode_fminalgo5_PType) meets a per-type
% price, which has to be expanded into N_i update rules.
%
% WHICH SOLVERS: fminalgo=1 (fminsearch), 5 (shooting) and 9 (Anderson acceleration of the shooting map),
% as in the other two families. fminalgo=9 was added to HeteroAgentStationaryEqm_MixHorz_PType on
% 2026-12-08, so this is its first run on a per-type price.
%
% Every variant except the fminalgo=1 unconstrained reference starts from that reference answer, scaled off it
% (r by 1.02, the rest by 1.05; see the comment in the loop), i.e.
% deliberately off it, so each still has to walk back through its own constraint transform.
%
% GE prices: r (capital market), Tr (gov budget, BY PTYPE here), tau_c (consumption-tax budget).
% w is hardcoded from r via the firm FOC, so it is NOT a GE price.

n_p=0;

% Permanent types: one infinite-horizon, one finite-horizon, differing in sigma as well
N_i=2;
Names_i={'infhorz','fhorz'};
N_jmix.infhorz=Inf;
N_jmix.fhorz=N_j;
Params.sigma=[2.2,1.8];       % differs by permanent type
Params.ptypemass=[0.5,0.5];   % mass of each permanent type
PTypeDistParamNames={'ptypemass'};

% Divide-and-conquer for the finite-horizon type only, as in the rest of the bank
vfoptions.fhorz.divideandconquer=1;

ReturnFn.infhorz=@(d,aprime,a,z,r,tau,Tr,tau_c,alpha,delta,A,sigma,eta,varphi) ...
    ReturnFn_InfHorz(d,aprime,a,z,r,tau,Tr,tau_c,alpha,delta,A,sigma,eta,varphi);
ReturnFn.fhorz=@(d,aprime,a,z,r,tau,Tr,tau_c,kappa_j,alpha,delta,A,sigma,eta,varphi) ...
    ReturnFn_FHorz(d,aprime,a,z,r,tau,Tr,tau_c,kappa_j,alpha,delta,A,sigma,eta,varphi);

FnsToEvaluate.K=@(d,aprime,a,z) a;
FnsToEvaluate.N.infhorz=@(d,aprime,a,z) d*z;
FnsToEvaluate.N.fhorz=@(d,aprime,a,z,kappa_j) kappa_j*z*d;
FnsToEvaluate.C.infhorz=@(d,aprime,a,z,r,tau,Tr,tau_c,alpha,delta,A) ((1+r)*a+(1-tau)*((1-alpha)*A*((r+delta)/(alpha*A))^(alpha/(alpha-1)))*z*d+Tr-aprime)/(1+tau_c);
FnsToEvaluate.C.fhorz=@(d,aprime,a,z,r,tau,Tr,tau_c,kappa_j,alpha,delta,A) ((1+r)*a+(1-tau)*((1-alpha)*A*((r+delta)/(alpha*A))^(alpha/(alpha-1)))*kappa_j*z*d+Tr-aprime)/(1+tau_c);

GeneralEqmEqns.CapitalMarket=@(r,K,N,alpha,delta,A) r-(alpha*A*(K^(alpha-1))*(N^(1-alpha))-delta);
GeneralEqmEqns.GovBudget=@(tau,r,N,Tr,alpha,delta,A) tau*((1-alpha)*A*((r+delta)/(alpha*A))^(alpha/(alpha-1)))*N-Tr;
GeneralEqmEqns.ConsTax=@(tau_c,C,G) tau_c*C-G;

% Tr as a per-type price, same initial guess for both types
Trstart.infhorz=Params.Tr;
Trstart.fhorz=Params.Tr;
Params.Tr=Trstart;

% The howtoupdate rules for shooting. One row per general eqm condition: the GovBudget row is expanded
% internally into one rule per permanent type.
% UNTUNED: these are the InfHorz PType GEptype sweep's factors (r 0.001, Tr 0.1, tau_c 0.02), taken
% because the infinite-horizon type is what makes r-MPK steep (dc/dr about 1000 there, against 3 to 30
% for FHorz), so 0.001 keeps r inside stability whatever share of that slope the mixed economy has.
% Tr 0.1 carries the softplus compensation for the constrainpositive variants, as in both twins.
% Retune from the first diary.
howtoupdate={...
    'CapitalMarket','r',0,0.001;   % r_new = r - factor*(r-MPK)
    'GovBudget','Tr',1,0.1;         % Tr_new = Tr + factor*(tau*w*N_i-Tr), one per ptype
    'ConsTax','tau_c',0,0.02};      % tau_c_new = tau_c - factor*(tau_c*C-G)

algonames={'fminalgo=1 (fminsearch)','fminalgo=5 (shooting)  ','fminalgo=9 (Anderson)  '};
% cc=3 and cc=6 are the default-vs-softplus identity pair, BOTH STOPPED AFTER 20 ITERATIONS: the same
% transform, so they must agree exactly along the whole path and neither needs to converge.
varnames={'unconstrained        ','constrainpos default ','softplus, maxiter 20 ','constrainpos log     ','constrain all three  ','default, maxiter 20  '};
p_eqm=cell(3,6);
GEcondns=cell(3,6);

for aa=1:3
    % Solver, and where it starts from
    heteroagentoptionsA=heteroagentoptions;
    heteroagentoptionsA.GEptype={'GovBudget'};
    ParamsA=Params;
    if aa==1
        heteroagentoptionsA.fminalgo=1;
    elseif aa==2
        heteroagentoptionsA.fminalgo=5;
        heteroagentoptionsA.fminalgo5.howtoupdate=howtoupdate;
        heteroagentoptionsA.maxiter=3000; % backstop, as in both twins
        % toleranceGEcondns 3e-5 for shooting, as in the InfHorz twin: on this grid an InfHorz
        % CapitalMarket has a floor at ~1.08e-5 that shooting cannot get under
        heteroagentoptionsA.toleranceGEcondns=3e-5;
    elseif aa==3
        heteroagentoptionsA.fminalgo=9;
        heteroagentoptionsA.fminalgo9.howtoupdate=howtoupdate;
        heteroagentoptionsA.anderson.maxiter=3000; % backstop, as for shooting
        heteroagentoptionsA.anderson.memory=3; % as in the InfHorz PType part: a long memory can extrapolate r below -delta
    end
    for cc=1:6
        ParamsC=ParamsA;
        if aa>1 || cc>1
            % Every run but the reference (fminalgo=1 unconstrained) starts from the reference answer, scaled off it,
            % so each still has to walk back through its own constraint transform.
            % Changed 2026-12-13 after the first run:
            %  - fminalgo=1 variants used to start from Params. The default-method variant then stopped on the
            %    1000-evaluation cap at 1.03e-3 from the answer (bar 1e-3).
            %  - r is scaled by 1.02, not 1.05. At 1.05*r (0.0436) the infinite-horizon type is close to r=1/beta-1:
            %    capital is huge and CapitalMarket very nonlinear. Anderson with softplus on Tr diverged from there
            %    (Tr_infhorz went to 0 and r to 0.068). Log and unconstrained, from the same start, converged.
            %    The transform itself was checked from the diary: the first steps moved Tr by 0.1*GovBudget*(1-exp(-Tr)).
            ParamsC.r=1.02*p_eqm{1,1}.r;
            ParamsC.tau_c=1.05*p_eqm{1,1}.tau_c;
            ParamsC.Tr.infhorz=1.05*p_eqm{1,1}.Tr.infhorz;
            ParamsC.Tr.fhorz=1.05*p_eqm{1,1}.Tr.fhorz;
        end
        heteroagentoptionsC=heteroagentoptionsA;
        if cc==2 % constrainpositive on the per-type price, method left unset (so softplus)
            heteroagentoptionsC.constrainpositive={'Tr'};
        elseif cc==3 % the same transform, asked for explicitly: must agree with cc=6 exactly
            heteroagentoptionsC.constrainpositive={'Tr'};
            heteroagentoptionsC.constrainpositivemethod='softplus';
            heteroagentoptionsC.maxiter=20;
            heteroagentoptionsC.anderson.maxiter=20;
        elseif cc==6 % method left unset, stopped at the same point as cc=3
            heteroagentoptionsC.constrainpositive={'Tr'};
            heteroagentoptionsC.maxiter=20;
            heteroagentoptionsC.anderson.maxiter=20;
        elseif cc==4 % the other map onto (0,infty): same equilibrium, less accurately on this model
            heteroagentoptionsC.constrainpositive={'Tr'};
            heteroagentoptionsC.constrainpositivemethod='log';
        elseif cc==5 % an economy-wide constrained price on either side of the per-type one
            heteroagentoptionsC.constrain0to1={'r'};
            heteroagentoptionsC.constrainpositive={'Tr'};
            heteroagentoptionsC.constrainAtoB={'tau_c'};
            heteroagentoptionsC.constrainAtoBlimits.tau_c=[0,1];
            if aa>=2
                % The shooting (and Anderson) step is taken in the unconstrained space, so for r and tau_c it is
                % factor*dp/du in original units, and both slopes are small. Divide by the slope so this
                % variant inherits the step size (and the stability) of the unconstrained variant - see
                % the cc==5 comment in CoreStationaryGE_FHorz_PType_GEptype_constraints. The twins
                % hard-code the slopes from a previous run; here they are evaluated at the fminalgo=1
                % unconstrained answer, as no run of this part exists yet: r(1-r) under constrain0to1,
                % and (p-a)(b-p)/(b-a)=tau_c(1-tau_c) under constrainAtoB [0,1].
                howtoupdateC=howtoupdate;
                howtoupdateC{1,4}=howtoupdate{1,4}/(p_eqm{1,1}.r*(1-p_eqm{1,1}.r));
                howtoupdateC{3,4}=howtoupdate{3,4}/(p_eqm{1,1}.tau_c*(1-p_eqm{1,1}.tau_c));
                if aa==2
                    heteroagentoptionsC.fminalgo5.howtoupdate=howtoupdateC;
                else
                    heteroagentoptionsC.fminalgo9.howtoupdate=howtoupdateC;
                end
            end
        end
        [p_eqm{aa,cc},GEcondns{aa,cc}]=HeteroAgentStationaryEqm_MixHorz_PType(n_d, n_a, n_z, N_jmix, Names_i, n_p, pi_z, d_grid, a_grid, z_grid, jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqns, ParamsC, DiscountFactorParamNames, AgeWeightParamNames, PTypeDistParamNames, GEPriceParamNames,heteroagentoptionsC, simoptions, vfoptions);
    end
end

%% Compare
% Each equilibrium is the four numbers [r, tau_c, Tr_infhorz, Tr_fhorz], so a difference is the
% largest gap across all four - the two per-type transfers included, which is the point here.
pvec=zeros(3,6,2+N_i);
for aa=1:3
    for cc=1:6
        pvec(aa,cc,1)=p_eqm{aa,cc}.r;
        pvec(aa,cc,2)=p_eqm{aa,cc}.tau_c;
        pvec(aa,cc,3)=p_eqm{aa,cc}.Tr.infhorz;
        pvec(aa,cc,4)=p_eqm{aa,cc}.Tr.fhorz;
    end
end

fprintf('\n=== MixHorz PType GEptype: parameter-constraint invariance ===\n')
for aa=1:3
    fprintf('%s \n',algonames{aa})
    for cc=1:6
        fprintf('  %s r=%.6f tau_c=%.6f Tr=(infhorz %.6f, fhorz %.6f) \n',varnames{cc},pvec(aa,cc,1),pvec(aa,cc,2),pvec(aa,cc,3),pvec(aa,cc,4))
    end
end
for aa=1:3
    dB=max(abs(pvec(aa,2,:)-pvec(aa,1,:)));
    dB2B6=max(abs(pvec(aa,3,:)-pvec(aa,6,:)));
    dB3=max(abs(pvec(aa,4,:)-pvec(aa,1,:)));
    dD=max(abs(pvec(aa,5,:)-pvec(aa,1,:)));
    dBB3=max(abs(pvec(aa,4,:)-pvec(aa,2,:)));
    fprintf('%s constrainpositive on the per-type Tr, default method, this should be near zero: %.3e \n',algonames{aa},dB)
    fprintf('%s constrainpositive on the per-type Tr, default vs softplus requested explicitly (both stopped by maxiter=20), this should be zero: %.3e \n',algonames{aa},dB2B6)
    fprintf('%s constrainpositive on the per-type Tr with log, this should be near zero (loose: log is the worse transform on this model): %.3e \n',algonames{aa},dB3)
    fprintf('%s constrain all three, economy-wide and per-type together, this should be near zero: %.3e \n',algonames{aa},dD)
    fprintf('%s log vs softplus (the default), this should NOT be zero: %.3e \n',algonames{aa},dBB3)
end
% And the two update-rule solvers must reach the same equilibrium as fminsearch did
for aa=2:3
    dU=max(abs(pvec(aa,1,:)-pvec(1,1,:)));
    fprintf('%s unconstrained vs fminalgo=1, this should be near zero: %.3e \n',algonames{aa},dU)
end

output.p_eqm=p_eqm;
output.GEcondns=GEcondns;
output.pvec=pvec;

end

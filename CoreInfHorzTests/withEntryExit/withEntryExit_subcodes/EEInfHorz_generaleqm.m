function output=EEInfHorz_generaleqm(n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,EntryExitParamNames,vfoptionsbaseline,simoptionsbaseline,figure_c)
% General equilibrium with endogenous entry and a mixture of endogenous and exogenous exit
% (endogenousexit=2, see below for why not =1), no d, GPU.
%
% Exit imposes no general equilibrium condition; ENTRY does, and it is a non-standard one
% because it involves the distribution of ENTRANTS rather than the distribution of existing
% agents. That is what heteroagentoptions.specialgeneqmcondn={0,'entry'} is for: the first
% condition is standard, the second is the free-entry condition.
%
% Two general eqm prices:
%   p   the output price, pinned down by the goods market condition A/Y=p
%   Ne  the mass of new entrants, pinned down by the free entry condition EValueFn=p*ce
%
% This subcode is the reason the bank covers GE at all: HeteroAgentStationaryEqm_InfHorz_EntryExit
% and its four siblings call the value fn iteration many times, from many different price
% vectors, and a value function that carries NaN in its infeasible corners will steer the
% root-finder rather than merely being wrong in a corner. A GE that converges is therefore a
% much stronger statement about the exit arithmetic than a single solve.

N_a=prod(n_a);
N_z=prod(n_z);

ReturnFn=@(aprime,a,z,p,alpha,tau,cf,empcap) ReturnFn_EE_nod(aprime,a,z,p,alpha,tau,cf,empcap);

% With entry-exit the mass of the distribution matters, and FnsToEvaluate may take 'agentmass'
% as an extra input placed after the action space and before the parameters.
FnsToEvaluate.Y=@(aprime,a,z,agentmass,alpha) z*(aprime^alpha);
FnsToEvaluate.employment=@(aprime,a,z,agentmass) aprime;

% WHY endogenousexit=2 (the mixture) AND NOT =1. Stationary mass balance is
%     mass = Ne/(exit rate by mass),
% and under endogenousexit=1 every exit is a choice. At the prices where the free-entry root sits
% voluntary exit has vanished (the scan below shows it), so the exit rate by mass is zero, the
% mass grows by Ne every period and the distribution never converges: every GE evaluation then
% read a distribution that was not stationary, and the =1 version of this GE never converged
% (it stopped at p=1.508 with the entry condition at -1.26). Folding a death rate into
% CondlProbOfSurvival (zeta) does not help, because HeteroAgentStationaryEqm_InfHorz_EntryExit_subfn
% resets zeta=1-ExitPolicy on every evaluation. Under endogenousexit=2 the exogenous leg is a
% named parameter in exitprobabilities, which the GE keeps: each period exitprob_exog of the firms
% exit whatever they choose, so the survival weight is at most 1-exitprob_exog, the mass is at most
% Ne/exitprob_exog, and the distribution iteration contracts at every price the GE can reach.
% Weights [0, 0.9, 0.1]: every firm makes the exit decision, and 10% die anyway.
%
% minexit=0 HERE ONLY. The entrants (upsilon) start at a(1:5), below the setup's minexit=1 where
% exit is forbidden (ReturnToExitFn=-Inf). Forced exogenous exit there is worth -Inf, so V=-Inf
% and EValueFn=-Inf whenever exitprob_exog>0. With a_grid starting at 0, minexit=0 allows exit
% everywhere. The forbidden-exit region itself is still tested, in doPart(1).
Params.exitprob_endog=0.9;
Params.exitprob_exog=0.1;
Params.continuationcost=0;
Params.minexit=0;

vfoptions1=vfoptionsbaseline;
vfoptions1.endogenousexit=2;
vfoptions1.ReturnToExitFn=@(aprime,a,z,tau,minexit) ReturnToExitFn_EE_aprime(aprime,a,z,tau,minexit); % (d,)aprime,a,z for exit2, and this model has no d
vfoptions1.exitprobabilities={'exitprob_endog','exitprob_exog'};
vfoptions1.endogenousexitcontinuationcost={'continuationcost'};
simoptions1=simoptionsbaseline;
simoptions1.endogenousexit=2;
simoptions1.exitprobabilities={'exitprob_endog','exitprob_exog'}; % StationaryDist and AggVars need these too, by name
simoptions1.verbose=1; % the distribution iteration then prints its distance every 50 blocks, so a
                       % stationary dist that is not converging is visible while it happens

%% A solve at the initial guess, to have something to compare the eqm against
[V0,Policy0,PolicyWhenExit0,ExitPolicy0]=ValueFnIter_InfHorz(0,n_a,n_z,[],a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptions1); %#ok<ASGLU>
V0=gather(V0); ExitPolicy0=gather(ExitPolicy0);
fprintf('at the initial guess, V census: %i finite, %i -Inf, %i NaN (of %i) \n', ...
    sum(isfinite(V0(:))),sum(V0(:)==-Inf),sum(isnan(V0(:))),numel(V0));
fprintf('NaN in V at the initial guess, this should be zero: %i \n',sum(isnan(V0(:))))
fprintf('entrants with V=-Inf at the initial guess (minexit=0 is meant to stop this), this should be zero: %i \n',sum(~isfinite(V0(:)) & Params.upsilon(:)>0))
Params.zeta=1-ExitPolicy0; % the GE subfn sets this itself on every evaluation; this is for the solves here

%% Bracket the free-entry condition, and start the solver inside the bracket
% The first run of this subcode wandered to p=-0.409 and Ne=2e14 and hit MaxFunEvals. Positivity
% is now enforced (constrainpositive was wired through the EntryExit path, which had been
% ignoring it), but that alone does not say whether a root EXISTS. The scan does, and it also
% gives the solver a start inside the bracket rather than a guess.
%
% Free entry is EValueFn-p*ce. Firm profit is p*z*n^alpha-n-cf, so the value of a firm rises
% faster than linearly in p while the entry cost rises linearly: the condition is negative at low
% p and positive at high p, and the root is where entry just breaks even.
fprintf('\nscanning the free-entry condition in p (it must change sign for the GE to have a root) \n')
pscan=[0.5 1 1.5 2 3 4 6];
entryscan=nan(size(pscan));
% The share of states that choose to exit is printed alongside. It is why this GE uses
% endogenousexit=2 (see the top of this file): as p rises voluntary exit vanishes, and under =1
% that leaves nothing to balance entry. Under =2 the exogenous leg does that instead.
exitscan=nan(size(pscan));
for ii=1:length(pscan)
    Pscan=Params; Pscan.p=pscan(ii);
    [Vscan,~,~,ExitPolicyscan]=ValueFnIter_InfHorz(0,n_a,n_z,[],a_grid,z_grid,pi_z,ReturnFn,Pscan,DiscountFactorParamNames,[],vfoptions1);
    entryscan(ii)=gather(sum(Params.upsilon(:).*Vscan(:)))-pscan(ii)*Params.ce;
    exitscan(ii)=mean(gather(ExitPolicyscan(:)));
    fprintf('  p=%5.2f   EValueFn-p*ce = %+.4f   share of states that exit = %.4f \n',pscan(ii),entryscan(ii),exitscan(ii))
end
fprintf('  (for comparison, the a>empcap*z region where staying is infeasible is %i/%i=%.4f of the states)\n',sum(sum(repmat(a_grid,1,N_z)>Params.empcap*repmat(gather(z_grid)',N_a,1))),N_a*N_z,sum(sum(repmat(a_grid,1,N_z)>Params.empcap*repmat(gather(z_grid)',N_a,1)))/(N_a*N_z))
fprintf('the free-entry condition has no NaN across the scan, this should be zero: %i \n',sum(isnan(entryscan)))
fprintf('the free-entry condition is finite across the scan, this should be zero: %i \n',sum(~isfinite(entryscan)))
iib=find(entryscan(1:end-1)<0 & entryscan(2:end)>0,1);
fprintf('the free-entry condition changes sign in the scanned range, this should be one: %i \n',~isempty(iib))
if ~isempty(iib)
    Params.p=0.5*(pscan(iib)+pscan(iib+1));
    fprintf('  sign change between p=%g and p=%g, so starting the solver at p=%g \n',pscan(iib),pscan(iib+1),Params.p)
    % Now pick Ne to satisfy the goods market at that p. Aggregate Y is proportional to the mass
    % of firms, so solve once at Ne=1 and rescale: A/Y=p wants Ne = A/(p*Y_at_Ne1).
    Pne=Params; Pne.Ne=1;
    [Vne,Policyne,PolicyWhenExitne,ExitPolicyne]=ValueFnIter_InfHorz(0,n_a,n_z,[],a_grid,z_grid,pi_z,ReturnFn,Pne,DiscountFactorParamNames,[],vfoptions1); %#ok<ASGLU>
    Pne.zeta=1-gather(ExitPolicyne);
    Dne=StationaryDist_InfHorz(Policyne,0,n_a,n_z,pi_z,simoptions1,Pne,EntryExitParamNames);
    AVne=EvalFnOnAgentDist_AggVars_InfHorz(Dne,Policyne,FnsToEvaluate,Pne,[],0,n_a,n_z,[],a_grid,z_grid,simoptions1,EntryExitParamNames,PolicyWhenExitne);
    Params.Ne=Params.A/(Params.p*gather(AVne.Y.Aggregate));
    fprintf('  and at Ne=1 that gives Y=%g, so starting Ne=%g \n',gather(AVne.Y.Aggregate),Params.Ne)

    % What governs whether the distribution converges is the exit rate BY MASS: stationary mass
    % balance is Ne = mass*(exit rate by mass). Under the mixture it is
    %     exitprob_exog + exitprob_endog*(share of the mass that chooses to exit),
    % so it can never fall below exitprob_exog, and with Ne=1 the mass is at most 1/exitprob_exog.
    exitbymass=gather(Params.exitprob_exog+Params.exitprob_endog*sum(Dne.pdf(:).*reshape(gather(ExitPolicyne),[],1)));
    fprintf('  at the starting price p=%g: exit rate by mass = %.4f (of which voluntary %.4f), mass at Ne=1 = %g \n',Params.p,exitbymass,exitbymass-Params.exitprob_exog,gather(Dne.mass))
    fprintf('exit rate by mass at the starting price is at least exitprob_exog, this should be one: %i \n',exitbymass>=Params.exitprob_exog)
    fprintf('stationary mass agrees with Ne/(exit rate by mass), relative gap, this should be close to zero: %.3e \n',abs(gather(Dne.mass)-1/exitbymass)*exitbymass)
end

%% General equilibrium
GEPriceParamNames={'p','Ne'};

heteroagentoptions=struct();
heteroagentoptions.specialgeneqmcondn={0,'entry'};
heteroagentoptions.verbose=2; % 2 prints the prices BEFORE each evaluation, so a slow one is visible while it runs
% Both prices are economically positive, and the first run of this subcode wandered to p=-0.409.
% The EntryExit path ignored constrainpositive until it was wired through; this is the check that
% it now bites, alongside the 'general eqm prices are positive' line below.
heteroagentoptions.constrainpositive={'p','Ne'};

GeneralEqmEqns.RealOutput=@(Y,p,A) A/Y-p;            % goods market: price pinned by demand
GeneralEqmEqns.Entry=@(EValueFn,ce,p) EValueFn-p*ce; % free entry: expected value of entry is zero

n_p=0;
fprintf('\nsolving for the stationary general equilibrium \n')
[p_eqm,p_eqm_index,GeneralEqmCondition]=HeteroAgentStationaryEqm_InfHorz(0,n_a,n_z,n_p,pi_z,[],a_grid,z_grid,ReturnFn,FnsToEvaluate,GeneralEqmEqns,Params,DiscountFactorParamNames,[],[],[],GEPriceParamNames,heteroagentoptions,simoptions1,vfoptions1,EntryExitParamNames); %#ok<ASGLU>

fprintf('eqm p  = %g \n',p_eqm.p)
fprintf('eqm Ne = %g \n',p_eqm.Ne)
fprintf('general eqm prices are finite, this should be zero: %i \n',sum(~isfinite([p_eqm.p,p_eqm.Ne])))
fprintf('general eqm prices are positive, this should be zero: %i \n',sum([p_eqm.p,p_eqm.Ne]<=0))
% GeneralEqmCondition comes back as a vector in some versions and a struct in others, so flatten
% it before reporting rather than assuming one shape and aborting the bank on the other.
if isstruct(GeneralEqmCondition)
    GEC=cell2mat(struct2cell(GeneralEqmCondition));
else
    GEC=GeneralEqmCondition;
end
GEC=gather(GEC(:));
fprintf('general eqm conditions, these should be close to zero: %s \n',mat2str(GEC',4))
fprintf('max abs general eqm condition, this should be close to zero: %.3e \n',max(abs(GEC)))

%% Re-solve at the equilibrium prices and check everything is consistent
Params.p=p_eqm.p;
Params.Ne=p_eqm.Ne;
[Ve,Policye,PolicyWhenExite,ExitPolicye]=ValueFnIter_InfHorz(0,n_a,n_z,[],a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptions1);
Ve=gather(Ve); ExitPolicye=gather(ExitPolicye);
fprintf('\nat the eqm, V census: %i finite, %i -Inf, %i +Inf, %i NaN (of %i) \n', ...
    sum(isfinite(Ve(:))),sum(Ve(:)==-Inf),sum(Ve(:)==Inf),sum(isnan(Ve(:))),numel(Ve));
fprintf('NaN in V at the eqm, this should be zero: %i \n',sum(isnan(Ve(:))))
fprintf('ExitPolicy is binary at the eqm, this should be zero: %i \n',sum(~(ExitPolicye(:)==0 | ExitPolicye(:)==1)))

Params.zeta=1-ExitPolicye; % exactly what the GE subfn uses, so this re-solve is the GE's own last evaluation
StationaryDiste=StationaryDist_InfHorz(Policye,0,n_a,n_z,pi_z,simoptions1,Params,EntryExitParamNames);
fprintf('StationaryDist.pdf sums to one, this should be zero: %.3e \n',abs(sum(gather(StationaryDiste.pdf(:)))-1))
fprintf('StationaryDist.pdf has no NaN, this should be zero: %i \n',sum(isnan(gather(StationaryDiste.pdf(:)))))
fprintf('mass of existing agents at the eqm: %g \n',gather(StationaryDiste.mass))
% Voluntary exit BY MASS, at the eqm price. This is what says the GE exercises the exit DECISION
% and not only the exogenous leg: the share of the stationary mass sitting in states that choose
% to exit. It has to be measured here, not at the solver's starting price: at p=2.5 the only exit
% states are the forced a>empcap*z ones, which carry no mass, while at the lower eqm price the
% least productive firms choose to leave. Mass balance then says
%     Ne = mass*(exitprob_exog + exitprob_endog*voluntary share),
% which is checked alongside, now at the eqm.
volexite=gather(sum(StationaryDiste.pdf(:).*reshape(ExitPolicye,[],1)));
exitbymasse=Params.exitprob_exog+Params.exitprob_endog*volexite;
fprintf('at the eqm: share of the mass that chooses to exit %.4f, exit rate by mass %.4f \n',volexite,exitbymasse)
fprintf('voluntary exit by mass at the eqm, this should NOT be zero: %.3e \n',volexite)
fprintf('stationary mass agrees with Ne/(exit rate by mass) at the eqm, relative gap, this should be close to zero: %.3e \n',abs(gather(StationaryDiste.mass)-Params.Ne/exitbymasse)/(Params.Ne/exitbymasse))

AggVarse=EvalFnOnAgentDist_AggVars_InfHorz(StationaryDiste,Policye,FnsToEvaluate,Params,[],0,n_a,n_z,[],a_grid,z_grid,simoptions1,EntryExitParamNames,PolicyWhenExite);
fprintf('eqm Y = %g, eqm employment = %g \n',AggVarse.Y.Aggregate,AggVarse.employment.Aggregate)

% The goods market condition, checked directly rather than through the root-finder's own report
fprintf('goods market A/Y-p at the eqm, this should be close to zero: %.3e \n',abs(Params.A/AggVarse.Y.Aggregate-Params.p))

%% Plot the exit decision at the equilibrium
fig=figure(figure_c); %#ok<NASGU>
surf(ExitPolicye)
title('Exit decision at the general eqm (1 indicates exit)'); xlabel('z'); ylabel('a')

%%
output=struct();
output.p_eqm=p_eqm;

end

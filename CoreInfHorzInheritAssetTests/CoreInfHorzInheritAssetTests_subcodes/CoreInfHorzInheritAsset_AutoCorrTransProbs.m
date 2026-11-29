function output=CoreInfHorzInheritAsset_AutoCorrTransProbs(n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,vfoptionsbaseline,simoptionsbaseline)
% EvalFnOnAgentDist_AutoCorrTransProbs_InfHorz with an inheritance asset.
%
% WHY. With an inheritance asset, Policy holds only (d1,d2) and next period's asset comes from
% simoptions.aprimeFn(d2,z,zprime), so a' depends on z'. The command's usual push (the policy step
% Gammatranspose, then the shock step pi_z) assumes a' is known before z' is drawn, so it cannot
% be used: the inheritanceasset branch has to push (a,z) to (a',z') in one kernel with weights
% pi_z(z,z')*prob at the lower a' point and pi_z(z,z')*(1-prob) at the upper one. Before that
% branch existed the command read a' from Policy(l_d+1,:,:) and crashed ('Index exceeds matrix
% dimension'); this was found on the CastanedaDiazGimenezRiosRull2003 replication (Table 9, the
% five-year quintile persistence of earnings and wealth).
%
% THREE BLOCKS
%  (i)   A de-risked inheritance asset (aprimeFn returns d2, d2_grid equal to a_grid) is the plain
%        one-asset model with d2 renamed, so every AutoCorrTransProbs output must equal the plain
%        model's: one and five periods, the quintile transition probabilities, and a conditional
%        restriction (which goes through the same kernel). This checks the branch against the
%        plain path, which CoreInfHorzTests covers. It CANNOT see a branch that drops the
%        z'-dependence of a', because here a' does not depend on z'.
%  (ii)  That is what this block is for. An aprimeFn with an estate tax that is paid only on a
%        downward z transition (a stand-in for the death transition in CDGRR2003), times the
%        bank's (zprime/z)^inheritrisk risk, so a' depends on z' twice over. Every output is
%        compared against a brute-force dense transition matrix built here by hand: a'
%        evaluated directly from the formula, interpolated onto a_grid by hand (not by either
%        toolkit builder), one and five periods by matrix power.
%        DISCRIMINATOR: the same brute force with a' evaluated at z'=z (the policy step then the
%        shock step, which is what the command does for every other model) must differ from the
%        correct one. If it did not, the agreement in (ii) would say nothing about z'-dependence.
%        The estate tax must bind on a positive mass, or it is not being tested. Under the
%        stationary distribution it barely does (households here hardly save), so every
%        comparison is also run under a uniform distribution, where it binds on a real mass.
%  (iii) The refusals: n_e, n_semiz and gridinterplayer are not supported with an inheritance
%        asset, and the command must refuse each at its top with an error that names
%        inheritanceasset (a later crash from a missing field would not name it).
%
% The state index is s=a+N_a*(z-1) throughout (a varies first), which is the toolkit's layout.

n_d1=n_d(1);
N_d1=prod(n_d1);
N_a=prod(n_a);
N_z=prod(n_z);
N_s=N_a*N_z;

d1_grid=gather(d_grid(1:N_d1));
d2_grid=gather(d_grid(N_d1+1:end));
a_gridg=gather(a_grid);
z_gridg=gather(z_grid);
pi_zg=gather(pi_z);

khorizon=5; % the second horizon (the first is always one period)
nquant=5;   % quintiles, as in CDGRR2003 Table 9
tpk=['tperiods',num2str(khorizon)];

ReturnFn=@(d1,d2,a,z,r,w,sigma,eta,varphi) ReturnFn_d1d2_a_z(d1,d2,a,z,r,w,sigma,eta,varphi);
ReturnFn_plain=@(d1,aprime,a,z,r,w,sigma,eta,varphi) ReturnFn_plain_d1_aprime_a_z(d1,aprime,a,z,r,w,sigma,eta,varphi);

fnnames={'assets','earnings','savings'};

%% ===== (i) de-risked inheritance asset vs plain one-asset model =====
fprintf('\n----- (i) AutoCorrTransProbs: de-risked inheritance asset vs plain one-asset model ----- \n')
n_d_x=[n_d1,N_a];
d_grid_x=[d1_grid; a_gridg];
aprimeFn_x=@(d2,z,zprime,inheritrisk) d2+0*inheritrisk*(z-zprime); % ignores the shock transition

FnsToEvaluate_x.assets=@(d1,d2,a,z) a;
FnsToEvaluate_x.earnings=@(d1,d2,a,z,w) w*z*d1;
FnsToEvaluate_x.savings=@(d1,d2,a,z) d2;
FnsToEvaluate_plain.assets=@(d1,aprime,a,z) a;
FnsToEvaluate_plain.earnings=@(d1,aprime,a,z,w) w*z*d1;
FnsToEvaluate_plain.savings=@(d1,aprime,a,z) aprime;

% A restriction on z alone has a positive mass whatever the model chooses (about half the mass
% sits at z>=1), and its pair measures still go through the asset transition (the centered
% measures of assets and savings are pushed with it)
CondlRest_x.highz=@(d1,d2,a,z) (z>=1);
CondlRest_plain.highz=@(d1,aprime,a,z) (z>=1);

vf_x=struct();
vf_x.inheritanceasset=1;
vf_x.aprimeFn=aprimeFn_x;
[~,Policyx]=ValueFnIter_InfHorz(n_d_x,n_a,n_z,d_grid_x,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vf_x);
so_x=struct();
so_x.inheritanceasset=1;
so_x.aprimeFn=aprimeFn_x;
so_x.a_grid=a_grid;
so_x.d_grid=d_grid_x;
so_x.z_grid=z_grid;
StationaryDistx=StationaryDist_InfHorz(Policyx,n_d_x,n_a,n_z,pi_z,so_x,Params,[]);
so_x.transprobs={'assets','earnings'};
so_x.timehorizons=khorizon;
so_x.transprobquantiles=nquant;
so_x.conditionalrestrictions=CondlRest_x;
ACx=EvalFnOnAgentDist_AutoCorrTransProbs_InfHorz(StationaryDistx,Policyx,FnsToEvaluate_x,Params,[],n_d_x,n_a,n_z,d_grid_x,a_grid,z_grid,pi_z,so_x);

[~,Policyp]=ValueFnIter_InfHorz(n_d1,n_a,n_z,d1_grid,a_grid,z_grid,pi_z,ReturnFn_plain,Params,DiscountFactorParamNames,[],struct());
so_p=struct();
StationaryDistp=StationaryDist_InfHorz(Policyp,n_d1,n_a,n_z,pi_z,so_p,Params,[]);
so_p.transprobs={'assets','earnings'};
so_p.timehorizons=khorizon;
so_p.transprobquantiles=nquant;
so_p.conditionalrestrictions=CondlRest_plain;
ACp=EvalFnOnAgentDist_AutoCorrTransProbs_InfHorz(StationaryDistp,Policyp,FnsToEvaluate_plain,Params,[],n_d1,n_a,n_z,d1_grid,a_grid,z_grid,pi_z,so_p);

% The two agent distributions must already agree (doPart(2) tests this too); if they did not,
% the differences below would not be attributable to AutoCorrTransProbs
fprintf('(i) AgentDist, this should be zero: %.3e \n',max(abs(gather(StationaryDistx(:))-gather(StationaryDistp(:)))))

for ff=1:length(fnnames)
    fn=fnnames{ff};
    fprintf('(i) %s, Mean and StdDeviation, these should be zero: %.3e %.3e \n',fn, ...
        abs(gather(ACx.(fn).Mean)-gather(ACp.(fn).Mean)),abs(gather(ACx.(fn).StdDeviation)-gather(ACp.(fn).StdDeviation)))
    fprintf('(i) %s, one period, AutoCovariance and AutoCorrelation, these should be zero: %.3e %.3e \n',fn, ...
        abs(gather(ACx.(fn).AutoCovariance)-gather(ACp.(fn).AutoCovariance)),abs(gather(ACx.(fn).AutoCorrelation)-gather(ACp.(fn).AutoCorrelation)))
    fprintf('(i) %s, the longer horizon, AutoCovariance and AutoCorrelation, these should be zero: %.3e %.3e \n',fn, ...
        abs(gather(ACx.(fn).(tpk).AutoCovariance)-gather(ACp.(fn).(tpk).AutoCovariance)),abs(gather(ACx.(fn).(tpk).AutoCorrelation)-gather(ACp.(fn).(tpk).AutoCorrelation)))
    fprintf('    (%s: AutoCorrelation at one and %i periods: %.6f %.6f) \n',fn,khorizon,gather(ACp.(fn).AutoCorrelation),gather(ACp.(fn).(tpk).AutoCorrelation))
end

% Quintile transition probabilities. A quintile bin can be empty when a lot of mass sits on one
% value (then its row is NaN on both sides), so the NaN patterns are compared first and the
% values only where both are finite; and the finite entries must exist, or that comparison is
% vacuous.
tpnames={'assets','earnings'};
for ff=1:length(tpnames)
    fn=tpnames{ff};
    TPx1=gather(ACx.(fn).TransitionProbs); TPp1=gather(ACp.(fn).TransitionProbs);
    TPxk=gather(ACx.(fn).(tpk).TransitionProbs); TPpk=gather(ACp.(fn).(tpk).TransitionProbs);
    fprintf('(i) %s TransitionProbs, entries where exactly one side is NaN, this should be zero: %i \n',fn, ...
        sum(isnan(TPx1(:))~=isnan(TPp1(:)))+sum(isnan(TPxk(:))~=isnan(TPpk(:))))
    fin1=isfinite(TPx1)&isfinite(TPp1); fink=isfinite(TPxk)&isfinite(TPpk);
    fprintf('(i) %s TransitionProbs has finite entries at both horizons, this should be one: %i \n',fn,double(any(fin1(:)) && any(fink(:))))
    fprintf('(i) %s TransitionProbs, one period and the longer horizon, these should be zero: %.3e %.3e \n',fn, ...
        max([0;abs(TPx1(fin1)-TPp1(fin1))]),max([0;abs(TPxk(fink)-TPpk(fink))]))
    fprintf('    (%s: %i of %i quintile rows are NaN, empty origin bins) \n',fn,sum(all(isnan(TPp1),2)),nquant)
end

% The conditional restriction (its pair measures go through the same kernel)
fprintf('(i) highz RestrictedSampleMass, this should be zero: %.3e \n',abs(gather(ACx.highz.RestrictedSampleMass)-gather(ACp.highz.RestrictedSampleMass)))
fprintf('(i) highz RestrictedSampleMass, this should NOT be zero: %.3e \n',gather(ACp.highz.RestrictedSampleMass))
for ff=1:length(fnnames)
    fn=fnnames{ff};
    fprintf('(i) highz %s, one period, AutoCovariance, AutoCorrelation and PairMass, these should be zero: %.3e %.3e %.3e \n',fn, ...
        abs(gather(ACx.highz.(fn).AutoCovariance)-gather(ACp.highz.(fn).AutoCovariance)), ...
        abs(gather(ACx.highz.(fn).AutoCorrelation)-gather(ACp.highz.(fn).AutoCorrelation)), ...
        abs(gather(ACx.highz.(fn).PairMass)-gather(ACp.highz.(fn).PairMass)))
    fprintf('(i) highz %s, the longer horizon, AutoCovariance, AutoCorrelation and PairMass, these should be zero: %.3e %.3e %.3e \n',fn, ...
        abs(gather(ACx.highz.(fn).(tpk).AutoCovariance)-gather(ACp.highz.(fn).(tpk).AutoCovariance)), ...
        abs(gather(ACx.highz.(fn).(tpk).AutoCorrelation)-gather(ACp.highz.(fn).(tpk).AutoCorrelation)), ...
        abs(gather(ACx.highz.(fn).(tpk).PairMass)-gather(ACp.highz.(fn).(tpk).PairMass)))
end


%% ===== (ii) estate tax on a downward z transition, against a brute-force dense transition =====
fprintf('\n----- (ii) AutoCorrTransProbs: inheritance asset with an estate tax vs brute-force dense transition ----- \n')
Params2=Params;
Params2.estatetax=0.4;
% The exemption sits between the first two positive points of d2_grid (0.5 apart), so the tax
% binds for every positive bequest and the max() kink is active (d2=0.5 is taxed on 0.25)
Params2.estateexempt=0.25;
% a2prime=(d2-estatetax*max(d2-estateexempt,0)*[zprime<z])*(zprime/z)^inheritrisk
aprimeFn_tax=@(d2,z,zprime,inheritrisk,estatetax,estateexempt) (d2-estatetax*max(d2-estateexempt,0)*double(zprime<z))*(zprime/z)^inheritrisk;

FnsToEvaluate.assets=@(d1,d2,a,z) a;
FnsToEvaluate.earnings=@(d1,d2,a,z,w) w*z*d1;
FnsToEvaluate.savings=@(d1,d2,a,z) d2;

vf2=vfoptionsbaseline;
vf2.aprimeFn=aprimeFn_tax;
[~,Policy2]=ValueFnIter_InfHorz(n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params2,DiscountFactorParamNames,[],vf2);
so2=simoptionsbaseline;
so2.aprimeFn=aprimeFn_tax;
StationaryDist2=StationaryDist_InfHorz(Policy2,n_d,n_a,n_z,pi_z,so2,Params2,[]);
so2.transprobs={'assets','earnings'};
so2.timehorizons=khorizon;
so2.transprobquantiles=nquant;

%% The brute force: dense (a,z) to (a',z') transition, by hand
% Deliberately a dumb loop over (a,z,zprime) with a' evaluated from the formula and interpolated
% onto a_grid here, sharing nothing with CreateaprimePolicyInheritanceAsset or
% CreateInheritanceAssetFnMatrix. The interpolation follows the toolkit's convention: off the
% bottom of the grid all weight on the first point, off the top all weight on the last.
% Psep is the same with a' evaluated at zprime=z (the discriminator, see the header).
Policy2g=gather(Policy2);
Dist2=reshape(gather(StationaryDist2),[N_s,1]);
d1ind=reshape(Policy2g(1,:,:),[N_a,N_z]);
d2ind=reshape(Policy2g(2,:,:),[N_a,N_z]);
P=zeros(N_s,N_s);
Psep=zeros(N_s,N_s);
taxbindweight=zeros(N_s,1); % for each state (a,z), the probability that the estate tax binds next period
for z_c=1:N_z
    zval=z_gridg(z_c);
    for a_c=1:N_a
        s_c=a_c+N_a*(z_c-1);
        d2val=d2_grid(d2ind(a_c,z_c));
        for zp_c=1:N_z
            zpval=z_gridg(zp_c);
            % the correct a', which depends on zprime
            val=(d2val-Params2.estatetax*max(d2val-Params2.estateexempt,0)*double(zpval<zval))*(zpval/zval)^Params2.inheritrisk;
            if zpval<zval && d2val>Params2.estateexempt
                taxbindweight(s_c)=taxbindweight(s_c)+pi_zg(z_c,zp_c);
            end
            if val<=a_gridg(1)
                ilow=1; plow=1;
            elseif val>=a_gridg(end)
                ilow=N_a-1; plow=0;
            else
                ilow=find(a_gridg<=val,1,'last');
                plow=1-(val-a_gridg(ilow))/(a_gridg(ilow+1)-a_gridg(ilow));
            end
            P(s_c,ilow+N_a*(zp_c-1))=P(s_c,ilow+N_a*(zp_c-1))+pi_zg(z_c,zp_c)*plow;
            P(s_c,ilow+1+N_a*(zp_c-1))=P(s_c,ilow+1+N_a*(zp_c-1))+pi_zg(z_c,zp_c)*(1-plow);
            % the separated a', evaluated at zprime=z whatever zprime is
            valsep=(d2val-Params2.estatetax*max(d2val-Params2.estateexempt,0)*double(zval<zval))*(zval/zval)^Params2.inheritrisk;
            if valsep<=a_gridg(1)
                ilow=1; plow=1;
            elseif valsep>=a_gridg(end)
                ilow=N_a-1; plow=0;
            else
                ilow=find(a_gridg<=valsep,1,'last');
                plow=1-(valsep-a_gridg(ilow))/(a_gridg(ilow+1)-a_gridg(ilow));
            end
            Psep(s_c,ilow+N_a*(zp_c-1))=Psep(s_c,ilow+N_a*(zp_c-1))+pi_zg(z_c,zp_c)*plow;
            Psep(s_c,ilow+1+N_a*(zp_c-1))=Psep(s_c,ilow+1+N_a*(zp_c-1))+pi_zg(z_c,zp_c)*(1-plow);
        end
    end
end
fprintf('(ii) brute-force transition rows sum to one, this should be zero: %.3e \n',max(abs(sum(P,2)-1)))
fprintf('(ii) toolkit StationaryDist is invariant under the brute-force transition, this should be zero: %.3e \n',max(abs(P'*Dist2-Dist2)))
Pk=P^khorizon;
Psepk=Psep^khorizon;

% The function values on the states, by hand from the Policy indexes
Xvals=zeros(N_s,length(fnnames));
Xvals(:,1)=repmat(a_gridg,N_z,1); % assets
Xvals(:,2)=reshape(Params2.w*repmat(z_gridg',N_a,1).*reshape(d1_grid(d1ind(:)),[N_a,N_z]),[N_s,1]); % earnings
Xvals(:,3)=reshape(d2_grid(d2ind(:)),[N_s,1]); % savings (the bequest d2)

%% The comparisons, under two agent distributions
% The stationary one, and a uniform one. In this economy households hardly save (most of the
% stationary mass sits at a=0), so the estate tax binds on almost no stationary mass (6.9e-12 on the
% 2026-11-30 run) and the stationary comparison barely sees the tax. The uniform distribution puts
% mass on every state, including the rich ones that choose large bequests, so there the tax binds
% on a real mass. AutoCorrTransProbs does not require the distribution to be stationary: it centers
% on the time-t mean and pushes the given measure forward, and the brute force below does exactly
% the same, so the comparisons are identities under either distribution. The tax-binding check is
% held to the uniform distribution only; under the stationary one it is printed for information.
distnames={'stationary','uniform'};
for dd_c=1:2
    if dd_c==1
        DistUse=Dist2;
    else
        DistUse=ones(N_s,1)/N_s;
    end
    lab=['(ii) ',distnames{dd_c}];
    fprintf('  --- %s agent distribution --- \n',distnames{dd_c})
    ACuse=EvalFnOnAgentDist_AutoCorrTransProbs_InfHorz(gpuArray(reshape(DistUse,[N_a,N_z])),Policy2,FnsToEvaluate,Params2,[],n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z,so2);
    if dd_c==1
        fprintf('    (mass on which the estate tax binds under the stationary distribution: %.3e) \n',DistUse'*taxbindweight)
    else
        fprintf([lab,' mass on which the estate tax binds, this should NOT be zero: %.3e \n'],DistUse'*taxbindweight)
    end

    for ff=1:length(fnnames)
        fn=fnnames{ff};
        X=Xvals(:,ff);
        m=DistUse'*X;
        Xc=X-m;
        v=DistUse'*(Xc.^2);
        cov1=(DistUse.*Xc)'*P*Xc;
        covk=(DistUse.*Xc)'*Pk*Xc;
        covksep=(DistUse.*Xc)'*Psepk*Xc;
        fprintf([lab,' %s, Mean and StdDeviation, these should be zero: %.3e %.3e \n'],fn, ...
            abs(gather(ACuse.(fn).Mean)-m),abs(gather(ACuse.(fn).StdDeviation)-sqrt(v)))
        fprintf([lab,' %s, one period, AutoCovariance and AutoCorrelation, these should be zero: %.3e %.3e \n'],fn, ...
            abs(gather(ACuse.(fn).AutoCovariance)-cov1),abs(gather(ACuse.(fn).AutoCorrelation)-cov1/v))
        fprintf([lab,' %s, the longer horizon, AutoCovariance and AutoCorrelation, these should be zero: %.3e %.3e \n'],fn, ...
            abs(gather(ACuse.(fn).(tpk).AutoCovariance)-covk),abs(gather(ACuse.(fn).(tpk).AutoCorrelation)-covk/v))
        fprintf('    (%s: AutoCorrelation at one and %i periods: %.6f %.6f; with a'' separated from zprime the latter would be %.6f) \n',fn,khorizon,cov1/v,covk/v,covksep/v)
        if ff==1
            % assets is where z'-dependence of a' shows directly
            fprintf([lab,' DISCRIMINATOR assets, the longer horizon, AutoCorrelation correct minus separated, this should NOT be zero: %.3e \n'],abs(covk/v-covksep/v))
        end
    end

    % Quintile transition probabilities, by hand. The bins follow the command's rule: cutoff q is the
    % smallest sorted value at which the cumulative mass first exceeds q/nquant, bin 1 is values at or
    % below cutoff 1, bin q is values above cutoff q-1 and at or below cutoff q, the top bin is values
    % above the last cutoff (so the bin is one plus the number of cutoffs strictly below the value).
    for ff=1:length(tpnames)
        fn=tpnames{ff};
        X=Xvals(:,strcmp(fnnames,fn));
        [sv,si]=sort(X);
        cm=cumsum(DistUse(si));
        cutoffs=zeros(1,nquant-1);
        for qq=1:nquant-1
            cutoffs(qq)=sv(find(cm>qq/nquant,1,'first'));
        end
        bin=1+sum(X>cutoffs,2);
        B=zeros(N_s,nquant);
        B(sub2ind([N_s,nquant],(1:1:N_s)',bin))=1;
        massbin=B'*DistUse;
        T1=((DistUse.*B)'*P*B)./massbin;
        Tk=((DistUse.*B)'*Pk*B)./massbin;
        Tksep=((DistUse.*B)'*Psepk*B)./massbin;
        TP1=gather(ACuse.(fn).TransitionProbs);
        TPk=gather(ACuse.(fn).(tpk).TransitionProbs);
        fprintf([lab,' %s TransitionProbs, entries where exactly one side is NaN, this should be zero: %i \n'],fn, ...
            sum(isnan(TP1(:))~=isnan(T1(:)))+sum(isnan(TPk(:))~=isnan(Tk(:))))
        fin1=isfinite(TP1)&isfinite(T1); fink=isfinite(TPk)&isfinite(Tk);
        fprintf([lab,' %s TransitionProbs has finite entries at both horizons, this should be one: %i \n'],fn,double(any(fin1(:)) && any(fink(:))))
        fprintf([lab,' %s TransitionProbs, one period and the longer horizon, these should be zero: %.3e %.3e \n'],fn, ...
            max([0;abs(TP1(fin1)-T1(fin1))]),max([0;abs(TPk(fink)-Tk(fink))]))
        fprintf('    (%s: %i of %i quintile rows are NaN, empty origin bins; diagonal at %i periods: %s) \n',fn,sum(all(isnan(T1),2)),nquant,khorizon,sprintf('%.4f ',diag(Tk)))
        if ff==1
            finsep=isfinite(Tk)&isfinite(Tksep);
            fprintf([lab,' DISCRIMINATOR assets TransitionProbs, the longer horizon, correct minus separated, this should NOT be zero: %.3e \n'],max([0;abs(Tk(finsep)-Tksep(finsep))]))
        end
    end
end


%% ===== (iii) refusals =====
% Each unsupported combination must be refused at the top of the command, with a message naming
% inheritanceasset. The fields the combination would need are set only roughly (the refusal has
% to come before anything reads them); a crash further in fails the message test.
fprintf('\n----- (iii) AutoCorrTransProbs refuses what it does not support with an inheritance asset ----- \n')
so_e=so2; so_e.n_e=2; so_e.e_grid=[0;1]; so_e.pi_e=[0.5;0.5];
so_semiz=so2; so_semiz.n_semiz=2; so_semiz.semiz_grid=[0;1];
so_gi=so2; so_gi.gridinterplayer=1; so_gi.ngridinterp=5;
refusalcases={so_e,so_semiz,so_gi};
refusalnames={'n_e','n_semiz','gridinterplayer'};
for rf_c=1:length(refusalcases)
    refused=0;
    msg='(no error)';
    try
        AC_r=EvalFnOnAgentDist_AutoCorrTransProbs_InfHorz(StationaryDist2,Policy2,FnsToEvaluate,Params2,[],n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z,refusalcases{rf_c}); %#ok<NASGU>
    catch ME
        msg=ME.message;
        refused=double(contains(msg,'inheritanceasset'));
    end
    fprintf('(iii) %s with inheritanceasset is refused, this should be one: %i \n',refusalnames{rf_c},refused)
    fprintf('      message: %s \n',msg)
end

%%
output=struct();

end

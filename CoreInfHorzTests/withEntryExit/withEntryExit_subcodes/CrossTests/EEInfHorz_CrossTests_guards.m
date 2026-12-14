function output=EEInfHorz_CrossTests_guards(n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,EntryExitParamNames,vfoptionsbaseline,simoptionsbaseline)
% Interface guards for entry and exit, and probes of the paths this bank does not cover.
%
% Everything is wrapped in try/catch for two reasons: a guard that stops firing must show up as
% a failed check rather than as a silently-accepted bad input, and several probes below are
% expected to fail today, so running them bare would abort the bank.
%
% Each guard passes only if the error is the toolkit's own refusal (its message contains the
% expected text), not just any error: guard 2 used to pass on a MATLAB 'output not assigned'
% error and guard 4 on 'Not enough input arguments', which say nothing about the input check.
%
% Probe 6 and guard 7 are the CPU raws. They are deliberately out of this bank's scope (the bank
% is GPU only), but 6 of the 11 entry-exit raws live there and it is worth having the diary
% record what happens when they are asked for, so that their status is not simply unknown.

N_a=prod(n_a);
N_z=prod(n_z);

ReturnFn=@(aprime,a,z,p,alpha,tau,cf,empcap) ReturnFn_EE_nod(aprime,a,z,p,alpha,tau,cf,empcap);
ReturnFn_d=@(d,aprime,a,z,p,alpha,tau,cf,empcap,psi) ReturnFn_EE_d(d,aprime,a,z,p,alpha,tau,cf,empcap,psi);

fprintf('\n===== entry-exit interface guards ===== \n')

%% 0. Positive control: the supported shape solves
ok=0; msg='';
try
    vf=vfoptionsbaseline;
    Vt=ValueFnIter_InfHorz(0,n_a,n_z,[],a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vf);
    Vt=gather(Vt);
    ok=any(isfinite(Vt(:))) && ~any(isnan(Vt(:)));
catch ME
    msg=ME.message;
end
fprintf('0. endogenousexit=1 solves with no NaN, this should be one: %d \n',ok)
if ok~=1
    fprintf('   unexpected error or NaN: %s \n',msg)
end

%% 1. endogenousexit=1 without a ReturnToExitFn must error
ok=0; msg='';
try
    vf=struct(); vf.parallel=2; vf.endogenousexit=1; % but no vf.ReturnToExitFn
    Vt=ValueFnIter_InfHorz(0,n_a,n_z,[],a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vf); %#ok<NASGU>
catch ME
    msg=ME.message; ok=double(contains(msg,'requires that you specify vfoptions.ReturnToExitFn'));
end
fprintf('1. endogenousexit=1 without ReturnToExitFn errors, this should be one: %d \n',ok)
fprintf('   message: %s \n',msg)

%% 2. endogenousexit=2 without exitprobabilities must error
ok=0; msg='';
try
    vf=vfoptionsbaseline; vf.endogenousexit=2;
    vf.ReturnToExitFn=@(aprime,a,z,tau,minexit) ReturnToExitFn_EE_aprime(aprime,a,z,tau,minexit);
    % but no vf.exitprobabilities
    Vt=ValueFnIter_InfHorz(0,n_a,n_z,[],a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vf); %#ok<NASGU>
catch ME
    msg=ME.message; ok=double(contains(msg,'requires that you specify vfoptions.exitprobabilities'));
end
fprintf('2. endogenousexit=2 without exitprobabilities errors, this should be one: %d \n',ok)
fprintf('   message: %s \n',msg)

%% 3. lowmemory=1 must error
% ValueFnIter_InfHorz_EndogExit refuses it explicitly.
ok=0; msg='';
try
    vf=vfoptionsbaseline; vf.lowmemory=1;
    Vt=ValueFnIter_InfHorz(0,n_a,n_z,[],a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vf); %#ok<NASGU>
catch ME
    msg=ME.message; ok=double(contains(msg,'does not allow vfoptions.lowmemory=1'));
end
fprintf('3. lowmemory=1 errors, this should be one: %d \n',ok)
fprintf('   message: %s \n',msg)

%% 4. StationaryDist with agententryandexit=1 but no EntryExitParamNames must error
ok=0; msg='';
try
    vf=vfoptionsbaseline;
    [~,Policyt,ExitPolicyt]=ValueFnIter_InfHorz(0,n_a,n_z,[],a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vf);
    Paramst=Params; Paramst.zeta=1-gather(ExitPolicyt);
    StationaryDistt=StationaryDist_InfHorz(Policyt,0,n_a,n_z,pi_z,simoptionsbaseline,Paramst); % no EntryExitParamNames
catch ME
    msg=ME.message; ok=double(contains(msg,'requires the Parameters and EntryExitParamNames inputs'));
end
fprintf('4. entry-exit StationaryDist without EntryExitParamNames errors, this should be one: %d \n',ok)
fprintf('   message: %s \n',msg)

%% 5. PROBE: a semi-endogenous shock together with d
% The dispatcher only looks for vfoptions.SemiEndogShock inside its n_d(1)==0 branch, so with d
% present the field is silently IGNORED and the plain path runs. There is no 'with d'
% semi-endogenous raw. This probe records that: if the two answers agree, the field was ignored.
ok=0; msg=''; samesame=NaN;
try
    vf=vfoptionsbaseline;
    vf.SemiEndogShock=(1-0.5)*repmat(shiftdim(gather(pi_z),-1),[N_a,1,1])+0.5*repmat(shiftdim(eye(N_z),-1),[N_a,1,1]);
    Vs=ValueFnIter_InfHorz(n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z,ReturnFn_d,Params,DiscountFactorParamNames,[],vf);
    vfp=vfoptionsbaseline;
    Vpl=ValueFnIter_InfHorz(n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z,ReturnFn_d,Params,DiscountFactorParamNames,[],vfp);
    samesame=max(abs(gather(Vs(:))-gather(Vpl(:))));
    ok=1;
catch ME
    msg=ME.message;
end
% This started as a probe and became a guard. The first run showed it ran happily and returned a
% difference of exactly zero from the plain path, i.e. SemiEndogShock was being silently ignored
% whenever there was a d, because the dispatcher only reads it inside its n_d(1)==0 branch. It
% now errors instead, so this is a 'should be one' like the other guards.
fprintf('5. semi-endogenous shock WITH d errors (it used to be silently ignored), this should be one: %i \n',ok==0 && contains(msg,'only implemented without d'))
if ok==1
    fprintf('   RAN INSTEAD OF ERRORING; difference from the plain path: %.3e (zero means it was ignored again) \n',samesame)
else
    fprintf('   message: %s \n',msg)
end

%% 6. PROBE: endogenousexit=1 on the CPU (parallel=0)
% Out of this bank's scope, but 3 of the 11 raws are here and this records their status.
% All three outputs are asked for: the CPU hand-off in ValueFnIter_InfHorz used to return only
% {V,Policy}, so asking for ExitPolicy on the CPU errored. It is then compared with the GPU.
ok=0; msg='';
try
    vf=vfoptionsbaseline; vf.parallel=0;
    [Vc,Policyc,ExitPolicyc]=ValueFnIter_InfHorz(0,n_a,n_z,[],a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vf);
    ok=1;
catch ME
    msg=ME.message;
end
fprintf('6. endogenousexit=1 with parallel=0 (CPU) runs and returns ExitPolicy, this should be one: %d \n',ok)
if ok~=1
    fprintf('   message: %s \n',msg)
else
    [Vg,Policyg,ExitPolicyg]=ValueFnIter_InfHorz(0,n_a,n_z,[],a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptionsbaseline);
    Vc=gather(Vc); Vg=gather(Vg);
    fprintf('6. CPU vs GPU, states where exactly one of the two V is finite, this should be zero: %i \n',sum(xor(isfinite(Vc(:)),isfinite(Vg(:)))))
    bothfinite=isfinite(Vc(:)) & isfinite(Vg(:));
    fprintf('6. CPU vs GPU, this should be zero: V %.3e \n',max(abs(Vc(bothfinite)-Vg(bothfinite))))
    fprintf('6. CPU vs GPU, this should be zero: Policy %.3e \n',max(abs(double(gather(Policyc(:)))-double(gather(Policyg(:))))))
    fprintf('6. CPU vs GPU, this should be zero: ExitPolicy %.3e \n',max(abs(double(gather(ExitPolicyc(:)))-double(gather(ExitPolicyg(:))))))
end

%% 7. endogenousexit=2 on the CPU (parallel=0) must error
% The parallel==0 and parallel==1 branches of ValueFnIter_InfHorz_EndogExit2 are commented out.
% This started as a probe: the failure was an 'undefined variable VKron' from inside the raw.
% ValueFnIter_InfHorz now refuses it before calling the raw, so this is a guard.
% There is no d in this model (n_d=0), so the exit2 ReturnToExitFn is (aprime,a,z,...). It used to
% have a leading d, which made EndogExit2 read z as a parameter; now that a missing parameter is
% an error, that would have replaced the failure this guard is checking for.
ok=0; msg='';
try
    vf=vfoptionsbaseline; vf.parallel=0; vf.endogenousexit=2;
    vf.ReturnToExitFn=@(aprime,a,z,tau,minexit) ReturnToExitFn_EE_aprime(aprime,a,z,tau,minexit);
    vf.exitprobabilities={'exitprob_endog','exitprob_exog'};
    vf.endogenousexitcontinuationcost={'continuationcost'};
    Vt=ValueFnIter_InfHorz(0,n_a,n_z,[],a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vf); %#ok<NASGU>
catch ME
    msg=ME.message; ok=double(contains(msg,'endogenousexit=2 is only implemented on the gpu'));
end
fprintf('7. endogenousexit=2 with parallel=0 (CPU) errors, this should be one: %d \n',ok)
fprintf('   message: %s \n',msg)

%%
output=struct();

end

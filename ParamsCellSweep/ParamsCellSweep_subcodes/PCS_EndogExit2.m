function R=PCS_EndogExit2()
% InfHorz endogenousexit=2 (ValueFnIter_InfHorz_EndogExit2): the sweep turns its
% ReturnToExitFnParamsVec into a cell, because it is passed to CreateReturnFnMatrix_Disc.
% Setup and the three-way exit mixture are those of CoreInfHorzEntryExitTests (EEInfHorz_exit2.m).

n_z=9;
n_a=101;
a_grid=linspace(0,20,n_a)';
[z_grid,pi_z]=discretizeAR1_FarmerToda(0,0.9,0.1,n_z);
z_grid=exp(z_grid);

Params.beta=0.96;
DiscountFactorParamNames={'beta'};
Params.alpha=0.64;
Params.p=1;
Params.tau=0.2;
Params.cf=0.5;
Params.empcap=15;
Params.minexit=1;
Params.exitprob_endog=0.6;
Params.exitprob_exog=0.1;
Params.continuationcost=0.05;

ReturnFn=@(aprime,a,z,p,alpha,tau,cf,empcap) PCS_EE_ReturnFn_nod(aprime,a,z,p,alpha,tau,cf,empcap);

vfoptions=struct();
vfoptions.parallel=2;
vfoptions.endogenousexit=2;
vfoptions.ReturnToExitFn=@(aprime,a,z,tau,minexit) PCS_EE_ReturnToExitFn_aprime(aprime,a,z,tau,minexit);
vfoptions.exitprobabilities={'exitprob_endog','exitprob_exog'};
vfoptions.endogenousexitcontinuationcost={'continuationcost'};
[V,Policy,PolicyWhenExit,ExitPolicy]=ValueFnIter_InfHorz(0,n_a,n_z,[],a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptions);
R.EE_exit2.V=gather(V);
R.EE_exit2.Policy=gather(Policy);
R.EE_exit2.PolicyWhenExit=gather(PolicyWhenExit);
R.EE_exit2.ExitPolicy=gather(ExitPolicy);
fprintf('EE_exit2 done \n')

end

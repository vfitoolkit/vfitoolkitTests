function output=EstimFHorzPTypeMLEAltEndo_ExpAsset_Refusals(n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,PTypeDistParamNames,ReturnFn,jequaloneDist,vfoptions,simoptions)
% doPart(4): inputs that must be refused, each with its intended message, where the bad option is for ONE permanent type only (an
% option given as a structure over the types).
%   EstimateLifeCycleModel_PType_MaximumLikelihood (refuses before solving anything):
%     (1) simoptions.experienceassetu is zero for the second type while vfoptions.experienceassetu is one for both
%     (2) simoptions.pi_u given for the first type only
%   LogLikelihood_FHorz_PType (the single-type command's own refusal, for that type):
%     (3) simoptions.pi_u given for the first type only
%     (4) the second type with both experienceassetu and experienceasset
% Each case prints 1-errok, so a case that does NOT error (or errors with a different message) fails.

Params.sig_y=0.1;
FnsToEvaluate.earn=@(h,aprime,a,H,z,e,w) w*H*z*e*h;
MeasurementError.earn.distribution='normal'; MeasurementError.earn.type='log'; MeasurementError.earn.sigma='sig_y';
Data.earn=[1,1.1,1.2; 0.9,NaN,1.3];
Data.agej0=[1;2];

vfoptions.experienceassetu=1;
vfoptions.aprimeFn=@(h,H,u,delta,alpha,sigma_u) ((1-delta)*H+alpha*h)*exp(sigma_u*u-sigma_u^2/2);
vfoptions.n_u=3;
vfoptions.u_grid=[-sqrt(3);0;sqrt(3)];
vfoptions.pi_u=[1/6;2/3;1/6];
simoptions.experienceassetu=vfoptions.experienceassetu;
simoptions.aprimeFn=vfoptions.aprimeFn;
simoptions.n_u=vfoptions.n_u; simoptions.u_grid=vfoptions.u_grid; simoptions.pi_u=vfoptions.pi_u;

% the valid baseline runs (the likelihood; the Policy is solved once)
[~,Policy]=ValueFnIter_Case1_FHorz_PType(n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,vfoptions);
LogL=LogLikelihood_FHorz_PType(Data,MeasurementError,jequaloneDist,PTypeDistParamNames,Policy,FnsToEvaluate,Params,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,simoptions);
fprintf('PTypeExpAssetRefusals: the valid baseline runs, LogL=%.4f (informational) \n',gather(LogL))

estimoptions.verbose=0;
estimoptions.skipestimation=1;
errcases={'estimator: experienceassetu differs between vfoptions and simoptions for the second type','estimator: pi_u missing for the second type', ...
    'likelihood: pi_u missing for the second type','likelihood: two kinds of experience asset for the second type'};
errmsgs={'vfoptions.experienceassetu and simoptions.experienceassetu must be the same (they differ for permanent type','to use experienceassetu you must define simoptions.pi_u (as well as vfoptions.pi_u) (missing for permanent type', ...
    'to use experienceassetu you must define simoptions.pi_u','only one of the experience assets'};
for ee=1:length(errcases)
    simo=simoptions;
    switch ee
        case 1
            simo.experienceassetu=struct(); simo.experienceassetu.(Names_i{1})=1; simo.experienceassetu.(Names_i{2})=0;
        case {2,3}
            simo.pi_u=struct(); simo.pi_u.(Names_i{1})=vfoptions.pi_u;
        case 4
            simo.experienceasset=struct(); simo.experienceasset.(Names_i{1})=0; simo.experienceasset.(Names_i{2})=1;
    end
    errok=0;
    try
        if ee<=2
            EstimateLifeCycleModel_PType_MaximumLikelihood({'psi'},Data,MeasurementError,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,jequaloneDist,PTypeDistParamNames,[],FnsToEvaluate,estimoptions,vfoptions,simo);
        else
            LogLikelihood_FHorz_PType(Data,MeasurementError,jequaloneDist,PTypeDistParamNames,Policy,FnsToEvaluate,Params,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,simo);
        end
    catch err
        errok=contains(err.message,errmsgs{ee});
        if ~errok
            fprintf('   (the error was: %s) \n',err.message);
        end
    end
    fprintf('PTypeExpAssetRefusals (%i) %s errors with the intended message, this should be zero: %i \n',ee,errcases{ee},1-errok);
end

output.nrefusals=length(errcases);
end

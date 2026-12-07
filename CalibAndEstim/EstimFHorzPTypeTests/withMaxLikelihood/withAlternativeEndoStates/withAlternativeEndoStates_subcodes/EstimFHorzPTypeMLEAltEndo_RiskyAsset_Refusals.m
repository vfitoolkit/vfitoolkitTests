function output=EstimFHorzPTypeMLEAltEndo_RiskyAsset_Refusals(n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,PTypeDistParamNames,ReturnFn,jequaloneDist,vfoptions,simoptions)
% doPart(7): riskyasset inputs that must be refused, each with its intended message, where the bad option is for ONE permanent type
% only (an option given as a structure over the types).
%   EstimateLifeCycleModel_PType_MaximumLikelihood (refuses before solving anything):
%     (1) simoptions.riskyasset is zero for the second type while vfoptions.riskyasset is one for both
%     (2) simoptions.refine_d given for the first type only
%     (3) simoptions.refine_d differing from vfoptions.refine_d for the second type
%   LogLikelihood_FHorz_PType (the single-type command's own refusal, for that type):
%     (4) simoptions.refine_d given for the first type only
%     (5) the second type with both riskyasset and experienceassetu
% Each case prints 1-errok, so a case that does NOT error (or errors with a different message) fails.

Params.sig_y=0.1;
FnsToEvaluate.earn=@(h,share,sav,a1prime,a1,a2,z,w) w*z*h;
MeasurementError.earn.distribution='normal'; MeasurementError.earn.type='log'; MeasurementError.earn.sigma='sig_y';
Data.earn=[1,1.1,1.2; 0.9,NaN,1.3];
Data.agej0=[1;2];

% the valid baseline runs (the likelihood; the Policy is solved once)
[~,Policy]=ValueFnIter_Case1_FHorz_PType(n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,vfoptions);
LogL=LogLikelihood_FHorz_PType(Data,MeasurementError,jequaloneDist,PTypeDistParamNames,Policy,FnsToEvaluate,Params,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,simoptions);
fprintf('PTypeRiskyRefusals: the valid baseline runs, LogL=%.4f (informational) \n',gather(LogL))

estimoptions.verbose=0;
estimoptions.skipestimation=1;
errcases={'estimator: riskyasset differs between vfoptions and simoptions for the second type','estimator: refine_d missing for the second type', ...
    'estimator: refine_d differs between vfoptions and simoptions for the second type', ...
    'likelihood: refine_d missing for the second type','likelihood: riskyasset and experienceassetu for the second type'};
errmsgs={'vfoptions.riskyasset and simoptions.riskyasset must be the same (they differ for permanent type','to use riskyasset you must define simoptions.refine_d (as well as vfoptions.refine_d) (missing for permanent type', ...
    'vfoptions.refine_d and simoptions.refine_d must be the same (they differ for permanent type', ...
    'to use riskyasset you must define simoptions.refine_d','cannot be used together with an experience asset'};
for ee=1:length(errcases)
    simo=simoptions;
    switch ee
        case 1
            simo.riskyasset=struct(); simo.riskyasset.(Names_i{1})=1; simo.riskyasset.(Names_i{2})=0;
        case {2,4}
            simo.refine_d=struct(); simo.refine_d.(Names_i{1})=simoptions.refine_d;
        case 3
            simo.refine_d=struct(); simo.refine_d.(Names_i{1})=simoptions.refine_d; simo.refine_d.(Names_i{2})=[0,2,1];
        case 5
            simo.experienceassetu=struct(); simo.experienceassetu.(Names_i{1})=0; simo.experienceassetu.(Names_i{2})=1;
    end
    errok=0;
    try
        if ee<=3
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
    fprintf('PTypeRiskyRefusals (%i) %s errors with the intended message, this should be zero: %i \n',ee,errcases{ee},1-errok);
end

output.nrefusals=length(errcases);
end

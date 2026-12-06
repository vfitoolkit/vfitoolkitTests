function output=EstimFHorzMLEAltEndo_ExpAssetu_Refusals(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,ReturnFn,jequaloneDist,vfoptions,simoptions)
% doPart(5): inputs that must be refused, each with its intended message.
% LogLikelihood_FHorz: a tiny hand-built experienceassetu model (a1 and H, hours, no z, N_j=4); every case first runs the valid
% baseline, then changes one thing. The endogenous states not yet implemented are refused one by one (the set the toolkit refuses:
% experienceasset, experienceassete, experienceassetz, experienceassetze, experienceassetsemiz, riskyasset, residualasset,
% inheritanceasset, and semi-exogenous states).
% EstimateLifeCycleModel_MaximumLikelihood: the bank's model with the options made inconsistent (it refuses before solving anything).
% Each case prints 1-errok, so a case that does NOT error (or errors with a different message) fails.

N_jr=4;
n_dr=2; d_gridr=[0.4;1];
n_ar=[3,3]; a_gridr=[0;1;2; 1;1.5;2.2];
n_zr=0; z_gridr=[]; pi_zr=[];
Paramsr.sig_y=0.3; Paramsr.alpha=0.8;
Policyr=zeros(2,3,3,N_jr); % hours, a1'
for jj=1:N_jr
    for ia2=1:3
        for ia1=1:3
            Policyr(:,ia1,ia2,jj)=[mod(ia1+ia2+jj,2)+1; mod(ia1+jj,3)+1];
        end
    end
end
Policyr=gpuArray(Policyr);
jeqr=zeros(3,3); jeqr(1,1)=0.6; jeqr(2,1)=0.4;
FnsToEvaluater.earn=@(h,aprime,a,H) H*h;
Data0.earn=[1,1.1,1.2; 0.9,NaN,1.3];
Data0.age=[1,2,3; 2,3,4];
ME0.earn.sigma='sig_y';
simo0.experienceassetu=1;
simo0.aprimeFn=@(h,H,u,alpha) (H+alpha*h)*u;
simo0.n_u=2; simo0.u_grid=[0.9;1.1]; simo0.pi_u=[0.5;0.5];

% the valid baseline runs
LogL=LogLikelihood_FHorz(Data0,ME0,jeqr,Policyr,FnsToEvaluater,Paramsr,n_dr,n_ar,n_zr,N_jr,d_gridr,a_gridr,z_gridr,pi_zr,simo0);
fprintf('Refusals: the valid baseline runs, LogL=%.4f (informational) \n',gather(LogL))

errcases={'no aprimeFn','no n_u','no u_grid','no pi_u','experienceassetu=3','experienceassetu more than length(n_a)', ...
    'grid interpolation layer with no standard endogenous state','experienceasset together with experienceassetu', ...
    'experienceassete','experienceassetz','experienceassetze','experienceassetsemiz','riskyasset','residualasset','inheritanceasset', ...
    'semi-exogenous state'};
errmsgs={'you must define simoptions.aprimeFn','you must define simoptions.n_u','you must define simoptions.u_grid','you must define simoptions.pi_u', ...
    'can be 1 or 2','more than the number of endogenous states','cannot use the grid interpolation layer', ...
    'simoptions.experienceasset is not yet implemented', ...
    'simoptions.experienceassete is not yet implemented','simoptions.experienceassetz is not yet implemented','simoptions.experienceassetze is not yet implemented', ...
    'simoptions.experienceassetsemiz is not yet implemented','simoptions.riskyasset is not yet implemented','simoptions.residualasset is not yet implemented', ...
    'simoptions.inheritanceasset is not yet implemented','semi-exogenous states are not yet implemented'};
for ee=1:length(errcases)
    simo=simo0; n_aee=n_ar;
    switch ee
        case 1
            simo=rmfield(simo,'aprimeFn');
        case 2
            simo=rmfield(simo,'n_u');
        case 3
            simo=rmfield(simo,'u_grid');
        case 4
            simo=rmfield(simo,'pi_u');
        case 5
            simo.experienceassetu=3;
        case 6
            n_aee=3; simo.experienceassetu=2;
        case 7
            n_aee=3; simo.gridinterplayer=1; simo.ngridinterp=3;
        case 8
            simo.experienceasset=1;
        case 9
            simo=struct(); simo.experienceassete=1;
        case 10
            simo=struct(); simo.experienceassetz=1;
        case 11
            simo=struct(); simo.experienceassetze=1;
        case 12
            simo=struct(); simo.experienceassetsemiz=1;
        case 13
            simo=struct(); simo.riskyasset=1;
        case 14
            simo=struct(); simo.residualasset=1;
        case 15
            simo=struct(); simo.inheritanceasset=1;
        case 16
            simo.n_semiz=2;
    end
    errok=0;
    try
        LogLikelihood_FHorz(Data0,ME0,jeqr,Policyr,FnsToEvaluater,Paramsr,n_dr,n_aee,n_zr,N_jr,d_gridr,a_gridr,z_gridr,pi_zr,simo);
    catch err
        errok=contains(err.message,errmsgs{ee});
        if ~errok
            fprintf('   (the error was: %s) \n',err.message);
        end
    end
    fprintf('Refusals (%i) %s errors with the intended message, this should be zero: %i \n',ee,errcases{ee},1-errok);
end

%% EstimateLifeCycleModel_MaximumLikelihood
FnsToEvaluate.earn=@(h,aprime,a,H,z,w) w*H*z*h;
MeasurementError.earn.sigma='sig_y';
Params.sig_y=0.1;
Data.earn=[1,1.1,1.2; 0.9,NaN,1.3];
Data.agej0=[1;2];
estimoptions.verbose=0;
estimoptions.skipestimation=1;
esterrcases={'vfoptions and simoptions experienceassetu differ','experienceassetu with no simoptions.pi_u'};
esterrmsgs={'vfoptions.experienceassetu and simoptions.experienceassetu must be the same','to use experienceassetu you must define simoptions.pi_u'};
for ee=1:length(esterrcases)
    simo=simoptions;
    switch ee
        case 1
            simo.experienceassetu=0;
        case 2
            simo=rmfield(simo,'pi_u');
    end
    errok=0;
    try
        EstimateLifeCycleModel_MaximumLikelihood({'psi'},Data,MeasurementError,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,jequaloneDist,[],FnsToEvaluate,estimoptions,vfoptions,simo);
    catch err
        errok=contains(err.message,esterrmsgs{ee});
        if ~errok
            fprintf('   (the error was: %s) \n',err.message);
        end
    end
    fprintf('Refusals (estimator %i) %s errors with the intended message, this should be zero: %i \n',ee,esterrcases{ee},1-errok);
end

output.nrefusals=length(errcases)+length(esterrcases);
end

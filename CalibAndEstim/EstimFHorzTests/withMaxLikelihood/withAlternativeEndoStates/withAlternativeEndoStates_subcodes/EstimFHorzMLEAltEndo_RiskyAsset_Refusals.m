function output=EstimFHorzMLEAltEndo_RiskyAsset_Refusals(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,ReturnFn,jequaloneDist,vfoptions,simoptions)
% doPart(15): riskyasset inputs that must be refused, each with its intended message.
% LogLikelihood_FHorz: a tiny hand-built risky-asset model (a1 and a2, share d2 and savings d3, no z, N_j=4); every case first
% runs the valid baseline, then changes one thing.
% EstimateLifeCycleModel_MaximumLikelihood: the bank's risky-asset model with the options made inconsistent (it refuses before
% solving anything).
% Each case prints 1-errok, so a case that does NOT error (or errors with a different message) fails.

N_jr=4;
n_dr=[2,2]; d_gridr=[0;1; 0;1];
n_ar=[3,3]; a_gridr=[0;1;2; 0.2;1;2];
n_zr=0; z_gridr=[]; pi_zr=[];
Paramsr.sig_y=0.3; Paramsr.R=1.05; Paramsr.mu=0.5;
Policyr=zeros(3,3,3,N_jr); % share, savings, a1'
for jj=1:N_jr
    for ia2=1:3
        for ia1=1:3
            Policyr(:,ia1,ia2,jj)=[mod(ia1+jj,2)+1; mod(ia1+ia2+jj,2)+1; mod(ia1+jj,3)+1];
        end
    end
end
Policyr=gpuArray(Policyr);
jeqr=zeros(3,3); jeqr(1,1)=0.6; jeqr(2,1)=0.4;
FnsToEvaluater.wealth=@(share,sav,aprime,a1,a2) a1+a2+sav;
Data0.wealth=[1,1.1,1.2; 0.9,NaN,1.3];
Data0.age=[1,2,3; 2,3,4];
ME0.wealth.sigma='sig_y';
simo0.riskyasset=1;
simo0.refine_d=[0,1,1];
simo0.aprimeFn=@(share,sav,u,R,mu) sav*(R+share*mu*u);
simo0.n_u=2; simo0.u_grid=[-0.5;1]; simo0.pi_u=[0.5;0.5];

% the valid baseline runs
LogL=LogLikelihood_FHorz(Data0,ME0,jeqr,Policyr,FnsToEvaluater,Paramsr,n_dr,n_ar,n_zr,N_jr,d_gridr,a_gridr,z_gridr,pi_zr,simo0);
fprintf('RiskyRefusals: the valid baseline runs, LogL=%.4f (informational) \n',gather(LogL))

errcases={'no aprimeFn','no refine_d','no n_u','no u_grid','no pi_u','riskyasset=2','riskyasset together with experienceassetu', ...
    'no decision variables','refine_d not summing to length(n_d)','refine_d with no d2','grid interpolation layer with no standard endogenous state'};
errmsgs={'to use riskyasset you must define simoptions.aprimeFn','to use riskyasset you must define simoptions.refine_d', ...
    'to use riskyasset you must define simoptions.n_u','to use riskyasset you must define simoptions.u_grid','to use riskyasset you must define simoptions.pi_u', ...
    'riskyasset can only be 0 or 1','cannot be used together with an experience asset', ...
    'riskyasset needs decision variables','simoptions.refine_d must be','simoptions.refine_d must be','with riskyasset when there is no standard endogenous state'};
for ee=1:length(errcases)
    simo=simo0; n_aee=n_ar; n_dee=n_dr;
    switch ee
        case 1
            simo=rmfield(simo,'aprimeFn');
        case 2
            simo=rmfield(simo,'refine_d');
        case 3
            simo=rmfield(simo,'n_u');
        case 4
            simo=rmfield(simo,'u_grid');
        case 5
            simo=rmfield(simo,'pi_u');
        case 6
            simo.riskyasset=2;
        case 7
            simo.experienceassetu=1;
        case 8
            n_dee=0;
        case 9
            simo.refine_d=[1,1,1];
        case 10
            simo.refine_d=[1,0,1];
        case 11
            n_aee=3; simo.gridinterplayer=1; simo.ngridinterp=3;
    end
    errok=0;
    try
        LogLikelihood_FHorz(Data0,ME0,jeqr,Policyr,FnsToEvaluater,Paramsr,n_dee,n_aee,n_zr,N_jr,d_gridr,a_gridr,z_gridr,pi_zr,simo);
    catch err
        errok=contains(err.message,errmsgs{ee});
        if ~errok
            fprintf('   (the error was: %s) \n',err.message);
        end
    end
    fprintf('RiskyRefusals (%i) %s errors with the intended message, this should be zero: %i \n',ee,errcases{ee},1-errok);
end

%% EstimateLifeCycleModel_MaximumLikelihood
FnsToEvaluate.earn=@(h,share,sav,a1prime,a1,a2,z,w) w*z*h;
MeasurementError.earn.sigma='sig_y';
Params.sig_y=0.1;
Data.earn=[1,1.1,1.2; 0.9,NaN,1.3];
Data.agej0=[1;2];
estimoptions.verbose=0;
estimoptions.skipestimation=1;
esterrcases={'vfoptions and simoptions riskyasset differ','refine_d differs between vfoptions and simoptions','riskyasset with no simoptions.pi_u','riskyasset with no vfoptions.refine_d'};
esterrmsgs={'vfoptions.riskyasset and simoptions.riskyasset must be the same','vfoptions.refine_d and simoptions.refine_d must be the same', ...
    'to use riskyasset you must define simoptions.pi_u','to use riskyasset you must define vfoptions.refine_d'};
for ee=1:length(esterrcases)
    simo=simoptions; vfo=vfoptions;
    switch ee
        case 1
            simo.riskyasset=0;
        case 2
            simo.refine_d=[0,2,1];
        case 3
            simo=rmfield(simo,'pi_u');
        case 4
            vfo=rmfield(vfo,'refine_d');
    end
    errok=0;
    try
        EstimateLifeCycleModel_MaximumLikelihood({'psi'},Data,MeasurementError,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,jequaloneDist,[],FnsToEvaluate,estimoptions,vfo,simo);
    catch err
        errok=contains(err.message,esterrmsgs{ee});
        if ~errok
            fprintf('   (the error was: %s) \n',err.message);
        end
    end
    fprintf('RiskyRefusals (estimator %i) %s errors with the intended message, this should be zero: %i \n',ee,esterrcases{ee},1-errok);
end

output.nrefusals=length(errcases)+length(esterrcases);
end

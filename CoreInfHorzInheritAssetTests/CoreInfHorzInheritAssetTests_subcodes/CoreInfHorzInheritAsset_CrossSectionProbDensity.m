function output=CoreInfHorzInheritAsset_CrossSectionProbDensity(n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,vfoptionsbaseline,simoptionsbaseline)
% EvalFnOnAgentDist_CrossSectionCovarCorr_InfHorz and EvalFnOnAgentDist_ProbDensityFn_InfHorz with an
% inheritance asset.
%
% WHY. Neither command has an inheritanceasset branch: both only default the option and then go through
% PolicyInd2Val_InfHorz, which handles the inheritance asset (Policy holds only d). Neither needs a
% transition, so a' (which depends on z') never enters. They should therefore just work, but nothing
% had ever run them with an inheritance asset. CoreInfHorzTests calls both on every plain tier, but
% CrossSectionCovarCorr is only compared, unchecked, against a simulated correlation, and the output of
% ProbDensityFn is never read.
%
% WHAT THE TWO COMMANDS RETURN
%   CrossSectionCovarCorr: per function Mean and StdDeviation; per pair CovarianceWith/CorrelationWith,
%     also as the full CovarianceMatrix/CorrelationMatrix (diagonal StdDeviation^2 and 1); the same under
%     each simoptions.conditionalrestrictions on the restricted distribution normalised to mass one,
%     plus its RestrictedSampleMass.
%   ProbDensityFn: per function, Values.*Dist normalised to sum to one (each state's share of the
%     total), with NaN set to zero, shaped [n_a,n_z].
%
% TWO BLOCKS (the same two models as doPart(4))
%  (i)   The de-risked inheritance asset (aprimeFn returns d2, d2_grid equal to a_grid) is the plain
%        one-asset model with d2 renamed, so every output of both commands must equal the plain model's,
%        including a conditional restriction (z>=1).
%  (ii)  The estate-tax model, against the same statistics computed here by hand from the agent
%        distribution and from function values built from the Policy indexes (not from
%        PolicyInd2Val_InfHorz), so a wrong d2 value from PolicyInd2Val would show. Run under the
%        stationary distribution and under a uniform one: the stationary mass sits mostly at a=0,
%        where savings is almost always zero, and the uniform one puts mass on the states that save.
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

ReturnFn=@(d1,d2,a,z,r,w,sigma,eta,varphi) ReturnFn_d1d2_a_z(d1,d2,a,z,r,w,sigma,eta,varphi);
ReturnFn_plain=@(d1,aprime,a,z,r,w,sigma,eta,varphi) ReturnFn_plain_d1_aprime_a_z(d1,aprime,a,z,r,w,sigma,eta,varphi);

fnnames={'assets','earnings','savings'};
nF=length(fnnames);

%% ===== (i) de-risked inheritance asset vs plain one-asset model =====
fprintf('\n----- (i) CrossSectionCovarCorr and ProbDensityFn: de-risked inheritance asset vs plain one-asset model ----- \n')
n_d_x=[n_d1,N_a];
d_grid_x=[d1_grid; a_gridg];
aprimeFn_x=@(d2,z,zprime,inheritrisk) d2+0*inheritrisk*(z-zprime); % ignores the shock transition

FnsToEvaluate_x.assets=@(d1,d2,a,z) a;
FnsToEvaluate_x.earnings=@(d1,d2,a,z,w) w*z*d1;
FnsToEvaluate_x.savings=@(d1,d2,a,z) d2;
FnsToEvaluate_plain.assets=@(d1,aprime,a,z) a;
FnsToEvaluate_plain.earnings=@(d1,aprime,a,z,w) w*z*d1;
FnsToEvaluate_plain.savings=@(d1,aprime,a,z) aprime;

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
PDFx=EvalFnOnAgentDist_ProbDensityFn_InfHorz(StationaryDistx,Policyx,FnsToEvaluate_x,Params,[],n_d_x,n_a,n_z,d_grid_x,a_grid,z_grid,so_x);
so_x.conditionalrestrictions=CondlRest_x;
CSx=EvalFnOnAgentDist_CrossSectionCovarCorr_InfHorz(StationaryDistx,Policyx,FnsToEvaluate_x,Params,[],n_d_x,n_a,n_z,d_grid_x,a_grid,z_grid,so_x);

[~,Policyp]=ValueFnIter_InfHorz(n_d1,n_a,n_z,d1_grid,a_grid,z_grid,pi_z,ReturnFn_plain,Params,DiscountFactorParamNames,[],struct());
so_p=struct();
StationaryDistp=StationaryDist_InfHorz(Policyp,n_d1,n_a,n_z,pi_z,so_p,Params,[]);
PDFp=EvalFnOnAgentDist_ProbDensityFn_InfHorz(StationaryDistp,Policyp,FnsToEvaluate_plain,Params,[],n_d1,n_a,n_z,d1_grid,a_grid,z_grid,so_p);
so_p.conditionalrestrictions=CondlRest_plain;
CSp=EvalFnOnAgentDist_CrossSectionCovarCorr_InfHorz(StationaryDistp,Policyp,FnsToEvaluate_plain,Params,[],n_d1,n_a,n_z,d1_grid,a_grid,z_grid,so_p);

fprintf('(i) AgentDist, this should be zero: %.3e \n',max(abs(gather(StationaryDistx(:))-gather(StationaryDistp(:)))))
for ff=1:nF
    fn=fnnames{ff};
    fprintf('(i) CrossSection %s, Mean and StdDeviation, these should be zero: %.3e %.3e \n',fn, ...
        abs(gather(CSx.(fn).Mean)-gather(CSp.(fn).Mean)),abs(gather(CSx.(fn).StdDeviation)-gather(CSp.(fn).StdDeviation)))
    fprintf('(i) CrossSection highz %s, Mean and StdDeviation, these should be zero: %.3e %.3e \n',fn, ...
        abs(gather(CSx.highz.(fn).Mean)-gather(CSp.highz.(fn).Mean)),abs(gather(CSx.highz.(fn).StdDeviation)-gather(CSp.highz.(fn).StdDeviation)))
    fprintf('(i) ProbDensityFn %s, this should be zero: %.3e \n',fn,max(abs(reshape(gather(PDFx.(fn)),[],1)-reshape(gather(PDFp.(fn)),[],1))))
end
% The matrices hold every pair (and the diagonal), so one comparison each covers CovarianceWith/CorrelationWith
% for all pairs; the NaN census first, since max(abs()) ignores NaN
fprintf('(i) CrossSection matrices, NaN entries, this should be zero: %i \n', ...
    sum(isnan(gather(CSx.CovarianceMatrix(:))))+sum(isnan(gather(CSx.CorrelationMatrix(:))))+sum(isnan(gather(CSx.highz.CovarianceMatrix(:))))+sum(isnan(gather(CSx.highz.CorrelationMatrix(:)))))
fprintf('(i) CrossSection CovarianceMatrix and CorrelationMatrix, these should be zero: %.3e %.3e \n', ...
    max(abs(gather(CSx.CovarianceMatrix(:))-gather(CSp.CovarianceMatrix(:)))),max(abs(gather(CSx.CorrelationMatrix(:))-gather(CSp.CorrelationMatrix(:)))))
fprintf('(i) CrossSection highz CovarianceMatrix and CorrelationMatrix, these should be zero: %.3e %.3e \n', ...
    max(abs(gather(CSx.highz.CovarianceMatrix(:))-gather(CSp.highz.CovarianceMatrix(:)))),max(abs(gather(CSx.highz.CorrelationMatrix(:))-gather(CSp.highz.CorrelationMatrix(:)))))
fprintf('(i) CrossSection highz RestrictedSampleMass, this should be zero: %.3e \n',abs(gather(CSx.highz.RestrictedSampleMass)-gather(CSp.highz.RestrictedSampleMass)))
fprintf('(i) CrossSection highz RestrictedSampleMass, this should NOT be zero: %.3e \n',gather(CSp.highz.RestrictedSampleMass))
fprintf('    (CorrelationWith, assets with savings: %.6f; earnings with assets: %.6f) \n',gather(CSp.assets.CorrelationWith.savings),gather(CSp.earnings.CorrelationWith.assets))


%% ===== (ii) estate-tax model, against the same statistics computed by hand =====
fprintf('\n----- (ii) CrossSectionCovarCorr and ProbDensityFn: inheritance asset with an estate tax vs by hand ----- \n')
Params2=Params;
Params2.estatetax=0.4;
Params2.estateexempt=0.25;
aprimeFn_tax=@(d2,z,zprime,inheritrisk,estatetax,estateexempt) (d2-estatetax*max(d2-estateexempt,0)*double(zprime<z))*(zprime/z)^inheritrisk;

FnsToEvaluate.assets=@(d1,d2,a,z) a;
FnsToEvaluate.earnings=@(d1,d2,a,z,w) w*z*d1;
FnsToEvaluate.savings=@(d1,d2,a,z) d2;
CondlRest.highz=@(d1,d2,a,z) (z>=1);

vf2=vfoptionsbaseline;
vf2.aprimeFn=aprimeFn_tax;
[~,Policy2]=ValueFnIter_InfHorz(n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params2,DiscountFactorParamNames,[],vf2);
so2=simoptionsbaseline;
so2.aprimeFn=aprimeFn_tax;
StationaryDist2=StationaryDist_InfHorz(Policy2,n_d,n_a,n_z,pi_z,so2,Params2,[]);
so2cs=so2;
so2cs.conditionalrestrictions=CondlRest;

% The function values on the states, by hand from the Policy indexes
Policy2g=gather(Policy2);
d1ind=reshape(Policy2g(1,:,:),[N_a,N_z]);
d2ind=reshape(Policy2g(2,:,:),[N_a,N_z]);
Xvals=zeros(N_s,nF);
Xvals(:,1)=repmat(a_gridg,N_z,1); % assets
Xvals(:,2)=reshape(Params2.w*repmat(z_gridg',N_a,1).*reshape(d1_grid(d1ind(:)),[N_a,N_z]),[N_s,1]); % earnings
Xvals(:,3)=reshape(d2_grid(d2ind(:)),[N_s,1]); % savings (the bequest d2)
highzmask=reshape(repmat((z_gridg'>=1),N_a,1),[N_s,1]); % the restriction, by hand

distnames={'stationary','uniform'};
for dd_c=1:2
    if dd_c==1
        DistUse=reshape(gather(StationaryDist2),[N_s,1]);
    else
        DistUse=ones(N_s,1)/N_s;
    end
    lab=['(ii) ',distnames{dd_c}];
    fprintf('  --- %s agent distribution --- \n',distnames{dd_c})
    DistUse_gpu=gpuArray(reshape(DistUse,[N_a,N_z]));
    CS2=EvalFnOnAgentDist_CrossSectionCovarCorr_InfHorz(DistUse_gpu,Policy2,FnsToEvaluate,Params2,[],n_d,n_a,n_z,d_grid,a_grid,z_grid,so2cs);
    PDF2=EvalFnOnAgentDist_ProbDensityFn_InfHorz(DistUse_gpu,Policy2,FnsToEvaluate,Params2,[],n_d,n_a,n_z,d_grid,a_grid,z_grid,so2);

    % By hand, unrestricted and restricted (the restricted distribution normalised to mass one)
    massr=DistUse'*highzmask;
    for pp=1:2
        if pp==1
            PageDist=DistUse;
            CSuse=CS2;
            plab=lab;
        else
            PageDist=DistUse.*highzmask/massr;
            CSuse=CS2.highz;
            plab=[lab,' highz'];
        end
        m=PageDist'*Xvals; % 1 x nF
        Xc=Xvals-m;
        CovM=Xc'*(PageDist.*Xc); % nF x nF
        sd=sqrt(diag(CovM)); % nF x 1
        CorrM=CovM./(sd*sd');
        for ff=1:nF
            fn=fnnames{ff};
            fprintf([plab,' CrossSection %s, Mean and StdDeviation, these should be zero: %.3e %.3e \n'],fn, ...
                abs(gather(CSuse.(fn).Mean)-m(ff)),abs(gather(CSuse.(fn).StdDeviation)-sd(ff)))
        end
        fprintf([plab,' CrossSection matrices, NaN entries, this should be zero: %i \n'], ...
            sum(isnan(gather(CSuse.CovarianceMatrix(:))))+sum(isnan(gather(CSuse.CorrelationMatrix(:)))))
        fprintf([plab,' CrossSection CovarianceMatrix and CorrelationMatrix, these should be zero: %.3e %.3e \n'], ...
            max(abs(gather(CSuse.CovarianceMatrix(:))-CovM(:))),max(abs(gather(CSuse.CorrelationMatrix(:))-CorrM(:))))
        % The named pairs are the same numbers as the matrices; check one pair each way, so that the mirror is read too
        fprintf([plab,' CrossSection CorrelationWith, assets with savings and savings with assets, these should be zero: %.3e %.3e \n'], ...
            abs(gather(CSuse.assets.CorrelationWith.savings)-CorrM(1,3)),abs(gather(CSuse.savings.CorrelationWith.assets)-CorrM(3,1)))
    end
    fprintf([lab,' CrossSection highz RestrictedSampleMass, this should be zero: %.3e \n'],abs(gather(CS2.highz.RestrictedSampleMass)-massr))
    % savings is where a wrong d2 value would show; it has to vary, or its checks are vacuous. Under the
    % stationary distribution it barely does (almost no one saves), so the check is held to the uniform one.
    if dd_c==1
        fprintf('    (savings StdDeviation under the stationary distribution: %.3e) \n',sqrt(DistUse'*((Xvals(:,3)-DistUse'*Xvals(:,3)).^2)))
    else
        fprintf([lab,' savings StdDeviation, this should NOT be zero: %.3e \n'],sqrt(DistUse'*((Xvals(:,3)-DistUse'*Xvals(:,3)).^2)))
    end
    fprintf('    (CorrelationWith, assets with savings: %.6f; earnings with assets: %.6f) \n',CorrM(1,3),CorrM(2,1))

    for ff=1:nF
        fn=fnnames{ff};
        pdfhand=Xvals(:,ff).*DistUse;
        pdfhand=pdfhand/sum(pdfhand);
        pdfhand(isnan(pdfhand))=0;
        pdftk=reshape(gather(PDF2.(fn)),[],1);
        fprintf([lab,' ProbDensityFn %s, sums to one and matches by hand, these should be zero: %.3e %.3e \n'],fn,abs(sum(pdftk)-1),max(abs(pdftk-pdfhand)))
    end
end

%%
output=struct();

end

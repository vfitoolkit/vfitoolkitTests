function output=CoreFHorzPType2L_Options(n_a,n_z,N_j,a_grid,z_grid,pi_z,Params,Names_i,N_i,TopPTypeDistParamNames,PTypeDistParamNames,AgeWeightParamNames)
% PType2L stats options:
% - simoptions.groupptypesforstats=0: the population stats unchanged, the top-type stats absent (AggVars used to report a
%   population Mean of zero here, and AllStats/LifeCycleProfiles used to error)
% - simoptions.grouptopptypesforstats=0: the top-type stats unchanged, the population stats absent
% - a whichstats subset, vs the six-type one-layer model with the same whichstats
% - simoptions.ptypestorecpu=1, vs the default
% - a function defined for one top type only (a structure with a field for that top type)
% - the refused options, as a set

n_d=0;
d_grid=[];
DiscountFactorParamNames={'beta'};
N_topi=length(Names_i);

ReturnFn=@(aprime,a,z,r,w,kappa_j,alpha_i,sigma,agej,Jr,pension) ...
    ReturnFn_nod_z_noe_nosemiz(aprime,a,z,r,w,alpha_i*kappa_j,sigma,agej,Jr,pension);
FnsToEvaluate.assets=@(aprime,a,z) a;
FnsToEvaluate.earnings=@(aprime,a,z,w,kappa_j,alpha_i) w*alpha_i*kappa_j*z;
FnNames=fieldnames(FnsToEvaluate);

jequaloneDist=zeros(n_a,n_z,'gpuArray');
jequaloneDist(1,ceil(n_z/2))=1;

vfoptions=struct();
simoptions=struct();
simoptionsR=struct();
simoptionsR.conditionalrestrictions.working=@(aprime,a,z,agej,Jr) (agej<Jr);

bottomnames={'ptype001','ptype002','ptype003'};
statnames={'Mean','Median','RatioMeanToMedian','Variance','StdDeviation','LorenzCurve','Gini','Minimum','Maximum','QuantileCutoffs','QuantileMeans','MoreInequality'};

%% PType2L, and the default stats
[~,Policy2]=ValueFnIter_FHorz_PType2L(n_d,n_a,n_z,N_j,Names_i,N_i,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,vfoptions);
Dist2=StationaryDist_FHorz_PType2L(jequaloneDist,AgeWeightParamNames,TopPTypeDistParamNames,PTypeDistParamNames,Policy2,n_d,n_a,n_z,N_j,Names_i,N_i,pi_z,Params,simoptions);
AggVars2=EvalFnOnAgentDist_AggVars_FHorz_PType2L(Dist2,Policy2,FnsToEvaluate,Params,n_d,n_a,n_z,N_j,Names_i,N_i,d_grid,a_grid,z_grid,simoptions);
AllStats2=EvalFnOnAgentDist_AllStats_FHorz_PType2L(Dist2,Policy2,FnsToEvaluate,Params,n_d,n_a,n_z,N_j,Names_i,N_i,d_grid,a_grid,z_grid,simoptionsR);
LCP2=LifeCycleProfiles_FHorz_PType2L(Dist2,Policy2,FnsToEvaluate,Params,n_d,n_a,n_z,N_j,Names_i,N_i,d_grid,a_grid,z_grid,simoptionsR);

%% The option runs
% Each run's output goes into a list of {label, run output, default output, which levels must be absent} and is compared
% below: every level that is present must equal the default run, and the absent level must have no statistic.
simoptionsG0=simoptionsR; simoptionsG0.groupptypesforstats=0;
simoptionsT0=simoptionsR; simoptionsT0.grouptopptypesforstats=0;
simoptionsCPU=simoptionsR; simoptionsCPU.ptypestorecpu=1;
simoptionsAG0=simoptions; simoptionsAG0.groupptypesforstats=0;
simoptionsAT0=simoptions; simoptionsAT0.grouptopptypesforstats=0;
runs=cell(0,4);
runs(end+1,:)={'AggVars, groupptypesforstats=0',EvalFnOnAgentDist_AggVars_FHorz_PType2L(Dist2,Policy2,FnsToEvaluate,Params,n_d,n_a,n_z,N_j,Names_i,N_i,d_grid,a_grid,z_grid,simoptionsAG0),AggVars2,2};
runs(end+1,:)={'AggVars, grouptopptypesforstats=0',EvalFnOnAgentDist_AggVars_FHorz_PType2L(Dist2,Policy2,FnsToEvaluate,Params,n_d,n_a,n_z,N_j,Names_i,N_i,d_grid,a_grid,z_grid,simoptionsAT0),AggVars2,1};
runs(end+1,:)={'AllStats, groupptypesforstats=0',EvalFnOnAgentDist_AllStats_FHorz_PType2L(Dist2,Policy2,FnsToEvaluate,Params,n_d,n_a,n_z,N_j,Names_i,N_i,d_grid,a_grid,z_grid,simoptionsG0),AllStats2,2};
runs(end+1,:)={'AllStats, grouptopptypesforstats=0',EvalFnOnAgentDist_AllStats_FHorz_PType2L(Dist2,Policy2,FnsToEvaluate,Params,n_d,n_a,n_z,N_j,Names_i,N_i,d_grid,a_grid,z_grid,simoptionsT0),AllStats2,1};
runs(end+1,:)={'AllStats, ptypestorecpu=1',EvalFnOnAgentDist_AllStats_FHorz_PType2L(Dist2,Policy2,FnsToEvaluate,Params,n_d,n_a,n_z,N_j,Names_i,N_i,d_grid,a_grid,z_grid,simoptionsCPU),AllStats2,0};
runs(end+1,:)={'LifeCycleProfiles, groupptypesforstats=0',LifeCycleProfiles_FHorz_PType2L(Dist2,Policy2,FnsToEvaluate,Params,n_d,n_a,n_z,N_j,Names_i,N_i,d_grid,a_grid,z_grid,simoptionsG0),LCP2,2};
runs(end+1,:)={'LifeCycleProfiles, grouptopptypesforstats=0',LifeCycleProfiles_FHorz_PType2L(Dist2,Policy2,FnsToEvaluate,Params,n_d,n_a,n_z,N_j,Names_i,N_i,d_grid,a_grid,z_grid,simoptionsT0),LCP2,1};
runs(end+1,:)={'LifeCycleProfiles, ptypestorecpu=1',LifeCycleProfiles_FHorz_PType2L(Dist2,Policy2,FnsToEvaluate,Params,n_d,n_a,n_z,N_j,Names_i,N_i,d_grid,a_grid,z_grid,simoptionsCPU),LCP2,0};

for rr=1:size(runs,1)
    for pg=1:2 % unrestricted, restricted (AggVars has no restrictions)
        if pg==2 && strncmp(runs{rr,1},'AggVars',7)
            continue
        end
        for ff=1:length(FnNames)
            fn=FnNames{ff};
            if pg==1
                SR=runs{rr,2}.(fn); SD=runs{rr,3}.(fn); pgstr='';
            else
                SR=runs{rr,2}.working.(fn); SD=runs{rr,3}.working.(fn); pgstr=' working';
            end
            % The levels: 1 population, 2 each top type, 3 each (top,bottom) type
            for lvl=1:3
                if lvl==1
                    nslots=1;
                elseif lvl==2
                    nslots=N_topi;
                else
                    nslots=N_topi*N_i;
                end
                for slot=1:nslots
                    if lvl==1
                        A=SR; B=SD; lstr='population';
                    elseif lvl==2
                        A=SR.(Names_i{slot}); B=SD.(Names_i{slot}); lstr=Names_i{slot};
                    else
                        ii_top=ceil(slot/N_i); ii=slot-(ii_top-1)*N_i;
                        A=SR.(Names_i{ii_top}).(bottomnames{ii}); B=SD.(Names_i{ii_top}).(bottomnames{ii}); lstr=[Names_i{ii_top},'.',bottomnames{ii}];
                    end
                    nA=0; nB=0; maxdiff=0;
                    for ss=1:length(statnames)
                        if isfield(A,statnames{ss})
                            nA=nA+1;
                        end
                        if isfield(B,statnames{ss})
                            nB=nB+1;
                        end
                        if isfield(A,statnames{ss}) && isfield(B,statnames{ss})
                            if strcmp(statnames{ss},'MoreInequality')
                                subnames=fieldnames(B.MoreInequality);
                                for s2=1:length(subnames)
                                    a=gather(A.MoreInequality.(subnames{s2})); b=gather(B.MoreInequality.(subnames{s2}));
                                    d=abs(a-b); d(isnan(a) & isnan(b))=0; d(isnan(a)~=isnan(b))=Inf;
                                    maxdiff=max(maxdiff,max(d(:)));
                                end
                            else
                                a=gather(A.(statnames{ss})); b=gather(B.(statnames{ss}));
                                if isequal(size(a),size(b))
                                    d=abs(a-b); d(isnan(a) & isnan(b))=0; d(isnan(a)~=isnan(b))=Inf;
                                    maxdiff=max(maxdiff,max(d(:)));
                                else
                                    maxdiff=Inf;
                                end
                            end
                        end
                    end
                    if lvl==runs{rr,4} % this level must be absent
                        fprintf('%s,%s %s, %s: statistics reported at a switched-off level, this should be zero: %i \n',runs{rr,1},pgstr,fn,lstr,nA)
                    else
                        fprintf('%s,%s %s, %s: vs the default run, this should be zero: %.3e \n',runs{rr,1},pgstr,fn,lstr,maxdiff)
                        fprintf('%s,%s %s, %s: statistics in one run but not the other, this should be zero: %i \n',runs{rr,1},pgstr,fn,lstr,abs(nA-nB))
                        fprintf('%s,%s %s, %s: no statistic compared, this should be zero: %i \n',runs{rr,1},pgstr,fn,lstr,nB==0)
                    end
                end
            end
        end
    end
end
% The restricted sample masses do not depend on these options
fprintf('AllStats, groupptypesforstats=0, RestrictedSampleMass population, this should be zero: %.3e \n',abs(runs{3,2}.working.RestrictedSampleMass.TotalAllPTypes-AllStats2.working.RestrictedSampleMass.TotalAllPTypes))
fprintf('LifeCycleProfiles, ptypestorecpu=1, RestrictedSampleMass ByAge, this should be zero: %.3e \n',gather(max(abs(runs{8,2}.working.RestrictedSampleMass.ByAge(:)-LCP2.working.RestrictedSampleMass.ByAge(:)))))

%% A whichstats subset vs the six-type one-layer model with the same whichstats
% StdDeviation without the Mean (the pooled StdDeviation needs the type Means), Gini without the Lorenz curve (3), quantiles
simoptionsWS=simoptionsR;
simoptionsWS.whichstats=[0,1,1,3,0,1,0];
AllStats2ws=EvalFnOnAgentDist_AllStats_FHorz_PType2L(Dist2,Policy2,FnsToEvaluate,Params,n_d,n_a,n_z,N_j,Names_i,N_i,d_grid,a_grid,z_grid,simoptionsWS);
LCP2ws=LifeCycleProfiles_FHorz_PType2L(Dist2,Policy2,FnsToEvaluate,Params,n_d,n_a,n_z,N_j,Names_i,N_i,d_grid,a_grid,z_grid,simoptionsWS);

Names6=cell(1,N_topi*N_i);
Params6=Params;
Params6=rmfield(Params6,{'beta','alpha_i','mewj','alphadist','betadist'});
Params6.beta=struct();
Params6.mewj=struct();
Params6.alpha_i=zeros(1,N_topi*N_i);
Params6.ptw6=zeros(N_topi*N_i,1);
kk=0;
for ii_top=1:N_topi
    for ii=1:N_i
        kk=kk+1;
        Names6{kk}=[Names_i{ii_top},'_a',num2str(ii)];
        Params6.beta.(Names6{kk})=Params.beta.(Names_i{ii_top});
        Params6.mewj.(Names6{kk})=Params.mewj.(Names_i{ii_top});
        Params6.alpha_i(kk)=Params.alpha_i.(Names_i{ii_top})(ii);
        Params6.ptw6(kk)=Params.betadist(ii_top)*Params.alphadist.(Names_i{ii_top})(ii);
    end
end
[~,Policy6]=ValueFnIter_Case1_FHorz_PType(n_d,n_a,n_z,N_j,Names6,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params6,DiscountFactorParamNames,vfoptions);
Dist6=StationaryDist_Case1_FHorz_PType(jequaloneDist,AgeWeightParamNames,{'ptw6'},Policy6,n_d,n_a,n_z,N_j,Names6,pi_z,Params6,simoptions);
AllStats6ws=EvalFnOnAgentDist_AllStats_FHorz_Case1_PType(Dist6,Policy6,FnsToEvaluate,Params6,n_d,n_a,n_z,N_j,Names6,d_grid,a_grid,z_grid,simoptionsWS);
LCP6ws=LifeCycleProfiles_FHorz_Case1_PType(Dist6,Policy6,FnsToEvaluate,Params6,n_d,n_a,n_z,N_j,Names6,d_grid,a_grid,z_grid,simoptionsWS);

for cc=1:4
    if cc==1
        S2=AllStats2ws; S6=AllStats6ws; cmd='AllStats whichstats subset';
    elseif cc==2
        S2=AllStats2ws.working; S6=AllStats6ws.working; cmd='AllStats whichstats subset, working';
    elseif cc==3
        S2=LCP2ws; S6=LCP6ws; cmd='LifeCycleProfiles whichstats subset';
    else
        S2=LCP2ws.working; S6=LCP6ws.working; cmd='LifeCycleProfiles whichstats subset, working';
    end
    for ff=1:length(FnNames)
        fn=FnNames{ff};
        for slot=0:(N_topi*N_i) % 0 is the population, then each (top,bottom) type
            if slot==0
                A=S2.(fn); B=S6.(fn); lstr='population';
            else
                ii_top=ceil(slot/N_i); ii=slot-(ii_top-1)*N_i;
                A=S2.(fn).(Names_i{ii_top}).(bottomnames{ii}); B=S6.(fn).(Names6{slot}); lstr=[Names_i{ii_top},'.',bottomnames{ii}];
            end
            nA=0; nB=0; nboth=0; maxdiff=0;
            for ss=1:length(statnames)
                if isfield(A,statnames{ss})
                    nA=nA+1;
                end
                if isfield(B,statnames{ss})
                    nB=nB+1;
                end
                if isfield(A,statnames{ss}) && isfield(B,statnames{ss}) && ~strcmp(statnames{ss},'MoreInequality')
                    a=gather(A.(statnames{ss})); b=gather(B.(statnames{ss}));
                    if isequal(size(a),size(b))
                        d=abs(a-b); d(isnan(a) & isnan(b))=0; d(isnan(a)~=isnan(b))=Inf;
                        maxdiff=max(maxdiff,max(d(:)));
                        nboth=nboth+1;
                    else
                        maxdiff=Inf;
                    end
                end
            end
            fprintf('%s %s, %s: vs six-type, this should be zero: %.3e \n',cmd,fn,lstr,maxdiff)
            fprintf('%s %s, %s: statistics in one but not the other, this should be zero: %i \n',cmd,fn,lstr,abs(nA-nB))
            fprintf('%s %s, %s: no statistic compared, this should be zero: %i \n',cmd,fn,lstr,nboth==0)
        end
    end
end
% The subset is a subset: no Lorenz curve, no Mean and so no RatioMeanToMedian at the population level (Minimum and Maximum are
% reported whenever the quantile cutoffs are, as their end points, so they are not part of this check)
fprintf('AllStats whichstats subset: population LorenzCurve, Mean or RatioMeanToMedian reported, this should be zero: %i \n',isfield(AllStats2ws.assets,'LorenzCurve')+isfield(AllStats2ws.assets,'RatioMeanToMedian')+isfield(AllStats2ws.assets,'Mean'))
fprintf('LifeCycleProfiles whichstats subset: population LorenzCurve, Mean or RatioMeanToMedian reported, this should be zero: %i \n',isfield(LCP2ws.assets,'LorenzCurve')+isfield(LCP2ws.assets,'RatioMeanToMedian')+isfield(LCP2ws.assets,'Mean'))

%% A function defined for one top type only
% The population of that function is the patient types, so its population stats are its patient stats (AllStats and
% LifeCycleProfiles are conditional on the types the function applies to); AggVars counts the impatient types as zero, so
% its population Mean is betadist(patient) times its patient Mean. And it equals earnings for the patient types.
FnsToEvaluateP.earnings=FnsToEvaluate.earnings;
FnsToEvaluateP.patientearnings.patient=@(aprime,a,z,w,kappa_j,alpha_i) w*alpha_i*kappa_j*z;
AggVarsP=EvalFnOnAgentDist_AggVars_FHorz_PType2L(Dist2,Policy2,FnsToEvaluateP,Params,n_d,n_a,n_z,N_j,Names_i,N_i,d_grid,a_grid,z_grid,simoptions);
AllStatsP=EvalFnOnAgentDist_AllStats_FHorz_PType2L(Dist2,Policy2,FnsToEvaluateP,Params,n_d,n_a,n_z,N_j,Names_i,N_i,d_grid,a_grid,z_grid,simoptions);
LCPP=LifeCycleProfiles_FHorz_PType2L(Dist2,Policy2,FnsToEvaluateP,Params,n_d,n_a,n_z,N_j,Names_i,N_i,d_grid,a_grid,z_grid,simoptions);
fprintf('Function for one top type: AggVars patient Mean vs earnings, this should be zero: %.3e \n',abs(AggVarsP.patientearnings.patient.Mean-AggVarsP.earnings.patient.Mean))
fprintf('Function for one top type: AggVars impatient Mean, this should be zero: %.3e \n',abs(AggVarsP.patientearnings.impatient.Mean))
fprintf('Function for one top type: AggVars population Mean vs betadist*patient Mean, this should be zero: %.3e \n',abs(AggVarsP.patientearnings.Mean-Params.betadist(1)*AggVarsP.earnings.patient.Mean))
for cc=1:2
    if cc==1
        SP=AllStatsP; cmd='AllStats';
    else
        SP=LCPP; cmd='LifeCycleProfiles';
    end
    nboth=0; maxdiffpop=0; maxdiffearn=0;
    for ss=1:length(statnames)
        if isfield(SP.patientearnings,statnames{ss}) && ~strcmp(statnames{ss},'MoreInequality')
            a=gather(SP.patientearnings.(statnames{ss}));
            b=gather(SP.patientearnings.patient.(statnames{ss}));
            c=gather(SP.earnings.patient.(statnames{ss}));
            d=abs(a-b); d(isnan(a) & isnan(b))=0; d(isnan(a)~=isnan(b))=Inf;
            maxdiffpop=max(maxdiffpop,max(d(:)));
            d=abs(b-c); d(isnan(b) & isnan(c))=0; d(isnan(b)~=isnan(c))=Inf;
            maxdiffearn=max(maxdiffearn,max(d(:)));
            nboth=nboth+1;
        end
    end
    fprintf('Function for one top type: %s population vs patient, over %i statistics, this should be zero: %.3e \n',cmd,nboth,maxdiffpop)
    fprintf('Function for one top type: %s patient vs earnings patient, over %i statistics, this should be zero: %.3e \n',cmd,nboth,maxdiffearn)
    fprintf('Function for one top type: %s no statistic compared, this should be zero: %i \n',cmd,nboth==0)
    fprintf('Function for one top type: %s impatient stats reported, this should be zero: %i \n',cmd,isfield(SP.patientearnings,'impatient'))
end
% Discriminator: the population stats of earnings (both top types) differ from those of patientearnings
fprintf('Function for one top type: AllStats population Gini, earnings vs patientearnings, this should NOT be zero: %.3e \n',gather(abs(AllStatsP.earnings.Gini-AllStatsP.patientearnings.Gini)))

%% The refused options, as a set
refusals=cell(0,3); % {label, command (1 AllStats, 2 LifeCycleProfiles), {simoptions field, value, expected message}}
refusals(end+1,:)={'AllStats groupusingtdigest=1',1,{'groupusingtdigest',1,'simoptions.groupusingtdigest=1 is not implemented with two layers of permanent types'}};
refusals(end+1,:)={'AllStats whichcombos',1,{'whichcombos',ones(2,1),'simoptions.whichcombos is not implemented with two layers of permanent types'}};
refusals(end+1,:)={'AllStats per-combination whichstats',1,{'whichstats',ones(2,7),'simoptions.whichstats must be a 1x7 vector with two layers of permanent types'}};
refusals(end+1,:)={'LifeCycleProfiles groupusingtdigest=1',2,{'groupusingtdigest',1,'simoptions.groupusingtdigest=1 is not implemented with two layers of permanent types'}};
refusals(end+1,:)={'LifeCycleProfiles whichcombos',2,{'whichcombos',ones(2,N_j),'simoptions.whichcombos is not implemented with two layers of permanent types'}};
refusals(end+1,:)={'LifeCycleProfiles per-combination whichstats',2,{'whichstats',ones(2,7),'simoptions.whichstats must be a 1x7 vector with two layers of permanent types'}};
refusals(end+1,:)={'LifeCycleProfiles agegroupings by type',2,{'agegroupings',struct('patient',1:N_j,'impatient',1:N_j),'simoptions.agegroupings must be the same for every permanent type'}};
refusals(end+1,:)={'LifeCycleProfiles agejshifter',2,{'agejshifter',struct('patient',0,'impatient',1),'simoptions.agejshifter is not implemented with two layers of permanent types'}};
refusals(end+1,:)={'LifeCycleProfiles logwhichcombos',2,{'logwhichcombos',1,'simoptions.logwhichcombos is not implemented with two layers of permanent types'}};
refusals(end+1,:)={'LifeCycleProfiles ntimeperiods',2,{'ntimeperiods',[1,3],'simoptions.ntimeperiods (multi-period sums/averages) is not implemented with two layers of permanent types'}};
nrefused=0;
for rr=1:size(refusals,1)
    simoptionsX=simoptions;
    simoptionsX.(refusals{rr,3}{1})=refusals{rr,3}{2};
    refusedwithmessage=0;
    try
        if refusals{rr,2}==1
            EvalFnOnAgentDist_AllStats_FHorz_PType2L(Dist2,Policy2,FnsToEvaluate,Params,n_d,n_a,n_z,N_j,Names_i,N_i,d_grid,a_grid,z_grid,simoptionsX);
        else
            LifeCycleProfiles_FHorz_PType2L(Dist2,Policy2,FnsToEvaluate,Params,n_d,n_a,n_z,N_j,Names_i,N_i,d_grid,a_grid,z_grid,simoptionsX);
        end
    catch ME
        refusedwithmessage=contains(ME.message,refusals{rr,3}{3});
        if refusedwithmessage==0
            fprintf('Refusal %s errored with a different message: %s \n',refusals{rr,1},ME.message)
        end
    end
    nrefused=nrefused+refusedwithmessage;
    fprintf('Refusal: %s errors with its message, this should be one: %i \n',refusals{rr,1},refusedwithmessage)
end
fprintf('Refusals: %i of %i refused with their message; those that did not, this should be zero: %i \n',nrefused,size(refusals,1),size(refusals,1)-nrefused)
% The allowed values of the same options run (agejshifter=0, logwhichcombos=0, ntimeperiods=1 are what the options mean when unused)
simoptionsX=simoptions;
simoptionsX.agejshifter=0;
simoptionsX.logwhichcombos=0;
simoptionsX.ntimeperiods=1;
LCPX=LifeCycleProfiles_FHorz_PType2L(Dist2,Policy2,FnsToEvaluate,Params,n_d,n_a,n_z,N_j,Names_i,N_i,d_grid,a_grid,z_grid,simoptionsX);
LCPD=LifeCycleProfiles_FHorz_PType2L(Dist2,Policy2,FnsToEvaluate,Params,n_d,n_a,n_z,N_j,Names_i,N_i,d_grid,a_grid,z_grid,simoptions);
fprintf('LifeCycleProfiles with agejshifter=0, logwhichcombos=0, ntimeperiods=1 vs without them, population Gini, this should be zero: %.3e \n',gather(max(abs(LCPX.assets.Gini-LCPD.assets.Gini))))

output=struct();

end

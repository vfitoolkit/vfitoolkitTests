function output=CoreFHorzPType2L_ThreeLevels(n_a,n_z,N_j,a_grid,z_grid,pi_z,Params,Names_i,N_i,TopPTypeDistParamNames,PTypeDistParamNames,AgeWeightParamNames)
% PType2L at three levels against independent one-layer PType models:
% - population:            the six-type one-layer model (Names6={'patient_a1',...}, weights betadist*alphadist)
% - top type:              a one-layer model of that top type alone, with its three bottom types
% - (top,bottom) type:     both of the above (the six-type model's type, and the one-top-type model's ptype00b)
% V, Policy and StationaryDist type by type; then AggVars, AllStats and LifeCycleProfiles (default and coarse age
% groupings), every statistic, unrestricted and with a conditional restriction, and the restricted sample masses.

n_d=0;
d_grid=[];
DiscountFactorParamNames={'beta'};
N_topi=length(Names_i);

ReturnFn=@(aprime,a,z,r,w,kappa_j,alpha_i,sigma,agej,Jr,pension) ...
    ReturnFn_nod_z_noe_nosemiz(aprime,a,z,r,w,alpha_i*kappa_j,sigma,agej,Jr,pension);
FnsToEvaluate.assets=@(aprime,a,z) a;
FnsToEvaluate.earnings=@(aprime,a,z,w,kappa_j,alpha_i) w*alpha_i*kappa_j*z;

jequaloneDist=zeros(n_a,n_z,'gpuArray');
jequaloneDist(1,ceil(n_z/2))=1;

vfoptions=struct();
simoptions=struct();
simoptionsR=struct();
simoptionsR.conditionalrestrictions.working=@(aprime,a,z,agej,Jr) (agej<Jr);
simoptionsRc=simoptionsR;
simoptionsRc.agegroupings=[1,6,11,16]; % coarse age groupings (of 5 periods each)

bottomnames={'ptype001','ptype002','ptype003'};

%% PType2L
[V2,Policy2]=ValueFnIter_FHorz_PType2L(n_d,n_a,n_z,N_j,Names_i,N_i,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,vfoptions);
Dist2=StationaryDist_FHorz_PType2L(jequaloneDist,AgeWeightParamNames,TopPTypeDistParamNames,PTypeDistParamNames,Policy2,n_d,n_a,n_z,N_j,Names_i,N_i,pi_z,Params,simoptions);
AggVars2=EvalFnOnAgentDist_AggVars_FHorz_PType2L(Dist2,Policy2,FnsToEvaluate,Params,n_d,n_a,n_z,N_j,Names_i,N_i,d_grid,a_grid,z_grid,simoptions);
AllStats2=EvalFnOnAgentDist_AllStats_FHorz_PType2L(Dist2,Policy2,FnsToEvaluate,Params,n_d,n_a,n_z,N_j,Names_i,N_i,d_grid,a_grid,z_grid,simoptionsR);
LCP2=LifeCycleProfiles_FHorz_PType2L(Dist2,Policy2,FnsToEvaluate,Params,n_d,n_a,n_z,N_j,Names_i,N_i,d_grid,a_grid,z_grid,simoptionsR);
LCP2c=LifeCycleProfiles_FHorz_PType2L(Dist2,Policy2,FnsToEvaluate,Params,n_d,n_a,n_z,N_j,Names_i,N_i,d_grid,a_grid,z_grid,simoptionsRc);

%% Oracle for the population: the six (top,bottom) types as a one-layer PType model, listed explicitly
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
[V6,Policy6]=ValueFnIter_Case1_FHorz_PType(n_d,n_a,n_z,N_j,Names6,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params6,DiscountFactorParamNames,vfoptions);
Dist6=StationaryDist_Case1_FHorz_PType(jequaloneDist,AgeWeightParamNames,{'ptw6'},Policy6,n_d,n_a,n_z,N_j,Names6,pi_z,Params6,simoptions);
AggVars6=EvalFnOnAgentDist_AggVars_FHorz_Case1_PType(Dist6,Policy6,FnsToEvaluate,Params6,n_d,n_a,n_z,N_j,Names6,d_grid,a_grid,z_grid,simoptions);
AllStats6=EvalFnOnAgentDist_AllStats_FHorz_Case1_PType(Dist6,Policy6,FnsToEvaluate,Params6,n_d,n_a,n_z,N_j,Names6,d_grid,a_grid,z_grid,simoptionsR);
LCP6=LifeCycleProfiles_FHorz_Case1_PType(Dist6,Policy6,FnsToEvaluate,Params6,n_d,n_a,n_z,N_j,Names6,d_grid,a_grid,z_grid,simoptionsR);
LCP6c=LifeCycleProfiles_FHorz_Case1_PType(Dist6,Policy6,FnsToEvaluate,Params6,n_d,n_a,n_z,N_j,Names6,d_grid,a_grid,z_grid,simoptionsRc);

%% Oracle for each top type: a one-layer PType model of that top type alone, with its three bottom types
AggVars3=cell(N_topi,1); AllStats3=cell(N_topi,1); LCP3=cell(N_topi,1); LCP3c=cell(N_topi,1);
for ii_top=1:N_topi
    topstr=Names_i{ii_top};
    Params3=Params;
    Params3.beta=Params.beta.(topstr);
    Params3.mewj=Params.mewj.(topstr);
    Params3.alpha_i=Params.alpha_i.(topstr);
    Params3.alphadist=Params.alphadist.(topstr)(:);
    Params3=rmfield(Params3,'betadist');
    [~,Policy3]=ValueFnIter_Case1_FHorz_PType(n_d,n_a,n_z,N_j,N_i,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params3,DiscountFactorParamNames,vfoptions);
    Dist3=StationaryDist_Case1_FHorz_PType(jequaloneDist,AgeWeightParamNames,PTypeDistParamNames,Policy3,n_d,n_a,n_z,N_j,N_i,pi_z,Params3,simoptions);
    AggVars3{ii_top}=EvalFnOnAgentDist_AggVars_FHorz_Case1_PType(Dist3,Policy3,FnsToEvaluate,Params3,n_d,n_a,n_z,N_j,N_i,d_grid,a_grid,z_grid,simoptions);
    AllStats3{ii_top}=EvalFnOnAgentDist_AllStats_FHorz_Case1_PType(Dist3,Policy3,FnsToEvaluate,Params3,n_d,n_a,n_z,N_j,N_i,d_grid,a_grid,z_grid,simoptionsR);
    LCP3{ii_top}=LifeCycleProfiles_FHorz_Case1_PType(Dist3,Policy3,FnsToEvaluate,Params3,n_d,n_a,n_z,N_j,N_i,d_grid,a_grid,z_grid,simoptionsR);
    LCP3c{ii_top}=LifeCycleProfiles_FHorz_Case1_PType(Dist3,Policy3,FnsToEvaluate,Params3,n_d,n_a,n_z,N_j,N_i,d_grid,a_grid,z_grid,simoptionsRc);
end

%% V, Policy and StationaryDist, type by type, vs the six-type model
kk=0;
for ii_top=1:N_topi
    for ii=1:N_i
        kk=kk+1;
        topstr=Names_i{ii_top};
        fprintf('PType2L vs six-type, V    (%s.%s), this should be zero: %.3e \n',topstr,bottomnames{ii},gather(max(abs(V2.(topstr).(bottomnames{ii})(:)-V6.(Names6{kk})(:)))))
        fprintf('PType2L vs six-type, Pol  (%s.%s), this should be zero: %.3e \n',topstr,bottomnames{ii},gather(max(abs(double(Policy2.(topstr).(bottomnames{ii})(:))-double(Policy6.(Names6{kk})(:))))))
        fprintf('PType2L vs six-type, Dist (%s.%s), this should be zero: %.3e \n',topstr,bottomnames{ii},gather(max(abs(Dist2.(topstr).(bottomnames{ii})(:)-Dist6.(Names6{kk})(:)))))
        fprintf('PType2L vs six-type, type weight (%s.%s), this should be zero: %.3e \n',topstr,bottomnames{ii},abs(Dist2.topptweights(ii_top)*Dist2.(topstr).ptweights(ii)-Dist6.ptweights(kk)))
    end
end
% Discriminator: the types really differ (otherwise matching them type by type would say nothing)
fprintf('PType2L, V of patient.ptype001 vs impatient.ptype001, this should NOT be zero: %.3e \n',gather(max(abs(V2.patient.ptype001(:)-V2.impatient.ptype001(:)))))
fprintf('PType2L, V of patient.ptype001 vs patient.ptype003, this should NOT be zero: %.3e \n',gather(max(abs(V2.patient.ptype001(:)-V2.patient.ptype003(:)))))

%% The pairs of statistics structures to compare: {label, PType2L, oracle}
FnNames=fieldnames(FnsToEvaluate);
pairs=cell(0,3);
for ff=1:length(FnNames)
    fn=FnNames{ff};
    % AggVars
    pairs(end+1,:)={['AggVars ',fn,', population vs six-type'],AggVars2.(fn),AggVars6.(fn)}; %#ok<AGROW>
    for ii_top=1:N_topi
        topstr=Names_i{ii_top};
        pairs(end+1,:)={['AggVars ',fn,', ',topstr,' vs one-top-type'],AggVars2.(fn).(topstr),AggVars3{ii_top}.(fn)}; %#ok<AGROW>
        for ii=1:N_i
            pairs(end+1,:)={['AggVars ',fn,', ',topstr,'.',bottomnames{ii},' vs six-type'],AggVars2.(fn).(topstr).(bottomnames{ii}),AggVars6.(fn).([topstr,'_a',num2str(ii)])}; %#ok<AGROW>
        end
    end
    % AllStats, LifeCycleProfiles and coarse LifeCycleProfiles, unrestricted and restricted
    for cc=1:6
        if cc==1
            S2=AllStats2; S6=AllStats6; S3=AllStats3; cmd=['AllStats ',fn];
        elseif cc==2
            S2=AllStats2.working; S6=AllStats6.working; S3=cell(N_topi,1); for ii_top=1:N_topi, S3{ii_top}=AllStats3{ii_top}.working; end; cmd=['AllStats working ',fn];
        elseif cc==3
            S2=LCP2; S6=LCP6; S3=LCP3; cmd=['LifeCycleProfiles ',fn];
        elseif cc==4
            S2=LCP2.working; S6=LCP6.working; S3=cell(N_topi,1); for ii_top=1:N_topi, S3{ii_top}=LCP3{ii_top}.working; end; cmd=['LifeCycleProfiles working ',fn];
        elseif cc==5
            S2=LCP2c; S6=LCP6c; S3=LCP3c; cmd=['LifeCycleProfiles coarse ',fn];
        else
            S2=LCP2c.working; S6=LCP6c.working; S3=cell(N_topi,1); for ii_top=1:N_topi, S3{ii_top}=LCP3c{ii_top}.working; end; cmd=['LifeCycleProfiles coarse working ',fn];
        end
        pairs(end+1,:)={[cmd,', population vs six-type'],S2.(fn),S6.(fn)}; %#ok<AGROW>
        for ii_top=1:N_topi
            topstr=Names_i{ii_top};
            pairs(end+1,:)={[cmd,', ',topstr,' vs one-top-type'],S2.(fn).(topstr),S3{ii_top}.(fn)}; %#ok<AGROW>
            for ii=1:N_i
                pairs(end+1,:)={[cmd,', ',topstr,'.',bottomnames{ii},' vs six-type'],S2.(fn).(topstr).(bottomnames{ii}),S6.(fn).([topstr,'_a',num2str(ii)])}; %#ok<AGROW>
                pairs(end+1,:)={[cmd,', ',topstr,'.',bottomnames{ii},' vs one-top-type'],S2.(fn).(topstr).(bottomnames{ii}),S3{ii_top}.(fn).(bottomnames{ii})}; %#ok<AGROW>
            end
        end
    end
end

%% Compare every statistic of every pair
statnames={'Mean','Median','RatioMeanToMedian','Variance','StdDeviation','LorenzCurve','Gini','Minimum','Maximum','QuantileCutoffs','QuantileMeans'};
moreineqnames={'Top1share','Top5share','Top10share','Bottom50share','Percentile50th','Percentile90th','Percentile95th','Percentile99th'};
for pp=1:size(pairs,1)
    SA=pairs{pp,2};
    SB=pairs{pp,3};
    ncompared=0;
    nmismatch=0; % a statistic present in one and not the other, or of a different size
    maxdiff=0;
    for ss=1:(length(statnames)+length(moreineqnames))
        if ss<=length(statnames)
            inA=isfield(SA,statnames{ss});
            inB=isfield(SB,statnames{ss});
            if inA && inB
                a=gather(SA.(statnames{ss}));
                b=gather(SB.(statnames{ss}));
            end
        else
            sname=moreineqnames{ss-length(statnames)};
            inA=isfield(SA,'MoreInequality') && isfield(SA.MoreInequality,sname);
            inB=isfield(SB,'MoreInequality') && isfield(SB.MoreInequality,sname);
            if inA && inB
                a=gather(SA.MoreInequality.(sname));
                b=gather(SB.MoreInequality.(sname));
            end
        end
        if inA~=inB
            nmismatch=nmismatch+1;
        elseif inA && inB
            if ~isequal(size(a),size(b))
                nmismatch=nmismatch+1;
            else
                d=abs(a-b);
                d(isnan(a) & isnan(b))=0; % both NaN (e.g. no restricted mass in that age group) is agreement
                d(isnan(a)~=isnan(b))=Inf; % NaN in one only is not
                maxdiff=max(maxdiff,max(d(:)));
                ncompared=ncompared+1;
            end
        end
    end
    fprintf('%s: max abs difference over %i statistics, this should be zero: %.3e \n',pairs{pp,1},ncompared,maxdiff)
    fprintf('%s: statistics in one but not the other (or of different size), this should be zero: %i \n',pairs{pp,1},nmismatch)
    fprintf('%s: no statistic compared, this should be zero: %i \n',pairs{pp,1},ncompared==0)
end

%% Restricted sample masses
for cc=1:2
    if cc==1
        R2=AllStats2.working.RestrictedSampleMass; R6=AllStats6.working.RestrictedSampleMass; cmd='AllStats';
        fprintf('%s RestrictedSampleMass, population vs six-type, this should be zero: %.3e \n',cmd,abs(R2.TotalAllPTypes-R6.TotalAllPTypes))
    else
        R2=LCP2.working.RestrictedSampleMass; R6=LCP6.working.RestrictedSampleMass; cmd='LifeCycleProfiles';
        fprintf('%s RestrictedSampleMass, population ByAge vs six-type, this should be zero: %.3e \n',cmd,gather(max(abs(R2.ByAge(:)-R6.ByAge(:)))))
        fprintf('%s RestrictedSampleMass, population Total vs six-type, this should be zero: %.3e \n',cmd,gather(abs(R2.Total-R6.Total)))
    end
    for ii_top=1:N_topi
        topstr=Names_i{ii_top};
        if cc==1
            R3=AllStats3{ii_top}.working.RestrictedSampleMass;
            fprintf('%s RestrictedSampleMass, %s vs one-top-type, this should be zero: %.3e \n',cmd,topstr,abs(R2.(topstr).TotalAllPTypes-R3.TotalAllPTypes))
        else
            R3=LCP3{ii_top}.working.RestrictedSampleMass;
            fprintf('%s RestrictedSampleMass, %s ByAge vs one-top-type, this should be zero: %.3e \n',cmd,topstr,gather(max(abs(R2.(topstr).ByAge(:)-R3.ByAge(:)))))
            fprintf('%s RestrictedSampleMass, %s ByPType vs one-top-type, this should be zero: %.3e \n',cmd,topstr,gather(max(abs(R2.(topstr).ByPType(:)-R3.ByPType(:)))))
            fprintf('%s RestrictedSampleMass, %s Total vs one-top-type, this should be zero: %.3e \n',cmd,topstr,gather(abs(R2.(topstr).Total-R3.Total)))
        end
        for ii=1:N_i
            fprintf('%s RestrictedSampleMass, %s.%s vs six-type, this should be zero: %.3e \n',cmd,topstr,bottomnames{ii},gather(max(abs(R2.(topstr).(bottomnames{ii})(:)-R6.([topstr,'_a',num2str(ii)])(:)))))
        end
    end
end

%% Discriminators
% The population statistics are not those of either top type (so they are not a copy of one)
fprintf('AllStats assets, population Gini vs patient Gini, this should NOT be zero: %.3e \n',gather(abs(AllStats2.assets.Gini-AllStats2.assets.patient.Gini)))
fprintf('AllStats assets, population Gini vs impatient Gini, this should NOT be zero: %.3e \n',gather(abs(AllStats2.assets.Gini-AllStats2.assets.impatient.Gini)))
fprintf('AllStats assets, population Median vs patient Median, this should NOT be zero: %.3e \n',gather(abs(AllStats2.assets.Median-AllStats2.assets.patient.Median)))
% The restriction restricts
fprintf('AllStats earnings, working Mean vs unrestricted Mean, this should NOT be zero: %.3e \n',gather(abs(AllStats2.working.earnings.Mean-AllStats2.earnings.Mean)))
% The top types have different age weights, so the population mean profile is NOT the betadist-weighted mean of the top-type
% profiles (which is what PType2L LifeCycleProfiles reported before 2026-12-10)
oldMean=Params.betadist(1)*LCP2.assets.patient.Mean+Params.betadist(2)*LCP2.assets.impatient.Mean;
fprintf('LifeCycleProfiles assets, population Mean vs betadist-weighted top Means, this should NOT be zero: %.3e \n',gather(max(abs(LCP2.assets.Mean-oldMean))))

output=struct();

end

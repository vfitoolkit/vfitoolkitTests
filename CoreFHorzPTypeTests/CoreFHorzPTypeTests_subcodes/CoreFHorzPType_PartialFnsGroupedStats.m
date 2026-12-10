function output=CoreFHorzPType_PartialFnsGroupedStats(n_a,n_z,N_j,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,PTypeDistParamNames)
% Test: the grouped AllStats of a function that applies to only SOME ptypes. Until 2026-12-10
% EvalFnOnAgentDist_AllStats_FHorz_Case1_PType pooled the values of the ptypes the function applies to with weights
% ptweights*mass, and passed them to StatsFromWeightedGrid without normalising them; StatsFromWeightedGrid assumes mass
% one, so with the function applying to a ptype of weight 0.4 the grouped Median, quantiles and shares were computed
% from a distribution of mass 0.4 (Mean and StdDeviation are recomputed directly, so they were right). The restricted
% grouped stats were normalised by the restricted mass of EVERY ptype, so the same happened to them.
% THE ORACLE: a function that applies to the high type only has, as its grouped stats, the stats of the high type (the
% population of the function is the high type). Every statistic, unrestricted and restricted.
% LifeCycleProfiles_FHorz_Case1_PType normalised already; it is checked the same way.
% The two types are those of part 4 (per-type kappa_j_pt), no d, with z.

Names_i={'low','high'};
n_d=0; d_grid=[];

ReturnFn=@(aprime,a,z,r,w,kappa_j_pt,sigma,agej,Jr,pension) ReturnFn_nod_z_noe_nosemiz(aprime,a,z,r,w,kappa_j_pt,sigma,agej,Jr,pension);

jequaloneDist=zeros(n_a,n_z,'gpuArray');
jequaloneDist(1,ceil(n_z/2))=1;

vfoptions=struct();
simoptions=struct();
simoptions.conditionalrestrictions.working=@(aprime,a,z,agej,Jr) (agej<Jr);

[~,Policy]=ValueFnIter_Case1_FHorz_PType(n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,vfoptions);
StationaryDist=StationaryDist_Case1_FHorz_PType(jequaloneDist,AgeWeightParamNames,PTypeDistParamNames,Policy,n_d,n_a,n_z,N_j,Names_i,pi_z,Params,struct());

FnsToEvaluate=struct();
FnsToEvaluate.assets=@(aprime,a,z) a; % both types
FnsToEvaluate.highassets.high=@(aprime,a,z) a; % the high type only (ptypeweights of high is 0.4)
FnsToEvaluate.highearnings.high=@(aprime,a,z,w,kappa_j_pt) w*kappa_j_pt*z; % the high type only

AllStats=EvalFnOnAgentDist_AllStats_FHorz_Case1_PType(StationaryDist,Policy,FnsToEvaluate,Params,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,simoptions);
LCP=LifeCycleProfiles_FHorz_Case1_PType(StationaryDist,Policy,FnsToEvaluate,Params,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_grid,simoptions);

statnames={'Mean','Median','RatioMeanToMedian','Variance','StdDeviation','LorenzCurve','Gini','Minimum','Maximum','QuantileCutoffs','QuantileMeans'};
moreineqnames={'Top1share','Top5share','Top10share','Bottom50share','Percentile50th','Percentile90th','Percentile95th','Percentile99th'};
fnlist={'highassets','highearnings'};
for cc=1:4
    if cc==1
        S=AllStats; cmd='AllStats';
    elseif cc==2
        S=AllStats.working; cmd='AllStats working';
    elseif cc==3
        S=LCP; cmd='LifeCycleProfiles';
    else
        S=LCP.working; cmd='LifeCycleProfiles working';
    end
    for ff=1:length(fnlist)
        G=S.(fnlist{ff}); % grouped
        H=S.(fnlist{ff}).high; % the high type
        ncompared=0; nmismatch=0; maxdiff=0;
        for ss=1:(length(statnames)+length(moreineqnames))
            if ss<=length(statnames)
                inG=isfield(G,statnames{ss}); inH=isfield(H,statnames{ss});
                if inG && inH
                    g=gather(G.(statnames{ss})); h=gather(H.(statnames{ss}));
                end
            else
                sname=moreineqnames{ss-length(statnames)};
                inG=isfield(G,'MoreInequality') && isfield(G.MoreInequality,sname);
                inH=isfield(H,'MoreInequality') && isfield(H.MoreInequality,sname);
                if inG && inH
                    g=gather(G.MoreInequality.(sname)); h=gather(H.MoreInequality.(sname));
                end
            end
            if inG~=inH
                nmismatch=nmismatch+1;
            elseif inG && inH
                if ~isequal(size(g),size(h))
                    nmismatch=nmismatch+1;
                else
                    d=abs(g-h);
                    d(isnan(g) & isnan(h))=0; % both NaN (e.g. no restricted mass at an age) is agreement
                    d(isnan(g)~=isnan(h))=Inf;
                    maxdiff=max(maxdiff,max(d(:)));
                    ncompared=ncompared+1;
                end
            end
        end
        fprintf('Function of the high type only, %s %s: grouped vs high, max abs difference over %i statistics, this should be zero: %.3e \n',cmd,fnlist{ff},ncompared,maxdiff)
        fprintf('Function of the high type only, %s %s: statistics in one but not the other, this should be zero: %i \n',cmd,fnlist{ff},nmismatch)
        fprintf('Function of the high type only, %s %s: no statistic compared, this should be zero: %i \n',cmd,fnlist{ff},ncompared==0)
    end
end
% Discriminator: the grouped stats of a function of both types are not those of the high type
fprintf('Function of both types, AllStats assets: grouped Median vs high Median, this should NOT be zero: %.3e \n',gather(abs(AllStats.assets.Median-AllStats.assets.high.Median)))

output=struct();

end

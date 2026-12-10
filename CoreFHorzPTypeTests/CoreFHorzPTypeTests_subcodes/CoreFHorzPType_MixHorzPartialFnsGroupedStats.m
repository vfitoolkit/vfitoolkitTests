function output=CoreFHorzPType_MixHorzPartialFnsGroupedStats(n_a,n_z,N_j,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,PTypeDistParamNames)
% Test: EvalFnOnAgentDist_AllStats_MixHorz_PType (mixed horizons: one infinite-horizon and one finite-horizon permanent
% type), the grouped stats of a function that applies to only ONE of the types. Until 2026-12-10 the pooled weights were
% not normalised (StatsFromWeightedGrid assumes mass one), so the grouped Median, quantiles and shares of such a function
% were computed from a distribution of mass ptypeweights(that type); only the Mean and StdDeviation, recomputed directly,
% were right. The restricted ones were normalised by the restricted mass of every type. Same defect, same fix, as
% EvalFnOnAgentDist_AllStats_FHorz_Case1_PType (doPart(23)).
% THE ORACLE: a function that applies to one type only has, as its grouped stats, that type's stats. Every statistic,
% unrestricted and with a conditional restriction, once for each type (so both the InfHorz and the FHorz branch).
% (This is the first test of EvalFnOnAgentDist_AllStats_MixHorz_PType; see vfitoolkitTests/MixHorz_proposal.md, Stage 1.)

Names_i={'infhorz','fhorz'};
N_jmix.infhorz=Inf;
N_jmix.fhorz=N_j;
n_d=0; d_grid=[];

% The infinite-horizon type always works (agej=1<Jr=2) with kappa_j=1; the finite-horizon type is the usual life cycle
ReturnFn.infhorz=@(aprime,a,z,r,w,sigma) ReturnFn_nod_z_noe_nosemiz(aprime,a,z,r,w,1,sigma,1,2,0);
ReturnFn.fhorz=@(aprime,a,z,r,w,kappa_j,sigma,agej,Jr,pension) ReturnFn_nod_z_noe_nosemiz(aprime,a,z,r,w,kappa_j,sigma,agej,Jr,pension);

jequaloneDist=zeros(n_a,n_z,'gpuArray'); % (only used by the finite-horizon type)
jequaloneDist(1,ceil(n_z/2))=1;

vfoptions=struct();
simoptions=struct();
simoptions.conditionalrestrictions.highz=@(aprime,a,z) (z>1.001); % the top two of the five z values

[~,Policy]=ValueFnIter_MixHorz_PType(n_d,n_a,n_z,N_jmix,Names_i,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,vfoptions);
StationaryDist=StationaryDist_MixHorz_PType(jequaloneDist,AgeWeightParamNames,PTypeDistParamNames,Policy,n_d,n_a,n_z,N_jmix,Names_i,pi_z,Params,struct());

FnsToEvaluate=struct();
FnsToEvaluate.assets=@(aprime,a,z) a; % both types
FnsToEvaluate.infassets.infhorz=@(aprime,a,z) a; % the infinite-horizon type only
FnsToEvaluate.fhorzassets.fhorz=@(aprime,a,z) a; % the finite-horizon type only

AllStats=EvalFnOnAgentDist_AllStats_MixHorz_PType(StationaryDist,Policy,FnsToEvaluate,Params,n_d,n_a,n_z,N_jmix,Names_i,d_grid,a_grid,z_grid,simoptions);

statnames={'Mean','Median','RatioMeanToMedian','Variance','StdDeviation','LorenzCurve','Gini','Minimum','Maximum','QuantileCutoffs','QuantileMeans'};
moreineqnames={'Top1share','Top5share','Top10share','Bottom50share','Percentile50th','Percentile90th','Percentile95th','Percentile99th'};
for cc=1:4
    if cc==1
        G=AllStats.infassets; H=AllStats.infassets.infhorz; cmd='infinite-horizon type only';
    elseif cc==2
        G=AllStats.fhorzassets; H=AllStats.fhorzassets.fhorz; cmd='finite-horizon type only';
    elseif cc==3
        G=AllStats.highz.infassets; H=AllStats.highz.infassets.infhorz; cmd='infinite-horizon type only, restricted';
    else
        G=AllStats.highz.fhorzassets; H=AllStats.highz.fhorzassets.fhorz; cmd='finite-horizon type only, restricted';
    end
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
                d(isnan(g) & isnan(h))=0;
                d(isnan(g)~=isnan(h))=Inf;
                maxdiff=max(maxdiff,max(d(:)));
                ncompared=ncompared+1;
            end
        end
    end
    fprintf('MixHorz AllStats, function of the %s: every grouped statistic vs that type''s, max abs difference over %i statistics, this should be zero: %.3e \n',cmd,ncompared,maxdiff)
    fprintf('MixHorz AllStats, function of the %s: statistics in one but not the other, this should be zero: %i \n',cmd,nmismatch)
    fprintf('MixHorz AllStats, function of the %s: no statistic compared, this should be zero: %i \n',cmd,ncompared==0)
end
% Discriminators: the two types differ, and the restriction restricts
fprintf('MixHorz AllStats, assets Median of the infinite-horizon vs the finite-horizon type, this should NOT be zero: %.3e \n',gather(abs(AllStats.assets.infhorz.Median-AllStats.assets.fhorz.Median)+abs(AllStats.assets.infhorz.Mean-AllStats.assets.fhorz.Mean)))
fprintf('MixHorz AllStats, assets grouped Mean vs the finite-horizon type''s, this should NOT be zero: %.3e \n',gather(abs(AllStats.assets.Mean-AllStats.assets.fhorz.Mean)))
fprintf('MixHorz AllStats, assets Mean of the finite-horizon type restricted vs not, this should NOT be zero: %.3e \n',gather(abs(AllStats.highz.assets.fhorz.Mean-AllStats.assets.fhorz.Mean)))

output=struct();

end

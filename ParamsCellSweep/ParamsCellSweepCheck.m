% ParamsCellSweepCheck: before/after check for the ReturnFnParamsVec -> ReturnFnParamsCell cleanup.
%
% The cleanup (ParamsCellSweep.pl, plus the hand edits to SubCodes/ParameterStructure/ and the
% entry-function gathers) is meant to be BEHAVIOUR-PRESERVING: V, Policy, StationaryDist and AggVars
% must be bit-identical (isequaln) before and after. Exceptions by design (decisions D2, D4):
% a missing parameter now errors instead of warning and using 0; that is checked in compare mode only.
%
% How to run (on the GPU machine, from this folder):
%   1. On the UNSWEPT toolkit:  set runmode='baseline' and run. Saves ./TestOutput/ParamsCellSweep_baseline.mat
%   2. Apply the sweep + hand edits.
%   3. Set runmode='compare' and run. Every case must print IDENTICAL, and the refusal checks must print one.
% Both runs must be on the same machine and MATLAB/GPU (bit-identity across GPUs is not expected).
% Make sure only ONE copy of the toolkit is on the MATLAB path (stale checkouts shadow it).
%
% Cases: InfHorz (plain, lowmemory, GI, GI+lowmemory, noz, e, e+lowmemory, semiz, semiz+GI, CPU),
% FHorz (plain + StationaryDist + AggVars, DC, DC+lowmemory, lowmemory, GI, GI+lowmemory, DC+GI,
% noz, noz+DC, e x {plain,DC,GI,lowmemory}, semiz x {plain,DC,GI}, CPU), FHorz families (ExpAsset,
% GulPesendorfer, ResidAsset + StationaryDist, two endogenous states, PType), InfHorz
% endogenousexit=2, parameter class/device (D1 single/int32, D3 gpuArray on GPU and CPU).
% Not covered: Dynasty (ValueFnIter_Case2_FHorz_Dynasty; its [jj;vector] line errors on the old code
% whenever there is more than one ReturnFn parameter), fastOLG (untouched by the sweep), TPath.

runmode='compare'; % 'baseline' or 'compare'
% The sweep was applied to the toolkit on 2026-11-29 before a baseline existed, so ./presweep_toolkit
% is a copy of the toolkit taken just before the sweep (hand edits to SubCodes/ParameterStructure/
% and the two CPU entry functions included; they change no baseline case). In baseline mode it
% replaces the toolkit on the path for this run. Set to '' to use whatever toolkit is on the path.
baselinetoolkit='./presweep_toolkit';

%% Which parts to run
% doPart(1): InfHorz
% doPart(2): FHorz
% doPart(3): FHorz families (ExpAsset, GulPesendorfer, ResidAsset, two endo states, PType)
% doPart(4): InfHorz endogenousexit=2
% doPart(5): parameter class and device (D1, D3)
% doPart(6): refusals for missing parameters (D2, D4), compare mode only
% Parts are independent. A part skipped in baseline mode has no baseline to compare against, and
% compare mode then reports its cases as MISSING FROM BASELINE.
doPart=[1,1,1,1,1,1];

%% Diary
if ~exist('./TestOutput','dir')
    mkdir('./TestOutput')
end
diaryfile=['./TestOutput/ParamsCellSweepCheck_',runmode,'_diary.txt'];
if exist(diaryfile,'file')
    delete(diaryfile) % otherwise diary just appends to the previous run
end
diary(diaryfile)
fprintf('ParamsCellSweepCheck, runmode=%s, run started %s, doPart=[%s] \n',runmode,char(datetime('now')),sprintf('%i',doPart))
if strcmp(runmode,'baseline') && ~isempty(baselinetoolkit)
    % Swap the (swept) toolkit on the path for the pre-sweep copy. The toolkit root is three levels
    % above ValueFnIter/InfHorz/ValueFnIter_InfHorz.m.
    toolkitroot=fileparts(fileparts(fileparts(which('ValueFnIter_InfHorz'))));
    warning('off','MATLAB:rmpath:DirNotFound') % genpath lists toolkit folders that were never on the path
    rmpath(genpath(toolkitroot))
    warning('on','MATLAB:rmpath:DirNotFound')
    addpath(genpath(baselinetoolkit))
    rehash
end
if strcmp(runmode,'compare')
    % A session that ran the baseline still has the pre-sweep copy on the path: take it off, and
    % refuse to compare unless the real (swept) toolkit is what is now in use.
    warning('off','MATLAB:rmpath:DirNotFound')
    rmpath(genpath(fullfile(pwd,'presweep_toolkit')))
    warning('on','MATLAB:rmpath:DirNotFound')
    rehash
    if isempty(which('ValueFnIter_InfHorz')) || contains(which('ValueFnIter_InfHorz'),'presweep_toolkit')
        error('compare mode needs the swept toolkit on the path (restart MATLAB, or addpath(genpath(<VFIToolkit-matlab>)))')
    end
end
fprintf('Toolkit in use: %s \n',fileparts(which('ValueFnIter_InfHorz')))
fprintf('CreateCellFromParams in use: %s \n',which('CreateCellFromParams'))

addpath('./ParamsCellSweep_subcodes/')
addpath('./ParamsCellSweep_ReturnFns/')

if ~strcmp(runmode,'baseline') && ~strcmp(runmode,'compare')
    error('runmode must be baseline or compare')
end

%% Solve every case
Results=struct();
partResults={};
if doPart(1)==1
    fprintf('\n===== doPart(1): InfHorz =====\n')
    partResults{end+1}=PCS_InfHorz();
end
if doPart(2)==1
    fprintf('\n===== doPart(2): FHorz =====\n')
    partResults{end+1}=PCS_FHorz();
end
if doPart(3)==1
    fprintf('\n===== doPart(3): FHorz families =====\n')
    partResults{end+1}=PCS_FHorzFamilies();
end
if doPart(4)==1
    fprintf('\n===== doPart(4): InfHorz endogenousexit=2 =====\n')
    partResults{end+1}=PCS_EndogExit2();
end
if doPart(5)==1
    fprintf('\n===== doPart(5): parameter class and device (D1, D3) =====\n')
    partResults{end+1}=PCS_ParamClassDevice();
end
for pp=1:length(partResults)
    casenames=fieldnames(partResults{pp});
    for cc=1:length(casenames)
        Results.(casenames{cc})=partResults{pp}.(casenames{cc});
    end
end

%% Baseline: save. Compare: load and check every case, every output, for bit-identity
nfail=0;
if strcmp(runmode,'baseline')
    save('./TestOutput/ParamsCellSweep_baseline.mat','Results')
    fprintf('\nBaseline saved: %i cases in ./TestOutput/ParamsCellSweep_baseline.mat \n',length(fieldnames(Results)))
else
    Baseline=load('./TestOutput/ParamsCellSweep_baseline.mat');
    Baseline=Baseline.Results;
    fprintf('\n===== Comparison with baseline (isequaln, i.e. bit-identical with NaN==NaN) =====\n')
    casenames=fieldnames(Results);
    for cc=1:length(casenames)
        if ~isfield(Baseline,casenames{cc})
            fprintf('%-22s MISSING FROM BASELINE \n',casenames{cc})
            nfail=nfail+1;
            continue
        end
        outnames=fieldnames(Results.(casenames{cc}));
        for oo=1:length(outnames)
            new=Results.(casenames{cc}).(outnames{oo});
            old=Baseline.(casenames{cc}).(outnames{oo});
            if isequaln(new,old)
                fprintf('%-22s %-16s IDENTICAL \n',casenames{cc},outnames{oo})
            else
                if isequal(size(new),size(old))
                    d=abs(double(new(:))-double(old(:)));
                    d(isnan(d))=Inf; % NaN in one only, or -Inf vs finite
                    fprintf('%-22s %-16s DIFFERENT: max abs diff %.3e at %i of %i elements; class %s vs baseline %s \n',casenames{cc},outnames{oo},max(d),sum(d>0),numel(d),class(new),class(old))
                else
                    fprintf('%-22s %-16s DIFFERENT: size [%s] vs baseline [%s] \n',casenames{cc},outnames{oo},num2str(size(new)),num2str(size(old)))
                end
                nfail=nfail+1;
            end
        end
    end
    basenames=fieldnames(Baseline);
    for cc=1:length(basenames)
        if ~isfield(Results,basenames{cc})
            fprintf('%-22s in baseline but NOT RUN now (doPart?) \n',basenames{cc})
        end
    end

    if doPart(6)==1
        fprintf('\n===== doPart(6): refusals for missing parameters (D2, D4) =====\n')
        nfail=nfail+PCS_Refusals();
    end
end

fprintf('\nParamsCellSweepCheck, runmode=%s: %i failures \n',runmode,nfail)
fprintf('ParamsCellSweepCheck FINISHED %s \n',char(datetime('now')))
diary off

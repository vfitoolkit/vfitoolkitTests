% Tests of ImportCPSdata options.datatype ('randomize' or 'rawdata'), using the CPS/Census data work of three
% replications: Kaplan2012 (IPUMS CPS), HSV2010 (IPUMS CPS), Olivetti2006 (IPUMS USA Census, read by ImportCPSdata).
%
% The subfolders hold COPIES of just the data-work code of each replication (originals and their md5 in
% originals_md5.txt; the replications themselves are never modified). The copies differ from the originals only in:
% reading the extract from cpsJob/censusJob with cpsOptions/censusOptions, and adding the datatype to the names of the
% files they write. The extracts are read in place from the replication folders. Everything written goes into this
% folder.
%
% doTest: [Kaplan2012, HSV2010, Olivetti2006]
% doPart(1): import checks, printing only counts:
%            (a) ImportCPSdata(...,'rawdata') equals the pre-change importer (ImportCPSdata_old.m, from git 050b609e) on
%                every variable and field it had (the new import only adds codebook, datatype, isInjected).
%            (b) ImportCPSdata(...,'randomize') vs 'rawdata': id variables identical, blank cells in the same positions,
%                household-level variables the same within each household, within each group (with the merges) the
%                special codes and number of valid values unchanged, smallest group shuffled, jittered values within
%                the year's real min and max, shares left equal to the real value, codes absent, injected persons.
% doPart(2): 'randomize': run the data work end to end on randomized data, save its outputs with suffix _randomize.
%            These outputs are synthetic and may be looked at.
% doPart(3): 'rawdata': run the data work end to end on the real data, save its outputs with suffix _rawdata, and
%            print only whether they are identical to the outputs saved by the replication. HSV2010 is in progress, so
%            its saved output may predate its current code. HSV2010 deflates with FRED data downloaded now.
% doPart(4): codebook: for each non-id variable, its type, number of codes, special codes and label, and the label of
%            each special code. Public IPUMS documentation only, no data.
% 'randomize' differs on every call (no seed), so part 2 outputs differ from run to run.
%
% Memory: the extracts are 350-860 MB of text (HSV2010 the largest); part 1 holds one full import and a compact copy
% of the other (values only) at a time.

doTest=[1,1,1]; % [Kaplan2012, HSV2010, Olivetti2006]
doPart=[1,1,1,1];


%%
testdir=fileparts(mfilename('fullpath'));
% Diary of everything printed (counts, results on randomized data, and IDENTICAL/DIFFERENT on real data; no
% individual-level data is printed). A complete run ends with the FINISHED banner.
diaryfile=fullfile(testdir,'ImportCPSrandomizeTests_Diary.txt');
if exist(diaryfile,'file')==2
    delete(diaryfile)
end
diary(diaryfile)
fprintf('ImportCPSrandomizeTests started %s, doTest=%s, doPart=%s\n',char(datetime('now')),mat2str(doTest),mat2str(doPart))
dropboxdir=fullfile(testdir,'..','..','..','..'); % this folder is Dropbox/VFI_Toolkit_Docs/vfitoolkitTests/DataImportTests/<bank>
repdir=fullfile(dropboxdir,'Matlab_Codes','Replications');
% The ImportCPSdata being tested (sandpit toolkit), ahead of any other toolkit copy on the path
addpath(fullfile(dropboxdir,'sandpit','Claude','VFIToolkit-matlab','DataEtc','FRED'),'-begin')
addpath(fullfile(dropboxdir,'sandpit','Claude','VFIToolkit-matlab','DataEtc'),'-begin')
addpath(testdir,'-begin') % ImportCPSdata_old
which ImportCPSdata

testNames={'Kaplan2012','HSV2010','Olivetti2006'};
cpsJobs={fullfile(repdir,'AAArchived','Kaplan2012','Data','CPS','ipums_cps_20261108_174056'), ...
         fullfile(repdir,'HeathcoteStoreslettenViolante2010','Data','CPS','HSV2010_CPS'), ...
         fullfile(repdir,'Olivetti2006','Data','Census','Olivetti2006_Census')};
savedOutputs={{fullfile(repdir,'AAArchived','Kaplan2012','SavedOutput','Kaplan2012_TargetMoments_CPS.mat'),fullfile(repdir,'AAArchived','Kaplan2012','SavedOutput','Kaplan2012_CPSFigure3.mat')}, ...
              {fullfile(repdir,'HeathcoteStoreslettenViolante2010','SavedOutput','HSV_CPSdata.mat')}, ...
              {fullfile(repdir,'Olivetti2006','SavedOutput','Olivetti2006_Census.mat')}};
datatypes={'randomize','rawdata'};
topfields={'datatype','isInjected','randomizegroups','randomizehouseholdvars','randomizemerges'};

%% Part 1: import checks (counts only)
if doPart(1)==1
    for testIdx=find(doTest)
        fprintf('\n===== Part 1, %s =====\n',testNames{testIdx})
        % (a) rawdata equals the pre-change importer, one variable at a time
        oldimport=ImportCPSdata_old(cpsJobs{testIdx});
        varnames=fieldnames(oldimport);
        rawimport=ImportCPSdata(cpsJobs{testIdx},struct('datatype','rawdata'));
        if ~isequal(sort(setdiff(fieldnames(rawimport),varnames)),sort({'datatype';'isInjected'})) || ~isempty(setdiff(varnames,fieldnames(rawimport)))
            error('ImportCPSrandomizeTests: the rawdata import does not have the same variables as the pre-change import (plus datatype and isInjected)')
        end
        nInjectedRaw=sum(rawimport.isInjected);
        rawcompact=struct();
        diffnames={};
        extrafields={};
        for vv=1:numel(varnames)
            newvar=rawimport.(varnames{vv});
            rawimport=rmfield(rawimport,varnames{vv});
            oldvar=oldimport.(varnames{vv});
            oldimport=rmfield(oldimport,varnames{vv});
            oldfields=fieldnames(oldvar);
            samevar=true;
            for ff=1:numel(oldfields)
                if ~isequaln(oldvar.(oldfields{ff}),newvar.(oldfields{ff}))
                    samevar=false;
                end
            end
            if ~samevar
                diffnames{end+1}=varnames{vv}; %#ok<SAGROW>
            end
            extrafields=union(extrafields,setdiff(fieldnames(newvar),oldfields));
            rawcompact.(varnames{vv})=struct('value',newvar.value,'codebook',newvar.codebook);
        end
        clear rawimport oldimport newvar oldvar
        fprintf('1(a) %s: %i variables, %i differ from the pre-change import %s\n',testNames{testIdx},numel(varnames),numel(diffnames),strjoin(diffnames,', '))
        fprintf('1(a) %s: per-variable fields added: %s; injected persons in rawdata: %i\n',testNames{testIdx},strjoin(extrafields,', '),nInjectedRaw)
        if isempty(diffnames) && nInjectedRaw==0
            fprintf('1(a) %s: PASS, rawdata import identical to the pre-change import\n',testNames{testIdx})
        else
            fprintf('1(a) %s: FAIL\n',testNames{testIdx})
        end

        % (b) randomize vs rawdata, one variable at a time
        randimport=ImportCPSdata(cpsJobs{testIdx},struct('datatype','randomize'));
        nReal=numel(rawcompact.(varnames{1}).value);
        nTotal=numel(randimport.isInjected);
        isInj=randimport.isInjected;
        nInjected=sum(isInj);
        group=double(randimport.randomizegroups.group);
        yeargroup=double(randimport.randomizegroups.yeargroup);
        householdvars=randimport.randomizehouseholdvars;
        randomizemerges=randimport.randomizemerges;
        fprintf('1(b) %s: %i real persons, %i injected persons; groups %i, years %i, based on %s\n',testNames{testIdx},nReal,nInjected,max(group),max(yeargroup),strjoin(randimport.randomizegroups.basedon,', '))
        fprintf('1(b) %s: household-level variables (%i): %s\n',testNames{testIdx},numel(householdvars),strjoin(householdvars,', '))
        fprintf('1(b) %s: variables with merged small groups: %i\n',testNames{testIdx},numel(fieldnames(randomizemerges)))
        if isfield(rawcompact,'SERIAL')
            [~,hhfirst,hhindex]=unique([yeargroup,rawcompact.SERIAL.value],'rows');
        else
            hhfirst=(1:nReal)'; hhindex=(1:nReal)';
        end
        if isfield(randimport,'SERIAL')
            nBadInjSerial=numel(unique(randimport.SERIAL.value(isInj)))~=nInjected || (nInjected>0 && min(randimport.SERIAL.value(isInj))<=max(rawcompact.SERIAL.value));
        else
            nBadInjSerial=0;
        end
        nIdChanged=0; nBlankMoved=0; nGroupCountsDiffer=0; nHHnotConstant=0; nOutsideRange=0;
        minGroupSize=Inf; nSmallGroupsLeft=0; nTooFewVars=0;
        nSpecialCells=0; nSpecialSame=0;
        nCont=0; nContValid=0; nContSame=0;
        nCat=0; nCatValid=0; nCatSame=0;
        nCodesMissing=0;
        for vv=1:numel(varnames)
            name=varnames{vv};
            cb=rawcompact.(name).codebook;
            xraw=rawcompact.(name).value;
            rawcompact=rmfield(rawcompact,name);
            xrand=randimport.(name).value;
            if ~isequal(size(xrand),[nTotal,1])
                error('ImportCPSrandomizeTests: %s randomized variable has the wrong size',name)
            end
            randimport=rmfield(randimport,name);
            xrandreal=xrand(~isInj);
            if strcmp(cb.type,'id')
                nIdChanged=nIdChanged+~isequaln(xraw,xrandreal);
                continue
            end
            nBlankMoved=nBlankMoved+~isequal(isnan(xraw),isnan(xrandreal));
            isHH=any(strcmp(name,householdvars));
            if isHH
                % the same value within each household, and compare at household level
                nHHnotConstant=nHHnotConstant+~isequaln(xrandreal,xrandreal(hhfirst(hhindex)));
                xr=xraw(hhfirst); xz=xrandreal(hhfirst);
                grp=yeargroup(hhfirst); jgrp=yeargroup(hhfirst);
            else
                xr=xraw; xz=xrandreal;
                grp=group; jgrp=yeargroup;
            end
            if isfield(randomizemerges,name)
                merges=randomizemerges.(name);
                for mm=1:size(merges,1)
                    grp(grp==merges(mm,1))=merges(mm,2);
                end
            end
            ngroup=accumarray(grp(~isnan(xr)),1,[max(grp),1]);
            ngroup=ngroup(ngroup>0);
            if sum(~isnan(xr))>=10
                minGroupSize=min([minGroupSize;ngroup]);
                nSmallGroupsLeft=nSmallGroupsLeft+sum(ngroup<10);
            elseif sum(~isnan(xr))>0
                nTooFewVars=nTooFewVars+1;
            end
            isspecialraw=~isnan(xr) & ismember(xr,cb.specialcodes);
            isspecialrand=~isnan(xz) & ismember(xz,cb.specialcodes);
            % within each group: the same special codes (as a multiset) and the same number of valid values
            groupsdiffer=false;
            [gsorted,order]=sort(grp);
            blockends=[find(diff(gsorted)~=0);numel(gsorted)];
            blockstarts=[1;blockends(1:end-1)+1];
            for bb=1:numel(blockends)
                in=order(blockstarts(bb):blockends(bb));
                if ~isequal(sort(xr(in(isspecialraw(in)))),sort(xz(in(isspecialrand(in))))) || sum(~isnan(xr(in)) & ~isspecialraw(in))~=sum(~isnan(xz(in)) & ~isspecialrand(in))
                    groupsdiffer=true;
                end
            end
            nGroupCountsDiffer=nGroupCountsDiffer+groupsdiffer;
            nSpecialCells=nSpecialCells+sum(isspecialraw);
            nSpecialSame=nSpecialSame+sum(xr(isspecialraw)==xz(isspecialraw));
            valid=~isnan(xr) & ~isspecialraw;
            if strcmp(cb.type,'continuous')
                nCont=nCont+1; nContValid=nContValid+sum(valid); nContSame=nContSame+sum(xr(valid)==xz(valid));
                % jittered values within the year's real min and max
                validz=~isnan(xz) & ~isspecialrand;
                rmin=accumarray(jgrp(valid),xr(valid),[max(jgrp),1],@min,Inf);
                rmax=accumarray(jgrp(valid),xr(valid),[max(jgrp),1],@max,-Inf);
                zmin=accumarray(jgrp(validz),xz(validz),[max(jgrp),1],@min,Inf);
                zmax=accumarray(jgrp(validz),xz(validz),[max(jgrp),1],@max,-Inf);
                nOutsideRange=nOutsideRange+any(zmin<rmin | zmax>rmax);
            else
                nCat=nCat+1; nCatValid=nCatValid+sum(valid); nCatSame=nCatSame+sum(xr(valid)==xz(valid));
            end
            codevalues=[cb.codes.value];
            nCodesMissing=nCodesMissing+sum(~ismember(codevalues,xrand));
        end
        clear randimport rawcompact group yeargroup hhfirst hhindex isInj
        fprintf('1(b) %s: id variables changed: %i (should be 0); variables with blank cells moved: %i (should be 0); injected SERIALs not new and unique: %i (should be 0)\n',testNames{testIdx},nIdChanged,nBlankMoved,nBadInjSerial)
        fprintf('1(b) %s: household-level variables not constant within households: %i (should be 0)\n',testNames{testIdx},nHHnotConstant)
        fprintf('1(b) %s: variables whose special codes or number of valid values differ within a group: %i (should be 0)\n',testNames{testIdx},nGroupCountsDiffer)
        fprintf('1(b) %s: smallest group shuffled %i; groups below 10 left: %i (should be 0); variables with fewer than 10 non-blank cells in all: %i\n',testNames{testIdx},minGroupSize,nSmallGroupsLeft,nTooFewVars)
        fprintf('1(b) %s: continuous variables with jittered values outside the year''s real min and max: %i (should be 0)\n',testNames{testIdx},nOutsideRange)
        fprintf('1(b) %s: special-code cells %i, share left with the real code %8.4f (chance level from shuffling within groups)\n',testNames{testIdx},nSpecialCells,nSpecialSame/max(nSpecialCells,1))
        fprintf('1(b) %s: labelled codes absent from the randomized data: %i (should be 0)\n',testNames{testIdx},nCodesMissing)
        fprintf('1(b) %s: continuous variables %i, share of valid values equal to the real value %8.4f\n',testNames{testIdx},nCont,nContSame/max(nContValid,1))
        fprintf('1(b) %s: categorical variables %i, share of valid values equal to the real value %8.4f (chance level, from shuffling)\n',testNames{testIdx},nCat,nCatSame/max(nCatValid,1))
    end
end

%% Part 4: codebook classification (public documentation only)
if doPart(4)==1
    for testIdx=find(doTest)
        fprintf('\n===== Part 4 (codebook), %s =====\n',testNames{testIdx})
        cbimport=ImportCPSdata(cpsJobs{testIdx},struct('datatype','rawdata'));
        varnames=setdiff(fieldnames(cbimport),topfields);
        typecount=zeros(1,3);
        for vv=1:numel(varnames)
            cb=cbimport.(varnames{vv}).codebook;
            cbimport=rmfield(cbimport,varnames{vv});
            typecount=typecount+strcmp(cb.type,{'id','categorical','continuous'});
            fprintf('CB %-11s %-12s codes %3i special %s | %s\n',varnames{vv},cb.type,numel(cb.codes),mat2str(cb.specialcodes'),cb.label)
            for cc=1:numel(cb.codes)
                if ismember(cb.codes(cc).value,cb.specialcodes)
                    fprintf('   SC %-12s %s\n',num2str(cb.codes(cc).value),cb.codes(cc).label)
                end
            end
        end
        clear cbimport
        fprintf('Part 4, %s: %i id, %i categorical, %i continuous variables\n',testNames{testIdx},typecount(1),typecount(2),typecount(3))
    end
end

%% Parts 2 and 3: the data work, on randomized (part 2) and real (part 3) data
for partIdx=2:3
    if doPart(partIdx)==0
        continue
    end
    cpsOptions=struct('datatype',datatypes{partIdx-1});
    for testIdx=find(doTest)
        fprintf('\n===== Part %i (%s), %s =====\n',partIdx,cpsOptions.datatype,testNames{testIdx})
        cd(fullfile(testdir,testNames{testIdx}))
        if ~exist('./Data','dir'); mkdir('./Data'); end
        if ~exist('./SavedOutput','dir'); mkdir('./SavedOutput'); end
        cpsJob=cpsJobs{testIdx};
        tic;
        if testIdx==1 % Kaplan2012 (script)
            Kaplan2012_EmpiricalMoments_CPS;
            save(['./SavedOutput/Kaplan2012_TargetMoments_CPS_',cpsOptions.datatype,'.mat'],'TargetMoments_CPS')
            newOutput=struct('TargetMoments_CPS',TargetMoments_CPS,'CPSFigure3',CPSFigure3);
        elseif testIdx==2 % HSV2010 (script)
            HSV_CPSdata;
            newOutput=struct('CPSmoments',CPSmoments,'CPSsamplecounts',CPSsamplecounts,'intervalweeks',intervalweeks);
        elseif testIdx==3 % Olivetti2006 (script)
            censusJob=cpsJob;
            censusOptions=cpsOptions;
            Olivetti2006_CensusDataWork;
            newOutput=struct('Census',Census);
        end
        fprintf('Part %i (%s), %s: ran end to end in %8.1f seconds\n',partIdx,cpsOptions.datatype,testNames{testIdx},toc)
        if partIdx==3
            outnames=fieldnames(newOutput);
            for outIdx=1:numel(outnames)
                found=false;
                for fileIdx=1:numel(savedOutputs{testIdx})
                    if exist(savedOutputs{testIdx}{fileIdx},'file')==2 && ismember(outnames{outIdx},who('-file',savedOutputs{testIdx}{fileIdx}))
                        found=true;
                        oldOutput=load(savedOutputs{testIdx}{fileIdx},outnames{outIdx});
                        if isequaln(newOutput.(outnames{outIdx}),oldOutput.(outnames{outIdx}))
                            fprintf('Part 3, %s: %s IDENTICAL to the replication''s saved output\n',testNames{testIdx},outnames{outIdx})
                        else
                            fprintf('Part 3, %s: %s DIFFERENT from the replication''s saved output\n',testNames{testIdx},outnames{outIdx})
                        end
                    end
                end
                if ~found
                    fprintf('Part 3, %s: %s not in the replication''s saved outputs\n',testNames{testIdx},outnames{outIdx})
                end
            end
        end
        close all
        cd(testdir)
        clearvars -except doTest doPart testdir repdir testNames cpsJobs savedOutputs datatypes topfields partIdx cpsOptions testIdx diaryfile
    end
end

fprintf('\n===== ImportCPSrandomizeTests FINISHED %s =====\n',char(datetime('now')))
diary off

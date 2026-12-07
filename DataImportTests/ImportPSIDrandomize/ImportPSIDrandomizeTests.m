% Tests of ImportPSIDdata options.datatype ('randomize' or 'rawdata'), using the PSID data work of four completed
% replications: Kaplan2012, HVY2006, STY2004, GP2002.
%
% The subfolders hold COPIES of just the PSID data-work code of each replication (originals and their md5 in
% originals_md5.txt; the replications themselves are never modified). The copies differ from the originals only in:
% passing psidOptions to ImportPSIDdata, reading the extract from psidJob, adding the datatype to the names of the
% files they write, and (HVY2006) two display lines that print the data commented out.
% The PSID extracts are read in place from the replication folders. Everything written goes into this folder.
%
% doTest: [Kaplan2012, HVY2006, STY2004, GP2002]
% doPart(1): import checks, printing only counts:
%            (a) ImportPSIDdata(...,'rawdata') equals the pre-change importer (ImportPSIDdata_old.m, from git HEAD) on
%                every variable and field it had (the new import only adds codebook/list_code/datatype/isInjected).
%            (b) ImportPSIDdata(...,'randomize') vs 'rawdata': id variables identical, blank cells in the same positions,
%                within each randomizegroup the special codes and number of valid values unchanged, shares left equal to
%                the real value (special codes, valid values), number of injected persons.
%            Memory: only one full import is held at a time. Each import is reduced, variable by variable, to a compact
%            copy (the strings as one char matrix, value2, metadata), removing the variable from the full import as it goes.
% doPart(2): 'randomize': run the data work end to end on randomized data, save its outputs with suffix _randomize.
%            These outputs are synthetic and may be looked at.
% doPart(3): 'rawdata': run the data work end to end on the real data, save its outputs with suffix _rawdata, and
%            print only whether they are identical to the outputs saved by the replication (not for HVY2006, which
%            saves no .mat). Kaplan2012 and HVY2006 deflate with FRED data downloaded now, so a FRED revision since
%            the replication ran would show as DIFFERENT; part 1(a) is the exact check.
% doPart(4): codebook: for each non-id variable, its type, number of value-labelled codes, special codes (kept in
%            place by 'randomize') and label; then the label of each special code, and a tally of the distinct
%            special-code labels. Public PSID documentation only, no data.
% 'randomize' differs on every call (no seed), so part 2 outputs differ from run to run.
%
% Memory: Kaplan2012 (85,536 persons x 1,048 variables) needs the server for every part; GP2002 is >3GB.
% Run one test and one part per MATLAB session where memory is tight, e.g. doTest=[1,0,0,0]; doPart=[1,0,0].

doTest=[1,1,1,1]; % [Kaplan2012, HVY2006, STY2004, GP2002]
doPart=[1,1,0,0]; % part 3 (rawdata) unaffected: STY2004+GP2002 IDENTICAL, Kaplan2012 round-off (6e-14) on 12-04; part 4 (codebook) ran 12-04


%%
testdir=fileparts(mfilename('fullpath'));
% Diary of everything printed (counts, results on randomized data, and IDENTICAL/DIFFERENT on real data; no
% individual-level data is printed). A complete run ends with the FINISHED banner.
diaryfile=fullfile(testdir,'ImportPSIDrandomizeTests_Diary.txt');
if exist(diaryfile,'file')==2
    delete(diaryfile)
end
diary(diaryfile)
fprintf('ImportPSIDrandomizeTests started %s, doTest=%s, doPart=%s\n',char(datetime('now')),mat2str(doTest),mat2str(doPart))
dropboxdir=fullfile(testdir,'..','..','..','..'); % this folder is Dropbox/VFI_Toolkit_Docs/vfitoolkitTests/DataImportTests/<bank>
repdir=fullfile(dropboxdir,'Matlab_Codes','Replications');
% The ImportPSIDdata being tested (sandpit toolkit), ahead of any other toolkit copy on the path
addpath(fullfile(dropboxdir,'sandpit','Claude','VFIToolkit-matlab','DataEtc','FRED'),'-begin')
addpath(fullfile(dropboxdir,'sandpit','Claude','VFIToolkit-matlab','DataEtc'),'-begin')
addpath(testdir,'-begin') % ImportPSIDdata_old
which ImportPSIDdata

testNames={'Kaplan2012','HVY2006','STY2004','GP2002'};
psidJobs={fullfile(repdir,'AAArchived','Kaplan2012','Data','PSID','J367082'), ...
          fullfile(repdir,'AAArchived','HuggettVenturaYaron2006','J325247'), ...
          fullfile(repdir,'AAArchived','StoreslettenTelmerYaron2004','Data','PSID','J367826'), ...
          fullfile(repdir,'GourinchasParker2002','Data','PSID','J367878')};
savedOutputs={fullfile(repdir,'AAArchived','Kaplan2012','SavedOutput','Kaplan2012_TargetMoments_PSID.mat'), ...
              '', ...
              fullfile(repdir,'AAArchived','StoreslettenTelmerYaron2004','SavedOutput','STY2004_Data_PSID.mat'), ...
              fullfile(repdir,'GourinchasParker2002','SavedOutput','GP2002_TableI.mat')};
datatypes={'randomize','rawdata'};

%% Part 1: import checks (counts only)
if doPart(1)==1
    for testIdx=find(doTest)
        fprintf('\n===== Part 1, %s =====\n',testNames{testIdx})
        % (a) rawdata equals the pre-change importer
        % Old import, reduced to a compact copy one variable at a time (the full import shrinks as the copy grows)
        oldimport=ImportPSIDdata_old(psidJobs{testIdx});
        varnames=fieldnames(oldimport);
        oldcompact=struct();
        for vv=1:numel(varnames)
            thisvar=oldimport.(varnames{vv});
            oldimport=rmfield(oldimport,varnames{vv});
            thisvar.valuechars=char(thisvar.value); % every string of a variable has the same fixed width, so this is exact
            thisvar.valuesize=size(thisvar.value);
            thisvar=rmfield(thisvar,'value');
            oldcompact.(varnames{vv})=thisvar;
        end
        clear oldimport thisvar
        % New import, compared one variable at a time; keep only value2 and codebook for (b)
        rawimport=ImportPSIDdata(psidJobs{testIdx},struct('datatype','rawdata'));
        if ~isequal(sort(setdiff(fieldnames(rawimport),varnames)),sort({'datatype';'isInjected'})) || ~isempty(setdiff(varnames,fieldnames(rawimport))) % (randomizegroups only with 'randomize')
            error('ImportPSIDrandomizeTests: the rawdata import does not have the same variables as the pre-change import (plus datatype and isInjected)')
        end
        nInjectedRaw=sum(rawimport.isInjected);
        rawcompact=struct();
        diffnames={};
        extrafields={};
        for vv=1:numel(varnames)
            newvar=rawimport.(varnames{vv});
            rawimport=rmfield(rawimport,varnames{vv});
            oldvar=oldcompact.(varnames{vv});
            oldcompact=rmfield(oldcompact,varnames{vv});
            samevar=isequal(size(newvar.value),oldvar.valuesize) && isequal(char(newvar.value),oldvar.valuechars);
            oldfields=setdiff(fieldnames(oldvar),{'valuechars','valuesize'});
            for ff=1:numel(oldfields)
                if ~isequaln(oldvar.(oldfields{ff}),newvar.(oldfields{ff}))
                    samevar=false;
                end
            end
            if ~samevar
                diffnames{end+1}=varnames{vv};
            end
            extrafields=union(extrafields,setdiff(fieldnames(newvar),[oldfields;{'value'}]));
            rawcompact.(varnames{vv})=struct('value2',newvar.value2,'codebook',newvar.codebook);
        end
        clear rawimport oldcompact newvar oldvar
        fprintf('1(a) %s: %i variables, %i differ from the pre-change import %s\n',testNames{testIdx},numel(varnames),numel(diffnames),strjoin(diffnames,', '))
        fprintf('1(a) %s: per-variable fields added: %s; injected persons in rawdata: %i\n',testNames{testIdx},strjoin(extrafields,', '),nInjectedRaw)
        if isempty(diffnames) && nInjectedRaw==0
            fprintf('1(a) %s: PASS, rawdata import identical to the pre-change import\n',testNames{testIdx})
        else
            fprintf('1(a) %s: FAIL\n',testNames{testIdx})
        end

        % (b) randomize vs rawdata, one variable at a time
        randimport=ImportPSIDdata(psidJobs{testIdx},struct('datatype','randomize'));
        nReal=numel(rawcompact.(varnames{1}).value2);
        nTotal=numel(randimport.isInjected);
        nInjected=sum(randimport.isInjected);
        randomizegroups=randimport.randomizegroups;
        randomizemerges=randimport.randomizemerges;
        fprintf('1(b) %s: variables with merged small groups: %i\n',testNames{testIdx},numel(fieldnames(randomizemerges)))
        minGroupSize=Inf; nSmallGroupsLeft=0; nTooFewVars=0;
        yearfields=fieldnames(randomizegroups);
        ngroups=zeros(1,numel(yearfields));
        for yy=1:numel(yearfields)
            ngroups(yy)=max(randomizegroups.(yearfields{yy}).group);
        end
        fprintf('1(b) %s: randomizegroups for %i years, groups per year: min %i, max %i\n',testNames{testIdx},numel(yearfields),min([ngroups,Inf]),max([ngroups,0]))
        nIdChanged=0; nBlankMoved=0; nGroupCountsDiffer=0; nNoGroups=0;
        nSpecialCells=0; nSpecialSame=0;
        nCont=0; nContValid=0; nContSame=0;
        nCat=0; nCatValid=0; nCatSame=0;
        nCodesMissing=0;
        for vv=1:numel(varnames)
            cb=rawcompact.(varnames{vv}).codebook;
            xraw=rawcompact.(varnames{vv}).value2;
            rawcompact=rmfield(rawcompact,varnames{vv});
            xrand=randimport.(varnames{vv}).value2;
            if ~isequal(size(xrand),[1,nTotal]) || ~isequal(size(randimport.(varnames{vv}).value),[1,nTotal])
                error('ImportPSIDrandomizeTests: %s randomized variable has the wrong size',varnames{vv})
            end
            randimport=rmfield(randimport,varnames{vv});
            xrandreal=xrand(1:nReal);
            if strcmp(cb.type,'id')
                nIdChanged=nIdChanged+~isequaln(xraw,xrandreal);
            else
                % Blank cells stay; within each group of the variable's year, the special codes (as a multiset) and
                % the number of valid values are unchanged
                nBlankMoved=nBlankMoved+~isequal(isnan(xraw),isnan(xrandreal));
                yf=['y',strtrim(cb.year)];
                if isfield(randomizegroups,yf)
                    grp=randomizegroups.(yf).group;
                else
                    grp=ones(1,nReal,'uint8');
                    nNoGroups=nNoGroups+1;
                end
                if isfield(randomizemerges,varnames{vv})
                    merges=randomizemerges.(varnames{vv});
                    for mm=1:size(merges,1)
                        grp(grp==merges(mm,1))=merges(mm,2);
                    end
                end
                % sizes of the groups actually shuffled (non-blank cells)
                ngroup=accumarray(double(grp(~isnan(xraw)))',1,[double(max(grp)),1]);
                ngroup=ngroup(ngroup>0);
                if sum(~isnan(xraw))>=10
                    minGroupSize=min([minGroupSize;ngroup]);
                    nSmallGroupsLeft=nSmallGroupsLeft+sum(ngroup<10);
                elseif sum(~isnan(xraw))>0
                    nTooFewVars=nTooFewVars+1;
                end
                isspecialraw=~isnan(xraw) & ismember(xraw,cb.specialcodes);
                isspecialrand=~isnan(xrandreal) & ismember(xrandreal,cb.specialcodes);
                groupsdiffer=false;
                for gg=1:max(grp)
                    ingroup=(grp==gg);
                    if ~isequal(sort(xraw(ingroup & isspecialraw)),sort(xrandreal(ingroup & isspecialrand))) || sum(ingroup & ~isnan(xraw) & ~isspecialraw)~=sum(ingroup & ~isnan(xrandreal) & ~isspecialrand)
                        groupsdiffer=true;
                    end
                end
                nGroupCountsDiffer=nGroupCountsDiffer+groupsdiffer;
                nSpecialCells=nSpecialCells+sum(isspecialraw);
                nSpecialSame=nSpecialSame+sum(xraw(isspecialraw)==xrandreal(isspecialraw));
                valid=~isnan(xraw) & ~isspecialraw;
                if strcmp(cb.type,'continuous')
                    nCont=nCont+1; nContValid=nContValid+sum(valid); nContSame=nContSame+sum(xraw(valid)==xrandreal(valid));
                else
                    nCat=nCat+1; nCatValid=nCatValid+sum(valid); nCatSame=nCatSame+sum(xraw(valid)==xrandreal(valid));
                end
                codevalues=[cb.codes.value];
                nCodesMissing=nCodesMissing+sum(~ismember(codevalues,xrand));
            end
        end
        clear randimport rawcompact randomizegroups randomizemerges
        fprintf('1(b) %s: %i real persons, %i injected persons\n',testNames{testIdx},nReal,nInjected)
        fprintf('1(b) %s: id variables changed: %i (should be 0); variables with blank cells moved: %i (should be 0)\n',testNames{testIdx},nIdChanged,nBlankMoved)
        fprintf('1(b) %s: variables whose special codes or number of valid values differ within a group: %i (should be 0); non-id variables with no groups for their year: %i\n',testNames{testIdx},nGroupCountsDiffer,nNoGroups)
        fprintf('1(b) %s: smallest group shuffled %i; groups below 10 left: %i (should be 0); variables with fewer than 10 non-blank cells in all: %i\n',testNames{testIdx},minGroupSize,nSmallGroupsLeft,nTooFewVars)
        fprintf('1(b) %s: special-code cells %i, share left with the real code %8.4f (chance level from shuffling within groups, was 1 before)\n',testNames{testIdx},nSpecialCells,nSpecialSame/max(nSpecialCells,1))
        fprintf('1(b) %s: labelled codes absent from the randomized data: %i (should be 0)\n',testNames{testIdx},nCodesMissing)
        fprintf('1(b) %s: continuous variables %i, share of valid values equal to the real value %8.4f\n',testNames{testIdx},nCont,nContSame/max(nContValid,1))
        fprintf('1(b) %s: categorical variables %i, share of valid values equal to the real value %8.4f (chance level, from permuting)\n',testNames{testIdx},nCat,nCatSame/max(nCatValid,1))
    end
end

%% Part 4: codebook classification (public documentation only)
if doPart(4)==1
    for testIdx=find(doTest)
        fprintf('\n===== Part 4 (codebook), %s =====\n',testNames{testIdx})
        cbimport=ImportPSIDdata(psidJobs{testIdx},struct('datatype','rawdata'));
        varnames=setdiff(fieldnames(cbimport),{'datatype','isInjected'});
        typecount=zeros(1,3);
        nContNoSpecial=0;
        speciallabels={}; % 'type | value | label' of every special code, tallied below
        for vv=1:numel(varnames)
            cb=cbimport.(varnames{vv}).codebook;
            cbimport=rmfield(cbimport,varnames{vv});
            typecount=typecount+strcmp(cb.type,{'id','categorical','continuous'});
            if ~strcmp(cb.type,'id')
                fprintf('CB %-9s %-12s codes %3i ranges %i special %s | %s\n',varnames{vv},cb.type,numel(cb.codes),size(cb.ranges,1),mat2str(cb.specialcodes'),cb.label)
                if strcmp(cb.type,'continuous') && isempty(cb.specialcodes)
                    nContNoSpecial=nContNoSpecial+1;
                end
                % Labels of the special codes (value labels from the public codebook)
                for cc=1:numel(cb.codes)
                    if ismember(cb.codes(cc).value,cb.specialcodes)
                        thislabel=regexprep(strtrim(char(cb.codes(cc).label)),'\s+',' ');
                        fprintf('   SC %-12s %s | %s\n',num2str(cb.codes(cc).value),cb.type,thislabel)
                        speciallabels{end+1}=sprintf('%-11s | %-12s | %s',cb.type,num2str(cb.codes(cc).value),upper(thislabel));
                    end
                end
            end
        end
        clear cbimport
        fprintf('Part 4, %s: %i id, %i categorical, %i continuous variables; continuous with no special code: %i\n',testNames{testIdx},typecount(1),typecount(2),typecount(3),nContNoSpecial)
        % Tally of distinct (type, special code, label), most frequent first
        [ulabels,~,uidx]=unique(speciallabels);
        ucounts=accumarray(uidx(:),1);
        [ucounts,uorder]=sort(ucounts,'descend');
        fprintf('Part 4, %s: %i distinct special-code labels (count | type | value | label):\n',testNames{testIdx},numel(ulabels))
        for uu=1:numel(ulabels)
            fprintf('   SCTALLY %5i | %s\n',ucounts(uu),ulabels{uorder(uu)})
        end
    end
end

%% Parts 2 and 3: the data work, on randomized (part 2) and real (part 3) data
for partIdx=2:3
    if doPart(partIdx)==0
        continue
    end
    psidOptions=struct('datatype',datatypes{partIdx-1});
    for testIdx=find(doTest)
        fprintf('\n===== Part %i (%s), %s =====\n',partIdx,psidOptions.datatype,testNames{testIdx})
        cd(fullfile(testdir,testNames{testIdx}))
        if ~exist('./Data','dir'); mkdir('./Data'); end
        if ~exist('./SavedOutput/Graphs','dir'); mkdir('./SavedOutput/Graphs'); end
        psidJob=psidJobs{testIdx};
        tic;
        if testIdx==1 % Kaplan2012 (script)
            fulldataload=[2,0,0]; % rebuild from the raw extract
            savePSIDrawdata=0;
            paretoTopcode=1; % as set in Kaplan2012.m: Pareto correction of top-coded head labor income (paretoTopcodeCorrect.m)
            Kaplan2012_EmpiricalMoments_PSID;
            save(['./SavedOutput/Kaplan2012_TargetMoments_PSID_',psidOptions.datatype,'.mat'],'TargetMoments_PSID','InitialWealthParams')
            newOutput=struct('TargetMoments_PSID',TargetMoments_PSID,'InitialWealthParams',InitialWealthParams);
        elseif testIdx==2 % HVY2006 (script)
            figure_c=0;
            CreateFigures=1;
            HVY2006_DataWork;
            save(['./SavedOutput/HVY2006_Fig1and3_',psidOptions.datatype,'.mat'],'Fig1_Gini','Fig1_Mean','Fig1_Median','Fig3_RTFE_Gini','Fig3_RTFE_Mean','Fig3_RTFE_Median','Fig3_TFE_Gini','Fig3_TFE_Mean','Fig3_TFE_Median')
        elseif testIdx==3 % STY2004
            PSID=STY2004_PSIDDataWork(psidJob,fullfile(repdir,'AAArchived','StoreslettenTelmerYaron2004','HandInputs','STY2004_PSIDVariables.csv'),psidOptions);
            save(['./SavedOutput/STY2004_Data_PSID_',psidOptions.datatype,'.mat'],'PSID')
            newOutput=struct('PSID',PSID);
        elseif testIdx==4 % GP2002
            TableI=GP2002_PSIDDataWork(psidJob,['./Data/GP2002_PSIDimported_',psidOptions.datatype,'.mat'],1,psidOptions);
            save(['./SavedOutput/GP2002_TableI_',psidOptions.datatype,'.mat'],'TableI')
            newOutput=struct('TableI',TableI);
        end
        fprintf('Part %i (%s), %s: ran end to end in %8.1f seconds\n',partIdx,psidOptions.datatype,testNames{testIdx},toc)
        if partIdx==3 && ~isempty(savedOutputs{testIdx})
            oldOutput=load(savedOutputs{testIdx});
            outnames=fieldnames(newOutput);
            for outIdx=1:numel(outnames)
                if isequaln(newOutput.(outnames{outIdx}),oldOutput.(outnames{outIdx}))
                    fprintf('Part 3, %s: %s IDENTICAL to the replication''s saved output\n',testNames{testIdx},outnames{outIdx})
                else
                    fprintf('Part 3, %s: %s DIFFERENT from the replication''s saved output\n',testNames{testIdx},outnames{outIdx})
                end
            end
        end
        close all
        cd(testdir)
        clearvars -except doTest doPart testdir repdir testNames psidJobs savedOutputs datatypes partIdx psidOptions testIdx diaryfile
    end
end

fprintf('\n===== ImportPSIDrandomizeTests FINISHED %s =====\n',char(datetime('now')))
diary off

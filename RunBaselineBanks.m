% Runs any or all of the baseline test banks (the FHorz and InfHorz value fn, distribution and statistics banks, with every
% sub-bank they have: QH, EZ, GP, Ambiguity, VFIAlgo, EntryExit), for the server. Submitted by ../RunBaselineBanks.sh, which
% sits OUTSIDE vfitoolkitTests and runs this file from inside it. Layout on the server:
%   <run folder>/RunBaselineBanks.sh
%   <run folder>/VFIToolkit-matlab/      (copy the working tree, not a git checkout: uncommitted work is what is tested)
%   <run folder>/vfitoolkitTests/        (the whole folder, this file included)
%
% Each bank runs with its own driver's doPart, writes its own diary and figures into its own TestOutput/, and ends with its own
% CoreSummary verdict. run() changes into the bank's folder while it runs (the banks' addpaths are relative) and back
% afterwards. If a bank errors, the job stops there. Server jobs are limited to one day: pick the banks (and their doParts) so
% that the job fits.
%
% The banks run as scripts in this workspace, so this file's own variables carry the prefix RBB_ (no bank uses it).
% Between banks, 'clear all' (and close all) so they do not interfere with each other; RBB_doBank and RBB_banks
% are kept in the root appdata, which clear all does not touch, and read back after each clear.

% RBB_doBank: one entry per bank, in the order of the list below (1 runs it, 0 skips it)
RBB_doBank=ones(1,30);
RBB_banks={...
    'CoreFHorzTests/CoreFHorzTests.m';                                                                    % 1
    'CoreFHorzTests/withQuasiHyperbolicDiscounting/CoreFHorzQHTests.m';                                   % 2
    'CoreFHorzTests/withEpsteinZinPreferences/CoreFHorzEZTests.m';                                        % 3
    'CoreFHorzTests/withGulPesendorferPrefs/CoreFHorzGulPesendorferTests.m';                              % 4
    'CoreFHorzTests/withAmbiguityAversion/CoreFHorzAmbiguityTests.m';                                     % 5
    'CoreFHorzExpAssetTests/CoreFHorzExpAssetTests.m';                                                    % 6
    'CoreFHorzExpAssetTests/withQuasiHyperbolicDiscounting/CoreFHorzQHExpAssetTests.m';                   % 7
    'CoreFHorzExpAssetTests/withGulPesendorferPrefs/CoreFHorzGPExpAssetTests.m';                          % 8
    'CoreFHorzExpAssetUTests/CoreFHorzExpAssetUTests.m';                                                  % 9
    'CoreFHorzExpAssetUTests/withQuasiHyperbolicDiscounting/CoreFHorzQHExpAssetUTests.m';                 % 10
    'CoreFHorzExpAsseteTests/CoreFHorzExpAsseteTests.m';                                                  % 11
    'CoreFHorzExpAsseteTests/withQuasiHyperbolicDiscounting/CoreFHorzQHExpAsseteTests.m';                 % 12
    'CoreFHorzExpAssetzTests/CoreFHorzExpAssetzTests.m';                                                  % 13
    'CoreFHorzExpAssetzTests/withQuasiHyperbolicDiscounting/CoreFHorzQHExpAssetzTests.m';                 % 14
    'CoreFHorzExpAssetzeTests/CoreFHorzExpAssetzeTests.m';                                                % 15
    'CoreFHorzExpAssetzeTests/withQuasiHyperbolicDiscounting/CoreFHorzQHExpAssetzeTests.m';               % 16
    'CoreFHorzExpAssetsemizTests/CoreFHorzExpAssetsemizTests.m';                                          % 17
    'CoreFHorzExpAssetsemizTests/withQuasiHyperbolicDiscounting/CoreFHorzQHExpAssetsemizTests.m';         % 18
    'CoreFHorzRiskyAssetTests/CoreFHorzRiskyAssetTests.m';                                                % 19
    'CoreFHorzRiskyAssetTests/withEpsteinZinPreferences/CoreFHorzRiskyAssetEZTests.m';                    % 20
    'CoreFHorzRiskyAssetTests/withAmbiguityAversion/CoreFHorzRiskyAssetAmbiguityTests.m';                 % 21
    'CoreFHorzResidAssetTests/CoreFHorzResidAssetTests.m';                                                % 22
    'CoreFHorzPTypeTests/CoreFHorzPTypeTests.m';                                                          % 23
    'CoreInfHorzTests/CoreInfHorzTests.m';                                                                % 24
    'CoreInfHorzTests/with_CoreInfHorzVFIAlgoTests/CoreInfHorzVFIAlgoTests.m';                            % 25
    'CoreInfHorzTests/withQuasiHyperbolicDiscounting/CoreInfHorzQHTests.m';                               % 26
    'CoreInfHorzTests/withEpsteinZinPreferences/CoreInfHorzEZTests.m';                                    % 27
    'CoreInfHorzTests/withEntryExit/CoreInfHorzEntryExitTests.m';                                         % 28
    'CoreInfHorzPTypeTests/CoreInfHorzPTypeTests.m';                                                      % 29
    'CoreInfHorzInheritAssetTests/CoreInfHorzInheritAssetTests.m'};                                       % 30

if numel(RBB_doBank)~=numel(RBB_banks)
    error('RunBaselineBanks: RBB_doBank has %i entries but there are %i banks',numel(RBB_doBank),numel(RBB_banks))
end

addpath(genpath('../VFIToolkit-matlab/'))

fprintf('RunBaselineBanks, started %s, RBB_doBank=[%s] \n',char(datetime('now')),sprintf('%i',RBB_doBank))
gpuDevice()
setappdata(0,'RBB_doBank',RBB_doBank);
setappdata(0,'RBB_banks',RBB_banks);

for RBB_bb=1:numel(RBB_banks) % the range is fixed when the loop starts, so clear all inside it does not stop it
    if RBB_doBank(RBB_bb)==1
        fprintf('RunBaselineBanks, bank %i, %s, started %s \n',RBB_bb,RBB_banks{RBB_bb},char(datetime('now')))
        run(RBB_banks{RBB_bb})
        fprintf('RunBaselineBanks, bank %i, %s, finished %s \n',RBB_bb,RBB_banks{RBB_bb},char(datetime('now')))
        % so the banks do not interfere with each other
        close all
        clear all
        RBB_doBank=getappdata(0,'RBB_doBank');
        RBB_banks=getappdata(0,'RBB_banks');
        reset(gpuDevice); % free this bank's GPU memory before the next
    end
end
rmappdata(0,'RBB_doBank');
rmappdata(0,'RBB_banks');

fprintf('RunBaselineBanks, finished %s \n',char(datetime('now')))

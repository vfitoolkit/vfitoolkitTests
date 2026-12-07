% Runs any or all of the transition path test banks, for the server. Submitted by ../RunTPathBanks.sh, which sits
% OUTSIDE vfitoolkitTests and runs this file from inside it. Layout on the server:
%   <run folder>/RunTPathBanks.sh
%   <run folder>/VFIToolkit-matlab/      (copy the working tree, not a git checkout: uncommitted work is what is tested)
%   <run folder>/vfitoolkitTests/        (the whole folder, this file included)
%
% Each bank runs with its own driver's doPart, writes its own diary and figures into its own TestOutput/, and ends
% with its own CoreSummary verdict. run() changes into the bank's folder while it runs (the banks' addpaths are
% relative) and back afterwards. If a bank errors, the job stops there. Server jobs are limited to one day: pick
% the banks (and their doParts) so that the job fits.
%
% The banks run as scripts in this workspace, so this file's own variables carry the prefix RTB_ (no bank uses it).
% Between banks, 'clear all' (and close all) so they do not interfere with each other; RTB_doBank and RTB_banks
% are kept in the root appdata, which clear all does not touch, and read back after each clear.

% RTB_doBank: one entry per bank, in the order of the list below (1 runs it, 0 skips it)
RTB_doBank=[0,0,0,0,0,1,0,0,0,0,0,0,0,1,0,0]; % this job (doParts set in each driver): CoreFHorzUncertainTPathTests 10,15,16; CoreInfHorzUncertainTPathTests 9,13,14. Previous (12-08): CoreFHorzTPathPTypeTests 19; CoreInfHorzTPathPTypeTests 11. Previous (12-08): CoreFHorzTPathTests all 23 parts; CoreInfHorzTPathTests all 13 parts. Previous (12-07): CoreFHorzUncertainTPathTests 10; CoreFHorzTPathPTypeTests 18; CoreInfHorzUncertainTPathTests 9; CoreInfHorzTPathPTypeTests 10. Server job 12-07: banks 11,12,14 (EVmatmul ExpAssetz). Older (12-06 job: bank 6 doPart(7) green, bank 10 green, bank 11 crashed on the old n_d1=21 file). Previous: CoreFHorzUncertainTPathTests (again), CoreFHorzTPathExpAssetTests, CoreFHorzTPathExpAssetzTests, CoreInfHorzTPathTests, CoreInfHorzUncertainTPathTests (12-05 job: bank 6 ran, 343 checks 1 failed in doPart(7); bank 10 hit the GPU array limit on its fastOLG row, now n_d1=11)
RTB_banks={...
    'TransitionPaths/CoreFHorzTPathTests/CoreFHorzTPathTests.m';                                                % 1
    'TransitionPaths/CoreFHorzTPathTests/with_CoreFHorzTPathAlgoTests/CoreFHorzTPathAlgoTests.m';               % 2
    'TransitionPaths/CoreFHorzTPathTests/withEpsteinZinPreferences/CoreFHorzTPathEZTests.m';                     % 3
    'TransitionPaths/CoreFHorzTPathTests/withQuasiHyperbolicDiscounting/CoreFHorzTPathQHTests.m';                % 4
    'TransitionPaths/CoreFHorzTPathTests/withMultipleReveal/CoreFHorzTPathMultipleRevealTests.m';                % 5
    'TransitionPaths/CoreFHorzTPathTests/withUncertainTransitionPath/CoreFHorzUncertainTPathTests.m';            % 6
    'TransitionPaths/CoreFHorzTPathPTypeTests/CoreFHorzTPathPTypeTests.m';                                       % 7
    'TransitionPaths/CoreFHorzTPathPTypeTests/with_CoreFHorzTPathPTypeAlgoTests/CoreFHorzTPathPTypeAlgoTests.m'; % 8
    'TransitionPaths/CoreFHorzTPathRiskyAssetTests/CoreFHorzTPathRiskyAssetTests.m';                             % 9
    'TransitionPaths/CoreFHorzTPathExpAssetTests/CoreFHorzTPathExpAssetTests.m';                                 % 10
    'TransitionPaths/CoreFHorzTPathExpAssetzTests/CoreFHorzTPathExpAssetzTests.m';                               % 11
    'TransitionPaths/CoreInfHorzTPathTests/CoreInfHorzTPathTests.m';                                             % 12
    'TransitionPaths/CoreInfHorzTPathTests/with_CoreInfHorzTPathAlgoTests/CoreInfHorzTPathAlgoTests.m';          % 13
    'TransitionPaths/CoreInfHorzTPathTests/withUncertainTransitionPath/CoreInfHorzUncertainTPathTests.m';        % 14
    'TransitionPaths/CoreInfHorzTPathPTypeTests/CoreInfHorzTPathPTypeTests.m';                                   % 15
    'TransitionPaths/CoreInfHorzTPathPTypeTests/with_CoreInfHorzTPathPTypeAlgoTests/CoreInfHorzTPathPTypeAlgoTests.m'}; % 16

if numel(RTB_doBank)~=numel(RTB_banks)
    error('RunTPathBanks: RTB_doBank has %i entries but there are %i banks',numel(RTB_doBank),numel(RTB_banks))
end

addpath(genpath('../VFIToolkit-matlab/'))

fprintf('RunTPathBanks, started %s, RTB_doBank=[%s] \n',char(datetime('now')),sprintf('%i',RTB_doBank))
gpuDevice()
setappdata(0,'RTB_doBank',RTB_doBank);
setappdata(0,'RTB_banks',RTB_banks);

for RTB_bb=1:numel(RTB_banks) % the range is fixed when the loop starts, so clear all inside it does not stop it
    if RTB_doBank(RTB_bb)==1
        fprintf('RunTPathBanks, bank %i, %s, started %s \n',RTB_bb,RTB_banks{RTB_bb},char(datetime('now')))
        run(RTB_banks{RTB_bb})
        fprintf('RunTPathBanks, bank %i, %s, finished %s \n',RTB_bb,RTB_banks{RTB_bb},char(datetime('now')))
        % so the banks do not interfere with each other
        close all
        clear all
        RTB_doBank=getappdata(0,'RTB_doBank');
        RTB_banks=getappdata(0,'RTB_banks');
        reset(gpuDevice); % free this bank's GPU memory before the next
    end
end
rmappdata(0,'RTB_doBank');
rmappdata(0,'RTB_banks');

fprintf('RunTPathBanks, finished %s \n',char(datetime('now')))

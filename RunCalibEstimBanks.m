% Runs any or all of the calibration and estimation test banks, for the server. Submitted by ../RunCalibEstimBanks.sh, which
% sits OUTSIDE vfitoolkitTests and runs this file from inside it. Layout on the server:
%   <run folder>/RunCalibEstimBanks.sh
%   <run folder>/VFIToolkit-matlab/      (copy the working tree, not a git checkout: uncommitted work is what is tested)
%   <run folder>/vfitoolkitTests/        (the whole folder, this file included)
%
% Each bank runs with its own driver's doPart, writes its own diary into its own TestOutput/ (the withMaxLikelihood banks write
% into their parent bank's TestOutput/), and ends with its own CoreSummary verdict. run() changes into the bank's folder while
% it runs (the banks' addpaths are relative) and back afterwards. If a bank errors, the job stops there. Server jobs are
% limited to one day: pick the banks (and their doParts) so that the job fits.
%
% The banks run as scripts in this workspace, so this file's own variables carry the prefix RCB_ (no bank uses it).
% Between banks, 'clear all' (and close all) so they do not interfere with each other; RCB_doBank and RCB_banks
% are kept in the root appdata, which clear all does not touch, and read back after each clear.

% RCB_doBank: one entry per bank, in the order of the list below (1 runs it, 0 skips it)
RCB_doBank=[0,0,0,0,0,0,1,1,0,1,1]; % this job (12-08, doParts set in each driver): the CMA-ES parts after cmaes_vfitoolkit returns its best-ever point (015fefd4): EstimFHorzMLETests 5 and 8; EstimFHorzMLEAltEndoTests 6; EstimFHorzPTypeMLETests 3; EstimFHorzPTypeMLEAltEndoTests 5
RCB_banks={...
    'CalibAndEstim/CalibFHorzTests/CalibFHorzTests.m';                                                                    % 1
    'CalibAndEstim/CalibFHorzPTypeTests/CalibFHorzPTypeTests.m';                                                          % 2
    'CalibAndEstim/CalibInfHorzTests/CalibInfHorzTests.m';                                                                % 3
    'CalibAndEstim/CalibInfHorzPTypeTests/CalibInfHorzPTypeTests.m';                                                      % 4
    'CalibAndEstim/CalibStationaryGeneralEqmTests/CalibStationaryGeneralEqmTests.m';                                      % 5
    'CalibAndEstim/EstimFHorzTests/EstimFHorzTests.m';                                                                    % 6
    'CalibAndEstim/EstimFHorzTests/withMaxLikelihood/EstimFHorzMLETests.m';                                               % 7
    'CalibAndEstim/EstimFHorzTests/withMaxLikelihood/withAlternativeEndoStates/EstimFHorzMLEAltEndoTests.m';              % 8
    'CalibAndEstim/EstimFHorzPTypeTests/EstimFHorzPTypeTests.m';                                                          % 9
    'CalibAndEstim/EstimFHorzPTypeTests/withMaxLikelihood/EstimFHorzPTypeMLETests.m';                                     % 10
    'CalibAndEstim/EstimFHorzPTypeTests/withMaxLikelihood/withAlternativeEndoStates/EstimFHorzPTypeMLEAltEndoTests.m'};   % 11

if numel(RCB_doBank)~=numel(RCB_banks)
    error('RunCalibEstimBanks: RCB_doBank has %i entries but there are %i banks',numel(RCB_doBank),numel(RCB_banks))
end

addpath(genpath('../VFIToolkit-matlab/'))

fprintf('RunCalibEstimBanks, started %s, RCB_doBank=[%s] \n',char(datetime('now')),sprintf('%i',RCB_doBank))
gpuDevice()
setappdata(0,'RCB_doBank',RCB_doBank);
setappdata(0,'RCB_banks',RCB_banks);

for RCB_bb=1:numel(RCB_banks) % the range is fixed when the loop starts, so clear all inside it does not stop it
    if RCB_doBank(RCB_bb)==1
        fprintf('RunCalibEstimBanks, bank %i, %s, started %s \n',RCB_bb,RCB_banks{RCB_bb},char(datetime('now')))
        run(RCB_banks{RCB_bb})
        fprintf('RunCalibEstimBanks, bank %i, %s, finished %s \n',RCB_bb,RCB_banks{RCB_bb},char(datetime('now')))
        % so the banks do not interfere with each other
        close all
        clear all
        RCB_doBank=getappdata(0,'RCB_doBank');
        RCB_banks=getappdata(0,'RCB_banks');
        reset(gpuDevice); % free this bank's GPU memory before the next
    end
end
rmappdata(0,'RCB_doBank');
rmappdata(0,'RCB_banks');

fprintf('RunCalibEstimBanks, finished %s \n',char(datetime('now')))

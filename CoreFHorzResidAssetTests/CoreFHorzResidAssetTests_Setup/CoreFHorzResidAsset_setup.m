% Setup so that use the same d,a,z,e,semiz in all the models that use them

% I put everything in vfoptionsbaseline and simoptionsbaseline, so can then
% copy out of these later for each case.

% The residual asset has NO decision variable of its own (unlike the experience asset, which
% has d2). So d1 is labour supply, and dsemiz is the semi-exogenous decision, and dsemiz is
% always the LAST d. d2 exists only for the cross-tests that compare against ExperienceAsset
% and against a two-endogenous-state model; the sixteen main variants never use it.
n_d1=7; % labour supply
n_d2=3; % only for CrossTests4 and CrossTests6 (an ExperienceAsset-shaped decision)
n_dsemiz=2; % semiz decision, always the last d

n_d_withoutd1=0;
n_d_withd1=n_d1;
n_d_withoutd1semiz=n_dsemiz;
n_d_withd1semiz=[n_d1,n_dsemiz];
% The 'with d2' versions, for CrossTests4 and CrossTests6
n_d_withoutd1_withd2=n_d2;
n_d_withd1_withd2=[n_d1,n_d2];
n_d_withoutd1semiz_withd2=[n_d2,n_dsemiz];
n_d_withd1semiz_withd2=[n_d1,n_d2,n_dsemiz];

n_r=13; % the residual asset (lag of consumption)
% Note: n_r>=2 is required. With n_r=1 the r_griddiff=r_grid(2:end)-r_grid(1:end-1) used to
% build the interpolation weights is empty, and indexing it errors. So the single-point
% degenerate trick that works for z does NOT work for r; CrossTests5 freezes the residual asset
% by pinning rprimeFn instead of by shrinking the grid.
n_a=[101,n_r];
n_a_big=[151,n_r]; % to test Grid Interpolation
% Note on the size of n_a_big: rprime is indexed by (d,a1prime,a1,semiz,z,e), so the
% rprimeIndexes/rprimeProbs arrays scale with n_a(1) SQUARED (the experience asset's aprimeFn
% arrays scale only with n_d2*n_a2, which is nothing by comparison). 1001 as used by the
% ExpAsset bank is far out of reach here. 151 is the same call made for the RiskyAsset 2A
% tests; tune down to 126 if a given GPU still runs out of memory.
n_z=5;
n_semiz=2; % hardcoded into SemiExoStateFn
n_e=3;

N_j=20;

d1_grid=linspace(0,1,n_d1)'; % d1, labour supply
d2_grid=linspace(0,1,n_d2)'; % d2, only for CrossTests4 and CrossTests6
dsemiz_grid=[0;1]; % dsemiz, the semi-exogenous decision (search effort)
d_grid_withoutd1=[];
d_grid_withd1=d1_grid;
d_grid_withoutd1semiz=dsemiz_grid;
d_grid_withd1semiz=[d1_grid; dsemiz_grid];
d_grid_withoutd1_withd2=d2_grid;
d_grid_withd1_withd2=[d1_grid; d2_grid];
d_grid_withoutd1semiz_withd2=[d2_grid; dsemiz_grid];
d_grid_withd1semiz_withd2=[d1_grid; d2_grid; dsemiz_grid];

a1_grid=5*linspace(0,1,n_a(1))'.^3;
a1_grid_big=5*linspace(0,1,n_a_big(1))'.^3; % to test Grid Interpolation (same grid, just more points)
r_grid=linspace(0,2,n_r)'; % the residual asset: lag of consumption
a_grid=[a1_grid;r_grid];
a_grid_big=[a1_grid_big;r_grid];

% setup z
[z_grid,pi_z]=discretizeAR1_FarmerToda(0,0.9,0.03,n_z);
z_grid=exp(z_grid);

% setup e
[e_grid,pi_e]=discretizeAR1_FarmerToda(0,0,0.1,n_e);
pi_e=pi_e(1,:)';
e_grid=exp(e_grid);
vfoptionsbaseline.n_e=n_e;
vfoptionsbaseline.e_grid=e_grid;
vfoptionsbaseline.pi_e=pi_e;

simoptionsbaseline.n_e=vfoptionsbaseline.n_e;
simoptionsbaseline.e_grid=vfoptionsbaseline.e_grid;
simoptionsbaseline.pi_e=vfoptionsbaseline.pi_e;

% setup semiz
vfoptionsbaseline.n_semiz=n_semiz;
vfoptionsbaseline.semiz_grid=[0; 1]; % interpretation: 1 is employed, 0 is not-employed
vfoptionsbaseline.SemiExoStateFn=@(n,nprime,dsemiz,probfindjob,problosejob) CoreFHorzResidAssetSetup_SemiExoStateFn(n,nprime,dsemiz,probfindjob,problosejob);

% We also need to tell simoptions about the semi-exogenous states
simoptionsbaseline.n_semiz=vfoptionsbaseline.n_semiz;
simoptionsbaseline.semiz_grid=vfoptionsbaseline.semiz_grid;
simoptionsbaseline.SemiExoStateFn=vfoptionsbaseline.SemiExoStateFn;

%% Residual Asset
% rprimeFn gives the value of rprime as a function of (d,a1prime,a1,semiz,z,e). Note that r
% itself is NOT one of the inputs -- that absence is the defining feature of the residual asset.
% semiz and e ARE inputs, because r is a budget residual (this period's consumption) and both
% of them shift the budget.
% Each subcode wraps rprimeFn_CoreTestResidAsset in an anonymous function whose argument list
% is exactly that variant's, passing 1 for whichever of d1/semiz/z/e the variant does not have.
vfoptionsbaseline.residualasset=1;
simoptionsbaseline.residualasset=1;
% simoptionsbaseline.rprimeFn= is set per variant (the wrapper differs by variant)
% simoptionsbaseline.a_grid=
% simoptionsbaseline.d_grid=
% simoptionsbaseline.z_grid=

%% Now some parameters that models use

Params.beta=0.95; % discount factor
DiscountFactorParamNames={'beta'};

Params.mewj=ones(1,N_j)/N_j;
AgeWeightParamNames={'mewj'};

% Preferences
Params.sigma=2; % CES utility param for consumption
Params.eta=1.5; % curvature of leisure
Params.varphi=0.8; % relative weight of leisure in utility
Params.habit=0.2; % weight on the lag of consumption (the residual asset) in the utility fn
% Note: habit is what makes the residual asset payoff-relevant. Without it the whole bank would
% be vacuous -- V would not vary in r and every check would pass on a degenerate model. Each
% subcode prints a 'Residual asset matters' line as a guard against exactly that.
% habit is kept small (0.2) relative to the pension (0.5) and the top of r_grid (2) so that the
% c>habit*clag feasibility region stays large. Some -Inf region is expected and is fine (the
% c>0 constraint already produces one); the guard is there to catch the case where it is all of it.

% Prices
Params.w=1;
Params.r=0.05;

% Retirement
Params.Jr=16;
Params.pension=0.5;
Params.agej=1:1:N_j;

% Earnings
Params.kappa_j=[0.5:0.1:1,ones(1,9),zeros(1,5)];

% When using semiz
Params.uempbenefit=0.2;
Params.searcheffortcost=0.6;
Params.probfindjob=0.7;
Params.problosejob=0.3;

% Only used by CrossTests4 and CrossTests6, which give the model an ExperienceAsset-shaped
% decision d2 so that the residual asset and the experience asset can be made to coincide.
Params.phi1=0.3; % ratio at which (1-d2) is converted into rprime/a2prime

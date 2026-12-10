function output=CoreFHorz_Refusals_with3A(n_a,N_j,a_grid,Params,DiscountFactorParamNames)
% Refusals that go with three (or four) standard endogenous states under divide-and-conquer and the grid
% interpolation layer. Each refusal lives in a top-level command, so each is checked through that command.
% n_a and a_grid are the with3A ones ([n_a1,n_a2,n_a3] and the stacked grid). No d, no z, no e.
% (TransitionPath_Case1_FHorz and TransitionPath_Case1_FHorz_PType have the same transition-path refusal as
% ValueFnOnTransPath_Case1_FHorz, but reaching it needs a whole general eqm setup, so it is checked here
% through ValueFnOnTransPath_Case1_FHorz only.)

ReturnFn3=@(a1prime,a2prime,a3prime,a1,a2,a3,r,w,kappa_j,sigma,agej,Jr,pension,phi1,phi2,phi3) ReturnFn_nod_noz_noe_nosemiz_with3A(a1prime,a2prime,a3prime,a1,a2,a3,r,w,kappa_j,sigma,agej,Jr,pension,phi1,phi2,phi3);

%% 1. Five standard endogenous states: divide-and-conquer and the grid interpolation layer allow at most four
n_a5=[n_a,2,2];
a_grid5=[a_grid;0;1;0;1];
% (a4 and a5 are ignored by the ReturnFn; the refusal comes before the ReturnFn is ever evaluated)
ReturnFn5=@(a1prime,a2prime,a3prime,a4prime,a5prime,a1,a2,a3,a4,a5,r,w,kappa_j,sigma,agej,Jr,pension,phi1,phi2,phi3) ReturnFn_nod_noz_noe_nosemiz_with3A(a1prime,a2prime,a3prime,a1,a2,a3,r,w,kappa_j,sigma,agej,Jr,pension,phi1,phi2,phi3);

vfoptions=struct();
vfoptions.divideandconquer=1;
refused=0;
try
    ValueFnIter_Case1_FHorz(0,n_a5,0,N_j,[],a_grid5,[],[],ReturnFn5,Params,DiscountFactorParamNames,[],vfoptions);
catch ME
    refused=contains(ME.message,'allow at most four endogenous states');
end
fprintf('Refusal: five standard endogenous states with divide-and-conquer, this should be one: %i \n',refused)

vfoptions=struct();
vfoptions.gridinterplayer=1;
vfoptions.ngridinterp=5;
refused=0;
try
    ValueFnIter_Case1_FHorz(0,n_a5,0,N_j,[],a_grid5,[],[],ReturnFn5,Params,DiscountFactorParamNames,[],vfoptions);
catch ME
    refused=contains(ME.message,'allow at most four endogenous states');
end
fprintf('Refusal: five standard endogenous states with grid interpolation layer, this should be one: %i \n',refused)

%% 2. Quasi-hyperbolic discounting with three standard endogenous states and divide-and-conquer (the QH codes do not Kron a2,a3)
vfoptions=struct();
vfoptions.divideandconquer=1;
vfoptions.exoticpreferences='QuasiHyperbolic';
vfoptions.quasi_hyperbolic='Naive';
ParamsQH=Params;
ParamsQH.beta0=0.9;
refused=0;
try
    ValueFnIter_Case1_FHorz(0,n_a,0,N_j,[],a_grid,[],[],ReturnFn3,ParamsQH,DiscountFactorParamNames,[],vfoptions);
catch ME
    refused=contains(ME.message,'Quasi-hyperbolic discounting with vfoptions.divideandconquer=1 or vfoptions.gridinterplayer=1 only allows one or two standard endogenous states');
end
fprintf('Refusal: quasi-hyperbolic with three standard endogenous states and divide-and-conquer, this should be one: %i \n',refused)

%% 3. Transition path with three standard endogenous states and divide-and-conquer (the TPath codes do not Kron a2,a3)
vfoptions=struct();
vfoptions.divideandconquer=1;
transpathoptions=struct();
T=5;
refused=0;
try
    ValueFnOnTransPath_Case1_FHorz(struct(), struct(), T, [], [], Params, 0, n_a, 0, N_j, [], a_grid, [], [], DiscountFactorParamNames, ReturnFn3, transpathoptions, vfoptions);
catch ME
    refused=contains(ME.message,'On a transition path, vfoptions.divideandconquer=1 and vfoptions.gridinterplayer=1 only allow one or two standard endogenous states');
end
fprintf('Refusal: ValueFnOnTransPath with three standard endogenous states and divide-and-conquer, this should be one: %i \n',refused)

%%
output=struct(); % not currently used

end

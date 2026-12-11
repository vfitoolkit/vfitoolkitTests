function output=CoreInfHorzTPath_ExpAsset_Refusal_with2A1(T,PricePath,ParamPath,n_z,z_grid,pi_z,Params,DiscountFactorParamNames)
% Experience asset with TWO standard endogenous states on an InfHorz transition path: the transition path experience
% asset codes only have DC1 single steps, so TransitionPath_InfHorz must refuse divideandconquer=1 (alone and with
% gridinterplayer=1; gridinterplayer=1 alone is refused by the single step whatever the number of states). The refusal
% comes before any solving, so V_final and AgentDist_initial are placeholders and the (small, made-up) model is never
% solved.

n_d=3; % d2, drives the experience asset
d_grid=linspace(0,1,n_d)';
n_a=[21,5,7]; % [a1, a1_2, a2 (experience asset)]
a_grid=[5*linspace(0,1,n_a(1))'.^3; linspace(0,1,n_a(2))'; linspace(0.5,2,n_a(3))'];
ReturnFn=@(d2,a1prime,a1_2prime,a1,a1_2,a2,z,r,w) -((1+r)*a1+a1_2+w*z*a2*(1-d2)-a1prime-a1_2prime).^2;
FnsToEvaluate.assets=@(d2,a1prime,a1_2prime,a1,a1_2,a2,z) a1+a1_2;
GeneralEqmEqns.dummy=@(assets) 0;

vfoptions=struct();
vfoptions.experienceasset=1;
vfoptions.aprimeFn=@(d2,a2) 0.9*a2+d2;
simoptions=struct();
simoptions.experienceasset=1;
simoptions.aprimeFn=vfoptions.aprimeFn;
simoptions.d_grid=d_grid;
simoptions.a_grid=a_grid;
transpathoptions=struct();
transpathoptions.GEnewprice=3;
transpathoptions.GEnewprice3.howtoupdate={'dummy','r',0,0.1};
transpathoptions.maxiter=1;

labels={'divideandconquer=1','divideandconquer=1 and gridinterplayer=1'};
for cc=1:2
    vfoptions1=vfoptions;
    simoptions1=simoptions;
    vfoptions1.divideandconquer=1;
    if cc==2
        vfoptions1.gridinterplayer=1;
        vfoptions1.ngridinterp=5;
        simoptions1.gridinterplayer=1;
        simoptions1.ngridinterp=5;
    end
    errmsg='';
    try
        TransitionPath_InfHorz(PricePath, ParamPath, T, [], [], n_d, n_a, n_z, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params, DiscountFactorParamNames, transpathoptions, simoptions1, vfoptions1, []);
    catch ME
        errmsg=ME.message;
    end
    refused=contains(errmsg,'On an InfHorz transition path, vfoptions.divideandconquer=1 with an experience asset only allows one standard endogenous state');
    fprintf('TransitionPath_InfHorz, experienceasset with two standard endogenous states and %s refused, not refused, this should be zero: %i \n',labels{cc},~refused)
    if ~refused
        fprintf('    the error was: %s \n',errmsg)
    end
end

output=struct();
end

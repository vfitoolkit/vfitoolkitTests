function output=CoreInfHorz_ExpAsset_Refusal_with2A1(n_z,z_grid,pi_z,Params,DiscountFactorParamNames)
% InfHorz experience asset with TWO standard endogenous states: the divide-and-conquer and grid interpolation
% codes only handle one standard endogenous state, so divideandconquer=1 (ValueFnIter_InfHorz), gridinterplayer=1
% (ValueFnIter_InfHorz_ExpAsset) and both must be refused. Checked as a set. The refusals come before any
% solving, so the (small, made-up) model is never solved.

n_d=3; % d2, drives the experience asset
d_grid=linspace(0,1,n_d)';
n_a=[21,5,7]; % [a1, a1_2, a2 (experience asset)]
a_grid=[5*linspace(0,1,n_a(1))'.^3; linspace(0,1,n_a(2))'; linspace(0.5,2,n_a(3))'];
ReturnFn=@(d2,a1prime,a1_2prime,a1,a1_2,a2,z,r,w) -((1+r)*a1+a1_2+w*z*a2*(1-d2)-a1prime-a1_2prime).^2;
vfoptions=struct();
vfoptions.experienceasset=1;
vfoptions.aprimeFn=@(d2,a2) 0.9*a2+d2;

labels={'divideandconquer=1','gridinterplayer=1','divideandconquer=1 and gridinterplayer=1'};
expected={'alongside an experience asset while using divide-and-conquer','alongside an experience asset while using grid interpolation layer','alongside an experience asset while using divide-and-conquer'};
for cc=1:3
    vfoptions1=vfoptions;
    if cc==1 || cc==3
        vfoptions1.divideandconquer=1;
    end
    if cc==2 || cc==3
        vfoptions1.gridinterplayer=1;
        vfoptions1.ngridinterp=5;
    end
    errmsg='';
    try
        ValueFnIter_InfHorz(n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptions1);
    catch ME
        errmsg=ME.message;
    end
    refused=contains(errmsg,expected{cc});
    fprintf('InfHorz experienceasset with two standard endogenous states and %s refused, not refused, this should be zero: %i \n',labels{cc},~refused)
    if ~refused
        fprintf('    the error was: %s \n',errmsg)
    end
end

output=struct();
end

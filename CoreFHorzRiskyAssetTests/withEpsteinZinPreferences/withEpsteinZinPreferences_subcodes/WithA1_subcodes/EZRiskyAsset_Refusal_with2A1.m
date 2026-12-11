function output=EZRiskyAsset_Refusal_with2A1(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,vfoptionsbaseline)
% Epstein-Zin riskyasset with TWO standard endogenous states: the divide-and-conquer and grid interpolation
% codes only handle one (they go straight to the DC1/GI1 raws), so ValueFnIter_FHorz_EpsteinZin must refuse
% divideandconquer=1, gridinterplayer=1 and both. Checked as a set. The refusal comes before any solving, so
% the ReturnFn (the withA1 one, ignoring a1_2) is never evaluated.
% n_a, a_grid are the withA1 ones; a binary a1_2 is spliced in as in the vNM with2A1 tier.

n_a1_1=n_a(1); n_a2risky=n_a(2);
a1_1_grid=a_grid(1:n_a1_1);
a2_grid=a_grid(n_a1_1+1:end);
n_a=[n_a1_1,2,n_a2risky];
a_grid=[a1_1_grid;[0;1];a2_grid];

vfoptions=struct();
vfoptions.riskyasset=1;
vfoptions.refine_d=[0,1,1];
vfoptions.aprimeFn=vfoptionsbaseline.aprimeFn;
vfoptions.n_u=vfoptionsbaseline.n_u;
vfoptions.u_grid=vfoptionsbaseline.u_grid;
vfoptions.pi_u=vfoptionsbaseline.pi_u;
vfoptions.exoticpreferences='EpsteinZin';
vfoptions.EZutils=0;
vfoptions.EZriskaversion='ezgamma';
vfoptions.EZeis='ezphi';

ReturnFn=@(savings,a1prime,a1_2prime,a1,a1_2,a2,z,r,w,kappa_j,r_a1,agej,Jr,pension) EZRiskyReturnFn_cons_nod1_z_noe_nosemiz_withA1(savings,a1prime,a1,a2,z,r,w,kappa_j,r_a1,agej,Jr,pension);

labels={'divideandconquer=1','gridinterplayer=1','divideandconquer=1 and gridinterplayer=1'};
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
        ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptions1);
    catch ME
        errmsg=ME.message;
    end
    refused=contains(errmsg,'Epstein-Zin preferences with riskyasset and vfoptions.divideandconquer=1 or vfoptions.gridinterplayer=1 only allow one standard endogenous state');
    fprintf('EZ riskyasset with two standard endogenous states and %s refused, not refused, this should be zero: %i \n',labels{cc},~refused)
    if ~refused
        fprintf('    the error was: %s \n',errmsg)
    end
end

output=struct();
end

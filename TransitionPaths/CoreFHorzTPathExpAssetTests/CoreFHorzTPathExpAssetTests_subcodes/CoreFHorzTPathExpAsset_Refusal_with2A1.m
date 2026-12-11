function output=CoreFHorzTPathExpAsset_Refusal_with2A1(T,PricePath,ParamPath,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,Params,DiscountFactorParamNames,AgeWeightParamNames,vfoptionsbaseline,simoptionsbaseline)
% Experience asset with TWO standard endogenous states on a transition path: the transition path experience asset
% codes only have DC1/GI1 single steps, so TransitionPath_Case1_FHorz and ValueFnOnTransPath_Case1_FHorz must refuse
% divideandconquer=1, gridinterplayer=1 and both. Checked as a set (2 commands x 3 option combinations). The refusals
% come before any solving, so V_final, Policy_final and AgentDist_initial are placeholders, and the ReturnFn (the
% one-standard-state one, ignoring a1_2) is never evaluated.
% n_a, a_grid are the bank's [a1, experience asset]; a binary a1_2 is spliced in between.

n_a=[n_a(1),2,n_a(2)];
a_grid=[a_grid(1:n_a(1));[0;1];a_grid(n_a(1)+1:end)];

ReturnFn=@(d2,a1prime,a1_2prime,a1,a1_2,a2,r,w,kappa_j,sigma,agej,Jr,pension) ReturnFn_nod1_noz_noe_nosemiz(d2,a1prime,a1,a2,r,w,kappa_j,sigma,agej,Jr,pension);
FnsToEvaluate.assets=@(d2,a1prime,a1_2prime,a1,a1_2,a2) a1+a1_2+a2;
GeneralEqmEqns.dummy=@(assets) 0;

vfoptions=struct();
vfoptions.experienceasset=1;
vfoptions.aprimeFn=vfoptionsbaseline.aprimeFn;
simoptions=struct();
simoptions.experienceasset=1;
simoptions.aprimeFn=simoptionsbaseline.aprimeFn;
simoptions.d_grid=d_grid;
simoptions.a_grid=a_grid;
transpathoptions=struct();
transpathoptions.fastOLG=0;
transpathoptions.GEnewprice=3;
transpathoptions.GEnewprice3.howtoupdate={'dummy','r',0,0.1};
transpathoptions.maxiter=1;

labels={'divideandconquer=1','gridinterplayer=1','divideandconquer=1 and gridinterplayer=1'};
cmds={'TransitionPath_Case1_FHorz','ValueFnOnTransPath_Case1_FHorz'};
for cmd=1:2
    for cc=1:3
        vfoptions1=vfoptions;
        simoptions1=simoptions;
        if cc==1 || cc==3
            vfoptions1.divideandconquer=1;
        end
        if cc==2 || cc==3
            vfoptions1.gridinterplayer=1;
            vfoptions1.ngridinterp=5;
            simoptions1.gridinterplayer=1;
            simoptions1.ngridinterp=5;
        end
        errmsg='';
        try
            if cmd==1
                TransitionPath_Case1_FHorz(PricePath, ParamPath, T, [], [], [], n_d, n_a, n_z, N_j, d_grid,a_grid,z_grid, pi_z, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params, DiscountFactorParamNames, AgeWeightParamNames, transpathoptions, simoptions1, vfoptions1);
            else
                ValueFnOnTransPath_Case1_FHorz(PricePath, ParamPath, T, [], [], Params, n_d, n_a, n_z, N_j, d_grid, a_grid,z_grid, pi_z, DiscountFactorParamNames, ReturnFn, transpathoptions, vfoptions1);
            end
        catch ME
            errmsg=ME.message;
        end
        refused=contains(errmsg,'with an experience asset only allow one standard endogenous state');
        fprintf('%s, experienceasset with two standard endogenous states and %s refused, not refused, this should be zero: %i \n',cmds{cmd},labels{cc},~refused)
        if ~refused
            fprintf('    the error was: %s \n',errmsg)
        end
    end
end

output=struct();
end

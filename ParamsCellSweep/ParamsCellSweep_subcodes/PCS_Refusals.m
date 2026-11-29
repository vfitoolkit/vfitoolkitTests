function nfail=PCS_Refusals()
% Decisions D2 and D4 (compare mode only, because the old code only warned): a parameter name that
% is not in Params must ERROR, naming the parameter, instead of warning and silently using 0.
% Checked as a set:
%   D2 via the ReturnFn, names derived from the ReturnFn: caught first by the dispatchers' own check
%      ('Cannot find the parameter ... needed as an input to the ReturnFn'), InfHorz and FHorz
%   D2 via the ReturnFn, names passed explicitly (skips that check, so it reaches
%      CreateCellFromParams: 'Failed to find parameter'), InfHorz and FHorz
%   D4 via the discount factor (InfHorz reads it directly first: 'Unrecognized field name'; FHorz
%      reaches CreateVectorFromParams: 'Failed to find parameter')
% Each must error with a message naming notaparam; the message is printed so you can see which
% check caught it. The catch here is the assertion itself (the call is expected to error).

n_d=9;
n_a=51;
n_z=3;
N_j=5;
d_grid=linspace(0,1,n_d)';
a_grid=5*linspace(0,1,n_a)'.^3;
[z_grid,pi_z]=discretizeAR1_FarmerToda(0,0.9,0.03,n_z);
z_grid=exp(z_grid);

Params.beta=0.95;
Params.sigma=2;
Params.eta=1.5;
Params.varphi=0.8;
Params.w=1;
Params.r=0.05;
Params.Jr=4;
Params.pension=0.5;
Params.agej=1:1:N_j;
Params.kappa_j=ones(1,N_j);

ReturnFnIH=@(d,aprime,a,z,r,w,sigma,eta,varphi) PCS_IH_ReturnFn_d_z(d,aprime,a,z,r,w,sigma,eta,varphi);
ReturnFnFH=@(d,aprime,a,z,r,w,kappa_j,sigma,eta,varphi,agej,Jr,pension) PCS_FH_ReturnFn_d_z(d,aprime,a,z,r,w,kappa_j,sigma,eta,varphi,agej,Jr,pension);
% notaparam is a ReturnFn input that is not in Params (it is ignored by the return fn itself)
ReturnFnIH_missing=@(d,aprime,a,z,r,w,sigma,eta,varphi,notaparam) PCS_IH_ReturnFn_d_z(d,aprime,a,z,r,w,sigma,eta,varphi);
ReturnFnFH_missing=@(d,aprime,a,z,r,w,kappa_j,sigma,eta,varphi,agej,Jr,pension,notaparam) PCS_FH_ReturnFn_d_z(d,aprime,a,z,r,w,kappa_j,sigma,eta,varphi,agej,Jr,pension);
NamesIH_missing={'r','w','sigma','eta','varphi','notaparam'};
NamesFH_missing={'r','w','kappa_j','sigma','eta','varphi','agej','Jr','pension','notaparam'};

nfail=0;
vfoptions=struct();

for cc=1:6
    erred=0; msg='';
    try
        if cc==1
            label='D2 InfHorz, ReturnFn param, names from ReturnFn';
            ValueFnIter_InfHorz(n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z,ReturnFnIH_missing,Params,{'beta'},[],vfoptions);
        elseif cc==2
            label='D2 FHorz, ReturnFn param, names from ReturnFn';
            ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFnFH_missing,Params,{'beta'},[],vfoptions);
        elseif cc==3
            label='D2 InfHorz, ReturnFn param, names passed explicitly';
            ValueFnIter_InfHorz(n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z,ReturnFnIH_missing,Params,{'beta'},NamesIH_missing,vfoptions);
        elseif cc==4
            label='D2 FHorz, ReturnFn param, names passed explicitly';
            ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFnFH_missing,Params,{'beta'},NamesFH_missing,vfoptions);
        elseif cc==5
            label='D4 InfHorz, discount factor param';
            ValueFnIter_InfHorz(n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z,ReturnFnIH,Params,{'beta','notaparam'},[],vfoptions);
        elseif cc==6
            label='D4 FHorz, discount factor param';
            ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFnFH,Params,{'beta','notaparam'},[],vfoptions);
        end
    catch err
        erred=1; msg=err.message;
    end
    ok=erred && contains(msg,'notaparam');
    fprintf('%-52s errors naming notaparam, this should be one: %i  [message: %s] \n',label,ok,msg)
    nfail=nfail+(~ok);
end

% Discriminator: the same calls with every parameter present must NOT error (otherwise the checks
% above would pass for the wrong reason).
ValueFnIter_InfHorz(n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z,ReturnFnIH,Params,{'beta'},[],vfoptions);
ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFnFH,Params,{'beta'},[],vfoptions);
ValueFnIter_InfHorz(n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z,ReturnFnIH,Params,{'beta'},NamesIH_missing(1:end-1),vfoptions);
ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFnFH,Params,{'beta'},NamesFH_missing(1:end-1),vfoptions);
fprintf('Refusal discriminator: the same calls with all parameters present (names derived and explicit) ran without error \n')

end

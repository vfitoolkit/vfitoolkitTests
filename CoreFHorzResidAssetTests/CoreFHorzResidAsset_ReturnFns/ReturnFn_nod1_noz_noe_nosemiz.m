function F=ReturnFn_nod1_noz_noe_nosemiz(a1prime,a1,clag,r,w,kappa_j,sigma,agej,Jr,pension,habit)
% clag is the residual asset: the lag of consumption. It sits in the argument list where the
% experience asset's a2 would sit. The interest rate is r in the parameter list, so the
% residual asset state is named clag rather than r (same convention as LifeCycleModel38).

F=-Inf;

if agej<Jr
    c=(1+r)*a1+w*kappa_j-a1prime;
else
    c=(1+r)*a1+pension-a1prime;
end

% c must stay in lockstep with rprimeFn_CoreTestResidAsset: they are the same object.
if c>habit*clag
    F=((c-habit*clag)^(1-sigma)-1)/(1-sigma);
end


end

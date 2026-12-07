function F=EstimFHorzMLEAltEndo_ReturnFn_RiskyAsset(h,sav,a1prime,a1,a2,z,r,w,sigma,psi,eta)
% The return function of the bank's risky-asset model: hours h (d1, in the return function only), savings sav (d3, put into the
% risky portfolio, in the return function and in aprimeFn; the risky share d2 is in aprimeFn only, so not here), the safe asset a1
% (standard endogenous state), the risky portfolio a2 (the risky asset, its return already realized), productivity z.

F=-Inf;
c=w*z*h+(1+r)*a1+a2-a1prime-sav;
if c>0
    F=c^(1-sigma)/(1-sigma)-psi*h^(1+eta)/(1+eta);
end

end

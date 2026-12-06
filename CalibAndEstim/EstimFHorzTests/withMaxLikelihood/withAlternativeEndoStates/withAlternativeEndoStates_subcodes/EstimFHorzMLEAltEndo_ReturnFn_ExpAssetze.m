function F=EstimFHorzMLEAltEndo_ReturnFn_ExpAssetze(h,aprime,a,H,z,e,r,w,sigma,psi,eta)
% The return function of the bank's model with z and e (parts 9 and 10, every kind of experience asset): hours h (d2, which the
% experience asset H depends on), assets a (standard endogenous state), human capital H (the experience asset), productivity z
% (Markov) and e (iid).

F=-Inf;
c=(1+r)*a+w*H*z*e*h-aprime;
if c>0
    F=c^(1-sigma)/(1-sigma)-psi*h^(1+eta)/(1+eta);
end

end

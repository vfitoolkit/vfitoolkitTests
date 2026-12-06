function F=EstimFHorzMLEAltEndo_ReturnFn_ExpAssetu(h,aprime,a,H,z,r,w,sigma,psi,eta)
% The return function of the bank's experience-asset (experienceassetu) model: hours h (d2, which the experience asset H depends
% on), assets a (standard endogenous state), human capital H (the experience asset), productivity z.

F=-Inf;
c=(1+r)*a+w*H*z*h-aprime;
if c>0
    F=c^(1-sigma)/(1-sigma)-psi*h^(1+eta)/(1+eta);
end

end

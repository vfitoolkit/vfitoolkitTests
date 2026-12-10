function rprime=rprimeFn_CoreTestResidAsset(d1,a1prime,a1,semiz,z,e,r,w,kappa_j,agej,Jr,pension,uempbenefit)
% rprime is this period's consumption, which is next period's lag of consumption.
%
% Note that r (the residual asset itself) is NOT an input. That is the defining feature of the
% residual asset: rprime is a function of (d,a1prime,a1,semiz,z,e) only.
%
% Each subcode wraps this in an anonymous function whose argument list is exactly that
% variant's, passing 1 for whichever of d1/semiz/z/e the variant does not have. semiz=1 is the
% employed state, so the nosemiz variants take the same budget as an employed semiz agent.
%
% This must stay in lockstep with the ReturnFns: the c computed here and the c computed there
% are the same object. If they drift, the residual asset stops being the model's consumption
% and every cross-test that pins rprime against a known formulation will fail.
%
% Note: the semiz decision dsemiz does not appear. Search effort is a utility cost, not a
% budget cost (same convention as the ExpAsset bank), so it does not enter consumption.

if agej<Jr
    if semiz==1
        rprime=(1+r)*a1+w*kappa_j*d1*z*e-a1prime;
    else
        rprime=(1+r)*a1+uempbenefit-a1prime;
    end
else
    rprime=(1+r)*a1+pension-a1prime;
end

end

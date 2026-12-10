function F=ReturnFn_withd2_nod1_z_noe_nosemiz(d2,a1prime,a1,clag,z,r,w,kappa_j,sigma,agej,Jr,pension,habit)
% For CrossTests4 (vs ExperienceAsset) and CrossTests6 (vs a two-endogenous-state model).
%
% This ONE file serves both sides of those tests. The residual asset and the experience asset
% occupy the same slot in the argument list, so on the ResidualAsset side the fourth argument is
% the residual asset (lag of consumption) and on the ExperienceAsset side it is a2 -- and the
% return function treats them identically. That is what makes the two models literally the same
% model rather than merely similar ones.
%
% d2 deliberately does NOT appear in F. It drives only the transition (rprime on one side,
% a2prime on the other), which is exactly the object under test.

F=-Inf;

if agej<Jr
    c=(1+r)*a1+w*kappa_j*z-a1prime;
else
    c=(1+r)*a1+pension-a1prime;
end

if c>habit*clag
    F=((c-habit*clag)^(1-sigma)-1)/(1-sigma);
end


end

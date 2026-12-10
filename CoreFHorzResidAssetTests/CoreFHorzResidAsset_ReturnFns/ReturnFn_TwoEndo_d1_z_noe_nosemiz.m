function F=ReturnFn_TwoEndo_d1_z_noe_nosemiz(d1,a1prime,a2prime,a1,a2,z,r,w,kappa_j,sigma,varphi,eta,agej,Jr,pension,habit)
% For CrossTests6 (rprime-on-grid vs two-endogenous-state). See
% ReturnFn_TwoEndo_nod1_z_noe_nosemiz.

F=-Inf;

if agej<Jr
    c=(1+r)*a1+w*kappa_j*d1*z-a1prime;
else
    c=(1+r)*a1+pension-a1prime;
end

if c>habit*a2 && d1<1
    F=((c-habit*a2)^(1-sigma)-1)/(1-sigma)+varphi*((1-d1)^(1-eta)-1)/(1-eta);
end


end

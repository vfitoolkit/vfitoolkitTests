function F=ReturnFn_withd2_d1_z_noe_nosemiz(d1,d2,a1prime,a1,clag,z,r,w,kappa_j,sigma,varphi,eta,agej,Jr,pension,habit)
% For CrossTests4 and CrossTests6. See ReturnFn_withd2_nod1_z_noe_nosemiz for why one file
% serves both the ResidualAsset and the ExperienceAsset / TwoEndo side.

F=-Inf;

if agej<Jr
    c=(1+r)*a1+w*kappa_j*d1*z-a1prime;
else
    c=(1+r)*a1+pension-a1prime;
end

if c>habit*clag && d1<1
    F=((c-habit*clag)^(1-sigma)-1)/(1-sigma)+varphi*((1-d1)^(1-eta)-1)/(1-eta);
end


end

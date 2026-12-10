function F=ReturnFn_plain_d1_z_noe_nosemiz(d1,a1prime,a1,z,r,w,kappa_j,sigma,varphi,eta,agej,Jr,pension)
% For CrossTests5 (plain vs frozen residual asset). See ReturnFn_plain_nod1_z_noe_nosemiz.

F=-Inf;

if agej<Jr
    c=(1+r)*a1+w*kappa_j*d1*z-a1prime;
else
    c=(1+r)*a1+pension-a1prime;
end

if c>0 && d1<1
    F=(c^(1-sigma)-1)/(1-sigma)+varphi*((1-d1)^(1-eta)-1)/(1-eta);
end


end

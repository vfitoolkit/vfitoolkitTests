function F=ReturnFn_d1_z_e_nosemiz(d1,a1prime,a1,clag,z,e,r,w,kappa_j,sigma,varphi,eta,agej,Jr,pension,habit)

F=-Inf;

if agej<Jr
    c=(1+r)*a1+w*kappa_j*d1*z*e-a1prime;
else
    c=(1+r)*a1+pension-a1prime;
end

if c>habit*clag && d1<1
    F=((c-habit*clag)^(1-sigma)-1)/(1-sigma)+varphi*((1-d1)^(1-eta)-1)/(1-eta);
end


end

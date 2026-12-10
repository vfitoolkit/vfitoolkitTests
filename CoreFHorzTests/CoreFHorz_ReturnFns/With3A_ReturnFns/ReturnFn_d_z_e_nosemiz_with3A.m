function F=ReturnFn_d_z_e_nosemiz_with3A(d,a1prime,a2prime,a3prime,a1,a2,a3,z,e,r,w,kappa_j,sigma,eta,varphi,agej,Jr,pension,phi1,phi2,phi3)

F=-Inf;

if agej<Jr
    c=(1+r)*a1+w*kappa_j*z*e*d-a1prime+a2-a2prime+0.5*(a3-a3prime);
else
    c=(1+r)*a1+pension-a1prime+a2-a2prime+0.5*(a3-a3prime);
end

if c>0 && d<1
    F=(c^(1-sigma)-1)/(1-sigma)+varphi*((1-d)^(1-eta)-1)/(1-eta);
    if agej<Jr
        F=F+phi1*a2^phi2+phi3*a3; % give utility from a2 (and a3), but only during working ages (saves me doing a decent job of setting up model, as households want some amount of a2, but sell it all when they retire)
    end
end


end
function F=ReturnFn_nod1_z_e_semiz_with3A(d2,a1prime,a2prime,a3prime,a1,a2,a3,semiz,z,e,r,w,kappa_j,sigma,agej,Jr,pension,eta,varphi,uempbenefit,searcheffortcost,phi1,phi2,phi3)

F=-Inf;

if agej<Jr
    c=(1+r)*a1+w*kappa_j*semiz*z*e+uempbenefit*(1-semiz)-a1prime+a2-a2prime+0.5*(a3-a3prime);
else
    c=(1+r)*a1+pension-a1prime+a2-a2prime+0.5*(a3-a3prime);
end

if c>0
    F=(c^(1-sigma)-1)/(1-sigma)-searcheffortcost*d2;
    if agej<Jr
        F=F+phi1*a2^phi2+phi3*a3; % give utility from a2 (and a3) during working ages
    end
end


end

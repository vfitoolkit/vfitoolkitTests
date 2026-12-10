function F=ReturnFn_plain_d1_z_noe_semiz(d1,dsemiz,a1prime,a1,semiz,z,r,w,kappa_j,sigma,varphi,eta,agej,Jr,pension,uempbenefit,searcheffortcost)
% For CrossTests5 (plain vs frozen residual asset). No residual asset, no habit term.

F=-Inf;

if agej<Jr
    if semiz==1
        c=(1+r)*a1+w*kappa_j*d1*z-a1prime;
    else
        c=(1+r)*a1+uempbenefit-a1prime;
    end
else
    c=(1+r)*a1+pension-a1prime;
end

if c>0 && d1<1
    F=(c^(1-sigma)-1)/(1-sigma)+varphi*((1-d1)^(1-eta)-1)/(1-eta)-searcheffortcost*dsemiz;
end


end

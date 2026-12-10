function F=ReturnFn_nod1_noz_e_nosemiz(a1prime,a1,clag,e,r,w,kappa_j,sigma,agej,Jr,pension,habit)

F=-Inf;

if agej<Jr
    c=(1+r)*a1+w*kappa_j*e-a1prime;
else
    c=(1+r)*a1+pension-a1prime;
end

if c>habit*clag
    F=((c-habit*clag)^(1-sigma)-1)/(1-sigma);
end


end

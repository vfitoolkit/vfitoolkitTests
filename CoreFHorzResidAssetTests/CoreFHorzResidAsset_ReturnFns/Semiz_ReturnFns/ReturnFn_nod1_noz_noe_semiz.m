function F=ReturnFn_nod1_noz_noe_semiz(dsemiz,a1prime,a1,clag,semiz,r,w,kappa_j,sigma,agej,Jr,pension,habit,uempbenefit,searcheffortcost)
% Argument order is (d..., a1prime, a1, r, semiz, z, e, params...), so clag comes before semiz.
% dsemiz is the LAST d (the residual asset has no decision of its own, so with nod1 it is the
% only d).

F=-Inf;

if agej<Jr
    if semiz==1
        c=(1+r)*a1+w*kappa_j-a1prime;
    else
        c=(1+r)*a1+uempbenefit-a1prime;
    end
else
    c=(1+r)*a1+pension-a1prime;
end

if c>habit*clag
    F=((c-habit*clag)^(1-sigma)-1)/(1-sigma)-searcheffortcost*dsemiz;
end


end

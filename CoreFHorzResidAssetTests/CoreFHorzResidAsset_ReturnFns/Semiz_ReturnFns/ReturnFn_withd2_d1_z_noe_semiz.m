function F=ReturnFn_withd2_d1_z_noe_semiz(d1,d2,dsemiz,a1prime,a1,clag,semiz,z,r,w,kappa_j,sigma,varphi,eta,agej,Jr,pension,habit,uempbenefit,searcheffortcost)
% For CrossTests4 (vs ExperienceAsset). d2 drives the transition only; dsemiz is the last d.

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

if c>habit*clag && d1<1
    F=((c-habit*clag)^(1-sigma)-1)/(1-sigma)+varphi*((1-d1)^(1-eta)-1)/(1-eta)-searcheffortcost*dsemiz;
end


end

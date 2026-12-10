function F=ReturnFn_TwoEndo_nod1_z_noe_nosemiz(a1prime,a2prime,a1,a2,z,r,w,kappa_j,sigma,agej,Jr,pension,habit)
% For CrossTests6 (rprime-on-grid vs two-endogenous-state). Here a2 is an ordinary second
% endogenous state and a2prime is chosen directly, with a2_grid=r_grid. This is the same
% payoff as ReturnFn_withd2_nod1_z_noe_nosemiz -- a2 sits where clag sits, and a2prime plays
% d2's role of driving the transition without entering F.

F=-Inf;

if agej<Jr
    c=(1+r)*a1+w*kappa_j*z-a1prime;
else
    c=(1+r)*a1+pension-a1prime;
end

if c>habit*a2
    F=((c-habit*a2)^(1-sigma)-1)/(1-sigma);
end


end

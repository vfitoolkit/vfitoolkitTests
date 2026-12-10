function F=ReturnFn_RDEU_infeasiblelowz(aprime,a,z,r,w,kappa_j,sigma,agej,Jr,pension,zcut)
% ReturnFn_nod_z_noe_nosemiz, except that having no assets with z below zcut is infeasible (F=-Inf
% whatever the choice). So V is -Inf at (a=0, lowest z), and the expectation of next period value at
% aprime=0 meets a -Inf outcome: with positive probability from some current z, and with zero
% probability from others (when that transition probability is zero). Used to test how the
% rank-dependent expectation handles -Inf and zero probabilities.

F=-Inf;

if a<=0 && z<zcut
    return
end

if agej<Jr
    c=(1+r)*a+w*kappa_j*z-aprime;
else
    c=(1+r)*a+pension-aprime;
end

if c>0
    F=(c^(1-sigma)-1)/(1-sigma);
end


end

function F=ReturnFn_plain_nod1_z_noe_nosemiz(a1prime,a1,z,r,w,kappa_j,sigma,agej,Jr,pension)
% For CrossTests5 (plain vs frozen residual asset). No residual asset in the argument list at
% all, and no habit term -- this is the plain baseline FHorz model. The residual-asset side of
% that test wraps this in an anonymous function that takes clag and ignores it.

F=-Inf;

if agej<Jr
    c=(1+r)*a1+w*kappa_j*z-a1prime;
else
    c=(1+r)*a1+pension-a1prime;
end

if c>0
    F=(c^(1-sigma)-1)/(1-sigma);
end


end

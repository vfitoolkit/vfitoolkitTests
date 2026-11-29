function F=PCS_IH_ReturnFn_d_z(d,aprime,a,z,r,w,sigma,eta,varphi)

F=-Inf;

c=(1+r)*a+w*d*z-aprime;

if c>0 && d<1
    F=(c^(1-sigma)-1)/(1-sigma)+varphi*((1-d)^(1-eta)-1)/(1-eta);
end


end

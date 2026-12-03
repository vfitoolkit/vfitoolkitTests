function F=ReturnFn_FHorz_GEbyage(aprime,a,z,r,w,tau,Tr,theta,H,kappa_j,sigma)
% doPart(19) model (CoreStationaryGE_FHorz_GEbyage): exogenous labor, and an age-dependent transfer
% theta*H_j, where H is a general eqm price that depends on age (in eqm, the mean assets of age j).
% H is N_j-by-1, so the toolkit passes the age-j element here.
c=(1+r)*a+(1-tau)*w*kappa_j*z+Tr+theta*H-aprime;

F=-Inf;
if c>0
    F=(c^(1-sigma))/(1-sigma);
end

end

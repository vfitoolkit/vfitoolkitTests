function aprime=aprimeFn_CoreTestResidAsset(d2,phi1)
% A MEMORYLESS transition: aprime depends on d2 and on nothing else.
%
% This is the whole trick behind CrossTests4 and CrossTests6. The experience asset's aprimeFn
% can see a2, and the residual asset's rprimeFn can see (a1prime,a1,shocks); neither can see
% what the other sees, so the two families do not nest in general. But when the transition
% depends on d2 alone, both families are computing the same map from d2 to the same next-period
% value, and landing it on the same grid by the same lower-point-plus-probability scheme. The
% two models are then identical, and V/Policy/StationaryDist must agree bit-exact.
%
% Used from both sides:
%   ExperienceAsset:   aprimeFn=@(d2,a2,phi1)                aprimeFn_CoreTestResidAsset(d2,phi1);
%   ResidualAsset:     rprimeFn=@(d1,d2,a1prime,a1,z,phi1)   aprimeFn_CoreTestResidAsset(d2,phi1);
%   TwoEndo (CrossTests6): a2prime is chosen directly, with d2_grid=r_grid.

aprime=phi1*(1-d2);

end

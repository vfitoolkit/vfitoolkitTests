function R=PCS_ParamClassDevice()
% Decisions D1 and D3: CreateVectorFromParams turned every parameter into a CPU double (it writes
% into zeros(1,n), after gather). The cell must give the same answers:
%   D1: a single-precision parameter is stored as double(value) in the cell
%   D3: a gpuArray parameter stays on the GPU in the cell (no gather), and the entry functions
%       gather the ReturnFn parameters when vfoptions.parallel<2
% Each case is compared with ITS OWN baseline (single(0.05) is not 0.05, so the single case is
% not expected to equal the plain double case).

n_d=9;
n_a=101;
n_z=5;
N_j=20;
d_grid=linspace(0,1,n_d)';
a_grid=5*linspace(0,1,n_a)'.^3;
[z_grid,pi_z]=discretizeAR1_FarmerToda(0,0.9,0.03,n_z);
z_grid=exp(z_grid);

Params.beta=0.95;
DiscountFactorParamNames={'beta'};
Params.sigma=2;
Params.eta=1.5;
Params.varphi=0.8;
Params.w=1;
Params.r=0.05;
Params.Jr=16;
Params.pension=0.5;
Params.agej=1:1:N_j;
Params.kappa_j=[0.5:0.1:1,ones(1,9),zeros(1,5)];

ReturnFnIH=@(d,aprime,a,z,r,w,sigma,eta,varphi) PCS_IH_ReturnFn_d_z(d,aprime,a,z,r,w,sigma,eta,varphi);
ReturnFnFH=@(d,aprime,a,z,r,w,kappa_j,sigma,eta,varphi,agej,Jr,pension) PCS_FH_ReturnFn_d_z(d,aprime,a,z,r,w,kappa_j,sigma,eta,varphi,agej,Jr,pension);

%% D1: single-precision scalar parameter, InfHorz GPU
P=Params;
P.r=single(0.05);
vfoptions=struct();
[V,Policy]=ValueFnIter_InfHorz(n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z,ReturnFnIH,P,DiscountFactorParamNames,[],vfoptions);
R.D1_IH_singler.V=gather(V); R.D1_IH_singler.Policy=gather(Policy);
fprintf('D1_IH_singler done, class(V)=%s \n',class(gather(V)))

%% D1: single-precision age-dependent parameter, FHorz GPU
P=Params;
P.kappa_j=single(Params.kappa_j);
vfoptions=struct();
[V,Policy]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFnFH,P,DiscountFactorParamNames,[],vfoptions);
R.D1_FH_singlekappa.V=gather(V); R.D1_FH_singlekappa.Policy=gather(Policy);
fprintf('D1_FH_singlekappa done, class(V)=%s \n',class(gather(V)))

%% D1: integer parameter (arrayfun would do integer arithmetic if the class were kept)
P=Params;
P.w=int32(1);
vfoptions=struct();
[V,Policy]=ValueFnIter_InfHorz(n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z,ReturnFnIH,P,DiscountFactorParamNames,[],vfoptions);
R.D1_IH_int32w.V=gather(V); R.D1_IH_int32w.Policy=gather(Policy);
fprintf('D1_IH_int32w done \n')

%% D3: gpuArray scalar parameter, InfHorz on GPU (parallel=2) and on CPU (parallel=1)
P=Params;
P.w=gpuArray(1);
vfoptions=struct();
[V,Policy]=ValueFnIter_InfHorz(n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z,ReturnFnIH,P,DiscountFactorParamNames,[],vfoptions);
R.D3_IH_gpuw_GPU.V=gather(V); R.D3_IH_gpuw_GPU.Policy=gather(Policy);
fprintf('D3_IH_gpuw_GPU done \n')
vfoptions.parallel=1;
[V,Policy]=ValueFnIter_InfHorz(n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z,ReturnFnIH,P,DiscountFactorParamNames,[],vfoptions);
fprintf('D3_IH_gpuw_CPU: V is a gpuArray: %i (information only: 1 is a pre-existing InfHorz CPU defect, the gpuArray z_grid/pi_z from discretizeAR1_FarmerToda are never gathered) \n',isa(V,'gpuArray'))
R.D3_IH_gpuw_CPU.V=gather(V); R.D3_IH_gpuw_CPU.Policy=gather(Policy);
fprintf('D3_IH_gpuw_CPU done \n')

%% D3: gpuArray age-dependent parameter, FHorz on GPU (parallel=2) and on CPU (parallel=1)
P=Params;
P.kappa_j=gpuArray(Params.kappa_j);
vfoptions=struct();
[V,Policy]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFnFH,P,DiscountFactorParamNames,[],vfoptions);
R.D3_FH_gpukappa_GPU.V=gather(V); R.D3_FH_gpukappa_GPU.Policy=gather(Policy);
fprintf('D3_FH_gpukappa_GPU done \n')
vfoptions.parallel=1;
[V,Policy]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFnFH,P,DiscountFactorParamNames,[],vfoptions);
fprintf('D3_FH_gpukappa_CPU: V is a gpuArray (should be 0): %i \n',isa(V,'gpuArray'))
R.D3_FH_gpukappa_CPU.V=gather(V); R.D3_FH_gpukappa_CPU.Policy=gather(Policy);
fprintf('D3_FH_gpukappa_CPU done \n')

end

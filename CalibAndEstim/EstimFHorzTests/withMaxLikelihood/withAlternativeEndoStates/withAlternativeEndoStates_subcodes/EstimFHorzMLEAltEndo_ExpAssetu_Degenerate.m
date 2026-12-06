function output=EstimFHorzMLEAltEndo_ExpAssetu_Degenerate()
% doPart(2): an experience asset with a degenerate u against the same model written with a standard second endogenous state.
%
% The experience asset is H on the integer grid 0,1,2,3, with H'=aprimeFn(h,H,u)=min(H+h,3)*u and hours h in {0,1,2}. With u=1
% H' is always exactly a grid point, so the experience asset is the same as a standard endogenous state whose Policy row is the
% index of min(H+h,3): LogLikelihood_FHorz with experienceassetu (n_u=1) must equal LogLikelihood_FHorz on that two-standard-asset
% model, at every individual and age. a1 is a standard asset with the grid interpolation layer (L2flag 1, 2, 3 all used), with z.
% Then two discriminators:
%   u_grid=[1;1] with pi_u=[0.3;0.7] is the same model again (the two u points lead to the same H'), so the same likelihood
%   a genuine u (u_grid=[0.7;1.3], pi_u=[0.5;0.5]) is a different model, so a different likelihood

N_j=4;
Params.w=1;
Params.kappa_j=[1,1.2,1.4,0.8];
Params.sig_y=0.3;
Params.sig_H=0.4;
Params.sig_a_j=[0.3,0.4,0.5,0.6];

n_a1=5; nH=4;
a1_grid=3*linspace(0,1,n_a1)'.^2;
H_grid=[0;1;2;3];
n_a=[n_a1,nH];
a_grid=[a1_grid;H_grid];
N_a=prod(n_a);
n_d=3; d_grid=[0;1;2];
n_z=2; z_grid=[0.9;1.1]; pi_z=[0.8,0.2; 0.3,0.7];
N_z=2;
ngi=3;

%% The Policy: d, a1' (lower grid point), [a2' for the standard version], L2, L2flag
PolicyU=zeros(4,N_a,N_z,N_j); % experienceassetu: d, a1', L2, L2flag
PolicyS=zeros(5,N_a,N_z,N_j); % standard: d, a1', a2', L2, L2flag
for jj=1:N_j
    for iz=1:N_z
        for ia=1:N_a
            [ia1,iH]=ind2sub(n_a,ia);
            idh=mod(ia1+2*iH+iz+jj,n_d)+1;
            a1low=mod(ia1+iH+iz+jj,n_a1-1)+1;
            L2=mod(ia1+iz+jj,ngi+1)+1;
            L2flag=mod(ia1+iH+iz+jj,3)+1;
            iHp=min((iH-1)+(idh-1),3)+1; % the index of min(H+h,3) (the grids are the integers 0,1,2,3 and 0,1,2)
            PolicyU(:,ia,iz,jj)=[idh;a1low;L2;L2flag];
            PolicyS(:,ia,iz,jj)=[idh;a1low;iHp;L2;L2flag];
        end
    end
end
PolicyU=gpuArray(reshape(PolicyU,[4,n_a,n_z,N_j]));
PolicyS=gpuArray(reshape(PolicyS,[5,n_a,n_z,N_j]));

jequaloneDist=zeros(N_a,N_z);
jequaloneDist(1,1)=0.3; jequaloneDist(2,1)=0.2; jequaloneDist(1+n_a1,2)=0.4; jequaloneDist(2+n_a1,2)=0.1; % a1 points 1,2 and H points 0,1
jequaloneDist=gpuArray(reshape(jequaloneDist,[n_a,n_z]));

FnsToEvaluateU.earn=@(h,aprime,a,H,z,w,kappa_j) w*kappa_j*z*(H+1)*h;
FnsToEvaluateU.assets=@(h,aprime,a,H,z) a;
FnsToEvaluateU.Hobs=@(h,aprime,a,H,z) H;
FnsToEvaluateS.earn=@(h,aprime1,aprime2,a,H,z,w,kappa_j) w*kappa_j*z*(H+1)*h;
FnsToEvaluateS.assets=@(h,aprime1,aprime2,a,H,z) a;
FnsToEvaluateS.Hobs=@(h,aprime1,aprime2,a,H,z) H;
MeasurementError.earn.sigma='sig_y';
MeasurementError.assets.sigma='sig_a_j';
MeasurementError.Hobs.sigma='sig_H';

Age=[1,2,3,4; 2,3,4,NaN; 1,NaN,3,4; 3,4,NaN,NaN; 4,NaN,NaN,NaN; 1,2,NaN,4; 1,2,3,4];
N=size(Age,1);
Data.age=Age;
Data.earn=NaN(N,4); Data.assets=NaN(N,4); Data.Hobs=NaN(N,4);
for ii=1:N
    for tt=1:4
        if ~isnan(Age(ii,tt))
            Data.earn(ii,tt)=1.5+1.2*sin(2*ii+tt);
            Data.assets(ii,tt)=1.2+0.8*sin(ii+3*tt);
            Data.Hobs(ii,tt)=1.5+1.2*sin(3*ii+tt);
        end
    end
end
Data.earn(1,2)=NaN; Data.Hobs(6,1)=NaN;

simoptionsS.gridinterplayer=1; simoptionsS.ngridinterp=ngi;
simoptionsU=simoptionsS;
simoptionsU.experienceassetu=1;
simoptionsU.aprimeFn=@(h,H,u) min(H+h,3)*u;
simoptionsU.n_u=1; simoptionsU.u_grid=1; simoptionsU.pi_u=1;

[LogLS,LogLiS,LogLijS]=LogLikelihood_FHorz(Data,MeasurementError,jequaloneDist,PolicyS,FnsToEvaluateS,Params,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,simoptionsS);
[LogLU,LogLiU,LogLijU,PopDistU]=LogLikelihood_FHorz(Data,MeasurementError,jequaloneDist,PolicyU,FnsToEvaluateU,Params,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,simoptionsU);
[~,~,~,PopDistS]=LogLikelihood_FHorz(Data,MeasurementError,jequaloneDist,PolicyS,FnsToEvaluateS,Params,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,simoptionsS);
LogLijS=gather(LogLijS); LogLijU=gather(LogLijU);
fin=~isnan(LogLijS);
fprintf('Degenerate: LogL=%.6f (informational) \n',gather(LogLS))
fprintf('Degenerate: experienceassetu with n_u=1 vs a standard second asset, LogLij, this should be zero: %.3e, NaN-pattern mismatches, this should be zero: %i \n',max([0;abs(LogLijU(fin)-LogLijS(fin))]),sum(isnan(LogLijU(:))~=isnan(LogLijS(:))))
fprintf('Degenerate: experienceassetu with n_u=1 vs a standard second asset, LogLi, this should be zero: %.3e \n',CoreMaxAbs(gather(LogLiU-LogLiS)))
fprintf('Degenerate: experienceassetu with n_u=1 vs a standard second asset, PopDist, this should be zero: %.3e \n',CoreMaxAbs(gather(PopDistU(:)-PopDistS(:))))

% Two u points that lead to the same H': the same model
simoptionsU2=simoptionsU;
simoptionsU2.n_u=2; simoptionsU2.u_grid=[1;1]; simoptionsU2.pi_u=[0.3;0.7];
[LogLU2,LogLiU2]=LogLikelihood_FHorz(Data,MeasurementError,jequaloneDist,PolicyU,FnsToEvaluateU,Params,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,simoptionsU2);
fprintf('Degenerate: u_grid=[1;1] with pi_u=[0.3;0.7] vs n_u=1, LogLi, this should be zero: %.3e \n',CoreMaxAbs(gather(LogLiU2-LogLiU)))

% A genuine u: a different model (H' is off the grid, so it is spread over two grid points)
simoptionsU3=simoptionsU;
simoptionsU3.n_u=2; simoptionsU3.u_grid=[0.7;1.3]; simoptionsU3.pi_u=[0.5;0.5];
LogLU3=LogLikelihood_FHorz(Data,MeasurementError,jequaloneDist,PolicyU,FnsToEvaluateU,Params,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,simoptionsU3);
fprintf('Degenerate: a genuine u changes the likelihood, |LogL difference|, this should NOT be zero: %.3e \n',abs(gather(LogLU3-LogLU)))

output.LogLS=gather(LogLS);
output.LogLU=gather(LogLU);
output.LogLU2=gather(LogLU2);
output.LogLU3=gather(LogLU3);
end

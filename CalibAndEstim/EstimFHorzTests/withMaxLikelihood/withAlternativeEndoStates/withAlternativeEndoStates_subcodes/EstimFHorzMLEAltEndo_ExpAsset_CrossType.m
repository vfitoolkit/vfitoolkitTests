function output=EstimFHorzMLEAltEndo_ExpAsset_CrossType()
% doPart(8): identities between the kinds of experience asset (and a standard endogenous state), each paired with a discriminator
% that must differ, on one tiny hand-built model: a1 (grid interpolation layer, L2flag 1, 2, 3 all used) and H on the grid
% 0,1,2,3, hours h in {0,1,2}, z and e, N_j=4.
%   (a) experienceasset with H'=min(H+h,3) (always a grid point) vs the same model with H a standard second endogenous state
%       whose Policy row is the index of min(H+h,3): LogLi and PopDist identical
%   (b) experienceasset with H'=0.7*H+c1*h (off the grid) vs experienceassetu with n_u=1, u=1, H'=(0.7*H+c1*h)*u: identical
%   (c) experienceassetz with an aprimeFn that ignores z vs (b) experienceasset: identical; with H'=(0.7*H+c1*h)*z: different
%   (d) experienceassete with an aprimeFn that ignores e vs (b): identical; with H'=(0.7*H+c1*h)*e: different
%   (e) experienceassetze with H'=(0.7*H+c1*h)*z (ignoring e) vs experienceassetz with the same: identical; with
%       H'=(0.7*H+c1*h)*z*e: different

N_j=4;
Params.w=1;
Params.kappa_j=[1,1.2,1.4,0.8];
Params.c1=0.6;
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
n_e=2; e_grid=[0.95;1.05]; pi_e=[0.4;0.6];
N_e=2;
ngi=3;

%% The Policy: d, a1' (lower grid point), [a2' for the standard version], L2, L2flag
PolicyX=zeros(4,N_a,N_z,N_e,N_j); % experience asset: d, a1', L2, L2flag
PolicyS=zeros(5,N_a,N_z,N_e,N_j); % standard: d, a1', a2', L2, L2flag
for jj=1:N_j
    for ie=1:N_e
        for iz=1:N_z
            for ia=1:N_a
                [ia1,iH]=ind2sub(n_a,ia);
                idh=mod(ia1+2*iH+iz+ie+jj,n_d)+1;
                a1low=mod(ia1+iH+iz+2*ie+jj,n_a1-1)+1;
                L2=mod(ia1+iz+ie+jj,ngi+1)+1;
                L2flag=mod(ia1+iH+iz+jj,3)+1;
                iHp=min((iH-1)+(idh-1),3)+1; % the index of min(H+h,3) (the grids are the integers 0,1,2,3 and 0,1,2)
                PolicyX(:,ia,iz,ie,jj)=[idh;a1low;L2;L2flag];
                PolicyS(:,ia,iz,ie,jj)=[idh;a1low;iHp;L2;L2flag];
            end
        end
    end
end
PolicyX=gpuArray(reshape(PolicyX,[4,n_a,n_z,n_e,N_j]));
PolicyS=gpuArray(reshape(PolicyS,[5,n_a,n_z,n_e,N_j]));

jequaloneDist=zeros(N_a,N_z,N_e);
jequaloneDist(1,1,1)=0.2; jequaloneDist(2,1,2)=0.2; jequaloneDist(1+n_a1,2,1)=0.3; jequaloneDist(2+n_a1,2,2)=0.3; % a1 points 1,2 and H points 0,1
jequaloneDist=gpuArray(reshape(jequaloneDist,[n_a,n_z,n_e]));

FnsToEvaluateX.earn=@(h,aprime,a,H,z,e,w,kappa_j) w*kappa_j*z*e*(H+1)*h;
FnsToEvaluateX.assets=@(h,aprime,a,H,z,e) a;
FnsToEvaluateX.Hobs=@(h,aprime,a,H,z,e) H;
FnsToEvaluateS.earn=@(h,aprime1,aprime2,a,H,z,e,w,kappa_j) w*kappa_j*z*e*(H+1)*h;
FnsToEvaluateS.assets=@(h,aprime1,aprime2,a,H,z,e) a;
FnsToEvaluateS.Hobs=@(h,aprime1,aprime2,a,H,z,e) H;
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

simo0.gridinterplayer=1; simo0.ngridinterp=ngi;
simo0.n_e=n_e; simo0.e_grid=e_grid; simo0.pi_e=pi_e;

%% (a) experienceasset on the grid vs a standard second endogenous state
simoS=simo0;
simoA=simo0; simoA.experienceasset=1; simoA.aprimeFn=@(h,H) min(H+h,3);
[~,LogLiS,~,PopDistS]=LogLikelihood_FHorz(Data,MeasurementError,jequaloneDist,PolicyS,FnsToEvaluateS,Params,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,simoS);
[~,LogLiA,~,PopDistA]=LogLikelihood_FHorz(Data,MeasurementError,jequaloneDist,PolicyX,FnsToEvaluateX,Params,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,simoA);
fprintf('CrossType (a) experienceasset with H on the grid vs a standard second asset, LogLi, this should be zero: %.3e; PopDist, this should be zero: %.3e \n',CoreMaxAbs(gather(LogLiA-LogLiS)),CoreMaxAbs(gather(PopDistA(:)-PopDistS(:))))

%% (b) experienceasset vs experienceassetu with a degenerate u
simoB=simo0; simoB.experienceasset=1; simoB.aprimeFn=@(h,H,c1) 0.7*H+c1*h;
simoBu=simo0; simoBu.experienceassetu=1; simoBu.aprimeFn=@(h,H,u,c1) (0.7*H+c1*h)*u; simoBu.n_u=1; simoBu.u_grid=1; simoBu.pi_u=1;
[LogLB,LogLiB,~,PopDistB]=LogLikelihood_FHorz(Data,MeasurementError,jequaloneDist,PolicyX,FnsToEvaluateX,Params,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,simoB);
[~,LogLiBu,~,PopDistBu]=LogLikelihood_FHorz(Data,MeasurementError,jequaloneDist,PolicyX,FnsToEvaluateX,Params,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,simoBu);
fprintf('CrossType (b) experienceasset vs experienceassetu with n_u=1 and u=1, LogLi, this should be zero: %.3e; PopDist, this should be zero: %.3e \n',CoreMaxAbs(gather(LogLiB-LogLiBu)),CoreMaxAbs(gather(PopDistB(:)-PopDistBu(:))))

%% (c) experienceassetz
simoC=simo0; simoC.experienceassetz=1; simoC.aprimeFn=@(h,H,z,c1) 0.7*H+c1*h+0*z;
[~,LogLiC]=LogLikelihood_FHorz(Data,MeasurementError,jequaloneDist,PolicyX,FnsToEvaluateX,Params,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,simoC);
simoC2=simo0; simoC2.experienceassetz=1; simoC2.aprimeFn=@(h,H,z,c1) (0.7*H+c1*h)*z;
[LogLC2,LogLiC2]=LogLikelihood_FHorz(Data,MeasurementError,jequaloneDist,PolicyX,FnsToEvaluateX,Params,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,simoC2);
fprintf('CrossType (c) experienceassetz with an aprimeFn that ignores z vs experienceasset, LogLi, this should be zero: %.3e \n',CoreMaxAbs(gather(LogLiC-LogLiB)))
fprintf('CrossType (c) experienceassetz with H''=(0.7*H+c1*h)*z changes the likelihood, |LogL difference|, this should NOT be zero: %.3e \n',abs(gather(LogLC2-LogLB)))

%% (d) experienceassete
simoD=simo0; simoD.experienceassete=1; simoD.aprimeFn=@(h,H,e,c1) 0.7*H+c1*h+0*e;
[~,LogLiD]=LogLikelihood_FHorz(Data,MeasurementError,jequaloneDist,PolicyX,FnsToEvaluateX,Params,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,simoD);
simoD2=simo0; simoD2.experienceassete=1; simoD2.aprimeFn=@(h,H,e,c1) (0.7*H+c1*h)*e;
LogLD2=LogLikelihood_FHorz(Data,MeasurementError,jequaloneDist,PolicyX,FnsToEvaluateX,Params,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,simoD2);
fprintf('CrossType (d) experienceassete with an aprimeFn that ignores e vs experienceasset, LogLi, this should be zero: %.3e \n',CoreMaxAbs(gather(LogLiD-LogLiB)))
fprintf('CrossType (d) experienceassete with H''=(0.7*H+c1*h)*e changes the likelihood, |LogL difference|, this should NOT be zero: %.3e \n',abs(gather(LogLD2-LogLB)))

%% (e) experienceassetze
simoE=simo0; simoE.experienceassetze=1; simoE.aprimeFn=@(h,H,z,e,c1) (0.7*H+c1*h)*z+0*e;
[~,LogLiE]=LogLikelihood_FHorz(Data,MeasurementError,jequaloneDist,PolicyX,FnsToEvaluateX,Params,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,simoE);
simoE2=simo0; simoE2.experienceassetze=1; simoE2.aprimeFn=@(h,H,z,e,c1) (0.7*H+c1*h)*z*e;
LogLE2=LogLikelihood_FHorz(Data,MeasurementError,jequaloneDist,PolicyX,FnsToEvaluateX,Params,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,simoE2);
fprintf('CrossType (e) experienceassetze with an aprimeFn that ignores e vs experienceassetz, LogLi, this should be zero: %.3e \n',CoreMaxAbs(gather(LogLiE-LogLiC2)))
fprintf('CrossType (e) experienceassetze with H''=(0.7*H+c1*h)*z*e changes the likelihood, |LogL difference|, this should NOT be zero: %.3e \n',abs(gather(LogLE2-LogLC2)))

output.LogLB=gather(LogLB);
end

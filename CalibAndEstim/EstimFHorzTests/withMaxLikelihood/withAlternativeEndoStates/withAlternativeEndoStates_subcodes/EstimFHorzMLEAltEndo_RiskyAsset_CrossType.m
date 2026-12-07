function output=EstimFHorzMLEAltEndo_RiskyAsset_CrossType()
% doPart(12): identities between riskyasset and other routes through LogLikelihood_FHorz, each with a discriminator, on a tiny model
% (N_j=4, a1 with 5 points and the risky asset with 4, hours d1, share d2, savings d3, z, the grid interpolation layer) with a
% HAND-BUILT Policy (the same Policy array serves every route: the rows d1, d2, d3, a1', L2, L2flag are the same for riskyasset
% and for experienceassetu with the last two decision variables).
%   (a) riskyasset with a2'=aprimeFn(share,sav,u) vs experienceassetu with aprimeFn(share,sav,a2,u) ignoring a2 and
%       l_dexperienceassetu=2: identical likelihood. Discriminator: experienceassetu with an aprimeFn that does use a2 differs.
%   (b) a degenerate u: u_grid=[0.2;0.2] with unequal pi_u vs n_u=1, u_grid=0.2: identical. Discriminators: a genuine u differs;
%       the same u_grid with other pi_u differs.
%   (c) an aprimeFn parameter (mu) moves the likelihood.

N_j=4;
Params.w=1;
Params.R=1.05;
Params.mu=0.6;
Params.sig_y=0.15;
Params.sig_a=0.4;
n_a1=5; a1_grid=3*linspace(0,1,n_a1)'.^2;
a2g=[0.2;0.7;1.4;2.5]; n_a2=4;
n_a=[n_a1,n_a2]; a_grid=[a1_grid;a2g];
n_d=[2,2,3]; d_grid=[0.5;1; 0;1; 0;0.8;1.6];
n_z=2; z_grid=[0.9;1.1]; pi_z=[0.8,0.2; 0.3,0.7];
ngi=3;

% the hand-built Policy [d1; d2; d3; a1'; L2; L2flag]
Policy=zeros(6,n_a1,n_a2,n_z,N_j);
for jj=1:N_j
    for iz=1:n_z
        for ia2=1:n_a2
            for ia1=1:n_a1
                for kk=1:3
                    Policy(kk,ia1,ia2,iz,jj)=mod(ia1+2*ia2+iz+jj+kk*(ia2+1),n_d(kk))+1;
                end
                Policy(4,ia1,ia2,iz,jj)=mod(ia1+ia2+iz+jj,n_a1-1)+1;
                Policy(5,ia1,ia2,iz,jj)=mod(ia1+iz+jj,ngi+1)+1;
                Policy(6,ia1,ia2,iz,jj)=mod(ia1+ia2+iz+jj,3)+1;
            end
        end
    end
end
Policy=gpuArray(Policy);
jequaloneDist=zeros(n_a1,n_a2,n_z);
jequaloneDist(1,1,:)=[0.3,0.2]; jequaloneDist(2,2,:)=[0.1,0.4];
jequaloneDist=gpuArray(jequaloneDist);

FnsToEvaluate.earn=@(h,share,sav,aprime,a1,a2,z,w) w*z*h;
FnsToEvaluate.assets=@(h,share,sav,aprime,a1,a2,z) a1+a2;
MeasurementError.earn.distribution='normal'; MeasurementError.earn.type='log'; MeasurementError.earn.sigma='sig_y';
MeasurementError.assets.distribution='normal'; MeasurementError.assets.sigma='sig_a';
N=8;
Data.age=repmat(1:N_j,N,1); Data.age(3,1)=NaN; Data.age(5,:)=[NaN,2,3,NaN];
Data.earn=zeros(N,N_j); Data.assets=zeros(N,N_j);
for ii=1:N
    for jj=1:N_j
        Data.earn(ii,jj)=0.8*exp(0.2*sin(2*ii+jj));
        Data.assets(ii,jj)=0.5*jj+0.6*sin(ii+3*jj);
    end
end
Data.earn(isnan(Data.age))=NaN; Data.assets(isnan(Data.age))=NaN;
Data.earn(2,2)=NaN;

simoR.riskyasset=1;
simoR.refine_d=[1,1,1];
simoR.aprimeFn=@(share,sav,u,R,mu) sav*(R+share*mu*u);
simoR.n_u=3; simoR.u_grid=[-0.5;0.2;1.0]; simoR.pi_u=[0.3;0.45;0.25];
simoR.gridinterplayer=1; simoR.ngridinterp=ngi;

%% (a) riskyasset vs experienceassetu ignoring a2
[~,LogLiR]=LogLikelihood_FHorz(Data,MeasurementError,jequaloneDist,Policy,FnsToEvaluate,Params,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,simoR); LogLiR=gather(LogLiR);
simoE=rmfield(simoR,{'riskyasset','refine_d'});
simoE.experienceassetu=1;
simoE.l_dexperienceassetu=2;
simoE.aprimeFn=@(share,sav,a2,u,R,mu) sav*(R+share*mu*u);
[~,LogLiE]=LogLikelihood_FHorz(Data,MeasurementError,jequaloneDist,Policy,FnsToEvaluate,Params,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,simoE); LogLiE=gather(LogLiE);
fprintf('RiskyCrossType (a) riskyasset vs experienceassetu with an aprimeFn that ignores a2, LogLi, this should be zero: %.3e \n',CoreMaxAbs(LogLiR-LogLiE))
simoE2=simoE; simoE2.aprimeFn=@(share,sav,a2,u,R,mu) 0.5*a2+sav*(R+share*mu*u);
[~,LogLiE2]=LogLikelihood_FHorz(Data,MeasurementError,jequaloneDist,Policy,FnsToEvaluate,Params,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,simoE2); LogLiE2=gather(LogLiE2);
fprintf('RiskyCrossType (a) discriminator: experienceassetu with an aprimeFn that uses a2, |LogL difference|, this should NOT be zero: %.3e \n',abs(sum(LogLiE2)-sum(LogLiR)))

%% (b) a degenerate u
simoD=simoR; simoD.n_u=2; simoD.u_grid=[0.2;0.2]; simoD.pi_u=[0.35;0.65];
simo1=simoR; simo1.n_u=1; simo1.u_grid=0.2; simo1.pi_u=1;
[~,LogLiD]=LogLikelihood_FHorz(Data,MeasurementError,jequaloneDist,Policy,FnsToEvaluate,Params,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,simoD); LogLiD=gather(LogLiD);
[~,LogLi1]=LogLikelihood_FHorz(Data,MeasurementError,jequaloneDist,Policy,FnsToEvaluate,Params,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,simo1); LogLi1=gather(LogLi1);
fprintf('RiskyCrossType (b) u_grid=[0.2;0.2] with unequal pi_u vs n_u=1, u_grid=0.2, LogLi, this should be zero: %.3e \n',CoreMaxAbs(LogLiD-LogLi1))
fprintf('RiskyCrossType (b) discriminator: a genuine u (three points) vs n_u=1, |LogL difference|, this should NOT be zero: %.3e \n',abs(sum(LogLiR)-sum(LogLi1)))
simoP=simoR; simoP.pi_u=[0.1;0.3;0.6];
[~,LogLiP]=LogLikelihood_FHorz(Data,MeasurementError,jequaloneDist,Policy,FnsToEvaluate,Params,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,simoP); LogLiP=gather(LogLiP);
fprintf('RiskyCrossType (b) discriminator: the same u_grid with other pi_u, |LogL difference|, this should NOT be zero: %.3e \n',abs(sum(LogLiR)-sum(LogLiP)))

%% (c) an aprimeFn parameter
ParamsM=Params; ParamsM.mu=0.3;
[~,LogLiM]=LogLikelihood_FHorz(Data,MeasurementError,jequaloneDist,Policy,FnsToEvaluate,ParamsM,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,simoR); LogLiM=gather(LogLiM);
fprintf('RiskyCrossType (c) another mu (a parameter of aprimeFn), |LogL difference|, this should NOT be zero: %.3e \n',abs(sum(LogLiR)-sum(LogLiM)))

output.LogLiR=LogLiR;
end


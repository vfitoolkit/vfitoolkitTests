function output=EstimFHorzMLEAltEndo_ExpAsset_BruteForce()
% doPart(7): LogLikelihood_FHorz with experienceasset, experienceassetz, experienceassete and experienceassetze against an
% enumeration of every latent path, on tiny models (N_j=4) with a HAND-BUILT Policy (as doPart(1) does for experienceassetu).
%
% Nothing here comes from the toolkit except the LogLikelihood_FHorz call being tested: the Policy is written down by a formula;
% a2'=aprimeFn(d2,a2,z,e) is evaluated in plain loops with the z and e VALUES of the state, put on the (nonuniform) a2 grid by
% hand with linear-interpolation weights (below the grid all weight on the first point, above it all weight on the last point);
% the grid interpolation layer lottery on a1' is by hand; the emissions are by hand; and the likelihood is computed by
% EstimFHorzMLE_Enumerate, which never merges two paths. aprimeFn multiplies by z and/or e, so using the wrong z or e (or the
% wrong ordering of the (z,e) states) changes a2' and shows up.
%
% Configurations (the Data ages have gaps, late entrants, an individual with one age, and missing observations):
%   (a) experienceasset, the experience asset only (no a1), d2 only, no z, no e: H'=0.8*H+alpha*h; earnings and H observed
%   (b) experienceassetz, a1 and H, d1 and d2, z, grid interpolation layer: H'=(0.8*H+alpha*h)*z; earnings (log), assets
%   (c) experienceassete, a1 and H, d2 only, z and e: H'=(0.8*H+alpha*h)*e; earnings Student-t, assets
%   (d) experienceassetze, a1 and H, d1 and d2, z and e, grid interpolation layer: H'=(0.8*H+alpha*h)*z*e; earnings (log), assets
%   (e) experienceassetz with two experience assets, a1, z: H1'=(0.8*H1+alpha*h)*z, H2'=H2+beta*h*z; earnings, assets

N_j=4;
Params.w=1;
Params.kappa_j=[1,1.2,1.4,0.8];
Params.alpha=1.2;
Params.beta=0.5;
Params.sig_y=0.15;
Params.sig_H=0.2;
Params.sig_a_j=[0.3,0.4,0.5,0.6];
Params.nu=5;

nclamptop=0; % transitions with a2' above the top of the a2 grid (all weight on the last point)
nclampbottom=0; % transitions with a2' below the bottom of the a2 grid
configs={'a','b','c','d','e'};
for cc=1:length(configs)
    config=configs{cc};
    clear FnsToEvaluate MeasurementError Data
    simoptions=struct();
    estimoptions=struct();
    n_z=0; z_grid=[]; pi_z=[];
    n_e=0; e_grid=[]; pi_e=[];
    GI=0; ngi=0;
    switch config
        case 'a'
            exptype='experienceasset';
            n_a1=0; nH=4; Hg={[1;1.4;2.0;2.8]};
            n_d=3; d_grid=[0;0.5;1]; nd1=0;
            simoptions.aprimeFn=@(h,H,alpha) 0.8*H+alpha*h;
        case 'b'
            exptype='experienceassetz';
            n_a1=5; nH=4; Hg={[1;1.4;2.0;2.8]};
            n_d=[2,3]; d_grid=[0;1;0.3;0.6;1]; nd1=1;
            n_z=2; z_grid=[0.8;1.25]; pi_z=[0.8,0.2; 0.3,0.7];
            GI=1; ngi=3;
            simoptions.aprimeFn=@(h,H,z,alpha) (0.8*H+alpha*h)*z;
        case 'c'
            exptype='experienceassete';
            n_a1=5; nH=4; Hg={[1;1.4;2.0;2.8]};
            n_d=3; d_grid=[0.3;0.6;1]; nd1=0;
            n_z=2; z_grid=[0.9;1.1]; pi_z=[0.8,0.2; 0.3,0.7];
            n_e=2; e_grid=[0.8;1.25]; pi_e=[0.4;0.6];
            simoptions.aprimeFn=@(h,H,e,alpha) (0.8*H+alpha*h)*e;
        case 'd'
            exptype='experienceassetze';
            n_a1=5; nH=4; Hg={[1;1.4;2.0;2.8]};
            n_d=[2,3]; d_grid=[0;1;0.3;0.6;1]; nd1=1;
            n_z=2; z_grid=[0.8;1.25]; pi_z=[0.8,0.2; 0.3,0.7];
            n_e=2; e_grid=[0.9;1.15]; pi_e=[0.4;0.6];
            GI=1; ngi=3;
            simoptions.aprimeFn=@(h,H,z,e,alpha) (0.8*H+alpha*h)*z*e;
        case 'e'
            exptype='experienceassetz';
            n_a1=4; nH=[3,3]; Hg={[1;1.5;2.2],[0;0.6;1.5]};
            n_d=2; d_grid=[0.4;1]; nd1=0;
            n_z=2; z_grid=[0.8;1.25]; pi_z=[0.7,0.3; 0.4,0.6];
            simoptions.aprimeFn=@(h,H1,H2,z,whicha,alpha,beta) (whicha==1)*((0.8*H1+alpha*h)*z)+(whicha==2)*(H2+beta*h*z);
    end
    l_a2=numel(nH);
    simoptions.(exptype)=l_a2;
    if n_a1==0
        n_a=nH;
        a1_grid=zeros(0,1);
    else
        n_a=[n_a1,nH];
        a1_grid=3*linspace(0,1,n_a1)'.^2;
    end
    a_grid=[a1_grid; vertcat(Hg{:})];
    N_a=prod(n_a);
    N_a1i=max(n_a1,1);
    N_z=prod(n_z); N_zi=max(N_z,1);
    N_e=prod(n_e); N_ei=max(N_e,1);
    N_s=N_a*N_zi*N_ei;
    l_d=length(n_d);
    if N_e>0
        simoptions.n_e=n_e; simoptions.e_grid=e_grid; simoptions.pi_e=pi_e;
    end
    if GI==1
        simoptions.gridinterplayer=1; simoptions.ngridinterp=ngi;
    end
    zg=ones(N_zi,1); if N_z>0, zg=z_grid; end
    eg=ones(N_ei,1); if N_e>0, eg=e_grid; end

    %% The hand-built Policy, the next-period lotteries, and the model values
    nrows=l_d+(n_a1>0)+2*GI;
    N_probsH=2^l_a2*(1+GI);
    PolicyH=zeros(nrows,N_a,N_zi,N_ei,N_j);
    AprimeIdx=ones(N_s,N_probsH,N_j-1);
    AprimeProb=zeros(N_s,N_probsH,N_j-1);
    V_earn=zeros(N_s,N_j); V_H=zeros(N_s,N_j); V_a1=zeros(N_s,N_j);
    for jj=1:N_j
        for ie=1:N_ei
            for iz=1:N_zi
                for ia=1:N_a
                    sub=cell(1,numel(n_a)+1);
                    [sub{:}]=ind2sub([n_a,1],ia); % (ind2sub needs at least two sizes; the trailing 1 is dropped below)
                    sub=cell2mat(sub(1:numel(n_a)));
                    if n_a1>0
                        ia1=sub(1);
                        iH=sub(2:end);
                    else
                        ia1=1;
                        iH=sub;
                    end
                    Hval=zeros(1,l_a2);
                    for kk=1:l_a2
                        Hval(kk)=Hg{kk}(iH(kk));
                    end
                    s=ia+N_a*(iz-1)+N_a*N_zi*(ie-1);
                    rr=0;
                    if nd1==1
                        PolicyH(1,ia,iz,ie,jj)=mod(ia1+iz+jj,2)+1;
                        rr=1;
                    end
                    idh=mod(ia1+2*iH(1)+iz+ie+jj,n_d(end))+1;
                    PolicyH(rr+1,ia,iz,ie,jj)=idh;
                    hval=d_grid(sum(n_d(1:end-1))+idh);
                    rr=rr+1;
                    if n_a1>0
                        if GI==1
                            a1low=mod(ia1+iH(1)+iz+2*ie+jj,n_a1-1)+1;
                            L2=mod(ia1+iz+ie+jj,ngi+1)+1;
                            L2flag=mod(ia1+iH(1)+iz+jj,3)+1;
                            if L2flag==1
                                wup=0;
                            elseif L2flag==3
                                wup=1;
                            else
                                wup=(L2-1)/(ngi+1);
                            end
                            PolicyH(rr+1,ia,iz,ie,jj)=a1low;
                            PolicyH(end-1,ia,iz,ie,jj)=L2;
                            PolicyH(end,ia,iz,ie,jj)=L2flag;
                        else
                            a1low=mod(ia1+iH(1)+iz+2*ie+jj,n_a1)+1;
                            wup=0;
                            PolicyH(rr+1,ia,iz,ie,jj)=a1low;
                        end
                    else
                        a1low=1;
                        wup=0;
                    end
                    if jj<N_j
                        % a2'=aprimeFn(h,a2,z,e), with the z and e values of this state
                        switch config
                            case 'a'
                                Hp=0.8*Hval(1)+Params.alpha*hval;
                            case 'b'
                                Hp=(0.8*Hval(1)+Params.alpha*hval)*zg(iz);
                            case 'c'
                                Hp=(0.8*Hval(1)+Params.alpha*hval)*eg(ie);
                            case 'd'
                                Hp=(0.8*Hval(1)+Params.alpha*hval)*zg(iz)*eg(ie);
                            case 'e'
                                Hp=[(0.8*Hval(1)+Params.alpha*hval)*zg(iz), Hval(2)+Params.beta*hval*zg(iz)];
                        end
                        lo=zeros(1,l_a2); plo=zeros(1,l_a2);
                        for kk=1:l_a2
                            gk=Hg{kk};
                            if Hp(kk)<=gk(1)
                                lo(kk)=1; plo(kk)=1;
                                nclampbottom=nclampbottom+(Hp(kk)<gk(1));
                            elseif Hp(kk)>=gk(end)
                                lo(kk)=numel(gk)-1; plo(kk)=0;
                                nclamptop=nclamptop+(Hp(kk)>gk(end));
                            else
                                lo(kk)=find(gk<=Hp(kk),1,'last');
                                plo(kk)=1-(Hp(kk)-gk(lo(kk)))/(gk(lo(kk)+1)-gk(lo(kk)));
                            end
                        end
                        col=0;
                        for corner=1:2^l_a2
                            bits=bitget(corner-1,1:l_a2); % 0 lower, 1 upper, in each a2 dimension
                            a2joint=1;
                            pc=1;
                            stride=1;
                            for kk=1:l_a2
                                a2joint=a2joint+stride*(lo(kk)+bits(kk)-1);
                                stride=stride*nH(kk);
                                if bits(kk)==0
                                    pc=pc*plo(kk);
                                else
                                    pc=pc*(1-plo(kk));
                                end
                            end
                            col=col+1;
                            AprimeIdx(s,col,jj)=a1low+N_a1i*(a2joint-1);
                            AprimeProb(s,col,jj)=pc*(1-wup);
                            if GI==1
                                col=col+1;
                                AprimeIdx(s,col,jj)=a1low+1+N_a1i*(a2joint-1);
                                AprimeProb(s,col,jj)=pc*wup;
                            end
                        end
                    end
                    if n_a1>0
                        V_a1(s,jj)=a1_grid(ia1);
                    end
                    V_H(s,jj)=Hval(1);
                    V_earn(s,jj)=Params.w*Params.kappa_j(jj)*zg(iz)*eg(ie)*sum(Hval)*hval;
                end
            end
        end
    end
    temp=[n_a,n_z(N_z>0),n_e(N_e>0),N_j];
    PolicyH=gpuArray(reshape(PolicyH,[nrows,temp]));
    lotterysum=sum(AprimeProb,2);
    fprintf('BruteForceExpAsset (%s, %s): the hand lotteries sum to one at every state, this should be zero: %.3e \n',config,exptype,CoreMaxAbs(lotterysum(:)-1))

    %% The distribution at age 1: mass on the two lowest a1 points (if any) and the two lowest points of the first experience asset (the lowest of the second), every z and e, unequal weights
    mu1=zeros(N_s,1);
    cnt=0;
    for ie=1:N_ei
        for iz=1:N_zi
            for iH1=1:2
                for ia1=1:min(2,N_a1i)
                    cnt=cnt+1;
                    mu1(ia1+N_a1i*(iH1-1)+N_a*(iz-1)+N_a*N_zi*(ie-1))=cnt;
                end
            end
        end
    end
    mu1=mu1/sum(mu1);
    temp=[n_a,n_z(N_z>0),n_e(N_e>0)];
    if isscalar(temp)
        temp=[temp,1];
    end
    jequaloneDist=gpuArray(reshape(mu1,temp));

    pi_z_J=ones(1,1,N_j-1); if N_z>0, pi_z_J=repmat(pi_z,1,1,N_j-1); end
    pi_e_J=ones(1,N_j); if N_e>0, pi_e_J=repmat(pi_e,1,N_j); end

    %% The data
    Age=[1,2,3,4; 2,3,4,NaN; 1,NaN,3,4; 3,4,NaN,NaN; 4,NaN,NaN,NaN; 1,2,NaN,4];
    T=4;
    N=size(Age,1);
    switch config
        case 'a'
            obsnames={'earn','Hobs'};
            FnsToEvaluate.earn=@(h,H,w,kappa_j) w*kappa_j*H*h;
            FnsToEvaluate.Hobs=@(h,H) H;
            MeasurementError.earn.distribution='normal'; MeasurementError.earn.sigma='sig_y';
            MeasurementError.Hobs.distribution='normal'; MeasurementError.Hobs.sigma='sig_H';
        case 'b'
            obsnames={'earn','assets'};
            FnsToEvaluate.earn=@(dp,h,aprime,a,H,z,w,kappa_j) w*kappa_j*z*H*h;
            FnsToEvaluate.assets=@(dp,h,aprime,a,H,z) a;
            MeasurementError.earn.distribution='normal'; MeasurementError.earn.type='log'; MeasurementError.earn.sigma='sig_y';
            MeasurementError.assets.distribution='normal'; MeasurementError.assets.sigma='sig_a_j';
        case 'c'
            obsnames={'earn','assets'};
            FnsToEvaluate.earn=@(h,aprime,a,H,z,e,w,kappa_j) w*kappa_j*z*e*H*h;
            FnsToEvaluate.assets=@(h,aprime,a,H,z,e) a;
            MeasurementError.earn.distribution='t'; MeasurementError.earn.sigma='sig_y'; MeasurementError.earn.dof='nu';
            MeasurementError.assets.distribution='normal'; MeasurementError.assets.sigma='sig_a_j';
        case 'd'
            obsnames={'earn','assets'};
            FnsToEvaluate.earn=@(dp,h,aprime,a,H,z,e,w,kappa_j) w*kappa_j*z*e*H*h;
            FnsToEvaluate.assets=@(dp,h,aprime,a,H,z,e) a;
            MeasurementError.earn.distribution='normal'; MeasurementError.earn.type='log'; MeasurementError.earn.sigma='sig_y';
            MeasurementError.assets.distribution='normal'; MeasurementError.assets.sigma='sig_a_j';
        case 'e'
            obsnames={'earn','assets'};
            FnsToEvaluate.earn=@(h,aprime,a,H1,H2,z,w,kappa_j) w*kappa_j*z*(H1+H2)*h;
            FnsToEvaluate.assets=@(h,aprime,a,H1,H2,z) a;
            MeasurementError.earn.distribution='normal'; MeasurementError.earn.sigma='sig_y';
            MeasurementError.assets.distribution='normal'; MeasurementError.assets.sigma='sig_a_j';
    end
    nObs=length(obsnames);
    ObsByAgeH=NaN(N,N_j,nObs);
    for vv=1:nObs
        Data.(obsnames{vv})=NaN(N,T);
        switch obsnames{vv}
            case 'earn'
                Vv=V_earn;
            case 'Hobs'
                Vv=V_H;
            case 'assets'
                Vv=V_a1;
        end
        islog=isfield(MeasurementError.(obsnames{vv}),'type') && strcmp(MeasurementError.(obsnames{vv}).type,'log');
        for ii=1:N
            for tt=1:T
                jj=Age(ii,tt);
                if isnan(jj)
                    continue
                end
                if islog
                    Data.(obsnames{vv})(ii,tt)=exp(mean(log(Vv(:,jj))))*exp(0.1*sin(3*ii+2*tt+vv));
                else
                    Data.(obsnames{vv})(ii,tt)=mean(Vv(:,jj))+0.5*std(Vv(:,jj))*sin(3*ii+2*tt+vv);
                end
            end
        end
        % missing observations
        Data.(obsnames{vv})(1,2)=NaN;
        Data.(obsnames{vv})(6,1)=NaN; % individual 6 enters at age 1 with nothing observed there
    end
    Data.age=Age;
    for vv=1:nObs
        for ii=1:N
            for tt=1:T
                if ~isnan(Age(ii,tt))
                    ObsByAgeH(ii,Age(ii,tt),vv)=Data.(obsnames{vv})(ii,tt);
                end
            end
        end
    end
    j0=min(Age,[],2);
    jlast=max(Age,[],2);

    %% The log emissions by hand
    logEmis=zeros(N_s,N,N_j);
    for vv=1:nObs
        ME=MeasurementError.(obsnames{vv});
        switch obsnames{vv}
            case 'earn'
                Vv=V_earn;
            case 'Hobs'
                Vv=V_H;
            case 'assets'
                Vv=V_a1;
        end
        for ii=1:N
            for jj=1:N_j
                y=ObsByAgeH(ii,jj,vv);
                if isnan(y)
                    continue
                end
                sg=Params.(ME.sigma); if numel(sg)>1, sg=sg(jj); end
                for s=1:N_s
                    m=Vv(s,jj);
                    switch ME.distribution
                        case 'normal'
                            if isfield(ME,'type') && strcmp(ME.type,'log')
                                f=exp(-0.5*((log(y)-log(m))/sg)^2)/(sg*y*sqrt(2*pi));
                            else
                                f=exp(-0.5*((y-m)/sg)^2)/(sg*sqrt(2*pi));
                            end
                        case 't'
                            nu=Params.(ME.dof);
                            f=gamma((nu+1)/2)/(gamma(nu/2)*sqrt(nu*pi)*sg)*(1+((y-m)/sg)^2/nu)^(-(nu+1)/2);
                    end
                    logEmis(s,ii,jj)=logEmis(s,ii,jj)+log(f);
                end
            end
        end
    end

    %% The two routes
    [LogLijBF,LogLiBF,npaths]=EstimFHorzMLE_Enumerate(mu1,AprimeIdx,AprimeProb,pi_z_J,pi_e_J,logEmis,N_a,N_zi,N_ei,N_j,j0,jlast,0);
    [LogL,LogLi,LogLij]=LogLikelihood_FHorz(Data,MeasurementError,jequaloneDist,PolicyH,FnsToEvaluate,Params,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,simoptions,estimoptions);
    LogLij=gather(LogLij); LogLi=gather(LogLi); LogL=gather(LogL);

    fin=~isnan(LogLijBF) & ~isnan(LogLij);
    fprintf('BruteForceExpAsset (%s, %s): %i lottery points per state, %i paths enumerated, LogL=%.6f (informational) \n',config,exptype,N_probsH,npaths,LogL)
    fprintf('BruteForceExpAsset (%s) LogLij vs the enumeration of every path, this should be zero: %.3e, NaN-pattern mismatches, this should be zero: %i \n',config,max([0;abs(LogLij(fin)-LogLijBF(fin))]),sum(isnan(LogLij(:))~=isnan(LogLijBF(:))))
    fprintf('BruteForceExpAsset (%s) LogLi vs the enumeration of every path, this should be zero: %.3e \n',config,CoreMaxAbs(LogLi-LogLiBF))
    fprintf('BruteForceExpAsset (%s) LogL vs sum(LogLi), this should be zero: %.3e \n',config,CoreMaxAbs(LogL-sum(LogLiBF)))
    output.(['LogLi_',config])=LogLi;
    output.(['LogLiBF_',config])=LogLiBF;
end
% the hand lotteries use both ends of the a2 grid (so the clamping convention is tested, not just the interior interpolation)
fprintf('BruteForceExpAsset: transitions with a2 above the top of its grid, this should NOT be zero: %i \n',nclamptop)
fprintf('BruteForceExpAsset: transitions with a2 below the bottom of its grid, this should NOT be zero: %i \n',nclampbottom)

end

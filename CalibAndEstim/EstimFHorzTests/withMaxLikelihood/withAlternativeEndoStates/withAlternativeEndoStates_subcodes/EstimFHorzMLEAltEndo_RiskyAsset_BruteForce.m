function output=EstimFHorzMLEAltEndo_RiskyAsset_BruteForce()
% doPart(11): LogLikelihood_FHorz with a risky asset (simoptions.riskyasset) against an enumeration of every latent path, on tiny
% models (N_j=4) with a HAND-BUILT Policy.
%
% Nothing here comes from the toolkit except the LogLikelihood_FHorz call being tested: the Policy is written down by a formula (no
% value function iteration); a2'=aprimeFn(d2,d3,u) is evaluated in plain loops, put on the (nonuniform) a2 grid by hand with
% linear-interpolation weights (below the grid all weight on the first point, above it all weight on the last point, the convention
% of the agent distribution), times pi_u; the grid interpolation layer lottery on a1' is by hand; the emissions are by hand; and the
% likelihood is computed by EstimFHorzMLE_Enumerate, which never merges two paths that reach the same state. So each check is an
% identity between two routes to the same number.
%
% The Policy rows are d1 (if any), d2, d3, then a1' (if a1), then the grid interpolation layer's L2 index and L2flag; the risky
% asset a2' is not in the Policy (it is aprimeFn of d2, d3 and u). simoptions.refine_d says which decision variables are d1, d2, d3.
%
% Configurations (the Data ages have gaps, late entrants, an individual with one age, and missing observations in all of them):
%   (i)   the risky asset only (no a1), refine_d=[0,1,1] (share, savings), no z, no e; normal additive
%   (ii)  a1 and the risky asset, refine_d=[1,1,1] (hours, share, savings), z; earnings normal log, assets normal with an
%         age-dependent sigma
%   (iii) as (ii) with z and e and the grid interpolation layer (L2flag 1, 2 and 3 all used); earnings Student-t
%   (iv)  a1 and the risky asset, refine_d=[0,1,2] (share, two savings), two u variables (n_u=[2,2]), no z; normal additive
%   (v)   as (ii), with estimoptions.initialcondition='conditional', the Data.agej0 form of the ages, and two individuals per batch

N_j=4;
Params.w=1;
Params.kappa_j=[1,1.2,1.4,0.8];
Params.R=1.05;
Params.mu=0.6;
Params.sig_y=0.15;
Params.sig_W=0.25;
Params.sig_a_j=[0.3,0.4,0.5,0.6];
Params.nu=5;

a2g=[0.2;0.7;1.4;2.5]; % the risky asset grid (savings of zero go below its bottom; the largest go above its top)
n_a2=numel(a2g);

nclamptop=0; % transitions with a2' above the top of the a2 grid (all weight on the last point)
nclampbottom=0; % transitions with a2' below the bottom of the a2 grid
configs={'i','ii','iii','iv','v'};
for cc=1:length(configs)
    config=configs{cc};
    clear FnsToEvaluate MeasurementError Data
    simoptions=struct();
    estimoptions=struct();
    n_z=0; z_grid=[]; pi_z=[];
    n_e=0; e_grid=[]; pi_e=[];
    GI=0; ngi=0;
    conditional=0;
    switch config
        case 'i'
            n_a1=0;
            n_d=[2,3]; d_grid=[0;1; 0;0.8;1.6]; refine_d=[0,1,1];
            n_u=3; u_grid=[-0.5;0.2;1.0]; pi_u=[0.3;0.45;0.25];
        case {'ii','v'}
            n_a1=5;
            n_d=[2,2,3]; d_grid=[0.5;1; 0;1; 0;0.8;1.6]; refine_d=[1,1,1];
            n_u=3; u_grid=[-0.5;0.2;1.0]; pi_u=[0.3;0.45;0.25];
            n_z=2; z_grid=[0.9;1.1]; pi_z=[0.8,0.2; 0.3,0.7];
            if strcmp(config,'v')
                conditional=1;
                estimoptions.initialcondition='conditional';
                estimoptions.nindividualsbatch=2;
            end
        case 'iii'
            n_a1=5;
            n_d=[2,2,3]; d_grid=[0.5;1; 0;1; 0;0.8;1.6]; refine_d=[1,1,1];
            n_u=3; u_grid=[-0.5;0.2;1.0]; pi_u=[0.3;0.45;0.25];
            n_z=2; z_grid=[0.9;1.1]; pi_z=[0.8,0.2; 0.3,0.7];
            n_e=2; e_grid=[0.95;1.05]; pi_e=[0.4;0.6];
            GI=1; ngi=3;
        case 'iv'
            n_a1=4;
            n_d=[2,2,2]; d_grid=[0;1; 0;1.2; 0;0.9]; refine_d=[0,1,2];
            n_u=[2,2]; u_grid=[-0.4;0.9; 0.5;1.6]; pi_u=[0.2;0.3;0.15;0.35]; % u1 fastest
    end
    N_u=prod(n_u);
    if n_a1==0
        n_a=n_a2;
        a1_grid=zeros(0,1);
    else
        n_a=[n_a1,n_a2];
        a1_grid=3*linspace(0,1,n_a1)'.^2;
    end
    a_grid=[a1_grid; a2g];
    N_a=prod(n_a);
    N_a1i=max(n_a1,1);
    N_z=prod(n_z); N_zi=max(N_z,1);
    N_e=prod(n_e); N_ei=max(N_e,1);
    N_s=N_a*N_zi*N_ei;
    l_d=length(n_d);
    simoptions.riskyasset=1;
    simoptions.refine_d=refine_d;
    if strcmp(config,'iv')
        simoptions.aprimeFn=@(share,sav1,sav2,u1,u2,R,mu) sav1*(R+share*mu*u1)+sav2*u2;
    else
        simoptions.aprimeFn=@(share,sav,u,R,mu) sav*(R+share*mu*u);
    end
    simoptions.n_u=n_u; simoptions.u_grid=u_grid; simoptions.pi_u=pi_u;
    if N_e>0
        simoptions.n_e=n_e; simoptions.e_grid=e_grid; simoptions.pi_e=pi_e;
    end
    if GI==1
        simoptions.gridinterplayer=1; simoptions.ngridinterp=ngi;
    end
    zg=ones(N_zi,1); if N_z>0, zg=z_grid; end
    eg=ones(N_ei,1); if N_e>0, eg=e_grid; end
    dstart=[0,cumsum(n_d(1:end-1))]; % where each decision variable's grid starts in d_grid
    % the u values, u1 fastest
    if isscalar(n_u)
        uvals=u_grid;
    else
        uvals=[repmat(u_grid(1:n_u(1)),n_u(2),1), repelem(u_grid(n_u(1)+1:end),n_u(1),1)];
    end

    %% The hand-built Policy, the next-period lotteries, and the model values
    nrows=l_d+(n_a1>0)+2*GI;
    N_probsH=N_u*2*(1+GI);
    PolicyH=zeros(nrows,N_a,N_zi,N_ei,N_j);
    AprimeIdx=ones(N_s,N_probsH,N_j-1);
    AprimeProb=zeros(N_s,N_probsH,N_j-1);
    V_1=zeros(N_s,N_j); V_2=zeros(N_s,N_j);
    for jj=1:N_j
        for ie=1:N_ei
            for iz=1:N_zi
                for ia=1:N_a
                    if n_a1>0
                        [ia1,ia2]=ind2sub(n_a,ia);
                    else
                        ia1=1; ia2=ia;
                    end
                    s=ia+N_a*(iz-1)+N_a*N_zi*(ie-1);
                    dval=zeros(1,l_d);
                    for kk=1:l_d
                        idk=mod(ia1+2*ia2+iz+ie+jj+kk*(ia2+1),n_d(kk))+1;
                        PolicyH(kk,ia,iz,ie,jj)=idk;
                        dval(kk)=d_grid(dstart(kk)+idk);
                    end
                    rr=l_d;
                    if n_a1>0
                        if GI==1
                            a1low=mod(ia1+ia2+iz+2*ie+jj,n_a1-1)+1;
                            L2=mod(ia1+iz+ie+jj,ngi+1)+1;
                            L2flag=mod(ia1+ia2+iz+jj,3)+1;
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
                            a1low=mod(ia1+ia2+iz+2*ie+jj,n_a1)+1;
                            wup=0;
                            PolicyH(rr+1,ia,iz,ie,jj)=a1low;
                        end
                    else
                        a1low=1;
                        wup=0;
                    end
                    % the decisions that aprimeFn takes (d2 and d3)
                    dr=dval(refine_d(1)+1:end);
                    if jj<N_j
                        col=0;
                        for iu=1:N_u
                            % a2'=aprimeFn(d2,d3,u), put on the a2 grid by hand
                            if strcmp(config,'iv')
                                Ap=dr(2)*(Params.R+dr(1)*Params.mu*uvals(iu,1))+dr(3)*uvals(iu,2);
                            else
                                Ap=dr(2)*(Params.R+dr(1)*Params.mu*uvals(iu));
                            end
                            if Ap<=a2g(1)
                                lo=1; plo=1;
                                nclampbottom=nclampbottom+(Ap<a2g(1));
                            elseif Ap>=a2g(end)
                                lo=n_a2-1; plo=0;
                                nclamptop=nclamptop+(Ap>a2g(end));
                            else
                                lo=find(a2g<=Ap,1,'last');
                                plo=1-(Ap-a2g(lo))/(a2g(lo+1)-a2g(lo));
                            end
                            for upper=0:1
                                if upper==0
                                    pc=pi_u(iu)*plo;
                                else
                                    pc=pi_u(iu)*(1-plo);
                                end
                                col=col+1;
                                AprimeIdx(s,col,jj)=a1low+N_a1i*(lo+upper-1);
                                AprimeProb(s,col,jj)=pc*(1-wup);
                                if GI==1
                                    col=col+1;
                                    AprimeIdx(s,col,jj)=a1low+1+N_a1i*(lo+upper-1);
                                    AprimeProb(s,col,jj)=pc*wup;
                                end
                            end
                        end
                    end
                    a1v=0; if n_a1>0, a1v=a1_grid(ia1); end
                    switch config
                        case 'i'
                            V_1(s,jj)=a2g(ia2); % wealth
                            V_2(s,jj)=dval(1)+dval(2)+0.5*a2g(ia2); % spend
                        case {'ii','iii','v'}
                            V_1(s,jj)=Params.w*Params.kappa_j(jj)*zg(iz)*eg(ie)*dval(1); % earnings (hours times productivity)
                            V_2(s,jj)=a1v+a2g(ia2); % assets
                        case 'iv'
                            V_1(s,jj)=dval(1)+dval(2)+dval(3); % spend
                            V_2(s,jj)=a1v+a2g(ia2); % assets
                    end
                end
            end
        end
    end
    temp=[n_a,n_z(N_z>0),n_e(N_e>0),N_j];
    PolicyH=gpuArray(reshape(PolicyH,[nrows,temp]));
    lotterysum=sum(AprimeProb,2);
    fprintf('RiskyBruteForce (%s): the hand lotteries sum to one at every state, this should be zero: %.3e \n',config,CoreMaxAbs(lotterysum(:)-1))

    %% The distribution at age 1: mass on the two lowest a1 points (if any) and the two lowest a2 points, every z and e, unequal weights
    mu1=zeros(N_s,1);
    cnt=0;
    for ie=1:N_ei
        for iz=1:N_zi
            for ia2=1:2
                for ia1=1:min(2,N_a1i)
                    cnt=cnt+1;
                    mu1(ia1+N_a1i*(ia2-1)+N_a*(iz-1)+N_a*N_zi*(ie-1))=cnt;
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
    if strcmp(config,'v')
        agej0=[1;2;1;2;2;1];
        T=3;
        Age=agej0+(0:1:T-1);
    else
        Age=[1,2,3,4; 2,3,4,NaN; 1,NaN,3,4; 3,4,NaN,NaN; 4,NaN,NaN,NaN; 1,2,NaN,4];
        T=4;
    end
    N=size(Age,1);
    switch config
        case 'i'
            obsnames={'wealth','spend'};
            FnsToEvaluate.wealth=@(share,sav,a2) a2;
            FnsToEvaluate.spend=@(share,sav,a2) share+sav+0.5*a2;
            MeasurementError.wealth.distribution='normal'; MeasurementError.wealth.sigma='sig_W';
            MeasurementError.spend.distribution='normal'; MeasurementError.spend.sigma='sig_y';
        case {'ii','v'}
            obsnames={'earn','assets'};
            FnsToEvaluate.earn=@(h,share,sav,aprime,a1,a2,z,w,kappa_j) w*kappa_j*z*h;
            FnsToEvaluate.assets=@(h,share,sav,aprime,a1,a2,z) a1+a2;
            MeasurementError.earn.distribution='normal'; MeasurementError.earn.type='log'; MeasurementError.earn.sigma='sig_y';
            MeasurementError.assets.distribution='normal'; MeasurementError.assets.sigma='sig_a_j';
        case 'iii'
            obsnames={'earn','assets'};
            FnsToEvaluate.earn=@(h,share,sav,aprime,a1,a2,z,e,w,kappa_j) w*kappa_j*z*e*h;
            FnsToEvaluate.assets=@(h,share,sav,aprime,a1,a2,z,e) a1+a2;
            MeasurementError.earn.distribution='t'; MeasurementError.earn.sigma='sig_y'; MeasurementError.earn.dof='nu';
            MeasurementError.assets.distribution='normal'; MeasurementError.assets.sigma='sig_a_j';
        case 'iv'
            obsnames={'spend','assets'};
            FnsToEvaluate.spend=@(share,sav1,sav2,aprime,a1,a2) share+sav1+sav2;
            FnsToEvaluate.assets=@(share,sav1,sav2,aprime,a1,a2) a1+a2;
            MeasurementError.spend.distribution='normal'; MeasurementError.spend.sigma='sig_y';
            MeasurementError.assets.distribution='normal'; MeasurementError.assets.sigma='sig_a_j';
    end
    nObs=length(obsnames);
    ObsByAgeH=NaN(N,N_j,nObs);
    for vv=1:nObs
        Data.(obsnames{vv})=NaN(N,T);
        if vv==1
            Vv=V_1;
        else
            Vv=V_2;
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
    if strcmp(config,'v')
        Data.agej0=agej0;
    else
        Data.age=Age;
    end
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
        if vv==1
            Vv=V_1;
        else
            Vv=V_2;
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
    [LogLijBF,LogLiBF,npaths]=EstimFHorzMLE_Enumerate(mu1,AprimeIdx,AprimeProb,pi_z_J,pi_e_J,logEmis,N_a,N_zi,N_ei,N_j,j0,jlast,conditional);
    [LogL,LogLi,LogLij]=LogLikelihood_FHorz(Data,MeasurementError,jequaloneDist,PolicyH,FnsToEvaluate,Params,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,simoptions,estimoptions);
    LogLij=gather(LogLij); LogLi=gather(LogLi); LogL=gather(LogL);

    fin=~isnan(LogLijBF) & ~isnan(LogLij);
    fprintf('RiskyBruteForce (%s): %i lottery points per state, %i paths enumerated, LogL=%.6f (informational) \n',config,N_probsH,npaths,LogL)
    fprintf('RiskyBruteForce (%s) LogLij vs the enumeration of every path, this should be zero: %.3e, NaN-pattern mismatches, this should be zero: %i \n',config,max([0;abs(LogLij(fin)-LogLijBF(fin))]),sum(isnan(LogLij(:))~=isnan(LogLijBF(:))))
    fprintf('RiskyBruteForce (%s) LogLi vs the enumeration of every path, this should be zero: %.3e \n',config,CoreMaxAbs(LogLi-LogLiBF))
    fprintf('RiskyBruteForce (%s) LogL vs sum(LogLi), this should be zero: %.3e \n',config,CoreMaxAbs(LogL-sum(LogLiBF)))
    output.(['LogLi_',config])=LogLi;
    output.(['LogLiBF_',config])=LogLiBF;
end
% the hand lotteries use both ends of the a2 grid (so the clamping convention is tested, not just the interior interpolation)
fprintf('RiskyBruteForce: transitions with a2 above the top of its grid, this should NOT be zero: %i \n',nclamptop)
fprintf('RiskyBruteForce: transitions with a2 below the bottom of its grid, this should NOT be zero: %i \n',nclampbottom)

end

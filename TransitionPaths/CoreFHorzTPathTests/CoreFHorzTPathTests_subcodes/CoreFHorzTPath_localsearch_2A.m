function output=CoreFHorzTPath_localsearch_2A(T,n_d,n_a,n_z,n_e,N_j,d_grid,a_grid,z_grid,pi_z,e_grid,pi_e,Params)
% vfoptions.localsearch=1 as a VALUE FUNCTION STEP, with TWO ENDOGENOUS STATES. The two endogenous state
% counterpart of doPart(9) (CoreFHorzTPath_localsearch). No general eqm and no figures: direct calls to the
% single-step dispatchers, on every combination of
%   layout:   slowOLG (transpathoptions.fastOLG=0) and fastOLG (=1)
%   shocks:   z, no z, z and e, e without z
%   corner:   without/with d, without/with the grid interpolation layer (GI2A)
% 2 x 4 x 4 = 32 cases. The model is the one of doParts 13-14 (ReturnFn2A_*, the _2A grids and parameters of
% CoreFHorzTPathTwoEndo_setup), which the driver passes in as n_a, a_grid and Params. The general eqm path is
% doPart(20).
% The grids are built by ExogShockSetup_FHorz_TPath, exactly as TransitionPath_Case1_FHorz builds them,
% so each dispatcher sees the shapes it sees on a real path; V is shaped as that command shapes V_final.
%
% THE LOCAL SEARCH IS IN a1 ONLY, CONDITIONAL ON (a2prime,a2), as GI2A's first layer: a window of
% 2*nlocalsearch+1 COARSE a1prime points around a reference held per (d,a2prime) and per state; d and a2prime
% are searched in full. The reference is [N_dref,N_a,N_z(,N_e),N_j] (slowOLG) or [N_dref,N_a,N_j,N_z(,N_e)]
% (fastOLG), N_dref=max(N_d,1)*N_a2 with d fastest, N_a=N_a1*N_a2, entries coarse a1prime indices in [1,N_a1].
%
% THE STRONG CHECK IS (5): a restricted sweep at nlocalsearch=1, centred on the reference the seed sweep
% produced from the SAME next-period V, must reproduce the unrestricted V EXACTLY. The window then always
% contains the unrestricted a1prime argmax for every (d,a2prime) (also under GI2A, where the seed reference is
% the clamped midpoint and the two clamps coincide). Because that identity would also hold if the window were
% silently ignored, (6) is the DISCRIMINATOR: the same restricted sweep centred on the wrong reference (the
% dispatcher's stay-put-in-a1 default) must give a DIFFERENT V.
% (9) is the divide-and-conquer SEED route (DC2A, level1n=[floor(sqrt(n_a1)),n_a2]: only a1 is divided):
% a DC seed sweep must give the unrestricted V and a reference that makes (5) hold again.
% (10) is slowOLG against fastOLG: the same sweeps on the two layouts give the same V, Policy and reference.
% (11) is lowmemory on the seed sweeps (the non-DC and the DC2A route), against lowmemory=0, exactly.
% References are compared FLATTENED (N_dref-by-the rest), except in (10), where they are permuted to one order.
% With GI2A, Policy is compared on its DECODED fine a1prime point (1+ngridinterp)*(lower-1)+L2 (with d and
% a2prime), never on the raw channels: the top of a coarse cell can be written as (k,n2short+2) or (k+1,1).

N_a=prod(n_a);
n_a1=n_a(1);
N_a2=prod(n_a(2:end));
% The shocks as passed in
n_z0=n_z; z_grid0=z_grid; pi_z0=pi_z;
n_e0=n_e; e_grid0=e_grid; pi_e0=pi_e;
nC=(n_a1-1)/2; % the cap: 2*nC+1=n_a1, so the window is the whole a1 grid (n_a(1)=101 is odd here)
a_grid=gpuArray(a_grid);
Params.r=0.05;
Params.w=1;
DiscountFactorParamNames={'beta'};
level1n=[floor(sqrt(n_a1)),n_a(2)]; % DC2A: divide-and-conquer in a1 only
n2short=5; % vfoptions.ngridinterp below

layoutname={'slowOLG','fastOLG'};
shockname={'z','noz','e','noz_e'};
cornername={'nod, GI0','nod, GI2A','d, GI0','d, GI2A'};
% slowOLG answers, kept for (10)
VstdS=cell(4,4); PstdS=cell(4,4); RefS=cell(4,4); VwS=cell(4,4); PwS=cell(4,4); RefwS=cell(4,4);
for ll=1:2
    fastOLG=ll-1;
    for ss=1:4
        n_z=n_z0; z_grid=z_grid0; pi_z=pi_z0; n_e=n_e0; e_grid=e_grid0; pi_e=pi_e0;
        hasz=(ss==1 || ss==3);
        hase=(ss==3 || ss==4);
        N_z=prod(n_z);
        N_e=prod(n_e);
        Nz1=max(N_z*hasz,1); % for the reshapes in (10)
        Ne1=max(N_e*hase,1);
        % The exogenous shocks, set up exactly as TransitionPath_Case1_FHorz does
        transpathoptions=struct();
        transpathoptions.fastOLG=fastOLG;
        simoptions=struct();
        simoptions.fastOLG=1; % TransitionPath_Case1_FHorz's default
        if hase
            simoptions.n_e=n_e;
            simoptions.e_grid=e_grid;
            simoptions.pi_e=pi_e;
        end
        if hasz
            n_z_ss=n_z; z_grid_ss=z_grid; pi_z_ss=pi_z;
        else
            n_z_ss=0; z_grid_ss=[]; pi_z_ss=[];
        end
        [z_gridvals_J, pi_z_J, ~, e_gridvals_J, pi_e_J]=ExogShockSetup_FHorz_TPath(n_z_ss,z_grid_ss,pi_z_ss,N_a,N_j,T,Params,{},[],{},[],transpathoptions,simoptions,4);
        % V as TransitionPath_Case1_FHorz shapes V_final
        if fastOLG==0
            if ss==1
                V0=zeros(N_a,N_z,N_j,'gpuArray');
            elseif ss==2
                V0=zeros(N_a,N_j,'gpuArray');
            elseif ss==3
                V0=zeros(N_a,N_z,N_e,N_j,'gpuArray');
            else
                V0=zeros(N_a,N_e,N_j,'gpuArray');
            end
        else
            if ss==1
                V0=zeros(N_a*N_j,N_z,'gpuArray');
            elseif ss==2
                V0=zeros(N_a,N_j,'gpuArray');
            elseif ss==3
                V0=zeros(N_a*N_j,N_z,N_e,'gpuArray');
            else
                V0=zeros(N_a*N_j,N_e,'gpuArray');
            end
        end
        N_rest=N_a*N_j*Nz1*Ne1;

        for cc=1:4
            hasd=(cc>=3);
            useGI=(cc==2 || cc==4);
            lab=['localsearch 2A FHorz step (',layoutname{ll},', ',shockname{ss},', ',cornername{cc},')'];
            if hasd
                n_d_cc=n_d;
                N_dref=prod(n_d)*N_a2;
                d_gridvals=gpuArray(d_grid);
            else
                n_d_cc=0;
                N_dref=N_a2;
                d_gridvals=[];
            end
            % The return fn for this model, from the bank's two endogenous state set
            if hasd
                if ss==1
                    ReturnFn=@(d,a1prime,a2prime,a1,a2,z,r,w,kappa_j,sigma,eta,varphi,agej,Jr,pension,phi1,phi2) ReturnFn2A_d_z_noe_nosemiz(d,a1prime,a2prime,a1,a2,z,r,w,kappa_j,sigma,eta,varphi,agej,Jr,pension,phi1,phi2);
                elseif ss==2
                    ReturnFn=@(d,a1prime,a2prime,a1,a2,r,w,kappa_j,sigma,eta,varphi,agej,Jr,pension,phi1,phi2) ReturnFn2A_d_noz_noe_nosemiz(d,a1prime,a2prime,a1,a2,r,w,kappa_j,sigma,eta,varphi,agej,Jr,pension,phi1,phi2);
                elseif ss==3
                    ReturnFn=@(d,a1prime,a2prime,a1,a2,z,e,r,w,kappa_j,sigma,eta,varphi,agej,Jr,pension,phi1,phi2) ReturnFn2A_d_z_e_nosemiz(d,a1prime,a2prime,a1,a2,z,e,r,w,kappa_j,sigma,eta,varphi,agej,Jr,pension,phi1,phi2);
                else
                    ReturnFn=@(d,a1prime,a2prime,a1,a2,e,r,w,kappa_j,sigma,eta,varphi,agej,Jr,pension,phi1,phi2) ReturnFn2A_d_noz_e_nosemiz(d,a1prime,a2prime,a1,a2,e,r,w,kappa_j,sigma,eta,varphi,agej,Jr,pension,phi1,phi2);
                end
                ReturnFnParamNames={'r','w','kappa_j','sigma','eta','varphi','agej','Jr','pension','phi1','phi2'};
            else
                if ss==1
                    ReturnFn=@(a1prime,a2prime,a1,a2,z,r,w,kappa_j,sigma,agej,Jr,pension,phi1,phi2) ReturnFn2A_nod_z_noe_nosemiz(a1prime,a2prime,a1,a2,z,r,w,kappa_j,sigma,agej,Jr,pension,phi1,phi2);
                elseif ss==2
                    ReturnFn=@(a1prime,a2prime,a1,a2,r,w,kappa_j,sigma,agej,Jr,pension,phi1,phi2) ReturnFn2A_nod_noz_noe_nosemiz(a1prime,a2prime,a1,a2,r,w,kappa_j,sigma,agej,Jr,pension,phi1,phi2);
                elseif ss==3
                    ReturnFn=@(a1prime,a2prime,a1,a2,z,e,r,w,kappa_j,sigma,agej,Jr,pension,phi1,phi2) ReturnFn2A_nod_z_e_nosemiz(a1prime,a2prime,a1,a2,z,e,r,w,kappa_j,sigma,agej,Jr,pension,phi1,phi2);
                else
                    ReturnFn=@(a1prime,a2prime,a1,a2,e,r,w,kappa_j,sigma,agej,Jr,pension,phi1,phi2) ReturnFn2A_nod_noz_e_nosemiz(a1prime,a2prime,a1,a2,e,r,w,kappa_j,sigma,agej,Jr,pension,phi1,phi2);
                end
                ReturnFnParamNames={'r','w','kappa_j','sigma','agej','Jr','pension','phi1','phi2'};
            end
            % The dispatcher for this layout and these shocks, with its own argument list
            if fastOLG==0
                if ss==1
                    disp_fn=@(V,ref,vfo) ValueFnIter_FHorz_TPath_SingleStep(V,n_d_cc,n_a,n_z,N_j,d_gridvals,a_grid,z_gridvals_J,pi_z_J,ReturnFn,Params,DiscountFactorParamNames,ReturnFnParamNames,ref,vfo);
                elseif ss==2
                    disp_fn=@(V,ref,vfo) ValueFnIter_FHorz_TPath_SingleStep_noz(V,n_d_cc,n_a,N_j,d_gridvals,a_grid,ReturnFn,Params,DiscountFactorParamNames,ReturnFnParamNames,ref,vfo);
                elseif ss==3
                    disp_fn=@(V,ref,vfo) ValueFnIter_FHorz_TPath_SingleStep_e(V,n_d_cc,n_a,n_z,n_e,N_j,d_gridvals,a_grid,z_gridvals_J,e_gridvals_J,pi_z_J,pi_e_J,ReturnFn,Params,DiscountFactorParamNames,ReturnFnParamNames,ref,vfo);
                else
                    disp_fn=@(V,ref,vfo) ValueFnIter_FHorz_TPath_SingleStep_noz_e(V,n_d_cc,n_a,n_e,N_j,d_gridvals,a_grid,e_gridvals_J,pi_e_J,ReturnFn,Params,DiscountFactorParamNames,ReturnFnParamNames,ref,vfo);
                end
            else
                if ss==1
                    disp_fn=@(V,ref,vfo) ValueFnIter_FHorz_TPath_SingleStep_fastOLG(V,n_d_cc,n_a,n_z,N_j,d_gridvals,a_grid,z_gridvals_J,pi_z_J,ReturnFn,Params,DiscountFactorParamNames,ReturnFnParamNames,ref,vfo);
                elseif ss==2
                    disp_fn=@(V,ref,vfo) ValueFnIter_FHorz_TPath_SingleStep_fastOLG_noz(V,n_d_cc,n_a,N_j,d_gridvals,a_grid,ReturnFn,Params,DiscountFactorParamNames,ReturnFnParamNames,ref,vfo);
                elseif ss==3
                    disp_fn=@(V,ref,vfo) ValueFnIter_FHorz_TPath_SingleStep_fastOLG_e(V,n_d_cc,n_a,n_z,n_e,N_j,d_gridvals,a_grid,z_gridvals_J,e_gridvals_J,pi_z_J,pi_e_J,ReturnFn,Params,DiscountFactorParamNames,ReturnFnParamNames,ref,vfo);
                else
                    disp_fn=@(V,ref,vfo) ValueFnIter_FHorz_TPath_SingleStep_fastOLG_noz_e(V,n_d_cc,n_a,n_e,N_j,d_gridvals,a_grid,e_gridvals_J,pi_e_J,ReturnFn,Params,DiscountFactorParamNames,ReturnFnParamNames,ref,vfo);
                end
            end
            % Policy as compared below: the rows as they come without GI; with GI2A the rows (d, lower coarse a1prime,
            % a2prime, L2, L2flag) (no d: without the first) DECODED to (d, fine a1prime, a2prime)
            if ~useGI
                decodeP=@(P) reshape(P,size(P,1),[]);
            elseif hasd
                decodeP=@(P) [reshape(P(1,:),1,[]); reshape((1+n2short)*(P(2,:)-1)+P(4,:),1,[]); reshape(P(3,:),1,[])];
            else
                decodeP=@(P) [reshape((1+n2short)*(P(1,:)-1)+P(3,:),1,[]); reshape(P(2,:),1,[])];
            end

            vfoptions=struct();
            vfoptions.exoticpreferences='None';
            vfoptions.divideandconquer=0;
            vfoptions.level1n=level1n;
            vfoptions.gridinterplayer=useGI;
            vfoptions.ngridinterp=n2short;
            vfoptions.lowmemory=0;
            vfoptions.verbose=0;
            vfoptions.EVpre=0; % as every transition path command sets it
            vfoptions.localsearch=0;
            vfoptions.localsearchseed=0;

            % A non-trivial next-period V: one standard sweep from zeros
            [Vnext,~]=disp_fn(V0,[],vfoptions);

            %% (1) The standard sweep, and the SEED sweep, which must agree with it
            [Vstd,Pstd]=disp_fn(Vnext,[],vfoptions);
            vfoptionsS=vfoptions;
            vfoptionsS.localsearchseed=1;
            [Vseed,Pseed,Ref]=disp_fn(Vnext,[],vfoptionsS);
            fprintf('%s: (1) seed sweep against standard sweep, V, this should be zero: %.3e \n',lab,gather(max(abs(Vseed(:)-Vstd(:)))))
            if ~useGI
                % The LSseed2A raw maxes over a1prime per (d,a2prime) then over (d,a2prime), the folded raw over
                % (d,a1prime,a2prime) in one go: same value, tie-breaking can differ. Reported, not checked.
                fprintf('%s: (1) seed sweep against standard sweep, Policy entries that differ (ties only): %i of %i \n',lab,gather(sum(Pseed(:)~=Pstd(:))),numel(Pstd))
            else
                % the seed sweep IS the standard GI2A raw here, with its third output
                fprintf('%s: (1) seed sweep against standard sweep, Policy, this should be zero: %.3e \n',lab,gather(max(abs(Pseed(:)-Pstd(:)))))
            end
            fprintf('%s: (1) seed reference holds N_dref-by-N_rest entries, should be one: %i \n',lab,size(Ref,1)==N_dref && numel(Ref)==N_dref*N_rest)
            fprintf('%s: (1) seed reference is a coarse a1prime index in [1,n_a1], should be one: %i \n',lab,gather(all(Ref(:)>=1) && all(Ref(:)<=n_a1) && all(Ref(:)==round(Ref(:)))))
            Ref=reshape(Ref,[N_dref,N_rest]);

            %% (2) Restricted at the cap, where the window is the whole a1 grid
            vfoptionsL=vfoptions;
            vfoptionsL.localsearch=1;
            vfoptionsL.nlocalsearch=nC;
            [Vcap,Pcap,RefCap]=disp_fn(Vnext,Ref,vfoptionsL);
            fprintf('%s: (2) restricted at the cap nlocalsearch=%i, V against the standard sweep, this should be zero: %.3e \n',lab,nC,gather(max(abs(Vcap(:)-Vstd(:)))))
            if useGI
                % the same two layers as GI2A once the window is the whole a1 grid; compared on the decoded fine point
                Dcap=decodeP(Pcap); Dstd=decodeP(Pstd);
                fprintf('%s: (2) restricted at the cap, decoded Policy entries that differ from the standard sweep (ties only): %i of %i \n',lab,gather(sum(Dcap(:)~=Dstd(:))),numel(Dstd))
            else
                % the same two maxima as the LSseed2A raw, in the same order
                fprintf('%s: (2) restricted at the cap, Policy against the seed sweep, this should be zero: %.3e \n',lab,gather(max(abs(Pcap(:)-Pseed(:)))))
                fprintf('%s: (2) restricted at the cap, new reference against the seed reference, this should be zero: %.3e \n',lab,gather(max(abs(RefCap(:)-Ref(:)))))
            end

            %% (3) The new reference stays inside the window it was searched in
            vfoptionsL.nlocalsearch=1;
            [V1,P1,Ref1]=disp_fn(Vnext,Ref,vfoptionsL);
            fprintf('%s: (3) new reference holds N_dref-by-N_rest entries, should be one: %i \n',lab,size(Ref1,1)==N_dref && numel(Ref1)==N_dref*N_rest)
            lo=min(max(Ref(:)-1,1),n_a1-2);
            fprintf('%s: (3) new reference lies inside its a1 window [loweredge,loweredge+2], should be one: %i \n',lab,gather(all(Ref1(:)>=lo) && all(Ref1(:)<=lo+2)))

            %% (5) THE STRONG CHECK: centred on the exact seed reference, nlocalsearch=1 is exact
            fprintf('%s: (5) restricted at nlocalsearch=1 around the exact seed reference, V against the standard sweep, this should be zero: %.3e \n',lab,gather(max(abs(V1(:)-Vstd(:)))))
            D1=decodeP(P1); Dstd=decodeP(Pstd);
            fprintf('%s: (5) restricted at nlocalsearch=1 around the exact seed reference, Policy entries that differ from the standard sweep (ties only): %i of %i \n',lab,gather(sum(D1(:)~=Dstd(:))),numel(Dstd))

            %% (6) THE DISCRIMINATOR: around the WRONG reference the window must bind
            [Vw,Pw,Refw]=disp_fn(Vnext,[],vfoptionsL);
            fprintf('%s: (6) restricted around the stay-put-in-a1 reference, V against the standard sweep, should NOT be zero: %.3e \n',lab,gather(max(abs(Vw(:)-Vstd(:)))))
            if ~useGI
                % Without GI the restricted search set is a subset of the full one, so V can only fall
                fprintf('%s: (6) restricted around the stay-put-in-a1 reference, V is never above the standard sweep, this should be zero: %.3e \n',lab,gather(max(max(Vw(:)-Vstd(:)),0)))
            end
            % the stay-put reference is the current a1 index, whatever (d,a2prime) and the other dims
            lo=reshape(min(max(repmat(repmat((1:1:n_a1),1,N_a2),[N_dref,1,N_rest/N_a])-1,1),n_a1-2),[],1);
            fprintf('%s: (6) new reference lies inside the stay-put window, should be one: %i \n',lab,gather(all(Refw(:)>=lo) && all(Refw(:)<=lo+2)))

            %% (7) GI2A: Policy's coarse a1 channel stays at or below n_a1-1, which the agent distribution needs
            if useGI
                if hasd
                    crow=2; % (d, lower coarse a1, a2prime, L2, L2flag)
                else
                    crow=1; % (lower coarse a1, a2prime, L2, L2flag)
                end
                fprintf('%s: (7) GI2A coarse a1 channel within [1,n_a1-1] at nlocalsearch=1 and around the stay-put reference, should be one: %i \n',lab,gather(all(P1(crow,:)>=1) && all(P1(crow,:)<=n_a1-1) && all(Pw(crow,:)>=1) && all(Pw(crow,:)<=n_a1-1)))
            end

            %% (8) The dispatcher's own refusals
            err8=0;
            vfoptionsE=vfoptionsL;
            vfoptionsE.localsearch=2;
            try
                disp_fn(Vnext,Ref,vfoptionsE);
            catch ME
                err8=contains(ME.message,'must be 0 or 1 here');
            end
            fprintf('%s: (8) localsearch=2 reaching the dispatcher is refused by name, should be one: %i \n',lab,err8)
            err8=0;
            try
                disp_fn(Vnext,Ref(:,1:end-1),vfoptionsL); % one entry too few per (d,a2prime)
            catch ME
                err8=contains(ME.message,'aprimeReferencePolicy must hold one');
            end
            fprintf('%s: (8) a reference of the wrong size is refused by name, should be one: %i \n',lab,err8)
            err8=0;
            try
                disp_fn(Vnext,Ref(1:end-1,:),vfoptionsL); % a per-d reference, missing the a2prime it conditions on
            catch ME
                err8=contains(ME.message,'aprimeReferencePolicy must hold one');
            end
            fprintf('%s: (8) a reference with too few (d,a2prime) rows is refused by name, should be one: %i \n',lab,err8)

            %% (9) The divide-and-conquer SEED route
            % A seed sweep with divideandconquer=1 goes through the DC2A raws (DC2A_GI2A with GI), which return the
            % same object. level1n=[floor(sqrt(n_a1)),n_a2]: the dispatcher keeps only the a1 entry.
            vfoptionsD=vfoptionsS;
            vfoptionsD.divideandconquer=1;
            [Vdc,~,Refdc]=disp_fn(Vnext,[],vfoptionsD);
            fprintf('%s: (9) DC2A seed sweep against standard sweep, V, this should be zero: %.3e \n',lab,gather(max(abs(Vdc(:)-Vstd(:)))))
            fprintf('%s: (9) DC2A seed reference holds N_dref-by-N_rest entries, should be one: %i \n',lab,size(Refdc,1)==N_dref && numel(Refdc)==N_dref*N_rest)
            fprintf('%s: (9) DC2A seed reference against the non-DC seed reference, entries that differ (ties only): %i of %i \n',lab,gather(sum(Refdc(:)~=Ref(:))),numel(Ref))
            % and it serves as a reference exactly as the non-DC one does. The restricted sweep IGNORES DC.
            vfoptionsLD=vfoptionsL;
            vfoptionsLD.divideandconquer=1;
            [V1dc,~,~]=disp_fn(Vnext,reshape(Refdc,[N_dref,N_rest]),vfoptionsLD);
            fprintf('%s: (9) restricted at nlocalsearch=1 around the DC2A seed reference, V against the standard sweep, this should be zero: %.3e \n',lab,gather(max(abs(V1dc(:)-Vstd(:)))))

            %% (10) slowOLG against fastOLG: kept on the slowOLG pass, compared on the fastOLG pass
            % slowOLG orders (a,z,e,j), fastOLG (a,j,z,e); the slowOLG answers are permuted to the fastOLG order.
            % Vw and Refw: the restricted sweep where the window binds, so the comparison is not just (1) again.
            if fastOLG==0
                VstdS{ss,cc}=Vstd; PstdS{ss,cc}=Pstd; RefS{ss,cc}=Ref; VwS{ss,cc}=Vw; PwS{ss,cc}=Pw; RefwS{ss,cc}=Refw;
            else
                VsP=reshape(permute(reshape(VstdS{ss,cc},[N_a,Nz1,Ne1,N_j]),[1,4,2,3]),[],1);
                fprintf('%s: (10) standard sweep, V against slowOLG, this should be zero: %.3e \n',lab,gather(max(abs(VsP-Vstd(:)))))
                nrow=size(Pstd,1);
                PsP=reshape(permute(reshape(PstdS{ss,cc},[nrow,N_a,Nz1,Ne1,N_j]),[1,2,5,3,4]),[],1);
                fprintf('%s: (10) standard sweep, Policy against slowOLG, this should be zero: %.3e \n',lab,gather(max(abs(PsP-Pstd(:)))))
                RsP=reshape(permute(reshape(RefS{ss,cc},[N_dref,N_a,Nz1,Ne1,N_j]),[1,2,5,3,4]),[],1);
                fprintf('%s: (10) seed reference against slowOLG, this should be zero: %.3e \n',lab,gather(max(abs(RsP-Ref(:)))))
                VsP=reshape(permute(reshape(VwS{ss,cc},[N_a,Nz1,Ne1,N_j]),[1,4,2,3]),[],1);
                fprintf('%s: (10) restricted around the stay-put-in-a1 reference, V against slowOLG, this should be zero: %.3e \n',lab,gather(max(abs(VsP-Vw(:)))))
                PsP=reshape(permute(reshape(PwS{ss,cc},[nrow,N_a,Nz1,Ne1,N_j]),[1,2,5,3,4]),[],1);
                fprintf('%s: (10) restricted around the stay-put-in-a1 reference, Policy against slowOLG, this should be zero: %.3e \n',lab,gather(max(abs(PsP-Pw(:)))))
                RsP=reshape(permute(reshape(RefwS{ss,cc},[N_dref,N_a,Nz1,Ne1,N_j]),[1,2,5,3,4]),[],1);
                fprintf('%s: (10) restricted around the stay-put-in-a1 reference, new reference against slowOLG, this should be zero: %.3e \n',lab,gather(max(abs(RsP-Refw(:)))))
                VstdS{ss,cc}=[]; PstdS{ss,cc}=[]; RefS{ss,cc}=[]; VwS{ss,cc}=[]; PwS{ss,cc}=[]; RefwS{ss,cc}=[];
            end

            %% (11) lowmemory on the seed sweeps, both layouts, with and without divide-and-conquer
            % A seed sweep is a full sweep, so lowmemory is honoured there (added 2026-12-09: before, the LSseed2A raws
            % refused lowmemory>0 and TransitionPath_Case1_FHorz refused local search with two endogenous states and
            % lowmemory>0). Each lowmemory branch is the lowmemory=0 arithmetic slice by slice: V, Policy and the
            % reference exactly. Every level the shocks allow (1 with z or e, 2 with both); without shocks, none.
            if hasz && hase
                lowmemlist=[1,2];
            elseif hasz || hase
                lowmemlist=1;
            else
                lowmemlist=[];
            end
            for lm=lowmemlist
                vfoptionsM=vfoptionsS;
                vfoptionsM.lowmemory=lm;
                [Vlm,Plm,Reflm]=disp_fn(Vnext,[],vfoptionsM);
                fprintf('%s: (11) seed sweep with lowmemory=%i against lowmemory=0, V, this should be zero: %.3e \n',lab,lm,gather(max(abs(Vlm(:)-Vseed(:)))))
                fprintf('%s: (11) seed sweep with lowmemory=%i against lowmemory=0, Policy, this should be zero: %.3e \n',lab,lm,gather(max(abs(Plm(:)-Pseed(:)))))
                fprintf('%s: (11) seed sweep with lowmemory=%i against lowmemory=0, reference, this should be zero: %.3e \n',lab,lm,gather(max(abs(Reflm(:)-Ref(:)))))
                vfoptionsMD=vfoptionsD;
                vfoptionsMD.lowmemory=lm;
                [Vlmdc,~,Reflmdc]=disp_fn(Vnext,[],vfoptionsMD);
                fprintf('%s: (11) DC2A seed sweep with lowmemory=%i against lowmemory=0, V, this should be zero: %.3e \n',lab,lm,gather(max(abs(Vlmdc(:)-Vdc(:)))))
                fprintf('%s: (11) DC2A seed sweep with lowmemory=%i against lowmemory=0, reference, this should be zero: %.3e \n',lab,lm,gather(max(abs(Reflmdc(:)-Refdc(:)))))
            end
        end
    end
end

output=1;

end

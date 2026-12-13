function output=CoreFHorzTPathExpAsset_localsearch(T,n_d_withd1,n_d_withoutd1,n_a,n_z,n_e,N_j,d_grid_withd1,d_grid_withoutd1,a_grid,z_grid,pi_z,e_grid,pi_e,Params,DiscountFactorParamNames,vfoptionsbaseline)
% vfoptions.localsearch=1 as a VALUE FUNCTION STEP, with an EXPERIENCE ASSET. No general eqm and no figures:
% direct calls to the experience asset single-step dispatchers, on every combination of
%   layout:   slowOLG (transpathoptions.fastOLG=0) and fastOLG (=1)
%   shocks:   z, no z, z and e, e without z
%   corner:   without/with d1 (d2, which drives the experience asset, is always there), without/with the grid
%             interpolation layer
% 2 x 4 x 4 = 32 cases. The experience asset counterpart of CoreFHorzTPathTests doPart(16)
% (CoreFHorzTPath_localsearch_semiz); the general eqm path is doPart(4).
% The state is a=(a1,a2), a2 the experience asset. a2prime is NOT a choice (aprimeFn sets it from (d2,a2)), so the
% window is over a1prime only, and THE REFERENCE IS CONDITIONAL ON d=(d1,d2): N_dref=N_d1*N_d2 (N_d2 with no d1)
% a1prime indexes per state, [N_dref,N_a,N_z(,N_e),N_j] slowOLG and [N_dref,N_a,N_j,N_z(,N_e)] fastOLG, with
% N_a=N_a1*N_a2 (a1 fastest), z and e dims absent when z and e are.
% The grids and transitions are built by ExogShockSetup_FHorz_TPath, exactly as TransitionPath_Case1_FHorz builds
% them without a semi-exogenous state (so the fastOLG pi_z_J keeps its N_j-1 slices and the fastOLG pi_e_J is
% (a,j)-by-e without z, (a,j)-by-1-by-e with z); V is shaped as that command shapes V_final. The experience asset
% inputs (n_d1, n_d2, d2_gridvals, a1_gridvals, a2_grid, aprimeFnParamNames) are those
% SetupNonStandardEndoStates_FHorz_TPath builds.
%
% THE STRONG CHECK IS (5): a restricted sweep at nlocalsearch=1, centred on the reference the seed sweep produced
% from the SAME next-period V, must reproduce the unrestricted V EXACTLY. (6) is its DISCRIMINATOR: the same
% restricted sweep centred on the dispatcher's stay-put default (the current a1 index) must give a DIFFERENT V.
% (9) is the divide-and-conquer SEED route. (10) is slowOLG against fastOLG on the same problem.
% Policy comparisons that can differ by tie-breaking only are REPORTED, not checked; with GI they compare the
% DECODED a1prime (the fine-grid index (lower-1)*(ngridinterp+1)+L2), as one fine point has two encodings.
% References are compared FLATTENED (N_dref-by-the rest).
%
% The driver passes a grid of its own for this part (n_a(1) odd, so the cap 2*nC+1=n_a(1) is the whole a1 grid),
% smaller than the setup's, as the restricted raws hold several arrays of the size of the full return matrix.

n_a1=n_a(1);
n_a2=n_a(2);
N_a1=n_a1;
N_a=prod(n_a);
nC=(N_a1-1)/2; % the cap: 2*nC+1=N_a1, so the window is the whole a1 grid (n_a(1) is odd here)
a1_grid=gpuArray(a_grid(1:n_a1));
a2_grid=gpuArray(a_grid(n_a1+1:end));
a1_gridvals=CreateGridvals(n_a1,a1_grid,1);
Params.r=0.05;
Params.w=1;
level1n=floor(sqrt(N_a1));
ngridinterp=5;
aprimeFn=vfoptionsbaseline.aprimeFn;
aprimeFnParamNames={'phi1','phi2'}; % the inputs of aprimeFn after (d2,a2), as SetupNonStandardEndoStates_FHorz_TPath finds them

layoutname={'slowOLG','fastOLG'};
shockname={'z','noz','e','noz_e'};
cornername={'nod1, GI0','nod1, GI1','d1, GI0','d1, GI1'};
% (10): the slowOLG answers, put in the fastOLG layout, kept for the fastOLG pass
slowstore=cell(4,4);
for ll=1:2
    fastOLG=ll-1;
    for ss=1:4
        hasz=(ss==1 || ss==3);
        hase=(ss==3 || ss==4);
        if hasz
            N_z=prod(n_z);
        else
            N_z=0;
        end
        if hase
            N_e=prod(n_e);
        else
            N_e=0;
        end
        N_zz=max(N_z,1);
        N_ee=max(N_e,1);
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
        % V as TransitionPath_Case1_FHorz shapes V_final (no semi-exogenous state)
        if fastOLG==0
            if hasz && hase
                V0=zeros(N_a,N_z,N_e,N_j,'gpuArray');
            elseif hasz
                V0=zeros(N_a,N_z,N_j,'gpuArray');
            elseif hase
                V0=zeros(N_a,N_e,N_j,'gpuArray');
            else
                V0=zeros(N_a,N_j,'gpuArray');
            end
        else
            if hasz && hase
                V0=zeros(N_a*N_j,N_z,N_e,'gpuArray');
            elseif hasz
                V0=zeros(N_a*N_j,N_z,'gpuArray');
            elseif hase
                V0=zeros(N_a*N_j,N_e,'gpuArray');
            else
                V0=zeros(N_a,N_j,'gpuArray');
            end
        end
        N_rest=N_a*N_zz*N_ee*N_j;

        for cc=1:4
            hasd1=(cc>=3);
            useGI=(cc==2 || cc==4);
            lab=['localsearch ExpAsset FHorz step (',layoutname{ll},', ',shockname{ss},', ',cornername{cc},')'];
            % The decisions, split as SetupNonStandardEndoStates_FHorz_TPath splits them: d2 is the last one
            if hasd1
                n_d=n_d_withd1; d_grid=gpuArray(d_grid_withd1);
                n_d1=n_d(1);
                n_d2=n_d(2);
                d2_grid=d_grid(n_d1+1:end);
            else
                n_d=n_d_withoutd1; d_grid=gpuArray(d_grid_withoutd1);
                n_d1=0;
                n_d2=n_d;
                d2_grid=d_grid;
            end
            d_gridvals=CreateGridvals(n_d,d_grid,1);
            d2_gridvals=CreateGridvals(n_d2,d2_grid,1);
            N_dref=max(prod(n_d1),1)*prod(n_d2);
            nPd=1+hasd1; % Policy's leading d rows: (d1,d2) or d2
            crow=nPd+1; % Policy's a1prime row (the lower coarse point with GI, then L2 and L2flag)
            % The return fn for this model, from the bank's set
            if hasd1
                if ss==1
                    ReturnFn=@(d1,d2,a1prime,a1,a2,z,r,w,kappa_j,sigma,varphi,eta,agej,Jr,pension) ReturnFn_d1_z_noe_nosemiz(d1,d2,a1prime,a1,a2,z,r,w,kappa_j,sigma,varphi,eta,agej,Jr,pension);
                elseif ss==2
                    ReturnFn=@(d1,d2,a1prime,a1,a2,r,w,kappa_j,sigma,varphi,eta,agej,Jr,pension) ReturnFn_d1_noz_noe_nosemiz(d1,d2,a1prime,a1,a2,r,w,kappa_j,sigma,varphi,eta,agej,Jr,pension);
                elseif ss==3
                    ReturnFn=@(d1,d2,a1prime,a1,a2,z,e,r,w,kappa_j,sigma,varphi,eta,agej,Jr,pension) ReturnFn_d1_z_e_nosemiz(d1,d2,a1prime,a1,a2,z,e,r,w,kappa_j,sigma,varphi,eta,agej,Jr,pension);
                else
                    ReturnFn=@(d1,d2,a1prime,a1,a2,e,r,w,kappa_j,sigma,varphi,eta,agej,Jr,pension) ReturnFn_d1_noz_e_nosemiz(d1,d2,a1prime,a1,a2,e,r,w,kappa_j,sigma,varphi,eta,agej,Jr,pension);
                end
                ReturnFnParamNames={'r','w','kappa_j','sigma','varphi','eta','agej','Jr','pension'};
            else
                if ss==1
                    ReturnFn=@(d2,a1prime,a1,a2,z,r,w,kappa_j,sigma,agej,Jr,pension) ReturnFn_nod1_z_noe_nosemiz(d2,a1prime,a1,a2,z,r,w,kappa_j,sigma,agej,Jr,pension);
                elseif ss==2
                    ReturnFn=@(d2,a1prime,a1,a2,r,w,kappa_j,sigma,agej,Jr,pension) ReturnFn_nod1_noz_noe_nosemiz(d2,a1prime,a1,a2,r,w,kappa_j,sigma,agej,Jr,pension);
                elseif ss==3
                    ReturnFn=@(d2,a1prime,a1,a2,z,e,r,w,kappa_j,sigma,agej,Jr,pension) ReturnFn_nod1_z_e_nosemiz(d2,a1prime,a1,a2,z,e,r,w,kappa_j,sigma,agej,Jr,pension);
                else
                    ReturnFn=@(d2,a1prime,a1,a2,e,r,w,kappa_j,sigma,agej,Jr,pension) ReturnFn_nod1_noz_e_nosemiz(d2,a1prime,a1,a2,e,r,w,kappa_j,sigma,agej,Jr,pension);
                end
                ReturnFnParamNames={'r','w','kappa_j','sigma','agej','Jr','pension'};
            end
            % The dispatcher for this layout and these shocks, with its own argument list
            if fastOLG==0
                if ss==1
                    disp_fn=@(V,ref,vfo) ValueFnIter_FHorz_TPath_SingleStep_ExpAsset(V,n_d1,n_d2,n_a1,n_a2,n_z,N_j,d_gridvals,d2_gridvals,a1_gridvals,a2_grid,z_gridvals_J,pi_z_J,ReturnFn,aprimeFn,Params,DiscountFactorParamNames,ReturnFnParamNames,aprimeFnParamNames,ref,vfo);
                elseif ss==2
                    disp_fn=@(V,ref,vfo) ValueFnIter_FHorz_TPath_SingleStep_ExpAsset_noz(V,n_d1,n_d2,n_a1,n_a2,N_j,d_gridvals,d2_gridvals,a1_gridvals,a2_grid,ReturnFn,aprimeFn,Params,DiscountFactorParamNames,ReturnFnParamNames,aprimeFnParamNames,ref,vfo);
                elseif ss==3
                    disp_fn=@(V,ref,vfo) ValueFnIter_FHorz_TPath_SingleStep_ExpAsset_e(V,n_d1,n_d2,n_a1,n_a2,n_z,n_e,N_j,d_gridvals,d2_gridvals,a1_gridvals,a2_grid,z_gridvals_J,e_gridvals_J,pi_z_J,pi_e_J,ReturnFn,aprimeFn,Params,DiscountFactorParamNames,ReturnFnParamNames,aprimeFnParamNames,ref,vfo);
                else
                    disp_fn=@(V,ref,vfo) ValueFnIter_FHorz_TPath_SingleStep_ExpAsset_noz_e(V,n_d1,n_d2,n_a1,n_a2,n_e,N_j,d_gridvals,d2_gridvals,a1_gridvals,a2_grid,e_gridvals_J,pi_e_J,ReturnFn,aprimeFn,Params,DiscountFactorParamNames,ReturnFnParamNames,aprimeFnParamNames,ref,vfo);
                end
            else
                if ss==1
                    disp_fn=@(V,ref,vfo) ValueFnIter_FHorz_TPath_SingleStep_fastOLG_ExpAsset(V,n_d1,n_d2,n_a1,n_a2,n_z,N_j,d_gridvals,d2_gridvals,a1_gridvals,a2_grid,z_gridvals_J,pi_z_J,ReturnFn,aprimeFn,Params,DiscountFactorParamNames,ReturnFnParamNames,aprimeFnParamNames,ref,vfo);
                elseif ss==2
                    disp_fn=@(V,ref,vfo) ValueFnIter_FHorz_TPath_SingleStep_fastOLG_ExpAsset_noz(V,n_d1,n_d2,n_a1,n_a2,N_j,d_gridvals,d2_gridvals,a1_gridvals,a2_grid,ReturnFn,aprimeFn,Params,DiscountFactorParamNames,ReturnFnParamNames,aprimeFnParamNames,ref,vfo);
                elseif ss==3
                    disp_fn=@(V,ref,vfo) ValueFnIter_FHorz_TPath_SingleStep_fastOLG_ExpAsset_e(V,n_d1,n_d2,n_a1,n_a2,n_z,n_e,N_j,d_gridvals,d2_gridvals,a1_gridvals,a2_grid,z_gridvals_J,e_gridvals_J,pi_z_J,pi_e_J,ReturnFn,aprimeFn,Params,DiscountFactorParamNames,ReturnFnParamNames,aprimeFnParamNames,ref,vfo);
                else
                    disp_fn=@(V,ref,vfo) ValueFnIter_FHorz_TPath_SingleStep_fastOLG_ExpAsset_noz_e(V,n_d1,n_d2,n_a1,n_a2,n_e,N_j,d_gridvals,d2_gridvals,a1_gridvals,a2_grid,e_gridvals_J,pi_e_J,ReturnFn,aprimeFn,Params,DiscountFactorParamNames,ReturnFnParamNames,aprimeFnParamNames,ref,vfo);
                end
            end

            vfoptions=struct();
            vfoptions.exoticpreferences='None';
            vfoptions.divideandconquer=0;
            vfoptions.level1n=level1n;
            vfoptions.gridinterplayer=useGI;
            vfoptions.ngridinterp=ngridinterp;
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
            % The decoded a1prime of the standard sweep, which every tie report below compares against
            if useGI
                PstdDec=(Pstd(crow,:)-1)*(ngridinterp+1)+Pstd(crow+1,:);
            else
                PstdDec=Pstd(crow,:);
            end
            fprintf('%s: (1) seed sweep against standard sweep, V, this should be zero: %.3e \n',lab,gather(max(abs(Vseed(:)-Vstd(:)))))
            % With GI the seed sweep IS the standard GI raw (asked for its third output); without GI the LSseed raw is
            % the unrestricted raw exactly (the same folded max over (d,a1prime)), plus the per-d argmax. Either way
            % the same Policy.
            fprintf('%s: (1) seed sweep against standard sweep, Policy, this should be zero: %.3e \n',lab,gather(max(abs(Pseed(:)-Pstd(:)))))
            fprintf('%s: (1) seed reference holds N_dref-by-N_rest entries, should be one: %i \n',lab,size(Ref,1)==N_dref && numel(Ref)==N_dref*N_rest)
            fprintf('%s: (1) seed reference is a coarse a1 index in [1,N_a1], should be one: %i \n',lab,gather(all(Ref(:)>=1) && all(Ref(:)<=N_a1) && all(Ref(:)==round(Ref(:)))))
            Ref=reshape(Ref,[N_dref,N_rest]);

            %% (2) Restricted at the cap, where the window is the whole a1 grid
            vfoptionsL=vfoptions;
            vfoptionsL.localsearch=1;
            vfoptionsL.nlocalsearch=nC;
            [Vcap,Pcap,RefCap]=disp_fn(Vnext,Ref,vfoptionsL);
            fprintf('%s: (2) restricted at the cap nlocalsearch=%i, V against the standard sweep, this should be zero: %.3e \n',lab,nC,gather(max(abs(Vcap(:)-Vstd(:)))))
            if useGI
                % per-d layer 2 then d, against GI1's folded (d,L2): same value, tie-breaking can differ
                PcapDec=(Pcap(crow,:)-1)*(ngridinterp+1)+Pcap(crow+1,:);
                fprintf('%s: (2) restricted at the cap, decoded a1prime entries that differ from the standard sweep (ties only): %i of %i \n',lab,gather(sum(PcapDec(:)~=PstdDec(:))),numel(PstdDec))
            else
                % the LS1 raw maxes over a1prime per d, then over d; the standard (and seed) raw folds (d,a1prime):
                % same value, tie-breaking can differ
                fprintf('%s: (2) restricted at the cap, Policy entries that differ from the seed sweep (ties only): %i of %i \n',lab,gather(sum(Pcap(:)~=Pseed(:))),numel(Pseed))
                % the per-d a1prime argmax, over the whole a1 grid in the same order, of the same right-hand side
                fprintf('%s: (2) restricted at the cap, new reference against the seed reference, this should be zero: %.3e \n',lab,gather(max(abs(RefCap(:)-Ref(:)))))
            end

            %% (3) The new reference stays inside the window it was searched in
            vfoptionsL.nlocalsearch=1;
            [V1,P1,Ref1]=disp_fn(Vnext,Ref,vfoptionsL);
            fprintf('%s: (3) new reference holds N_dref-by-N_rest entries, should be one: %i \n',lab,size(Ref1,1)==N_dref && numel(Ref1)==N_dref*N_rest)
            lo=min(max(Ref(:)-1,1),N_a1-2);
            fprintf('%s: (3) new reference lies inside its window [loweredge,loweredge+2], should be one: %i \n',lab,gather(all(Ref1(:)>=lo) && all(Ref1(:)<=lo+2)))

            %% (5) THE STRONG CHECK: centred on the exact seed reference, nlocalsearch=1 is exact
            fprintf('%s: (5) restricted at nlocalsearch=1 around the exact seed reference, V against the standard sweep, this should be zero: %.3e \n',lab,gather(max(abs(V1(:)-Vstd(:)))))
            if useGI
                P1Dec=(P1(crow,:)-1)*(ngridinterp+1)+P1(crow+1,:);
            else
                P1Dec=P1(crow,:);
            end
            fprintf('%s: (5) restricted at nlocalsearch=1 around the exact seed reference, decoded a1prime entries that differ from the standard sweep (ties only): %i of %i \n',lab,gather(sum(P1Dec(:)~=PstdDec(:))),numel(PstdDec))

            %% (6) THE DISCRIMINATOR: around the WRONG reference the window must bind
            [Vw,Pw,Refw]=disp_fn(Vnext,[],vfoptionsL);
            fprintf('%s: (6) restricted around the stay-put reference, V against the standard sweep, should NOT be zero: %.3e \n',lab,gather(max(abs(Vw(:)-Vstd(:)))))
            if ~useGI
                % Without GI the restricted search set is a subset of the full one, so V can only fall
                fprintf('%s: (6) restricted around the stay-put reference, V is never above the standard sweep, this should be zero: %.3e \n',lab,gather(max(max(Vw(:)-Vstd(:)),0)))
            end
            % the stay-put reference is the current a1 index, which is the a1 part of the state a=(a1,a2), a1 fastest;
            % a is the second dim of the reference in both layouts
            lo=reshape(min(max(repmat(repmat((1:1:N_a1),1,N_a/N_a1),[N_dref,1,N_rest/N_a])-1,1),N_a1-2),[],1);
            fprintf('%s: (6) new reference lies inside the stay-put window, should be one: %i \n',lab,gather(all(Refw(:)>=lo) && all(Refw(:)<=lo+2)))

            %% (7) GI: Policy's coarse channel stays at or below N_a1-1, which the agent distribution needs
            if useGI
                % rows (d1, d2, lower coarse, L2, L2flag), or (d2, lower coarse, L2, L2flag) without d1
                fprintf('%s: (7) GI coarse channel within [1,N_a1-1] at nlocalsearch=1 and around the stay-put reference, should be one: %i \n',lab,gather(all(P1(crow,:)>=1) && all(P1(crow,:)<=N_a1-1) && all(Pw(crow,:)>=1) && all(Pw(crow,:)<=N_a1-1)))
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
                disp_fn(Vnext,Ref(:,1:end-1),vfoptionsL); % one entry too few per d
            catch ME
                err8=contains(ME.message,'aprimeReferencePolicy must hold one a1prime index');
            end
            fprintf('%s: (8) a reference of the wrong size is refused by name, should be one: %i \n',lab,err8)

            %% (9) The divide-and-conquer SEED route
            % A seed sweep with divideandconquer=1 goes through the experience asset DC raws, which return the same object.
            vfoptionsD=vfoptionsS;
            vfoptionsD.divideandconquer=1;
            [Vdc,~,Refdc]=disp_fn(Vnext,[],vfoptionsD);
            fprintf('%s: (9) DC seed sweep against standard sweep, V, this should be zero: %.3e \n',lab,gather(max(abs(Vdc(:)-Vstd(:)))))
            fprintf('%s: (9) DC seed reference against the non-DC seed reference, entries that differ (ties only): %i of %i \n',lab,gather(sum(Refdc(:)~=Ref(:))),numel(Ref))
            % and it serves as a reference exactly as the non-DC one does. The restricted sweep IGNORES DC.
            vfoptionsLD=vfoptionsL;
            vfoptionsLD.divideandconquer=1;
            [V1dc,~,~]=disp_fn(Vnext,reshape(Refdc,[N_dref,N_rest]),vfoptionsLD);
            fprintf('%s: (9) restricted at nlocalsearch=1 around the DC seed reference, V against the standard sweep, this should be zero: %.3e \n',lab,gather(max(abs(V1dc(:)-Vstd(:)))))

            %% (10) slowOLG against fastOLG: the same problem in the two layouts
            % The slowOLG answers are put in the fastOLG order (a,j,z,e) and kept; the fastOLG pass compares.
            % Vnext is each layout's own sweep from zeros, so the comparison is of the two layouts end to end.
            l_P=size(Pstd,1);
            if fastOLG==0
                slowstore{ss,cc}.Vstd=permute(reshape(Vstd,[N_a,N_zz,N_ee,N_j]),[1,4,2,3]);
                slowstore{ss,cc}.Pstd=permute(reshape(Pstd,[l_P,N_a,N_zz,N_ee,N_j]),[1,2,5,3,4]);
                slowstore{ss,cc}.Ref=permute(reshape(Ref,[N_dref,N_a,N_zz,N_ee,N_j]),[1,2,5,3,4]);
                slowstore{ss,cc}.V1=permute(reshape(V1,[N_a,N_zz,N_ee,N_j]),[1,4,2,3]);
                slowstore{ss,cc}.Vw=permute(reshape(Vw,[N_a,N_zz,N_ee,N_j]),[1,4,2,3]);
                PwS=permute(reshape(Pw,[l_P,N_a,N_zz,N_ee,N_j]),[1,2,5,3,4]);
                if useGI
                    slowstore{ss,cc}.PwDec=(PwS(crow,:)-1)*(ngridinterp+1)+PwS(crow+1,:);
                else
                    slowstore{ss,cc}.PwDec=PwS(crow,:);
                end
            else
                SO=slowstore{ss,cc};
                fprintf('%s: (10) fastOLG against slowOLG, standard sweep, V, this should be zero: %.3e \n',lab,gather(max(abs(Vstd(:)-SO.Vstd(:)))))
                fprintf('%s: (10) fastOLG against slowOLG, standard sweep, Policy, this should be zero: %.3e \n',lab,gather(max(abs(Pstd(:)-SO.Pstd(:)))))
                fprintf('%s: (10) fastOLG against slowOLG, seed reference, entries that differ (ties only): %i of %i \n',lab,gather(sum(Ref(:)~=SO.Ref(:))),numel(Ref))
                fprintf('%s: (10) fastOLG against slowOLG, restricted at nlocalsearch=1 around each layout''s own seed reference, V, this should be zero: %.3e \n',lab,gather(max(abs(V1(:)-SO.V1(:)))))
                % the same (stay-put) window in both layouts, and one that binds: the two LS1 raws against each other
                fprintf('%s: (10) fastOLG against slowOLG, restricted around the stay-put reference, V, this should be zero: %.3e \n',lab,gather(max(abs(Vw(:)-SO.Vw(:)))))
                if useGI
                    PwDec=(Pw(crow,:)-1)*(ngridinterp+1)+Pw(crow+1,:);
                else
                    PwDec=Pw(crow,:);
                end
                fprintf('%s: (10) fastOLG against slowOLG, restricted around the stay-put reference, decoded a1prime entries that differ (ties only): %i of %i \n',lab,gather(sum(PwDec(:)~=SO.PwDec(:))),numel(PwDec))
                slowstore{ss,cc}=[];
            end

            %% (11) lowmemory on the seed sweeps, both layouts, with and without divide-and-conquer
            % A seed sweep is a full sweep, so lowmemory is honoured there (added 2026-12-09: before, the experience asset
            % seed raws did not read lowmemory and TransitionPath_Case1_FHorz refused local search with an experience asset
            % and lowmemory>0). Each lowmemory branch is the lowmemory=0 arithmetic slice by slice: V, Policy and the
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
                fprintf('%s: (11) DC seed sweep with lowmemory=%i against lowmemory=0, V, this should be zero: %.3e \n',lab,lm,gather(max(abs(Vlmdc(:)-Vdc(:)))))
                fprintf('%s: (11) DC seed sweep with lowmemory=%i against lowmemory=0, reference, this should be zero: %.3e \n',lab,lm,gather(max(abs(Reflmdc(:)-Refdc(:)))))
            end
        end
    end
end

output=1;

end

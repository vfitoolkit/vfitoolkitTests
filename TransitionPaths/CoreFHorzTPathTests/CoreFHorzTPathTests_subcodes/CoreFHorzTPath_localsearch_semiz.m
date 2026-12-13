function output=CoreFHorzTPath_localsearch_semiz(T,n_d,n_a,n_z,n_e,N_j,d_grid,a_grid,z_grid,pi_z,e_grid,pi_e,Params,n_d_semiz,d_grid_semiz,n_d2_semiz,d2_grid_semiz,vfoptionsbaseline)
% vfoptions.localsearch=1 as a VALUE FUNCTION STEP, with a SEMI-EXOGENOUS state. No general eqm and no figures:
% direct calls to the semiz single-step dispatchers, on every combination of
%   layout:   slowOLG (transpathoptions.fastOLG=0) and fastOLG (=1)
%   shocks:   z, no z, z and e, e without z (semiz is always there)
%   corner:   without/with d1 (d2, which drives the semiz transition, is always there), without/with the grid
%             interpolation layer
% 2 x 4 x 4 = 32 cases. The semiz counterpart of doPart(9) (CoreFHorzTPath_localsearch); the general eqm path
% is doPart(18).
% The window is over aprime, and THE REFERENCE IS CONDITIONAL ON (d1,d2): N_dref=N_d1*N_d2 (N_d2 with no d1)
% aprime indexes per state, [N_dref,N_a,N_bothz(,N_e),N_j] slowOLG and [N_dref,N_a,N_j,N_bothz(,N_e)] fastOLG,
% bothz=(semiz,z) with semiz fastest.
% The grids and transitions are built by ExogShockSetup_FHorz_TPath and SemiExogShockSetup_FHorz_TPath, exactly as
% TransitionPath_Case1_FHorz builds them (including its appended j=N_j zero row on the fastOLG pi_z_J and the
% (a,j)-by-1-by-e fastOLG pi_e_J without z), so each dispatcher sees the shapes it sees on a real path; V is shaped
% as that command shapes V_final with semiz.
%
% THE STRONG CHECK IS (5): a restricted sweep at nlocalsearch=1, centred on the reference the seed sweep produced
% from the SAME next-period V, must reproduce the unrestricted V EXACTLY. (6) is its DISCRIMINATOR: the same
% restricted sweep centred on the dispatcher's stay-put default must give a DIFFERENT V.
% (9) is the divide-and-conquer SEED route. (10) is slowOLG against fastOLG on the same problem.
% (11) is lowmemory=1 on the full sweeps (seed, DC seed, DC standard) against lowmemory=0, exactly.
% Policy comparisons that can differ by tie-breaking only are REPORTED, not checked; with GI they compare the
% DECODED aprime (the fine-grid index (lower-1)*(ngridinterp+1)+L2), as one fine point has two encodings.
% References are compared FLATTENED (N_dref-by-the rest).
%
% Inputs beyond those of CoreFHorzTPath_localsearch: n_d_semiz, d_grid_semiz (d1 and d2, for the models with d1),
% n_d2_semiz, d2_grid_semiz (d2 alone, for the models without d1), and vfoptionsbaseline (n_semiz, semiz_grid,
% SemiExoStateFn). n_d and d_grid are not used (kept so the argument list matches doPart(9)).

N_a=prod(n_a);
nC=(N_a-1)/2; % the cap: 2*nC+1=N_a, so the window is the whole grid (n_a is odd here)
a_grid=gpuArray(a_grid);
Params.r=0.05;
Params.w=1;
DiscountFactorParamNames={'beta'};
level1n=floor(sqrt(N_a));
ngridinterp=5;
N_semiz=prod(vfoptionsbaseline.n_semiz);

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
        N_bothz=N_semiz*max(N_z,1);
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
        if fastOLG==1 && hasz
            % TransitionPath_Case1_FHorz with semiz: the fastOLG SemiExo raws form joint bothz=(semiz,z) expectations
            % over all N_j slices, so pi_z_J gets the appended j=N_j zero row (as pi_semiz_J does)
            pi_z_J=cat(1,pi_z_J,zeros(1,N_z,N_z,'gpuArray'));
        end
        if fastOLG==1 && hase && ~hasz
            % TransitionPath_FHorz_shooting's pi_e_J_vf: the SemiExo value fn keeps the bothz dim, so needs (a,j)-by-1-by-e
            pi_e_J=reshape(pi_e_J,[N_a*N_j,1,N_e]);
        end
        % V as TransitionPath_Case1_FHorz shapes V_final with semiz
        if fastOLG==0
            if hase
                V0=zeros(N_a,N_bothz,N_e,N_j,'gpuArray');
            else
                V0=zeros(N_a,N_bothz,N_j,'gpuArray');
            end
        else
            if hase
                V0=zeros(N_a*N_j,N_bothz,N_e,'gpuArray');
            else
                V0=zeros(N_a*N_j,N_bothz,'gpuArray');
            end
        end
        N_rest=N_a*N_bothz*N_ee*N_j;

        for cc=1:4
            hasd1=(cc>=3);
            useGI=(cc==2 || cc==4);
            lab=['localsearch semiz FHorz step (',layoutname{ll},', ',shockname{ss},', ',cornername{cc},')'];
            if hasd1
                n_d_cc=n_d_semiz; d_grid_cc=d_grid_semiz;
            else
                n_d_cc=n_d2_semiz; d_grid_cc=d2_grid_semiz;
            end
            % The semi-exogenous state, set up exactly as TransitionPath_Case1_FHorz does (it also splits d into d1,d2)
            vfoptionsSZ=struct();
            vfoptionsSZ.n_semiz=vfoptionsbaseline.n_semiz;
            vfoptionsSZ.semiz_grid=vfoptionsbaseline.semiz_grid;
            vfoptionsSZ.SemiExoStateFn=vfoptionsbaseline.SemiExoStateFn;
            [semiz_gridvals_J, pi_semiz_J, ~, ~, vfoptionsSZ]=SemiExogShockSetup_FHorz_TPath(n_d_cc,N_j,d_grid_cc,Params,{},[],{},[],T,transpathoptions,vfoptionsSZ,struct(),4);
            n_d1=vfoptionsSZ.setup_semiexo.n_d1;
            n_d2=vfoptionsSZ.setup_semiexo.n_d2;
            d1_gridvals=vfoptionsSZ.setup_semiexo.d1_gridvals;
            d2_gridvals=vfoptionsSZ.setup_semiexo.d2_gridvals;
            N_dref=max(prod(n_d1),1)*prod(n_d2);
            nPd=1+hasd1; % Policy's leading d rows: (d1,d2) or d2
            crow=nPd+1; % Policy's aprime row (the lower coarse point with GI, then L2 and L2flag)
            % The return fn for this model, from the bank's semiz set
            if hasd1
                if ss==1
                    ReturnFn=@(d1,d2,aprime,a,semiz,z,r,w,kappa_j,sigma,agej,Jr,pension,eta,varphi,uempbenefit,searcheffortcost) ReturnFn_d1_z_noe_semiz(d1,d2,aprime,a,semiz,z,r,w,kappa_j,sigma,agej,Jr,pension,eta,varphi,uempbenefit,searcheffortcost);
                elseif ss==2
                    ReturnFn=@(d1,d2,aprime,a,semiz,r,w,kappa_j,sigma,agej,Jr,pension,eta,varphi,uempbenefit,searcheffortcost) ReturnFn_d1_noz_noe_semiz(d1,d2,aprime,a,semiz,r,w,kappa_j,sigma,agej,Jr,pension,eta,varphi,uempbenefit,searcheffortcost);
                elseif ss==3
                    ReturnFn=@(d1,d2,aprime,a,semiz,z,e,r,w,kappa_j,sigma,agej,Jr,pension,eta,varphi,uempbenefit,searcheffortcost) ReturnFn_d1_z_e_semiz(d1,d2,aprime,a,semiz,z,e,r,w,kappa_j,sigma,agej,Jr,pension,eta,varphi,uempbenefit,searcheffortcost);
                else
                    ReturnFn=@(d1,d2,aprime,a,semiz,e,r,w,kappa_j,sigma,agej,Jr,pension,eta,varphi,uempbenefit,searcheffortcost) ReturnFn_d1_noz_e_semiz(d1,d2,aprime,a,semiz,e,r,w,kappa_j,sigma,agej,Jr,pension,eta,varphi,uempbenefit,searcheffortcost);
                end
                ReturnFnParamNames={'r','w','kappa_j','sigma','agej','Jr','pension','eta','varphi','uempbenefit','searcheffortcost'};
            else
                if ss==1
                    ReturnFn=@(d2,aprime,a,semiz,z,r,w,kappa_j,sigma,agej,Jr,pension,uempbenefit,searcheffortcost) ReturnFn_nod1_z_noe_semiz(d2,aprime,a,semiz,z,r,w,kappa_j,sigma,agej,Jr,pension,uempbenefit,searcheffortcost);
                elseif ss==2
                    ReturnFn=@(d2,aprime,a,semiz,r,w,kappa_j,sigma,agej,Jr,pension,uempbenefit,searcheffortcost) ReturnFn_nod1_noz_noe_semiz(d2,aprime,a,semiz,r,w,kappa_j,sigma,agej,Jr,pension,uempbenefit,searcheffortcost);
                elseif ss==3
                    ReturnFn=@(d2,aprime,a,semiz,z,e,r,w,kappa_j,sigma,agej,Jr,pension,uempbenefit,searcheffortcost) ReturnFn_nod1_z_e_semiz(d2,aprime,a,semiz,z,e,r,w,kappa_j,sigma,agej,Jr,pension,uempbenefit,searcheffortcost);
                else
                    ReturnFn=@(d2,aprime,a,semiz,e,r,w,kappa_j,sigma,agej,Jr,pension,uempbenefit,searcheffortcost) ReturnFn_nod1_noz_e_semiz(d2,aprime,a,semiz,e,r,w,kappa_j,sigma,agej,Jr,pension,uempbenefit,searcheffortcost);
                end
                ReturnFnParamNames={'r','w','kappa_j','sigma','agej','Jr','pension','uempbenefit','searcheffortcost'};
            end
            % The dispatcher for this layout and these shocks, with its own argument list
            if fastOLG==0
                if ss==1
                    disp_fn=@(V,ref,vfo) ValueFnIter_FHorz_TPath_SingleStep_SemiExo(V,n_d1,n_d2,n_a,n_z,vfoptionsbaseline.n_semiz,N_j,d1_gridvals,d2_gridvals,a_grid,z_gridvals_J,semiz_gridvals_J,pi_z_J,pi_semiz_J,ReturnFn,Params,DiscountFactorParamNames,ReturnFnParamNames,ref,vfo);
                elseif ss==2
                    disp_fn=@(V,ref,vfo) ValueFnIter_FHorz_TPath_SingleStep_SemiExo_noz(V,n_d1,n_d2,n_a,vfoptionsbaseline.n_semiz,N_j,d1_gridvals,d2_gridvals,a_grid,semiz_gridvals_J,pi_semiz_J,ReturnFn,Params,DiscountFactorParamNames,ReturnFnParamNames,ref,vfo);
                elseif ss==3
                    disp_fn=@(V,ref,vfo) ValueFnIter_FHorz_TPath_SingleStep_SemiExo_e(V,n_d1,n_d2,n_a,n_z,vfoptionsbaseline.n_semiz,n_e,N_j,d1_gridvals,d2_gridvals,a_grid,z_gridvals_J,semiz_gridvals_J,e_gridvals_J,pi_z_J,pi_semiz_J,pi_e_J,ReturnFn,Params,DiscountFactorParamNames,ReturnFnParamNames,ref,vfo);
                else
                    disp_fn=@(V,ref,vfo) ValueFnIter_FHorz_TPath_SingleStep_SemiExo_noz_e(V,n_d1,n_d2,n_a,vfoptionsbaseline.n_semiz,n_e,N_j,d1_gridvals,d2_gridvals,a_grid,semiz_gridvals_J,e_gridvals_J,pi_semiz_J,pi_e_J,ReturnFn,Params,DiscountFactorParamNames,ReturnFnParamNames,ref,vfo);
                end
            else
                if ss==1
                    disp_fn=@(V,ref,vfo) ValueFnIter_FHorz_TPath_SingleStep_fastOLG_SemiExo(V,n_d1,n_d2,n_a,n_z,vfoptionsbaseline.n_semiz,N_j,d1_gridvals,d2_gridvals,a_grid,z_gridvals_J,semiz_gridvals_J,pi_z_J,pi_semiz_J,ReturnFn,Params,DiscountFactorParamNames,ReturnFnParamNames,ref,vfo);
                elseif ss==2
                    disp_fn=@(V,ref,vfo) ValueFnIter_FHorz_TPath_SingleStep_fastOLG_SemiExo_noz(V,n_d1,n_d2,n_a,vfoptionsbaseline.n_semiz,N_j,d1_gridvals,d2_gridvals,a_grid,semiz_gridvals_J,pi_semiz_J,ReturnFn,Params,DiscountFactorParamNames,ReturnFnParamNames,ref,vfo);
                elseif ss==3
                    disp_fn=@(V,ref,vfo) ValueFnIter_FHorz_TPath_SingleStep_fastOLG_SemiExo_e(V,n_d1,n_d2,n_a,n_z,vfoptionsbaseline.n_semiz,n_e,N_j,d1_gridvals,d2_gridvals,a_grid,z_gridvals_J,semiz_gridvals_J,e_gridvals_J,pi_z_J,pi_semiz_J,pi_e_J,ReturnFn,Params,DiscountFactorParamNames,ReturnFnParamNames,ref,vfo);
                else
                    disp_fn=@(V,ref,vfo) ValueFnIter_FHorz_TPath_SingleStep_fastOLG_SemiExo_noz_e(V,n_d1,n_d2,n_a,vfoptionsbaseline.n_semiz,n_e,N_j,d1_gridvals,d2_gridvals,a_grid,semiz_gridvals_J,e_gridvals_J,pi_semiz_J,pi_e_J,ReturnFn,Params,DiscountFactorParamNames,ReturnFnParamNames,ref,vfo);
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
            % The decoded aprime of the standard sweep, which every tie report below compares against
            if useGI
                PstdDec=(Pstd(crow,:)-1)*(ngridinterp+1)+Pstd(crow+1,:);
            else
                PstdDec=Pstd(crow,:);
            end
            fprintf('%s: (1) seed sweep against standard sweep, V, this should be zero: %.3e \n',lab,gather(max(abs(Vseed(:)-Vstd(:)))))
            if useGI
                % the seed sweep IS the standard GI raw here (asked for its third output)
                fprintf('%s: (1) seed sweep against standard sweep, Policy, this should be zero: %.3e \n',lab,gather(max(abs(Pseed(:)-Pstd(:)))))
            else
                % The LSseed raw maxes over aprime per (d1,d2), then over d1, then d2 (and goes d2 by d2 at j=N_j);
                % the standard raw folds (d1,aprime): same value, tie-breaking can differ. Reported, not checked.
                fprintf('%s: (1) seed sweep against standard sweep, Policy entries that differ (ties only): %i of %i \n',lab,gather(sum(Pseed(:)~=Pstd(:))),numel(Pstd))
            end
            fprintf('%s: (1) seed reference holds N_dref-by-N_rest entries, should be one: %i \n',lab,size(Ref,1)==N_dref && numel(Ref)==N_dref*N_rest)
            fprintf('%s: (1) seed reference is a coarse index in [1,N_a], should be one: %i \n',lab,gather(all(Ref(:)>=1) && all(Ref(:)<=N_a) && all(Ref(:)==round(Ref(:)))))
            Ref=reshape(Ref,[N_dref,N_rest]);

            %% (2) Restricted at the cap, where the window is the whole grid
            vfoptionsL=vfoptions;
            vfoptionsL.localsearch=1;
            vfoptionsL.nlocalsearch=nC;
            [Vcap,Pcap,RefCap]=disp_fn(Vnext,Ref,vfoptionsL);
            fprintf('%s: (2) restricted at the cap nlocalsearch=%i, V against the standard sweep, this should be zero: %.3e \n',lab,nC,gather(max(abs(Vcap(:)-Vstd(:)))))
            if useGI
                % per-(d1,d2) layer 2 then d1, d2, against GI1's folded (d1,L2): same value, tie-breaking can differ
                PcapDec=(Pcap(crow,:)-1)*(ngridinterp+1)+Pcap(crow+1,:);
                fprintf('%s: (2) restricted at the cap, decoded aprime entries that differ from the standard sweep (ties only): %i of %i \n',lab,gather(sum(PcapDec(:)~=PstdDec(:))),numel(PstdDec))
            else
                % the LS1 raw maxes in the same stages as the LSseed raw, so at the cap it is the seed sweep exactly
                fprintf('%s: (2) restricted at the cap, Policy against the seed sweep, this should be zero: %.3e \n',lab,gather(max(abs(Pcap(:)-Pseed(:)))))
                fprintf('%s: (2) restricted at the cap, new reference against the seed reference, this should be zero: %.3e \n',lab,gather(max(abs(RefCap(:)-Ref(:)))))
            end

            %% (3) The new reference stays inside the window it was searched in
            vfoptionsL.nlocalsearch=1;
            [V1,P1,Ref1]=disp_fn(Vnext,Ref,vfoptionsL);
            fprintf('%s: (3) new reference holds N_dref-by-N_rest entries, should be one: %i \n',lab,size(Ref1,1)==N_dref && numel(Ref1)==N_dref*N_rest)
            lo=min(max(Ref(:)-1,1),N_a-2);
            fprintf('%s: (3) new reference lies inside its window [loweredge,loweredge+2], should be one: %i \n',lab,gather(all(Ref1(:)>=lo) && all(Ref1(:)<=lo+2)))

            %% (5) THE STRONG CHECK: centred on the exact seed reference, nlocalsearch=1 is exact
            fprintf('%s: (5) restricted at nlocalsearch=1 around the exact seed reference, V against the standard sweep, this should be zero: %.3e \n',lab,gather(max(abs(V1(:)-Vstd(:)))))
            if useGI
                P1Dec=(P1(crow,:)-1)*(ngridinterp+1)+P1(crow+1,:);
            else
                P1Dec=P1(crow,:);
            end
            fprintf('%s: (5) restricted at nlocalsearch=1 around the exact seed reference, decoded aprime entries that differ from the standard sweep (ties only): %i of %i \n',lab,gather(sum(P1Dec(:)~=PstdDec(:))),numel(PstdDec))

            %% (6) THE DISCRIMINATOR: around the WRONG reference the window must bind
            [Vw,Pw,Refw]=disp_fn(Vnext,[],vfoptionsL);
            fprintf('%s: (6) restricted around the stay-put reference, V against the standard sweep, should NOT be zero: %.3e \n',lab,gather(max(abs(Vw(:)-Vstd(:)))))
            if ~useGI
                % Without GI the restricted search set is a subset of the full one, so V can only fall
                fprintf('%s: (6) restricted around the stay-put reference, V is never above the standard sweep, this should be zero: %.3e \n',lab,gather(max(max(Vw(:)-Vstd(:)),0)))
            end
            lo=reshape(min(max(repmat((1:1:N_a),[N_dref,1,N_rest/N_a])-1,1),N_a-2),[],1);
            fprintf('%s: (6) new reference lies inside the stay-put window, should be one: %i \n',lab,gather(all(Refw(:)>=lo) && all(Refw(:)<=lo+2)))

            %% (7) GI: Policy's coarse channel stays at or below N_a-1, which the agent distribution needs
            if useGI
                % rows (d1, d2, lower coarse, L2, L2flag), or (d2, lower coarse, L2, L2flag) without d1
                fprintf('%s: (7) GI coarse channel within [1,N_a-1] at nlocalsearch=1 and around the stay-put reference, should be one: %i \n',lab,gather(all(P1(crow,:)>=1) && all(P1(crow,:)<=N_a-1) && all(Pw(crow,:)>=1) && all(Pw(crow,:)<=N_a-1)))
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
                disp_fn(Vnext,Ref(:,1:end-1),vfoptionsL); % one entry too few per (d1,d2)
            catch ME
                err8=contains(ME.message,'aprimeReferencePolicy must hold one aprime index');
            end
            fprintf('%s: (8) a reference of the wrong size is refused by name, should be one: %i \n',lab,err8)

            %% (9) The divide-and-conquer SEED route
            % A seed sweep with divideandconquer=1 goes through the semiz DC raws, which return the same object.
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
            % The slowOLG answers are put in the fastOLG order (a,j,bothz,e) and kept; the fastOLG pass compares.
            % Vnext is each layout's own sweep from zeros, so the comparison is of the two layouts end to end.
            l_P=size(Pstd,1);
            if fastOLG==0
                slowstore{ss,cc}.Vstd=permute(reshape(Vstd,[N_a,N_bothz,N_ee,N_j]),[1,4,2,3]);
                slowstore{ss,cc}.Pstd=permute(reshape(Pstd,[l_P,N_a,N_bothz,N_ee,N_j]),[1,2,5,3,4]);
                slowstore{ss,cc}.Ref=permute(reshape(Ref,[N_dref,N_a,N_bothz,N_ee,N_j]),[1,2,5,3,4]);
                slowstore{ss,cc}.V1=permute(reshape(V1,[N_a,N_bothz,N_ee,N_j]),[1,4,2,3]);
                slowstore{ss,cc}.Vw=permute(reshape(Vw,[N_a,N_bothz,N_ee,N_j]),[1,4,2,3]);
                PwS=permute(reshape(Pw,[l_P,N_a,N_bothz,N_ee,N_j]),[1,2,5,3,4]);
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
                fprintf('%s: (10) fastOLG against slowOLG, restricted around the stay-put reference, decoded aprime entries that differ (ties only): %i of %i \n',lab,gather(sum(PwDec(:)~=SO.PwDec(:))),numel(PwDec))
                slowstore{ss,cc}=[];
            end

            %% (11) lowmemory=1 on the full sweeps, both layouts: the seed sweep, the DC seed sweep and the DC standard sweep
            % Added 2026-12-09. The slowOLG semiz seed raws refused lowmemory>0 (so TransitionPath_Case1_FHorz refused it with
            % fastOLG=2), and the slowOLG semiz DC raws without e accepted lowmemory=1 and ignored it. Each lowmemory=1 branch
            % is the lowmemory=0 arithmetic slice by slice: V, Policy and the reference exactly. semiz is always a shock here.
            vfoptionsM=vfoptionsS;
            vfoptionsM.lowmemory=1;
            [Vlm,Plm,Reflm]=disp_fn(Vnext,[],vfoptionsM);
            fprintf('%s: (11) seed sweep with lowmemory=1 against lowmemory=0, V, this should be zero: %.3e \n',lab,gather(max(abs(Vlm(:)-Vseed(:)))))
            fprintf('%s: (11) seed sweep with lowmemory=1 against lowmemory=0, Policy, this should be zero: %.3e \n',lab,gather(max(abs(Plm(:)-Pseed(:)))))
            fprintf('%s: (11) seed sweep with lowmemory=1 against lowmemory=0, reference, this should be zero: %.3e \n',lab,gather(max(abs(Reflm(:)-Ref(:)))))
            vfoptionsMD=vfoptionsD;
            vfoptionsMD.lowmemory=1;
            [Vlmdc,~,Reflmdc]=disp_fn(Vnext,[],vfoptionsMD);
            fprintf('%s: (11) DC seed sweep with lowmemory=1 against lowmemory=0, V, this should be zero: %.3e \n',lab,gather(max(abs(Vlmdc(:)-Vdc(:)))))
            fprintf('%s: (11) DC seed sweep with lowmemory=1 against lowmemory=0, reference, this should be zero: %.3e \n',lab,gather(max(abs(Reflmdc(:)-Refdc(:)))))
            vfoptionsSD=vfoptions;
            vfoptionsSD.divideandconquer=1;
            [Vsd0,Psd0]=disp_fn(Vnext,[],vfoptionsSD);
            vfoptionsSD.lowmemory=1;
            [Vsd1,Psd1]=disp_fn(Vnext,[],vfoptionsSD);
            fprintf('%s: (11) DC standard sweep with lowmemory=1 against lowmemory=0, V, this should be zero: %.3e \n',lab,gather(max(abs(Vsd1(:)-Vsd0(:)))))
            fprintf('%s: (11) DC standard sweep with lowmemory=1 against lowmemory=0, Policy, this should be zero: %.3e \n',lab,gather(max(abs(Psd1(:)-Psd0(:)))))
        end
    end
end

output=1;

end

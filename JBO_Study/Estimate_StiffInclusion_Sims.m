%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Estéfano Machado Ferrer
% Date of creation: 17-12-2026
%
% Background / inclusion statistics at the 1.3 mm kernel and figure of the
% stiff-inclusion simulations (INC0610) with the 30-11-2026 settings.
% SBM is re-estimated from the recovered frames on 100 x 100; MB and raster
% MB already use that grid. Background 1.5-5 mm, outside 1.3 x the ellipse.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
L=jbo_paths('data'); T=fullfile(L,'Experiments with SS-OCT 1300 nm (Twin OCT)'); addpath(genpath(fullfile(T,'Codes'))); addpath(genpath(fullfile(T,'Codes_SBM_Processing')));
B=[jbo_paths('sim_results') '/SDOCT_StiffInclusion_17-12-2026']; Out=fullfile(L,'SD-OCT-1310nm','Manuscript_JBO_Inputs'); set(0,'DefaultFigureVisible','off','DefaultAxesFontSize',14);
e=[2 2 2.25 1.5]; C={}; G=struct(); N=["1D PG" "2D PG" "2D PG-TV"];
for s=["SetA" "SetB"], for Tu=[1000 660]
    gt=[3.95 6.58]; if Tu==660, gt=[4.33 7.06]; end
    k=s+"_"+Tu; tf=@(p) dir(fullfile(B,s,'INC0610',p,'**',"*SimResults*_"+Tu+"us.mat"));
    d=tf("Multimeridian_MB"); R=getfield(load(fullfile(d.folder,d.name),'Results'),'Results'); n=R.Metadata.Number_Meridians; ta=n*100*650*20e-6; F={'MB_1DPG','MB_2DPG','MB_2DPG_TV'}; %#ok<GFLD>
    for j=1:3, M=R.(F{j}); C(end+1,:)=[{s,round(1e6/Tu),"MB",n,N(j),ta},st(M.Elastogram_Masked,M.Xaxis_mm,M.Yaxis_mm,e,gt)]; end %#ok<SAGROW>
    G.(k).MB=struct('x',M.Xaxis_mm,'y',M.Yaxis_mm,'E',M.Elastogram_Masked,'t',sprintf('MB, %d meridians',n)); G.(k).gt=gt;
    d=tf("Raster_BM"); R=getfield(load(fullfile(d.folder,d.name),'Results'),'Results'); F={'BM_2DPG','BM_2DPG_TV'}; %#ok<GFLD>
    for j=1:2, M=R.(F{j}); C(end+1,:)=[{s,round(1e6/Tu),"raster MB",50,N(j+1),2500*650*20e-6},st(M.Elastogram_Masked,M.Xaxis_mm,M.Yaxis_mm,e,gt)]; end %#ok<SAGROW>
    G.(k).RB=struct('x',M.Xaxis_mm,'y',M.Yaxis_mm,'E',M.Elastogram_Masked,'t','Raster MB, 50 x 50');
    d=tf("SBM"); R=getfield(load(fullfile(d.folder,d.name),'Results'),'Results'); P=R.Parameters; n=R.Metadata.nBscans; V=R.SampledData.Recovered_Frames; nF=size(V,3); %#ok<GFLD>
    x=linspace(-6,6,size(V,2)); y=linspace(-6,6,size(V,1)); U=(2/nF)*sum((V-mean(V,3)).*exp(-1j*2*pi*P.N_P*reshape(0:nF-1,1,1,[])/nF),3);
    U=movmean(U,5,2); ix=round(linspace(1,numel(x),100)); [Uq,xq,yq]=SBM_InterpolateSquare(U(:,ix),linspace(x(ix(1)),x(ix(end)),100),y,'spline',100); [X,Y]=meshgrid(xq,yq); Uq(hypot(X,Y)<1.5|hypot(X,Y)>6)=NaN; ws=warning('off','all');
    O=OCE_PG2D(Uq,xq,yq,1/P.Ts_SBM,1/P.T_excitation,'InputIsPhasor',true,'KernelSize_px',11,'R2Threshold',.7,'SpeedLimits',[.5 40],'MuTVRel',.1,'TVIterations',500,'Verbose',false); warning(ws);
    ta=struct('SetA_1000',9.003,'SetA_660',7.863,'SetB_1000',26.353,'SetB_660',17.258); ta=ta.(k);   % measured runs, sidecar Duration_s (preamble + flyback)
    C(end+1,:)=[{s,round(1e6/Tu),"SBM",n,N(2),ta},st(O.Elastogram_2DPG_Masked,xq,yq,e,gt)]; C(end+1,:)=[{s,round(1e6/Tu),"SBM",n,N(3),ta},st(O.Elastogram_2DPG_TV_Masked,xq,yq,e,gt)]; %#ok<SAGROW>
    G.(k).SB=struct('x',xq,'y',yq,'E',O.Elastogram_2DPG_TV_Masked,'t',sprintf('SBM, %d B-lines',n)); fprintf('%s N_P %g N_F %d\n',k,P.N_P,nF);
end, end
C=cell2table(C,'VariableNames',{'Setting','f_Hz','Protocol','Pattern','Estimator','AcqTime_s','c_bg_true','c_inc_true','c_bg','Ea_bg','Ep_bg','c_inc','Ea_inc','ratio','ratio_true','CNR','bg_mm2','inc_mm2'}); for v=6:18, C.(v)=round(C.(v),3); end
disp(C); writetable(C,fullfile(Out,'Sim_StiffInclusion_30-11_Settings.csv')); save(fullfile(B,'StiffInclusion_Maps_1p3mm.mat'),'G','C');
for s=["SetA" "SetB"]
f=figure('Color','w','Position',[0 0 1900 980]); tl=tiledlayout(f,2,4,'TileSpacing','compact','Padding','compact'); p=0; v=linspace(-6,6,300); [X,Y]=meshgrid(v); Tq=[1000 660];
for r=1:2
    g=G.(s+"_"+Tq(r)); Z=g.gt(1)*ones(300); Z(((X-2)/2.25).^2+((Y-2)/1.5).^2<=1)=g.gt(2); Q={struct('x',v,'y',v,'E',Z,'t','Medium'),g.MB,g.RB,g.SB};
    for j=1:4
        ax=nexttile(tl); p=p+1; q=Q{j}; h=imagesc(ax,q.x,q.y,q.E); set(h,'AlphaData',isfinite(q.E)); axis(ax,'image','ij'); set(ax,'Color',[.15 .15 .15],'XLim',[-6 6],'YLim',[-6 6],'XTick',-5:5:5,'YTick',-5:5:5); colormap(ax,turbo); clim(ax,[2 10]); hold(ax,'on'); t=linspace(0,2*pi,200);
        plot(ax,2+2.25*cos(t),2+1.5*sin(t),'w--','LineWidth',2); plot(ax,0,0,'w+','MarkerSize',12,'LineWidth',2.5); hold(ax,'off'); xlabel(ax,'x [mm]'); ylabel(ax,'y [mm]'); title(ax,sprintf('(%s) %s, %d Hz',char('a'+p-1),q.t,round(1e6/Tq(r))));
    end
end
cb=colorbar(ax); cb.Layout.Tile='east'; ylabel(cb,'Phase speed [m/s]'); exportgraphics(f,fullfile(Out,"Fig_Sim_StiffInclusion_"+replace(s,["SetA" "SetB"],["16mer_21B" "24mer_31B"])+".png"),'Resolution',200);
end
function a=st(E,x,y,e,gt)
if size(E,1)~=numel(y), error('size'); end
[X,Y]=meshgrid(x,y); rs=hypot(X,Y); v=isfinite(E)&rs>=1.5; r=((X-e(1))/e(3)).^2+((Y-e(2))/e(4)).^2; bg=v&rs<=5&r>=1.69; in=v&r<=1; b=E(bg); s=E(in); m=mean(b); dA=mean(diff(x))*mean(diff(y));
a={gt(1),gt(2),median(b),100*abs(m-gt(1))/gt(1),100*std(b)/m,median(s),100*abs(mean(s)-gt(2))/gt(2),median(s)/median(b),gt(2)/gt(1),abs(m-mean(s))/sqrt((var(b)+var(s))/2),nnz(bg)*dA,nnz(in)*dA};
end

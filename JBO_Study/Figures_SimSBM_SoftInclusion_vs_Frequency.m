%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Estéfano Machado Ferrer
% Date of creation: 17-12-2026
%
% Simulated SBM of the soft inclusion (INC1006, 41 B-lines, 2D PG-TV) at the
% four frequencies, 1.3 mm kernel, x right / y down, plus recovered contrast.
% Needs SimMaps_1p3mm.mat from Recompute_SimSBM_Kernel.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
SD=[jbo_paths('data') '/SD-OCT-1310nm']; set(0,'DefaultFigureVisible','off','DefaultAxesFontSize',15);
load(fullfile(SD,'Results','Inclusions_30-11-2026_SBM','Summary','SimMaps_1p3mm.mat'),'SimMaps','C'); T=[1000 800 660 500]; f=[1000 1250 1515 2000];
F=figure('Color','w','Position',[0 0 1500 900]); tl=tiledlayout(F,2,3,'TileSpacing','compact','Padding','compact');
for i=1:4
    W=SimMaps(strcmp(string({SimMaps.Medium}),'INC1006')&[SimMaps.T]==T(i)&[SimMaps.n]==41); ax=nexttile(tl,i);
    h=imagesc(ax,W.x,W.y,W.E); set(h,'AlphaData',isfinite(W.E)); axis(ax,'image','ij'); set(ax,'Color',[.15 .15 .15],'XLim',[-6 6],'YLim',[-6 6],'XTick',-5:5:5,'YTick',-5:5:5); colormap(ax,turbo); clim(ax,[2 10]); hold(ax,'on'); t=linspace(0,2*pi,200);
    plot(ax,2+2.25*cos(t),2+1.5*sin(t),'w--','LineWidth',2); plot(ax,0,0,'w+','MarkerSize',12,'LineWidth',2.5); hold(ax,'off'); xlabel(ax,'x [mm]'); ylabel(ax,'y [mm]'); title(ax,sprintf('(%s) SBM, 41 B-lines, %d Hz',char('a'+i-1),f(i)));
    if i>2, cb=colorbar(ax); ylabel(cb,'Phase speed [m/s]'); end
end
ax=nexttile(tl,5,[1 2]); hold(ax,'on'); P={"SBM",41,"1.3 mm",'s-',[.85 .33 .1],'SBM, 41 B-lines';"MB",16,"1.3 mm (stored)",'o-',[0 .45 .74],'MB, 16 meridians'}; L=gobjects(1,3);
Q=@(p,n,k) sortrows(C(C.Medium=="INC1006"&C.Protocol==p&C.Pattern==n&C.Kernel==k&C.Estimator=="2D PG-TV",:),'T_us','descend');
for j=1:2, q=Q(P{j,1},P{j,2},P{j,3}); L(j)=plot(ax,1e3./q.T_us,q.ratio,P{j,4},'Color',P{j,5},'MarkerFaceColor',P{j,5},'LineWidth',2,'MarkerSize',9); end
L(3)=plot(ax,1e3./q.T_us,q.ratio_true,'k--','LineWidth',2); hold(ax,'off'); grid(ax,'on'); box(ax,'on'); xlim(ax,[.9 2.1]); ylim(ax,[.5 .9]); xlabel(ax,'Excitation frequency [kHz]'); ylabel(ax,'Inclusion / background speed'); legend(ax,L,[P(:,6)' {'Medium'}],'Location','northeast'); title(ax,'(e) Recovered contrast, 1.3 mm kernel');
exportgraphics(F,fullfile(SD,'Manuscript_JBO_Inputs','Fig_Sim_SBM_SoftInclusion_vs_Frequency_1p3mm.png'),'Resolution',200);

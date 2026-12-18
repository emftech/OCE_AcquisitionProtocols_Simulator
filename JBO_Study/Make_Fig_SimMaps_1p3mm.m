%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Estéfano Machado Ferrer
% Date of creation: 17-12-2026
%
% Make_Fig_SimMaps_1p3mm : simulated speed maps of set B (close-out runs),
% all with the 1.3 mm kernel, 1515 Hz (660 us).
%  fig_sim_homog : rows CYL10 / CYL06; columns ground truth, MB 16 meridians
%                  1D PG and 2D PG-TV, SBM 11 and 41 B-lines (2D PG-TV, 1.3 mm
%                  re-estimate), raster MB 50 x 50 (2D PG-TV).
%  fig_density   : SBM 2D PG-TV on CYL06 with 11/21/41/81 B-lines (top) and
%                  MB 2D PG-TV on CYL10 with 4/8/16/32 meridians (bottom).
% Source at the origin, x right, y down; near field r < 1.5 mm blanked.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
L = jbo_paths('data'); FigDir = fullfile(L,'Manuscript_JBO','figures'); set(groot,'DefaultFigureVisible','off');
B = [jbo_paths('sim_results') '/SDOCT_Closeout_30-11-2026/'];
S = load(fullfile(L,'SD-OCT-1310nm','Results','Inclusions_30-11-2026_SBM','Summary','SimMaps_1p3mm.mat'),'SimMaps'); SM = S.SimMaps;
xg = linspace(-6,6,241); [Xg,Yg] = meshgrid(xg); NF = hypot(Xg,Yg) < 1.5; Tu = 660;
med = ["CYL10" "CYL06"]; P = cell(2,6); gt = zeros(1,2);
for r = 1:2
    R = mb(B,med(r),16,Tu); g = R.GroundTruth; gt(r) = mode(round(g.GT_SpeedMap(g.Bkg_Mask),6));
    P{r,1} = gt(r)*ones(size(Xg)); P{r,2} = gridit(R.MB_1DPG,Xg,Yg); P{r,3} = gridit(R.MB_2DPG_TV,Xg,Yg);
    P{r,4} = sbm(SM,med(r),11,Tu,Xg,Yg); P{r,5} = sbm(SM,med(r),41,Tu,Xg,Yg);
    q = load(fullfile(B,med(r),'Raster_BM','50x50_Positions',sprintf('Quasi_Harmonic_Ideal_%dus',Tu),sprintf('Raster_BM_50x50_SimResults_Cylindrical_%dus.mat',Tu)));
    f = fieldnames(q); P{r,6} = gridit(q.(f{1}).BM_2DPG_TV,Xg,Yg);
end
ttl = ["Ground truth" "MB 16 mer., 1D PG" "MB 16 mer., 2D PG-TV" "SBM 11 B, 2D PG-TV" "SBM 41 B, 2D PG-TV" "Raster MB, 2D PG-TV"];
fg = figure('Color','w','Units','inches','Position',[0 0 7.0 2.8]); tl = tiledlayout(fg,2,6,'TileSpacing','tight','Padding','compact'); lb = 'a';
for r = 1:2
    for c = 1:6
        ax = panel(tl,xg,P{r,c},NF,gt(r)*[0.8 1.2],lb); lb = char(lb+1);
        if r == 1, title(ax,ttl(c),'FontSize',6.5,'FontWeight','normal'); ax.XTickLabel = []; else, xlabel(ax,'x (mm)'); end
        if c > 1, ax.YTickLabel = []; else, ylabel(ax,sprintf('%s\ny (mm)',med(r))); end
    end
    cb = colorbar(ax); cb.FontSize = 6.5; ylabel(cb,'m/s');
end
save_fig(fg,FigDir,'figc_sim_homog');

P = cell(2,4); R10 = mb(B,"CYL10",16,Tu); g = R10.GroundTruth; g10 = mode(round(g.GT_SpeedMap(g.Bkg_Mask),6));
R06 = mb(B,"CYL06",16,Tu); g = R06.GroundTruth; g06 = mode(round(g.GT_SpeedMap(g.Bkg_Mask),6));
rowlab = ["CYL06" "CYL10"]; nb = [11 21 41 81]; nm = [4 8 16 32];
for c = 1:4
    P{1,c} = sbm(SM,"CYL06",nb(c),Tu,Xg,Yg); R = mb(B,"CYL10",nm(c),Tu); P{2,c} = gridit(R.MB_2DPG_TV,Xg,Yg);
end
fg = figure('Color','w','Units','inches','Position',[0 0 6.2 3.3]); tl = tiledlayout(fg,2,4,'TileSpacing','tight','Padding','compact'); lb = 'a';
for r = 1:2
    gv = [g06 g10]; for c = 1:4
        ax = panel(tl,xg,P{r,c},NF,gv(r)*[0.8 1.2],lb); lb = char(lb+1);
        if r == 1, title(ax,sprintf('SBM, %d B-lines',nb(c)),'FontSize',7,'FontWeight','normal'); ax.XTickLabel = []; else, title(ax,sprintf('MB, %d meridians',nm(c)),'FontSize',7,'FontWeight','normal'); xlabel(ax,'x (mm)'); end
        if c > 1, ax.YTickLabel = []; else, ylabel(ax,sprintf('%s\ny (mm)',rowlab(r))); end
    end
    cb = colorbar(ax); cb.FontSize = 7; ylabel(cb,'m/s');
end
save_fig(fg,FigDir,'figc_density'); fprintf('OK sim maps 1.3 mm\n');

% ---- inclusions (fig_sim_incl): rows INC0610 / INC1006 ----
med = ["INC0610" "INC1006"]; P = cell(2,6); gb = zeros(2,2); e = [2 2 2.25 1.5]; th = linspace(0,2*pi,180);
for r = 1:2
    R16 = mb(B,med(r),16,Tu); R32 = mb(B,med(r),32,Tu); g = R16.GroundTruth;
    gb(r,:) = [mode(round(g.GT_SpeedMap(g.Bkg_Mask),6)) mode(round(g.GT_SpeedMap(g.Inc_Mask),6))];
    G = gb(r,1)*ones(size(Xg)); G(((Xg-e(1))/e(3)).^2+((Yg-e(2))/e(4)).^2<=1) = gb(r,2); P{r,1} = G;
    P{r,2} = gridit(R16.MB_1DPG,Xg,Yg); P{r,3} = gridit(R16.MB_2DPG,Xg,Yg); P{r,4} = gridit(R32.MB_2DPG_TV,Xg,Yg);
    P{r,5} = sbm(SM,med(r),41,Tu,Xg,Yg);
    q = load(fullfile(B,med(r),'Raster_BM','50x50_Positions',sprintf('Quasi_Harmonic_Ideal_%dus',Tu),sprintf('Raster_BM_50x50_SimResults_Non_Cylindrical_%dus.mat',Tu)));
    f = fieldnames(q); P{r,6} = gridit(q.(f{1}).BM_2DPG,Xg,Yg);
end
ttl = ["Ground truth" "MB 16 mer., 1D PG" "MB 16 mer., 2D PG" "MB 32 mer., 2D PG-TV" "SBM 41 B, 2D PG-TV" "Raster MB, 2D PG"];
fg = figure('Color','w','Units','inches','Position',[0 0 7.0 2.8]); tl = tiledlayout(fg,2,6,'TileSpacing','tight','Padding','compact'); lb = 'a';
for r = 1:2
    for c = 1:6
        ax = panel(tl,xg,P{r,c},NF,[min(gb(r,:)) max(gb(r,:))].*[0.75 1.25],lb); lb = char(lb+1);
        plot(ax,e(1)+e(3)*cos(th),e(2)+e(4)*sin(th),'w--','LineWidth',.8);
        if r == 1, title(ax,ttl(c),'FontSize',6.5,'FontWeight','normal'); ax.XTickLabel = []; else, xlabel(ax,'x (mm)'); end
        if c > 1, ax.YTickLabel = []; else, ylabel(ax,sprintf('%s\ny (mm)',med(r))); end
    end
    cb = colorbar(ax); cb.FontSize = 6.5; ylabel(cb,'m/s');
end
save_fig(fg,FigDir,'figc_sim_incl'); fprintf('OK incl\n');


function R = mb(B,med,n,Tu)
d = dir(fullfile(B,med,'Multimeridian_MB','**',sprintf('%d Meridians',n),'**',sprintf('MB_SimResults_*%dus*.mat',Tu)));
if isempty(d), d = dir(fullfile(B,med,'Multimeridian_MB','**',sprintf('%d Meridians',n),'**','MB_SimResults_*.mat')); d = d(contains({d.folder},sprintf('%dus',Tu))); end
S = load(fullfile(d(1).folder,d(1).name),'Results'); R = S.Results;
end
function V = sbm(SM,med,n,Tu,Xg,Yg)
k = find(string({SM.Medium})==med & [SM.n]==n & [SM.T]==Tu,1); m = SM(k); V = gridxy(m.x,m.y,m.E,Xg,Yg);
end
function V = gridit(M,Xg,Yg)
V = gridxy(M.Xaxis_mm,M.Yaxis_mm,M.Elastogram_Masked,Xg,Yg);
end
function V = gridxy(x,y,E,Xg,Yg)
if isvector(x) && isvector(y) && numel(x)==size(E,2) && numel(y)==size(E,1)
    V = interp2(x(:)',y(:),E,Xg,Yg,'linear');
else
    if isvector(x), [x,y] = meshgrid(x,y); end
    v = isfinite(E); F = scatteredInterpolant(x(v),y(v),E(v),'linear','none'); V = F(Xg,Yg);
    D = interp2(x(1,:),y(:,1),double(v),Xg,Yg,'nearest'); V(D~=1) = NaN;
end
end
function ax = panel(tl,xg,P,NF,CL,lb)
ax = nexttile(tl); P(NF) = NaN; h = imagesc(ax,xg,xg,P); set(h,'AlphaData',isfinite(P)); set(ax,'Color',[.15 .15 .15]);
axis(ax,'image'); set(ax,'YDir','reverse','FontSize',7,'XTick',-5:5:5,'YTick',-5:5:5,'TickDir','out','LineWidth',.5); clim(ax,CL); colormap(ax,turbo); hold(ax,'on');
plot(ax,0,0,'w+','MarkerSize',5,'LineWidth',1); text(ax,-5.6,-5.0,['(' lb ')'],'Color','w','FontWeight','bold','FontSize',7);
end
function save_fig(fg,D,n)
exportgraphics(fg,fullfile(D,[n '.png']),'Resolution',600);
end

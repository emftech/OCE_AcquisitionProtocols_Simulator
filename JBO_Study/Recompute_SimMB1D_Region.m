%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Estéfano Machado Ferrer
% Date of creation: 17-12-2026
%
% Recompute_SimMB1D_Region : adds the MB 1D PG and 1D PG-TV maps of the
% close-out simulations (set B) to SimSBM_Kernel_0p38_vs_1p3mm.csv, with the
% same background region as every other row (1.5-5 mm from the source,
% outside 1.3x the ellipse), and recomputes the dispersion slopes.
% Output: Results/Inclusions_30-11-2026_SBM/Summary/SimAll_Region1p5to5.csv
%         and SimAll_DispersionSlopes_Region1p5to5.csv (+ copies in Manuscript_JBO_Inputs).
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
L=jbo_paths('data'); Out=fullfile(L,'SD-OCT-1310nm','Results','Inclusions_30-11-2026_SBM','Summary'); MJ=fullfile(L,'SD-OCT-1310nm','Manuscript_JBO_Inputs');
B=[jbo_paths('sim_results') '/SDOCT_Closeout_30-11-2026/'];
C0=readtable(fullfile(Out,'SimSBM_Kernel_0p38_vs_1p3mm.csv'),'TextType','string'); C={};
for med=["CYL10" "CYL06" "INC1006" "INC0610"]
  d=dir(B+med+"/Multimeridian_MB/**/MB_SimResults_*.mat");
  for i=1:numel(d)
    S=load(fullfile(d(i).folder,d(i).name),'Results'); R=S.Results; Tu=round(R.Parameters.T_excitation*1e6); g=R.GroundTruth;
    gt=[mode(round(g.GT_SpeedMap(g.Bkg_Mask),6)) NaN]; e=[];
    if any(g.Inc_Mask(:)), gt(2)=mode(round(g.GT_SpeedMap(g.Inc_Mask),6)); e=[2 2 2.25 1.5]; end
    for q=["1DPG" "1DPG_TV"]
      M=R.("MB_"+q); C(end+1,:)=[{med,"MB",Tu,R.Metadata.Number_Meridians,"1.3 mm (stored)",replace("1D "+replace(q,"1DPG","PG"),"_TV","-TV")},st(M.Elastogram_Masked,M.Xaxis_mm,M.Yaxis_mm,e,gt)]; %#ok<SAGROW>
    end
  end
end
C=cell2table(C,'VariableNames',C0.Properties.VariableNames); for v=7:15, C.(v)=round(C.(v),3); end
A=[C0; C]; A=sortrows(A,{'Medium','T_us','Protocol','Pattern','Estimator','Kernel'});
writetable(A,fullfile(Out,'SimAll_Region1p5to5.csv')); copyfile(fullfile(Out,'SimAll_Region1p5to5.csv'),MJ);
D=dispersion(A); writetable(D,fullfile(Out,'SimAll_DispersionSlopes_Region1p5to5.csv')); copyfile(fullfile(Out,'SimAll_DispersionSlopes_Region1p5to5.csv'),MJ);
disp(C(C.T_us==660 & C.Medium=="CYL10",:)); disp(D(D.Protocol=="MB",:)); fprintf('OK\n');

function a=st(E,x,y,e,gt)
if isvector(x), [X,Y]=meshgrid(x,y); else, X=x; Y=y; end
rs=hypot(X,Y); v=isfinite(E)&rs>=1.5&rs<=5; a={gt(1),gt(2)}; bg=v; in=false(size(v));
if ~isempty(e), r=((X-e(1))/e(3)).^2+((Y-e(2))/e(4)).^2; in=isfinite(E)&rs>=1.5&r<=1; bg=v&r>=1.69; end
b=E(bg); s=E(in); m=mean(b); cn=NaN; if ~isempty(s), cn=abs(m-mean(s))/sqrt((var(b)+var(s))/2); end
a=[a,{median(b),100*abs(m-gt(1))/gt(1),100*std(b)/m,median(s),median(s)/median(b),gt(2)/gt(1),cn}];
end
function D=dispersion(C)
D={}; H=C(startsWith(C.Medium,"CYL"),:); [g,M,P,N,E,K]=findgroups(H.Medium,H.Protocol,H.Pattern,H.Estimator,H.Kernel);
for i=1:max(g), q=H(g==i,:); if height(q)<3, continue; end; f=1e3./q.T_us; a=polyfit(f,q.bg,1); b=polyfit(f,q.c_bg,1); D(end+1,:)={M(i),P(i),N(i),E(i),K(i),height(q),round(a(1),4),round(b(1),4),round(100*(a(1)/b(1)-1),2)}; end %#ok<AGROW>
D=cell2table(D,'VariableNames',{'Medium','Protocol','Pattern','Estimator','Kernel','N_freq','slope_mps_per_kHz','slope_true','slope_error_pct'});
end

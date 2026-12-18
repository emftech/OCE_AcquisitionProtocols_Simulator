%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Estéfano Machado Ferrer
% Date of creation: 17-12-2026
%
% Recompute_SimSBM_Kernel : the close-out SBM simulations used an 11 px
% kernel on the N_A x N_A grid (0.38 mm), but MB and raster MB on 100 x 100
% (1.3 mm). Here the stored recovered frames of every SBM simulation go
% through the experimental estimator at both kernel sizes, so MB / SBM and
% simulation / experiment can be compared at the same kernel. Reads the
% simulator results only; writes in Results/Inclusions_30-11-2026_SBM/Summary.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
L=jbo_paths('data'); T=fullfile(L,'Experiments with SS-OCT 1300 nm (Twin OCT)'); addpath(genpath(fullfile(T,'Codes'))); addpath(genpath(fullfile(T,'Codes_SBM_Processing')));
B=[jbo_paths('sim_results') '/SDOCT_Closeout_30-11-2026/']; Out=fullfile(L,'SD-OCT-1310nm','Results','Inclusions_30-11-2026_SBM','Summary'); C={}; SF=["SBM_2DPG" "SBM_2DPG_TV"]; EN=["2D PG" "2D PG-TV"]; SimMaps=struct('Medium',{},'T',{},'n',{},'x',{},'y',{},'E',{},'gt',{});
for med=["CYL10" "CYL06" "INC1006" "INC0610"]
  for pr=["SBM/**/SBM_SimResults_*.mat" "Multimeridian_MB/**/MB_SimResults_*.mat" "Raster_BM/**/*SimResults*.mat"]
    d=dir(B+med+"/"+pr);
    for i=1:numel(d)
      S=load(fullfile(d(i).folder,d(i).name),'Results'); R=S.Results; Tu=round(R.Parameters.T_excitation*1e6); g=R.GroundTruth; gt=[mode(round(g.GT_SpeedMap(g.Bkg_Mask),6)) NaN]; e=[];
      if any(g.Inc_Mask(:)), gt(2)=mode(round(g.GT_SpeedMap(g.Inc_Mask),6)); e=[2 2 2.25 1.5]; end
      if startsWith(pr,"SBM")
        n=R.Metadata.nBscans; F=R.SampledData.Recovered_Frames; nF=size(F,3); P=R.Parameters; x=linspace(P.horizontalMin,P.horizontalMax,size(F,2)); y=linspace(P.verticalMin,P.verticalMax,size(F,1));
        if max(abs(x))<1, x=x*1e3; y=y*1e3; end
        U0=(2/nF)*sum((F-mean(F,3)).*exp(-1j*2*pi*P.N_P*reshape(0:nF-1,1,1,[])/nF),3);
        for q=1:2, M=R.(SF(q)); C(end+1,:)=[{med,"SBM",Tu,n,"0.38 mm (stored)",EN(q)},st(M.Elastogram_Masked,M.Xaxis_mm,M.Yaxis_mm,e,gt)]; end %#ok<SAGROW>
        for k=1:2
          if k==2, U=movmean(U0,5,2); ix=round(linspace(1,numel(x),100)); U=U(:,ix); xx=linspace(x(ix(1)),x(ix(end)),100); kn="1.3 mm"; else, U=U0; xx=x; kn="0.38 mm (recomputed)"; end
          [Uq,xq,yq]=SBM_InterpolateSquare(U,xx,y,'spline',100); [X,Y]=meshgrid(xq,yq); Uq(hypot(X,Y)<1.5|hypot(X,Y)>max(x))=NaN; ws=warning('off','all');
          O=OCE_PG2D(Uq,xq,yq,1/P.Ts_SBM,1/P.T_excitation,'InputIsPhasor',true,'KernelSize_px',11,'R2Threshold',.7,'SpeedLimits',[.5 40],'MuTVRel',.1,'TVIterations',500,'Verbose',false); warning(ws); E=O.Elastogram_2DPG_TV_Masked;
          C(end+1,:)=[{med,"SBM",Tu,n,kn,EN(2)},st(E,xq,yq,e,gt)]; C(end+1,:)=[{med,"SBM",Tu,n,kn,EN(1)},st(O.Elastogram_2DPG_Masked,xq,yq,e,gt)]; %#ok<SAGROW>
          if k==2, SimMaps(end+1)=struct('Medium',med,'T',Tu,'n',n,'x',xq,'y',yq,'E',E,'gt',gt); end %#ok<SAGROW>
        end
      elseif startsWith(pr,"Multi"), for q=1:2, M=R.(replace(SF(q),"SBM","MB")); C(end+1,:)=[{med,"MB",Tu,R.Metadata.Number_Meridians,"1.3 mm (stored)",EN(q)},st(M.Elastogram_Masked,M.Xaxis_mm,M.Yaxis_mm,e,gt)]; end %#ok<SAGROW>
      else, for q=1:2, M=R.(replace(SF(q),"SBM","BM")); C(end+1,:)=[{med,"raster MB",Tu,50,"1.3 mm (stored)",EN(q)},st(M.Elastogram_Masked,M.Xaxis_mm,M.Yaxis_mm,e,gt)]; end %#ok<SAGROW>
      end
    end
  end
end
C=cell2table(C,'VariableNames',{'Medium','Protocol','T_us','Pattern','Kernel','Estimator','c_bg','c_inc','bg','Ea_bg','Ep_bg','inc','ratio','ratio_true','CNR'});
for v=7:15, C.(v)=round(C.(v),3); end
C=sortrows(C,{'Medium','T_us','Protocol','Pattern','Estimator','Kernel'}); writetable(C,fullfile(Out,'SimSBM_Kernel_0p38_vs_1p3mm.csv')); save(fullfile(Out,'SimMaps_1p3mm.mat'),'SimMaps','C'); D=dispersion(C); writetable(D,fullfile(Out,'SimSBM_DispersionSlopes_0p38_vs_1p3mm.csv')); disp(D); fprintf('OK\n');
function a=st(E,x,y,e,gt)
[X,Y]=meshgrid(x,y); rs=hypot(X,Y); v=isfinite(E)&rs>=1.5&rs<=5; a={gt(1),gt(2)}; bg=v; in=false(size(v));
if ~isempty(e), r=((X-e(1))/e(3)).^2+((Y-e(2))/e(4)).^2; in=isfinite(E)&rs>=1.5&r<=1; bg=v&r>=1.69; end
b=E(bg); s=E(in); m=mean(b); cn=NaN; if ~isempty(s), cn=abs(m-mean(s))/sqrt((var(b)+var(s))/2); end
a=[a,{median(b),100*abs(m-gt(1))/gt(1),100*std(b)/m,median(s),median(s)/median(b),gt(2)/gt(1),cn}];
end
function D=dispersion(C)   % linear fit of the median background speed against frequency (4 frequencies)
D={}; H=C(startsWith(C.Medium,"CYL"),:); [g,M,P,N,E,K]=findgroups(H.Medium,H.Protocol,H.Pattern,H.Estimator,H.Kernel);
for i=1:max(g), q=H(g==i,:); if height(q)<3, continue; end; f=1e3./q.T_us; a=polyfit(f,q.bg,1); b=polyfit(f,q.c_bg,1); D(end+1,:)={M(i),P(i),N(i),E(i),K(i),height(q),round(a(1),4),round(b(1),4),round(100*(a(1)/b(1)-1),2)}; end %#ok<AGROW>
D=cell2table(D,'VariableNames',{'Medium','Protocol','Pattern','Estimator','Kernel','N_freq','slope_mps_per_kHz','slope_true','slope_error_pct'});
end

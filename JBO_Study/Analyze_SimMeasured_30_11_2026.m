%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Estéfano Machado Ferrer
% Date of creation: 17-12-2026
%
% Analyze_SimMeasured_30_11_2026
%
% ROI statistics of the simulations of the 30-11-2026 inclusion datasets
% with the MEASURED speeds and inclusion position (Run_AcqSim_Raster_30_11_2026):
% SetA (as IN06en10: MB 16 mer, SBM 21 B-lines) and SetB (as IE06en10: MB 24 mer,
% SBM 31 B-lines), both media (INC1006M soft, INC0610M stiff), 1000 and 1515 Hz,
% MB and raster MB 50 x 50 (2D maps re-estimated from the stored complex field with
% the experimental estimator; 1D MB maps as stored) and SBM re-estimated on the
% 100 x 100 grid with the 1.3 mm kernel, exactly as the experiment.
% Same ROI rules as the experiment and Recompute_SimSBM_Kernel (thesis frame,
% source at the origin, background 1.5-5 mm outside 1.3x the ellipse).
% Output: Manuscript_JBO_Inputs/Sim_Measured_30-11_Settings.csv and
% Results/.../SimMeasured_Maps.mat (maps for the figures).
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
L=jbo_paths('data'); T=fullfile(L,'Experiments with SS-OCT 1300 nm (Twin OCT)'); addpath(genpath(fullfile(T,'Codes'))); addpath(genpath(fullfile(T,'Codes_SBM_Processing')));
B=[jbo_paths('sim_results') '/SDOCT_Measured_30-11-2026/']; MJ=fullfile(L,'SD-OCT-1310nm','Manuscript_JBO_Inputs');
EN=["PG" "PG-TV"]; Ell=struct('SetA',[3.73 2.00 2.25 1.5],'SetB',[2.40 2.92 2.25 1.5]); C={}; Maps=struct('Set',{},'Medium',{},'Protocol',{},'T',{},'x',{},'y',{},'E',{},'gt',{},'e',{});
for set=["SetA" "SetB"], for med=["INC1006M" "INC0610M"]
  e=Ell.(set);
  for pr=["SBM/**/SBM_SimResults_*.mat" "Multimeridian_MB/**/MB_SimResults_*.mat" "Raster_BM/**/*SimResults*.mat"]
    d=dir(B+set+"/"+med+"/"+pr);
    for i=1:numel(d)
      S=load(fullfile(d(i).folder,d(i).name),'Results'); R=S.Results; Tu=round(R.Parameters.T_excitation*1e6); g=R.GroundTruth;
      gt=[mode(round(g.GT_SpeedMap(g.Bkg_Mask),6)) mode(round(g.GT_SpeedMap(g.Inc_Mask),6))];
      if startsWith(pr,"SBM")
        n=R.Metadata.nBscans; F=R.SampledData.Recovered_Frames; nF=size(F,3); P=R.Parameters; x=linspace(P.horizontalMin,P.horizontalMax,size(F,2)); y=linspace(P.verticalMin,P.verticalMax,size(F,1));
        if max(abs(x))<1, x=x*1e3; y=y*1e3; end
        U0=(2/nF)*sum((F-mean(F,3)).*exp(-1j*2*pi*P.N_P*reshape(0:nF-1,1,1,[])/nF),3);
        U=movmean(U0,5,2); ix=round(linspace(1,numel(x),100)); U=U(:,ix); xx=linspace(x(ix(1)),x(ix(end)),100);
        [Uq,xq,yq]=SBM_InterpolateSquare(U,xx,y,'spline',100); [X,Y]=meshgrid(xq,yq); Uq(hypot(X,Y)<1.5|hypot(X,Y)>max(x))=NaN; ws=warning('off','all');
        O=OCE_PG2D(Uq,xq,yq,1/P.Ts_SBM,1/P.T_excitation,'InputIsPhasor',true,'KernelSize_px',11,'R2Threshold',.7,'SpeedLimits',[.5 40],'MuTVRel',.1,'TVIterations',500,'Verbose',false); warning(ws);
        L2={O.Elastogram_2DPG_Masked,O.Elastogram_2DPG_TV_Masked}; XY={xq,yq}; pn="SBM"; pat=n;
      elseif startsWith(pr,"Multi")
        [L2,XY]=reEst(R.MB_2DPG_TV,R); pn="MB"; pat=R.Metadata.Number_Meridians;
        L1={R.MB_1DPG.Elastogram_Masked,R.MB_1DPG_TV.Elastogram_Masked};
        for q=1:2, C(end+1,:)=[{set,med,pn,Tu,pat,char("1D "+EN(q))},st(L1{q},R.MB_1DPG.Xaxis_mm,R.MB_1DPG.Yaxis_mm,e,gt)]; end %#ok<SAGROW>
      else
        [L2,XY]=reEst(R.BM_2DPG_TV,R); pn="raster MB"; pat=50;
      end
      for q=1:2, C(end+1,:)=[{set,med,pn,Tu,pat,char("2D "+EN(q))},st(L2{q},XY{1},XY{2},e,gt)]; end %#ok<SAGROW>
      Maps(end+1)=struct('Set',set,'Medium',med,'Protocol',pn,'T',Tu,'x',XY{1},'y',XY{2},'E',L2{2},'gt',gt,'e',e); %#ok<SAGROW>
      fprintf('%s %s %s %d us: bg %.2f inc %.2f ratio %.2f (true %.2f) CNR %.2f\n',set,med,pn,Tu,C{end,9},C{end,12},C{end,13},C{end,14},C{end,15});
    end
  end
end, end
C=cell2table(C,'VariableNames',{'Setting','Medium','Protocol','T_us','Pattern','Estimator','c_bg','c_inc','bg','Ea_bg','Ep_bg','inc','ratio','ratio_true','CNR'});
for v=7:15, C.(v)=round(C.(v),3); end; C=sortrows(C,{'Setting','Medium','T_us','Protocol','Estimator'});
writetable(C,fullfile(MJ,'Sim_Measured_30-11_Settings.csv')); save(fullfile(B,'SimMeasured_Maps.mat'),'Maps','C'); disp(C(C.Estimator=="2D PG-TV",:));

function a=st(E,x,y,e,gt)
if isvector(x), [X,Y]=meshgrid(x,y); else, X=x; Y=y; end
rs=hypot(X,Y); v=isfinite(E)&rs>=1.5&rs<=5; r=((X-e(1))/e(3)).^2+((Y-e(2))/e(4)).^2; in=isfinite(E)&rs>=1.5&r<=1; bg=v&r>=1.69;
b=E(bg); s=E(in); m=mean(b); cn=NaN; if numel(s)>3, cn=abs(m-mean(s))/sqrt((var(b)+var(s))/2); end
a={gt(1),gt(2),median(b),100*abs(m-gt(1))/gt(1),100*std(b)/m,median(s),median(s)/median(b),gt(2)/gt(1),cn};
end

function [L2,XY]=reEst(M,R)
% 2D PG / PG-TV of a stored complex field with the experimental estimator (11 px, R2 0.7, mu = 0.1 median k)
x=M.Xaxis_mm; y=M.Yaxis_mm; if ~isvector(x), x=x(1,:); y=y(:,1)'; end; U=M.Complex_Field_Vz;
[ny,nx]=size(U); ox=(nx-numel(x))/2; oy=(ny-numel(y))/2; x=x(1)+((0:nx-1)-ox)*mean(diff(x)); y=y(1)+((0:ny-1)-oy)*mean(diff(y));   % stored axes are the kernel-cropped ones [X,Y]=meshgrid(x,y); U(hypot(X,Y)<1.5)=NaN;
ws=warning('off','all'); O=OCE_PG2D(U,x,y,5e4,1/R.Parameters.T_excitation,'InputIsPhasor',true,'KernelSize_px',11,'R2Threshold',.7,'SpeedLimits',[.5 40],'MuTVRel',.1,'TVIterations',500,'Verbose',false); warning(ws);
L2={O.Elastogram_2DPG_Masked,O.Elastogram_2DPG_TV_Masked}; XY={x,y};
end

function result = compare_aubry_coronal(inputMat, thresholdHU, denseBoneHU, coronalRASmm, archSizeMM, autoAccept)
%COMPARE_AUBRY_CORONAL  Aubry-style skull maps, with temporal-normal review.
% MATLAB R2022b. No k-Wave installation required.
%
%   compare_aubry_coronal
%   compare_aubry_coronal('C:\case\simulation_inputs\1_CT.mat')
%   compare_aubry_coronal('C:\case\simulation_inputs\1_CT.mat',175,1500,-25)
%   compare_aubry_coronal('C:\case\1_CT_simulation_input.mat',[],[],[],[],true)
%
% INPUT: simulation_input with ct_hu, ct_geometry.ijk0_to_RAS_mm,
%        entry_RAS_mm, target_RAS_mm. ROI surface is needed for normals.
% coronalRASmm: fixed RAS Y (mm); defaults to entry_RAS_mm(2).
% thresholdHU: omitted -> review the inner-soft-mean / local-bone-peak
% midpoint. Explicit threshold skips threshold confirmation, but normals
% are still computed for display if ROI information is available.
% denseBoneHU: omitted -> review superior-80-mm bone P99 as before.
% archSizeMM: [half-width depth-below-vertex] for returned arch statistics.
% autoAccept=true: use suggested threshold / P99 without dialogs; the two
% review figures are still drawn with those values and saved as PNG.
%
% DISPLAY: threshold review shows ONLY the central normal on its RIGHT
% panel; the fitted surface start (depth 0) and original entry are
% identified. No thalamus marker, label or target-direction arrow is shown.
% All displayed 3-D points/vectors are
% projected onto RAS X-Z: an oblique ray is NOT a ray lying in this slice.
% The LEFT profile is displayed only from -8 to 40 mm. The nine-profile
% sampling and threshold calculation are unchanged by these display limits.
% A red horizontal dashed line labels the segmentation threshold on the
% LEFT profile, including the initial preview before any dialog response.
% The original depth-0 vertical reference is labelled 'outer skull'.
% Its horizontal text is centred above the top end of that line.
% Normal/entry annotations appear ONLY in the HU-threshold review figure.
% The final three-panel material map has no overlays or marker legends.
% Missing ROI -> only the entry is shown in the threshold review; no
% normal is invented from the target ray.
%
% OUTPUT (model_heatmap_Aubry_only, prefix = input MAT filename):
%   *_aubry_simulation_medium.mat (original resolution, adaptive block writes)
%   *_coronal_full_aubry.png
%   *_full_skull_high_HU_preview.png
%   *_skull_HU.nrrd (original CT IJK/RAS geometry)
%   *_temporal_HU_threshold.png
% Only these five output types are written. No arch PNG, FIG, CSV, mask
% NRRD, separate maps MAT or standalone speed PNG is written.
% Existing files from previous versions are not deleted.
%
% Model (water HU=0, denseBoneHU is the confirmed bone endpoint):
% f=clamp(HU/denseBoneHU,0,1), rho=1000+1100*f, c=1500+1400*f.
% These are assumed material maps, not patient-specific calibration or
% simulated acoustic fields. Non-bone pixels are hidden in the images.
% The 3-D skull mask drops isolated grains (pieces neither touching the
% skull around the thalamus nor inside it); requires Image Processing Toolbox.

if nargin<6 || isempty(autoAccept),autoAccept=false;end
assert(isscalar(autoAccept) && (islogical(autoAccept) || isnumeric(autoAccept)) ...
    && isfinite(autoAccept) && any(autoAccept==[0 1]), ...
    'autoAccept 必须为 true 或 false。');
if nargin<1 || isempty(inputMat)
    [file,folder]=uigetfile('*.mat','选择病例的仿真输入 MAT 文件');
    if isequal(file,0),result=[];return;end
    inputMat=fullfile(folder,file);
end
assert(isfile(inputMat),'输入文件不存在: %s',inputMat);
S=load(inputMat,'simulation_input');
assert(isfield(S,'simulation_input'),'MAT 中缺少 simulation_input。');
d=S.simulation_input;clear S;
needed={'ct_hu','ct_geometry','entry_RAS_mm','target_RAS_mm'};
for q=1:numel(needed)
    assert(isfield(d,needed{q}),'缺少 simulation_input.%s',needed{q});
end
assert(isfield(d.ct_geometry,'ijk0_to_RAS_mm'), ...
    'CT 几何缺少 ijk0_to_RAS_mm。');
A=double(d.ct_geometry.ijk0_to_RAS_mm);
assert(isequal(size(A),[4 4]) && all(isfinite(A(:))) && rcond(A)>1e-12 ...
    && norm(A(4,:)-[0 0 0 1],Inf)<1e-10,'CT 坐标矩阵无效。');
vol=d.ct_hu;
assert(isnumeric(vol) && isreal(vol) && ndims(vol)==3 && all(size(vol)>=2), ...
    'CT 必须是三维实数 HU 数组。');
if isfield(d.ct_geometry,'size_IJK')
    assert(isequal(double(d.ct_geometry.size_IJK(:).'),size(vol)), ...
        'CT 尺寸和几何信息不一致。');
end
entry=double(d.entry_RAS_mm(:));target=double(d.target_RAS_mm(:));
assert(numel(entry)==3 && numel(target)==3 && all(isfinite([entry;target])) ...
    && norm(target-entry)>1e-6,'入射点或靶点 RAS 坐标无效，或两点重合。');
if nargin<4 || isempty(coronalRASmm),coronalRASmm=entry(2);end
assert(isscalar(coronalRASmm) && isfinite(coronalRASmm), ...
    'coronalRASmm 必须是有限的 RAS Y (mm)。');
if nargin<5 || isempty(archSizeMM),archSizeMM=[120 85];end
assert(isnumeric(archSizeMM) && numel(archSizeMM)==2 ...
    && all(isfinite(archSizeMM(:))) && all(archSizeMM(:)>0), ...
    'archSizeMM 必须为两个正数。');
archSizeMM=double(archSizeMM(:).');
[~,caseID]=fileparts(inputMat);

% Sample a true RAS coronal plane, including oblique CT acquisitions.
sz=size(vol);
[I,J,K]=ndgrid([0 sz(1)-1],[0 sz(2)-1],[0 sz(3)-1]);
cornerRAS=A*[I(:).';J(:).';K(:).';ones(1,8)];
xRange=[min(cornerRAS(1,:)) max(cornerRAS(1,:))];
zRange=[min(cornerRAS(3,:)) max(cornerRAS(3,:))];
clear I J K cornerRAS;
sp=sqrt(sum(A(1:3,1:3).^2,1));stepMM=min(.6,max(.35,min(sp)));
x=xRange(1):stepMM:xRange(2);z=zRange(1):stepMM:zRange(2);
[XX,ZZ]=meshgrid(x,z);
P=[XX(:).';coronalRASmm*ones(1,numel(XX));ZZ(:).';ones(1,numel(XX))];
ijk1=A\P;ijk1=ijk1(1:3,:)+1;
sampler=griddedInterpolant(single(vol),'linear','none');
HU=reshape(double(sampler(ijk1(1,:),ijk1(2,:),ijk1(3,:))),size(XX));
clear sampler P ijk1 XX ZZ;
headConnected=connectedHeadOnCoronal(HU,x,z,target);

% Compute normals even when an explicit threshold was supplied.
analysis=emptyTemporalAnalysis();
thresholdFigure=[];highFigure=[];
try
    analysis=estimateTemporalThreshold(d,vol,A,entry,target);
catch ME
    analysis.source=['failed: ' ME.message];
    warning('compare_aubry_coronal:TemporalUnavailable', ...
        '颞窗法线分析不可用：%s。仅在阈值预览标记入射点。',ME.message);
end
if nargin<2 || isempty(thresholdHU)
    defaultHU=200;
    if isfield(d,'preview_threshold_HU') && isscalar(d.preview_threshold_HU) ...
            && isfinite(d.preview_threshold_HU)
        defaultHU=double(d.preview_threshold_HU);
    end
    if isfinite(analysis.suggestedHU),defaultHU=analysis.suggestedHU;end
    if autoAccept
        assert(isfinite(analysis.suggestedHU), ...
            '自动模式：颞窗无法自动估计骨阈值，请手动运行此例。');
    end
    % In auto mode the preview is drawn at the suggested value without dialogs.
    [thresholdHU,thresholdFigure]=confirmHUThreshold(x,z,HU,headConnected, ...
        analysis,defaultHU,caseID,entry,target,coronalRASmm,autoAccept);
    if isempty(thresholdHU),result=[];return;end
    if autoAccept
        thresholdSource='inner_soft_mean_and_local_bone_peak_midpoint_auto';
    else
        thresholdSource='inner_soft_mean_and_local_bone_peak_midpoint_confirmed';
        if ~isfinite(analysis.suggestedHU),thresholdSource='manual_after_profile_check';end
    end
    % Keep the preview for export after both reviews succeed.
    if isgraphics(thresholdFigure),drawnow;end
else
    thresholdSource='explicit_argument';
end
ctGeometry=d.ct_geometry;clear d;
assert(isscalar(thresholdHU) && isfinite(thresholdHU) && thresholdHU>0 ...
    && thresholdHU<3000,'骨阈值必须在 0 到 3000 HU 之间。');
rawSkull=isfinite(HU) & HU>=thresholdHU;
skull=rawSkull & headConnected;
assert(any(skull(:)),'头部连通区域中无骨像素，请更换 RAS Y 或调低阈值。');

% Same 3-D head-connected superior-80-mm P99 endmember selection as before.
wholeBoneMask=wholeSkullBoneCandidates(vol,A,target,thresholdHU);
assert(any(wholeBoneMask(:)),'完整头骨范围内没有骨候选体素。');
% Drop isolated high-HU grains in scalp/soft tissue, as the viewer does for
% the annotation skull: keep the skull around the thalamus, pieces within
% 3 voxels of it, and pieces lying inside it. Threshold is unchanged.
targetSub=(A\[target;1]).';
wholeBoneMask=removeOutsideObjects(wholeBoneMask,targetSub(1:3)+1);
assert(any(wholeBoneMask(:)),'去除小颗粒后没有骨体素。');
[denseRegionMask,denseVertexZ,denseZRange]=crownBoneSelection(wholeBoneMask,A,80);
estimatedBoneHU=sortedPercentile(vol(denseRegionMask),99);
if nargin<3 || isempty(denseBoneHU)
    % In auto mode the 3-D preview is drawn and P99 is accepted without dialogs.
    highMask=denseRegionMask & vol>=estimatedBoneHU;
    [denseBoneHU,highFigure]=askBoneHUOnFullSkull(wholeBoneMask,A,thresholdHU, ...
        highMask,target,estimatedBoneHU,denseZRange,caseID,autoAccept);
    if isempty(denseBoneHU),result=[];return;end
    if autoAccept
        endmemberSource='superior_80mm_p99_auto';
    else
        endmemberSource='entered_or_accepted_superior_80mm_p99';
    end
    clear highMask;
else
    endmemberSource='specified_argument';
end
assert(isscalar(denseBoneHU) && isfinite(denseBoneHU) ...
    && denseBoneHU>thresholdHU+50,'骨端点 HU 必须高于骨分割阈值至少 50 HU。');
fraction=min(1,max(0,double(HU)/double(denseBoneHU)));
rhoA=1000+1100*fraction;cA=1500+1400*fraction;
rhoA(~skull)=NaN;cA(~skull)=NaN;

% Retain the arch statistics in memory without creating a separate figure.
nearMiddle=abs(x-target(1))<=min(25,(x(end)-x(1))/4);
rows=find(any(skull(:,nearMiddle),2));
if isempty(rows),rows=find(any(skull,2));end
vertexZ=z(rows(end));
archRegion=skull & abs(x-target(1))<=archSizeMM(1) ...
    & z(:)>=vertexZ-archSizeMM(2) & z(:)<=vertexZ+8;

[inputFolder,~]=fileparts(inputMat);
outDir=fullfile(inputFolder,'model_heatmap_Aubry_only');
if ~isfolder(outDir),mkdir(outDir);end
fileWhole=fullfile(outDir,[caseID '_coronal_full_aubry.png']);
fig=plotAubry(x,z,HU,skull,rhoA,cA,caseID);
exportgraphics(fig,fileWhole,'Resolution',250);
fileThreshold="";fileHigh="";
if ~isempty(thresholdFigure) && isgraphics(thresholdFigure)
    fileThreshold=string(fullfile(outDir,[caseID '_temporal_HU_threshold.png']));
    exportgraphics(thresholdFigure,char(fileThreshold),'Resolution',250);
end
if ~isempty(highFigure) && isgraphics(highFigure)
    % Remove completed-dialog controls before exporting the preview image.
    delete(findall(highFigure,'Type','uicontrol'));
    highAxes=getappdata(highFigure,'SkullPreviewAxes');
    set(highAxes,'Position',[.08 .14 .84 .76]);
    fileHigh=string(fullfile(outDir,[caseID '_full_skull_high_HU_preview.png']));
    drawnow;
    exportgraphics(highAxes,char(fileHigh),'Resolution',250);
end
fileHU=fullfile(outDir,[caseID '_skull_HU.nrrd']);
writeSkullNRRD(fileHU,vol,wholeBoneMask,A,true);
fileMedium=fullfile(outDir,[caseID '_aubry_simulation_medium.mat']);
writeAubrySimulationMedium(fileMedium,inputMat,vol,wholeBoneMask,ctGeometry,A, ...
    entry,target,thresholdHU,denseBoneHU);

result=struct('InputMAT',string(inputMat),'FullCoronalPNG',string(fileWhole), ...
    'CoronalRAS_Y_mm',coronalRASmm,'ThresholdHU',thresholdHU, ...
    'ThresholdSuggested_HU',analysis.suggestedHU,'ThresholdValidNormals',analysis.validNormals, ...
    'ThresholdSource',string(thresholdSource),'ThresholdIncidence_deg',analysis.angleDeg, ...
    'ThresholdSurfaceFitRms_mm',analysis.fitRmsMM, ...
    'InnerSoftTissueMeanHU',analysis.innerSoftMeanHU,'ThresholdBonePeakHU',analysis.bonePeakHU, ...
    'ThresholdBonePeakDepth_mm',analysis.bonePeakDepthMM, ...
    'DenseBoneEndmemberHU',denseBoneHU,'EndmemberSource',string(endmemberSource), ...
    'BonePixelCount',nnz(skull),'RemovedDetachedBonePixels',nnz(rawSkull & ~headConnected), ...
    'ArchBonePixelCount',nnz(archRegion),'ArchHalfWidth_mm',archSizeMM(1), ...
    'ArchDepthBelowVertex_mm',archSizeMM(2),'WholeSkullP99_HU',estimatedBoneHU, ...
    'DenseBoneSelectionDepth_mm',80,'DenseBoneVertexRAS_Z_mm',denseVertexZ, ...
    'DenseBoneSelectionMinRAS_Z_mm',denseZRange(1), ...
    'DenseBoneSelectionMaxRAS_Z_mm',denseZRange(2), ...
    'DenseBoneSelectionVoxelCount',nnz(denseRegionMask), ...
    'WholeSkullBoneVoxelCount',nnz(wholeBoneMask), ...
    'MeanAubryDensity_kg_m3',mean(rhoA(archRegion)), ...
    'MeanAubrySoundSpeed_m_s',mean(cA(archRegion)), ...
    'AubryClampedHighFraction',mean(HU(archRegion)>=denseBoneHU));
% Preserve geometry and statistics in the returned result without extra files.
result.NormalStartRAS_mm=analysis.normalStartRAS_mm;
result.NormalDirectionInRAS=analysis.normalDirectionInRAS;
result.NormalDisplayDepthRangeMM=analysis.normalDepthRangeMM;
result.NormalAnalysisSource=string(analysis.source);
result.EntryRAS_mm=entry.';result.ThalamusRAS_mm=target.';
fprintf('冠状切面 RAS Y = %.2f mm；骨阈值 %.1f HU；骨端点 %.1f HU。\n', ...
    coronalRASmm,thresholdHU,denseBoneHU);
fprintf('法线及点位为 RAS X-Z 投影。\n');
result.ThresholdReviewPNG=fileThreshold;
result.FullSkullHighHUPreviewPNG=fileHigh;
result.SkullHUNRRD=string(fileHU);
result.SimulationMediumMAT=string(fileMedium);
fprintf('已保存全冠状面 PNG、颅骨 HU NRRD 和三维仿真 MAT。\n');
fprintf('两个交互确认预览在实际生成时各保存一张 PNG。\n');
fprintf('输出目录：%s\n',outDir);
end

function a=emptyTemporalAnalysis()
a=struct('suggestedHU',NaN,'validNormals',0,'normalSummary',table(), ...
    'profileHU',[],'profileDistanceMM',[],'innerSoftMeanHU',NaN, ...
    'innerSoftMeanDepthRangeMM',[12 17],'bonePeakHU',NaN, ...
    'bonePeakDepthMM',NaN,'bonePeakSearchRangeMM',[-1 10], ...
    'angleDeg',NaN,'fitRmsMM',NaN,'source','not_computed', ...
    'normalStartRAS_mm',zeros(0,3),'normalDirectionInRAS',zeros(0,3), ...
    'normalDepthRangeMM',zeros(0,2));
end

function analysis=estimateTemporalThreshold(d,V,A,entry,target)
assert(isfield(d,'roi') && isfield(d.roi,'vertices_RAS_mm') ...
    && isfield(d.roi,'selectedFaces'),'输入 MAT 缺少先前选取的颞窗三维表面片。');
axisIn=(target-entry)/norm(target-entry);
[e1,e2]=temporalBasis(axisIn);
surface=temporalSurface(d.roi,entry,axisIn,e1,e2);
normalIn=-surface.normalOut;
angleDeg=acosd(max(-1,min(1,dot(axisIn,normalIn))));
r=3;offsets=[0 0;r 0;-r 0;0 r;0 -r;r r;r -r;-r r;-r -r];
n=size(offsets,1);starts=zeros(n,3);directions=zeros(n,3);
depthRanges=nan(n,2);profileEndMM=20;ctLastIJK=double(size(V)).'-1;
for j=1:n
    base=temporalSurfacePoint(surface,entry,e1,e2,axisIn,offsets(j,1),offsets(j,2));
    inward=temporalNormalAt(surface,axisIn,e1,e2,offsets(j,1),offsets(j,2));
    starts(j,:)=base.';directions(j,:)=inward.';
    [tEnter,tExit]=rayCTInterval(A,base,inward,ctLastIJK);
    if isfinite(tExit) && tExit>0
        profileEndMM=max(profileEndMM,tExit);
        depthRanges(j,:)=[max(-8,tEnter),tExit];
    end
end
t=(-8:.25:profileEndMM).';profiles=nan(numel(t),n);
so=nan(n,1);si=so;peak=so;outerMid=so;innerMid=so;valid=false(n,1);
F=griddedInterpolant(single(V),'linear','none');
for j=1:n
    points=starts(j,:).'+directions(j,:).'*t.';
    ijk=A\[points;ones(1,size(points,2))];
    profiles(:,j)=double(F(ijk(1,:)+1,ijk(2,:)+1,ijk(3,:)+1)).';
    [so(j),si(j),peak(j),outerMid(j),innerMid(j),valid(j)]= ...
        temporalMidpoints(t,profiles(:,j));
end
innerSoftMeanHU=NaN;
if any(valid)
    innerSamples=profiles(t>=12 & t<=17,valid);
    innerSoftMeanHU=mean(innerSamples(:),'omitnan');
end
% Preserve the original threshold formula and median over all nine profiles.
profileMedianHU=median(profiles,2,'omitnan');
boneIndices=find(t>=-1 & t<=10 & isfinite(profileMedianHU));
bonePeakHU=NaN;bonePeakDepthMM=NaN;suggested=NaN;
if ~isempty(boneIndices)
    [bonePeakHU,k]=max(profileMedianHU(boneIndices));
    bonePeakDepthMM=t(boneIndices(k));
end
if valid(1) && nnz(valid)>=3 && isfinite(innerSoftMeanHU) ...
        && isfinite(bonePeakHU) && bonePeakHU>innerSoftMeanHU
    suggested=(innerSoftMeanHU+bonePeakHU)/2;
end
analysis=emptyTemporalAnalysis();
analysis.suggestedHU=suggested;analysis.validNormals=nnz(valid);
analysis.normalSummary=table((1:n).',offsets(:,1),offsets(:,2),valid, ...
    so,si,peak,outerMid,innerMid,'VariableNames',{'Ray','OffsetU_mm','OffsetV_mm', ...
    'Valid','OuterSoft_HU','InnerSoft_HU','BonePeak_HU','OuterMidpoint_HU','InnerMidpoint_HU'});
analysis.profileHU=profiles;analysis.profileDistanceMM=t;
analysis.innerSoftMeanHU=innerSoftMeanHU;analysis.bonePeakHU=bonePeakHU;
analysis.bonePeakDepthMM=bonePeakDepthMM;analysis.angleDeg=angleDeg;
analysis.fitRmsMM=surface.rmsMM;
analysis.source='inner_soft_mean_and_median_profile_local_bone_peak_midpoint';
analysis.normalStartRAS_mm=starts;analysis.normalDirectionInRAS=directions;
analysis.normalDepthRangeMM=depthRanges;
end

function [tEnter,tExit]=rayCTInterval(A,base,direction,lastIJK)
% Slab intersection with the ORIGINAL voxel-centre bounding box in IJK.
p=A\[base;1];p=p(1:3);v=A(1:3,1:3)\direction;
tEnter=-Inf;tExit=Inf;
for q=1:3
    if abs(v(q))<1e-12
        if p(q)<0 || p(q)>lastIJK(q),tEnter=NaN;tExit=NaN;return;end
    else
        bounds=sort([(-p(q))/v(q),(lastIJK(q)-p(q))/v(q)]);
        tEnter=max(tEnter,bounds(1));tExit=min(tExit,bounds(2));
    end
end
if tEnter>tExit,tEnter=NaN;tExit=NaN;end
end

function [u,v]=temporalBasis(n)
[~,id]=min(abs(n));r=zeros(3,1);r(id)=1;
u=cross(r,n);u=u/norm(u);v=cross(n,u);v=v/norm(v);
end

function surface=temporalSurface(roi,entry,axisIn,e1,e2)
vertices=double(roi.vertices_RAS_mm);faces=double(roi.selectedFaces);
assert(size(vertices,2)==3 && size(faces,2)==3 && ~isempty(faces) ...
    && all(isfinite(vertices(:))) && all(isfinite(faces(:))) ...
    && all(faces(:)==fix(faces(:))) && all(faces(:)>=1) ...
    && all(faces(:)<=size(vertices,1)),'颞窗三维表面片无效。');
P=vertices(unique(faces(:)),:)-entry.';
u=P*e1;v=P*e2;depth=-P*axisIn;
use=hypot(u,v)<=7 & abs(depth)<=5;
assert(nnz(use)>=30,'颞窗表面点过少。');
u=u(use);v=v(use);depth=depth(use);
[~,~,group]=unique([round(u/.7),round(v/.7)],'rows');
dmax=accumarray(group,depth,[],@max);uc=accumarray(group,u,[],@mean);
vc=accumarray(group,v,[],@mean);use=isfinite(dmax) & abs(dmax)<=5;
uc=uc(use);vc=vc(use);dmax=dmax(use);
X=[uc.^2,uc.*vc,vc.^2,uc,vc,ones(size(uc))];
assert(size(X,1)>=25 && rank(X)==6,'不能拟合颞窗局部曲面。');
beta=X\dmax;
for j=1:4
    residual=dmax-X*beta;
    scale=max(.2,1.4826*median(abs(residual-median(residual))));
    weight=1./max(1,abs(residual)/(2*scale));
    beta=(X.*sqrt(weight))\(dmax.*sqrt(weight));
end
rmsMM=sqrt(mean((dmax-X*beta).^2));
assert(rmsMM<2 && abs(beta(6))<3, ...
    '颞窗表面拟合不可靠 (RMS %.2f mm, 中心偏移 %.2f mm)。',rmsMM,beta(6));
out=-axisIn-beta(4)*e1-beta(5)*e2;
surface=struct('beta',beta,'normalOut',out/norm(out),'rmsMM',rmsMM);
end

function p=temporalSurfacePoint(s,entry,e1,e2,axisIn,u,v)
b=s.beta;depth=b(1)*u^2+b(2)*u*v+b(3)*v^2+b(4)*u+b(5)*v+b(6);
p=entry+e1*u+e2*v-axisIn*depth;
end

function inward=temporalNormalAt(s,axisIn,e1,e2,u,v)
b=s.beta;du=2*b(1)*u+b(2)*v+b(4);dv=b(2)*u+2*b(3)*v+b(5);
outward=-axisIn-e1*du-e2*dv;inward=-outward/norm(outward);
end

function [so,si,peak,to,ti,valid]=temporalMidpoints(t,h)
so=NaN;si=NaN;peak=NaN;to=NaN;ti=NaN;valid=false;
outer=h(t>=-2.5 & t<=-.75);inner=h(t>=12 & t<=17);bone=h(t>=-1 & t<=10);
if any(~isfinite([outer;inner;bone])),return;end
so=median(outer);si=median(inner);bone=sort(bone,'descend');
peak=median(bone(1:min(3,numel(bone))));
if so< -200 || si< -200 || so>250 || si>250 || peak-max(so,si)<100,return;end
to=(so+peak)/2;ti=(si+peak)/2;valid=true;
end

function [chosen,fig]=confirmHUThreshold(x,z,HU,headConnected,a,defaultHU,name,entry,target,planeY,autoAccept)
fig=figure('Color','w','Name',[name ' | Temporal HU threshold preview'], ...
    'Position',[60 80 1600 760]);
tl=tiledlayout(fig,1,2,'Padding','loose','TileSpacing','loose');
ax1=nexttile(tl);hold(ax1,'on');
if ~isempty(a.profileHU)
    curve=median(a.profileHU,2,'omitnan');curve(curve< -1000)=NaN;
    displaySamples=a.profileDistanceMM>=-8 & a.profileDistanceMM<=40;
    plot(ax1,a.profileDistanceMM(displaySamples),curve(displaySamples),'b-','LineWidth',2);
end
xlim(ax1,[-8 40]);
grid(ax1,'on');limits=ylim(ax1);ylim(ax1,[-1000,max(-999,limits(2))]);
xlabel(ax1,'Depth along inward normal (mm)');ylabel(ax1,'CT (HU)');
if isfinite(a.innerSoftMeanHU)
    yline(ax1,a.innerSoftMeanHU,'--',sprintf('Inner soft mean: %.1f HU',a.innerSoftMeanHU), ...
        'Color',[0 .50 .25],'LineWidth',1.5,'LabelHorizontalAlignment','left', ...
        'LabelVerticalAlignment','bottom','Interpreter','none');
end
title(ax1,sprintf('Median of 9 profiles | Valid %d/9 | Suggested %.1f HU', ...
    a.validNormals,a.suggestedHU),'Interpreter','none');
% Show the current segmentation threshold from the very first preview.
thresholdLine=yline(ax1,defaultHU,'--', ...
    sprintf('Segmentation threshold: %.1f HU',defaultHU), ...
    'Color',[.90 .10 .10],'LineWidth',1.8,'LabelHorizontalAlignment','right', ...
    'LabelVerticalAlignment','top','Interpreter','none');
limits=ylim(ax1);
ylim(ax1,[-1000,max([limits(2),defaultHU+30,a.innerSoftMeanHU+30],[],'omitnan')]);
outerSkullLabel=updateOuterSkullLabel(ax1,a,defaultHU,gobjects(0));
ax2=nexttile(tl);chosen=[];
% Render the first candidate BEFORE opening the input dialog.
renderCandidate(ax2,x,z,HU,headConnected,defaultHU,a,entry,target,planeY);
drawnow;
if autoAccept,chosen=defaultHU;return;end
while isgraphics(fig)
    answer=inputdlg({'骨阈值 HU =（内侧软组织平均 + 入射侧骨峰）/2；可修改'}, ...
        '预览与确认骨阈值',1,{sprintf('%.1f',defaultHU)});
    if isempty(answer)
        if isgraphics(fig),close(fig);end
        fig=[];return;
    end
    if ~isgraphics(fig),fig=[];return;end
    value=str2double(answer{1});
    if ~isscalar(value) || ~isfinite(value) || value<=0 || value>=3000
        warndlg('请输入 0～3000 之间的 HU 数值。','阈值无效');continue;
    end
    mask=isfinite(HU) & HU>=value & headConnected;
    if ~any(mask(:))
        warndlg('此冠状切面没有达到该阈值的像素，请调低阈值。','阈值无效');continue;
    end
    renderCandidate(ax2,x,z,HU,headConnected,value,a,entry,target,planeY);
    thresholdLine.Value=value;
    thresholdLine.Label=sprintf('Segmentation threshold: %.1f HU',value);
    outerSkullLabel=updateOuterSkullLabel(ax1,a,value,outerSkullLabel);
    drawnow;
    decision=questdlg('检查右侧骨壳、中心法线与起始点，确认分割阈值。', ...
        '确认骨阈值','确认并生成','重新选择','取消','重新选择');
    if strcmp(decision,'确认并生成')
        if ~isgraphics(fig),fig=[];return;end
        chosen=value;break;
    elseif isempty(decision) || strcmp(decision,'取消')
        if isgraphics(fig),close(fig);end
        fig=[];return;
    end
    defaultHU=value;
end
end

function graphicsHandles=updateOuterSkullLabel(ax,a,threshold,previousHandle)
% The reference remains at depth 0, as in the original preview. Keep the
% label centred over its top end. Stop the dotted line below the text.
delete(previousHandle(isgraphics(previousHandle)));
levels=[0;threshold;a.innerSoftMeanHU];
if ~isempty(a.profileHU)
    t=a.profileDistanceMM(:);h=median(a.profileHU,2,'omitnan');
    use=t>=-8 & t<=40 & isfinite(h) & h>=-1000;
    levels=[levels;h(use)];
end
levels=levels(isfinite(levels));dataTop=max(levels);
span=max(200,dataTop+1000);
upperHU=dataTop+.12*span;
ylim(ax,[-1000,upperHU]);
lineTopHU=-1000+.91*(upperHU+1000);
hLine=plot(ax,[0 0],[-1000 lineTopHU],':','Color',[.2 .2 .2], ...
    'HandleVisibility','off');
xl=xlim(ax);labelX=(0-xl(1))/diff(xl);
hText=text(ax,labelX,.97,'outer skull','Units','normalized', ...
    'HorizontalAlignment','center','VerticalAlignment','top','Rotation',0, ...
    'FontSize',10,'Color',[.2 .2 .2],'Interpreter','none', ...
    'Clipping','on','HandleVisibility','off');
graphicsHandles=[hLine hText];
end

function renderCandidate(ax,x,z,HU,head,threshold,a,entry,target,planeY)
legend(ax,'off');cla(ax);set(ax,'Color','w');
mask=isfinite(HU) & HU>=threshold & head;
h=imagesc(ax,x,z,HU);h.AlphaData=double(mask);
set(ax,'YDir','normal');axis(ax,'image');xlim(ax,[x(1) x(end)]);ylim(ax,[z(1) z(end)]);
colormap(ax,gray(256));
if any(mask(:)),hi=sortedPercentile(HU(mask),99.5);else,hi=threshold+100;end
clim(ax,[threshold,max(threshold+100,hi)]);
xlabel(ax,'RAS X (mm)');ylabel(ax,'RAS Z (mm)');
title(ax,{sprintf('Bone candidates: HU >= %.1f | %d pixels',threshold,nnz(mask)), ...
    sprintf('RAS Y %.1f mm | 3-D geometry projected onto X-Z',planeY)},'Interpreter','none');
drawTemporalOverlay(ax,a,entry);
end

function lg=drawTemporalOverlay(ax,a,entry)
% Never normalize the X-Z projection: that would change 3-D ray lengths.
% Only the central normal is displayed; the other eight still contribute
% to the median HU profile and threshold calculation.
hold(ax,'on');oldXL=xlim(ax);oldZL=ylim(ax);
handles=gobjects(0);labels={};
if ~isempty(a.normalStartRAS_mm)
    tr=a.normalDepthRangeMM(1,:);base=a.normalStartRAS_mm(1,:);
    direction=a.normalDirectionInRAS(1,:);
    if all(isfinite(tr)) && tr(2)>tr(1)
        p=base+tr(:)*direction;
        h=plot(ax,p(:,1),p(:,3),'-','Color',[0 .28 .85],'LineWidth',1.8);
        handles(end+1)=h;labels{end+1}='Central inward normal (X-Z projection)';
        arrowMM=min(22,max(0,tr(2)));
        if arrowMM>0 && norm(direction([1 3]))>1e-8
            quiver(ax,base(1),base(3),arrowMM*direction(1),arrowMM*direction(3),0, ...
                'Color',[0 .28 .85],'LineWidth',1.8,'MaxHeadSize',.7,'HandleVisibility','off');
        end
    end
    h=plot(ax,base(1),base(3),'s','MarkerSize',9,'MarkerFaceColor',[1 .8 .12], ...
        'MarkerEdgeColor',[.35 .2 0],'LineWidth',1.2);
    handles(end+1)=h;labels{end+1}='Normal start: fitted surface, depth 0 mm';
end
h=plot(ax,entry(1),entry(3),'o','MarkerSize',12,'MarkerFaceColor','none', ...
    'MarkerEdgeColor',[0 .5 .25],'LineWidth',2);
handles(end+1)=h;labels{end+1}='Original entry';
if isempty(a.normalStartRAS_mm)
    text(ax,.02,.98,'Temporal normals unavailable (ROI/fit).', ...
        'Units','normalized','VerticalAlignment','top','Color',[.6 .15 .05], ...
        'FontSize',9,'Interpreter','none');
end
xlim(ax,oldXL);ylim(ax,oldZL);
lg=legend(ax,handles,labels,'Location','southoutside','Interpreter','none', ...
    'FontSize',8,'Box','off');lg.AutoUpdate='off';
hold(ax,'off');
end

function fig=plotAubry(x,z,HU,mask,rho,c,caseID,xLimits,zLimits)
if nargin<8,xLimits=[x(1) x(end)];end
if nargin<9,zLimits=[z(1) z(end)];end
fig=figure('Color','w','Name',[caseID ' | Full coronal Aubry'], ...
    'Position',[40 60 2000 830]);
t=tiledlayout(fig,1,3,'TileSpacing','loose','Padding','loose');
scale=[min(HU(mask)),max(HU(mask))];
if scale(1)==scale(2),scale=scale+[-1 1];end
ax=nexttile(t);
showMap(ax,x,z,HU,mask,'CT attenuation','HU',scale,gray(256));
ax=nexttile(t);showMap(ax,x,z,rho,mask,'Skull density','Density (kg/m^3)',[1000 2100],turbo(256));
ax=nexttile(t);showMap(ax,x,z,c,mask,'Skull sound speed','Speed (m/s)',[1500 2900],turbo(256));
axesList=findall(fig,'Type','axes');
for j=1:numel(axesList)
    xlim(axesList(j),xLimits);ylim(axesList(j),zLimits);
end
drawnow;
end

function showMap(ax,x,z,v,mask,label,unit,scale,map)
set(ax,'Color','w');h=imagesc(ax,x,z,v);h.AlphaData=double(mask);
set(ax,'YDir','normal');axis(ax,'image');xlim(ax,[x(1) x(end)]);ylim(ax,[z(1) z(end)]);
colormap(ax,map);clim(ax,scale);cb=colorbar(ax);cb.Label.String=unit;
xlabel(ax,'RAS X (mm)');ylabel(ax,'RAS Z (mm)');title(ax,label,'Interpreter','none');
end

function head=connectedHeadOnCoronal(HU,x,z,target)
candidate=isfinite(HU) & HU> -300;
[~,seedCol]=min(abs(x-target(1)));[~,seedRow]=min(abs(z-target(3)));
if ~candidate(seedRow,seedCol)
    local=candidate & abs(x-target(1))<=25 & abs(z(:)-target(3))<=25;
    [rr,cc]=find(local);
    assert(~isempty(rr),'丘脑附近没有连通的头部组织，无法排除外部高 HU 物体。');
    xx=x(cc);zz=z(rr);
    [~,best]=min((xx(:)-target(1)).^2+(zz(:)-target(3)).^2);
    seedRow=rr(best);seedCol=cc(best);
end
head=connectedSeedRegion2D(candidate,seedRow,seedCol);
end

function boneMask=wholeSkullBoneCandidates(vol,A,target,thresholdHU)
ijkTarget=A\[target(:);1];[nrow,ncol,npage]=size(vol);
seedRow=max(1,min(nrow,round(ijkTarget(1))+1));
seedCol=max(1,min(ncol,round(ijkTarget(2))+1));
searchRadius=min(100,ceil(min(nrow,ncol)/4));boneMask=false(size(vol));
for page=1:npage
    slice=double(vol(:,:,page));tissue=isfinite(slice) & slice> -300;
    if ~tissue(seedRow,seedCol)
        rRange=max(1,seedRow-searchRadius):min(nrow,seedRow+searchRadius);
        cRange=max(1,seedCol-searchRadius):min(ncol,seedCol+searchRadius);
        [rLocal,cLocal]=find(tissue(rRange,cRange));
        if isempty(rLocal),continue;end
        rr=rRange(rLocal);cc=cRange(cLocal);
        [~,whichSeed]=min((rr(:)-seedRow).^2+(cc(:)-seedCol).^2);
        r=rr(whichSeed);c=cc(whichSeed);
    else
        r=seedRow;c=seedCol;
    end
    connected=connectedSeedRegion2D(tissue,r,c);
    if nnz(connected)<100,continue;end
    boneMask(:,:,page)=connected & slice>=thresholdHU;
end
end

function mask=removeOutsideObjects(mask,center)
% Same rule as view_ct_temporal_region.m. The skull is the object that
% surrounds the thalamus (center, CT subscripts) in the most directions.
% Other pieces are kept only if they touch it or lie inside it.
assert(exist('bwconncomp','file')==2, ...
    '去除小颗粒需要 Image Processing Toolbox（bwconncomp）。');
before=nnz(mask);
cc=bwconncomp(mask,26);
n=cellfun(@numel,cc.PixelIdxList);
[~,order]=sort(n,'descend');order=order(1:min(10,end));
% 200 evenly spread rays from the thalamus, stepping one voxel at a time.
t=((0:199).'+.5)/200;phi=acos(1-2*t);theta=pi*(1+sqrt(5))*(0:199).';
dirs=[cos(theta).*sin(phi),sin(theta).*sin(phi),cos(phi)];
sz=size(mask);
P=round(center(:).'+dirs.*reshape(0:max(sz),1,1,[]));  % ray x IJK x step
idx=squeeze(P(:,1,:)+(P(:,2,:)-1)*sz(1)+(P(:,3,:)-1)*sz(1)*sz(2));
idx(squeeze(any(P<1 | P>sz,2)))=0;
cover=zeros(size(order));
for c=1:numel(order)
    hit=reshape(ismember(idx(:),cc.PixelIdxList{order(c)}),size(idx));
    cover(c)=mean(any(hit,2));
end
[best,c]=max(cover);k=order(c);
fprintf('Skull object surrounds the thalamus in %.0f%% of directions (%d voxels).\n',100*best,n(k));
skull=false(sz);skull(cc.PixelIdxList{k})=true;
near=imdilate(skull,strel('sphere',3));
mask=skull;
for c=1:cc.NumObjects
    if c==k,continue;end
    list=cc.PixelIdxList{c};
    keep=any(near(list));
    if ~keep
        s=list(round(linspace(1,numel(list),min(20,numel(list)))));
        [i,j,l]=ind2sub(sz,s);
        keep=mean(insideSkull(skull,center,[i j l]))>=0.5;
    end
    if keep,mask(list)=true;end
end
fprintf('Removed %d isolated voxels outside the skull.\n',before-nnz(mask));
end

function inside=insideSkull(skull,center,pts)
% True where skull bone lies farther out on the line from center through each point.
sz=size(skull);u=pts-center(:).';r=sqrt(sum(u.^2,2));u=u./max(r,eps);
P=round(pts+u.*reshape(1:max(sz),1,1,[]));  % point x IJK x step
N=size(pts,1);
ok=reshape(all(P>=1 & P<=sz,2),N,[]);
idx=reshape(P(:,1,:)+(P(:,2,:)-1)*sz(1)+(P(:,3,:)-1)*sz(1)*sz(2),N,[]);
hit=false(size(idx));hit(ok)=skull(idx(ok));
inside=any(hit,2) | r<1;
end

function connected=connectedSeedRegion2D(candidate,seedRow,seedCol)
if exist('bwselect','file')==2
    connected=bwselect(candidate,seedCol,seedRow,4);return;
end
[nrow,ncol]=size(candidate);connected=false(nrow,ncol);
queue=zeros(nnz(candidate),1,'uint32');first=1;last=1;
seed=sub2ind(size(candidate),seedRow,seedCol);queue(1)=uint32(seed);connected(seed)=true;
while first<=last
    idx=double(queue(first));first=first+1;
    row=mod(idx-1,nrow)+1;col=floor((idx-1)/nrow)+1;
    if row>1 && candidate(idx-1) && ~connected(idx-1)
        last=last+1;queue(last)=uint32(idx-1);connected(idx-1)=true;
    end
    if row<nrow && candidate(idx+1) && ~connected(idx+1)
        last=last+1;queue(last)=uint32(idx+1);connected(idx+1)=true;
    end
    if col>1 && candidate(idx-nrow) && ~connected(idx-nrow)
        last=last+1;queue(last)=uint32(idx-nrow);connected(idx-nrow)=true;
    end
    if col<ncol && candidate(idx+nrow) && ~connected(idx+nrow)
        last=last+1;queue(last)=uint32(idx+nrow);connected(idx+nrow)=true;
    end
end
end

function [selected,vertexZ,zRange]=crownBoneSelection(boneMask,A,depthMM)
[nI,nJ,nK]=size(boneMask);
zIJ=A(3,1)*(0:nI-1).'+A(3,2)*(0:nJ-1)+A(3,4);vertexZ=-Inf;
for k=1:nK
    page=boneMask(:,:,k);if ~any(page(:)),continue;end
    zPage=zIJ+A(3,3)*(k-1);vertexZ=max(vertexZ,max(zPage(page)));
end
assert(isfinite(vertexZ),'无法确定三维颅骨最高点。');
zRange=[vertexZ-depthMM,vertexZ];selected=false(size(boneMask));
for k=1:nK
    zPage=zIJ+A(3,3)*(k-1);
    selected(:,:,k)=boneMask(:,:,k) & zPage>=zRange(1) & zPage<=zRange(2);
end
end

function [selectedHU,fig]=askBoneHUOnFullSkull(boneMask,A,thresholdHU,highMask,target,p99HU,zRange,caseID,autoAccept)
selectedHU=[];
fig=figure('Name','Whole-skull high HU review','Color','w','Position',[90 70 1240 820]);
ax=axes('Parent',fig,'Position',[.05 .12 .70 .82]);
setappdata(fig,'SkullPreviewAxes',ax);stride=[2 2 1];
sampled=single(boneMask(1:stride(1):end,1:stride(2):end,1:stride(3):end));
mesh=isosurface(sampled,.5);
if isempty(mesh.vertices),close(fig);error('三维颅骨预览没有找到骨表面。');end
ijk0=[(mesh.vertices(:,2)-1)*stride(1),(mesh.vertices(:,1)-1)*stride(2), ...
    (mesh.vertices(:,3)-1)*stride(3)];
mesh.vertices=(A(1:3,1:3)*ijk0.'+A(1:3,4)).';
hSkull=patch(ax,mesh,'FaceColor',[.57 .66 .73],'FaceAlpha',.17,'EdgeColor','none');hold(ax,'on');
[row,col,page]=ind2sub(size(highMask),find(highMask));
if numel(row)>2500
    chosen=unique(round(linspace(1,numel(row),2500)));
    row=row(chosen);col=col(chosen);page=page(chosen);
end
rawIJK0=[double(row(:))-1,double(col(:))-1,double(page(:))-1];
rawRAS=(A(1:3,1:3)*rawIJK0.'+A(1:3,4)).';
projected=projectBonePoints3D(boneMask,A,target,rawRAS);
restore=projected(:,3)<zRange(1) | projected(:,3)>zRange(2);
projected(restore,:)=rawRAS(restore,:);
hHigh=plot3(ax,projected(:,1),projected(:,2),projected(:,3),'.','Color',[.90 .07 .08],'MarkerSize',14);
axis(ax,'equal');axis(ax,'vis3d');grid(ax,'on');
xlabel(ax,'RAS X (mm)');ylabel(ax,'RAS Y (mm)');zlabel(ax,'RAS Z (mm)');
title(ax,[caseID ' | Dense-bone selection: top to 80 mm below'],'Interpreter','none');
legend(ax,[hSkull hHigh],{sprintf('Skull (threshold %.0f HU)',thresholdHU), ...
    sprintf('HU >= P99 (%.0f HU), %d voxels',p99HU,nnz(highMask))}, ...
    'Location','southoutside','Interpreter','none');
view(ax,[-35 20]);
if autoAccept,drawnow;selectedHU=p99HU;return;end
rotate3d(fig,'on');drawnow;
uicontrol(fig,'Style','text','Units','normalized','Position',[.77 .72 .22 .18], ...
    'BackgroundColor','w','HorizontalAlignment','left','FontSize',11, ...
    'String',sprintf(['默认值：颅顶向下 80 mm 内骨候选的 P99。\n' ...
    'RAS Z：%.1f 至 %.1f mm。\n请旋转检查红点位置。\n确认后保存 PNG。'],zRange(1),zRange(2)));
uicontrol(fig,'Style','text','Units','normalized','Position',[.77 .60 .22 .06], ...
    'BackgroundColor','w','HorizontalAlignment','left','FontSize',11,'String','Aubry 骨端点 HU（可修改）');
editBox=uicontrol(fig,'Style','edit','Units','normalized','Position',[.77 .54 .19 .06], ...
    'FontSize',12,'String',sprintf('%.0f',p99HU));
uicontrol(fig,'Style','pushbutton','Units','normalized','Position',[.77 .43 .19 .07], ...
    'FontSize',11,'String','确认并生成热力图', ...
    'Callback',@(~,~)confirmBoneHU(fig,editBox,thresholdHU));
uicontrol(fig,'Style','pushbutton','Units','normalized','Position',[.77 .34 .19 .06], ...
    'FontSize',10,'String','取消','Callback',@(~,~)close(fig));
uiwait(fig);
if isgraphics(fig)
    if isappdata(fig,'ConfirmedBoneHU'),selectedHU=getappdata(fig,'ConfirmedBoneHU');
    else,close(fig);end
end
end

function confirmBoneHU(fig,editBox,thresholdHU)
v=str2double(get(editBox,'String'));
if ~isscalar(v) || ~isfinite(v) || v<=thresholdHU+50
    errordlg(sprintf('骨端点必须高于分割阈值 %.0f HU 至少 50 HU。',thresholdHU),'请输入有效 HU');return;
end
setappdata(fig,'ConfirmedBoneHU',v);uiresume(fig);
end

function projectedRAS=projectBonePoints3D(boneMask,A,target,rawRAS)
direction=rawRAS-target(:).';lengthMM=sqrt(sum(direction.^2,2));
lengthMM(lengthMM<eps)=1;direction=direction./lengthMM;probe=0:.5:20;
qX=rawRAS(:,1)+direction(:,1)*probe;qY=rawRAS(:,2)+direction(:,2)*probe;
qZ=rawRAS(:,3)+direction(:,3)*probe;
ijk=A\[qX(:).';qY(:).';qZ(:).';ones(1,numel(qX))];
sample=griddedInterpolant(single(boneMask),'nearest','none');
inside=reshape(sample(ijk(1,:)+1,ijk(2,:)+1,ijk(3,:)+1),size(qX))>=.5;
lastBone=max(inside.*(1:numel(probe)),[],2);lastBone=max(lastBone,1);
distance=probe(lastBone(:));projectedRAS=rawRAS+direction.*(distance(:)+.8);
end

function p=sortedPercentile(v,percent)
v=sort(double(v(isfinite(v))));assert(~isempty(v),'无法估计骨端点 HU。');
q=1+(numel(v)-1)*percent/100;lo=floor(q);hi=ceil(q);
p=v(lo)+(q-lo)*(v(hi)-v(lo));
end

function writeAubrySimulationMedium(outputFile,sourceFile,vol,boneMask,geometry,A, ...
        entry,target,thresholdHU,denseBoneHU)
% Original IJK grid; only the write block size adapts to available memory.
ijk0_to_RAS_mm=A;ct_geometry=geometry;
voxel_size_mm=sqrt(sum(A(1:3,1:3).^2,1));size_IJK=size(vol);
entry_RAS_mm=double(entry(:).');target_RAS_mm=double(target(:).');
threshold_HU=double(thresholdHU);dense_bone_HU=double(denseBoneHU);
source_input_mat=char(sourceFile);
material_model='Aubry-style water/bone endpoint interpolation';
background_model='Outside skull_mask: water, density 1000 kg/m^3, sound speed 1500 m/s';
attenuation_note='Not included; configure absorption separately for acoustic simulation';
nr=size(vol,1);nc=size(vol,2);np=size(vol,3);
export_block_slices=adaptiveBlockSlices(nr,nc,np);
tmpFile=[tempname(fileparts(outputFile)) '.mat'];
try
    save(tmpFile,'ijk0_to_RAS_mm','ct_geometry','voxel_size_mm','size_IJK', ...
        'entry_RAS_mm','target_RAS_mm','threshold_HU','dense_bone_HU', ...
        'source_input_mat','material_model','background_model','attenuation_note', ...
        'export_block_slices','-v7.3');
    out=matfile(tmpFile,'Writable',true);
    out.segmented_HU(nr,nc,np)=single(NaN);
    out.density_kg_m3(nr,nc,np)=single(1000);
    out.sound_speed_m_s(nr,nc,np)=single(1500);
    out.skull_mask(nr,nc,np)=false;
    fprintf('三维 MAT：每批 %d 层，共 %d 层，保持原始分辨率。\n',export_block_slices,np);
    for first=1:export_block_slices:np
        pages=first:min(np,first+export_block_slices-1);
        mask=logical(boneMask(:,:,pages));hu=single(vol(:,:,pages));
        selected=hu;selected(~mask)=NaN;
        fraction=min(1,max(0,double(hu)./double(denseBoneHU)));
        rho=single(1000+1100.*fraction);rho(~mask)=single(1000);
        c=single(1500+1400.*fraction);c(~mask)=single(1500);
        out.segmented_HU(:,:,pages)=selected;
        out.density_kg_m3(:,:,pages)=rho;
        out.sound_speed_m_s(:,:,pages)=c;
        out.skull_mask(:,:,pages)=mask;
        clear mask hu selected fraction rho c;
    end
    clear out;
    [ok,msg]=movefile(tmpFile,outputFile,'f');
    assert(ok,'保存三维仿真 MAT 失败：%s',msg);
catch ME
    clear out;
    if isfile(tmpFile),delete(tmpFile);end
    rethrow(ME);
end
end

function n=adaptiveBlockSlices(nr,nc,np)
% Conservative workspace budget; fallback is 128 MiB when unavailable.
available=NaN;
try
    if ispc
        userMemory=memory;available=double(userMemory.MemAvailableAllArrays);
    elseif isunix && isfile('/proc/meminfo')
        token=regexp(fileread('/proc/meminfo'),'MemAvailable:\s+(\d+)\s+kB','tokens','once');
        if ~isempty(token),available=str2double(token{1})*1024;end
    end
catch
    available=NaN;
end
budget=128*1024^2;
if isfinite(available) && available>0,budget=min(512*1024^2,.10*available);end
% Allow temporaries and HDF5 buffers, not just the four final arrays.
n=max(1,min(np,floor(budget/(64*double(nr)*double(nc)))));
end

function writeSkullNRRD(outputFile,vol,boneMask,A,isHU)
% Raw, little-endian NRRD. MATLAB column-major order is NRRD axis 0 first.
% The columns of A are the original I/J/K step vectors in RAS millimetres.
tmpFile=[tempname(fileparts(outputFile)) '.nrrd'];
fid=fopen(tmpFile,'w','ieee-le');
assert(fid>=0,'无法创建 NRRD：%s',outputFile);
closer=onCleanup(@()fclose(fid));
try
    if isHU,type='float';precision='single';else,type='uchar';precision='uint8';end
    fprintf(fid,'NRRD0005\n# Original CT geometry; no resampling\ntype: %s\ndimension: 3\n',type);
    fprintf(fid,'space: right-anterior-superior\nsizes: %d %d %d\n',size(vol));
    fprintf(fid,['space directions: (%.17g,%.17g,%.17g) ' ...
        '(%.17g,%.17g,%.17g) (%.17g,%.17g,%.17g)\n'],A(1:3,1:3));
    fprintf(fid,'kinds: domain domain domain\nendian: little\nencoding: raw\n');
    fprintf(fid,'space units: "mm" "mm" "mm"\n');
    fprintf(fid,'space origin: (%.17g,%.17g,%.17g)\n\n',A(1:3,4));
    block=adaptiveBlockSlices(size(vol,1),size(vol,2),size(vol,3));
    for first=1:block:size(vol,3)
        pages=first:min(size(vol,3),first+block-1);
        mask=boneMask(:,:,pages);
        if isHU
            values=single(vol(:,:,pages));values(~mask)=NaN;
        else
            values=uint8(mask);
        end
        count=fwrite(fid,values,precision);
        assert(count==numel(values),'NRRD 写入不完整，请检查可用磁盘空间。');
        clear values mask;
    end
    clear closer;
    [ok,msg]=movefile(tmpFile,outputFile,'f');
    assert(ok,'保存 NRRD 失败：%s',msg);
catch ME
    clear closer;
    if isfile(tmpFile),delete(tmpFile);end
    rethrow(ME);
end
end


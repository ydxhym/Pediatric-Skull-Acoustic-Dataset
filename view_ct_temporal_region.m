function result = view_ct_temporal_region(ctFile,maskFile,batchMode,previewOptions)
% VIEW_CT_TEMPORAL_REGION Read skull CT and left-thalamus NRRD directly.
% MATLAB R2022b. No Aubry medium or prior input MAT is required.
% Run view_ct_temporal_region and choose CT NRRD, then binary thalamus NRRD.
% A binary 0/1 skull NRRD is also supported for geometry review only.
% Raw CT uses previewOptions.thresholdHU (default 200) for the initial skull mask.
% In preview, release the HU slider or enter a value and press Enter to redraw.
% Changing HU clears the selected ROI; select again before Confirm + save.
% The current threshold and full-resolution mask are saved in simulation_input.
% Binary skull input is used directly and is NOT treated as CT HU data.
% Keeps automatic alignment, manual X/Y/Z pose correction, left view,
% opacity control, point picking, PNG export and full-resolution preview.
% Physical geometry is rotated; voxel values, spacing and order are retained.
% Output: <CT folder>/simulation_inputs/aligned_temporal/<CT basename>.mat
% Original scan SliceThickness is not inferred from voxel spacing.
% Options: stride=1, thresholdHU=200, coarseMM=2, lowerFraction=.18,
% maxSurfacePoints=1800, maxRotationDeg=80. Reference medium is optional.
% Example:
% view_ct_temporal_region('D:\case\1_CT.nrrd', ...
%     'D:\case\Left_Thalamus_CT.nrrd',false,struct('thresholdHU',200));
if nargin < 4, previewOptions = struct(); end
if nargin < 3 || isempty(batchMode), batchMode = false; end
if nargin < 2, maskFile = ''; end
if nargin < 1, ctFile = ''; end
assert(isscalar(batchMode) && (islogical(batchMode) || isnumeric(batchMode)), ...
    'batchMode must be a scalar logical value.');
batchMode = logical(batchMode);
result = struct('status','Cancelled','file','','message','');
fig = [];
try
    if isempty(ctFile)
        assert(~batchMode, 'Batch mode requires the CT/skull NRRD path.');
        [f,p] = uigetfile({'*.nrrd;*.nhdr','NRRD volumes (*.nrrd, *.nhdr)'}, ...
            '1. Select skull CT NRRD (or binary skull mask)');
        if isequal(f,0), return; end
        ctFile = fullfile(p,f);
    end
    if isempty(maskFile)
        assert(~batchMode, 'Batch mode requires both CT and thalamus NRRD paths.');
        [f,p] = uigetfile({'*.nrrd;*.nhdr','NRRD volumes (*.nrrd, *.nhdr)'}, ...
            '2. Select LEFT thalamus binary 0/1 NRRD',fileparts(ctFile));
        if isequal(f,0), return; end
        maskFile = fullfile(p,f);
    end
    [ct,cm,lab,lm,skullMask,source] = loadNRRDInputs(ctFile,maskFile,previewOptions);
    ctFile = source.ctFile;
    maskFile = source.maskFile;
    stride = 1;
    if isfield(previewOptions,'stride'),stride=previewOptions.stride;end
    assert(isscalar(stride) && ismember(stride,1:4), ...
        'stride must be an integer from 1 to 4.');
    threshold = source.thresholdHU;
    fprintf('Skull source: %s; %d voxels.\n',source.segmentationSource,nnz(skullMask));
    labels = unique(lab(:));
    assert(all(ismember(labels,[0 1])), 'Select a binary 0/1 thalamus mask, not the full atlas.');
    mask = lab ~= 0; clear lab;
    ids = find(mask);
    assert(~isempty(ids),'The selected thalamus mask is empty.');
    [i,j,k] = ind2sub(size(mask),ids);
    centerIJK = [mean(i)-1 mean(j)-1 mean(k)-1];
    centerRAS = centerIJK*lm.D.' + lm.origin.';
    vol = numel(ids)*abs(det(lm.D));
    ctIndex = cm.D \ (centerRAS.'-cm.origin);
    if any(ctIndex < -0.5) || any(ctIndex > cm.sizes(:)-0.5)
        error('Mask center is outside the CT. Check file selection and registration.');
    end
    sameGrid = isequal(cm.sizes,lm.sizes) && ...
        max(abs(cm.D(:)-lm.D(:)))<1e-5 && max(abs(cm.origin-lm.origin))<1e-4;
    fprintf('Same physical grid: %d\n',sameGrid);
    if ~sameGrid
        warning('Different grids: surfaces will be aligned by their own physical coordinates.');
        if batchMode
            error('CT and mask grids differ. Resample the label to this CT before batch export.');
        end
    end
    fprintf('Input intensity range: %.1f to %.1f\n',source.intensityRange);
    fprintf('Mask voxels: %d; volume: %.3f mm^3\n',numel(ids),vol);
    fprintf('Left thalamus centroid RAS (mm): [%.6f %.6f %.6f]\n',centerRAS);
    fprintf('Left thalamus centroid LPS (mm): [%.6f %.6f %.6f]\n',centerRAS.*[-1 -1 1]);
    fprintf('Estimating skull pose (ellipsoid/PCA + symmetry)...\n'); drawnow;
    Aoriginal=[cm.D cm.origin;0 0 0 1];
    Loriginal=[lm.D lm.origin;0 0 0 1];
    [T,alignment]=alignSegmentedSkull(skullMask,Aoriginal,previewOptions);
    alignment.source_medium_mat=source.mediumFile;
    alignment.source_input_mat=source.inputMat;
    alignment.source_ct_nrrd=ctFile;
    alignment.original_ct_geometry=volumeGeometry(cm);
    alignment.original_mask_geometry=volumeGeometry(lm);
    alignment.original_target_RAS_mm=centerRAS;
    B=T*Aoriginal;L=T*Loriginal;
    cm.D=B(1:3,1:3);cm.origin=B(1:3,4);
    lm.D=L(1:3,1:3);lm.origin=L(1:3,4);
    centerRAS=applyPoints(T,centerRAS);
    fprintf('Aligned target RAS: [%.3f %.3f %.3f] mm\n',centerRAS);
    fprintf('Creating surfaces from saved segmentation...\n'); drawnow;
    bone = skullMask(1:stride:end,1:stride:end,1:stride:end);

    skullFV = surfaceRAS(bone,cm,stride);
    % Crop only the label surface for speed, retaining its original offset.
    lo = [min(i) min(j) min(k)]; hi = [max(i) max(j) max(k)];
    sub = mask(lo(1):hi(1),lo(2):hi(2),lo(3):hi(3));
    sm = lm; sm.origin = lm.origin + lm.D*(lo(:)-1);
    targetFV = surfaceRAS(sub,sm,1);
    clear ids i j k sub bone;
    [~,caseName] = fileparts(ctFile);
    fig = figure('Name',sprintf('%s | CT + Left Thalamus (RAS mm)',caseName),'Color','w', ...
        'Units','pixels','Position',[100 80 1100 780], ...
        'Resize','on','Renderer','opengl','WindowState','maximized');
    ax = axes('Parent',fig,'Position',[0.06 0.26 0.90 0.62]); hold(ax,'on');
    skull = patch(ax,skullFV,'FaceColor',[0.82 0.84 0.87], ...
        'EdgeColor','none','FaceAlpha',1,'DisplayName','NRRD skull segmentation');
    patch(ax,targetFV,'FaceColor',[0.95 0.17 0.12], ...
        'EdgeColor','none','FaceAlpha',1,'DisplayName','Left thalamus mask','Tag','ThalamusSurface', ...
        'HitTest','off');
    plot3(ax,centerRAS(1),centerRAS(2),centerRAS(3),'ko', ...
        'MarkerFaceColor','y','MarkerSize',8,'DisplayName','Mask centroid','Tag','ThalamusCenter', ...
        'HitTest','off');
    axis(ax,'equal'); axis(ax,'vis3d'); grid(ax,'on');
    setappdata(ax,'SkullBounds',[min(skullFV.vertices,[],1);max(skullFV.vertices,[],1)]);
    xlabel(ax,'R (+) / L (-), mm'); ylabel(ax,'A (+) / P (-), mm'); zlabel(ax,'S (+) / I (-), mm');
    title(ax,{'Aligned skull and left thalamus',alignment.qualityStatus},'Interpreter','none');
    legend(ax,'Location','northeastoutside');
    % Keep the plot box fixed; otherwise rotating relayouts tick labels and shrinks the skull.
    % Freeze the size chosen after the outside legend is laid out, so the legend stays visible.
    drawnow;
    set(ax,'PositionConstraint','innerposition','Position',get(ax,'Position'));
    lightHandle = camlight(ax,'headlight'); lighting(ax,'gouraud');
    resetView(ax,lightHandle);
    % Own drag-to-rotate keeps the zoom fixed; rotate3d resets it and shrinks the skull.
    % Drag = rotate, click (no drag) on the skull in pick mode = pick, wheel = zoom.
    disableDefaultInteractivity(ax);
    set(fig,'WindowButtonDownFcn',@(~,~)dragStart(fig), ...
        'WindowButtonMotionFcn',@(~,~)dragMove(fig), ...
        'WindowButtonUpFcn',@(~,~)dragEnd(fig), ...
        'WindowScrollWheelFcn',@(~,e)camzoom(ax,1.1^(-e.VerticalScrollCount)));
    % Fixed display below the axes: never covers the skull point being picked.
    uicontrol(fig,'Style','text','Units','normalized','Position',[.08 .21 .85 .035], ...
        'String',sprintf('Left thalamus ALIGNED RAS: [%.2f, %.2f, %.2f] mm',centerRAS), ...
        'Tag','ThalamusCoordinateText','FontSize',10,'FontWeight','bold','ForegroundColor',[0.55 0.04 0.04], ...
        'BackgroundColor','w','HorizontalAlignment','left');
    uicontrol(fig,'Style','text','Units','normalized','Position',[.08 .08 .18 .035], ...
        'String','Skull opacity','BackgroundColor','w');
    opacitySlider = uicontrol(fig,'Style','slider','Units','normalized','Position',[.26 .085 .35 .03], ...
        'Min',0,'Max',1,'Value',1,'Callback',@(s,~)set(skull,'FaceAlpha',get(s,'Value')));
    setappdata(fig,'OpacitySlider',opacitySlider);
    uicontrol(fig,'Style','pushbutton','Units','normalized','Position',[.66 .075 .13 .05], ...
        'String','Upright left view','Callback',@(~,~)resetView(ax,lightHandle));
    uicontrol(fig,'Style','pushbutton','Units','normalized','Position',[.81 .075 .13 .05], ...
        'String','Save PNG','Callback',@(~,~)savePNG(ax));
    base=struct('ct_hu',ct,'thalamus_mask',mask, ...
        'ct_geometry',volumeGeometry(cm),'mask_geometry',volumeGeometry(lm), ...
        'same_grid',sameGrid,'ct_source_file',ctFile,'mask_source_file',maskFile, ...
        'mask_volume_mm3',vol,'preview_threshold_HU',threshold,'preview_stride',stride);
    base.skull_mask=skullMask;
    base.skull_alignment=alignment;
    base.skull_source_mat=source.mediumFile;
    base.original_input_mat=source.inputMat;
    base.output_root=source.outputRoot;
    base.source_case_name=source.caseName;
    base.coordinate_frame='aligned_RAS';
    base.segmentation_source=source.segmentationSource;
    base.ct_intensity_kind=source.intensityKind;
    base.has_original_ct_hu=source.hasOriginalCTHU;
    setappdata(fig,'SimulationBase',base);
    setappdata(fig,'BatchMode',batchMode);
    setappdata(fig,'TemporalROI',struct('skull',skull,'fv',skullFV, ...
        'target',centerRAS,'axes',ax,'light',lightHandle));
    uicontrol(fig,'Style','pushbutton','Units','normalized','Position',[.08 .015 .23 .045], ...
        'String','1. Pick / change point','Callback',@(~,~)startPick(fig));
    confirmButton = uicontrol(fig,'Style','pushbutton','Units','normalized', ...
        'Position',[.34 .015 .23 .045],'String','2. Confirm + save', ...
        'Enable','off','Callback',@(~,~)confirmRegion(fig));
    setappdata(fig,'ConfirmButton',confirmButton);
    uicontrol(fig,'Style','pushbutton','Units','normalized','Position',[.60 .015 .17 .045], ...
        'String','3. Rotate','Callback',@(~,~)resumeRotate(fig));
    initPoseControls(fig);
    initHUControls(fig);
    if batchMode
        uicontrol(fig,'Style','pushbutton','Units','normalized','Position',[.79 .015 .17 .045], ...
            'String','Skip case','Callback',@(~,~)skipCase(fig));
        % Open in left view with rotation on; picking starts only after "1".
        title(ax,{'Drag to rotate, then press 1. Pick / change point', ...
            'and click the LEFT temporal skull'});
        fprintf('Case %s: rotate, press 1 and click the LEFT temporal skull, then confirm.\n',caseName);
        uiwait(fig);
        if isgraphics(fig)
            outputFile = getappdata(fig,'LastSimulationInputFile');
            if ~isempty(outputFile) && isfile(outputFile)
                result.status = 'Saved';
                result.file = outputFile;
            else
                result.status = 'Skipped';
            end
            close(fig);
        else
            result.status = 'Skipped';
        end
    end
    if ~batchMode
        fprintf('Press 1 to pick the LEFT temporal skull, rotate to inspect, then confirm.\n');
    end
    fprintf('The marked patch is a user-selected geometric ROI, not an anatomical segmentation.\n');
catch ME
    fprintf(2,'%s\n',getReport(ME,'extended','hyperlinks','off'));
    result.status = 'Failed';
    result.message = ME.message;
    if ~batchMode, errordlg(ME.message,'CT / Thalamus viewer'); end
    if batchMode && ~isempty(fig) && isgraphics(fig), close(fig); end
end
end

function startPick(fig)
d = getappdata(fig,'TemporalROI');
rotate3d(fig,'off');
datacursormode(fig,'off');
% Keep the user's current rotation; "Upright left view" resets it.
% Preserve the opacity selected by the user (default: fully opaque).
camlight(d.light,'headlight');
delete(findall(d.axes,'Tag','TemporalRegionOverlay'));
setappdata(fig,'SelectedTemporalROI',[]);
set(getappdata(fig,'ConfirmButton'),'Enable','off');
% Only remember the point here; dragEnd picks it if the mouse did not move.
set(d.skull,'PickableParts','visible','HitTest','on', ...
    'ButtonDownFcn',@(~,hit)setappdata(fig,'PendingPick',double(hit.IntersectionPoint)));
title(d.axes,{'Click the lateral skull above the ear canal, near the temple', ...
    'A 20 mm candidate area will appear automatically'});
end

function resumeRotate(fig)
% Dragging always rotates; this only leaves pick mode.
d=getappdata(fig,'TemporalROI');
set(d.skull,'ButtonDownFcn',[]);
end

function dragStart(fig)
% Ignore controls (including the HU slider) and clicks outside the 3-D axes.
d=getappdata(fig,'TemporalROI');hit=hittest(fig);
if ~isequal(hit,d.axes) && ~isequal(ancestor(hit,'axes'),d.axes)
    setappdata(fig,'DragState',[]);return;
end
setappdata(fig,'PendingPick',[]);
setappdata(fig,'DragState',struct('last',get(fig,'CurrentPoint'),'moved',false));
end

function dragMove(fig)
s=getappdata(fig,'DragState');
if isempty(s),return;end
p=get(fig,'CurrentPoint');delta=p-s.last;
if ~s.moved && norm(delta)<3,return;end
d=getappdata(fig,'TemporalROI');
camorbit(d.axes,-0.5*delta(1),-0.5*delta(2));
camlight(d.light,'headlight');
s.last=p;s.moved=true;setappdata(fig,'DragState',s);
end

function dragEnd(fig)
s=getappdata(fig,'DragState');setappdata(fig,'DragState',[]);
p=getappdata(fig,'PendingPick');setappdata(fig,'PendingPick',[]);
if ~isempty(s) && ~s.moved && ~isempty(p)
    skullClicked(fig,p);
end
end

function skullClicked(fig,p)
try
    assert(numel(p)==3 && all(isfinite(p)), ...
        'Could not read the clicked 3D skull coordinate. Click the grey skull again.');
    markRegionPreview(fig,p(:).',20);
    d=getappdata(fig,'TemporalROI');
    set(d.skull,'ButtonDownFcn',[]);
    set(getappdata(fig,'ConfirmButton'),'Enable','on');
    resumeRotate(fig);
catch ME
    errordlg(ME.message,'Candidate point');
end
end

function markRegionPreview(fig,p,radius)
d=getappdata(fig,'TemporalROI');
v=d.fv.vertices; f=d.fv.faces;
centers=(v(f(:,1),:)+v(f(:,2),:)+v(f(:,3),:))/3;
selected=sum((centers-p).^2,2)<=radius^2;
assert(any(selected),'No skull surface triangles within the 20 mm region. Pick again.');
% Display a surface neighborhood; threshold holes and inner bone surfaces
% may be present. It is not a segmented temporal bone or a safety margin.
faces=f(selected,:);
delete(findall(d.axes,'Tag','TemporalRegionOverlay'));
patch(d.axes,'Vertices',v,'Faces',faces,'FaceColor',[0.05 .65 .85], ...
    'FaceAlpha',0.85,'EdgeColor','none','HandleVisibility','off', ...
    'Tag','TemporalRegionOverlay','HitTest','off');
% Trace boundary edges of the selected mesh faces.
e=[faces(:,[1 2]);faces(:,[2 3]);faces(:,[3 1])];
e=sort(e,2); [ue,~,ix]=unique(e,'rows'); counts=accumarray(ix,1);
e=ue(counts==1,:);
if ~isempty(e)
    x=[v(e(:,1),1) v(e(:,2),1) nan(size(e,1),1)].';
    y=[v(e(:,1),2) v(e(:,2),2) nan(size(e,1),1)].';
    z=[v(e(:,1),3) v(e(:,2),3) nan(size(e,1),1)].';
    plot3(d.axes,x(:),y(:),z(:),'-','Color',[0 .25 .7], ...
        'LineWidth',1.7,'HandleVisibility','off','Tag','TemporalRegionOverlay');
end
plot3(d.axes,p(1),p(2),p(3),'bo','MarkerFaceColor','c','MarkerSize',8, ...
    'HandleVisibility','off','Tag','TemporalRegionOverlay');
plot3(d.axes,[p(1) d.target(1)],[p(2) d.target(2)],[p(3) d.target(3)], ...
    'b--','LineWidth',1.5,'HandleVisibility','off','Tag','TemporalRegionOverlay');
text(d.axes,p(1)-5,p(2),p(3)+radius+5, ...
    sprintf('Candidate region: r = %.1f mm',radius),'BackgroundColor','w', ...
    'Color',[0 .25 .7],'Clipping','off','Tag','TemporalRegionOverlay');
title(d.axes,{'20 mm candidate area: rotate and inspect', ...
    'Press 2. Confirm + save to accept, or 1. Pick / change point to retry'});
roi=struct('centerRAS_mm',p,'radius_mm',radius,'targetRAS_mm',d.target, ...
    'straightDistance_mm',norm(d.target-p),'selectedFaces',faces, ...
    'note','User-selected skull preview ROI; NOT anatomical or acoustic validation');
setappdata(fig,'SelectedTemporalROI',roi);
fprintf('Candidate center RAS: [%.3f %.3f %.3f] mm\n',p);
fprintf('Surface point to target straight distance: %.3f mm (NOT transducer focal length).\n',roi.straightDistance_mm);
end

function confirmRegion(fig)
roi=getappdata(fig,'SelectedTemporalROI');
if isempty(roi)
    errordlg('Select a point on the grey skull before confirming.');
    return;
end
d=getappdata(fig,'TemporalROI');
try
    outputFile=saveSimulationInput(fig,roi);
    setappdata(fig,'LastSimulationInputFile',outputFile);
    assignin('base','temporal_candidate',roi);
    assignin('base','simulation_input_file',outputFile);
    fprintf('Simulation input saved: %s\n',outputFile);
    title(d.axes,{'Candidate marked and MAT file saved',outputFile},'Interpreter','none');
    if getappdata(fig,'BatchMode')
        uiresume(fig);
    else
        close(fig);
    end
catch ME
    fprintf(2,'SAVE FAILED: %s\n',ME.message);
    errordlg(sprintf('Point remains available, but was NOT saved.\n%s\nPress Confirm + save to retry.',ME.message),'Save failed');
end
end

function skipCase(fig)
if isgraphics(fig)
    setappdata(fig,'BatchAction','Skipped');
    uiresume(fig);
end
end

function g=volumeGeometry(m)
% Column-vector mapping: [RAS_mm;1] = ijk0_to_RAS_mm * [I0;J0;K0;1].
A=[m.D m.origin(:);0 0 0 1];
g=struct('size_IJK',m.sizes,'origin_RAS_mm',m.origin(:).', ...
    'direction_spacing_RAS_mm',m.D,'spacing_mm',sqrt(sum(m.D.^2,1)), ...
    'ijk0_to_RAS_mm',A,'RAS_mm_to_ijk0',inv(A), ...
    'array_order','I,J,K; MATLAB subscripts = zero-based IJK + 1');
end

function outputFile=saveSimulationInput(fig,roi)
b=getappdata(fig,'SimulationBase');
d=getappdata(fig,'TemporalROI');
delta=roi.targetRAS_mm-roi.centerRAS_mm;
assert(norm(delta)>eps,'Entry point and target must differ.');
simulation_input=b;
simulation_input.schema_version=2;
simulation_input.coordinate_frame='aligned_RAS';
Tback=b.skull_alignment.T_alignedRAS_to_originalRAS_mm;
simulation_input.original_entry_RAS_mm=applyPoints(Tback,roi.centerRAS_mm);
simulation_input.original_target_RAS_mm=applyPoints(Tback,roi.targetRAS_mm);
simulation_input.original_roi_center_RAS_mm=simulation_input.original_entry_RAS_mm;
simulation_input.created_local=char(datetime('now','Format','yyyy-MM-dd HH:mm:ss.SSS'));
simulation_input.coordinate_system='RAS';
simulation_input.length_unit='mm';
simulation_input.entry_RAS_mm=roi.centerRAS_mm;
simulation_input.target_RAS_mm=roi.targetRAS_mm;
simulation_input.target_definition='Centroid of mapped left thalamus mask';
simulation_input.axis_unit_RAS=delta/norm(delta);
simulation_input.entry_to_target_distance_mm=norm(delta);
pts=[roi.centerRAS_mm;roi.targetRAS_mm];
q=b.ct_geometry.RAS_mm_to_ijk0*[pts.';ones(1,2)];
simulation_input.entry_CT_ijk0=q(1:3,1).';
simulation_input.target_CT_ijk0=q(1:3,2).';
simulation_input.entry_CT_subscript1=q(1:3,1).'+1;
simulation_input.target_CT_subscript1=q(1:3,2).'+1;
simulation_input.roi=roi;
simulation_input.roi.vertices_RAS_mm=d.fv.vertices;
simulation_input.roi.face_index_base=1;
simulation_input.transducer=struct('frequency_Hz',500e3, ...
    'aperture_diameter_mm',[],'curvature_radius_mm',[], ...
    'position_RAS_mm',[],'position_reference','unspecified', ...
    'coupling_standoff_mm',[]);
simulation_input.acoustic_medium=struct('density_kg_m3',[], ...
    'sound_speed_m_s',[],'attenuation',[],'attenuation_units','unspecified');
simulation_input.solver_settings=struct();
simulation_input.notes={ ...
    'Entry is a clicked NRRD-derived skull point, not the transducer position.', ...
    'Axis is a geometric direction from entry toward target, not a simulated beam.', ...
    'ROI radius is not the aperture radius; selected faces index roi.vertices_RAS_mm.', ...
    'Voxel coordinates are continuous; do not round until choosing solver grid.', ...
    'Retains original HU array and full binary mask; each has its own geometry.', ...
    'If same_grid is false, resample the mask before voxelwise simulation.', ...
    'Hardware, coupling, acoustic medium and solver settings still need definition.', ...
    'Atlas target and candidate entry require independent anatomical validation.'};
% Name the output after the FIRST selected CT file, without its extension.
caseName=b.source_case_name;
simulation_input.case_name=caseName;
outDir=b.output_root;
if ~exist(outDir,'dir')
    [ok,msg]=mkdir(outDir);
    if ~ok,error('Cannot create output directory: %s',msg);end
end
outputFile=fullfile(outDir,[caseName '.mat']);
assert(~exist(outputFile,'dir'),'Output path is a directory: %s',outputFile);
% Save to a temporary file first: incomplete output must not look usable.
tmp=[tempname(outDir) '.mat'];
cleanup=onCleanup(@()deleteTemporary(tmp));
fprintf('Saving CT, mask and coordinates; please wait...\n'); drawnow;
save(tmp,'simulation_input','-v7.3');
[ok,msg]=movefile(tmp,outputFile,'f');

if ~ok,error('Cannot finalize output: %s',msg);end
end

function deleteTemporary(filename)
if exist(filename,'file'),delete(filename);end
end

function fv = surfaceRAS(binary,meta,stride)
% Padding closes the boundary. isosurface x=dimension 2, y=dimension 1.
padded = zeros(size(binary)+2,'single');
padded(2:end-1,2:end-1,2:end-1) = single(binary);
fv = isosurface(padded,0.5);
assert(~isempty(fv.vertices),'No surface: check CT threshold / mask.');
ijk0 = (fv.vertices(:,[2 1 3])-2)*stride;
fv.vertices = ijk0*meta.D.' + meta.origin.';
% Keep surface normals consistent after coordinate reflections.
if det(meta.D)<0, fv.faces = fv.faces(:,[1 3 2]); end
end

function resetView(ax,lh)
bounds=getappdata(ax,'SkullBounds');
if isempty(bounds)
    view(ax,[-1 0 0]);camup(ax,[0 0 1]);
else
    center=mean(bounds,1);extent=bounds(2,:)-bounds(1,:);
    margin=max(5,.06*max(extent));
    xlim(ax,[bounds(1,1)-margin,bounds(2,1)+margin]);
    ylim(ax,[bounds(1,2)-margin,bounds(2,2)+margin]);
    zlim(ax,[bounds(1,3)-margin,bounds(2,3)+margin]);
    distance=4*max(extent);
    camtarget(ax,center);campos(ax,center+[-distance 0 0]);
    camup(ax,[0 0 1]);camproj(ax,'orthographic');
    pp=getpixelposition(ax,true);aspect=max(.1,pp(3)/max(1,pp(4)));
    requiredHeight=max(extent(3),extent(2)/aspect);
    % Fill the available height/width for a larger point-picking preview.
    angle=2*atand(1.10*requiredHeight/(2*distance));
    camva(ax,max(1,min(80,angle)));
end
axis(ax,'equal');axis(ax,'vis3d');camlight(lh,'headlight');
end
function savePNG(ax)
[f,p]=uiputfile('*.png','Save preview','CT_left_thalamus.png');
if isequal(f,0),return;end
exportgraphics(ax,fullfile(p,f),'Resolution',200);
end

function [V,m] = readNRRD(filename)
fid=fopen(filename,'rb'); assert(fid>=0,'Cannot open: %s',filename);
c=onCleanup(@()fclose(fid));
s=fgetl(fid); assert(ischar(s)&&startsWith(s,'NRRD'),'Not a NRRD file.');
h=struct;
while true
    s=fgetl(fid);
    assert(ischar(s),'NRRD header has no terminating blank line.');
    if isempty(strtrim(s)),break;end
    if startsWith(strtrim(s),'#') || contains(s,':='),continue;end
    q=strfind(s,':'); if isempty(q),continue;end
    key=lower(strrep(strtrim(s(1:q(1)-1)),' ','_'));
    h.(key)=strtrim(s(q(1)+1:end));
end
pos=ftell(fid);
required={'dimension','sizes','type','encoding','space','space_origin','space_directions'};
for n=1:numel(required)
    assert(isfield(h,required{n}),'Missing NRRD field: %s',required{n});
end
assert(str2double(h.dimension)==3,'Only scalar 3-D NRRD is supported. Export labelmap .nrrd, not .seg.nrrd.');
m.sizes=sscanf(h.sizes,'%d').';
assert(numel(m.sizes)==3&&all(m.sizes>=2),'Invalid volume dimensions.');
vec=regexp(h.space_directions,'\(([^)]*)\)','tokens');
assert(numel(vec)==3 && ~contains(lower(h.space_directions),'none'),'Need three spatial directions.');
D=zeros(3);
for n=1:3
    v=sscanf(strrep(vec{n}{1},',',' '),'%f');
    assert(numel(v)==3,'Invalid direction vector.'); D(:,n)=v;
end
o=sscanf(regexprep(h.space_origin,'[(),]',' '),'%f');
assert(numel(o)==3&&all(isfinite([D(:);o]))&&abs(det(D))>eps,'Invalid spatial geometry.');
switch lower(h.space)
    case {'left-posterior-superior','lps'}, C=diag([-1 -1 1]);
    case {'right-anterior-superior','ras'}, C=eye(3);
    case {'left-anterior-superior','las'}, C=diag([-1 1 1]);
    case {'right-posterior-superior','rps'}, C=diag([1 -1 1]);
    otherwise, error('Unsupported coordinate space: %s',h.space);
end
if isfield(h,'space_units')
    units=regexp(h.space_units,'"([^"]*)"','tokens');
    assert(numel(units)==3,'Invalid space units.');
    assert(all(cellfun(@(x)ismember(lower(x{1}),{'mm','millimeter','millimeters'}),units)), ...
        'Expected millimetres. Convert the source space units first.');
else
    warning('No space units declared in %s. Assuming mm for Slicer medical image export.',filename);
end
m.D=C*D; m.origin=C*o;
if isfield(h,'byte_skip'),assert(str2double(h.byte_skip)==0,'Nonzero byte skip not supported.');end
if isfield(h,'line_skip'),assert(str2double(h.line_skip)==0,'Nonzero line skip not supported.');end
switch lower(h.type)
    case {'char','signed char','int8','int8_t'}, typ='int8';
    case {'uchar','unsigned char','uint8','uint8_t'}, typ='uint8';
    case {'short','short int','signed short','signed short int','int16','int16_t'}, typ='int16';
    case {'ushort','unsigned short','unsigned short int','uint16','uint16_t'}, typ='uint16';
    case {'int','signed int','int32','int32_t'}, typ='int32';
    case {'uint','unsigned int','uint32','uint32_t'}, typ='uint32';
    case {'longlong','long long','long long int','int64','int64_t'}, typ='int64';
    case {'ulonglong','unsigned long long','uint64','uint64_t'}, typ='uint64';
    case 'float',typ='single';
    case 'double',typ='double';
    otherwise,error('Unsupported NRRD type: %s',h.type);
end
machine='ieee-le';
if isfield(h,'endian')
    assert(ismember(lower(h.endian),{'little','big'}),'Invalid endian.');
    if strcmpi(h.endian,'big'),machine='ieee-be';end
elseif ~ismember(typ,{'int8','uint8'}) && ~ismember(lower(h.encoding),{'ascii','text','txt'})
    error('Binary multi-byte NRRD has no endian field.');
end
source=filename;
if isfield(h,'data_file')
    name=h.data_file;
    assert(~startsWith(upper(name),'LIST')&&~contains(name,'%'),'Multi-file detached NRRD not supported.');
    name=regexprep(name,'^"|"$','');
    if startsWith(name,filesep)||~isempty(regexp(name,'^[A-Za-z]:[\\/]','once'))
        source=name;
    else
        source=fullfile(fileparts(filename),name);
    end
    pos=0;
end
clear c;
fid=fopen(source,'rb',machine);assert(fid>=0,'Cannot open data: %s',source);
c=onCleanup(@()fclose(fid)); fseek(fid,pos,'bof');
enc=lower(h.encoding);
if ismember(enc,{'gzip','gz'})
    folder=tempname; mkdir(folder); cleanFolder=onCleanup(@()rmdir(folder,'s'));
    gz=fullfile(folder,'payload.gz'); out=fopen(gz,'wb');
    assert(out>=0,'Cannot create temporary gzip file.');
    oc=onCleanup(@()fclose(out));
    while true
        chunk=fread(fid,1024*1024,'*uint8');
        if isempty(chunk),break;end
        fwrite(out,chunk,'uint8');
    end
    clear oc c;
    files=gunzip(gz,folder);
    fid=fopen(files{1},'rb',machine);assert(fid>=0,'Cannot read decompressed file.');
    c=onCleanup(@()fclose(fid));
    data=fread(fid,prod(m.sizes),['*' typ]);
elseif strcmp(enc,'raw')
    data=fread(fid,prod(m.sizes),['*' typ]);
elseif ismember(enc,{'ascii','text','txt'})
    data=cast(fscanf(fid,'%f',prod(m.sizes)),typ);
else
    error('Unsupported encoding: %s. Save as NRRD raw or gzip in Slicer.',enc);
end
assert(numel(data)==prod(m.sizes),'Data length does not match NRRD sizes.');
V=reshape(data,m.sizes);
clear c;
end

function [ct,cm,lab,lm,skullMask,source]=loadNRRDInputs(ctFile,maskFile,options)
ctFile=char(ctFile);maskFile=char(maskFile);
assert(isfile(ctFile),'CT/skull NRRD not found: %s',ctFile);
assert(isfile(maskFile),'Left thalamus NRRD not found: %s',maskFile);
[~,caseName,ext]=fileparts(ctFile);
assert(ismember(lower(ext),{'.nrrd','.nhdr'}),'Select CT/skull NRRD, not MAT.');
[~,~,ext]=fileparts(maskFile);
assert(ismember(lower(ext),{'.nrrd','.nhdr'}),'Select thalamus NRRD, not MAT.');
fprintf('Reading CT/skull NRRD: %s\n',ctFile);drawnow;
[ct,cm]=readNRRD(ctFile);
fprintf('Reading left thalamus NRRD: %s\n',maskFile);drawnow;
[lab,lm]=readNRRD(maskFile);
assert(isnumeric(ct) && isreal(ct) && ndims(ct)==3,'Invalid 3D CT/skull volume.');
finiteCT=isfinite(ct);
assert(any(finiteCT(:)),'CT/skull NRRD contains no finite values.');
% Require all voxels finite for binary detection, so masked HU volumes
% containing NaN outside a segmentation are not mistaken for labelmaps.
isBinary=all(finiteCT(:)) && all(ct(:)==0 | ct(:)==1);
if isBinary
    skullMask=ct~=0;
    threshold=NaN;
    segmentationSource='Binary skull NRRD; no HU thresholding';
    intensityKind='binary_skull_mask_not_HU';
    warning('TemporalViewer:BinarySkullOnly', ...
        ['Binary skull input supports geometry review only. Its 0/1 values ' ...
         'are NOT original CT HU; do not use this output for HU material mapping.']);
else
    threshold=200;
    if isfield(options,'thresholdHU') && ~isempty(options.thresholdHU)
        threshold=double(options.thresholdHU);
    end
    validateattributes(threshold,{'numeric'},{'scalar','finite','real'});
    skullMask=finiteCT & ct>=threshold;
    segmentationSource=sprintf('CT NRRD threshold >= %.6g HU',threshold);
    intensityKind='CT_HU_assumed';
    fprintf('Skull preview threshold: %.1f HU.\n',threshold);
end
assert(nnz(skullMask)>300,'Too few skull voxels; check NRRD and thresholdHU.');
assert(all(isfinite(lab(:))) && all(lab(:)==0 | lab(:)==1), ...
    'Left thalamus must be a binary 0/1 scalar NRRD, not a full atlas.');
assert(any(lab(:)),'Left thalamus NRRD is empty.');
% Thalamus centroid as CT subscripts: the skull is the object around it.
[i,j,k]=ind2sub(size(lab),find(lab));
centerRAS=lm.D*([mean(i);mean(j);mean(k)]-1)+lm.origin(:);
centerCT=(cm.D\(centerRAS-cm.origin(:))).'+1;
skullMask=removeOutsideObjects(skullMask,centerCT);
assert(nnz(skullMask)>300,'Too few skull voxels after removing outside objects.');
v=ct(finiteCT);
source=struct('mediumFile','','inputMat','','caseName',caseName, ...
    'ctFile',ctFile,'maskFile',maskFile,'thresholdHU',threshold, ...
    'segmentationSource',segmentationSource,'intensityKind',intensityKind, ...
    'hasOriginalCTHU',~isBinary,'intensityRange',double([min(v) max(v)]), ...
    'outputRoot',fullfile(fileparts(ctFile),'simulation_inputs','aligned_temporal'));
end

function mediumFile=locateMedium(file)
assert(isfile(file),'Input does not exist: %s',file);
[folder,stem,ext]=fileparts(file);
if strcmpi(ext,'.mat')
    metadata=whos('-file',file);names={metadata.name};
    if all(ismember({'skull_mask','ijk0_to_RAS_mm'},names))
        mediumFile=file;return;
    end
end
candidates={fullfile(folder,'model_heatmap_Aubry_only',[stem '_aubry_simulation_medium.mat']), ...
    fullfile(folder,'simulation_inputs','model_heatmap_Aubry_only', ...
    [stem '_aubry_simulation_medium.mat'])};
mediumFile='';
for k=1:numel(candidates)
    if isfile(candidates{k}),mediumFile=candidates{k};break;end
end
assert(~isempty(mediumFile), ...
    ['Saved skull medium not found for %s. Generate *_aubry_simulation_medium.mat ' ...
     'with compare_aubry_coronal first. This viewer never segments raw CT.'],file);
end

function [T,alignment]=alignSegmentedSkull(mask,A,cfg)
v=struct('coarseMM',1,'lowerFraction',.18,'maxSurfacePoints',1800, ...
    'icpIterations',40,'maxRotationDeg',80,'maxResidualMM',5,'referenceMedium','');
fields=fieldnames(v);
for k=1:numel(fields)
    if ~isfield(cfg,fields{k}),cfg.(fields{k})=v.(fields{k});end
end
validateattributes(cfg.coarseMM,{'numeric'},{'scalar','finite','>=',1,'<=',5});
validateattributes(cfg.lowerFraction,{'numeric'},{'scalar','finite','>=',0,'<',.5});
validateattributes(cfg.maxSurfacePoints,{'numeric'},{'scalar','integer','>=',300});
validateattributes(cfg.icpIterations,{'numeric'},{'scalar','integer','>=',1});
model=extractSkullModel(mask,A,cfg);
T=[model.basis.',-model.basis.'*model.center(:);0 0 0 1];
residual=NaN;status='GEOMETRIC_REVIEW';
if ~isempty(cfg.referenceMedium)
    refFile=locateMedium(char(cfg.referenceMedium));
    r=load(refFile,'skull_mask','ijk0_to_RAS_mm');
    ref=extractSkullModel(logical(r.skull_mask),double(r.ijk0_to_RAS_mm),cfg);
    assert(~ref.truncated,'Reference skull reaches upper/lateral scan boundary.');
    T0=referenceInitialization(model,ref,cfg);
    [T,residual]=rigidICP(model.surface,ref.surface,T0,cfg);
    status='REFERENCE_CANDIDATE';
end
R=T(1:3,1:3);
assert(abs(det(R)-1)<1e-7 && norm(R*R.'-eye(3),'fro')<1e-7, ...
    'Alignment must be a rigid rotation without scaling or reflection.');
rotation=acosd(max(-1,min(1,(trace(R)-1)/2)));
messages={};
if model.truncated,messages{end+1}='Skull reaches upper/lateral CT boundary';end
if model.axisRatio<1.10,messages{end+1}='Similar ellipsoid axes; PCA may be unstable';end
if model.symmetryOverlap<.85,messages{end+1}='Low left-right envelope overlap';end
if rotation>cfg.maxRotationDeg,messages{end+1}='Large rotation';end
if isfinite(residual) && residual>cfg.maxResidualMM
    messages{end+1}='Large reference surface residual';
end
if ~isempty(messages),status='NEEDS_REVIEW';end
if isempty(cfg.referenceMedium)
    messages{end+1}='Geometric orientation; no anatomical reference was supplied';
end
alignment=struct('method', ...
    'saved-skull envelope; robust moment ellipsoid/PCA; left-right symmetry; optional rigid ICP', ...
    'qualityStatus',status,'T_originalRAS_to_alignedRAS_mm',T, ...
    'T_alignedRAS_to_originalRAS_mm',inv(T), ...
    'ijk0_to_originalRAS_mm',A,'ijk0_to_alignedRAS_mm',T*A, ...
    'HU_resampled',false,'masks_resampled',false,'rotation_deg',rotation, ...
    'ellipsoid_center_originalRAS_mm',model.center, ...
    'ellipsoid_basis_originalRAS',model.basis,'ellipsoid_axes_mm',model.axesMM, ...
    'axisRatio',model.axisRatio,'symmetryOverlap',model.symmetryOverlap, ...
    'referenceResidual_mm',residual,'warnings',{messages},'settings',cfg);
fprintf('Pose: %s | rotation %.2f deg | symmetry %.3f\n', ...
    status,rotation,model.symmetryOverlap);
for k=1:numel(messages),fprintf('  Review: %s\n',messages{k});end
end

function model=extractSkullModel(mask,A,cfg)
% Build a COARSE head-shape envelope from existing skull voxels only.
% Native bone voxels are binned in physical RAS space, so thin structures
% do not disappear through nearest-neighbor coarse sampling. Per-plane
% convex envelopes bridge sutures for pose fitting only. They are NEVER
% substituted for the displayed/saved original segmentation.
assert(ndims(mask)==3 && all(size(mask)>=2) && any(mask(:)),'Invalid skull mask.');
assert(isequal(size(A),[4 4]) && all(isfinite(A(:))) && rcond(A)>1e-12, ...
    'Invalid skull affine.');
[lo,hi]=volumeBounds(A,size(mask));axesMM=cell(1,3);
for a=1:3,axesMM{a}=lo(a):cfg.coarseMM:(hi(a)+cfg.coarseMM);end
sz=cellfun(@numel,axesMM);assert(all(sz>=4),'Skull extent is too small.');
occupied=false(sz);
for page=1:size(mask,3)
    [i,j]=find(mask(:,:,page));
    if isempty(i),continue;end
    p=applyPoints(A,[double(i)-1,double(j)-1,repmat(page-1,numel(i),1)]);
    q=round((p-lo)/cfg.coarseMM)+1;
    q=max(1,min(q,sz));
    occupied(sub2ind(sz,q(:,1),q(:,2),q(:,3)))=true;
end
head=false(sz);[X,Y]=ndgrid(1:sz(1),1:sz(2));
for page=1:sz(3)
    [i,j]=find(occupied(:,:,page));
    if numel(i)<3,head(:,:,page)=occupied(:,:,page);continue;end
    if rank([double(i)-mean(i),double(j)-mean(j)])<2
        head(:,:,page)=occupied(:,:,page);continue;
    end
    h=convhull(double(i),double(j));
    head(:,:,page)=inpolygon(X,Y,double(i(h)),double(j(h)));
end
head=largestComponent(head);
assert(nnz(head)>1000,'Too little connected skull envelope for automatic orientation.');
[i,j,k]=ind2sub(size(head),find(head));
p=[reshape(axesMM{1}(i),[],1),reshape(axesMM{2}(j),[],1),reshape(axesMM{3}(k),[],1)];
boxLo=min(p,[],1);boxHi=max(p,[],1);
truncated=boxHi(3)>=hi(3)-cfg.coarseMM || ...
    boxLo(1)<=lo(1)+cfg.coarseMM || boxHi(1)>=hi(1)-cfg.coarseMM || ...
    boxLo(2)<=lo(2)+cfg.coarseMM || boxHi(2)>=hi(2)-cfg.coarseMM;
lower=boxLo(3)+cfg.lowerFraction*(boxHi(3)-boxLo(3));
fitMask=head;fitMask(:,:,axesMM{3}<lower)=false;
shell=fitMask & convn(single(fitMask),ones(3,3,3,'single'),'same')<27;
[i,j,k]=ind2sub(size(shell),find(shell));
P=[reshape(axesMM{1}(i),[],1),reshape(axesMM{2}(j),[],1),reshape(axesMM{3}(k),[],1)];
assert(size(P,1)>300,'Too few cranial envelope surface points.');
P=sampleRows(P,10000);
[center,basis,scales,axisRatio]=momentEllipsoid(P);
inside=sampleRows(p(p(:,3)>=lower,:),6000);
G=griddedInterpolant(axesMM,single(head),'linear','none');
base=basis(:,1);u=basis(:,2);v=basis(:,3);
fun=@(a)symmetryCost(a,inside,G,center,base,u,v);
options=optimset('Display','off','MaxIter',100,'MaxFunEvals',220,'TolX',1e-3);
a=fminsearch(fun,[0 0 0],options);
if fun(a)>fun([0 0 0]),a=[0 0 0];end
[n,shift]=planeParameters(a,base,u,v);
center=center+shift*n.';
eA=basis(:,2)-n*(n.'*basis(:,2));eA=eA/norm(eA);
eS=cross(n,eA);eS=eS/norm(eS);basis=[n,eA,eS];
mirror=inside-2*((inside-center)*n)*n.';
q=G(mirror(:,1),mirror(:,2),mirror(:,3));q(~isfinite(q))=0;
model=struct('center',center,'basis',basis,'axesMM',scales,'axisRatio',axisRatio, ...
    'surface',sampleRows(P,cfg.maxSurfacePoints),'truncated',truncated, ...
    'symmetryOverlap',mean(q));
end

function mask=removeOutsideObjects(mask,center)
% Drop scanner table/wall/headrest pieces. The skull is the object that
% surrounds the thalamus (center, CT subscripts) in the most directions, even
% when a wall is larger. Other pieces are kept only if they touch or lie inside it.
before=nnz(mask);
if exist('bwconncomp','file')==2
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
    % Pieces within 3 voxels of the skull (e.g. a detached jaw) stay; other
    % pieces stay only if most of them lie inside the skull, seen from the thalamus.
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
else
    fprintf('No Image Processing Toolbox: keeping only the largest object (slower).\n');drawnow;
    mask=largestComponent(mask);
end
fprintf('Removed %d voxels outside the skull (table/wall).\n',before-nnz(mask));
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

function mask=largestComponent(mask)
if exist('bwconncomp','file')==2
    try
        cc=bwconncomp(mask,6);assert(cc.NumObjects>0,'No head tissue.');
        [~,k]=max(cellfun(@numel,cc.PixelIdxList));mask(:)=false;mask(cc.PixelIdxList{k})=true;return;
    catch
        % Base MATLAB fallback also works without a toolbox license.
    end
end
sz=size(mask);active=find(mask);assert(~isempty(active),'No head tissue.');
seen=false(sz);queue=zeros(nnz(mask),1,'uint32');best=zeros(0,1,'uint32');
for seed=reshape(active,1,[])
    if seen(seed),continue;end
    first=1;last=1;queue(1)=uint32(seed);seen(seed)=true;
    while first<=last
        idx=double(queue(first));first=first+1;
        i=mod(idx-1,sz(1))+1;j=mod(floor((idx-1)/sz(1)),sz(2))+1;
        k=floor((idx-1)/(sz(1)*sz(2)))+1;
        neighbors=[idx-1,idx+1,idx-sz(1),idx+sz(1),idx-sz(1)*sz(2),idx+sz(1)*sz(2)];
        valid=[i>1,i<sz(1),j>1,j<sz(2),k>1,k<sz(3)];
        for next=neighbors(valid)
            if mask(next)&&~seen(next)
                last=last+1;queue(last)=uint32(next);seen(next)=true;
            end
        end
    end
    if last>numel(best),best=queue(1:last);end
end
mask(:)=false;mask(best)=true;
end

function [center,basis,scales,axisRatio]=momentEllipsoid(P)
% Robust second-moment ellipsoid, not algebraic quadric least squares.
% Start with all points, then downweight peripheral outliers iteratively.
center=median(P,1);weights=ones(size(P,1),1);
for k=1:8
    center=sum(P.*weights,1)/sum(weights);X=P-center;
    C=(X.'*(X.*weights))/sum(weights)+eye(3)*1e-6;
    d2=sum((X/C).*X,2);cut=localPercentile(d2,90);
    weights=min(1,cut./max(d2,eps));
end
[E,D]=eig(C);lambda=diag(D);[lambda,order]=sort(lambda,'descend');E=E(:,order);
permutations=perms(1:3);score=-Inf;best=[];bestLambda=[];
for k=1:6
    B=E(:,permutations(k,:));
    for j=1:3,if B(j,j)<0,B(:,j)=-B(:,j);end,end
    if det(B)<0,continue;end
    match=trace(B);
    if match>score,score=match;best=B;bestLambda=lambda(permutations(k,:));end
end
assert(~isempty(best),'Cannot assign ellipsoid axes.');
basis=best;scales=sqrt(3*bestLambda(:)).'; % surface-moment equivalent axes
ratios=sort(lambda,'descend');axisRatio=min(sqrt(ratios(1:2)./max(ratios(2:3),eps)));
end
function q=localPercentile(x,p)
x=sort(x(isfinite(x)));assert(~isempty(x),'No valid samples.');
f=1+(numel(x)-1)*p/100;lo=floor(f);hi=ceil(f);q=x(lo)+(f-lo)*(x(hi)-x(lo));
end
function [n,shift]=planeParameters(a,base,u,v)
n=base+tan(a(1)*pi/180)*u+tan(a(2)*pi/180)*v;n=n/norm(n);shift=a(3);
end
function cost=symmetryCost(a,P,F,center,base,u,v)
if any(abs(a(1:2))>20)||abs(a(3))>10,cost=10+sum(a.^2);return;end
[n,shift]=planeParameters(a,base,u,v);c=center+shift*n.';
Q=P-2*((P-c)*n)*n.';values=F(Q(:,1),Q(:,2),Q(:,3));values(~isfinite(values))=0;
cost=1-mean(values)+1e-5*sum(a(1:2).^2)+1e-4*a(3)^2;
end
function Q=sampleRows(P,n)
if size(P,1)<=n,Q=P;else,Q=P(unique(round(linspace(1,size(P,1),n))),:);end
end

function T=referenceInitialization(m,r,cfg)
% Try proper sign/permutation combinations of ellipsoid axes, retaining
% anatomically plausible rotation angles to reject head/foot reversals.
P=sampleRows(m.surface,300);Q=sampleRows(r.surface,700);
permutations=perms(1:3);best=Inf;T=[];
for k=1:6
    for sx=[-1 1]
        for sy=[-1 1]
            for sz=[-1 1]
                map=eye(3);map=map(:,permutations(k,:))*diag([sx sy sz]);
                R=r.basis*map*m.basis.';if det(R)<0,continue;end
                angle=acosd(max(-1,min(1,(trace(R)-1)/2)));
                if angle>cfg.maxRotationDeg,continue;end
                t=r.center(:)-R*m.center(:);X=(R*P.'+t).';
                [~,dist]=nearestPoints(X,Q);dist=sort(dist);
                cost=mean(dist(1:max(3,round(.8*numel(dist)))))+angle*.002;
                if cost<best,best=cost;T=[R,t;0 0 0 1];end
            end
        end
    end
end
assert(~isempty(T),'No plausible reference initialization. Review reference orientation.');
end
function [T,residual]=rigidICP(P,Q,T,cfg)
last=Inf;
for k=1:cfg.icpIterations
    X=applyPoints(T,P);[idx,dist]=nearestPoints(X,Q);[~,order]=sort(dist);
    keep=order(1:max(30,round(.80*numel(order))));
    Xk=X(keep,:);Yk=Q(idx(keep),:);cx=mean(Xk,1);cy=mean(Yk,1);
    H=(Xk-cx).'*(Yk-cy);[U,~,W]=svd(H);
    R=W*diag([1 1 det(W*U.')])*U.';t=cy.'-R*cx.';
    T=[R,t;0 0 0 1]*T;
    errorMM=mean(dist(keep));drawnow;
    if abs(last-errorMM)<1e-4,break;end
    last=errorMM;
end
X=applyPoints(T,P);[~,d1]=nearestPoints(X,Q);[~,d2]=nearestPoints(Q,X);
d1=sort(d1);d2=sort(d2);
residual=.5*(mean(d1(1:round(.8*numel(d1))))+mean(d2(1:round(.8*numel(d2)))));
end
function [idx,distance]=nearestPoints(P,Q)
% Exact nearest points using bounded-memory matrix blocks, no Statistics TB.
idx=zeros(size(P,1),1);distance=idx;q2=sum(Q.^2,2).';
for k=1:256:size(P,1)
    range=k:min(k+255,size(P,1));X=P(range,:);
    D=max(0,sum(X.^2,2)+q2-2*(X*Q.'));
    [d,which]=min(D,[],2);idx(range)=which;distance(range)=sqrt(d);
end
end


function [lo,hi]=volumeBounds(A,sz)
[i,j,k]=ndgrid([0 sz(1)-1],[0 sz(2)-1],[0 sz(3)-1]);
P=applyPoints(A,[i(:) j(:) k(:)]);lo=min(P,[],1);hi=max(P,[],1);
end
function out=applyPoints(T,p)
assert(size(p,2)==3,'Points must be N-by-3.');
out=(T(1:3,1:3)*double(p).'+T(1:3,4)).';
end


function initPoseControls(fig)
b=getappdata(fig,'SimulationBase');d=getappdata(fig,'TemporalROI');
autoT=b.skull_alignment.T_originalRAS_to_alignedRAS_mm;
targetHandle=findobj(d.axes,'Tag','ThalamusSurface');
centerHandle=findobj(d.axes,'Tag','ThalamusCenter');
assert(isscalar(targetHandle)&&isscalar(centerHandle),'Missing thalamus display objects.');
st=struct('autoT',autoT,'baseT',autoT,'currentT',autoT, ...
    'baseMode','auto','anglesDeg',[0 0 0], ...
    'originalSkullVertices',applyPoints(inv(autoT),d.fv.vertices), ...
    'originalTargetVertices',applyPoints(inv(autoT),get(targetHandle,'Vertices')), ...
    'originalTarget',b.skull_alignment.original_target_RAS_mm, ...
    'originalHeadCenter',b.skull_alignment.ellipsoid_center_originalRAS_mm, ...
    'targetHandle',targetHandle,'centerHandle',centerHandle, ...
    'autoStatus',b.skull_alignment.qualityStatus);
setappdata(fig,'PoseCorrectionState',st);
uicontrol(fig,'Style','pushbutton','Units','normalized', ...
    'Position',[.08 .93 .18 .045],'String','Correct pose...', ...
    'Callback',@(~,~)editPoseAngles(fig));
uicontrol(fig,'Style','pushbutton','Units','normalized', ...
    'Position',[.28 .93 .21 .045],'String','Original orientation', ...
    'Callback',@(~,~)resetPoseBase(fig,'original'));
uicontrol(fig,'Style','pushbutton','Units','normalized', ...
    'Position',[.51 .93 .18 .045],'String','Auto orientation', ...
    'Callback',@(~,~)resetPoseBase(fig,'auto'));
uicontrol(fig,'Style','text','Units','normalized', ...
    'Position',[.70 .925 .26 .055],'BackgroundColor','w', ...
    'String','Base: auto | X/Y/Z = 0 / 0 / 0 deg', ...
    'HorizontalAlignment','left','Tag','PoseStatus');
if strcmp(st.autoStatus,'NEEDS_REVIEW')
    fprintf('Low-confidence automatic pose: restoring original orientation for review.\n');
    resetPoseBase(fig,'original');
end
end

function editPoseAngles(fig)
st=getappdata(fig,'PoseCorrectionState');
prompts={ ...
    'X / left-right axis: pitch (deg; try +5 or -5)', ...
    'Y / front-back axis: side tilt (deg)', ...
    'Z / up-down axis: turn (deg)'};
defaults=arrayfun(@(x)sprintf('%.3f',x),st.anglesDeg,'UniformOutput',false);
answer=inputdlg(prompts,'Correct ACTUAL skull pose: Rz * Ry * Rx',1,defaults);
if isempty(answer),return;end
angles=cellfun(@str2double,answer).';
if numel(angles)~=3 || any(~isfinite(angles)) || any(abs(angles)>180)
    errordlg('Enter three finite angles between -180 and 180 degrees.');return;
end
old=st;st.anglesDeg=angles;
setappdata(fig,'PoseCorrectionState',st);
try
    applyPoseState(fig);
catch ME
    setappdata(fig,'PoseCorrectionState',old);
    try,applyPoseState(fig);catch,end
    errordlg(ME.message,'Pose correction failed');
end
end

function resetPoseBase(fig,mode)
st=getappdata(fig,'PoseCorrectionState');old=st;
st.baseMode=mode;st.anglesDeg=[0 0 0];
if strcmp(mode,'original'),st.baseT=eye(4);else,st.baseT=st.autoT;end
setappdata(fig,'PoseCorrectionState',st);
try
    applyPoseState(fig);
catch ME
    setappdata(fig,'PoseCorrectionState',old);
    try,applyPoseState(fig);catch,end
    errordlg(ME.message,'Pose reset failed');
end
end

function applyPoseState(fig)
st=getappdata(fig,'PoseCorrectionState');
b=getappdata(fig,'SimulationBase');d=getappdata(fig,'TemporalROI');
roi=getappdata(fig,'SelectedTemporalROI');
ax=st.anglesDeg(1);ay=st.anglesDeg(2);az=st.anglesDeg(3);
Rx=[1 0 0;0 cosd(ax) -sind(ax);0 sind(ax) cosd(ax)];
Ry=[cosd(ay) 0 sind(ay);0 1 0;-sind(ay) 0 cosd(ay)];
Rz=[cosd(az) -sind(az) 0;sind(az) cosd(az) 0;0 0 1];
R=Rz*Ry*Rx;
c=applyPoints(st.baseT,st.originalHeadCenter);
correction=[R,c(:)-R*c(:);0 0 0 1];
T=correction*st.baseT;
assert(abs(det(T(1:3,1:3))-1)<1e-8,'Invalid pose rotation.');
Q=T/st.currentT; % transform any existing picked point from the old frame
A=b.skull_alignment.ijk0_to_originalRAS_mm;
L=b.skull_alignment.original_mask_geometry.ijk0_to_RAS_mm;
B=T*A;M=T*L;
oldSpacing=b.ct_geometry.spacing_mm;
b.ct_geometry=geometryAtAffine(b.ct_geometry,B);
b.mask_geometry=geometryAtAffine(b.mask_geometry,M);
assert(max(abs(oldSpacing-b.ct_geometry.spacing_mm))<1e-8, ...
    'Rigid correction unexpectedly changed spacing.');
b.skull_alignment.T_originalRAS_to_alignedRAS_mm=T;
b.skull_alignment.T_alignedRAS_to_originalRAS_mm=inv(T);
b.skull_alignment.ijk0_to_alignedRAS_mm=B;
b.skull_alignment.rotation_deg=acosd(max(-1,min(1,(trace(T(1:3,1:3))-1)/2)));
b.skull_alignment.manual_rotation_deg=st.anglesDeg;
b.skull_alignment.manual_rotation_order='Rz * Ry * Rx about head center in base frame';
b.skull_alignment.manual_base_pose=st.baseMode;
if strcmp(st.baseMode,'auto') && all(st.anglesDeg==0)
    status=st.autoStatus;
elseif strcmp(st.baseMode,'original') && all(st.anglesDeg==0)
    status='ORIGINAL_ORIENTATION';
else
    status='MANUALLY_CORRECTED_REVIEW';
end
b.skull_alignment.qualityStatus=status;
d.fv.vertices=applyPoints(T,st.originalSkullVertices);
d.target=applyPoints(T,st.originalTarget);
set(d.skull,'Vertices',d.fv.vertices);
set(st.targetHandle,'Vertices',applyPoints(T,st.originalTargetVertices));
set(st.centerHandle,'XData',d.target(1),'YData',d.target(2),'ZData',d.target(3));
set(findobj(fig,'Tag','ThalamusCoordinateText'),'String', ...
    sprintf('Left thalamus CURRENT RAS: [%.2f, %.2f, %.2f] mm',d.target));
set(findobj(fig,'Tag','PoseStatus'),'String', ...
    sprintf('Base: %s | X/Y/Z = %.1f / %.1f / %.1f deg',st.baseMode,st.anglesDeg));
setappdata(d.axes,'SkullBounds',[min(d.fv.vertices,[],1);max(d.fv.vertices,[],1)]);
setappdata(fig,'SimulationBase',b);
setappdata(fig,'TemporalROI',d);
st.currentT=T;setappdata(fig,'PoseCorrectionState',st);
if ~isempty(roi)
    p=applyPoints(Q,roi.centerRAS_mm);
    markRegionPreview(fig,p,roi.radius_mm);
    set(getappdata(fig,'ConfirmButton'),'Enable','on');
else
    title(d.axes,{'Skull pose updated',status},'Interpreter','none');
end
resetView(d.axes,d.light);drawnow;
fprintf('Pose updated: base %s, X/Y/Z [%.2f %.2f %.2f] deg.\n',st.baseMode,st.anglesDeg);
end

function g=geometryAtAffine(g,A)
g.origin_RAS_mm=A(1:3,4).';
g.direction_spacing_RAS_mm=A(1:3,1:3);
g.spacing_mm=sqrt(sum(A(1:3,1:3).^2,1));
g.ijk0_to_RAS_mm=A;g.RAS_mm_to_ijk0=inv(A);
end



function initHUControls(fig)
% A classic figure slider redraws on release; edit redraws on Enter/focus loss.
b=getappdata(fig,'SimulationBase');
enabled=b.has_original_ct_hu;
value=b.preview_threshold_HU;
if ~enabled || ~isfinite(value),value=200;end
low=min(-1000,value);high=max(3000,value);
uicontrol(fig,'Style','text','Units','normalized','Position',[.08 .16 .13 .035], ...
    'String','骨分割阈值 HU','BackgroundColor','w','HorizontalAlignment','left');
slider=uicontrol(fig,'Style','slider','Units','normalized', ...
    'Position',[.22 .165 .37 .03],'Min',low,'Max',high,'Value',value, ...
    'SliderStep',[1 50]/(high-low),'Interruptible','off','BusyAction','cancel', ...
    'Callback',@(s,~)changeHUThreshold(fig,round(get(s,'Value'))));
editBox=uicontrol(fig,'Style','edit','Units','normalized', ...
    'Position',[.61 .155 .10 .045],'String',sprintf('%.6g',value), ...
    'BackgroundColor','w','Interruptible','off','BusyAction','cancel', ...
    'Callback',@(s,~)changeHUThreshold(fig,str2double(get(s,'String'))));
status=uicontrol(fig,'Style','text','Units','normalized', ...
    'Position',[.08 .115 .86 .03],'BackgroundColor','w', ...
    'HorizontalAlignment','left','ForegroundColor',[0 .35 .15], ...
    'String','松开滑块，或输入 HU 后按回车，即刷新三维头骨；刷新后请重新选点。');
uicontrol(fig,'Style','text','Units','normalized','Position',[.73 .155 .21 .045], ...
    'BackgroundColor','w','HorizontalAlignment','left', ...
    'String',sprintf('范围 %.0f ～ %.0f HU',low,high));
setappdata(fig,'HUThresholdControls',struct('slider',slider,'edit',editBox, ...
    'status',status,'minimum',low,'maximum',high));
setappdata(fig,'HUThresholdBusy',false);
if ~enabled
    set([slider editBox],'Enable','off');
    set(editBox,'String','N/A');
    set(status,'String','当前为二值头骨掩膜，没有原始 HU，不能调整 HU 阈值。');
end
end

function changeHUThreshold(fig,value)
if ~isgraphics(fig) || getappdata(fig,'HUThresholdBusy'),return;end
b=getappdata(fig,'SimulationBase');
controls=getappdata(fig,'HUThresholdControls');
if ~b.has_original_ct_hu,return;end
oldValue=b.preview_threshold_HU;
if ~isscalar(value) || ~isreal(value) || ~isfinite(value) || ...
        value<controls.minimum || value>controls.maximum
    set(controls.edit,'String',sprintf('%.6g',oldValue));
    set(controls.slider,'Value',oldValue);
    set(controls.status,'String',sprintf('请输入 %.0f ～ %.0f 之间的有限 HU 数值。', ...
        controls.minimum,controls.maximum),'ForegroundColor',[.75 .1 .1]);
    return;
end
% One HU steps for the slider; values typed in the edit box keep decimals.
set(controls.slider,'Value',value);
set(controls.edit,'String',sprintf('%.6g',value));
if value==oldValue,return;end
setappdata(fig,'HUThresholdBusy',true);
set([controls.slider controls.edit],'Enable','off');
set(controls.status,'String',sprintf('正在按 %.6g HU 更新头骨，请稍候...',value), ...
    'ForegroundColor',[.15 .25 .65]);
cleanup=onCleanup(@()finishHUUpdate(fig));
drawnow nocallbacks;
try
    % Rebuild from original CT, not the previous mask, so lowering HU restores voxels.
    newMask=isfinite(b.ct_hu) & b.ct_hu>=value;
    assert(nnz(newMask)>300,'该阈值下骨候选体素太少，请降低 HU。');
    A=b.skull_alignment.ijk0_to_originalRAS_mm;
    target=b.skull_alignment.original_target_RAS_mm;
    centerCT=applyPoints(inv(A),target)+1;
    newMask=removeOutsideObjects(newMask,centerCT);
    assert(nnz(newMask)>300,'去除外部物体后骨体素太少，请降低 HU。');
    stride=b.preview_stride;
    meta=struct('D',A(1:3,1:3),'origin',A(1:3,4));
    fvOriginal=surfaceRAS(newMask(1:stride:end,1:stride:end,1:stride:end),meta,stride);
    st=getappdata(fig,'PoseCorrectionState');
    fv=fvOriginal;fv.vertices=applyPoints(st.currentT,fvOriginal.vertices);
catch ME
    set(controls.slider,'Value',oldValue);
    set(controls.edit,'String',sprintf('%.6g',oldValue));
    set(controls.status,'String',['更新失败，保留原阈值和原预览：' ME.message], ...
        'ForegroundColor',[.75 .1 .1]);
    fprintf(2,'HU update failed: %s\n',ME.message);
    return;
end
% Publish the matching mesh, full-resolution mask and threshold together.
if ~isgraphics(fig),return;end
d=getappdata(fig,'TemporalROI');
set(d.skull,'Faces',fv.faces,'Vertices',fv.vertices,'ButtonDownFcn',[]);
d.fv=fv;
b.skull_mask=newMask;
b.preview_threshold_HU=value;
b.segmentation_source=sprintf('CT NRRD threshold >= %.6g HU',value);
st.originalSkullVertices=fvOriginal.vertices;
setappdata(fig,'SimulationBase',b);
setappdata(fig,'TemporalROI',d);
setappdata(fig,'PoseCorrectionState',st);
setappdata(d.axes,'SkullBounds',[min(fv.vertices,[],1);max(fv.vertices,[],1)]);
% Mesh face indices and picked surface points become stale after thresholding.
delete(findall(d.axes,'Tag','TemporalRegionOverlay'));
if isappdata(fig,'SelectedTemporalROI'),rmappdata(fig,'SelectedTemporalROI');end
setappdata(fig,'PendingPick',[]);
setappdata(fig,'DragState',[]);
set(getappdata(fig,'ConfirmButton'),'Enable','off');
resumeRotate(fig);
title(d.axes,{sprintf('Skull threshold: %.6g HU | %d voxels',value,nnz(newMask)), ...
    '阈值已更新：按 1. Pick / change point 重新选择颞窗点'},'Interpreter','none');
set(controls.status,'String',sprintf('当前 %.6g HU；%d 个骨体素。已刷新，请重新选点。', ...
    value,nnz(newMask)),'ForegroundColor',[0 .35 .15]);
fprintf('Preview HU updated: %.6g; skull voxels: %d. Pick a new point before saving.\n', ...
    value,nnz(newMask));
drawnow nocallbacks;
end

function finishHUUpdate(fig)
if ~isgraphics(fig),return;end
setappdata(fig,'HUThresholdBusy',false);
controls=getappdata(fig,'HUThresholdControls');
if ~isempty(controls)
    if isgraphics(controls.slider),set(controls.slider,'Enable','on');end
    if isgraphics(controls.edit),set(controls.edit,'Enable','on');end
end
end

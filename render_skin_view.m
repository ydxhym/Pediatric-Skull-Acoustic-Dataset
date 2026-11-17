function render_skin_view(nrrdFile,pngFile,az,el)
% RENDER_SKIN_VIEW Save a skin-surface picture of a CT volume.
% MATLAB R2022b+ with Medical Imaging Toolbox (medicalVolume).
% Skin surface = isosurface at -300 HU; the camera is set with view(az,el).
% Usage:
%   render_skin_view('E:\zx\reface_export\10_mask123\10_CT_deFaced_mask123.nrrd')
%   render_skin_view(nrrdFile,pngFile,-146,20)

if nargin<4 || isempty(el),el=20;end
if nargin<3 || isempty(az),az=-146;end
nrrdFile=char(nrrdFile);
if nargin<2 || isempty(pngFile)
    [folder,stem]=fileparts(nrrdFile);
    pngFile=fullfile(folder,sprintf('%s_skin_az%d_el%d.png',stem,az,el));
end
assert(isfile(nrrdFile),'NRRD not found: %s',nrrdFile);

mv=medicalVolume(nrrdFile);
V=single(mv.Voxels);
sp=mv.VoxelSpacing;
% Halve x/y to keep the surface small; spacing grows the same way.
V=reducevolume(V,[2 2 1]);sp=sp.*[2 2 1];
fv=isosurface(V,-300);
assert(~isempty(fv.vertices),'No skin surface at -300 HU.');

fig=figure('Color','w','Visible','off');
cleanup=onCleanup(@()close(fig));
patch(fv,'FaceColor',[0.9 0.75 0.65],'EdgeColor','none');
% isosurface x = array dimension 2, y = dimension 1.
daspect(1./sp([2 1 3]));axis tight off;
view(az,el);camlight headlight;lighting gouraud;
exportgraphics(fig,pngFile,'Resolution',200);
fprintf('Saved: %s\n',pngFile);
end

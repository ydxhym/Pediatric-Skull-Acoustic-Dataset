function report = deface_annotation_mat(inputMat,defacedNrrd,checkOnly,outputMat)
% DEFACE_ANNOTATION_MAT Put a defaced CT (mri_reface or deface_compare_batch)
% into an annotated <id>_CT.mat.
% MATLAB R2022b. No re-annotation: entry/target points are kept as they are.
%   <id>_CT.mat + <id>_CT_deFaced.nrrd  ->  <id>_CT_deFaced.mat
% The defaced NRRD must be on the SAME voxel grid as the annotated CT
% (the batch writes it with CopyInformation from <id>_CT.nrrd).
% checkOnly=true (default) only prints the checks and writes nothing.
% Changes in simulation_input when checkOnly=false:
%   ct_hu        -> defaced HU (same class, same grid)
%   skull_mask   -> re-thresholded at preview_threshold_HU, only where the CT changed
%   roi          -> keeps only the picked temporal patch; the full skull mesh
%                   (with facial bones) is dropped. Face indices are remapped.
%   ct_source_file -> the defaced NRRD; deface_info -> what was replaced
% If the replaced region touches the thalamus, the picked temporal patch, or
% the entry->target line, nothing is written: checkOnly returns report.passed
% = false, and the write mode stops with an error.
% The original MAT is never modified.
% Usage:
%   deface_annotation_mat('E:\...\13\13_CT.mat','E:\...\13_CT_deFaced.nrrd')        % check
%   deface_annotation_mat('E:\...\13\13_CT.mat','E:\...\13_CT_deFaced.nrrd',false)  % write

if nargin<3 || isempty(checkOnly),checkOnly=true;end
inputMat=char(inputMat);defacedNrrd=char(defacedNrrd);
if nargin<4 || isempty(outputMat)
    [folder,stem]=fileparts(inputMat);
    outputMat=fullfile(folder,[stem '_deFaced.mat']);
end
outputMat=char(outputMat);
assert(isfile(inputMat),'MAT not found: %s',inputMat);
assert(isfile(defacedNrrd),'Defaced NRRD not found: %s',defacedNrrd);
assert(~strcmpi(inputMat,outputMat),'Output must differ from the original MAT.');

fprintf('Reading %s\n',inputMat);
S=load(inputMat,'simulation_input');
assert(isfield(S,'simulation_input'),'MAT 中缺少 simulation_input。');
d=S.simulation_input;clear S;
needed={'ct_hu','skull_mask','thalamus_mask','same_grid','preview_threshold_HU', ...
    'skull_alignment','original_entry_RAS_mm','original_target_RAS_mm','roi'};
for q=1:numel(needed)
    assert(isfield(d,needed{q}),'缺少 simulation_input.%s',needed{q});
end
assert(isfield(d,'has_original_ct_hu') && d.has_original_ct_hu, ...
    'This MAT was made from a binary skull mask, not CT HU; nothing to deface.');
thr=double(d.preview_threshold_HU);
assert(isscalar(thr) && isfinite(thr),'preview_threshold_HU is invalid.');

% ---- 1. same voxel grid as the annotated CT (original RAS frame) ----
fprintf('Reading %s\n',defacedNrrd);
[V,m]=readNRRD(defacedNrrd);
A=double(d.skull_alignment.ijk0_to_originalRAS_mm);
assert(isequal(size(V),size(d.ct_hu)), ...
    'Size differs: NRRD %s vs ct_hu %s. Wrong case?',mat2str(size(V)),mat2str(size(d.ct_hu)));
dD=max(abs(m.D(:)-reshape(A(1:3,1:3),[],1)));dO=max(abs(m.origin(:)-A(1:3,4)));
assert(dD<1e-4 && dO<1e-3, ...
    'Spacing/direction (%.2g) or origin (%.2g mm) differ from the annotated CT. Wrong case or file?',dD,dO);
fprintf('[1] Grid: same size %s; max direction diff %.2g, origin diff %.2g mm.\n', ...
    mat2str(size(V)),dD,dO);

% ---- 2. amount of change ----
old=d.ct_hu;
new=cast(V,class(old));clear V;
changed=old~=new;
nChanged=nnz(changed);
assert(nChanged>0,'Defaced NRRD is identical to ct_hu; was it really defaced?');
assert(nChanged<0.3*numel(old), ...
    '%.1f%% of voxels differ; this does not look like the same case.',100*nChanged/numel(old));
bone=old>=thr;
fprintf('[2] Changed voxels: %d (%.2f%%); changed bone (>= %.6g HU): %d (%.2f%% of bone).\n', ...
    nChanged,100*nChanged/numel(old),thr,nnz(changed&bone),100*nnz(changed&bone)/max(1,nnz(bone)));

% ---- 3. the annotation must be outside the replaced region ----
if d.same_grid
    nThal=nnz(changed & logical(d.thalamus_mask));
else
    nThal=NaN;
    warning('Thalamus mask is on a different grid; thalamus overlap was not checked.');
end
entry=double(d.original_entry_RAS_mm(:)).';
target=double(d.original_target_RAS_mm(:)).';
changedIdx=find(changed);
[i,j,k]=ind2sub(size(changed),changedIdx);
P=([i j k]-1)*A(1:3,1:3).'+A(1:3,4).';clear i j k;
dEntry=sqrt(sum((P-entry).^2,2));
distEntry=min(dEntry);
distTarget=sqrt(min(sum((P-target).^2,2)));clear P;
radius=20;
if isfield(d.roi,'radius_mm'),radius=double(d.roi.radius_mm);end
% What was replaced near the entry: air noise only, or real tissue?
nearIdx=changedIdx(dEntry<=radius);clear dEntry changedIdx;
oldNear=double(old(nearIdx));newNear=double(new(nearIdx));
nearAir=nnz(oldNear<-500);
nearSoft=nnz(oldNear>=-500 & oldNear<thr);
nearBone=nnz(oldNear>=thr);
nearMedianDiff=0;
if ~isempty(nearIdx),nearMedianDiff=median(abs(newNear-oldNear));end
clear nearIdx oldNear newNear;
steps=0:0.25:norm(target-entry);
pts=entry+steps(:)*(target-entry)/norm(target-entry);
ijk=round((A\[pts.';ones(1,numel(steps))]).'+1);
ijk=ijk(:,1:3);
inside=all(ijk>=1 & ijk<=size(changed),2);
idx=sub2ind(size(changed),ijk(inside,1),ijk(inside,2),ijk(inside,3));
nLine=nnz(changed(idx));
fprintf('[3] Changed voxels inside thalamus: %g; on entry->target line: %d.\n',nThal,nLine);
fprintf('    Nearest changed voxel: %.1f mm from entry (patch radius %.1f mm), %.1f mm from target.\n', ...
    distEntry,radius,distTarget);
fprintf('    Changed within %.1f mm of entry: air %d, soft tissue %d, bone %d; median |HU change| %.0f.\n', ...
    radius,nearAir,nearSoft,nearBone,nearMedianDiff);
ok=~(nThal>0) && nLine==0 && distEntry>radius;

report=struct('inputMat',inputMat,'defacedNrrd',defacedNrrd,'outputMat','', ...
    'changedVoxels',nChanged,'changedBoneVoxels',nnz(changed&bone), ...
    'changedBonePercent',100*nnz(changed&bone)/max(1,nnz(bone)), ...
    'thalamusOverlap',nThal,'lineOverlap',nLine,'entryDistance_mm',distEntry, ...
    'targetDistance_mm',distTarget,'patchRadius_mm',radius, ...
    'nearEntryAir',nearAir,'nearEntrySoft',nearSoft,'nearEntryBone',nearBone, ...
    'nearEntryMedianAbsHU',nearMedianDiff,'passed',ok);
if ~ok
    message=sprintf(['Replaced region touches the annotation (thalamus %g, line %d, ' ...
        'entry %.1f mm <= %.1f mm). Re-annotate this case on the defaced CT.'], ...
        nThal,nLine,distEntry,radius);
    if checkOnly
        fprintf('    FAILED: %s\n',message);
        return;
    end
    error('%s',message);
end
fprintf('    PASSED: thalamus, entry patch and entry->target line are untouched.\n');
if checkOnly
    fprintf('Check only; nothing written.\n');
    return;
end

% ---- 4. replace HU and the skull mask inside the changed region only ----
d.ct_hu=new;clear new old bone;
skull=logical(d.skull_mask);
skull(changed)=d.ct_hu(changed)>=thr;
d.skull_mask=skull;clear skull;

% ---- 5. keep only the picked temporal patch of the skull mesh ----
faces=d.roi.selectedFaces;
nVertices=size(d.roi.vertices_RAS_mm,1);
assert(all(faces(:)>=1 & faces(:)<=nVertices),'roi.selectedFaces index outside vertices_RAS_mm.');
used=unique(double(faces(:)));
map=zeros(nVertices,1);
map(used)=1:numel(used);
d.roi.vertices_RAS_mm=d.roi.vertices_RAS_mm(used,:);
d.roi.selectedFaces=cast(reshape(map(double(faces)),size(faces)),class(faces));
d.roi.face_index_base=1;
fprintf('[4] ROI mesh: %d -> %d vertices (picked temporal patch only).\n',nVertices,numel(used));

d.ct_source_file=defacedNrrd;
d.deface_info=struct('method','ct_hu replaced by the defaced NRRD below', ...
    'source_mat',inputMat,'defaced_nrrd',defacedNrrd, ...
    'created_local',char(datetime('now','Format','yyyy-MM-dd HH:mm:ss')), ...
    'changed_voxels',nChanged,'changed_fraction',nChanged/numel(changed), ...
    'nearest_change_to_entry_mm',distEntry,'nearest_change_to_target_mm',distTarget, ...
    'roi_mesh','Full skull mesh removed; only the picked temporal patch kept.', ...
    'note','Entry/target from the original annotation; only the defaced voxels differ.');
simulation_input=d;clear d changed;

tmp=[tempname(fileparts(outputMat)) '.mat'];
cleanup=onCleanup(@()deleteTemporary(tmp));
fprintf('Saving %s ...\n',outputMat);drawnow;
save(tmp,'simulation_input','-v7.3');
[okMove,msg]=movefile(tmp,outputMat,'f');
if ~okMove,error('Cannot finalize output: %s',msg);end
report.outputMat=outputMat;
fprintf('Saved: %s\n',outputMat);
end

function deleteTemporary(filename)
if exist(filename,'file'),delete(filename);end
end

function [V,m] = readNRRD(filename)
% Same reader as view_ct_temporal_region.m.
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
assert(str2double(h.dimension)==3,'Only scalar 3-D NRRD is supported.');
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
    error('Unsupported encoding: %s.',enc);
end
assert(numel(data)==prod(m.sizes),'Data length does not match NRRD sizes.');
V=reshape(data,m.sizes);
clear c;
end

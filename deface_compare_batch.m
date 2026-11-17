function T = deface_compare_batch(rootDir,opts)
% DEFACE_COMPARE_BATCH Make several defaced CT NRRDs per case for comparison.
% MATLAB R2022b + Image Processing Toolbox. Original files are never modified.
% Input per case:  rootDir\<id>\<id>_CT.nrrd  and  rootDir\<id>\<id>_CT.mat
%                  (the annotation gives entry/target, used for the protected zone)
% Output per case: <outDir>\<id>\<id>_CT_<method>.nrrd and <id>_CT_<method>.png
% Methods (opts.methods):
%   'cut'    - removes the front cutDepthMM of non-bone tissue in the face zone
%              (nose, lips, eyelids); bone and intracranial tissue are kept.
%   'smooth' - flattens the face: the head mask is opened then closed with a
%              ball of flattenRadiusMM (on an isoMM grid), so the nose and lips
%              are shaved off and the eye sockets filled. In the face zone,
%              non-bone tissue outside that envelope becomes air, air inside it
%              becomes soft tissue. Dense voxels (>= boneHU) within skinLayerMM
%              (in-plane) of the skin surface are edited the same way, so a thin
%              bright rim on the skin (edge artefact, shield) is removed too.
%              Deeper bone and intracranial tissue are kept.
%   'reface' - mri_reface output from opts.refaceDir\<id>\<id>_CT_deFaced.nrrd,
%              with original voxels restored inside the protected zone.
% Face zone (head-upright frame from the annotation's ct_geometry, relative to
% the thalamus target): more than faceAnteriorMM in front of it and below
% faceTopMM above it.
% Protected zone, never changed: a cylinder of beamRadiusMM along the
% entry->target line (extended beamBackMM outwards and beamPostMM past the
% target) and a sphere of entryRadiusMM around the entry point.
% A CSV log in outDir has one row per case and method.
% Example:
%   opts=struct('refaceDir','\\wsl.localhost\VirtualHumanModel\root\reface_batch\out', ...
%               'ids',{{'10','13'}});
%   deface_compare_batch('E:\zx\颅骨筛选\颅骨筛选\丘脑位置',opts)

if nargin<2,opts=struct();end
v=struct('methods',{{'cut','smooth','reface'}},'refaceDir','', ...
    'outDir',fullfile(char(rootDir),'deface_compare'),'ids',{{}}, ...
    'faceAnteriorMM',30,'faceTopMM',0,'cutDepthMM',12,'flattenRadiusMM',15,'isoMM',1,'skinLayerMM',1.5, ...
    'entryRadiusMM',30,'beamRadiusMM',25,'beamBackMM',40,'beamPostMM',20, ...
    'boneHU',200,'airHU',-1000,'softHU',40,'render',true,'overwrite',false);
fields=fieldnames(v);
for k=1:numel(fields)
    if ~isfield(opts,fields{k}),opts.(fields{k})=v.(fields{k});end
end
rootDir=char(rootDir);outDir=char(opts.outDir);
assert(isfolder(rootDir),'Root folder not found: %s',rootDir);
if ~isfolder(outDir),mkdir(outDir);end
opts.methods=cellstr(opts.methods);
assert(all(ismember(opts.methods,{'cut','smooth','reface'})),'Unknown method in opts.methods.');

if isempty(opts.ids)
    d=dir(rootDir);d=d([d.isdir] & ~startsWith({d.name},'.'));ids={d.name};
else
    ids=cellstr(string(opts.ids));
end
ids=ids(cellfun(@(id)isfile(fullfile(rootDir,id,[id '_CT.nrrd'])),ids));
[~,order]=sort(str2double(ids));ids=ids(order);
fprintf('Cases with <id>_CT.nrrd: %d. Output: %s\n',numel(ids),outDir);

stamp=char(datetime('now','Format','yyyyMMdd_HHmmss'));
logPath=fullfile(outDir,['deface_compare_log_' stamp '.csv']);
T=table('Size',[0 9],'VariableTypes',{'string','string','string','double','double', ...
    'double','double','string','string'},'VariableNames',{'ID','Method','Status', ...
    'ChangedVoxels','ChangedBoneVoxels','ProtectedChanged','FaceZoneProtected','File','Message'});
for k=1:numel(ids)
    id=ids{k};
    fprintf('\n===== [%d/%d] Case %s =====\n',k,numel(ids),id);
    try
        rows=processCase(id,fullfile(rootDir,id),fullfile(outDir,id),opts);
    catch ME
        rows=table(string(id),"all","Failed",NaN,NaN,NaN,NaN,"",string(ME.message), ...
            'VariableNames',T.Properties.VariableNames);
        fprintf(2,'Case %s failed: %s\n',id,ME.message);
    end
    T=[T;rows]; %#ok<AGROW>
    writetable(T,logPath,'Encoding','UTF-8');
end
fprintf('\nDone. Saved %d, skipped %d, failed %d. Log: %s\n',nnz(T.Status=="Saved"), ...
    nnz(startsWith(T.Status,"Skipped")),nnz(T.Status=="Failed"),logPath);
end

function rows=processCase(id,caseDir,caseOut,opts)
ctFile=fullfile(caseDir,[id '_CT.nrrd']);
matFile=fullfile(caseDir,[id '_CT.mat']);
assert(isfile(matFile),'No annotation %s_CT.mat; the protected zone needs entry/target.',id);
outFiles=cellfun(@(mt)fullfile(caseOut,[id '_CT_' mt '.nrrd']),opts.methods,'UniformOutput',false);
todo=opts.overwrite | ~cellfun(@isfile,outFiles);
rows=table('Size',[0 9],'VariableTypes',{'string','string','string','double','double', ...
    'double','double','string','string'},'VariableNames',{'ID','Method','Status', ...
    'ChangedVoxels','ChangedBoneVoxels','ProtectedChanged','FaceZoneProtected','File','Message'});
for q=find(~todo)
    rows(end+1,:)={string(id),string(opts.methods{q}),"Skipped (exists)",NaN,NaN,NaN,NaN, ...
        string(outFiles{q}),""}; %#ok<AGROW>
end
if ~any(todo),return;end

[orig,m,h]=readNRRD(ctFile);
assert(isa(orig,'float') || intmin(class(orig))<0,'CT NRRD type %s cannot store air HU.',class(orig));
S=load(matFile,'simulation_input');d=S.simulation_input;clear S;
A=double(d.skull_alignment.ijk0_to_originalRAS_mm);
assert(isequal(size(orig),size(d.ct_hu)) && max(abs(m.D(:)-reshape(A(1:3,1:3),[],1)))<1e-4 ...
    && max(abs(m.origin(:)-A(1:3,4)))<1e-3,'%s_CT.nrrd and %s_CT.mat are on different grids.',id,id);
entry=double(d.original_entry_RAS_mm(:));target=double(d.original_target_RAS_mm(:));
% The face zone uses the head-upright frame saved by the viewer, so a tilted
% head is handled; the protected zone stays in the original frame.
Aal=double(d.ct_geometry.ijk0_to_RAS_mm);targetAl=double(d.target_RAS_mm(:));
clear d;

% ---- masks (all on the original voxel grid) ----
sz=size(orig);sp=sqrt(sum(m.D.^2,1));
bone=orig>=opts.boneHU;
head=largestComponent(orig>-300);
for k=1:sz(3),head(:,:,k)=imfill(head(:,:,k),'holes');end
zone=false(sz);protect=false(sz);intracranial=false(sz);aRel=zeros(sz,'single');
u=(target-entry)/norm(target-entry);
a0=entry-opts.beamBackMM*u;L=norm(target-entry)+opts.beamBackMM+opts.beamPostMM;
[I,J]=ndgrid(0:sz(1)-1,0:sz(2)-1);
for k=1:sz(3)
    ijk=[I(:) J(:) repmat(k-1,numel(I),1)];
    P=ijk*m.D.'+m.origin(:).';
    Pal=ijk*Aal(1:3,1:3).'+Aal(1:3,4).';
    a=Pal(:,2)-targetAl(2);s=Pal(:,3)-targetAl(3);
    zone(:,:,k)=reshape(a>opts.faceAnteriorMM & s<opts.faceTopMM,sz(1),sz(2));
    aRel(:,:,k)=reshape(single(a),sz(1),sz(2));
    t=min(L,max(0,(P-a0.')*u));
    beam=sqrt(sum((P-(a0.'+t*u.')).^2,2))<=opts.beamRadiusMM;
    nearEntry=sqrt(sum((P-entry.').^2,2))<=opts.entryRadiusMM;
    protect(:,:,k)=reshape(beam|nearEntry,sz(1),sz(2));
    intracranial(:,:,k)=imfill(bone(:,:,k),'holes') & ~bone(:,:,k);
end
clear I J ijk P Pal a s t beam nearEntry;
editable=zone & ~bone & ~intracranial & ~protect;
zoneProtected=nnz(zone & head & protect);
fprintf('Face zone: %d head voxels, %d of them protected (kept).\n',nnz(zone&head),zoneProtected);

air=cast(opts.airHU,class(orig));soft=cast(opts.softHU,class(orig));
if ~isfolder(caseOut),mkdir(caseOut);end
for q=find(todo)
    method=opts.methods{q};
    try
        switch method
            case 'cut'
                out=orig;
                for k=1:sz(3)
                    front=aRel(:,:,k);front=front(zone(:,:,k) & head(:,:,k));
                    if isempty(front),continue;end
                    rm=editable(:,:,k) & head(:,:,k) & aRel(:,:,k)>max(front)-opts.cutDepthMM;
                    page=out(:,:,k);page(rm)=air;out(:,:,k)=page;
                end
            case 'smooth'
                envelope=flattenHead(head,sp,opts.flattenRadiusMM,opts.isoMM);
                % Skin layer measured in-plane at native resolution, so a thin
                % layer does not reach the skull under a thin child scalp.
                skin=false(sz);
                for k=1:sz(3)
                    skin(:,:,k)=head(:,:,k) & bwdist(~head(:,:,k))*sp(1)<=opts.skinLayerMM;
                end
                % Dense material in the skin layer (e.g. a shield or mask lying
                % on the face) keeps the face shape, so it is editable too.
                editableSkin=editable | (zone & bone & skin & ~intracranial & ~protect);
                out=orig;
                out(editableSkin & head & ~envelope)=air;
                out(editableSkin & ~head & envelope)=soft;
                out(editableSkin & bone & envelope)=soft;
                clear envelope skin editableSkin;
            case 'reface'
                assert(~isempty(opts.refaceDir),'opts.refaceDir is empty.');
                refFile=fullfile(char(opts.refaceDir),id,[id '_CT_deFaced.nrrd']);
                assert(isfile(refFile),'No mri_reface output: %s',refFile);
                [out,mr]=readNRRD(refFile);
                assert(isequal(size(out),sz) && max(abs(mr.D(:)-m.D(:)))<1e-4 && ...
                    max(abs(mr.origin(:)-m.origin(:)))<1e-3,'mri_reface output is on a different grid.');
                out=cast(out,class(orig));
                out(protect)=orig(protect);
        end
        changed=out~=orig;
        nProt=nnz(changed & protect);
        assert(nProt==0,'%d protected voxels changed.',nProt);
        writeNRRD(outFiles{q},out,h);
        if opts.render
            renderHead(out,m,strrep(outFiles{q},'.nrrd','.png'),sprintf('%s  %s',id,method));
        end
        rows(end+1,:)={string(id),string(method),"Saved",nnz(changed),nnz(changed&bone), ...
            nProt,zoneProtected,string(outFiles{q}),""}; %#ok<AGROW>
        fprintf('%-7s changed %d voxels (%d bone). Saved %s\n',method,nnz(changed), ...
            nnz(changed&bone),outFiles{q});
    catch ME
        rows(end+1,:)={string(id),string(method),"Failed",NaN,NaN,NaN,zoneProtected, ...
            "",string(ME.message)}; %#ok<AGROW>
        fprintf(2,'%-7s failed: %s\n',method,ME.message);
    end
    clear out changed;
end
end

function envelope=flattenHead(head,sp,radiusMM,isoMM)
% Opening then closing with a ball of radiusMM, on an isotropic isoMM grid:
% removes protrusions (nose, lips) and fills dents (eye sockets) narrower
% than the ball. Distance transforms make large balls fast.
sz=size(head);
isoSize=max(2,round(sz.*sp/isoMM));
M=imresize3(single(head),isoSize,'linear')>=0.5;
R=radiusMM/isoMM;
M=bwdist(bwdist(~M)>R)<=R;          % opening
M=bwdist(~(bwdist(M)<=R))>R;        % closing
envelope=imresize3(single(M),sz,'linear')>=0.5;
end

function mask=largestComponent(mask)
cc=bwconncomp(mask,6);
assert(cc.NumObjects>0,'No head tissue above -300 HU.');
[~,k]=max(cellfun(@numel,cc.PixelIdxList));
mask(:)=false;mask(cc.PixelIdxList{k})=true;
end

function renderHead(V,m,file,label)
% Skin surface (> -300 HU) at half resolution, front and left views.
step=2;
B=V(1:step:end,1:step:end,1:step:end)>-300;
padded=zeros(size(B)+2,'single');padded(2:end-1,2:end-1,2:end-1)=single(B);
fv=isosurface(padded,0.5);
if isempty(fv.vertices),return;end
fv.vertices=((fv.vertices(:,[2 1 3])-2)*step)*m.D.'+m.origin(:).';
if det(m.D)<0,fv.faces=fv.faces(:,[1 3 2]);end
fig=figure('Visible','off','Color','w','Position',[100 100 1200 600]);
cleanup=onCleanup(@()close(fig));
views={[180 0],'Front';[-90 0],'Left'};
for n=1:2
    ax=subplot(1,2,n,'Parent',fig);
    patch(ax,fv,'FaceColor',[0.85 0.85 0.85],'EdgeColor','none');
    axis(ax,'equal');axis(ax,'off');view(ax,views{n,1});camlight(ax,'headlight');lighting(ax,'gouraud');
    title(ax,sprintf('%s - %s',label,views{n,2}),'Interpreter','none');
end
exportgraphics(fig,file,'Resolution',120);
end

function writeNRRD(file,V,h)
% Gzip NRRD with the source header's space, directions and origin copied verbatim.
switch class(V)
    case 'int8',typ='signed char';case 'uint8',typ='uchar';
    case 'int16',typ='short';case 'uint16',typ='ushort';
    case 'int32',typ='int';case 'uint32',typ='uint';
    case 'single',typ='float';case 'double',typ='double';
    otherwise,error('Unsupported output class: %s',class(V));
end
folder=tempname;mkdir(folder);cleanFolder=onCleanup(@()rmdir(folder,'s'));
raw=fullfile(folder,'payload.raw');
fid=fopen(raw,'w','ieee-le');assert(fid>=0,'Cannot write temporary data.');
fwrite(fid,V,class(V));fclose(fid);
gz=gzip(raw,folder);
fid=fopen(gz{1},'r');payload=fread(fid,Inf,'*uint8');fclose(fid);
header=sprintf(['NRRD0004\n# Defaced copy; geometry copied from the source NRRD\n' ...
    'type: %s\ndimension: 3\nspace: %s\nsizes: %d %d %d\nspace directions: %s\n' ...
    'kinds: domain domain domain\nendian: little\nencoding: gzip\nspace origin: %s\n'], ...
    typ,h.space,size(V),h.space_directions,h.space_origin);
if isfield(h,'space_units'),header=[header sprintf('space units: %s\n',h.space_units)];end
header=[header newline];
tmp=[file '.tmp'];
fid=fopen(tmp,'w');assert(fid>=0,'Cannot write %s',tmp);
fwrite(fid,header,'char');fwrite(fid,payload,'uint8');fclose(fid);
[ok,msg]=movefile(tmp,file,'f');
if ~ok,error('Cannot finalize %s: %s',file,msg);end
end

function [V,m,h] = readNRRD(filename)
% Same reader as view_ct_temporal_region.m; also returns the raw header.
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

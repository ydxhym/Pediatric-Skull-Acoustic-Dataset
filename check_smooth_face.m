function T = check_smooth_face(rootDir,outDir,opts)
% CHECK_SMOOTH_FACE Find cases whose face was left (mostly) untouched by smooth.
% MATLAB R2022b + Image Processing Toolbox. Read-only: writes one CSV only.
% Input per case: rootDir\<id>\<id>_CT.nrrd, rootDir\<id>\<id>_CT.mat and
%                 outDir\<id>\<id>_CT_smooth.nrrd
% The face zone is taken in the head-upright (aligned) frame saved in the
% annotation (ct_geometry), so a tilted head is still judged correctly:
% more than faceAnteriorMM in front of the thalamus target and below it.
% Per case it reports:
%   TiltDeg        angle between the upright and the scanner head-foot axes
%   FaceSurface    skin-surface voxels (> -300 HU) in that face zone
%   ChangedPct     % of those skin voxels that smooth changed
%   AnnotatedOn    the CT file the annotation was made on (ct_source_file)
% Flag = true when FaceSurface >= minFaceSurface and ChangedPct < minChangedPct.
% Output: outDir\check_smooth_face_<time>.csv, flagged cases first.
% Example:
%   T = check_smooth_face('E:\zx\颅骨筛选\颅骨筛选\丘脑位置','E:\zx\deface_compare');

if nargin<3,opts=struct();end
v=struct('faceAnteriorMM',30,'faceTopMM',0,'minFaceSurface',2000,'minChangedPct',20,'ids',{{}});
fields=fieldnames(v);
for k=1:numel(fields)
    if ~isfield(opts,fields{k}),opts.(fields{k})=v.(fields{k});end
end
rootDir=char(rootDir);outDir=char(outDir);
if isempty(opts.ids)
    d=dir(outDir);d=d([d.isdir] & ~startsWith({d.name},'.'));ids={d.name};
else
    ids=cellstr(string(opts.ids));
end
ids=ids(cellfun(@(id)isfile(fullfile(outDir,id,[id '_CT_smooth.nrrd'])) && ...
    isfile(fullfile(rootDir,id,[id '_CT.nrrd'])) && isfile(fullfile(rootDir,id,[id '_CT.mat'])),ids));
[~,order]=sort(str2double(ids));ids=ids(order);
fprintf('Cases to check: %d\n',numel(ids));

T=table('Size',[0 7],'VariableTypes',{'string','double','double','double','logical','string','string'}, ...
    'VariableNames',{'ID','TiltDeg','FaceSurface','ChangedPct','Flag','AnnotatedOn','Message'});
for k=1:numel(ids)
    id=ids{k};
    try
        [orig,m]=readNRRD(fullfile(rootDir,id,[id '_CT.nrrd']));
        sm=readNRRD(fullfile(outDir,id,[id '_CT_smooth.nrrd']));
        assert(isequal(size(sm),size(orig)),'smooth NRRD size differs.');
        S=load(fullfile(rootDir,id,[id '_CT.mat']),'simulation_input');d=S.simulation_input;clear S;
        Aal=double(d.ct_geometry.ijk0_to_RAS_mm);
        Aor=double(d.skull_alignment.ijk0_to_originalRAS_mm);
        assert(max(abs(m.D(:)-reshape(Aor(1:3,1:3),[],1)))<1e-4,'CT NRRD and MAT grids differ.');
        target=double(d.target_RAS_mm(:));       % aligned frame
        source="";
        if isfield(d,'ct_source_file'),source=string(d.ct_source_file);end
        R=Aal(1:3,1:3)/Aor(1:3,1:3);            % original -> aligned rotation
        tilt=acosd(max(-1,min(1,R(3,3))));
        clear d;

        head=largestComponent(orig>-300);
        skin=head & ~imerode(head,ones(3,3,3));
        clear head;
        sz=size(orig);zone=false(sz);
        [I,J]=ndgrid(0:sz(1)-1,0:sz(2)-1);
        for p=1:sz(3)
            P=[I(:) J(:) repmat(p-1,numel(I),1)]*Aal(1:3,1:3).'+Aal(1:3,4).';
            zone(:,:,p)=reshape(P(:,2)-target(2)>opts.faceAnteriorMM & ...
                P(:,3)-target(3)<opts.faceTopMM,sz(1),sz(2));
        end
        face=skin & zone;
        nFace=nnz(face);
        pct=100*nnz(face & orig~=sm)/max(1,nFace);
        flag=nFace>=opts.minFaceSurface && pct<opts.minChangedPct;
        T(end+1,:)={string(id),tilt,nFace,pct,flag,source,""}; %#ok<AGROW>
        fprintf('%-5s tilt %5.1f deg | face skin %7d | changed %5.1f%% %s\n', ...
            id,tilt,nFace,pct,repmat('<-- CHECK',1,flag));
    catch ME
        T(end+1,:)={string(id),NaN,NaN,NaN,false,"",string(ME.message)}; %#ok<AGROW>
        fprintf(2,'%s: %s\n',id,ME.message);
    end
end
T=sortrows(T,{'Flag','ChangedPct'},{'descend','ascend'});
csv=fullfile(outDir,['check_smooth_face_' char(datetime('now','Format','yyyyMMdd_HHmmss')) '.csv']);
writetable(T,csv,'Encoding','UTF-8');
fprintf('\nFlagged: %d of %d. Saved %s\n',nnz(T.Flag),height(T),csv);
end

function mask=largestComponent(mask)
cc=bwconncomp(mask,6);
assert(cc.NumObjects>0,'No head tissue above -300 HU.');
[~,k]=max(cellfun(@numel,cc.PixelIdxList));
mask(:)=false;mask(cc.PixelIdxList{k})=true;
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

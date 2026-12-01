function logTable = batch_view_ct_temporal_region(rootDir,caseIDs,overwriteExisting,previewOptions)
% BATCH_VIEW_CT_TEMPORAL_REGION Review and select an entry point case by case.
% MATLAB R2022b. Put view_ct_temporal_region.m in the same folder/on path.
% Usage:
%   batch_view_ct_temporal_region          % uses DEFAULT_ROOT / DEFAULT_CASES below
%   logTable = batch_view_ct_temporal_region('D:\颅骨数据集\丘脑位置');
%   logTable = batch_view_ct_temporal_region('D:\颅骨数据集\丘脑位置',1:10);
%   logTable = batch_view_ct_temporal_region('D:\颅骨数据集\丘脑位置',[1 3 5],true);
%
% Expected tree (one case per folder):
%   rootDir\1\1_CT.nrrd
%   rootDir\1\Left_Thalamus_CT_Resampled.nrrd
%   rootDir\2\2_CT.nrrd
%   rootDir\2\Left_Thalamus_CT_Resampled.nrrd
% NRRD inputs may also be in subfolders, excluding generated output folders.
% Default: prefer <id>_CT.nrrd/.nhdr; otherwise require one CT/skull candidate.
% Thalamus: require one candidate whose name contains thalamus or 丘脑,
% excluding names containing right or 右. Ambiguous inputs are logged/skipped.
%
% Optional exact/wildcard filename patterns; {id} means the case folder name:
%   opts = struct('ctPattern','{id}_skull.nrrd', ...
%                 'maskPattern','Left_Thalamus_CT_Resampled.nrrd','stride',1);
%   batch_view_ct_temporal_region(rootDir,[],false,opts);
% ctPattern/maskPattern select files; other options pass to the viewer.
%
% Each case still requires manual picking and Confirm + save.
% Skip case or closing a case window skips that case and continues.
% Ctrl+C in the Command Window stops the batch. Completed rows are checkpointed.
% Existing MAT files are skipped by default; true permits replacement.
% Final output is in the case folder: <id>\<CT-or-skull-stem>.mat (e.g. 1\1_CT.mat)
% After a case is saved, its old simulation_inputs folder and old
% *simulation*input*.mat files in the case folder are deleted.
% Skipped/failed cases are left untouched.
% A timestamped CSV log is written under rootDir after every processed case.

% ===== 默认设置（未传入参数时弹窗选择目录，默认处理全部数字病例目录） =====
DEFAULT_ROOT='';                                  % 留空则在未传参时弹窗选择总目录
DEFAULT_CASES=[];                                 % [] = 处理全部存在的病例目录；可显式传入如 1:10
DEFAULT_THRESHOLD_HU=300;                         % 打开时的骨阈值 HU，窗口里仍可调
% =========================================================================

if nargin<4 || isempty(previewOptions),previewOptions=struct();end
if isstruct(previewOptions) && ~isfield(previewOptions,'thresholdHU')
    previewOptions.thresholdHU=DEFAULT_THRESHOLD_HU;
end
if nargin<3 || isempty(overwriteExisting),overwriteExisting=false;end
if nargin<2,caseIDs=DEFAULT_CASES;end
if nargin<1 || isempty(rootDir)
    if isfolder(DEFAULT_ROOT)
        rootDir=DEFAULT_ROOT;
    else
        rootDir=uigetdir(pwd,'选择包含各病例子文件夹的总目录');
        if isequal(rootDir,0),logTable=table();return;end
    end
end
rootDir=char(rootDir);
assert(isfolder(rootDir),'Root folder not found: %s',rootDir);
validateattributes(overwriteExisting,{'logical','numeric'},{'scalar'});
assert(isstruct(previewOptions)&&isscalar(previewOptions),'previewOptions must be a scalar struct.');
assert(exist('view_ct_temporal_region','file')==2, ...
    'Put view_ct_temporal_region.m in the same folder and add that folder to the MATLAB path.');

if isempty(caseIDs)
    d=dir(rootDir);d=d([d.isdir]);names=string({d.name}).';
    names=names(~startsWith(names,'.'));
    names=names(~ismember(lower(names),["simulation_inputs","results","output","outputs"]));
    numbers=str2double(names);
    if any(isfinite(numbers))
        % Dataset uses integer case folders; ignore unrelated folders.
        names=names(isfinite(numbers));
        [~,order]=sort(str2double(names));names=names(order);
    else
        names=sort(names);
    end
else
    if isnumeric(caseIDs)
        validateattributes(caseIDs,{'numeric'},{'vector','integer','finite','positive'});
    end
    names=string(caseIDs(:));
    assert(all(~ismissing(names) & strlength(strtrim(names))>0),'Empty case ID.');
    assert(all(~contains(names,["/","\"])) && all(names~="." & names~=".."), ...
        'caseIDs must contain folder names, not paths.');
    names=unique(names,'stable');
end
n=numel(names);assert(n>0,'No case folders found under %s.',rootDir);
logTable=table(names,repmat("NotProcessed",n,1),strings(n,1),strings(n,1), ...
    strings(n,1),strings(n,1),strings(n,1), ...
    'VariableNames',{'CaseID','Status','CTFile','MaskFile','OutputFile','Message','FinishedAt'});
stamp=char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'));
logPath=fullfile(rootDir,['batch_temporal_log_' stamp '.csv']);
fprintf('\nCases: %d. Existing outputs skipped: %d\n',n,~logical(overwriteExisting));
fprintf('Log: %s\n',logPath);
fprintf('Each case: pick point -> Confirm + save; Skip case/close -> next case.\n');

for k=1:n
    fprintf('\n========== [%d/%d] Case %s ==========\n',k,n,char(names(k)));
    try
        caseDir=fullfile(rootDir,char(names(k)));
        assert(isfolder(caseDir),'Case folder missing: %s',caseDir);
        files=collectInputs(caseDir);
        ctFile=chooseInput(files,names(k),previewOptions,'ctPattern','ct');
        logTable.CTFile(k)=string(ctFile);
        [parent,stem]=fileparts(ctFile);
        expected=fullfile(caseDir,[stem '.mat']);
        logTable.OutputFile(k)=string(expected);
        if isfile(expected) && ~overwriteExisting
            logTable.Status(k)="Existing";
            logTable.Message(k)="Output already exists; skipped without opening the viewer.";
        else
            maskFile=chooseInput(files,names(k),previewOptions,'maskPattern','mask');
            assert(~strcmpi(ctFile,maskFile),'CT/skull and thalamus resolved to the same file.');
            logTable.MaskFile(k)=string(maskFile);
            % true invokes the viewer's uiwait/confirm/skip workflow.
            result=view_ct_temporal_region(ctFile,maskFile,true,previewOptions);
            logTable.Status(k)=string(result.status);
            logTable.Message(k)=string(result.message);
            if strcmp(result.status,'Saved')
                % Move the new MAT into the case folder, then remove old results.
                [ok,msg]=movefile(result.file,expected,'f');
                if ~ok,error('Cannot move %s to %s: %s',result.file,expected,msg);end
                removeOldResults(caseDir,parent,expected);
                fprintf('Saved: %s\n',expected);
            end
        end
    catch ME
        logTable.Status(k)="Failed";
        logTable.Message(k)=string(ME.message);
        fprintf(2,'Case %s: %s\n',char(names(k)),ME.message);
    end
    logTable.FinishedAt(k)=string(datetime('now','Format','yyyy-MM-dd HH:mm:ss'));
    checkpointLog(logTable,logPath);
    fprintf('Case %s: %s\n',char(names(k)),char(logTable.Status(k)));
    drawnow;
end
fprintf('\nDone. Saved=%d; Existing=%d; Skipped=%d; Failed=%d\n', ...
    nnz(logTable.Status=="Saved"),nnz(logTable.Status=="Existing"), ...
    nnz(logTable.Status=="Skipped"),nnz(logTable.Status=="Failed"));
fprintf('Log: %s\n',logPath);
end

function files=collectInputs(caseDir)
a=dir(fullfile(caseDir,'**','*.nrrd'));
b=dir(fullfile(caseDir,'**','*.nhdr'));
d=[a;b];files=strings(0,1);
for j=1:numel(d)
    if d(j).isdir,continue;end
    full=fullfile(d(j).folder,d(j).name);
    rel=strrep(full(numel(caseDir)+1:end),'\','/');
    if ~isempty(regexpi(rel,'/(simulation_inputs|results|output|outputs)/','once')),continue;end
    files(end+1,1)=string(full); %#ok<AGROW>
end
files=unique(files,'stable');
assert(~isempty(files),'No input NRRD/NHDR files found in %s.',caseDir);
end

function selected=chooseInput(files,id,opts,field,kind)
[~,stems,exts]=cellfun(@fileparts,cellstr(files),'UniformOutput',false);
basenames=string(stems)+string(exts);
isThalamus=contains(lower(basenames),'thalamus') | contains(basenames,'丘脑');
if isfield(opts,field) && ~isempty(opts.(field))
    pattern=replace(string(opts.(field)),"{id}",id);
    assert(isscalar(pattern),'%s must be a single filename pattern.',field);
    expression=['^' regexptranslate('wildcard',char(pattern)) '$'];
    hits=~cellfun('isempty',regexpi(cellstr(basenames),expression,'once'));
elseif strcmp(kind,'ct')
    hits=strcmpi(basenames,id+"_CT.nrrd") | strcmpi(basenames,id+"_CT.nhdr");
    if ~any(hits)
        hits=~isThalamus & (contains(lower(basenames),'skull') | ...
            contains(basenames,'颅骨') | contains(lower(basenames),'ct'));
    end
else
    hits=isThalamus & ~contains(lower(basenames),'right') & ~contains(basenames,'右');
end
indices=find(hits);
assert(~isempty(indices),'No %s input found. Set previewOptions.%s to its filename.',kind,field);
if numel(indices)>1
    error('Ambiguous %s inputs: %s. Set previewOptions.%s to one exact filename.', ...
        kind,strjoin(cellstr(files(indices)),' | '),field);
end
selected=char(files(indices));
end

function checkpointLog(T,logPath)
folder=fileparts(logPath);tmp=[tempname(folder) '.csv'];
cleanup=onCleanup(@()removeTemporaryLog(tmp));
try
    writetable(T,tmp,'Encoding','UTF-8');
    [ok,msg]=movefile(tmp,logPath,'f');
    if ~ok,error('BatchLog:WriteFailed','%s',msg);end
catch ME
    warning('BatchLog:CheckpointFailed', ...
        'Could not update CSV log: %s. Results remain in the returned table.',ME.message);
end
end

function removeOldResults(caseDir,ctDir,keepFile)
folders=unique({fullfile(caseDir,'simulation_inputs'),fullfile(ctDir,'simulation_inputs')});
for j=1:numel(folders)
    if isfolder(folders{j})
        [ok,msg]=rmdir(folders{j},'s');
        if ~ok,warning('Cannot delete %s: %s',folders{j},msg);end
    end
end
old=dir(fullfile(caseDir,'*simulation*input*.mat'));
for j=1:numel(old)
    file=fullfile(old(j).folder,old(j).name);
    if ~strcmpi(file,keepFile),delete(file);end
end
end

function removeTemporaryLog(file)
if isfile(file),delete(file);end
end


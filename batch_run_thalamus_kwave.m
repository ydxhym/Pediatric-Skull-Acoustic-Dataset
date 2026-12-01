function logTable = batch_run_thalamus_kwave(rootDir,caseIDs,overwriteExisting,backend)
% BATCH_RUN_THALAMUS_KWAVE Run run_thalamus_kwave_from_medium case by case.
% MATLAB R2022b+, k-Wave on the path. Put run_thalamus_kwave_from_medium.m
% in the same folder/on path.
% Usage:
%   batch_run_thalamus_kwave              % uses the defaults below
%   logTable = batch_run_thalamus_kwave([],1:50);
%   logTable = batch_run_thalamus_kwave([],163:9999,false,'CPU');
%
% Supports BOTH directory layouts automatically:
%   1. Published CASE layout:
%      rootDir/CASE_<id>/SEGMENTATION/ACOUSTIC_MEDIUM.MAT
%      (with sibling CASE_<id>/RECONSTRUCTION/CT_VOLUME.MAT)
%   2. Internal numeric layout:
%      rootDir/<id>/model_heatmap_Aubry_only/<id>_CT_aubry_simulation_medium.mat
% Output per case: kwave_results/<basename>/<run time>/ beside the medium MAT.
% Runs unattended: no geometry confirmation, no dialogs.
% Overwrite: the new run is made first; only after it succeeds are the case's
% older kwave_results run folders deleted (published SIMULATION/ files are never
% deleted). A failed run leaves old results intact.
% Without overwrite, a case that already has SIMULATION_RESULTS.MAT or results.mat
% is skipped.
% A case whose linked annotation MAT is missing is skipped (NoInput) instead
% of letting the simulation open a file dialog.
% Ctrl+C in the Command Window stops the batch. Completed rows are checkpointed.

% ===== 默认设置（未传入参数时弹窗选择目录，默认处理全部数字病例目录） =====
DEFAULT_ROOT='';                                  % 留空则在未传参时弹窗选择总目录
DEFAULT_CASES=[];                                 % 序号范围，如 1:50；[] = 全部
DEFAULT_OVERWRITE=true;                           % true = 覆盖已有仿真结果
DEFAULT_BACKEND='GPU';                            % 'GPU' 或 'CPU'
% =========================================================================

if nargin<4 || isempty(backend),backend=DEFAULT_BACKEND;end
if nargin<3 || isempty(overwriteExisting),overwriteExisting=DEFAULT_OVERWRITE;end
if nargin<2,caseIDs=DEFAULT_CASES;end
if nargin<1 || isempty(rootDir)
    if ~isempty(DEFAULT_ROOT) && isfolder(DEFAULT_ROOT)
        rootDir=DEFAULT_ROOT;
    else
        rootDir=uigetdir(pwd,'选择包含各病例子文件夹的总目录');
        if isequal(rootDir,0),logTable=table();return;end
    end
end
rootDir=char(rootDir);
assert(isfolder(rootDir),'Root folder not found: %s',rootDir);
validateattributes(overwriteExisting,{'logical','numeric'},{'scalar'});
assert(exist('run_thalamus_kwave_from_medium','file')==2, ...
    'Put run_thalamus_kwave_from_medium.m in the same folder and add that folder to the MATLAB path.');

d=dir(rootDir);d=d([d.isdir]);allNames=string({d.name}).';
allNames=allNames(~ismember(allNames,[".",".."]));
isCase=cellfun(@(s)~isempty(regexp(s,'^CASE_(\d+)$','ignorecase','once')),cellstr(allNames));
isNum=isfinite(str2double(allNames));
publishedLayout=any(isCase) && ~any(isNum);
if publishedLayout
    names=allNames(isCase);
    nums=cellfun(@(s)str2double(regexp(s,'^CASE_(\d+)$','ignorecase','tokens','once')),cellstr(names));
else
    names=allNames(isNum);
    nums=str2double(names);
end
[~,order]=sort(nums);names=names(order);nums=nums(order);
if ~isempty(caseIDs)
    if isnumeric(caseIDs)
        keep=ismember(nums,double(caseIDs));
    else
        req=upper(string(caseIDs(:)));
        keep=ismember(upper(names),req) | ismember("CASE_"+string(nums),req);
    end
    names=names(keep);
end
n=numel(names);assert(n>0,'No case folders found under %s.',rootDir);
logTable=table(names,repmat("NotProcessed",n,1),nan(n,1),strings(n,1),strings(n,1), ...
    strings(n,1),strings(n,1), ...
    'VariableNames',{'CaseID','Status','Minutes','MediumFile','RunDir','Message','FinishedAt'});
stamp=char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'));
logPath=fullfile(rootDir,['batch_kwave_log_' stamp '.csv']);
fprintf('\nCases: %d (publishedLayout=%d). Backend: %s. Overwrite existing: %d\n', ...
    n,publishedLayout,backend,logical(overwriteExisting));
fprintf('Log: %s\n',logPath);

for k=1:n
    fprintf('\n========== [%d/%d] Case %s ==========\n',k,n,char(names(k)));
    before=findall(groot,'Type','figure');
    timer=tic;
    try
        caseDir=fullfile(rootDir,char(names(k)));
        if publishedLayout
            mediumParent=fullfile(caseDir,'SEGMENTATION');
            media=dir(fullfile(mediumParent,'ACOUSTIC_MEDIUM.MAT'));
            if isempty(media),media=dir(fullfile(mediumParent,'*_aubry_simulation_medium.mat'));end
        else
            mediumParent=fullfile(caseDir,'model_heatmap_Aubry_only');
            media=dir(fullfile(mediumParent,'*_aubry_simulation_medium.mat'));
        end
        if isempty(media)
            logTable.Status(k)="NoMedium";
            logTable.Message(k)="No acoustic medium MAT found in "+string(mediumParent);
        else
            assert(isscalar(media),'Several acoustic medium MAT files in %s.',mediumParent);
            mediumFile=fullfile(mediumParent,media.name);
            logTable.MediumFile(k)=string(mediumFile);
            info=whos('-file',mediumFile);
            embeddedInput=ismember('simulation_input',{info.name});
            linked='';
            if ismember('source_input_mat',{info.name})
                S=load(mediumFile,'source_input_mat');linked=char(S.source_input_mat);
            end
            hasLinked=embeddedInput || hasResolvableInput(mediumFile,linked);
            oldRuns=listRunDirs(mediumParent);
            hasResults=any(cellfun(@(f)isfile(fullfile(f,'results.mat')),oldRuns));
            if publishedLayout && isfile(fullfile(caseDir,'SIMULATION','SIMULATION_RESULTS.MAT'))
                hasResults=true;
            end
            if ~hasLinked
                logTable.Status(k)="NoInput";
                logTable.Message(k)="Linked annotation MAT not found: "+string(linked);
            elseif hasResults && ~overwriteExisting
                logTable.Status(k)="Existing";
                logTable.Message(k)="Simulation results already exist; skipped.";
            else
                runDir=run_thalamus_kwave_from_medium(mediumFile,backend,false);
                assert(~isempty(runDir) && isfile(fullfile(runDir,'results.mat')), ...
                    'Simulation finished without results.mat.');
                logTable.RunDir(k)=string(runDir);
                logTable.Status(k)="Saved";
                if overwriteExisting
                    removeOldRuns(oldRuns,runDir);
                end
            end
        end
    catch ME
        logTable.Status(k)="Failed";
        logTable.Message(k)=string(ME.message);
        fprintf(2,'Case %s: %s\n',char(names(k)),ME.message);
        if strcmpi(backend,'GPU')
            % Free GPU memory left by a failed run before the next case.
            try,reset(gpuDevice);catch,end
        end
    end
    opened=findall(groot,'Type','figure');opened=opened(~ismember(opened,before));
    if ~isempty(opened),close(opened);end
    logTable.Minutes(k)=toc(timer)/60;
    logTable.FinishedAt(k)=string(datetime('now','Format','yyyy-MM-dd HH:mm:ss'));
    checkpointLog(logTable,logPath);
    fprintf('Case %s: %s (%.1f min)\n',char(names(k)),char(logTable.Status(k)),logTable.Minutes(k));
    drawnow;
end
fprintf('\nDone. Saved=%d; Existing=%d; Failed=%d; NoMedium=%d; NoInput=%d\n', ...
    nnz(logTable.Status=="Saved"),nnz(logTable.Status=="Existing"), ...
    nnz(logTable.Status=="Failed"),nnz(logTable.Status=="NoMedium"), ...
    nnz(logTable.Status=="NoInput"));
fprintf('Log: %s\n',logPath);
end

function tf=hasResolvableInput(mediumFile,linked)
tf=false;
if isempty(linked),return;end
if isfile(linked),tf=true;return;end
normPath=strrep(strrep(linked,'\',filesep),'/',filesep);
[~,base,ext]=fileparts(normPath);
expectedName=[base ext];
parent=fileparts(mediumFile);
caseRoot=fileparts(parent);
datasetRoot=fileparts(caseRoot);
checks={fullfile(parent,normPath),fullfile(caseRoot,normPath), ...
    fullfile(datasetRoot,normPath),fullfile(caseRoot,'RECONSTRUCTION',expectedName), ...
    fullfile(caseRoot,'RECONSTRUCTION','CT_VOLUME.MAT'), ...
    fullfile(parent,expectedName),fullfile(caseRoot,expectedName), ...
    fullfile(datasetRoot,expectedName)};
tf=any(cellfun(@isfile,checks));
end

function runs=listRunDirs(aubryDir)
% Run folders are kwave_results\<input name>\<run time>.
runs={};
names=dir(fullfile(aubryDir,'kwave_results'));
names=names([names.isdir] & ~ismember({names.name},{'.','..'}));
for j=1:numel(names)
    sub=dir(fullfile(names(j).folder,names(j).name));
    sub=sub([sub.isdir] & ~ismember({sub.name},{'.','..'}));
    for q=1:numel(sub)
        runs{end+1}=fullfile(sub(q).folder,sub(q).name); %#ok<AGROW>
    end
end
end

function removeOldRuns(oldRuns,keepDir)
% Delete earlier run folders, then any input-name folder left empty
% (including old *_CT_simulation_input folders).
parents={};
for j=1:numel(oldRuns)
    if strcmpi(oldRuns{j},keepDir),continue;end
    [ok,msg]=rmdir(oldRuns{j},'s');
    if ~ok,warning('Cannot delete old run %s: %s',oldRuns{j},msg);end
    parents{end+1}=fileparts(oldRuns{j}); %#ok<AGROW>
end
for parent=unique(parents)
    rest=dir(parent{1});
    if all(ismember({rest.name},{'.','..'})),rmdir(parent{1});end
end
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

function removeTemporaryLog(file)
if isfile(file),delete(file);end
end

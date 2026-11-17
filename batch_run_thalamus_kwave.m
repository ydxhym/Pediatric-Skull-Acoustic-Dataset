function logTable = batch_run_thalamus_kwave(rootDir,caseIDs,overwriteExisting,backend)
% BATCH_RUN_THALAMUS_KWAVE Run run_thalamus_kwave_from_medium case by case.
% MATLAB R2022b+, k-Wave on the path. Put run_thalamus_kwave_from_medium.m
% in the same folder/on path.
% Usage:
%   batch_run_thalamus_kwave              % uses the defaults below
%   logTable = batch_run_thalamus_kwave([],1:50);
%   logTable = batch_run_thalamus_kwave([],163:9999,false,'CPU');
%
% Input per case: rootDir\<id>\model_heatmap_Aubry_only\<id>_CT_aubry_simulation_medium.mat
% Output per case: ...\model_heatmap_Aubry_only\kwave_results\<id>_CT\<run time>\
% Runs unattended: no geometry confirmation, no dialogs.
% Overwrite: the new run is made first; only after it succeeds are the case's
% older kwave_results run folders deleted. A failed run leaves old results.
% Without overwrite, a case that already has a results.mat is skipped.
% A case whose linked annotation MAT is missing is skipped (NoInput) instead
% of letting the simulation open a file dialog.
% Ctrl+C in the Command Window stops the batch. Completed rows are checkpointed.

% ===== 直接运行时的默认设置（在这里改） =====
DEFAULT_ROOT='E:\zx\颅骨筛选\颅骨筛选\丘脑位置';   % 总目录
DEFAULT_CASES=143:160;                                 % 序号范围，如 1:50 或 163:9999；[] = 全部
DEFAULT_OVERWRITE=true;                           % true = 覆盖已有仿真结果
DEFAULT_BACKEND='GPU';                            % 'GPU' 或 'CPU'
% =========================================

if nargin<4 || isempty(backend),backend=DEFAULT_BACKEND;end
if nargin<3 || isempty(overwriteExisting),overwriteExisting=DEFAULT_OVERWRITE;end
if nargin<2,caseIDs=DEFAULT_CASES;end
if nargin<1 || isempty(rootDir),rootDir=DEFAULT_ROOT;end
rootDir=char(rootDir);
assert(isfolder(rootDir),'Root folder not found: %s',rootDir);
validateattributes(overwriteExisting,{'logical','numeric'},{'scalar'});
assert(exist('run_thalamus_kwave_from_medium','file')==2, ...
    'Put run_thalamus_kwave_from_medium.m in the same folder and add that folder to the MATLAB path.');

d=dir(rootDir);d=d([d.isdir]);names=string({d.name}).';
names=names(isfinite(str2double(names)));
[~,order]=sort(str2double(names));names=names(order);
if ~isempty(caseIDs)
    % Keep only existing case folders in the requested range, e.g. 163:9999 = 163 to the end.
    names=names(ismember(str2double(names),double(caseIDs)));
end
n=numel(names);assert(n>0,'No case folders found under %s.',rootDir);
logTable=table(names,repmat("NotProcessed",n,1),nan(n,1),strings(n,1),strings(n,1), ...
    strings(n,1),strings(n,1), ...
    'VariableNames',{'CaseID','Status','Minutes','MediumFile','RunDir','Message','FinishedAt'});
stamp=char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'));
logPath=fullfile(rootDir,['batch_kwave_log_' stamp '.csv']);
fprintf('\nCases: %d. Backend: %s. Overwrite existing: %d\n',n,backend,logical(overwriteExisting));
fprintf('Log: %s\n',logPath);

for k=1:n
    fprintf('\n========== [%d/%d] Case %s ==========\n',k,n,char(names(k)));
    before=findall(groot,'Type','figure');
    timer=tic;
    try
        aubryDir=fullfile(rootDir,char(names(k)),'model_heatmap_Aubry_only');
        media=dir(fullfile(aubryDir,'*_aubry_simulation_medium.mat'));
        if isempty(media)
            logTable.Status(k)="NoMedium";
            logTable.Message(k)="No *_aubry_simulation_medium.mat; run the Aubry step first.";
        else
            assert(isscalar(media),'Several *_aubry_simulation_medium.mat files in %s.',aubryDir);
            mediumFile=fullfile(aubryDir,media.name);
            logTable.MediumFile(k)=string(mediumFile);
            info=whos('-file',mediumFile);
            linked='';
            if ismember('source_input_mat',{info.name})
                S=load(mediumFile,'source_input_mat');linked=char(S.source_input_mat);
            end
            oldRuns=listRunDirs(aubryDir);
            hasResults=any(cellfun(@(f)isfile(fullfile(f,'results.mat')),oldRuns));
            if ~isempty(linked) && ~isfile(linked)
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

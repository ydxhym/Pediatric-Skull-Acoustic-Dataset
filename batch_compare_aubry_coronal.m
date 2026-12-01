function logTable = batch_compare_aubry_coronal(rootDir,caseIDs,overwriteExisting,manualCount,reuseExistingHU)
% BATCH_COMPARE_AUBRY_CORONAL Run compare_aubry_coronal case by case.
% MATLAB R2022b+. Put compare_aubry_coronal.m in the same folder/on path.
% Usage:
%   batch_compare_aubry_coronal            % uses DEFAULT_ROOT / DEFAULT_CASES below
%   logTable = batch_compare_aubry_coronal('E:\...\丘脑位置',1:10);
%   logTable = batch_compare_aubry_coronal([],163:9999);   % 163 to the last folder
%   logTable = batch_compare_aubry_coronal([],[3 5 7],true);
%   logTable = batch_compare_aubry_coronal([],1:31,false,0);   % fully automatic
%   logTable = batch_compare_aubry_coronal([],[],true,0,true); % redo all, same HU as before
%
% reuseExistingHU=true: a case that already has *_aubry_simulation_medium.mat
% is re-run with its saved threshold_HU and dense_bone_HU (no dialogs), so
% only the segmentation cleanup changes. Cases without one run as usual.
% Input per case: rootDir\<id>\<id>_CT.mat
%   (saved by batch_view_ct_temporal_region).
% The first manualCount cases that actually run ask for the HU threshold and
% the dense-bone HU (Cancel skips that case). Later cases run unattended with
% the suggested threshold and the P99 dense-bone HU; a case whose threshold
% cannot be suggested is logged as Failed and needs a manual run.
% Ctrl+C in the Command Window stops the batch. Completed rows are checkpointed.
% Cases whose *_aubry_simulation_medium.mat already exists are re-run and
% overwritten by default (DEFAULT_OVERWRITE); false skips them.
% Cases that still have the old simulation_inputs folder were not re-annotated
% (their MAT may be the old annotation) and are skipped.
% Figures opened for a case are closed after the case; PNGs are already saved.
% After a case is saved, every older FILE in its model_heatmap_Aubry_only
% folder (outputs of earlier versions) is deleted; the kwave_results folder
% is kept. A failed or cancelled case keeps its old files.
% A timestamped CSV log is written under rootDir after every processed case.

% ===== 默认设置（未传入参数时弹窗选择目录，默认处理全部数字病例目录） =====
DEFAULT_ROOT='';                                  % 留空则在未传参时弹窗选择总目录
DEFAULT_CASES=[];                                 % 序号范围，如 1:50；只跑存在的文件夹；[] = 全部
DEFAULT_MANUAL_COUNT=0;                           % 前几例手动确认，之后自动；0 = 全自动
DEFAULT_OVERWRITE=true;                           % true = 覆盖已有结果
DEFAULT_REUSE_HU=false;                           % true = 已有介质的病例沿用其骨阈值和骨端点 HU
% =========================================================================

if nargin<5 || isempty(reuseExistingHU),reuseExistingHU=DEFAULT_REUSE_HU;end
if nargin<4 || isempty(manualCount),manualCount=DEFAULT_MANUAL_COUNT;end
if nargin<3 || isempty(overwriteExisting),overwriteExisting=DEFAULT_OVERWRITE;end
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
assert(exist('compare_aubry_coronal','file')==2, ...
    'Put compare_aubry_coronal.m in the same folder and add that folder to the MATLAB path.');

d=dir(rootDir);d=d([d.isdir]);names=string({d.name}).';
names=names(isfinite(str2double(names)));
[~,order]=sort(str2double(names));names=names(order);
if ~isempty(caseIDs)
    % Keep only existing case folders in the requested range, e.g. 163:9999 = 163 to the end.
    names=names(ismember(str2double(names),double(caseIDs)));
end
n=numel(names);assert(n>0,'No case folders found under %s.',rootDir);
logTable=table(names,repmat("NotProcessed",n,1),strings(n,1),nan(n,1),nan(n,1), ...
    strings(n,1),strings(n,1),strings(n,1),strings(n,1), ...
    'VariableNames',{'CaseID','Status','Mode','ThresholdHU','DenseBoneHU', ...
    'InputMAT','OutputFile','Message','FinishedAt'});
stamp=char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'));
logPath=fullfile(rootDir,['batch_aubry_log_' stamp '.csv']);
fprintf('\nCases: %d. Existing outputs skipped: %d\n',n,~logical(overwriteExisting));
fprintf('Log: %s\n',logPath);
fprintf('First %d run(s) ask for confirmation; the rest run automatically.\n',manualCount);
runs=0;

for k=1:n
    fprintf('\n========== [%d/%d] Case %s ==========\n',k,n,char(names(k)));
    before=findall(groot,'Type','figure');
    try
        caseDir=fullfile(rootDir,char(names(k)));
        assert(isfolder(caseDir),'Case folder missing: %s',caseDir);
        inputs=dir(fullfile(caseDir,'*_CT.mat'));
        if isempty(inputs)
            logTable.Status(k)="NoInput";
            logTable.Message(k)="No *_CT.mat in the case folder.";
        elseif isfolder(fullfile(caseDir,'simulation_inputs'))
            logTable.Status(k)="OldAnnotation";
            logTable.Message(k)="Old simulation_inputs folder still present; re-annotate first.";
        else
            assert(isscalar(inputs),'Several *_CT.mat files in %s.',caseDir);
            inputMat=fullfile(caseDir,inputs.name);
            logTable.InputMAT(k)=string(inputMat);
            [~,stem]=fileparts(inputMat);
            expected=fullfile(caseDir,'model_heatmap_Aubry_only',[stem '_aubry_simulation_medium.mat']);
            logTable.OutputFile(k)=string(expected);
            if isfile(expected) && ~overwriteExisting
                logTable.Status(k)="Existing";
                logTable.Message(k)="Output already exists; skipped.";
            else
                runStart=now;
                if reuseExistingHU && isfile(expected)
                    % Same HU as the existing medium; only the segmentation changes.
                    old=load(expected,'threshold_HU','dense_bone_HU');
                    logTable.Mode(k)="ReuseHU";
                    result=compare_aubry_coronal(inputMat,old.threshold_HU,old.dense_bone_HU,[],[],true);
                else
                    runs=runs+1;auto=runs>manualCount;
                    if auto,logTable.Mode(k)="Auto";else,logTable.Mode(k)="Manual";end
                    result=compare_aubry_coronal(inputMat,[],[],[],[],auto);
                end
                if isempty(result)
                    logTable.Status(k)="Skipped";
                    logTable.Message(k)="Cancelled in a dialog.";
                else
                    logTable.Status(k)="Saved";
                    logTable.ThresholdHU(k)=result.ThresholdHU;
                    logTable.DenseBoneHU(k)=result.DenseBoneEndmemberHU;
                    removed=removeOlderFiles(fullfile(caseDir,'model_heatmap_Aubry_only'),runStart);
                    logTable.Message(k)=sprintf("Removed %d old file(s).",removed);
                end
            end
        end
    catch ME
        logTable.Status(k)="Failed";
        logTable.Message(k)=string(ME.message);
        fprintf(2,'Case %s: %s\n',char(names(k)),ME.message);
    end
    opened=findall(groot,'Type','figure');opened=opened(~ismember(opened,before));
    if ~isempty(opened),close(opened);end
    logTable.FinishedAt(k)=string(datetime('now','Format','yyyy-MM-dd HH:mm:ss'));
    checkpointLog(logTable,logPath);
    fprintf('Case %s: %s\n',char(names(k)),char(logTable.Status(k)));
    drawnow;
end
fprintf('\nDone. Saved=%d; Existing=%d; Skipped=%d; Failed=%d; NoInput=%d; OldAnnotation=%d\n', ...
    nnz(logTable.Status=="Saved"),nnz(logTable.Status=="Existing"), ...
    nnz(logTable.Status=="Skipped"),nnz(logTable.Status=="Failed"), ...
    nnz(logTable.Status=="NoInput"),nnz(logTable.Status=="OldAnnotation"));
fprintf('Log: %s\n',logPath);
end

function removed=removeOlderFiles(folder,runStart)
% Files only (kwave_results and other folders stay); this run's files are newer.
files=dir(folder);files=files(~[files.isdir] & [files.datenum]<runStart);
for j=1:numel(files),delete(fullfile(folder,files(j).name));end
removed=numel(files);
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

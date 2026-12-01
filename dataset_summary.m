function T = dataset_summary(rootDir, totalCases)
% DATASET_SUMMARY 生成整个数据集的逐例统计表（含剔除原因、标注、复核、分割、仿真）。
%
% 【历史内部脚本用途说明 / Historical Internal Configuration Notice】
% 本脚本为数据集构建期间（内部数字编号阶段 1–260，发布为 CASE_1–CASE_209 之前）
% 用于跟踪处理进度与排除记录的内部盘点工具，并非直接面向最终公开的 METADATA.xlsx。
% 最终公开发布的 209 例独立儿童队列（CASE_1–CASE_209）与下方历史编号池的对应关系如下：
%   - 初始内部处理编号池：LEGACY_INTERNAL_TOTAL_CASES = 260（编号 1–260）
%   - SCREEN_OUT（初筛剔除）：3 例 [36 51 137]
%   - NO_ANNOTATION（颅骨有问题无法标注）：19 例
%   - DUPLICATE_GROUPS（CT 完全相同无法区分，整组删除）：9 组共 19 个编号
%   - REANNOTATE（原计划丘脑重标名单，共 20 例）：其中 10 例经人工重标后保留
%     （对应公开 METADATA.xlsx 中的 10 例 Manual annotation），其余 10 例
%     [65 96 101 105 107 121 123 167 204 248] 未纳入最终发布数据集
%   - 最终保留发布：260 - 3 - 19 - 19 - 10 = 209 例，按原数字编号升序映射为 CASE_1–CASE_209。
% 如需直接从最终公开发布的 METADATA.xlsx 自动汇总年龄、诊断（含 Others 合并规则）、
% CT 扫描参数、定位方法分布与元数据质检异常，请使用同目录下的 summarize_metadata.py。
%
% MATLAB R2022b。只读取文件，最后在总目录下写两个 CSV（Excel 可直接打开）：
%   _数据集统计_<时间>.csv       每个编号一行（1 到 totalCases）
%   _数据集统计_汇总_<时间>.csv  各类数量
% 仿真正在跑时也可以运行：只统计已经写出 results.mat 的仿真。
% 用法:
%   T = dataset_summary('/path/to/cases');
%   T = dataset_summary(rootDir, totalCases);  % 可显式覆盖历史默认上限

% ===== 原项目内部处理阶段的历史剔除记录与待办（外部复用请按自有数据修改） =====
LEGACY_INTERNAL_TOTAL_CASES=260;                          % 历史内部编号上限（非最终 209 例发布数）
SCREEN_OUT=[36 51 137];                                   % 转 CT 初筛时去掉（3 例）
NO_ANNOTATION=[1 4 5 7 8 18 20 25 29 35 44 53 56 91 117 119 136 158 177];   % 颅骨有问题，无法标注（19 例）
DUPLICATE_GROUPS={[139 145],[165 173],[197 202],[23 243],[231 235 245], ...
    [237 244],[251 252],[31 75],[52 61]};                 % CT 完全相同，人员无法区分，全部删除（9 组共 19 个编号）
REANNOTATE=[64 65 66 67 83 87 88 90 94 96 97 101 105 107 121 123 167 50 204 248];  % 历史待重标名单（20 例：10 例重标保留，10 例后续剔除）
CURRENT_GAP_MM=1;                                         % 当前仿真参数：换能器到颅骨距离
% =============================================================================

if nargin < 2 || isempty(totalCases)
    totalCases = LEGACY_INTERNAL_TOTAL_CASES;
end
validateattributes(totalCases,{'numeric'},{'scalar','integer','positive','finite'});
fprintf(['[提示] dataset_summary 为发布前内部编号池（默认 1–%d）的历史进度盘点脚本，\n' ...
         '       最终公开数据集为 209 例（CASE_1–CASE_209）；汇总 METADATA.xlsx 请运行 summarize_metadata.py。\n'], ...
         totalCases);

% 未输入路径时，弹窗选择数据集总目录
if nargin < 1 || isempty(rootDir)
    rootDir = uigetdir(pwd, '请选择数据集总目录（里面包含编号文件夹）');
    if isequal(rootDir, 0)
        fprintf('已取消选择。\n');
        T = table();
        return;
    end
end

rootDir = char(rootDir);
assert(isfolder(rootDir), '文件夹不存在：%s', rootDir);
duplicates = [DUPLICATE_GROUPS{:}];
% 复核记录
records=table();
pf=fullfile(rootDir,'_skull_review','review_mat_progress.mat');
if isfile(pf)
    P=load(pf,'records');records=P.records;
else
    fprintf(2,'没有找到复核进度文件，复核列留空：%s\n',pf);
end

n=totalCases;
ID=(1:n)';
Stage=strings(n,1);Reason=strings(n,1);FolderExists=false(n,1);Todo=strings(n,1);
AnnotationMAT=false(n,1);OriginalBackup=false(n,1);Deidentified=strings(n,1);
CT_NRRD=false(n,1);ThalamusNRRD=strings(n,1);
ReviewStatus=strings(n,1);ReviewHU=nan(n,1);ReviewNotes=strings(n,1);
MediumCount=zeros(n,1);MediumSource=strings(n,1);ThresholdHU=nan(n,1);
DenseBoneHU=nan(n,1);MediumTime=strings(n,1);
SimRuns=zeros(n,1);SimTime=strings(n,1);SimState=strings(n,1);
GapRequested=nan(n,1);GapMeasured=nan(n,1);CurvatureRadius=nan(n,1);
TargetPeakPa=nan(n,1);ThalamusMaxPa=nan(n,1);ThalamusMeanPa=nan(n,1);
PeakToTarget=nan(n,1);PeakNearBoundary=strings(n,1);Problems=strings(n,1);

fprintf('统计 %d 个编号...\n',n);
for k=1:n
    c=num2str(k);folder=fullfile(rootDir,c);
    FolderExists(k)=isfolder(folder);
    % ---- 剔除原因 ----
    if ismember(k,SCREEN_OUT)
        Stage(k)="初筛剔除";Reason(k)="转 CT 初筛时去掉";
    elseif ismember(k,NO_ANNOTATION)
        Stage(k)="标注剔除";Reason(k)="颅骨有问题，无法标注";
    elseif ismember(k,duplicates)
        g=DUPLICATE_GROUPS{cellfun(@(x)ismember(k,x),DUPLICATE_GROUPS)};
        Stage(k)="重复剔除";
        Reason(k)="与第 "+strjoin(string(setdiff(g,k)),"、")+" 例 CT 完全相同，人员无法区分，全部删除";
    elseif FolderExists(k)
        Stage(k)="保留";
    else
        Stage(k)="缺失";Reason(k)="文件夹不存在，原因未记录";
    end
    if Stage(k)~="保留" && FolderExists(k)
        Problems(k)=Problems(k)+"已剔除但文件夹仍在；";
    end
    if ismember(k,REANNOTATE),Todo(k)="丘脑需重新标注，之后重做分割和仿真";end
    if ~FolderExists(k),continue;end

    % ---- 标注 ----
    AnnotationMAT(k)=isfile(fullfile(folder,[c '_CT.mat']));
    OriginalBackup(k)=isfile(fullfile(folder,[c '_CT_original.mat']));
    CT_NRRD(k)=isfile(fullfile(folder,[c '_CT.nrrd']));
    if OriginalBackup(k)
        Deidentified(k)="是（smooth 版已改名为 _CT）";
    elseif isfile(fullfile(folder,[c '_CT_smooth.mat']))
        Deidentified(k)="有 smooth 但未改名";
    elseif AnnotationMAT(k)
        Deidentified(k)="否（只有原始 CT）";
    end
    nr=dir(fullfile(folder,'*.nrrd'));names=string({nr.name});
    th=names((contains(lower(names),"thalamus") | contains(names,"丘脑")) ...
        & ~contains(lower(names),"right") & ~contains(names,"右"));
    ThalamusNRRD(k)=strjoin(th,"; ");
    if Stage(k)=="保留"
        if ~AnnotationMAT(k),Problems(k)=Problems(k)+"缺标注 MAT；";end
        if isempty(th),Problems(k)=Problems(k)+"缺丘脑 NRRD；";end
        if numel(th)>1,Problems(k)=Problems(k)+"丘脑 NRRD 有多个；";end
    end

    % ---- 复核 ----
    if ~isempty(records)
        rows=find(records.CaseID==k);
        if ~isempty(rows)
            rel=string(records.RelativePath(rows));
            pick=rows(find(endsWith(rel,[c '_CT.mat']),1));
            if isempty(pick),pick=rows(1);end
            ReviewStatus(k)=string(records.Status(pick));
            if ismember('ReviewHU',records.Properties.VariableNames)
                ReviewHU(k)=double(records.ReviewHU(pick));
            end
            ReviewNotes(k)=string(records.Notes(pick));
        end
    end

    % ---- 分割（介质） ----
    aubry=fullfile(folder,'model_heatmap_Aubry_only');
    media=dir(fullfile(aubry,'*_aubry_simulation_medium.mat'));
    MediumCount(k)=numel(media);
    if numel(media)>1,Problems(k)=Problems(k)+"介质有多个；";end
    if numel(media)==1
        MediumTime(k)=fmtTime(media.datenum);
        try
            M=load(fullfile(aubry,media.name),'source_input_mat','threshold_HU','dense_bone_HU');
            ThresholdHU(k)=double(M.threshold_HU);DenseBoneHU(k)=double(M.dense_bone_HU);
            [~,b]=fileparts(strrep(strrep(char(M.source_input_mat),'\',filesep),'/',filesep));
            if endsWith(b,'_CT_original')
                MediumSource(k)="原始CT";
            elseif endsWith(b,'_CT_smooth') || endsWith(b,'_CT')
                MediumSource(k)="脱敏CT";
            else
                MediumSource(k)=string(b);
            end
        catch ME
            Problems(k)=Problems(k)+"介质读取失败："+string(ME.message)+"；";
        end
    elseif Stage(k)=="保留"
        Problems(k)=Problems(k)+"没有分割（介质）；";
    end

    % ---- 仿真 ----
    runs=dir(fullfile(aubry,'kwave_results','**','results.mat'));
    SimRuns(k)=numel(runs);
    if isempty(runs)
        SimState(k)="没有仿真";
    else
        [~,j]=max([runs.datenum]);
        SimTime(k)=fmtTime(runs(j).datenum);
        if numel(media)==1 && runs(j).datenum<media.datenum
            SimState(k)="仿真比分割旧，需重跑";
        else
            SimState(k)="有";
        end
        s=fullfile(runs(j).folder,'summary.txt');
        if isfile(s)
            txt=fileread(s);
            v=num(txt,'Requested / measured voxelized bone gap: (\S+) / (\S+) mm');
            GapRequested(k)=v(1);GapMeasured(k)=v(2);
            v=num(txt,'curvature radius: (\S+) mm');CurvatureRadius(k)=v(1);
            v=num(txt,'Target absolute transient peak: (\S+) Pa');TargetPeakPa(k)=v(1);
            v=num(txt,'Thalamus maximum / mean absolute transient peak: (\S+) / (\S+) Pa');
            ThalamusMaxPa(k)=v(1);ThalamusMeanPa(k)=v(2);
            v=num(txt,'Local peak distance to target: (\S+) mm');PeakToTarget(k)=v(1);
            v=num(txt,'Local peak near search boundary: (\S+)');
            if ~isnan(v(1)),PeakNearBoundary(k)=string(logical(v(1)));end
            if SimState(k)=="有" && ~isnan(GapRequested(k)) && abs(GapRequested(k)-CURRENT_GAP_MM)>1e-6
                SimState(k)=sprintf("旧参数（间距 %g mm），需重跑",GapRequested(k));
            end
        else
            Problems(k)=Problems(k)+"仿真缺 summary.txt；";
        end
    end
end

T=table(ID,Stage,Reason,FolderExists,Todo,AnnotationMAT,OriginalBackup,Deidentified, ...
    CT_NRRD,ThalamusNRRD,ReviewStatus,ReviewHU,ReviewNotes, ...
    MediumCount,MediumSource,ThresholdHU,DenseBoneHU,MediumTime, ...
    SimRuns,SimState,SimTime,GapRequested,GapMeasured,CurvatureRadius, ...
    TargetPeakPa,ThalamusMaxPa,ThalamusMeanPa,PeakToTarget,PeakNearBoundary,Problems);
T.Properties.VariableNames={'编号','阶段','剔除原因','文件夹存在','待办', ...
    '标注MAT','原始CT备份','已脱敏','CT_NRRD','丘脑NRRD', ...
    '复核结果','复核HU','复核备注', ...
    '介质数','介质来源','骨阈值HU','骨端点HU','介质时间', ...
    '仿真次数','仿真状态','最新仿真时间','要求间距mm','实际间距mm','曲率半径mm', ...
    '靶点峰值Pa','丘脑最大Pa','丘脑平均Pa','局部峰距靶点mm','峰值靠近搜索边界','问题'};

% ---- 汇总 ----
keep=Stage=="保留";
items={
    '原始编号总数',n
    '初筛剔除',nnz(Stage=="初筛剔除")
    '标注剔除（颅骨有问题）',nnz(Stage=="标注剔除")
    '重复剔除',nnz(Stage=="重复剔除")
    '缺失（原因未记录）',nnz(Stage=="缺失")
    '保留',nnz(keep)
    '保留中：丘脑需重新标注',nnz(keep & Todo~="")
    '保留中：有分割（介质）',nnz(keep & MediumCount==1)
    '保留中：没有分割',nnz(keep & MediumCount==0)
    '保留中：分割来自原始CT',nnz(keep & MediumSource=="原始CT")
    '保留中：仿真为当前参数且最新',nnz(keep & SimState=="有")
    '保留中：没有仿真',nnz(keep & SimState=="没有仿真")
    '保留中：仿真需重跑（旧参数或比分割旧）',nnz(keep & SimState~="有" & SimState~="没有仿真")
    '有问题记录的编号',nnz(Problems~="")};
S=cell2table(items,'VariableNames',{'项目','数量'});
disp(S);
showIDs('缺失（原因未记录）',ID(Stage=="缺失"));
showIDs('保留但没有分割',ID(keep & MediumCount==0));
showIDs('保留但没有仿真',ID(keep & SimState=="没有仿真"));
showIDs('保留但仿真需重跑',ID(keep & SimState~="有" & SimState~="没有仿真"));
showIDs('有问题记录',ID(Problems~=""));

stamp=char(datetime('now','Format','yyyyMMdd_HHmmss'));
f1=fullfile(rootDir,['_数据集统计_' stamp '.csv']);
f2=fullfile(rootDir,['_数据集统计_汇总_' stamp '.csv']);
writeCsvBom(T,f1);writeCsvBom(S,f2);
fprintf('\n逐例统计：%s\n汇总：%s\n',f1,f2);
end

function v=num(txt,pattern)
t=regexp(txt,pattern,'tokens','once');
if isempty(t),v=[NaN NaN];return;end
v=str2double(t);if isscalar(v),v=[v NaN];end
end

function s=fmtTime(d)
s=string(datetime(d,'ConvertFrom','datenum','Format','yyyy-MM-dd HH:mm'));
end

function showIDs(label,ids)
ids=ids(:)';
if isempty(ids)
    fprintf('%-20s 0 例\n',label);
else
    fprintf('%-20s %d 例：%s\n',label,numel(ids),strjoin(string(ids),' '));
end
end

function writeCsvBom(T,file)
tmp=[tempname '.csv'];
writetable(T,tmp,'Encoding','UTF-8');
fid=fopen(tmp,'r');b=fread(fid,Inf,'*uint8');fclose(fid);delete(tmp);
fid=fopen(file,'w');assert(fid>=0,'无法写入：%s',file);
fwrite(fid,[uint8([239;187;191]);b],'uint8');fclose(fid);
end

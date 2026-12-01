function report = update_acoustic_medium_source(datasetRoot, doApply, varargin)
% UPDATE_ACOUSTIC_MEDIUM_SOURCE 批量将 ACOUSTIC_MEDIUM.MAT 中的 CT 来源路径更新为相对路径。
%
% 适用目录结构：
%   <datasetRoot>\CASE_xx\SEGMENTATION\ACOUSTIC_MEDIUM.MAT
%   <datasetRoot>\CASE_xx\RECONSTRUCTION\CT_VOLUME.MAT
%
% 默认目标相对路径（以 datasetRoot 为基准，跨平台正斜杠）：
%   CASE_xx/RECONSTRUCTION/CT_VOLUME.MAT
%
% 用法（MATLAB 命令行）：
%   % 1. 先预检（只读，不修改任何文件，生成预览 CSV）：
%   R = update_acoustic_medium_source('/path/to/PEDIATRIC_SKULL_ACOUSTIC_DATASET');
%
%   % 2. 确认预览无误后，正式执行更新：
%   R = update_acoustic_medium_source('/path/to/PEDIATRIC_SKULL_ACOUSTIC_DATASET', true);
%
% 可选名称-值参数：
%   'UseBackslash'    - logical，默认 false。
%                       false: CASE_1/RECONSTRUCTION/CT_VOLUME.MAT（推荐，跨平台）
%                       true : CASE_1\RECONSTRUCTION\CT_VOLUME.MAT（Windows 反斜杠）
%   'IncludeRootName' - logical，默认 false。
%                       false: CASE_1/RECONSTRUCTION/CT_VOLUME.MAT
%                       true : PEDIATRIC_SKULL_ACOUSTIC_DATASET/CASE_1/RECONSTRUCTION/CT_VOLUME.MAT
%   'VarName'         - char/string，默认 'auto'。
%                       'auto' 会优先匹配 'source_input_mat'，其次匹配字符串类型的 'source'。
%                       也可手动指定变量名，例如 'source_input_mat' 或 'source'。
%   'ReportDir'       - char/string，默认在数据集同级目录创建 UPDATE_SOURCE_REPORTS，
%                       避免向数据集目录内写入额外文件。
%
% 说明：
%   - 针对 v7.3 (HDF5) MAT 文件，优先使用 matfile 原地更新单个变量，不重读大体积三维数组；
%     若遇非 v7.3 格式则自动回退到 save(..., '-append')。
%   - 每次写入后均自动回读校验变量类型、内容及变量清单完整性。

if nargin < 1 || isempty(datasetRoot)
    datasetRoot = uigetdir(pwd, 'Select the published dataset root folder (containing CASE_1..CASE_N)');
    if isequal(datasetRoot, 0)
        report = table();
        return;
    end
end
if nargin < 2 || isempty(doApply)
    doApply = false;
end

datasetRoot = stripTrailingSep(char(string(datasetRoot)));
assert(isfolder(datasetRoot), '数据集根目录不存在：%s', datasetRoot);

[parentDir, rootFolderName] = fileparts(datasetRoot);
if isempty(parentDir)
    defaultReportDir = fullfile(pwd, 'UPDATE_SOURCE_REPORTS');
else
    defaultReportDir = fullfile(parentDir, 'UPDATE_SOURCE_REPORTS');
end

p = inputParser;
p.FunctionName = mfilename;
addParameter(p, 'UseBackslash', false, @(x) islogical(x) && isscalar(x));
addParameter(p, 'IncludeRootName', false, @(x) islogical(x) && isscalar(x));
addParameter(p, 'VarName', 'auto', @(x) ischar(x) || (isstring(x) && isscalar(x)));
addParameter(p, 'ReportDir', defaultReportDir, @(x) ischar(x) || (isstring(x) && isscalar(x)));
parse(p, varargin{:});
opt = p.Results;
opt.VarName = char(string(opt.VarName));
opt.ReportDir = stripTrailingSep(char(string(opt.ReportDir)));

% 防止报告目录落在数据集目录内污染数据
if isSameOrSubpath(opt.ReportDir, datasetRoot)
    error('ReportDir 不能位于数据集目录内部：%s', opt.ReportDir);
end

if opt.UseBackslash
    sep = '\';
else
    sep = '/';
end

% 1. 扫描所有 CASE_xx 文件夹并按数字自然排序
entries = dir(datasetRoot);
entries = entries([entries.isdir]);
names = {entries.name};
names = names(~ismember(names, {'.', '..'}));

caseNames = {};
caseNums = [];
otherCaseLike = {};

for i = 1:numel(names)
    nm = names{i};
    tok = regexp(nm, '^CASE_(\d+)$', 'ignorecase', 'tokens', 'once');
    if ~isempty(tok)
        caseNames{end+1} = nm; %#ok<AGROW>
        caseNums(end+1) = str2double(tok{1}); %#ok<AGROW>
    elseif strncmpi(nm, 'CASE', 4)
        otherCaseLike{end+1} = nm; %#ok<AGROW>
    end
end

assert(~isempty(caseNames), '在 %s 下未找到任何 CASE_xx 文件夹。', datasetRoot);
[~, order] = sort(caseNums);
caseNames = caseNames(order);

modeLabel = '预检（只读，不修改文件）';
if doApply
    modeLabel = '正式更新（修改 MAT 文件并回读校验）';
end

fprintf('============================================================\n');
fprintf('模式      ：%s\n', modeLabel);
fprintf('数据集目录：%s\n', datasetRoot);
fprintf('发现 CASE ：%d 个（%s ~ %s）\n', numel(caseNames), caseNames{1}, caseNames{end});
fprintf('变量匹配  ：%s\n', opt.VarName);
fprintf('路径分隔符：%s（IncludeRootName=%d）\n', sep, opt.IncludeRootName);
fprintf('============================================================\n');

if ~isempty(otherCaseLike)
    fprintf(2, '提示：发现以下非标准命名的 CASE 文件夹，已忽略：%s\n', strjoin(otherCaseLike, ', '));
end

n = numel(caseNames);
CaseID = strings(n, 1);
VarNameCol = strings(n, 1);
OldValue = strings(n, 1);
NewValue = strings(n, 1);
Status = strings(n, 1);
Message = strings(n, 1);

for k = 1:n
    cName = caseNames{k};
    CaseID(k) = string(cName);
    caseDir = fullfile(datasetRoot, cName);

    mediumFile = fullfile(caseDir, 'SEGMENTATION', 'ACOUSTIC_MEDIUM.MAT');
    ctFile = fullfile(caseDir, 'RECONSTRUCTION', 'CT_VOLUME.MAT');

    if opt.IncludeRootName
        relParts = {rootFolderName, cName, 'RECONSTRUCTION', 'CT_VOLUME.MAT'};
    else
        relParts = {cName, 'RECONSTRUCTION', 'CT_VOLUME.MAT'};
    end
    targetRelPath = strjoin(relParts, sep);
    NewValue(k) = string(targetRelPath);

    if ~isfile(mediumFile)
        Status(k) = "MissingMedium";
        Message(k) = "缺少 SEGMENTATION/ACOUSTIC_MEDIUM.MAT";
        continue;
    end
    if ~isfile(ctFile)
        Status(k) = "MissingCT";
        Message(k) = "缺少 RECONSTRUCTION/CT_VOLUME.MAT，未写入悬空路径";
        continue;
    end

    % 2. 读取 MAT 变量清单（不加载三维大数组）
    try
        info = whos('-file', mediumFile);
    catch ME
        Status(k) = "ReadFailed";
        Message(k) = "无法读取 MAT 头信息：" + string(ME.message);
        continue;
    end

    [targetVar, findMsg] = resolveTargetVar(info, opt.VarName);
    if isempty(targetVar)
        Status(k) = "MissingVar";
        Message(k) = string(findMsg);
        continue;
    end
    VarNameCol(k) = string(targetVar);

    % 3. 读取目标变量的当前值
    try
        S = load(mediumFile, targetVar);
        oldRaw = S.(targetVar);
    catch ME
        Status(k) = "ReadFailed";
        Message(k) = "读取变量失败：" + string(ME.message);
        continue;
    end

    origClass = class(oldRaw);
    if ischar(oldRaw)
        if ~(isempty(oldRaw) || isrow(oldRaw))
            Status(k) = "InvalidOldValue";
            Message(k) = string(sprintf('变量 %s 为多行 char 数组，跳过', targetVar));
            continue;
        end
        oldStr = oldRaw;
        newTyped = char(targetRelPath);
    elseif isstring(oldRaw) && isscalar(oldRaw)
        oldStr = char(oldRaw);
        newTyped = string(targetRelPath);
    else
        Status(k) = "InvalidOldValue";
        Message(k) = string(sprintf('变量 %s 类型为 %s（非单个字符串），跳过', targetVar, origClass));
        continue;
    end
    OldValue(k) = string(oldStr);

    % 4. 判断是否已经一致
    if strcmp(oldStr, targetRelPath)
        Status(k) = "AlreadyUpdated";
        Message(k) = "已是目标相对路径，无需修改";
        continue;
    end

    if ~doApply
        Status(k) = "WillUpdate";
        Message(k) = "预检通过，待更新";
        continue;
    end

    % 5. 正式写入并立即回读校验
    varsBefore = sort({info.name});
    try
        writeMethod = writeSingleMatVar(mediumFile, targetVar, newTyped);

        % 回读校验
        verifyInfo = whos('-file', mediumFile);
        varsAfter = sort({verifyInfo.name});
        assert(isequal(varsBefore, varsAfter), '写入后变量列表发生变化');

        V = load(mediumFile, targetVar);
        verifyRaw = V.(targetVar);
        assert(strcmp(class(verifyRaw), origClass), ...
            '写入后变量类型变为 %s（原为 %s）', class(verifyRaw), origClass);
        assert(strcmp(char(verifyRaw), targetRelPath), ...
            '回读值不匹配：%s', char(verifyRaw));

        Status(k) = "Updated";
        Message(k) = "已更新并校验通过（" + string(writeMethod) + "）";
    catch ME
        Status(k) = "UpdateFailed";
        Message(k) = "更新或校验失败：" + string(ME.message);
        fprintf(2, '[失败] %s: %s\n', cName, ME.message);
    end

    if mod(k, 25) == 0 || k == n
        fprintf('进度：%d / %d（当前 %s：%s）\n', k, n, cName, Status(k));
    end
end

report = table(CaseID, VarNameCol, OldValue, NewValue, Status, Message, ...
    'VariableNames', {'CaseID', 'VarName', 'OldValue', 'NewValue', 'Status', 'Message'});

% 6. 保存带 UTF-8 BOM 的 CSV 报告（Excel 可直接打开无乱码）
if ~isfolder(opt.ReportDir)
    mkdir(opt.ReportDir);
end
stamp = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
if doApply
    prefix = 'update_source_apply_';
else
    prefix = 'update_source_preview_';
end
csvPath = fullfile(opt.ReportDir, [prefix stamp '.csv']);
writeCsvWithBom(report, csvPath);

% 7. 打印命令行汇总与样例
fprintf('\n==================== 汇总结果 ====================\n');
statuses = unique(Status, 'stable');
for i = 1:numel(statuses)
    st = statuses(i);
    fprintf('  %-16s : %d\n', st, nnz(Status == st));
end

sampleIdx = find(ismember(Status, ["WillUpdate", "Updated", "AlreadyUpdated"]));
if ~isempty(sampleIdx)
    showN = min(5, numel(sampleIdx));
    fprintf('\n前 %d 例路径对照：\n', showN);
    for i = 1:showN
        idx = sampleIdx(i);
        fprintf('  [%s] (%s)\n    原值：%s\n    新值：%s\n', ...
            CaseID(idx), VarNameCol(idx), OldValue(idx), NewValue(idx));
    end
end

badIdx = find(~ismember(Status, ["WillUpdate", "Updated", "AlreadyUpdated"]));
if ~isempty(badIdx)
    fprintf(2, '\n异常/跳过项（共 %d 例）：\n', numel(badIdx));
    for i = 1:numel(badIdx)
        idx = badIdx(i);
        fprintf(2, '  %s [%s]: %s\n', CaseID(idx), Status(idx), Message(idx));
    end
end

fprintf('\n详细 CSV 报告已保存：%s\n', csvPath);
if ~doApply
    fprintf('提示：当前为预检模式，未修改任何 MAT 文件。\n');
    fprintf('确认上述新值格式和报告无误后，请运行：\n');
    fprintf('  update_acoustic_medium_source(''%s'', true)\n', datasetRoot);
end
fprintf('==================================================\n');
end

% ---------------------- 辅助函数 ----------------------

function [varName, msg] = resolveTargetVar(info, requested)
names = {info.name};
classes = {info.class};
varName = '';
msg = '';

if ~strcmpi(requested, 'auto')
    idx = find(strcmp(names, requested), 1);
    if isempty(idx)
        msg = sprintf('未找到指定变量 "%s"（现有变量：%s）', requested, strjoin(names, ', '));
        return;
    end
    varName = names{idx};
    return;
end

% auto 模式：优先匹配本项目标准字段 source_input_mat，其次匹配字符串类型的 source
idx = find(strcmp(names, 'source_input_mat'), 1);
if ~isempty(idx)
    varName = names{idx};
    return;
end

idx = find(strcmp(names, 'source'), 1);
if ~isempty(idx) && ismember(classes{idx}, {'char', 'string'})
    varName = names{idx};
    return;
end

msg = sprintf('未找到 source_input_mat 或字符串型 source（现有变量：%s）', strjoin(names, ', '));
end

function method = writeSingleMatVar(matPath, varName, newValue)
% 优先用 matfile 对 v7.3 原地写入，避免加载大体积数组；非 v7.3 自动回退 save -append
try
    m = matfile(matPath, 'Writable', true);
    m.(varName) = newValue;
    clear m;
    method = 'matfile';
catch ME
    % 若因非 v7.3 格式导致 matfile 不可写，则改用 save -append
    if contains(ME.identifier, 'MatFile', 'IgnoreCase', true) || ...
            contains(ME.message, '7.3', 'IgnoreCase', true)
        patchStruct = struct();
        patchStruct.(varName) = newValue;
        save(matPath, '-struct', 'patchStruct', '-append');
        method = 'save-append';
    else
        rethrow(ME);
    end
end
end

function s = stripTrailingSep(s)
while numel(s) > 1 && (s(end) == '\' || s(end) == '/')
    % 保留盘符根目录如 E:\
    if numel(s) == 3 && s(2) == ':'
        break;
    end
    s(end) = [];
end
end

function tf = isSameOrSubpath(candidate, baseDir)
c = normalizePathForCompare(candidate);
b = normalizePathForCompare(baseDir);
tf = strcmp(c, b) || startsWith(c, [b '\']);
end

function p = normalizePathForCompare(rawPath)
try
    p = char(java.io.File(rawPath).getCanonicalPath());
catch
    p = rawPath;
end
p = lower(strrep(stripTrailingSep(p), '/', '\'));
end

function writeCsvWithBom(T, outPath)
fid = fopen(outPath, 'w', 'n', 'UTF-8');
assert(fid >= 0, '无法创建报告文件：%s', outPath);
cleaner = onCleanup(@() fclose(fid));
% 写入 UTF-8 BOM，确保 Windows Excel 直接双击打开不乱码
fwrite(fid, uint8([239 187 191]), 'uint8');
headers = T.Properties.VariableNames;
fprintf(fid, '%s\r\n', strjoin(cellfun(@csvEscape, headers, 'UniformOutput', false), ','));
for r = 1:height(T)
    rowCells = cell(1, numel(headers));
    for c = 1:numel(headers)
        rowCells{c} = csvEscape(char(string(T.(headers{c})(r))));
    end
    fprintf(fid, '%s\r\n', strjoin(rowCells, ','));
end
end

function out = csvEscape(str)
if contains(str, '"') || contains(str, ',') || contains(str, sprintf('\n')) || contains(str, sprintf('\r'))
    out = ['"' strrep(str, '"', '""') '"'];
else
    out = str;
end
end

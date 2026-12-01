function [caseTable, summaryTable] = extract_published_case_metrics(datasetRoot, reportDir)
% EXTRACT_PUBLISHED_CASE_METRICS 批量提取公开发布数据集的病例级声学介质与仿真指标。
% 无需 k-Wave；仅使用 MATLAB 基础功能，读取：
%   <datasetRoot>/CASE_*/SEGMENTATION/ACOUSTIC_MEDIUM.MAT
%   <datasetRoot>/CASE_*/SIMULATION/SIMULATION_SETUP.MAT
%   <datasetRoot>/CASE_*/SIMULATION/SIMULATION_RESULTS.MAT
%
% 提取内容：
%   1. 介质与截断指标（对应审稿意见 M2）：
%      - threshold_HU（颅骨分割阈值，HU）
%      - dense_bone_HU（致密骨映射端点，HU）
%      - skull_voxels（颅骨掩膜体素数）
%      - clamped_high_voxels（颅骨内 HU >= dense_bone_HU 的饱和截断体素数）
%      - clamped_high_fraction（饱和截断比例 = clamped_high_voxels / skull_voxels）
%   2. 换能器几何与时窗指标（对应审稿意见 M3）：
%      - actual_radius_mm（逐例自动设计曲率半径，mm）
%      - actual_diameter_mm（离散口径，mm）
%      - requested_gap_mm / measured_gap_mm（要求/实测最小骨间隙，mm）
%      - grid_mm / Nt / t_end_us（仿真网格间距、时间步数、总仿真时长）
%   3. 声压与局部峰值指标：
%      - target_abs_peak_Pa、thalamus_max_abs_peak_Pa、thalamus_mean_abs_peak_Pa
%      - local_peak_abs_Pa、local_peak_distance_mm（15 mm 去骨局部搜索）、
%        local_peak_near_search_boundary
%
% 输出（默认保存到数据集同级目录 CASE_METRICS_SUMMARY，不污染数据集目录）：
%   - published_case_metrics.csv          逐例明细表
%   - published_case_metrics_summary.csv  数值指标分位数与均值/标准差汇总表
%
% 用法：
%   [T, S] = extract_published_case_metrics;
%   [T, S] = extract_published_case_metrics('/path/to/PEDIATRIC_SKULL_ACOUSTIC_DATASET');
%   [T, S] = extract_published_case_metrics(datasetRoot, '/path/to/output_reports');

if nargin < 1 || isempty(datasetRoot)
    datasetRoot = uigetdir(pwd, 'Select the published dataset root folder (containing CASE_1..CASE_209)');
    if isequal(datasetRoot, 0)
        caseTable = table();
        summaryTable = table();
        return;
    end
end
datasetRoot = stripTrailingSep(char(string(datasetRoot)));
assert(isfolder(datasetRoot), 'Dataset root folder not found: %s', datasetRoot);

if nargin < 2 || isempty(reportDir)
    parentDir = fileparts(datasetRoot);
    if isempty(parentDir), parentDir = pwd; end
    reportDir = fullfile(parentDir, 'CASE_METRICS_SUMMARY');
end
reportDir = stripTrailingSep(char(string(reportDir)));
assert(~isSameOrSubpath(reportDir, datasetRoot), ...
    'reportDir must be outside datasetRoot to keep the dataset folder clean: %s', reportDir);

entries = dir(datasetRoot);
entries = entries([entries.isdir]);
caseNames = {};
caseNums = [];
for k = 1:numel(entries)
    tok = regexp(entries(k).name, '^CASE_(\d+)$', 'ignorecase', 'tokens', 'once');
    if ~isempty(tok)
        caseNames{end+1} = entries(k).name; %#ok<AGROW>
        caseNums(end+1) = str2double(tok{1}); %#ok<AGROW>
    end
end
assert(~isempty(caseNames), 'No CASE_<ID> directories found under: %s', datasetRoot);
[~, ord] = sort(caseNums);
caseNames = caseNames(ord);
n = numel(caseNames);

CaseID = strings(n, 1);
Status = strings(n, 1);
ThresholdHU = nan(n, 1);
DenseBoneHU = nan(n, 1);
SkullVoxels = nan(n, 1);
ClampedHighVoxels = nan(n, 1);
ClampedHighFraction = nan(n, 1);
ActualRadiusMM = nan(n, 1);
ActualDiameterMM = nan(n, 1);
RequestedGapMM = nan(n, 1);
MeasuredGapMM = nan(n, 1);
GridMM = nan(n, 1);
Nt = nan(n, 1);
TEndUS = nan(n, 1);
TargetAbsPeakPa = nan(n, 1);
ThalamusMaxAbsPeakPa = nan(n, 1);
ThalamusMeanAbsPeakPa = nan(n, 1);
LocalPeakAbsPa = nan(n, 1);
LocalPeakDistanceMM = nan(n, 1);
LocalPeakNearBoundary = nan(n, 1);
Message = strings(n, 1);

fprintf('Extracting published acoustic and simulation metrics for %d cases...\n', n);
for k = 1:n
    cid = caseNames{k};
    CaseID(k) = string(cid);
    cDir = fullfile(datasetRoot, cid);
    medFile = fullfile(cDir, 'SEGMENTATION', 'ACOUSTIC_MEDIUM.MAT');
    setupFile = fullfile(cDir, 'SIMULATION', 'SIMULATION_SETUP.MAT');
    resFile = fullfile(cDir, 'SIMULATION', 'SIMULATION_RESULTS.MAT');

    msgs = {};
    try
        if isfile(medFile)
            M = load(medFile, 'threshold_HU', 'dense_bone_HU', 'skull_mask', 'segmented_HU');
            ThresholdHU(k) = double(M.threshold_HU);
            DenseBoneHU(k) = double(M.dense_bone_HU);
            mask = logical(M.skull_mask);
            nSkull = nnz(mask);
            SkullVoxels(k) = double(nSkull);
            if nSkull > 0
                nClamp = nnz(double(M.segmented_HU(mask)) >= DenseBoneHU(k));
                ClampedHighVoxels(k) = double(nClamp);
                ClampedHighFraction(k) = double(nClamp) / double(nSkull);
            end
            clear M mask;
        else
            msgs{end+1} = 'Missing ACOUSTIC_MEDIUM.MAT'; %#ok<AGROW>
        end

        if isfile(setupFile)
            S = load(setupFile, 'geom', 'time');
            if isfield(S, 'geom')
                g = S.geom;
                if isfield(g, 'actual_radius_mm'), ActualRadiusMM(k) = double(g.actual_radius_mm); end
                if isfield(g, 'actual_diameter_mm'), ActualDiameterMM(k) = double(g.actual_diameter_mm); end
                if isfield(g, 'grid_mm'), GridMM(k) = double(g.grid_mm); end
                if isfield(g, 'bone_clearance')
                    if isfield(g.bone_clearance, 'requested_mm'), RequestedGapMM(k) = double(g.bone_clearance.requested_mm); end
                    if isfield(g.bone_clearance, 'measured_mm'), MeasuredGapMM(k) = double(g.bone_clearance.measured_mm); end
                end
            end
            if isfield(S, 'time')
                if isfield(S.time, 'Nt'), Nt(k) = double(S.time.Nt); end
                if isfield(S.time, 't_end_s'), TEndUS(k) = double(S.time.t_end_s) * 1e6; end
            end
            clear S;
        else
            msgs{end+1} = 'Missing SIMULATION_SETUP.MAT'; %#ok<AGROW>
        end

        if isfile(resFile)
            R = load(resFile, 'results');
            if isfield(R, 'results') && isfield(R.results, 'metrics')
                m = R.results.metrics;
                if isfield(m, 'target_abs_peak_Pa'), TargetAbsPeakPa(k) = double(m.target_abs_peak_Pa); end
                if isfield(m, 'thalamus_max_abs_peak_Pa'), ThalamusMaxAbsPeakPa(k) = double(m.thalamus_max_abs_peak_Pa); end
                if isfield(m, 'thalamus_mean_abs_peak_Pa'), ThalamusMeanAbsPeakPa(k) = double(m.thalamus_mean_abs_peak_Pa); end
                if isfield(m, 'local_peak_abs_Pa'), LocalPeakAbsPa(k) = double(m.local_peak_abs_Pa); end
                if isfield(m, 'local_peak_distance_mm'), LocalPeakDistanceMM(k) = double(m.local_peak_distance_mm); end
                if isfield(m, 'local_peak_near_search_boundary')
                    LocalPeakNearBoundary(k) = double(logical(m.local_peak_near_search_boundary));
                end
            end
            clear R;
        else
            msgs{end+1} = 'Missing SIMULATION_RESULTS.MAT'; %#ok<AGROW>
        end

        if isempty(msgs)
            Status(k) = "OK";
        else
            Status(k) = "Incomplete";
            Message(k) = string(strjoin(msgs, '; '));
        end
    catch ME
        Status(k) = "Error";
        Message(k) = string(ME.message);
        fprintf(2, '[%s] %s\n', cid, ME.message);
    end

    if mod(k, 25) == 0 || k == n
        fprintf('Progress: %d / %d (%s: %s)\n', k, n, cid, Status(k));
    end
end

caseTable = table(CaseID, Status, ThresholdHU, DenseBoneHU, SkullVoxels, ...
    ClampedHighVoxels, ClampedHighFraction, ActualRadiusMM, ActualDiameterMM, ...
    RequestedGapMM, MeasuredGapMM, GridMM, Nt, TEndUS, ...
    TargetAbsPeakPa, ThalamusMaxAbsPeakPa, ThalamusMeanAbsPeakPa, ...
    LocalPeakAbsPa, LocalPeakDistanceMM, LocalPeakNearBoundary, Message, ...
    'VariableNames', {'CASE_ID', 'Status', 'threshold_HU', 'dense_bone_HU', ...
    'skull_voxels', 'clamped_high_voxels', 'clamped_high_fraction', ...
    'actual_radius_mm', 'actual_diameter_mm', 'requested_gap_mm', 'measured_gap_mm', ...
    'grid_mm', 'Nt', 't_end_us', 'target_abs_peak_Pa', 'thalamus_max_abs_peak_Pa', ...
    'thalamus_mean_abs_peak_Pa', 'local_peak_abs_Pa', 'local_peak_distance_mm', ...
    'local_peak_near_search_boundary', 'Message'});

metricCols = {'threshold_HU', 'dense_bone_HU', 'skull_voxels', 'clamped_high_voxels', ...
    'clamped_high_fraction', 'actual_radius_mm', 'actual_diameter_mm', 'measured_gap_mm', ...
    't_end_us', 'target_abs_peak_Pa', 'thalamus_max_abs_peak_Pa', 'thalamus_mean_abs_peak_Pa', ...
    'local_peak_abs_Pa', 'local_peak_distance_mm'};

mCount = numel(metricCols);
Metric = strings(mCount, 1);
ValidN = zeros(mCount, 1);
MinVal = nan(mCount, 1);
Q1Val = nan(mCount, 1);
MedianVal = nan(mCount, 1);
Q3Val = nan(mCount, 1);
MaxVal = nan(mCount, 1);
MeanVal = nan(mCount, 1);
SDVal = nan(mCount, 1);

for j = 1:mCount
    Metric(j) = string(metricCols{j});
    v = double(caseTable.(metricCols{j}));
    v = sort(v(isfinite(v)));
    ValidN(j) = numel(v);
    if ~isempty(v)
        MinVal(j) = v(1);
        Q1Val(j) = linearQuantile(v, 0.25);
        MedianVal(j) = linearQuantile(v, 0.50);
        Q3Val(j) = linearQuantile(v, 0.75);
        MaxVal(j) = v(end);
        MeanVal(j) = mean(v);
        if numel(v) > 1, SDVal(j) = std(v); else, SDVal(j) = 0; end
    end
end

summaryTable = table(Metric, ValidN, MinVal, Q1Val, MedianVal, Q3Val, MaxVal, MeanVal, SDVal, ...
    'VariableNames', {'Metric', 'N', 'Min', 'Q1', 'Median', 'Q3', 'Max', 'Mean', 'SD'});

if ~isfolder(reportDir), mkdir(reportDir); end
fCase = fullfile(reportDir, 'published_case_metrics.csv');
fSum = fullfile(reportDir, 'published_case_metrics_summary.csv');
writetable(caseTable, fCase, 'Encoding', 'UTF-8');
writetable(summaryTable, fSum, 'Encoding', 'UTF-8');

fprintf('\nDone. OK=%d, Incomplete=%d, Error=%d\n', ...
    nnz(Status == "OK"), nnz(Status == "Incomplete"), nnz(Status == "Error"));
fprintf('Case table   : %s\n', fCase);
fprintf('Summary table: %s\n', fSum);
disp(summaryTable);
end

function q = linearQuantile(sortedVals, p)
n = numel(sortedVals);
if n == 1, q = sortedVals(1); return; end
pos = 1 + (n - 1) * p;
lo = floor(pos);
hi = ceil(pos);
if lo == hi
    q = sortedVals(lo);
else
    q = sortedVals(lo) + (pos - lo) * (sortedVals(hi) - sortedVals(lo));
end
end

function s = stripTrailingSep(s)
while numel(s) > 1 && (s(end) == '\' || s(end) == '/')
    if numel(s) == 3 && s(2) == ':', break; end
    s(end) = [];
end
end

function tf = isSameOrSubpath(candidate, baseDir)
try
    c = char(java.io.File(candidate).getCanonicalPath());
    b = char(java.io.File(baseDir).getCanonicalPath());
catch
    c = candidate;
    b = baseDir;
end
c = lower(strrep(stripTrailingSep(c), '/', '\'));
b = lower(strrep(stripTrailingSep(b), '/', '\'));
tf = strcmp(c, b) || startsWith(c, [b '\']);
end

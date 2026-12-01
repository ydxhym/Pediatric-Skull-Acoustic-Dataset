function read_paired_simulation(datasetRoot, caseId)
% READ_PAIRED_SIMULATION 读取公开发布数据集的配对仿真文件并显示靶点切面。
% 对应论文 Section 5.1 (Code 1)。无需 k-Wave，仅需 MATLAB 读取 v7.3 MAT 文件。
%
% 用法（无需手动修改路径）：
%   read_paired_simulation                         % 弹窗选择数据集根目录，默认读取 CASE_1
%   read_paired_simulation(datasetRoot)            % 读取指定根目录下的 CASE_1
%   read_paired_simulation(datasetRoot, 'CASE_10') % 读取指定根目录下的 CASE_10
%   read_paired_simulation(datasetRoot, 10)        % 同上，数字自动转为 CASE_10
%
% 说明：
%   - 读取 <datasetRoot>/<CASE_ID>/SIMULATION/SIMULATION_SETUP.MAT 与
%     SIMULATION_RESULTS.MAT（兼容旧版小写 setup.mat / results.mat）。
%   - 声束局部网格数组维度 1、2、3 分别对应局部 x、y、z 坐标（单位：mm），
%     声速单位 m/s，最大绝对瞬时声压单位 Pa。

if nargin < 1 || isempty(datasetRoot)
    datasetRoot = uigetdir(pwd, 'Select the dataset root folder');
    if isequal(datasetRoot, 0), return; end
end
if nargin < 2 || isempty(caseId)
    caseId = 'CASE_1';
elseif isnumeric(caseId)
    caseId = sprintf('CASE_%d', caseId);
else
    caseId = char(string(caseId));
end

folder = fullfile(char(string(datasetRoot)), caseId, 'SIMULATION');
if ~isfolder(folder)
    % 若用户直接选中了某个病例的 SIMULATION 目录或旧运行目录，也予以兼容
    if isfile(fullfile(char(string(datasetRoot)), 'SIMULATION_SETUP.MAT')) || ...
       isfile(fullfile(char(string(datasetRoot)), 'setup.mat'))
        folder = char(string(datasetRoot));
    end
end

sf = fullfile(folder, 'SIMULATION_SETUP.MAT');
rf = fullfile(folder, 'SIMULATION_RESULTS.MAT');
if ~isfile(sf), sf = fullfile(folder, 'setup.mat'); end
if ~isfile(rf), rf = fullfile(folder, 'results.mat'); end
assert(isfile(sf) && isfile(rf), 'Paired simulation files are missing in: %s', folder);

a = load(sf, 'medium', 'geom');
b = load(rf, 'results');
c = a.medium.sound_speed;
pAbs = b.results.p_abs_peak_Pa;
sz = [size(c, 1), size(c, 2), size(c, 3)];
assert(isequal(size(c), size(pAbs)), 'Array sizes differ.');

x = double(a.geom.x_mm(:));
y = double(a.geom.y_mm(:));
assert(numel(x) == sz(1) && numel(y) == sz(2), ...
    'Coordinate lengths do not match array axes.');

t = double(a.geom.target_subscript1(:));
assert(numel(t) == 3 && all(isfinite(t)), 'Invalid target.');
assert(all(t >= 1 & t <= sz(:)), 'Target is outside the grid.');

k = round(t(3));
figure('Name', sprintf('%s | Sound speed and peak pressure', caseId), 'Color', 'w');
tiledlayout(1, 2);

nexttile;
imagesc(x, y, c(:, :, k).');
axis image; set(gca, 'YDir', 'normal'); colorbar;
xlabel('Local x (mm)'); ylabel('Local y (mm)');
title('Sound speed (m/s)');

nexttile;
imagesc(x, y, pAbs(:, :, k).');
axis image; set(gca, 'YDir', 'normal'); colorbar;
xlabel('Local x (mm)'); ylabel('Local y (mm)');
title('Maximum absolute transient pressure (Pa)');
end

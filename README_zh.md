# 儿童颅骨声学数据处理与仿真工具

[English README](README.md) | **简体中文**

本目录包含 23 个 MATLAB 程序、1 个 Python 元数据汇总脚本、1 组数据发布打包与 ID 映射工具（[packaging/](packaging)）以及 MIT 开源许可证（[LICENSE](LICENSE)），用于儿童颅骨 CT 数据的交互标注、面部脱敏、声学介质构建、k-Wave 超声传播仿真（含 0.60/0.30 mm 网格收敛性验证）、公开发布配对仿真数据读取与病例级参数提取，以及人工复核、`CASE_1`–`CASE_209` 打包映射与 `METADATA.xlsx` 自动化汇总。

代码包含两条仿真分支（以及配套的数据读取与质检工具）：

- **颅外碗形声源仿真（正式发布的 209 例数据集主流程）**：沿人工选择的颞部入射方向，以 500 kHz、0.60 mm 网格分析左丘脑靶点附近的声压分布与局部峰值偏移。
- **丘脑内部点声源仿真（可选扩展分支，未包含在当前 209 例发布数据集中）**：由 `batch_thalamus_point_kwave.m` 实现，在左丘脑掩膜质心放置单体素声源生成全颅骨声场与骨—水交界面响应（`training_case.mat`），供有需要的用户自行扩展训练任务使用。

本目录仅提供处理、仿真与读取分析代码，不包含 CT、丘脑掩膜或仿真样本（数据集发布于 Science Data Bank，见第 10 节）。丘脑分割及其与 CT 的配准需要预先完成；代码不包含机器学习模型训练程序。

## 1. 工作流程

```text
CT NRRD + 已配准的左丘脑二值掩膜
                  │
                  ▼
        姿态调整、颞部选点与标注
                  │
                  ▼
         标注 MAT（simulation_input）
                  │
                  ├── 面部脱敏 → 检查 → 脱敏 MAT / NRRD
                  │                         │
                  │                   正式文件整理
                  │                         │
                  ▼                         ▼
             骨分割与 Aubry 风格介质映射
                            │
                            ▼
             *_aubry_simulation_medium.mat
                            │
                            ├── 颅外碗形声源 → results.mat
                            └── 丘脑内部点声源 → training_case.mat

人工复核、介质重做检查和数据集统计穿插于各阶段。
```

介质生成使用传入标注 MAT 内的 CT。采用原始 CT 或脱敏 CT 构建介质时，应保留其来源记录；文件改名不会自动重新计算已有介质。

## 2. 环境与依赖

| 组件 | 用途与要求 |
| --- | --- |
| MATLAB | 源码兼容 R2022b–R2024a（209 例正式数据集的批处理仿真运行于 **MATLAB R2024a**）；其他版本需自行验证。 |
| Image Processing Toolbox | 骨分割清理、形态学脱敏、点源扩展流程等。 |
| k-Wave | 重新运行声学仿真时需要（正式数据集使用 **k-Wave v1.4.1**，需可访问 `kWaveGrid`、`makeBowl`、`kspaceFirstOrder3D`）；**仅读取已发布数据不需要 k-Wave**。 |
| Parallel Computing Toolbox 与兼容 GPU | 使用 MATLAB GPU 后端时需要；可显式选择 CPU。 |
| Medical Imaging Toolbox | 独立渲染工具 `render_skin_view.m` 使用 `medicalVolume` 读取数据时需要。 |
| 外部 mri_reface 结果 | 仅使用 `reface` 对比方法时需要；本目录不执行 mri_reface。 |
| Python 3.10+（仅标准库） | 仅运行 `summarize_metadata.py` 汇总 `METADATA.xlsx` 或 `packaging/build_case_dataset.py` 打包映射时需要，无需第三方包。 |

### 2.1 数据读取与仿真重跑的软件依赖区分

| 任务类型 | 所需软件 | 说明 |
| --- | --- | --- |
| 读取 NRRD 体数据（`DE-IDENTIFIED_CT.NRRD`、`LEFT_THALAMUS.NRRD`、`SKULL_HU_VOLUME.NRRD`） | **无需 MATLAB / k-Wave** | 可使用 3D Slicer 或通用 NRRD 库（如 Python `pynrrd` / SimpleITK）直接读取。 |
| 读取已发布 v7.3 MAT 文件（`CT_VOLUME.MAT`、`ACOUSTIC_MEDIUM.MAT`、`SIMULATION_SETUP.MAT`、`SIMULATION_RESULTS.MAT`） | MATLAB（**无需 k-Wave**）或通用 HDF5 工具 | MATLAB v7.3 本质为 HDF5 格式；用 `h5py` 等通用 HDF5 工具读取时需正确处理 MATLAB 结构体、对象引用及数组维度顺序。 |
| 汇总与核查 `METADATA.xlsx` | **无需 MATLAB / k-Wave** | 可用 Excel 或直接运行 `python3 summarize_metadata.py METADATA.xlsx`。 |
| 查看配对声速与声压切面（`read_paired_simulation.m`）与批量提取病例级阈值/端点/饱和截断比例/曲率半径（`extract_published_case_metrics.m`） | MATLAB（**无需 k-Wave**） | 无需手动修改路径，选择数据集根目录即可读取 `CASE_1`–`CASE_209`。 |
| 重新运行三维声学仿真或 0.60/0.30 mm 网格收敛验证 | **必须安装 MATLAB + k-Wave**（GPU 模式另需 Parallel Computing Toolbox） | `run_thalamus_kwave_from_medium.m`、`run_thalamus_kwave_from_medium_grid.m`、`run_thalamus_kwave_grid_convergence.m`、`batch_run_thalamus_kwave.m` 及扩展脚本 `batch_thalamus_point_kwave.m`。 |

标注、手动阈值确认和人工复核需要图形界面。部分自动批处理也会生成 MATLAB 图窗，不应直接假定已支持无图形环境。

在 MATLAB 中设置路径：

```matlab
% 替换为本机实际路径；若 .m 文件在仓库根目录，codeDir 就是仓库根目录。
codeDir = '/path/to/Codes';
dataRoot = '/path/to/cases';
kwaveDir = '/path/to/k-Wave';

addpath(codeDir);
addpath(genpath(kwaveDir)); % 只做标注或介质生成时不需要 k-Wave
```

当前源码保留了原项目的 Windows 默认路径和病例范围。建议通过参数显式传入路径、病例编号和覆盖选项。跨操作系统迁移后，还需检查 MAT 内保存的关联文件路径。

## 3. 输入数据组织

推荐按数字病例编号组织：

```text
cases/
├── 1/
│   ├── 1_CT.nrrd
│   └── Left_Thalamus_CT_Resampled.nrrd
├── 2/
│   ├── 2_CT.nrrd
│   └── Left_Thalamus_CT_Resampled.nrrd
└── ...
```

- CT 应保留 HU 强度与正确的空间几何。二值颅骨 NRRD 可用于几何查看，但不能替代后续介质映射所需的 CT HU。
- 左丘脑输入必须是二值 `0/1` 掩膜，不能直接使用多标签图谱。
- 批量标注要求 CT 与丘脑掩膜位于相同物理网格，需提前完成配准与重采样。
- 默认丘脑文件匹配规则：名称含 `thalamus` 或“丘脑”，排除含 `right` 或“右”的文件；多个候选会被记录并跳过。
- 标注保存摆正后的 RAS 坐标及原始坐标变换，长度单位为 mm；k-Wave 求解网格使用 m。

## 4. 快速开始

### 4.0 读取公开发布数据集（最小示例，无需 k-Wave 与手动改路径）

对应论文 Section 5.1（Code 1），解压公开发布的数据集后可直接运行：

```matlab
% 弹窗选择数据集根目录（包含 CASE_1..CASE_209），自动读取 CASE_1 的
% SIMULATION/SIMULATION_SETUP.MAT 与 SIMULATION_RESULTS.MAT 并并排显示声速与峰值声压切面：
read_paired_simulation

% 或通过参数指定根目录与任意病例：
read_paired_simulation('/path/to/PEDIATRIC_SKULL_ACOUSTIC_DATASET', 'CASE_10');

% 批量提取 209 例的 threshold_HU、dense_bone_HU、饱和截断比例、逐例曲率半径、骨间隙与声压指标：
[caseTbl, sumTbl] = extract_published_case_metrics('/path/to/PEDIATRIC_SKULL_ACOUSTIC_DATASET');
```

在 MATLAB 中，声束轴对齐仿真数组（如 `medium.sound_speed`、`results.p_abs_peak_Pa`）的第 1、2、3 维依次对应局部 `x`、`y`、`z` 坐标（`geom.x_mm`、`geom.y_mm`、`geom.z_mm`，单位 mm）；声速单位为 m/s，密度单位为 kg/m³，声压单位为 Pa。CT 原始网格与声束仿真网格为两套独立网格，通过 `geom.grid_ijk0_to_RAS_mm` 与 `ct_geometry.ijk0_to_RAS_mm` 在物理 RAS（mm）坐标系中关联。

以下 4.1–4.7 示例面向从头处理原始数据的用户，使用同一组路径变量。建议先处理少量病例并人工查看结果，`caseIDs` 请替换为实际存在的编号。

### 4.1 标注颞部入射点

```matlab
caseIDs = [1 2 3];
previewOptions = struct('thresholdHU', 300, 'stride', 1);

% false：跳过已有标注 MAT。每例仍需手动选点并 Confirm + save。
annotationLog = batch_view_ct_temporal_region( ...
    dataRoot, caseIDs, false, previewOptions);
```

批量入口把标注保存到病例目录，例如 `1/1_CT.mat`。单独运行 `view_ct_temporal_region` 时，默认输出位于 CT 目录下的 `simulation_inputs/aligned_temporal/`，与批量介质入口要求的目录不同。串联后续批处理时，优先使用批量标注入口。

### 4.2 可选：smooth 脱敏与文件整理

```matlab
% 适用于已完成标注、尚未做过正式脱敏改名的病例。
workDir = fullfile(fileparts(dataRoot), 'deface_work');
smoothLog = smooth_cases(dataRoot, caseIDs, workDir);

% 在原始 _CT.nrrd 尚未改名时，比较原图和 workDir 中的 smooth 图。
faceCheck = check_smooth_face(dataRoot, workDir, ...
    struct('ids', {cellstr(string(caseIDs))}));

% 先预览文件完整性、命名冲突和拟执行的整理结果。
fileCheck = organize_smooth_files(dataRoot, false);
```

人工查看脱敏图和检查结果后，如需将脱敏版作为正式文件，执行：

```matlab
renameLog = organize_smooth_files(dataRoot, true);
```

整理函数扫描总目录中的全部数字病例文件夹，不仅限于上述 `caseIDs`。原文件改名为 `_CT_original.*`，脱敏文件改名为 `_CT.*`；介质来源路径按其原有来源同步更新。原始备份仍保留在本地，不能当作脱敏结果发布。

### 4.3 生成声学介质

```matlab
% 参数：根目录、病例编号、是否覆盖、人工确认例数、是否沿用已有 HU。
% 本例逐例确认阈值，不覆盖已有介质。
mediumLog = batch_compare_aubry_coronal( ...
    dataRoot, caseIDs, false, numel(caseIDs), false);

% 已确认自动流程适合当前数据后，可使用：
% mediumLog = batch_compare_aubry_coronal(dataRoot, caseIDs, false, 0, false);
```

自动模式无法建议骨阈值时会记录失败，需要手动处理。仍保留旧 `simulation_inputs` 文件夹的病例会被标为 `OldAnnotation` 并跳过，应核对来源并按当前流程重新标注。

### 4.4 分支 A：颅外碗形声源仿真

```matlab
mediumFile = fullfile(dataRoot, '1', 'model_heatmap_Aubry_only', ...
    '1_CT_aubry_simulation_medium.mat');

% 单例：第三参数 true 表示仿真前人工确认声源与颅骨几何。
runDir = run_thalamus_kwave_from_medium(mediumFile, 'CPU', true);

% 批量：不覆盖已有结果；使用 GPU 时将 'CPU' 改为 'GPU'。
simulationLog = batch_run_thalamus_kwave(dataRoot, caseIDs, false, 'CPU');
```

单例程序同时兼容公开发布的大写目录/文件名（`CASE_xx/SEGMENTATION/ACOUSTIC_MEDIUM.MAT`、`SIMULATION_SETUP.MAT`、`SIMULATION_RESULTS.MAT`，可自动定位同病例 `../RECONSTRUCTION/CT_VOLUME.MAT`）与旧版内部命名（`*_aubry_simulation_medium.mat`、`setup.mat`、`results.mat`），并支持通过 `run_thalamus_kwave_from_medium('replot')` 重绘已有结果。

### 4.5 分支 B（可选扩展，不含于 209 例发布集）：丘脑内部点声源训练数据

```matlab
pointOutput = fullfile(fileparts(dataRoot), 'thalamus_point_500kHz');
options = struct( ...
    'backend', 'CPU', ...
    'grid_mm', 0.8, ...
    'allow_grid_coarsening', false, ...
    'overwrite', false);

pointSummary = batch_thalamus_point_kwave(dataRoot, pointOutput, options);
```

该入口递归处理 `dataRoot` 下的全部介质文件，没有 `caseIDs` 参数；限制范围时应提供只包含目标病例及其关联标注的输入目录。示例固定网格间距，资源超限的病例记录失败并跳过。

默认 `backend='AUTO'` 时选择可用 GPU，否则使用 CPU；单例 GPU 失败不会自动转 CPU 重算。相同输入和设置的完成结果可续跑；输入或设置变化时，需新建输出目录或显式允许覆盖。续跑判断使用文件大小和修改时间等信息，不是内容哈希。

### 4.6 人工复核与统计

```matlab
% 第二参数是包含两端的编号范围，不是任意编号列表。
batch_review_skull_nrrd(dataRoot, [1 3]);

% 使用前按实际数据修改该文件顶部的总编号数和人工维护名单。
% datasetTable = dataset_summary(dataRoot);

% 已存在介质生成日志，且需要核对重做结果时使用：
% redoReport = check_medium_redo(dataRoot);
```

### 4.7 网格收敛性验证与公开发布元数据自动汇总

```matlab
% 对公开发布病例（自动关联同病例 ../RECONSTRUCTION/CT_VOLUME.MAT）执行 0.60 mm（PML=12）
% 与 0.30 mm（PML=24）对照仿真并导出差异表：
mediumFile = fullfile(datasetRoot, 'CASE_10', 'SEGMENTATION', 'ACOUSTIC_MEDIUM.MAT');
[convTable, convDir] = run_thalamus_kwave_grid_convergence(mediumFile, 'GPU', false);
```

```bash
# 直接由公开发布的 METADATA.xlsx 自动生成年龄、诊断（含 Others 合并规则）、
# 扫描参数、定位方法分布与缺失值统计汇总表（无需第三方库）：
python3 summarize_metadata.py /path/to/METADATA.xlsx --out ./metadata_summary --others-threshold 10
```

## 5. 文件功能索引

| 文件 | 主要用途 |
| --- | --- |
| [view_ct_temporal_region.m](view_ct_temporal_region.m) | 单例 CT/丘脑查看、姿态调整、HU 阈值调整、颞部选点与标注导出。 |
| [batch_view_ct_temporal_region.m](batch_view_ct_temporal_region.m) | 批量调用交互标注，整理 MAT 输出并保存日志。 |
| [deface_compare_batch.m](deface_compare_batch.m) | 生成 cut、smooth 或外部 reface 结果的保护区域修正版和预览。 |
| [deface_annotation_mat.m](deface_annotation_mat.m) | 检查脱敏 CT 与标注的兼容性，按需写出更新后的标注 MAT。 |
| [smooth_cases.m](smooth_cases.m) | 对指定病例串联 smooth 脱敏和 MAT 更新。 |
| [follow_smooth_mat.m](follow_smooth_mat.m) | 轮询新生成的 smooth NRRD，及时生成对应 MAT。 |
| [check_smooth_face.m](check_smooth_face.m) | 按面部皮肤表面的变化比例筛查脱敏修改不足的病例。 |
| [render_skin_view.m](render_skin_view.m) | 从 CT 提取皮肤等值面，按指定角度导出 PNG。 |
| [compare_aubry_coronal.m](compare_aubry_coronal.m) | 估计/确认骨阈值与致密骨端点，构建密度、声速和骨掩膜。 |
| [batch_compare_aubry_coronal.m](batch_compare_aubry_coronal.m) | 批量生成介质，支持自动确认及沿用既有 HU 设置重做。 |
| [view_skull_HU.m](view_skull_HU.m) | 交互查看颅骨 HU NRRD，调整阈值、着色和显示精度。 |
| [run_thalamus_kwave_from_medium.m](run_thalamus_kwave_from_medium.m) | 单例碗形声源 k-Wave 仿真、保存设置重跑与结果重绘（兼容公开发布大写文件与内部命名）。 |
| [run_thalamus_kwave_from_medium_grid.m](run_thalamus_kwave_from_medium_grid.m) | 支持通过 `options` 覆写网格间距、PML 厚度、附加周期与体素上限的参数化单例碗形仿真。 |
| [run_thalamus_kwave_grid_convergence.m](run_thalamus_kwave_grid_convergence.m) | 对同一病例执行 0.60 mm 与 0.30 mm 对照仿真并汇总声压、峰值偏移及 -3 dB 主瓣差异（自动查找同病例 `../RECONSTRUCTION/CT_VOLUME.MAT`）。 |
| [read_paired_simulation.m](read_paired_simulation.m) | 公开发布数据最小读取与可视化示例（对应论文 Section 5.1 Code 1，无需 k-Wave 与手动改路径）。 |
| [extract_published_case_metrics.m](extract_published_case_metrics.m) | 批量遍历 `CASE_1`–`CASE_209` 提取分割阈值、致密骨端点、饱和截断比例、逐例曲率半径及声压统计（无需 k-Wave）。 |
| [batch_run_thalamus_kwave.m](batch_run_thalamus_kwave.m) | 批量运行碗形声源仿真，记录状态与耗时（自动兼容公开发布的 `CASE_1`–`CASE_209` 目录与内部数字目录）。 |
| [batch_thalamus_point_kwave.m](batch_thalamus_point_kwave.m) | **可选扩展工具**：全颅骨范围的丘脑点声源仿真与训练样本导出（其产物未包含在 209 例发布数据集中）。 |
| [batch_review_skull_nrrd.m](batch_review_skull_nrrd.m) | 人工复核颅骨/丘脑；当前主要读取 MAT，保存状态、备注和进度。 |
| [organize_smooth_files.m](organize_smooth_files.m) | 脱敏版正式改名、原版备份命名、介质来源路径和复核记录更新。 |
| [replace_case_folders.m](replace_case_folders.m) | 历史内部脚本：用重新定位后的 CT 和丘脑文件替换旧病例，后续产物需重新生成。 |
| [check_medium_redo.m](check_medium_redo.m) | 汇总介质日志，检查沿用 HU 重做的完成情况和相关结果状态。 |
| [dataset_summary.m](dataset_summary.m) | 历史内部进度盘点脚本（编号池 1–260）：汇总剔除、标注、脱敏、复核、介质及碗形仿真状态。 |
| [summarize_metadata.py](summarize_metadata.py) | 公开发布元数据自动汇总脚本：从 `METADATA.xlsx`/`.csv` 自动生成年龄、诊断（含 `Others` 规则）、扫描参数、定位方法分布及缺失值统计汇总表。 |
| [packaging/build_case_dataset.py](packaging/build_case_dataset.py) | 发布打包与 ID 映射工具（配套 `read_metadata.py`、`workstation_reports.py`）：按原数字编号升序映射为 `CASE_1`–`CASE_N`、按 10 项正式大写文件映射复制并做 SHA-256 校验，输出 `ID_MAPPING.csv` 与 `MANIFEST.csv`。 |
| [packaging/update_acoustic_medium_source.m](packaging/update_acoustic_medium_source.m) | 将发布集 `CASE_xx/SEGMENTATION/ACOUSTIC_MEDIUM.MAT` 内的 `source_input_mat` 批量更新为跨平台相对路径 `CASE_xx/RECONSTRUCTION/CT_VOLUME.MAT`。 |
| [LICENSE](LICENSE) | 本代码仓库的 MIT 开源许可证文本。 |

## 6. 输出文件与公开发布正式目录对照

### 6.1 公开发布的 209 例数据集正式目录与大写文件名（Science Data Bank）

正式发布的数据集按 `CASE_1` 至 `CASE_209` 组织，每例包含 3 个子目录共 10 个文件（与论文 Section 3、Table 1 及 Fig. 9 一致）：

```text
PEDIATRIC_SKULL_ACOUSTIC_DATASET/
├── METADATA.xlsx
└── CASE_1/ ... CASE_209/
    ├── RECONSTRUCTION/
    │   ├── DE-IDENTIFIED_CT.NRRD
    │   ├── LEFT_THALAMUS.NRRD
    │   └── CT_VOLUME.MAT
    ├── SEGMENTATION/
    │   ├── ACOUSTIC_MEDIUM.MAT
    │   └── SKULL_HU_VOLUME.NRRD
    └── SIMULATION/
        ├── SIMULATION_SETUP.MAT
        ├── SIMULATION_RESULTS.MAT
        ├── GEOMETRY_PREVIEW.PNG
        ├── PRESSURE_PREVIEW.PNG
        └── SUMMARY.TXT
```

| 正式发布路径（大写） | 对应内部处理阶段文件 | 格式与主要内容 |
| --- | --- | --- |
| `RECONSTRUCTION/DE-IDENTIFIED_CT.NRRD` | `<ID>_CT.nrrd` | 脱敏 CT 体数据（HU）与原始空间几何。 |
| `RECONSTRUCTION/LEFT_THALAMUS.NRRD` | `<ID>_Left_Thalamus.nrrd` | 与 CT 同网格的左丘脑二值（0/1）掩膜。 |
| `RECONSTRUCTION/CT_VOLUME.MAT` | `<ID>_CT.mat` | MATLAB v7.3：`simulation_input`（CT HU、掩膜、入射点、靶点、ROI、RAS 坐标变换）。 |
| `SEGMENTATION/ACOUSTIC_MEDIUM.MAT` | `<ID>_CT_aubry_simulation_medium.mat` | MATLAB v7.3：`skull_mask`、`segmented_HU`、`density_kg_m3`（kg/m³）、`sound_speed_m_s`（m/s）、`threshold_HU`、`dense_bone_HU`、`ijk0_to_RAS_mm`、`source_input_mat`。 |
| `SEGMENTATION/SKULL_HU_VOLUME.NRRD` | `<ID>_CT_skull_HU.nrrd` | 颅骨区域 HU 浮点体数据（骨外为 `NaN`）与原始空间几何。 |
| `SIMULATION/SIMULATION_SETUP.MAT` | `setup.mat` | MATLAB v7.3：局部声束网格（`geom`，局部 `x/y/z` 轴序，单位 mm）、`medium`、`source`（含逐例曲率半径 `geom.actual_radius_mm` 与离散口径 `geom.actual_diameter_mm`）、`time`、`cfg`、`bone`、`thalamus`。 |
| `SIMULATION/SIMULATION_RESULTS.MAT` | `results.mat` | MATLAB v7.3：`results.p_max_Pa`、`p_min_Pa`、`p_abs_peak_Pa`（全窗最大绝对瞬时声压，Pa）、`p_rms_full_window_Pa`（全仿真时窗 RMS，Pa）及 `results.metrics`（靶点、丘脑及 15 mm 去骨局部峰值指标）。 |
| `SIMULATION/GEOMETRY_PREVIEW.PNG` | `geometry_preview.png` | 颅骨、碗形声源与靶点空间几何预览图。 |
| `SIMULATION/PRESSURE_PREVIEW.PNG` | `pressure_CT.png` | 过靶点三正交切面的归一化声压—CT 叠加图（相对本例全域最大声压，-6 dB 约对应半幅值）。 |
| `SIMULATION/SUMMARY.TXT` | `summary.txt` | 同次仿真的关键参数、几何间距、声压与局部峰值文本摘要。 |

### 6.2 内部处理阶段的典型中间目录

完成标注、介质生成及碗形声源仿真后（打包重命名为 `CASE_xx` 之前）的内部处理目录：

```text
cases/1/
├── 1_CT.nrrd
├── Left_Thalamus_CT_Resampled.nrrd
├── 1_CT.mat
└── model_heatmap_Aubry_only/
    ├── 1_CT_aubry_simulation_medium.mat
    ├── 1_CT_skull_HU.nrrd
    ├── 1_CT_coronal_full_aubry.png
    ├── 1_CT_temporal_HU_threshold.png        # 生成相应确认图时保存
    ├── 1_CT_full_skull_high_HU_preview.png  # 生成相应确认图时保存
    └── kwave_results/1_CT/<运行时间>/
        ├── setup.mat
        ├── results.mat
        ├── geometry_preview.png
        ├── pressure_CT.png
        └── summary.txt
```

| 产物 | 主要内容 |
| --- | --- |
| `<编号>_CT.mat` | `simulation_input`：CT HU、颅骨与丘脑掩膜、空间几何、入射点、靶点、ROI 和坐标变换。 |
| `*_aubry_simulation_medium.mat` | `skull_mask`、`segmented_HU`、`density_kg_m3`、`sound_speed_m_s`、几何、阈值与来源路径。当前生成器不内嵌完整标注，也不写衰减系数。 |
| `setup.mat` | 碗形仿真的网格、介质、声源、时间轴、掩膜和配置。 |
| `results.mat` | 声压最大值、最小值、绝对峰值、全仿真时窗 RMS，以及靶点、丘脑区域和局部峰值指标。 |
| `training_case.mat` | 点源仿真的介质、掩膜、几何、三维峰值声压、交界面响应、配置、来源与完成状态。 |
| `_skull_review/review_mat.csv` | 人工复核结论、所用颅骨来源、阈值和备注；同目录 MAT 保存进度。 |
| 批处理和统计 CSV | 病例状态、失败原因、运行时间、文件完整性与汇总数量。 |

点源结果保留介质目录相对于输入根目录的层级，输出到 `outputRoot/<相对目录>/<介质文件去除_aubry_simulation_medium后缀的名称>/`。总目录包含 `batch_log.csv`；病例目录可包含 `preview.png`，失败原因写入 `failure.txt`。

点源样本的 `labels.p_abs_peak_Pa` 是最后记录时窗的三维最大绝对声压；`surface` 保存内外骨—水交界面两侧的坐标、幅值、相位、复声压和 RMS。设置 `save_surface_waveforms=true` 才额外保存交界面的完整记录波形。

## 7. 默认参数与模型范围

以下为当前源码默认设置，属于数值研究配置，不能直接视为测量标定的硬件参数。

| 参数 | 碗形声源 | 丘脑点声源 |
| --- | --- | --- |
| 频率 | 500 kHz | 500 kHz |
| 网格间距 | 0.6 mm | 优先 0.8 mm；默认允许逐步放宽至最多 1.0 mm |
| 激励 | 20 周期脉冲，首尾平滑 | 5 周期平滑开启后持续正弦 |
| 数值源幅值参数 | 1 Pa | 1 Pa |
| 几何 | 50 mm 口径，曲率半径自动设计，要求最小骨间隙 1 mm | 左丘脑掩膜质心处单体素声源 |
| 计算域 | 沿入射方向建立的局部网格 | 全部已保存颅骨及 10 mm 水边界 |
| CFL / 外部 PML | 0.15 / 12 网格点 | 0.15 / 12 网格点 |
| 记录 | 全仿真时窗统计 | 传播余量及默认 40 周期等待后，记录最后 10 周期 |

介质采用源码中的 Aubry 风格水/骨端点插值。骨掩膜内：

```text
f = clamp(HU / denseBoneHU, 0, 1)
ρ = 1000 + 1100 × f    [kg/m³]
c = 1500 + 1400 × f    [m/s]
```

骨掩膜外统一使用水，密度为 1000 kg/m³、声速为 1500 m/s。骨阈值控制分割范围，`denseBoneHU` 控制映射端点，两者不是同一参数。默认骨端点候选取颅顶向下 80 mm 内骨体素 HU 的第 99 百分位数。衰减在仿真阶段另行按假设配置。

模型采用线性流体声学近似，不包含弹性剪切波、软组织差异、温升或生物效应。数值源幅值不是经标定的换能器表面声压或辐射功率；自动设计的碗形曲率半径不代表固定硬件。材料端点并非儿童个体声学标定结果。

## 8. 质量控制与结果解释

- **骨与丘脑需要人工复核。**自动阈值、几何对齐和质心计算不能替代解剖学检查。
- **脱敏检查属于计算筛查。**面部表面变化比例和保护区域不重叠，不等同于已完成隐私效果验证。
- **局部峰值有搜索范围。**碗形分支在靶点周围 15 mm 内排除骨体素后寻找峰值，`local_peak_distance_mm` 不是全脑或全域最大值的位置偏差。
- **RMS 时间窗不同。**碗形分支使用整个仿真时窗，点源分支使用最后记录时窗，不能直接混合比较。
- **峰值声压不是声能。**点源三维标签不包含全场相位或全场 RMS，复声压及相位保存在交界面数据中。
- **读取点源质量状态。**`Completed_QCWarning` 表示结果已保存但近稳态检查未通过；筛选应结合 `completion.training_eligible`、`surface.steady_valid` 与人工复核。
- **外界可达水不是已验证外骨面。**开放颅底可能连通颅内外水域，不能把 `exterior_reachable_candidate` 直接作为解剖学外骨面标签。
- **完整计算域不代表完整解剖。**点源流程包含输入中已保存的全部分割颅骨，不补造 CT 范围外或缺失的结构。
- **训练需保留离散化信息与按儿童个体划分。**将本数据集用于机器学习基准时，必须按**儿童个体（`CASE_ID`）**划分训练、验证与测试集，同一病例的不同切片、衍生记录或增强样本不得跨集合划分，以避免同源数据泄漏。点源扩展分支（`batch_thalamus_point_kwave.m`）的单体素源响应受网格间距影响，跨网格结果不能直接视为相同物理单极子。

### 8.1 研究用途边界与不适用的临床推断

- **伦理与隐私边界**：数据集与代码仅用于经伦理批准范围内的科研与方法开发；用户必须遵守许可条款，**禁止尝试对受试者进行重识别**。尽管脱敏处理降低了识别风险，残余解剖特征仍可能带来一定的重识别风险。
- **不适用的临床推断**：本数据集中的声学属性属于模型估算而非儿童个体骨实测标定，水样背景简化了软组织与气体界面，1 Pa 激励为数值源参数而非标定硬件输出。因此，现有数据与仿真结果**不得直接用于临床诊断、个体化治疗规划、安全剂量确定或临床疗效评估**。
- **跨条件外推限制**：其他超声频率、其他脑靶区、不同换能器硬件或多焦点策略均属于潜在研究用途，需要独立建模与实验验证，不能直接套用当前 500 kHz 颞窗左丘脑仿真结果。

## 9. 覆盖、清理与项目专用配置

| 工具 | 当前行为 |
| --- | --- |
| `batch_view_ct_temporal_region` | 未传参时弹窗选择目录、默认处理全部病例并跳过已有 MAT；成功保存后清理该病例旧 `simulation_inputs` 和匹配的旧仿真输入 MAT。 |
| `batch_compare_aubry_coronal` | 未传参时弹窗选择目录、默认处理全部数字病例、自动确认且允许覆盖；成功后删除介质输出目录中本轮开始前的旧文件，保留 `kwave_results` 子目录。 |
| `batch_run_thalamus_kwave` | 未传参时弹窗选择目录、默认处理全部数字病例、GPU、允许覆盖；新仿真成功后删除旧运行目录。 |
| `smooth_cases` | 对指定病例重新生成 smooth 中间结果；发现 `_CT_original` 备份时跳过。 |
| `organize_smooth_files` | 默认预览并写统计表；传入 `true` 执行改名和关联路径更新。 |
| `replace_case_folders` | 默认预览；传入 `true` 仅复制新 CT 与丘脑 NRRD，随后永久删除旧病例目录及其标注、介质和仿真。 |
| `deface_annotation_mat` | 默认只检查；`checkOnly=false` 时写新 MAT，已有同名输出可能被替换。 |
| `batch_thalamus_point_kwave` | 默认不覆盖；相同输入与设置可续跑，不同输入或设置的已有结果需新目录或显式覆盖。 |

### 9.1 历史内部脚本配置与最终 209 例发布队列的对应说明

为保留数据构建过程的可追溯性，本目录保留了内部处理阶段（数字文件夹编号 `1–260`）使用的工具脚本及其历史配置，请勿将其默认常量误解为最终公开数据集规模：

- **`dataset_summary.m`（历史内部进度盘点，非公开发布元数据统计）**：顶部 `LEGACY_INTERNAL_TOTAL_CASES = 260`（可通过第二参数覆盖）、`SCREEN_OUT`（3 例：`[36 51 137]`）、`NO_ANNOTATION`（19 例）、`DUPLICATE_GROUPS`（9 组共 19 个重复编号，整组剔除）与 `REANNOTATE`（20 例历史待重标名单）记录的是**发布前内部处理编号池（1–260）**的筛查与质控过程。其中 `REANNOTATE` 的 20 例中有 10 例经人工重新标注左丘脑后保留（对应最终 `METADATA.xlsx` 中的 10 例 `Manual annotation`），其余 10 例（`[65 96 101 105 107 121 123 167 204 248]`）未纳入最终发布集，由此得到最终 **209 名独立儿童**（`260 − 3 − 19 − 19 − 10 = 209`）。发布打包阶段按原数字处理编号升序连续映射为 `CASE_1` 至 `CASE_209`。该脚本只统计内部处理文件及碗形仿真 `results.mat`，不读取临床元数据表，也不统计点源扩展分支 `training_case.mat`。
- **`replace_case_folders.m`**：内置的 `REANNOTATE`（20 例）同样属于上述历史内部整理阶段的核对名单。
- **`batch_view_ct_temporal_region.m`、`batch_compare_aubry_coronal.m`、`batch_run_thalamus_kwave.m`**：均已清空个人默认路径（未传参时自动弹窗选择总目录、默认遍历全部存在的数字病例目录），推荐通过函数参数显式传入根目录与病例列表。
- **发布打包与编号映射（`packaging/`）**：`packaging/build_case_dataset.py` 将通过审核的内部数字病例目录按数值升序连续映射为 `CASE_1`–`CASE_209`、按 10 项确认文件名复制并进行 SHA-256 校验，同时输出 `ID_MAPPING.csv` 与 `MANIFEST.csv`（脚本在内部审计输出表中保留 `OLD_ID` 供溯源，最终公开发布于 Science Data Bank 的 `METADATA.xlsx` 已移除内部 `OLD_ID` 列）；`packaging/update_acoustic_medium_source.m` 将 `ACOUSTIC_MEDIUM.MAT` 内部的 `source_input_mat` 批量更新为跨平台相对路径 `CASE_xx/RECONSTRUCTION/CT_VOLUME.MAT`。
- **公开发布队列统计入口（`summarize_metadata.py`）**：论文中关于 209 例队列的年龄分布、临床诊断分布（`Others` 合并规则：样本数 `< 10` 的英文 `Clinical Groups` 合并为 `Others`，可通过 `--others-threshold` 调整）、CT 采集参数分布、丘脑靶点定位方法分布及缺失值统计，均可通过 `summarize_metadata.py` 直接读取公开的 `METADATA.xlsx` 自动生成。

## 10. 数据与代码许可及引用

- **代码许可证（MIT License）**：本目录全部代码按 **MIT License** 分发，完整许可文本见 [LICENSE](LICENSE)。代码仓库位于 <https://github.com/ydxhym/Pediatric-Skull-Acoustic-Dataset>，复用时建议在分析报告中注明所用的 release tag 或 commit identifier。
- **数据集许可证（CC BY 4.0）**：配套的 209 例儿童颅骨声学数据集发布于 Science Data Bank（<https://doi.org/10.57760/sciencedb.01afr>），采用 **Creative Commons Attribution 4.0 International（CC BY 4.0）** 许可协议；使用与再分发脑图谱需同时遵守 UNC–CEDARS INFANT 图谱发布条款。
- 发布或同步代码仓库时，请确保不包含原始受试者数据、未脱敏备份（`*_CT_original.*`）及本地运行产物。

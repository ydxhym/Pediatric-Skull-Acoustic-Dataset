# 儿童颅骨声学数据处理与仿真工具

Pediatric Skull Acoustic Data Processing and Simulation Tools

本目录包含 20 个 MATLAB 程序，用于儿童颅骨 CT 数据的交互标注、面部脱敏、声学介质构建、k-Wave 超声传播仿真，以及人工复核和数据集统计。

代码包含两条仿真分支：

- **颅外碗形声源仿真**：沿人工选择的颞部入射方向，分析左丘脑靶点附近的声压分布与局部峰值偏移。
- **丘脑内部点声源仿真**：在左丘脑掩膜质心放置单体素声源，生成全颅骨范围的声场和骨—水交界面响应，供后续训练任务使用。

本目录仅提供处理与仿真代码，不包含 CT、丘脑掩膜或仿真样本。丘脑分割及其与 CT 的配准需要预先完成；代码不包含机器学习模型训练程序。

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
| MATLAB | 源码主要按 R2022b 编写，部分复核工具也标注了 R2024a；其他版本需自行验证。 |
| Image Processing Toolbox | 骨分割清理、形态学脱敏、点源流程等。 |
| k-Wave | 两条仿真分支需要；需可访问 `kWaveGrid`、`kspaceFirstOrder3D` 等函数。 |
| Parallel Computing Toolbox 与兼容 GPU | 使用 MATLAB GPU 后端时需要；可显式选择 CPU。 |
| Medical Imaging Toolbox | 独立渲染工具 `render_skin_view.m` 使用 `medicalVolume` 读取数据时需要。 |
| 外部 mri_reface 结果 | 仅使用 `reface` 对比方法或 `untitled2.m` 时需要；本目录不执行 mri_reface。 |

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

以下示例使用同一组路径变量。建议先处理少量病例并人工查看结果，`caseIDs` 请替换为实际存在的编号。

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

单例程序还支持选择已有 `setup.mat` 重跑，以及通过 `run_thalamus_kwave_from_medium('replot')` 重绘已有结果。

### 4.5 分支 B：丘脑内部点声源训练数据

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
| [untitled2.m](untitled2.m) | 临时脚本：检查外部 mri_reface 结果并汇总 CSV；运行前需修改硬编码路径。 |
| [compare_aubry_coronal.m](compare_aubry_coronal.m) | 估计/确认骨阈值与致密骨端点，构建密度、声速和骨掩膜。 |
| [batch_compare_aubry_coronal.m](batch_compare_aubry_coronal.m) | 批量生成介质，支持自动确认及沿用既有 HU 设置重做。 |
| [view_skull_HU.m](view_skull_HU.m) | 交互查看颅骨 HU NRRD，调整阈值、着色和显示精度。 |
| [run_thalamus_kwave_from_medium.m](run_thalamus_kwave_from_medium.m) | 单例碗形声源 k-Wave 仿真、保存设置重跑与结果重绘。 |
| [batch_run_thalamus_kwave.m](batch_run_thalamus_kwave.m) | 批量运行碗形声源仿真，记录状态与耗时。 |
| [batch_thalamus_point_kwave.m](batch_thalamus_point_kwave.m) | 全颅骨范围的丘脑点声源仿真与训练样本导出。 |
| [batch_review_skull_nrrd.m](batch_review_skull_nrrd.m) | 人工复核颅骨/丘脑；当前主要读取 MAT，保存状态、备注和进度。 |
| [organize_smooth_files.m](organize_smooth_files.m) | 脱敏版正式改名、原版备份命名、介质来源路径和复核记录更新。 |
| [replace_case_folders.m](replace_case_folders.m) | 用重新定位后的 CT 和丘脑文件替换旧病例，后续产物需重新生成。 |
| [check_medium_redo.m](check_medium_redo.m) | 汇总介质日志，检查沿用 HU 重做的完成情况和相关结果状态。 |
| [dataset_summary.m](dataset_summary.m) | 汇总剔除、标注、脱敏、复核、介质及碗形仿真，导出逐例与汇总 CSV。 |

## 6. 输出文件

完成标注、介质生成及碗形声源仿真后的典型目录：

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
- **训练需保留离散化信息。**单体素源响应受网格间距影响，跨网格结果不能直接视为相同物理单极子；每例仅一个丘脑质心源，默认样本只覆盖 500 kHz。应按患者划分训练、验证和测试集。

本 README 根据当前源码整理，不构成端到端运行验证。定量使用前应完成实际 MATLAB/k-Wave 验证、网格收敛分析及材料参数验证。

## 9. 覆盖、清理与项目专用配置

| 工具 | 当前行为 |
| --- | --- |
| `batch_view_ct_temporal_region` | 默认病例 `1:10`，跳过已有 MAT；成功保存后清理该病例旧 `simulation_inputs` 和匹配的旧仿真输入 MAT。 |
| `batch_compare_aubry_coronal` | 默认处理全部数字病例、自动确认且允许覆盖；成功后删除介质输出目录中本轮开始前的旧文件，保留 `kwave_results` 子目录。 |
| `batch_run_thalamus_kwave` | 默认病例 `143:160`、GPU、允许覆盖；新仿真成功后删除旧运行目录。 |
| `smooth_cases` | 对指定病例重新生成 smooth 中间结果；发现 `_CT_original` 备份时跳过。 |
| `organize_smooth_files` | 默认预览并写统计表；传入 `true` 执行改名和关联路径更新。 |
| `replace_case_folders` | 默认预览；传入 `true` 仅复制新 CT 与丘脑 NRRD，随后永久删除旧病例目录及其标注、介质和仿真。 |
| `deface_annotation_mat` | 默认只检查；`checkOnly=false` 时写新 MAT，已有同名输出可能被替换。 |
| `batch_thalamus_point_kwave` | 默认不覆盖；相同输入与设置可续跑，不同输入或设置的已有结果需新目录或显式覆盖。 |

`dataset_summary.m` 的 `TOTAL_CASES=260`、剔除名单、重复病例组和重新标注名单属于原项目配置，并非对任意数据自动推断。该工具汇总碗形分支的 `results.mat`，不统计点源分支的 `training_case.mat`。部分脱敏和介质来源状态依据文件命名推断，应结合实际处理记录解释。

发布代码时，建议将数据、原始备份和仿真输出放在仓库目录之外，并检查待提交文件列表。论文引用、数据访问方式和软件许可证应根据项目正式发布信息另行补充。

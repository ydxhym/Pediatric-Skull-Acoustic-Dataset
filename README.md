# Pediatric Skull Acoustic Data Processing and Simulation Tools

**English** | [简体中文 (README_zh.md)](README_zh.md)

This repository contains the MATLAB and Python tools accompanying the dataset *"A Dataset of Three-Dimensional Sound Speed and Acoustic Pressure Fields for Ultrasound Propagation Through Pediatric Skulls"* (**209 children aged 1–36 months**, published as `CASE_1`–`CASE_209` on Science Data Bank).

The codebase supports:
- **Published dataset reading & case-level metric extraction** (no k-Wave required): minimal paired simulation viewer (`read_paired_simulation.m`), cohort-wide extractor for thresholds, dense-bone endpoints, high-HU saturation fractions, curvature radii, and pressure metrics (`extract_published_case_metrics.m`), and automated metadata summarization (`summarize_metadata.py`).
- **End-to-end CT processing, de-identification, acoustic medium construction, and k-Wave simulation**: interactive pose standardization & temporal entry picking, facial de-identification & QC, Aubry-style density/sound-speed mapping, 500 kHz bowl-source 3D k-Wave simulation, and 0.60 mm vs. 0.30 mm grid sensitivity verification.
- **Release packaging & ID-mapping traceability** (`packaging/`): deterministic mapping from internal numeric processing IDs to `CASE_1`–`CASE_209` with 10-file uppercase renaming, SHA-256 verification, and relative-path normalization inside `ACOUSTIC_MEDIUM.MAT`.
- **Optional extension (not included in the 209-case public release)**: full-skull thalamic point-source k-Wave generator (`batch_thalamus_point_kwave.m`, outputting `training_case.mat`).

> This repository provides code only and contains no patient CT volumes, anatomical labels, or simulation outputs. See Section 8 for data access and licenses.

---

## 1. Published Dataset Structure & Naming Convention

The public release on Science Data Bank (`https://doi.org/10.57760/sciencedb.01afr`) contains `METADATA.xlsx` and 209 case directories (`CASE_1`–`CASE_209`), each holding 10 standardized files across 3 subdirectories:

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

### Mapping Between Published Uppercase Files and Internal Processing Filenames

| Published Path (`CASE_<ID>/...`) | Internal Processing Filename | Format & Core Contents |
| --- | --- | --- |
| `RECONSTRUCTION/DE-IDENTIFIED_CT.NRRD` | `<ID>_CT.nrrd` | De-identified CT HU volume and spatial geometry. |
| `RECONSTRUCTION/LEFT_THALAMUS.NRRD` | `<ID>_Left_Thalamus.nrrd` | Binary (0/1) left-thalamus mask on the CT grid. |
| `RECONSTRUCTION/CT_VOLUME.MAT` | `<ID>_CT.mat` | MATLAB v7.3 (`simulation_input`): CT HU, masks, entry/target RAS coordinates (mm), ROI, pose transforms. |
| `SEGMENTATION/ACOUSTIC_MEDIUM.MAT` | `<ID>_CT_aubry_simulation_medium.mat` | MATLAB v7.3: `skull_mask`, `segmented_HU`, `density_kg_m3` (kg/m³), `sound_speed_m_s` (m/s), `threshold_HU`, `dense_bone_HU`, `ijk0_to_RAS_mm`, `source_input_mat`. |
| `SEGMENTATION/SKULL_HU_VOLUME.NRRD` | `<ID>_CT_skull_HU.nrrd` | Float32 skull HU volume (`NaN` outside bone) in aligned RAS geometry. |
| `SIMULATION/SIMULATION_SETUP.MAT` | `setup.mat` | MATLAB v7.3: acoustic-axis-aligned grid (`geom`), `medium`, `source`, `time`, `cfg`, `bone`, `thalamus`. Case-specific `geom.actual_radius_mm` and `geom.actual_diameter_mm` are stored here. |
| `SIMULATION/SIMULATION_RESULTS.MAT` | `results.mat` | MATLAB v7.3: `results.p_max_Pa`, `p_min_Pa`, `p_abs_peak_Pa` (full-window max absolute transient pressure, Pa), `p_rms_full_window_Pa` (full-window RMS, Pa), and `results.metrics` (target, thalamus, and 15 mm non-bone local peak metrics). |
| `SIMULATION/GEOMETRY_PREVIEW.PNG` | `geometry_preview.png` | 3D preview of skull, bowl source, entry point, and thalamic target. |
| `SIMULATION/PRESSURE_PREVIEW.PNG` | `pressure_CT.png` | Three orthogonal target-centered CT/pressure slices normalized to the case volume maximum (−6 dB ≈ half peak amplitude). |
| `SIMULATION/SUMMARY.TXT` | `summary.txt` | Plain-text run summary (geometry, clearance, pressure, and local peak metrics). |

### Coordinate Systems, Array Axis Order, and Units

- **MATLAB v7.3 array axis order**: On the acoustic-axis-aligned simulation grid (`SIMULATION_SETUP.MAT` and `SIMULATION_RESULTS.MAT`), dimensions 1, 2, and 3 correspond to local `x`, `y`, and `z` coordinates (`geom.x_mm`, `geom.y_mm`, `geom.z_mm`, in mm), respectively.
- **Units**: Coordinates and spacing in **mm** (k-Wave solver internally uses **m**), density in **kg/m³**, sound speed in **m/s**, pressure in **Pa**, time in **s** (`t_end_s`, `dt_s`).
- **CT grid vs. simulation grid**: Anatomical volumes (`DE-IDENTIFIED_CT.NRRD`, `LEFT_THALAMUS.NRRD`, `ACOUSTIC_MEDIUM.MAT`) reside on the original CT voxel grid linked to aligned RAS (mm) via `ijk0_to_RAS_mm`. Simulation arrays reside on a separate beam-aligned isotropic grid (0.60 mm) linked to aligned RAS (mm) via `geom.grid_ijk0_to_RAS_mm`.

---

## 2. Environment & Dependencies

| Component | Requirement & Scope |
| --- | --- |
| MATLAB | Compatible with R2022b–R2024a (published 209-case batch simulations ran in **MATLAB R2024a**). |
| k-Wave Toolbox | Required **only** to rerun 3D acoustic simulations (published dataset used **k-Wave v1.4.1**). **Not required** to read released files or extract metrics. |
| Image Processing Toolbox | Required for bone segmentation cleanup, morphological facial de-identification, and the optional point-source pipeline. |
| Parallel Computing Toolbox + CUDA GPU | Required only for GPU simulation backend (`'GPU'`); CPU execution (`'CPU'`) is supported without a GPU. |
| Medical Imaging Toolbox | Required only for standalone skin renderer `render_skin_view.m` (`medicalVolume`). |
| Python 3.10+ (standard library only) | Required for `summarize_metadata.py` and `packaging/build_case_dataset.py` (zero third-party packages). |

### Read-Only Tasks vs. Full Simulation Reruns

| Task | Software Needed | Notes |
| --- | --- | --- |
| Read `.NRRD` volumes | **No MATLAB / No k-Wave** | Open in 3D Slicer or generic NRRD libraries (e.g., Python `pynrrd`, SimpleITK). |
| Read v7.3 `.MAT` arrays | MATLAB (**no k-Wave**) or HDF5 tools | MATLAB v7.3 files are HDF5 containers; generic HDF5 tools (e.g., `h5py`) must account for MATLAB structs, object references, and Fortran/C axis order. |
| Summarize `METADATA.xlsx` | **Python 3.10+ only** (or Excel) | Run `python3 summarize_metadata.py METADATA.xlsx`. |
| Visualize paired sound speed & pressure (`read_paired_simulation.m`) | MATLAB (**no k-Wave**) | Interactive folder dialog; zero manual path editing. |
| Extract case-level HU thresholds, saturation fractions & curvature radii (`extract_published_case_metrics.m`) | MATLAB (**no k-Wave**) | Scans `CASE_1`–`CASE_209` and writes CSV summaries. |
| Rerun 3D simulations or 0.60/0.30 mm grid convergence | **MATLAB + k-Wave** | GPU mode additionally requires Parallel Computing Toolbox. |

---

## 3. Quick Start

### 3.1 Minimal Reading Example (Published Dataset, No k-Wave)

Corresponds to **Section 5.1 (Code 1)** of the manuscript:

```matlab
addpath('/path/to/Codes');

% Opens a folder picker for the extracted dataset root and displays CASE_1:
read_paired_simulation

% Or pass the dataset root and any case ID explicitly:
read_paired_simulation('/path/to/PEDIATRIC_SKULL_ACOUSTIC_DATASET', 'CASE_10');
```

### 3.2 Extract Case-Level Acoustic & Geometric Metrics (`CASE_1`–`CASE_209`, No k-Wave)

Extracts per-case `threshold_HU`, `dense_bone_HU`, skull voxel count, high-HU saturation count/fraction (`segmented_HU >= dense_bone_HU`), realized curvature radius (`actual_radius_mm`), discretized aperture (`actual_diameter_mm`), measured bone clearance, simulation duration, and pressure/local-peak metrics:

```matlab
[caseTable, summaryTable] = extract_published_case_metrics( ...
    '/path/to/PEDIATRIC_SKULL_ACOUSTIC_DATASET');
```

Outputs `published_case_metrics.csv` and `published_case_metrics_summary.csv` to a sibling folder (`CASE_METRICS_SUMMARY`) outside the dataset directory.

### 3.3 Automated Metadata Summary (`METADATA.xlsx`, Python Stdlib Only)

Generates reproducible age, diagnosis (with explicit `Others` pooling rule, default `n < 10`), CT acquisition parameter, thalamic localization method, and missing-value summary tables directly from `METADATA.xlsx`:

```bash
python3 summarize_metadata.py /path/to/METADATA.xlsx --out ./metadata_summary --others-threshold 10
```

### 3.4 Rerun a Single Simulation or 0.60/0.30 mm Grid Sensitivity Check (Requires k-Wave)

```matlab
addpath('/path/to/Codes');
addpath(genpath('/path/to/k-Wave'));

% Rerun from a published CASE_xx acoustic medium (auto-locates ../RECONSTRUCTION/CT_VOLUME.MAT):
medFile = '/path/to/PEDIATRIC_SKULL_ACOUSTIC_DATASET/CASE_10/SEGMENTATION/ACOUSTIC_MEDIUM.MAT';
runDir = run_thalamus_kwave_from_medium(medFile, 'GPU', false);

% Replot an existing published SIMULATION_RESULTS.MAT / SIMULATION_SETUP.MAT:
run_thalamus_kwave_from_medium('replot');

% Run matched 0.60 mm (PML=12, 7.2 mm) vs. 0.30 mm (PML=24, 7.2 mm) grid comparison:
[convTable, convDir] = run_thalamus_kwave_grid_convergence(medFile, 'GPU', false);
```

### 3.5 End-to-End Pipeline from Raw CT + Left-Thalamus NRRD

1. **Pose alignment & temporal entry selection**: `batch_view_ct_temporal_region(dataRoot, caseIDs, false, struct('thresholdHU', 300, 'stride', 1))`
2. **Facial de-identification (`smooth`) & QC**: `smooth_cases`, `check_smooth_face`, `organize_smooth_files`
3. **Skull segmentation & Aubry-style acoustic mapping**: `batch_compare_aubry_coronal(dataRoot, caseIDs, false, 0, false)`
4. **3D bowl-source k-Wave simulation**: `batch_run_thalamus_kwave(dataRoot, caseIDs, false, 'GPU')`
5. **Release packaging (`OLD_ID` → `CASE_1`–`CASE_209`) & relative-path normalization**:
   ```bash
   python3 packaging/build_case_dataset.py --source <raw_cases_dir> --metadata <source_metadata.xlsx> \
       --output <new_case_dataset_dir> --reports <audit_reports_dir> --apply
   ```
   ```matlab
   addpath('/path/to/Codes/packaging');
   update_acoustic_medium_source('<new_case_dataset_dir>', true);
   ```

---

## 4. File Index

| File | Purpose |
| --- | --- |
| [read_paired_simulation.m](read_paired_simulation.m) | Minimal interactive viewer for published `SIMULATION_SETUP.MAT` and `SIMULATION_RESULTS.MAT` (Manuscript Code 1; no k-Wave). |
| [extract_published_case_metrics.m](extract_published_case_metrics.m) | Batch extractor for case-level `threshold_HU`, `dense_bone_HU`, saturation fraction, curvature radii, clearances, and pressure metrics across `CASE_1`–`CASE_209` (no k-Wave). |
| [summarize_metadata.py](summarize_metadata.py) | Zero-dependency Python script summarizing age, diagnoses (`Others` pooling rule), CT acquisition parameters, localization methods, and missing-value counts directly from `METADATA.xlsx`. |
| [view_ct_temporal_region.m](view_ct_temporal_region.m) | Single-case GUI for skull pose standardization, HU threshold preview, temporal entry selection, and `simulation_input` MAT export. |
| [batch_view_ct_temporal_region.m](batch_view_ct_temporal_region.m) | Batch wrapper for `view_ct_temporal_region.m` with per-case CSV logging. |
| [deface_compare_batch.m](deface_compare_batch.m) | Generates `cut`, `smooth` (3D morphological opening/closing), or protected `reface` CT NRRDs and skin previews while preserving the acoustic beam/entry zone. |
| [deface_annotation_mat.m](deface_annotation_mat.m) | Verifies defaced NRRD compatibility against protected annotation regions and writes updated annotation MATs. |
| [smooth_cases.m](smooth_cases.m) | Runs `smooth` defacing and MAT update sequentially for specified cases. |
| [follow_smooth_mat.m](follow_smooth_mat.m) | Polls newly generated `*_CT_smooth.nrrd` files and produces matching `*_CT_smooth.mat` files. |
| [check_smooth_face.m](check_smooth_face.m) | Screens defaced CTs by facial skin-surface modification percentage. |
| [render_skin_view.m](render_skin_view.m) | Renders a skin isosurface (−300 HU) PNG from a CT NRRD (requires Medical Imaging Toolbox). |
| [compare_aubry_coronal.m](compare_aubry_coronal.m) | Temporal-normal HU threshold estimation, superior-80-mm P99 dense-bone endpoint selection, 3D skull cleanup, and Aubry-style density/sound-speed export. |
| [batch_compare_aubry_coronal.m](batch_compare_aubry_coronal.m) | Batch wrapper for `compare_aubry_coronal.m` (supports auto-accept and `reuseExistingHU`). |
| [view_skull_HU.m](view_skull_HU.m) | Interactive 3D viewer for `*_skull_HU.nrrd` / `SKULL_HU_VOLUME.NRRD`. |
| [run_thalamus_kwave_from_medium.m](run_thalamus_kwave_from_medium.m) | Single-case 500 kHz bowl-source k-Wave simulation, saved-setup rerun, and `'replot'` mode (supports published uppercase and legacy filenames). |
| [run_thalamus_kwave_from_medium_grid.m](run_thalamus_kwave_from_medium_grid.m) | Parameterized variant of `run_thalamus_kwave_from_medium.m` allowing `options` overrides (`grid_mm`, `pml_size`, `extra_cycles`, `max_voxels_with_pml`). |
| [run_thalamus_kwave_grid_convergence.m](run_thalamus_kwave_grid_convergence.m) | Runs matched 0.60 mm (PML=12) and 0.30 mm (PML=24) simulations on a case and exports pressure, peak-shift, and −3 dB main-lobe comparisons. |
| [batch_run_thalamus_kwave.m](batch_run_thalamus_kwave.m) | Unattended batch runner for `run_thalamus_kwave_from_medium.m` (auto-supports both published `CASE_1`–`CASE_209` directories and internal numeric directories). |
| [batch_thalamus_point_kwave.m](batch_thalamus_point_kwave.m) | **Optional extension** (outputs not part of the 209-case public release): full-skull thalamic point-source k-Wave generator (`training_case.mat`). |
| [batch_review_skull_nrrd.m](batch_review_skull_nrrd.m) | Interactive 3D QA review GUI for skull segmentation and left-thalamus placement. |
| [organize_smooth_files.m](organize_smooth_files.m) | Promotes verified `smooth` files to active `_CT.*` names, backs up originals to `_CT_original.*`, and updates linked paths. |
| [replace_case_folders.m](replace_case_folders.m) | **Historical internal curation tool**: replaces old case folders with re-localized left-thalamus inputs prior to re-running downstream steps. |
| [check_medium_redo.m](check_medium_redo.m) | Audits historical `batch_aubry_log_*.csv` runs after `reuseExistingHU` medium regeneration. |
| [dataset_summary.m](dataset_summary.m) | **Historical internal progress tracker** (internal ID pool 1–260; see Section 7). Not for published `METADATA.xlsx` summaries. |
| [packaging/build_case_dataset.py](packaging/build_case_dataset.py) | Release packager (`read_metadata.py`, `workstation_reports.py`): maps ascending internal numeric IDs to `CASE_1`–`CASE_N`, copies the 10 standardized files with SHA-256 verification, and writes `ID_MAPPING.csv` and `MANIFEST.csv`. |
| [packaging/update_acoustic_medium_source.m](packaging/update_acoustic_medium_source.m) | Updates `source_input_mat` inside `CASE_xx/SEGMENTATION/ACOUSTIC_MEDIUM.MAT` to portable relative paths (`CASE_xx/RECONSTRUCTION/CT_VOLUME.MAT`). |
| [LICENSE](LICENSE) | MIT License text. |

---

## 5. Default Modeling Parameters (Published 209-Case Bowl-Source Branch)

| Parameter | Value |
| --- | --- |
| Frequency | 500 kHz |
| Grid spacing | 0.60 mm (5.0 PPW in water at 500 kHz) |
| Source geometry | Nominal 50 mm aperture (49.8 mm discretized at 0.60 mm); case-specific curvature radius auto-designed to target the left-thalamus centroid with ≥ 1 mm minimum bone clearance |
| Excitation | Single 20-cycle sinusoidal burst with 2-cycle cosine onset/offset ramps; 1 Pa additive numerical pressure-source parameter (`source.p_mode = 'additive'`) |
| Time stepping / PML | CFL = 0.15; exterior PML = 12 grid points (7.2 mm); duration = burst + max propagation + 10 extra cycles |
| Medium mapping | Inside `skull_mask`: `f = clamp(HU / dense_bone_HU, 0, 1)`, `ρ = 1000 + 1100·f` kg/m³, `c = 1500 + 1400·f` m/s. Outside `skull_mask`: water (`1000` kg/m³, `1500` m/s). Attenuation: power-law `y = 1.1`, `0.002` (water) to `15` dB cm⁻¹ MHz⁻ʸ (dense-bone endpoint) interpolated by density fraction. |
| Pressure metrics | `p_max_Pa`, `p_min_Pa`, `p_abs_peak_Pa`, `p_rms_full_window_Pa` (over full simulation window); local peak searched within 15 mm radius of target excluding bone. |

---

## 6. Research Scope, Clinical Limitations & Machine-Learning Splits

- **Ethical scope & privacy**: Data and code are intended solely for research and methodological development within the approved ethics scope. Users **must not attempt to re-identify participants**; despite facial de-identification, residual anatomical features may still carry re-identification risk.
- **Not for clinical use**: Acoustic properties are model-based estimates rather than direct pediatric bone calibrations, the water-like background simplifies soft-tissue and air interfaces, and the 1 Pa additive source is a numerical parameter rather than a calibrated hardware output. **The dataset and simulation outputs must not be used directly for clinical diagnosis, treatment planning, safety-dose determination, or assessment of treatment efficacy.**
- **Scope of generalization**: Other frequencies, brain targets, transducer hardware, or multifocal strategies are potential research applications requiring independent modeling and validation.
- **Patient-level ML splits**: When used for machine-learning benchmarks, training, validation, and test splits must be partitioned by **individual child (`CASE_ID`)**; slices, derived records, and augmented samples from the same case must remain within the same split to prevent data leakage.
- **Metric interpretation**: `p_rms_full_window_Pa` is computed over the entire simulation window (including pre-arrival and decay) and varies with window length; volume-maximum normalization in `PRESSURE_PREVIEW.PNG` reflects relative intra-case pressure rather than calibrated skull transmission; `local_peak_distance_mm` is evaluated strictly within a 15 mm non-bone neighborhood of the prescribed target.

---

## 7. Historical Internal Scripts & Cohort Traceability (260 → 209)

To preserve end-to-end provenance, this repository retains internal processing-stage scripts used prior to final `CASE_1`–`CASE_209` packaging:

- **`dataset_summary.m`**: Tracks the pre-release internal numeric folder pool (`LEGACY_INTERNAL_TOTAL_CASES = 260`, overridable via a second argument). Reconciliation to the published 209-child cohort:
  - `260` internal numeric IDs − `3` initial CT screening exclusions (`SCREEN_OUT`: `[36 51 137]`) − `19` unannotatable skull defects (`NO_ANNOTATION`) − `19` duplicate-CT exclusions (`DUPLICATE_GROUPS`: 9 duplicate groups, all excluded) − `10` cases from the 20-case `REANNOTATE` list not retained in the final release (`[65 96 101 105 107 121 123 167 204 248]`; the other 10 cases were manually re-annotated and retained as `Manual annotation`) = **209 independent children**.
  - During release packaging (`packaging/build_case_dataset.py`), retained numeric IDs are sorted in ascending numeric order and mapped consecutively to `CASE_1`–`CASE_209`, with full mapping recorded in `ID_MAPPING.csv`. While `build_case_dataset.py` keeps `OLD_ID` in its internal audit build table for traceability, the internal `OLD_ID` column is removed from the public `METADATA.xlsx` prior to release on Science Data Bank.
  - For cohort summaries of the published `METADATA.xlsx`, always use **`summarize_metadata.py`** rather than `dataset_summary.m`.
- **`replace_case_folders.m`**: Historical internal curation script referencing the same 20-case `REANNOTATE` list prior to re-running downstream annotation, defacing, segmentation, and simulation.

---

## 8. Licenses & Citation

- **Code license**: Distributed under the **MIT License** (see [LICENSE](LICENSE)). Repository: <https://github.com/ydxhym/Pediatric-Skull-Acoustic-Dataset>. Please report the release tag or commit identifier used in your analyses.
- **Dataset license**: Deposited on Science Data Bank (<https://doi.org/10.57760/sciencedb.01afr>) under **CC BY 4.0** (<https://creativecommons.org/licenses/by/4.0/>). Use and redistribution of atlas-derived labels must also comply with the UNC–CEDARS INFANT atlas release terms.
- Do not commit raw clinical data, un-defaced backups (`*_CT_original.*`), or simulation outputs into this code repository.

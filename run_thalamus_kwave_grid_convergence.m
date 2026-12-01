function [summaryTable,outDir]=run_thalamus_kwave_grid_convergence(mediumFile,backendChoice,confirmGeometry,inputFile)
% RUN_THALAMUS_KWAVE_GRID_CONVERGENCE  Run matched 0.60/0.30 mm k-Wave simulations.
%
% Usage:
%   T = run_thalamus_kwave_grid_convergence
%   T = run_thalamus_kwave_grid_convergence('ACOUSTIC_MEDIUM.MAT','GPU',false)
%   T = run_thalamus_kwave_grid_convergence(mediumMAT,'GPU',false,linkedInputMAT)
%
% The medium MAT and linked simulation_input MAT must belong to the SAME case.
% If the fourth argument is omitted, the wrapper looks for CT_VOLUME.MAT in the
% medium folder, the published sibling folder (../RECONSTRUCTION/CT_VOLUME.MAT),
% and then the current folder. If the medium does not embed simulation_input,
% this file must contain the matching simulation_input.
%
% Grid settings:
%   0.60 mm: PMLSize 12 cells = 7.2 mm
%   0.30 mm: PMLSize 24 cells = 7.2 mm
% Both use the same medium MAT, entry, target, nominal source, CFL, waveform,
% extra simulation cycles, and post-processing definitions. Geometry is
% discretized independently on each grid; realized aperture, radius, source
% point count, domain extents, dt and Nt are reported in the output table.
%
% Outputs:
%   summaryTable - one table with 0.60, 0.30, difference and relative difference
%   outDir       - folder containing grid_convergence_summary.csv/.mat/.txt

if nargin<1 || isempty(mediumFile)
    scriptDir=fileparts(mfilename('fullpath'));
    mediumFile=fullfile(scriptDir,'ACOUSTIC_MEDIUM.MAT');
end
if nargin<2 || isempty(backendChoice),backendChoice='GPU';end
if nargin<3 || isempty(confirmGeometry),confirmGeometry=false;end
if nargin<4 || isempty(inputFile)
    inputFile='';
    mediumDir=fileparts(mediumFile);
    if isempty(mediumDir),mediumDir=pwd;end
    candidates={ ...
        fullfile(mediumDir,'CT_VOLUME.MAT'), ...
        fullfile(fileparts(mediumDir),'RECONSTRUCTION','CT_VOLUME.MAT'), ...
        fullfile(pwd,'CT_VOLUME.MAT')};
    for ci=1:numel(candidates)
        if isfile(candidates{ci})
            inputFile=candidates{ci};
            fprintf('使用默认定位/CT输入：%s\n',inputFile);
            break;
        end
    end
end

assert(isfile(mediumFile),'找不到介质MAT：%s',mediumFile);
required={'ijk0_to_RAS_mm','size_IJK','skull_mask','density_kg_m3', ...
    'sound_speed_m_s','threshold_HU','dense_bone_HU'};
info=whos('-file',mediumFile);
missing=setdiff(required,{info.name},'stable');
assert(isempty(missing), ...
    '请使用完整的Aubry介质MAT；缺少：%s。不要直接输入已保存的setup.mat。', ...
    strjoin(missing,', '));
assert(~isempty(which('run_thalamus_kwave_from_medium_grid')), ...
    '未找到 run_thalamus_kwave_from_medium_grid.m；请把它与原始函数放在同一目录或加入路径。');

baseOptions=struct();
if ~isempty(inputFile)
    assert(isfile(inputFile),'找不到定位/CT输入MAT：%s',inputFile);
    baseOptions.input_file_override=char(inputFile);
end

options06=baseOptions;
options06.grid_mm=0.60;
options06.pml_size=12;
options06.extra_cycles=10;
options06.max_voxels_with_pml=20e6;
options06.output_tag='grid_0p60';

options03=baseOptions;
options03.grid_mm=0.30;
options03.pml_size=24;
options03.extra_cycles=10;
options03.max_voxels_with_pml=80e6;
options03.output_tag='grid_0p30';

fprintf('\n=== Running 0.60 mm reference production grid ===\n');
run06=run_thalamus_kwave_from_medium_grid(mediumFile,backendChoice,confirmGeometry,options06);
assert(~isempty(run06)&&isfile(fullfile(run06,'setup.mat'))&&isfile(fullfile(run06,'results.mat')), ...
    '0.60 mm仿真未生成完整 setup.mat/results.mat。');

if ~isfield(options03,'input_file_override')
    setup06=load(fullfile(run06,'setup.mat'),'inputFile');
    if isfield(setup06,'inputFile') && isfile(char(setup06.inputFile))
        options03.input_file_override=char(setup06.inputFile);
    end
end

fprintf('\n=== Running 0.30 mm convergence grid ===\n');
fprintf('Note: 0.30 mm may require substantially more GPU memory and time.\n');
run03=run_thalamus_kwave_from_medium_grid(mediumFile,backendChoice,confirmGeometry,options03);
assert(~isempty(run03)&&isfile(fullfile(run03,'setup.mat'))&&isfile(fullfile(run03,'results.mat')), ...
    '0.30 mm仿真未生成完整 setup.mat/results.mat。');

fprintf('\n=== Building grid comparison table ===\n');
runA=loadRunMetrics(run06);
runB=loadRunMetrics(run03);
summaryTable=makeComparisonTable(runA,runB);

outDir=uniqueConvergenceDirectory(fileparts(mediumFile));
csvFile=fullfile(outDir,'grid_convergence_summary.csv');
matFile=fullfile(outDir,'grid_convergence_summary.mat');
txtFile=fullfile(outDir,'grid_convergence_notes.txt');
writetable(summaryTable,csvFile);
save(matFile,'summaryTable','run06','run03','runA','runB','-v7.3');
writeComparisonNotes(txtFile,runA,runB,summaryTable);

assignin('base','grid_convergence_table',summaryTable);
assignin('base','grid_convergence_run_0p60',run06);
assignin('base','grid_convergence_run_0p30',run03);

disp(summaryTable);
fprintf('\n0.60 mm run: %s\n',run06);
fprintf('0.30 mm run: %s\n',run03);
fprintf('Comparison CSV: %s\n',csvFile);
fprintf('Comparison MAT: %s\n',matFile);
fprintf('Comparison notes: %s\n',txtFile);
end

function run=loadRunMetrics(runDir)
setupFile=fullfile(runDir,'setup.mat');
resultsFile=fullfile(runDir,'results.mat');
S=load(setupFile,'cfg','geom','source','time','bone','thalamus');
R=load(resultsFile,'results');
assert(isfield(R.results,'p_abs_peak_Pa')&&isfield(R.results,'metrics'), ...
    'results.mat缺少 p_abs_peak_Pa 或 metrics：%s',resultsFile);
P=R.results.p_abs_peak_Pa;
N=double(S.geom.size(:).');
assert(isequal(size(P),N),'压力数组尺寸与geom.size不一致：%s',resultsFile);
mainlobe=measureMainLobe(P,S.bone,S.geom);
m=R.results.metrics;
run=struct;
run.runDir=runDir;
run.grid_mm=double(S.cfg.grid_mm);
run.pml_size=double(S.cfg.pml_size);
run.pml_mm=run.grid_mm*run.pml_size;
run.cfl=double(S.cfg.cfl);
run.extra_cycles=double(S.cfg.extra_cycles);
run.frequency_kHz=double(S.cfg.frequency_Hz)/1e3;
run.grid_size_x=N(1);run.grid_size_y=N(2);run.grid_size_z=N(3);
run.domain_x_span_mm=double(max(S.geom.x_mm)-min(S.geom.x_mm)+run.grid_mm);
run.domain_y_span_mm=double(max(S.geom.y_mm)-min(S.geom.y_mm)+run.grid_mm);
run.domain_z_span_mm=double(max(S.geom.z_mm)-min(S.geom.z_mm)+run.grid_mm);
run.voxels_with_pml_million=prod(N+2*run.pml_size)/1e6;
run.memory_estimate_GB=prod(N+2*run.pml_size)*300/1024^3;
run.dt_ns=double(S.time.dt_s)*1e9;
run.Nt=double(S.time.Nt);
run.t_end_us=double(S.time.t_end_s)*1e6;
run.actual_diameter_mm=double(S.geom.actual_diameter_mm);
run.actual_radius_mm=double(S.geom.actual_radius_mm);
run.source_points=double(nnz(S.source.p_mask));
run.bone_clearance_mm=double(S.geom.bone_clearance.measured_mm);
run.target_abs_peak_Pa=double(m.target_abs_peak_Pa);
run.thalamus_max_abs_peak_Pa=double(m.thalamus_max_abs_peak_Pa);
run.thalamus_mean_abs_peak_Pa=double(m.thalamus_mean_abs_peak_Pa);
run.local_peak_abs_Pa=double(m.local_peak_abs_Pa);
run.local_peak_distance_mm=double(m.local_peak_distance_mm);
run.local_peak_RAS_X_mm=double(m.local_peak_RAS_mm(1));
run.local_peak_RAS_Y_mm=double(m.local_peak_RAS_mm(2));
run.local_peak_RAS_Z_mm=double(m.local_peak_RAS_mm(3));
run.local_peak_near_search_boundary=double(m.local_peak_near_search_boundary);
run.mainlobe_reference_peak_Pa=mainlobe.reference_peak_Pa;
run.mainlobe_threshold_Pa=mainlobe.threshold_Pa;
run.mainlobe_x_mm=mainlobe.x_mm;
run.mainlobe_y_mm=mainlobe.y_mm;
run.mainlobe_z_mm=mainlobe.z_mm;
run.mainlobe_volume_mm3=mainlobe.volume_mm3;
run.mainlobe_voxels=mainlobe.voxel_count;
run.mainlobe_centroid_distance_mm=mainlobe.centroid_distance_mm;
run.elapsed_min=double(R.results.elapsed_s)/60;
run.local_peak_RAS_mm=double(m.local_peak_RAS_mm(:).');
run.mainlobe=mainlobe;
end

function T=makeComparisonTable(run06,run03)
defs={
'grid_mm','mm';
'pml_size','cells';
'pml_mm','mm';
'cfl','-';
'extra_cycles','cycles';
'frequency_kHz','kHz';
'grid_size_x','voxels';
'grid_size_y','voxels';
'grid_size_z','voxels';
'domain_x_span_mm','mm';
'domain_y_span_mm','mm';
'domain_z_span_mm','mm';
'voxels_with_pml_million','million';
'memory_estimate_GB','GB';
'dt_ns','ns';
'Nt','steps';
't_end_us','us';
'actual_diameter_mm','mm';
'actual_radius_mm','mm';
'source_points','points';
'bone_clearance_mm','mm';
'target_abs_peak_Pa','Pa';
'thalamus_max_abs_peak_Pa','Pa';
'thalamus_mean_abs_peak_Pa','Pa';
'local_peak_abs_Pa','Pa';
'local_peak_distance_mm','mm';
'local_peak_RAS_X_mm','mm';
'local_peak_RAS_Y_mm','mm';
'local_peak_RAS_Z_mm','mm';
'mainlobe_reference_peak_Pa','Pa';
'mainlobe_threshold_Pa','Pa';
'mainlobe_x_mm','mm';
'mainlobe_y_mm','mm';
'mainlobe_z_mm','mm';
'mainlobe_volume_mm3','mm^3';
'mainlobe_voxels','voxels';
'mainlobe_centroid_distance_mm','mm';
'local_peak_near_search_boundary','0/1';
'elapsed_min','min'};
n=size(defs,1);
Metric=defs(:,1);Unit=defs(:,2);
Grid_0p60=zeros(n,1);Grid_0p30=zeros(n,1);
for j=1:n
    Grid_0p60(j)=double(run06.(Metric{j}));
    Grid_0p30(j)=double(run03.(Metric{j}));
end
Difference=Grid_0p60-Grid_0p30;
RelativeDifferencePct_vs0p30=100*Difference./Grid_0p30;
RelativeDifferencePct_vs0p30(Grid_0p30==0)=NaN;
shift=norm(run06.local_peak_RAS_mm-run03.local_peak_RAS_mm);
Metric{end+1}='local_peak_grid_shift_mm';Unit{end+1}='mm';
Grid_0p60(end+1)=NaN;Grid_0p30(end+1)=NaN;
Difference(end+1)=shift;RelativeDifferencePct_vs0p30(end+1)=NaN;
T=table(Metric,Unit,Grid_0p60,Grid_0p30,Difference,RelativeDifferencePct_vs0p30);
end

function out=measureMainLobe(P,bone,g)
% -3 dB amplitude main lobe around the local non-bone peak within 15 mm.
region=reshape(g.x_mm.^2,[],1,1)+reshape(g.y_mm.^2,1,[],1)+reshape(g.z_mm.^2,1,1,[])<=15^2;
region=region&~bone;
ids=find(region);
assert(~isempty(ids),'Empty main-lobe search region.');
[peakValue,peakIndex]=max(P(ids));
peakLinear=ids(peakIndex);
threshold=double(peakValue)/sqrt(2);
candidate=region & P>=threshold;
mask=connectedSix(candidate,peakLinear);
[ii,jj,kk]=ind2sub(size(P),find(mask));
x=double(g.x_mm(ii));y=double(g.y_mm(jj));z=double(g.z_mm(kk));
h=double(g.grid_mm);
out=struct;
out.reference='Maximum absolute transient pressure within 15 mm of target, excluding bone';
out.reference_peak_Pa=double(peakValue);
out.threshold_Pa=threshold;
out.voxel_count=double(nnz(mask));
out.x_mm=double(max(x)-min(x)+h);
out.y_mm=double(max(y)-min(y)+h);
out.z_mm=double(max(z)-min(z)+h);
out.volume_mm3=double(nnz(mask))*h^3;
out.centroid_beam_mm=[mean(x),mean(y),mean(z)];
out.centroid_RAS_mm=(g.origin_RAS_mm(:)+g.basis_local_to_RAS*out.centroid_beam_mm(:)).';
out.centroid_distance_mm=norm(out.centroid_beam_mm);
end

function mask=connectedSix(candidate,seed)
% Small toolbox-free 6-connected flood fill from the local peak voxel.
sz=size(candidate);
capacity=max(1,nnz(candidate));
stack=zeros(capacity,1,'uint32');
mask=false(sz);
mask(seed)=true;
stack(1)=uint32(seed);top=1;
while top>0
    current=double(stack(top));top=top-1;
    [i,j,k]=ind2sub(sz,current);
    ii=[i-1,i+1,i,i,i,i];
    jj=[j,j,j-1,j+1,j,j];
    kk=[k,k,k,k,k-1,k+1];
    valid=ii>=1&ii<=sz(1)&jj>=1&jj<=sz(2)&kk>=1&kk<=sz(3);
    for q=1:6
        if ~valid(q),continue;end
        next=sub2ind(sz,ii(q),jj(q),kk(q));
        if candidate(next)&&~mask(next)
            mask(next)=true;
            top=top+1;
            stack(top)=uint32(next);
        end
    end
end
end

function outDir=uniqueConvergenceDirectory(parent)
root=fullfile(parent,'kwave_results','grid_convergence');
if ~exist(root,'dir'),mkdir(root);end
stamp=char(datetime('now','Format','yyyyMMdd_HHmmss'));
outDir=fullfile(root,stamp);n=1;
while exist(outDir,'dir')
    outDir=fullfile(root,sprintf('%s_%d',stamp,n));n=n+1;
end
[ok,msg]=mkdir(outDir);
assert(ok,'Cannot create comparison directory: %s',msg);
end

function writeComparisonNotes(file,run06,run03,T)
fid=fopen(file,'w');assert(fid>=0,'Cannot write notes file.');
c=onCleanup(@()fclose(fid)); %#ok<NASGU>
fprintf(fid,'Matched 0.60/0.30 mm k-Wave grid comparison\n');
fprintf(fid,'Generated: %s\n\n',char(datetime('now','Format','yyyy-MM-dd HH:mm:ss')));
fprintf(fid,'Both grids were generated from the same Aubry medium MAT and linked simulation input.\n');
fprintf(fid,'0.60 mm uses PMLSize %d = %.1f mm; 0.30 mm uses PMLSize %d = %.1f mm.\n', ...
    run06.pml_size,run06.pml_mm,run03.pml_size,run03.pml_mm);
fprintf(fid,'Both use CFL %.4g and %.4g additional acoustic cycles.\n\n',run06.cfl,run06.extra_cycles);
fprintf(fid,'Geometry is discretized independently on each grid. Realized aperture, radius, source points, physical domain spans, dt and Nt are included in the table and should be reported with the comparison.\n');
fprintf(fid,'The main lobe is the 6-connected component above local_peak/sqrt(2), where local_peak is the maximum absolute transient pressure within 15 mm of the target excluding threshold bone. Dimensions include the outer voxel extent.\n');
fprintf(fid,'Relative differences use the 0.30 mm result as denominator. local_peak_grid_shift_mm is the RAS distance between the two local peak positions.\n\n');
fprintf(fid,'0.60 mm run: %s\n',run06.runDir);
fprintf(fid,'0.30 mm run: %s\n\n',run03.runDir);
fprintf(fid,'Summary table:\n');
fprintf(fid,'%s\n',evalc('disp(T)'));
end

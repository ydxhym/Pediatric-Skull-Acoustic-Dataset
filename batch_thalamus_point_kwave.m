function summary = batch_thalamus_point_kwave(inputRoot, outputRoot, options)
% BATCH_THALAMUS_POINT_KWAVE  Full-skull point-source k-Wave training batch.
% MATLAB R2022b; k-Wave; Image Processing Toolbox. GPU additionally needs PCT.
% Search recursively for *_aubry_simulation_medium.mat. Never opens per-case dialogs.
%   batch_thalamus_point_kwave
%   batch_thalamus_point_kwave('D:\cases')
%   batch_thalamus_point_kwave('D:\cases','D:\point500',struct('backend','CPU'))
% Each source is the centroid of the saved LEFT-thalamus binary mask in RAS mm.
% Geometry is target-anchored: the point source is EXACTLY on a grid node.
% Entire stored skull + water margin is used, not a beam-aligned crop.
% A sustained ramped 500-kHz sinusoid illuminates all directions.
% Final-window labels: volume |p| peak; skull/water interface phasor and RMS.
% Full 4-D volume waveforms are deliberately not allocated.
% A completed case is atomically saved before previews; previews cannot lose it.
% Failed cases are logged and skipped; reruns resume matching completed cases.
%
% 中文使用说明
% 1. 将本文件放到 MATLAB 路径中，先 addpath(genpath('你的k-Wave目录'))。
% 2. 运行 batch_thalamus_point_kwave，选择所有病例介质MAT所在的总文件夹。
%    脚本递归寻找 *_aubry_simulation_medium.mat，不是直接读取NRRD。
% 3. 每个介质MAT须含 simulation_input，或 source_input_mat 指向同一病例的
%    定位MAT；其中应有 thalamus_mask、mask_geometry、coordinate_system、
%    length_unit。关联路径失效且无法唯一找回时，记录失败并跳过，不弹窗。
% 4. 默认500 kHz、单网格点声源，位置为左丘脑二值掩膜的真实体素质心。
%    持续正弦在5周期内平滑开启；不是外部碗形换能器，也不是瞬时p0源。
% 5. 整个已分割颅骨加10 mm水边界，PML在域外；不裁成局部声束区域。
%    默认0.8 mm，资源不足时逐步放宽到最多1.0 mm，且最少3点/波长。
%    不会为满足显存限制截掉颅骨。仍放不下则跳过。
% 6. 默认使用可用GPU，无GPU则CPU。单例GPU出错后直接跳过；不自动重算。
% 7. 相同输入/设置的完成文件可续跑。变更设置后用新输出文件夹，或显式
%    options.overwrite=true。输入变更用文件大小与修改时间识别，非内容哈希。
%
% 示例：
%   summary=batch_thalamus_point_kwave('D:\病例介质','D:\丘脑点源500k');
%   opt=struct('backend','CPU');
%   summary=batch_thalamus_point_kwave('D:\病例介质','D:\丘脑点源CPU',opt);
% 固定网格训练（超限病例会跳过，而不改变间距）：
%   opt=struct('grid_mm',0.8,'allow_grid_coarsening',false);
% 保存交界面最后10周期的完整时域波形（显著增大文件）：
%   opt=struct('save_surface_waveforms',true);
% 提高稳态收敛余量：opt=struct('settle_cycles',80);
%
% 每例保存 training_case.mat（v7.3）：
%   medium: sound_speed(m/s), density(kg/m^3), alpha_coeff, alpha_power。
%   skull / thalamus: 仿真网格上的二值掩膜。
%   geom: RAS坐标、源点、网格、IJK0到RAS矩阵、原CT几何。
%   labels.p_abs_peak_Pa: 最后记录窗口的三维最大绝对声压，单位Pa。
%       不是声能，也不含三维复声场或三维RMS。
%   surface: 内外骨-水交界面两侧的坐标/索引、幅值、相位、复声压、
%       RMS和相对数值声源的复数响应；is_bone_voxel区分骨侧和水侧。
%       exterior_reachable_candidate仅作外界可达水的候选，开放颅底时可能
%       混入颅内水，不能直接当作已验证的解剖学外骨面。
%   surface.steady_valid: 近稳态、信号足够强的点；其余点需筛选或延长仿真。
%   surface.p_time_Pa: 仅在save_surface_waveforms=true时保存。
%   sourceSpec / time / cfg / modelNotes / provenance / completion: 源、时序、
%       参数、模型限制、来源与完成状态。preview.png仅用于查看。
% 总目录batch_log.csv逐例更新；失败原因在各病例failure.txt中。
% Completed_QCWarning表示结果已保存但稳态质检未通过，应筛选或重算。
% 自动选训练样本时检查completion.training_eligible（并人工审核骨与配准）。
%
% 训练建议：固定频率500 kHz得到的模型只验证该频率；如要跨频率预测，
% 必须增加不同频率样本，并把频率作为模型输入。先用同一网格间距训练，
% 或显式输入实际间距；不同病例数组尺寸可变，训练端需分块/坐标网络/掩膜。
% 单体素数值源强不是标定声功率，跨网格不能直接当作相同物理单极子比较。
% 一个病例只有一个丘脑质心源，只覆盖这种任务，不支持任意源位置泛化。
% 按患者划分训练/验证/测试集，不能把同患者不同切片拆到不同集合。
% 本模型沿用颅骨/水流体近似，不含软组织差异和剪切波。传播时间按最远
% 边界和最低声速留足余量，但不能保证每处外骨面都有可检测信号。
% 当前文件做过语法与独立数值检查，未在此环境中执行真实MATLAB/k-Wave仿真。

if nargin<1 || isempty(inputRoot)
    inputRoot=uigetdir(pwd,'Select parent folder containing Aubry medium MAT files');
    if isequal(inputRoot,0),summary=table;return;end
end
inputRoot=absolutePath(inputRoot);
if nargin<2 || isempty(outputRoot),outputRoot=fullfile(inputRoot,'thalamus_point_500kHz');end
outputRoot=absolutePath(outputRoot);
if nargin<3,options=struct;end
cfg=defaultOptions(options);
assert(isfolder(inputRoot),'Input folder does not exist: %s',inputRoot);
if ~isfolder(outputRoot),mkdir(outputRoot);end
assert(exist('kWaveGrid','class')==8 || exist('kWaveGrid','file')==2, ...
    'Add the k-Wave toolbox to the MATLAB path first.');
assert(exist('kspaceFirstOrder3D','file')==2,'kspaceFirstOrder3D is not on the path.');
assert(exist('imerode','file')==2 && exist('imfill','file')==2, ...
    'Image Processing Toolbox is required.');
files=dir(fullfile(inputRoot,'**','*_aubry_simulation_medium.mat'));
assert(~isempty(files),'No *_aubry_simulation_medium.mat files found.');
[~,order]=sort(string(fullfile({files.folder},{files.name})));files=files(order);
rows=repmat(emptyRow,0,1);
for n=1:numel(files)
    f=fullfile(files(n).folder,files(n).name);
    rel=relativePath(files(n).folder,inputRoot);
    [~,base]=fileparts(f);base=regexprep(base,'_aubry_simulation_medium$','');
    out=fullfile(outputRoot,rel,base);
    row=emptyRow;row.Case=string(base);row.Input=string(f);row.Output=string(out);
    fprintf('\n[%d/%d] %s\n',n,numel(files),f);timer=tic;
    try
        if ~isfolder(out),mkdir(out);end
        info=oneCase(f,out,cfg);
        row.Status=string(info.status);row.Grid_mm=info.grid_mm;
        row.Nx=info.N(1);row.Ny=info.N(2);row.Nz=info.N(3);
        row.Nt=info.Nt;row.InterfacePoints=info.n_interface;
        row.SteadyBadFraction=info.steady_bad_fraction;
        row.Backend=string(info.backend);row.Message=string(info.message);
        fprintf('%s; h=%.3f mm, grid=%d x %d x %d\n', ...
            row.Status,row.Grid_mm,row.Nx,row.Ny,row.Nz);
    catch ME
        row.Status="Failed";row.Message=string(ME.message);
        fprintf(2,'SKIPPED: %s\n',ME.message);
        % All large case arrays leave scope when oneCase throws.
        try
            if isfolder(out)
                fid=fopen(fullfile(out,'failure.txt'),'w','n','UTF-8');
                if fid>=0
                    closer=onCleanup(@()fclose(fid));
                    fprintf(fid,'%s\n\n%s\n',datestr(now,31),getReport(ME,'extended','hyperlinks','off'));
                    clear closer;
                end
            end
        catch
        end
    end
    row.Elapsed_s=toc(timer);rows(end+1)=row; %#ok<AGROW>
    % Incremental log. A log-write error must not discard subsequent cases.
    try
        writeLog(rows,fullfile(outputRoot,'batch_log.csv'));
    catch logError
        warning('Batch:LogWrite','Could not update batch_log.csv: %s',logError.message);
    end
    drawnow;
end
summary=struct2table(rows);
fprintf('\nBatch finished. Results: %s\n',outputRoot);
disp(summary(:,{'Case','Status','Grid_mm','Elapsed_s'}));
end

function cfg=defaultOptions(user)
cfg=struct;
cfg.frequency_Hz=500e3;
cfg.grid_mm=0.8;                    % first choice; use 0.6 if resources permit
cfg.allow_grid_coarsening=true;     % false: use exactly grid_mm for every case
cfg.grid_step_mm=0.05;
cfg.max_grid_mm=1.0;                % NEVER exceed minimum PPW or this limit
cfg.min_points_per_wavelength=3;
cfg.max_voxels_with_PML=30e6;
cfg.water_margin_mm=10;
cfg.pml_size=12;
cfg.cfl=0.15;
cfg.backend='AUTO';                % AUTO: available MATLAB GPU, otherwise CPU
cfg.gpu_memory_fraction=0.70;       % planning limit; not a memory guarantee
cfg.estimated_bytes_per_voxel=400;
cfg.max_trace_memory_GB=1.5;        % final-window interface waveforms on solver device
cfg.ramp_cycles=5;
cfg.settle_cycles=40;              % after conservative propagation allowance
cfg.record_cycles=10;
cfg.travel_time_factor=2.0;
cfg.source_amplitude_Pa=1;         % numerical additive-source parameter
cfg.water_c=1500;
cfg.water_rho=1000;
cfg.water_alpha=0.002;              % dB/(MHz^y cm), as in previous script
cfg.bone_rho_endpoint=2100;
cfg.bone_alpha=15;
cfg.alpha_power=1.1;
cfg.steady_relative_tolerance=0.10;
cfg.steady_residual_tolerance=0.10;
cfg.max_steady_bad_fraction=0.10;
cfg.phase_amplitude_floor_relative=1e-4;
cfg.save_surface_waveforms=false;  % phasors are always saved
cfg.make_preview=true;
cfg.overwrite=false;
cfg.code_version='1.0.0';
assert(isstruct(user)&&isscalar(user),'options must be a scalar struct.');
keys=fieldnames(user);
for k=1:numel(keys)
    assert(isfield(cfg,keys{k}),'Unknown option: %s',keys{k});
    cfg.(keys{k})=user.(keys{k});
end
assert(isscalar(cfg.frequency_Hz)&&isfinite(cfg.frequency_Hz)&&cfg.frequency_Hz>0,'Invalid frequency.');
assert(cfg.grid_mm>0&&cfg.grid_step_mm>0&&cfg.max_grid_mm>=cfg.grid_mm,'Invalid grid settings.');
assert(cfg.cfl>0&&cfg.cfl<=0.3&&cfg.pml_size>=8&&mod(cfg.pml_size,1)==0,'Invalid CFL/PML.');
assert(cfg.record_cycles>=4&&mod(cfg.record_cycles,1)==0,'Use at least 4 integer recording cycles.');
assert(cfg.water_margin_mm>=2*cfg.max_grid_mm,'Water margin is too small.');
assert(cfg.min_points_per_wavelength>=3&&cfg.travel_time_factor>=1,'Invalid accuracy/propagation setting.');
assert(cfg.ramp_cycles>=1&&cfg.settle_cycles>=0&&cfg.max_trace_memory_GB>0,'Invalid time/memory settings.');
assert(cfg.bone_rho_endpoint>cfg.water_rho&&cfg.water_c>0&&cfg.water_rho>0,'Invalid medium endpoints.');
assert(isfinite(cfg.source_amplitude_Pa)&&cfg.source_amplitude_Pa>0,'Invalid source amplitude.');
assert(cfg.alpha_power>0&&cfg.alpha_power<3&&abs(cfg.alpha_power-1)>1e-8,'Unsupported absorption exponent.');
assert(cfg.gpu_memory_fraction>0&&cfg.gpu_memory_fraction<1,'Invalid GPU budget.');
assert(ismember(upper(string(cfg.backend)),["AUTO","GPU","CPU"]),'backend must be AUTO/GPU/CPU.');
end

function row=emptyRow
row=struct('Case',"",'Status',"",'Grid_mm',NaN,'Nx',NaN,'Ny',NaN,'Nz',NaN, ...
    'Nt',NaN,'InterfacePoints',NaN,'SteadyBadFraction',NaN,'Backend',"", ...
    'Elapsed_s',NaN,'Input',"",'Output',"",'Message',"");
end

function info=oneCase(file,out,cfg)
vars=whos('-file',file);names={vars.name};
required={'ijk0_to_RAS_mm','size_IJK','skull_mask','density_kg_m3','sound_speed_m_s'};
assert(all(ismember(required,names)),'Not a complete Aubry medium MAT: %s',file);
meta=load(file,'ijk0_to_RAS_mm','size_IJK','source_input_mat','threshold_HU','dense_bone_HU');
[inputFile,inputStamp]=linkedInput(file,meta,names);
provenance=struct('medium_file',file,'medium_stamp',fileStamp(file), ...
    'input_file',inputFile,'input_stamp',inputStamp,'options_json',jsonencode(cfg));
resultFile=fullfile(out,'training_case.mat');
if isfile(resultFile)&&~cfg.overwrite
    old=load(resultFile,'provenance','completion');
    if isfield(old,'completion')&&isfield(old,'provenance')&&isequaln(old.provenance,provenance)
        info=old.completion;info.status='Resumed';return;
    end
    error('Batch:ExistingDifferent','Existing training_case.mat has different inputs/settings. Choose a new output folder or set overwrite=true.');
end
D=load(inputFile,'simulation_input');
assert(isfield(D,'simulation_input'),'Linked input lacks simulation_input.');
d=D.simulation_input;clear D;
assert(isfield(d,'thalamus_mask')&&isfield(d,'mask_geometry'),'Missing thalamus mask or geometry.');
assert(isfield(d,'coordinate_system')&&strcmpi(d.coordinate_system,'RAS'), ...
    'Input coordinate system must explicitly be RAS.');
assert(isfield(d,'length_unit')&&strcmpi(d.length_unit,'mm'),'Input length unit must be mm.');
maskA=checkedAffine(d.mask_geometry.ijk0_to_RAS_mm);
maskN=double(d.mask_geometry.size_IJK(:).');
assert(isequal(size3(d.thalamus_mask),maskN),'Thalamus dimensions disagree with geometry.');
assert(all(isfinite(d.thalamus_mask(:)))&&all(d.thalamus_mask(:)==0|d.thalamus_mask(:)==1), ...
    'Expected a binary LEFT-thalamus mask, not a multi-label atlas.');
thal=logical(d.thalamus_mask);
[centroidIJK0,nThalamus]=maskCentroid(thal);
assert(nThalamus>0,'Empty thalamus mask.');
sourceRAS=maskA(1:3,1:3)*centroidIJK0(:)+maskA(1:3,4);
A=checkedAffine(meta.ijk0_to_RAS_mm);originalN=double(meta.size_IJK(:).');
assert(numel(originalN)==3&&all(originalN>=2),'Invalid medium dimensions.');
if isfield(d,'ct_geometry')
    ctA=double(d.ct_geometry.ijk0_to_RAS_mm);
    assert(isequal(size(ctA),[4 4])&&max(abs(ctA(:)-A(:)))<1e-5, ...
        'Linked CT and medium affine do not match; possible case mismatch.');
    assert(isequal(double(d.ct_geometry.size_IJK(:).'),originalN),'Linked CT size mismatch.');
end
clear d;
S=load(file,'skull_mask');
assert(all(isfinite(S.skull_mask(:)))&&all(S.skull_mask(:)==0|S.skull_mask(:)==1), ...
    'Stored skull_mask is not binary.');
boneOriginal=logical(S.skull_mask);clear S;
assert(isequal(size3(boneOriginal),originalN)&&any(boneOriginal(:)),'Empty/wrong-sized skull.');
[loBone,hiBone,touchesCT]=boneWorldBounds(boneOriginal,A);
q=A\[sourceRAS;1];assert(all(q(1:3)>=0)&all(q(1:3)<=originalN(:)-1),'Thalamus centroid lies outside the medium.');
[castMode,backend,gpuBudget]=selectBackend(cfg);
% Read the actual minimum original sound speed, not a hard-coded bone value.
S=load(file,'sound_speed_m_s');assert(isequal(size3(S.sound_speed_m_s),originalN),'Wrong speed dimensions.');
checkPositive(S.sound_speed_m_s,'Original sound speed');
cMin=min(cfg.water_c,double(min(S.sound_speed_m_s(:))));
cMax=max(cfg.water_c,double(max(S.sound_speed_m_s(:))));
cF=griddedInterpolant(single(S.sound_speed_m_s),'linear','none');clear S;
[h,x,y,z,N,gridPlan]=planGrid(loBone,hiBone,sourceRAS,cfg,cMin,gpuBudget);
fprintf('Full skull grid: %d x %d x %d, h=%.3f mm; %.2f M with PML\n',N,h,gridPlan.voxels_with_PML/1e6);
if h>cfg.grid_mm+1e-8,fprintf('Grid coarsened from %.3f to %.3f mm; saved in geom/cfg.\n',cfg.grid_mm,h);end
geom=struct('axis_order','RAS_X_Y_Z','size_IJK',N,'spacing_mm',[h h h], ...
    'x_relative_mm',x,'y_relative_mm',y,'z_relative_mm',z, ...
    'origin_relative_to_source_mm',[x(1) y(1) z(1)],'source_RAS_mm',sourceRAS.', ...
    'source_definition','Centroid of binary left-thalamus voxels transformed to RAS', ...
    'original_thalamus_voxels',nThalamus,'original_thalamus_centroid_IJK0',centroidIJK0, ...
    'original_ijk0_to_RAS_mm',A,'original_size_IJK',originalN, ...
    'original_skull_world_bounds_mm',[loBone;hiBone], ...
    'original_skull_touches_CT_boundary',touchesCT, ...
    'ijk0_to_RAS_mm',[h*eye(3),sourceRAS+[x(1);y(1);z(1)];0 0 0 1], ...
    'grid_plan',gridPlan);
geom.source_subscript1=1-round([x(1) y(1) z(1)]/h);
sourceLinear=sub2ind(N,geom.source_subscript1(1),geom.source_subscript1(2),geom.source_subscript1(3));
% Interpolate in slabs; never create full double 3-D coordinate meshes.
medium=struct;medium.sound_speed=sampleVolume(cF,A,sourceRAS,x,y,z,cfg.water_c);clear cF;
boneF=griddedInterpolant(single(boneOriginal),'nearest','none');
skull=sampleVolume(boneF,A,sourceRAS,x,y,z,0)>=0.5;clear boneF boneOriginal;
S=load(file,'density_kg_m3');assert(isequal(size3(S.density_kg_m3),originalN),'Wrong density dimensions.');
checkPositive(S.density_kg_m3,'Original density');
rhoF=griddedInterpolant(single(S.density_kg_m3),'linear','none');clear S;
medium.density=sampleVolume(rhoF,A,sourceRAS,x,y,z,cfg.water_rho);clear rhoF;
medium.sound_speed(~skull)=cfg.water_c;medium.density(~skull)=cfg.water_rho;
checkPositive(medium.sound_speed,'Resampled sound speed');checkPositive(medium.density,'Resampled density');
assert(any(skull(:)),'No skull survived resampling.');
assert(~skull(sourceLinear),'Thalamus centroid is inside segmented bone. Check registration.');
assert(~any(reshape(skull([1 end],:,:),[],1))&&~any(reshape(skull(:,[1 end],:),[],1))&& ...
    ~any(reshape(skull(:,:,[1 end]),[],1)),'Skull meets the simulation boundary.');
thalF=griddedInterpolant(single(thal),'nearest','none');clear thal;
thalamus=sampleVolume(thalF,maskA,sourceRAS,x,y,z,0)>=0.5;clear thalF;
assert(any(thalamus(:))&&thalamus(sourceLinear),'Source is outside the resampled left-thalamus mask.');
medium.alpha_coeff=attenuationMap(medium.density,skull,cfg);
medium.alpha_power=cfg.alpha_power;
% A 6-neighbour interface records BOTH inner and outer bone faces AND the
% neighbouring water voxels. This
% avoids calling intracranial water "outside" when a skull is open at CT base.
cross=false(3,3,3);cross(2,2,:)=true;cross(2,:,2)=true;cross(:,2,2)=true;
interface=(skull&~imerode(skull,cross))|(~skull&imdilate(skull,cross));
interfaceIDs=find(interface);nInterface=numel(interfaceIDs);
assert(nInterface>0,'No skull/water interface points.');
% Optional exterior-reachable candidate is QC ONLY; not an anatomical label.
filled=imfill(skull,6,'holes');
outsideWater=~filled;
exteriorCandidate=interface&outsideWater;clear filled outsideWater;
surface=struct('linear_index1',uint32(interfaceIDs),'size_IJK',N, ...
    'definition','All bone/water face interfaces: bone boundary AND adjacent water voxels; inner AND outer interfaces', ...
    'is_bone_voxel',skull(interfaceIDs), ...
    'exterior_reachable_candidate',exteriorCandidate(interfaceIDs), ...
    'exterior_candidate_caveat','Open skull/CT base can connect intracranial and exterior water; not validated anatomical outer table');
[ii,jj,kk]=ind2sub(N,interfaceIDs);
surface.RAS_mm=single([sourceRAS(1)+x(ii(:)).',sourceRAS(2)+y(jj(:)).',sourceRAS(3)+z(kk(:)).']);
clear ii jj kk interface exteriorCandidate;
kgrid=kWaveGrid(N(1),h*1e-3,N(2),h*1e-3,N(3),h*1e-3);
% Straight-path/min-speed estimate with a generous factor. Reflections and
% arbitrarily weak transmitted signals cannot be guaranteed by geometry alone.
farMM=norm(max(abs([x(1) y(1) z(1)]),abs([x(end) y(end) z(end)])));
travelBound=farMM*1e-3/cMin;
recordStartRequested=(cfg.ramp_cycles+cfg.settle_cycles)/cfg.frequency_Hz+cfg.travel_time_factor*travelBound;
tEnd=recordStartRequested+cfg.record_cycles/cfg.frequency_Hz;
kgrid.makeTime([cMin cMax],cfg.cfl,tEnd);
if exist('checkStability','file')==2
    stableDt=checkStability(kgrid,medium);
    if isfinite(stableDt)&&kgrid.dt>0.9*stableDt
        kgrid.setTime(ceil(tEnd/(0.9*stableDt))+1,0.9*stableDt);
    end
end
t=double(kgrid.t_array);startIndex=find(t>=recordStartRequested,1);
assert(~isempty(startIndex),'No recording window.');
nRecord=kgrid.Nt-startIndex+1;
traceBytes=4*double(nInterface)*double(nRecord);
assert(traceBytes<=cfg.max_trace_memory_GB*1024^3, ...
    'Final-window traces need %.2f GiB (limit %.2f). Increase max_trace_memory_GB or use a coarser supported grid.', ...
    traceBytes/1024^3,cfg.max_trace_memory_GB);
if isfinite(gpuBudget)
    estimate=gridPlan.voxels_with_PML*cfg.estimated_bytes_per_voxel+traceBytes;
    assert(estimate<=gpuBudget,'Estimated GPU use %.2f GiB exceeds planning budget %.2f GiB. Try CPU or a coarser grid.',estimate/1024^3,gpuBudget/1024^3);
end
time=struct('dt_s',kgrid.dt,'Nt',kgrid.Nt,'t_end_s',t(end),'record_start_index1',startIndex, ...
    'record_time_s',t(startIndex:end),'nominal_farthest_travel_s',travelBound, ...
    'recording_definition','Final near-steady window after propagation allowance and settling; not full-transient statistics');
ramp=min(1,t/(cfg.ramp_cycles/cfg.frequency_Hz));envelope=0.5*(1-cos(pi*ramp));
source=struct('p_mask',false(N),'p_mode','additive');source.p_mask(sourceLinear)=true;
source.p=single(cfg.source_amplitude_Pa*envelope.*sin(2*pi*cfg.frequency_Hz*t));
sensor=struct('mask',false(N),'record',{{'p','p_rms','p_max_all','p_min_all'}}, ...
    'record_start_index',startIndex);sensor.mask(interfaceIDs)=true;
fprintf('Point source RAS [%.3f %.3f %.3f] mm; f=%.0f kHz; %d time steps\n',sourceRAS,cfg.frequency_Hz/1e3,kgrid.Nt);
fprintf('Recording %d interface points x %d samples (%.2f GiB). Backend: %s\n',nInterface,nRecord,traceBytes/1024^3,backend);
timer=tic;
raw=kspaceFirstOrder3D(kgrid,medium,source,sensor,'PMLInside',false, ...
    'PMLSize',cfg.pml_size,'DataCast',castMode,'DataRecast',false, ...
    'PlotSim',false,'PlotLayout',false,'Smooth',[false false false]);
solverSeconds=toc(timer);
labels=struct('p_abs_peak_Pa',max(abs(single(cpu(raw.p_max_all))),abs(single(cpu(raw.p_min_all)))), ...
    'window_definition',time.recording_definition);
labels.p_abs_peak_Pa=reshape(labels.p_abs_peak_Pa,N);
checkFinite(labels.p_abs_peak_Pa,'Volume pressure label');
surface.p_rms_Pa=single(cpu(raw.p_rms));surface.p_rms_Pa=surface.p_rms_Pa(:);
raw=rmfield(raw,{'p_max_all','p_min_all','p_rms'});
% Transfer from GPU in sensor blocks; do not gather the entire trace matrix.
surface=extractPhasors(raw.p,time.record_time_s,source.p(startIndex:end),surface,cfg);
checkFinite(surface.p_rms_Pa,'Interface RMS');
if cfg.save_surface_waveforms,surface.p_time_Pa=single(cpu(raw.p));end
clear raw source sensor kgrid;
surface.pressure_valid=surface.amplitude_Pa>=max(surface.amplitude_Pa)*cfg.phase_amplitude_floor_relative;
surface.steady_valid=surface.pressure_valid & ...
    surface.half_window_relative_change<=cfg.steady_relative_tolerance & ...
    surface.harmonic_relative_residual<=cfg.steady_residual_tolerance;
assert(any(surface.pressure_valid),'No nonzero interface response.');
badFraction=1-nnz(surface.steady_valid)/nnz(surface.pressure_valid);
completion=struct('status','Completed','grid_mm',h,'N',N,'Nt',time.Nt, ...
    'n_interface',nInterface,'steady_bad_fraction',badFraction,'backend',backend, ...
    'message','','solver_seconds',solverSeconds, ...
    'training_eligible',badFraction<=cfg.max_steady_bad_fraction);
if badFraction>cfg.max_steady_bad_fraction
    completion.status='Completed_QCWarning';
    completion.message='Final-window response may not be settled. Filter by surface.steady_valid or increase settle_cycles.';
end
if touchesCT
    completion.message=[completion.message ' Original skull touches CT boundary; full acquired skull is included, anatomical completeness is unverified.'];
end
modelNotes={ ...
    'Fluid acoustic, linear model: no elastic shear conversion or biological effects.'; ...
    'Only the skull stored in the input is simulated; missing anatomy is not reconstructed.'; ...
    'Speed/density from stored Aubry medium; water outside skull. Absorption is an assumed density mixture, not pediatric calibration.'; ...
    'Minimum PPW is a guardrail, not a convergence study; small infant skull structures may be lost on a coarse grid.'; ...
    'One-voxel additive monopole: numerical amplitude is not calibrated radiated power or transducer pressure.'; ...
    'Point-source response changes with grid/source discretisation; retain source, spacing and dt metadata for training.'; ...
    'Peak pressure is NOT acoustic energy. Three-dimensional pressure labels do not contain full-field phase.'; ...
    'Complex response uses p(t)=Re(P*exp(1i*2*pi*f*t)); phase is referenced to global source clock.'; ...
    'Interface transfer is pressure phasor / numerical input-waveform phasor; not impedance-normalised S21.'; ...
    'Finite propagation time does not ensure nonzero detectable pressure at every skull voxel.'};
sourceSpec=struct('frequency_Hz',cfg.frequency_Hz,'amplitude_parameter_Pa',cfg.source_amplitude_Pa, ...
    'mode','additive','voxel_count',1,'subscript1',geom.source_subscript1, ...
    'RAS_mm',sourceRAS.','ramp_cycles',cfg.ramp_cycles,'waveform','Raised-cosine ramp followed by continuous sine');
% Atomic replacement: a partial save can never be mistaken for a finished case.
tmp=[tempname(out) '.mat'];cleanup=onCleanup(@()deleteIfExists(tmp));
save(tmp,'cfg','geom','medium','skull','thalamus','labels','surface','time','sourceSpec', ...
    'meta','provenance','completion','modelNotes','-v7.3');
[ok,msg]=movefile(tmp,resultFile,'f');assert(ok,'Could not install completed result: %s',msg);clear cleanup;
% Saved arrays are usable even if figure export fails.
if cfg.make_preview
    try
        preview(skull,labels.p_abs_peak_Pa,geom,out);
    catch ME
        warning('Batch:Preview','Data saved; preview failed: %s',ME.message);
    end
end
info=completion;
end

function [file,stamp]=linkedInput(medium,meta,names)
if ismember('simulation_input',names),file=medium;stamp=fileStamp(file);return;end
assert(isfield(meta,'source_input_mat'),'No embedded simulation_input or source_input_mat.');
stored=char(string(meta.source_input_mat));
normal=strrep(strrep(stored,'\',filesep),'/',filesep);
[~,b,e]=fileparts(normal);assert(strcmpi(e,'.mat')&&~isempty(b),'Invalid linked input filename.');
parent=fileparts(medium);
candidates={stored,fullfile(parent,normal),fullfile(parent,[b e]), ...
    fullfile(fileparts(parent),[b e]),fullfile(fileparts(fileparts(parent)),[b e])};
if isfile(stored),file=absolutePath(stored);stamp=fileStamp(file);return;end
found={};
for k=1:numel(candidates)
    if isfile(candidates{k}),found{end+1}=absolutePath(candidates{k});end %#ok<AGROW>
end
if ispc,keys=lower(string(found));else,keys=string(found);end
[~,keep]=unique(keys,'stable');found=found(keep);
assert(numel(found)==1,'Linked thalamus input is missing or ambiguous: %s',stored);
file=found{1};stamp=fileStamp(file);
end

function stamp=fileStamp(file)
q=dir(file);assert(isscalar(q),'Cannot stat input file.');
stamp=struct('bytes',q.bytes,'datenum',q.datenum);
end

function A=checkedAffine(A)
A=double(A);assert(isequal(size(A),[4 4])&&all(isfinite(A(:)))&&rcond(A)>1e-12, ...
    'Invalid IJK0-to-RAS affine.');
assert(max(abs(A(4,:)-[0 0 0 1]))<1e-8,'Invalid affine bottom row.');
end

function n=size3(v)
n=[size(v,1),size(v,2),size(v,3)];
end

function [centre,total]=maskCentroid(mask)
total=0;sums=[0 0 0];
for k=1:size(mask,3)
    [i,j]=find(mask(:,:,k));count=numel(i);total=total+count;
    sums=sums+[sum(double(i)-1),sum(double(j)-1),(k-1)*count];
end
centre=sums/max(total,1);
end

function [lo,hi,touches]=boneWorldBounds(bone,A)
low=[inf inf inf];high=[-inf -inf -inf];N=size3(bone);
touches=any(reshape(bone([1 end],:,:),[],1))||any(reshape(bone(:,[1 end],:),[],1))||any(reshape(bone(:,:,[1 end]),[],1));
for k=1:N(3)
    [i,j]=find(bone(:,:,k));if isempty(i),continue;end
    low=min(low,[min(i)-1 min(j)-1 k-1]);high=max(high,[max(i)-1 max(j)-1 k-1]);
end
% Include entire input voxel BOXES, including oblique CT geometry.
[I,J,K]=ndgrid([low(1)-.5 high(1)+.5],[low(2)-.5 high(2)+.5],[low(3)-.5 high(3)+.5]);
p=A(1:3,1:3)*[I(:).';J(:).';K(:).']+A(1:3,4);
lo=min(p,[],2).';hi=max(p,[],2).';
end

function [castMode,name,budget]=selectBackend(cfg)
castMode='single';name='CPU';budget=inf;want=upper(string(cfg.backend));
if want=="CPU",return;end
try
    assert(gpuDeviceCount>0,'No supported GPU.');g=gpuDevice;
    castMode='gpuArray-single';name=['GPU: ' g.Name];
    budget=double(g.AvailableMemory)*cfg.gpu_memory_fraction;
catch ME
    if want=="GPU",rethrow(ME);end
    fprintf('GPU unavailable; using CPU: %s\n',ME.message);
end
end

function [h,x,y,z,N,plan]=planGrid(lo,hi,centre,cfg,cMin,budget)
hLimit=min(cfg.max_grid_mm,cMin/cfg.frequency_Hz*1000/cfg.min_points_per_wavelength);
assert(cfg.grid_mm<=hLimit+1e-9,'Requested grid violates minimum points per wavelength.');
hs=cfg.grid_mm;
if cfg.allow_grid_coarsening
    hs=unique([hs,cfg.grid_mm+cfg.grid_step_mm:cfg.grid_step_mm:hLimit,hLimit]);
end
for h=hs
    low=min(lo-centre.',[0 0 0])-cfg.water_margin_mm;
    high=max(hi-centre.',[0 0 0])+cfg.water_margin_mm;
    a=floor(low/h);b=ceil(high/h);N=b-a+1;
    % Pad at high ends only to FFT sizes with factors 2/3/5/7.
    extra=zeros(1,3);
    for j=1:3
        fullN=N(j)+2*cfg.pml_size;fastN=fullN;
        while max(factor(fastN))>7,fastN=fastN+1;end
        extra(j)=fastN-fullN;
    end
    N=N+extra;voxels=prod(double(N+2*cfg.pml_size));
    % Reserve the configured trace limit as well as the wave solver arrays.
    if voxels<=cfg.max_voxels_with_PML && ...
            voxels*cfg.estimated_bytes_per_voxel+cfg.max_trace_memory_GB*1024^3<budget
        x=(a(1):a(1)+N(1)-1)*h;y=(a(2):a(2)+N(2)-1)*h;z=(a(3):a(3)+N(3)-1)*h;
        plan=struct('requested_grid_mm',cfg.grid_mm,'actual_grid_mm',h, ...
            'minimum_PPW',cMin/(cfg.frequency_Hz*h*1e-3),'voxels_with_PML',voxels, ...
            'padding_high_cells',extra,'full_skull_not_cropped',true);return;
    end
end
error('Batch:DomainTooLarge','Full skull cannot fit voxel/memory/PPW limits. Largest permitted h=%.3f mm. Use CPU/more memory or change explicit limits; skull was not cropped.',hLimit);
end

function V=sampleVolume(F,A,centre,x,y,z,fill)
N=[numel(x) numel(y) numel(z)];V=zeros(N,'single');
[X,Y]=ndgrid(x,y);inverseA=inv(A);
for k=1:N(3)
    ras=[X(:).'+centre(1);Y(:).'+centre(2);repmat(z(k)+centre(3),1,numel(X))];
    q=inverseA*[ras;ones(1,numel(X))];q=q(1:3,:)+1;
    v=F(q(1,:),q(2,:),q(3,:));v(~isfinite(v))=fill;
    V(:,:,k)=reshape(single(v),N(1:2));
end
end

function alpha=attenuationMap(rho,bone,cfg)
alpha=zeros(size(rho),'single');
for k=1:size(rho,3)
    w=max(0,min(1,(rho(:,:,k)-cfg.water_rho)/(cfg.bone_rho_endpoint-cfg.water_rho)));
    w(~bone(:,:,k))=0;
    alpha(:,:,k)=cfg.water_alpha+(cfg.bone_alpha-cfg.water_alpha)*w;
end
end

function surface=extractPhasors(p,t,input,surface,cfg)
assert(size(p,1)==numel(surface.linear_index1)&&size(p,2)==numel(t),'Unexpected k-Wave waveform dimensions.');
t=t(:).';w=2*pi*cfg.frequency_Hz;B=[cos(w*t);sin(w*t);ones(size(t))];
Q=pinv(B);half=floor(numel(t)/2);Q1=pinv(B(:,1:half));Q2=pinv(B(:,half+1:end));
srcFit=double(input(:).')*Q;srcPhasor=srcFit(1)-1i*srcFit(2);
assert(abs(srcPhasor)>0,'Zero input reference phasor.');
n=size(p,1);P=complex(zeros(n,1,'single'));res=zeros(n,1,'single');change=res;
for first=1:2048:n
    ids=first:min(n,first+2047);v=double(cpu(p(ids,:)));checkFinite(v,'Interface waveform');
    fit=v*Q;Pc=fit(:,1)-1i*fit(:,2);P(ids)=single(Pc);
    ss=max(sum(v.^2,2),realmin);
    res(ids)=single(sqrt(sum((v-fit*B).^2,2)./ss));
    f1=v(:,1:half)*Q1;f2=v(:,half+1:end)*Q2;
    P1=f1(:,1)-1i*f1(:,2);P2=f2(:,1)-1i*f2(:,2);
    change(ids)=single(abs(P1-P2)./max(abs(Pc),1e-20));
end
surface.phasor_Pa=P;surface.amplitude_Pa=abs(P);surface.phase_rad=angle(P);
surface.transfer_to_numerical_source=P/single(srcPhasor);
surface.source_reference_phasor_Pa=srcPhasor;
surface.harmonic_relative_residual=res;surface.half_window_relative_change=change;
surface.phasor_convention='p(t) = real(P * exp(1i*2*pi*f*t)); absolute time t in seconds';
end

function v=cpu(v)
if isa(v,'gpuArray'),v=gather(v);end
end

function checkPositive(v,label)
for k=1:size(v,3)
    q=v(:,:,k);assert(all(isfinite(q(:)))&&all(q(:)>0),'%s contains invalid values.',label);
end
end

function checkFinite(v,label)
assert(all(isfinite(v(:))),'%s contains NaN/Inf.',label);
end

function preview(bone,P,g,out)
fig=figure('Visible','off','Color','w','Position',[100 100 1350 430]);
closer=onCleanup(@()close(fig));t=g.source_subscript1;
imgs={squeeze(P(:,:,t(3))).',squeeze(P(:,t(2),:)).',squeeze(P(t(1),:,:)).'};
bones={squeeze(bone(:,:,t(3))).',squeeze(bone(:,t(2),:)).',squeeze(bone(t(1),:,:)).'};
axX={g.x_relative_mm,g.x_relative_mm,g.y_relative_mm};
axY={g.y_relative_mm,g.z_relative_mm,g.z_relative_mm};
lx={'R relative to source (mm)','R relative to source (mm)','A relative to source (mm)'};
ly={'A relative to source (mm)','S relative to source (mm)','S relative to source (mm)'};
ref=max(double(P(bone)));assert(ref>0,'Zero skull response.');
tiledlayout(fig,1,3,'TileSpacing','compact','Padding','compact');
for j=1:3
    ax=nexttile;imagesc(ax,axX{j},axY{j},20*log10(max(double(imgs{j})/ref,1e-6)));
    axis(ax,'image');set(ax,'YDir','normal','FontName','Arial','FontSize',10);hold(ax,'on');
    contour(ax,axX{j},axY{j},double(bones{j}),[.5 .5],'w','LineWidth',.6);
    plot(ax,0,0,'wo','MarkerFaceColor','r','MarkerSize',4);
    caxis(ax,[-40 0]);xlabel(ax,lx{j});ylabel(ax,ly{j});title(ax,sprintf('(%c)',96+j));
end
colormap(fig,turbo);cb=colorbar;cb.Label.String='Pressure relative to skull peak (dB)';
exportgraphics(fig,fullfile(out,'preview.png'),'Resolution',200);clear closer;
end

function path=absolutePath(path)
path=char(java.io.File(char(path)).getCanonicalPath());
end

function rel=relativePath(folder,root)
folder=absolutePath(folder);root=absolutePath(root);
if strcmpi(folder,root),rel='';return;end
assert(startsWith(lower(folder),lower([root filesep])),'Input outside root.');
rel=folder(numel(root)+2:end);
end

function writeLog(rows,file)
tmp=[tempname(fileparts(file)) '.csv'];closer=onCleanup(@()deleteIfExists(tmp));
writetable(struct2table(rows),tmp,'Encoding','UTF-8');
[ok,msg]=movefile(tmp,file,'f');assert(ok,'%s',msg);clear closer;
end

function deleteIfExists(path)
if isfile(path),delete(path);end
end

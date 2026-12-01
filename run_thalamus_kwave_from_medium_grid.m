function runDir=run_thalamus_kwave_from_medium_grid(mode,backendChoice,confirmGeometry,options)
% RUN_THALAMUS_KWAVE_FROM_MEDIUM_GRID  直接选择已输出的 Aubry 三维介质MAT。
% 用法：
%   run_thalamus_kwave_from_medium_grid
%   run_thalamus_kwave_from_medium_grid('D:\病例\1_CT_aubry_simulation_medium.mat','GPU')
%   run_thalamus_kwave_from_medium_grid('D:\病例\1_CT_aubry_simulation_medium.mat','CPU',true,options)
%   run_thalamus_kwave_from_medium_grid('replot')
% options 可覆盖 grid_mm、pml_size、extra_cycles、max_voxels_with_pml 等参数。
% 点击运行后选择 *_aubry_simulation_medium.mat 或已有仿真的 setup.mat。
% setup.mat模式：复用保存的medium、source、geom和time，不重新选点、分割或放置声源。
% 介质MAT模式：读取已有掩膜和定位数据，按原有规则生成声源；不重新选择入射点。
% 不再要求单条延长线穿过对侧骨；仿真后方范围由已有掩膜包围范围确定。
% 若没有前向骨数据，仅按已采集CT范围设置计算边界，不推断或补造缺失颅骨。
% 声速、密度及颅骨掩膜直接读取已输出的介质，不重新执行HU到介质的转换。
% CT、丘脑、入射点和靶点从该MAT的 source_input_mat 所指原始输入读取。
% 原文件移动后，先在附近目录查找同名文件；仍找不到时弹窗选择。
% 如果介质MAT已内嵌 simulation_input，则直接使用，不需要另一份原始输入。
% 仿真网格由本程序建立；默认0.6 mm、CFL=0.15、外部PML=12，可通过options覆盖。
% 输出在所选介质MAT旁的 kwave_results 文件夹。
% 需要已加入路径的 k-Wave；GPU需要 Parallel Computing Toolbox。
% 不再依赖 compare_aubry_coronal.m；此版本不会自动生成缺失介质。
% 原声源、仿真、几何预览和绘图流程保留；第三参数true时仿真前确认几何。
%
% MODEL: linear acoustic fluid approximation, local CT crop, bone mask and
% Aubry-style endpoint density/speed from *_aubry_simulation_medium.mat.
% Medium MAT must already exist; this entry never regenerates it.
% Outside the bone mask, medium uses water (1000 kg/m^3, 1500 m/s).
% Not scanner-calibrated or validated for pediatric 500 kHz use.
% This is a research workflow starter, not patient dosimetry or treatment.
% Minimum bone gap defaults to 1 mm (grid-quantised); curvature radius is
% auto-designed, so this is NOT a fixed-curvature hardware placement tool.
% Geometric bowl curvature center is the atlas mask centroid. Refraction
% may displace the acoustic peak. No shear waves, heating, or scalp model.
%
% INPUT: selected Aubry 3-D medium MAT and its linked/embedded simulation_input.
% OUTPUT: kwave_results/<input basename>/<run time>/setup.mat, results.mat,
%         geometry_preview.png, pressure_CT.png and summary.txt.
% RAS mm is kept separate from the beam-aligned simulation grid in metres.
% p_rms is over the WHOLE simulation window (not pulse-on RMS or Ispta).
% Source amplitude is a numerical additive pressure-source parameter;
% it is not a calibrated transducer surface pressure or electrical voltage.
%
% Official API references:
% https://www.k-wave.org/documentation/makeBowl.php
% https://www.k-wave.org/documentation/kspaceFirstOrder3D.php
runDir='';
try
    if nargin>0 && strcmpi(mode,'replot')
        [rf,rp]=uigetfile( ...
            {'SIMULATION_RESULTS.MAT;results.mat','Simulation results MAT (SIMULATION_RESULTS.MAT / results.mat)'; ...
             '*.mat','MAT files (*.mat)'}, ...
            'Select existing SIMULATION_RESULTS.MAT or results.mat');
        if isequal(rf,0),return;end
        saved=load(fullfile(rp,rf),'results','geom');
        useUpper=strcmp(rf,'SIMULATION_RESULTS.MAT');
        setupFile=fullfile(rp,'SIMULATION_SETUP.MAT');
        if ~isfile(setupFile),setupFile=fullfile(rp,'setup.mat');end
        assert(isfile(setupFile),'同目录缺少配对的 SIMULATION_SETUP.MAT 或 setup.mat。');
        setup=load(setupFile,'inputFile','bone','source','mediumFile');
        inputFile=setup.inputFile;
        if ~isfile(inputFile)
            candInput=fullfile(fileparts(stripTrailingSepLocal(rp)),'RECONSTRUCTION','CT_VOLUME.MAT');
            if isfile(candInput)
                inputFile=candInput;
            else
                [ff,fp]=uigetfile({'CT_VOLUME.MAT;*.mat','Simulation input MAT'}, ...
                    'Select original simulation input MAT (CT_VOLUME.MAT)');
                if isequal(ff,0),return;end
                inputFile=fullfile(fp,ff);
            end
        end
        assert(isfield(setup,'bone')&&isfield(setup,'source')&& ...
            isfield(setup.source,'p_mask'), ...
            '原仿真 setup 文件缺少颅骨或换能器掩膜，无法重绘几何预览。');
        medFile='';
        if isfield(setup,'mediumFile') && isfile(setup.mediumFile)
            medFile=setup.mediumFile;
        else
            candMed=fullfile(fileparts(stripTrailingSepLocal(rp)),'SEGMENTATION','ACOUSTIC_MEDIUM.MAT');
            if isfile(candMed),medFile=candMed;end
        end
        if ~isempty(medFile)
            fig=makeFullSkullFigure(medFile,saved.geom,setup.source.p_mask);
        else
            warning('原 Aubry 介质 MAT 不在原路径；仅能重绘局部几何。');
            fig=makeGeometryFigure(saved.geom,setup.bone,setup.source.p_mask);
        end
        if useUpper
            geomImg=fullfile(rp,'GEOMETRY_PREVIEW.PNG');
            presImg=fullfile(rp,'PRESSURE_PREVIEW.PNG');
        else
            geomImg=fullfile(rp,'geometry_preview.png');
            presImg=fullfile(rp,'pressure_CT.png');
        end
        exportgraphics(fig,geomImg,'Resolution',220);
        close(fig);
        fig=plotResults(saved.results,saved.geom,inputFile);
        exportgraphics(fig,presImg,'Resolution',220);
        close(fig);
        verifyOutputImages(rp,geomImg,presImg);
        runDir=rp;
        return;
    end
    ensureKWave;
    if nargin<3 || isempty(confirmGeometry),confirmGeometry=false;end
    assert(isscalar(confirmGeometry) && ...
        (islogical(confirmGeometry) || (isnumeric(confirmGeometry) && ...
        isfinite(confirmGeometry) && ismember(confirmGeometry,[0 1]))), ...
        'confirmGeometry 只能是 true 或 false。');
    if nargin<4 || isempty(options),options=struct();end
    assert(isstruct(options)&&isscalar(options),'options 必须是单个结构体。');
    if nargin<1 || isempty(mode)
        [f,p]=uigetfile( ...
            {'ACOUSTIC_MEDIUM.MAT;SIMULATION_SETUP.MAT;*_aubry_simulation_medium.mat;setup.mat', ...
             '介质 MAT 或已保存的 setup MAT'; '*.mat','MAT 文件'}, ...
            '选择已有介质MAT（ACOUSTIC_MEDIUM.MAT）或已有仿真的setup MAT');
        if isequal(f,0),return;end
        mediumFile=fullfile(p,f);
    else
        mediumFile=char(mode);
        assert(isfile(mediumFile),'找不到介质 MAT：%s',mediumFile);
    end
    mediumFile=absoluteLocalPath(mediumFile);
    p=fileparts(mediumFile);
    fprintf('直接读取已有 Aubry 介质文件：\n%s\n',mediumFile);
    mediumVars=whos('-file',mediumFile);
    savedSetupFields={'cfg','geom','medium','source','time','bone','thalamus'};
    if all(ismember(savedSetupFields,{mediumVars.name}))
        if nargin<2,backendChoice='';end
        runDir=runFromSavedSetup(mediumFile,backendChoice,confirmGeometry);
        return;
    end
    neededMedium={'ijk0_to_RAS_mm','size_IJK','skull_mask', ...
        'density_kg_m3','sound_speed_m_s','threshold_HU','dense_bone_HU'};
    missing=setdiff(neededMedium,{mediumVars.name},'stable');
    assert(isempty(missing), ...
        '所选文件不是完整的Aubry三维介质MAT，缺少：%s。请选择 *_aubry_simulation_medium.mat。', ...
        strjoin(missing,', '));
    metadataNames={'ijk0_to_RAS_mm','size_IJK','threshold_HU','dense_bone_HU'};
    if ismember('source_input_mat',{mediumVars.name})
        metadataNames{end+1}='source_input_mat';
    end
    materialInfo=load(mediumFile,metadataNames{:});
    embeddedInput=ismember('simulation_input',{mediumVars.name});
    if embeddedInput
        inputFile=mediumFile;
        inputWasRelocated=false;
        fprintf('使用介质MAT内嵌的 simulation_input。\n');
    else
        if isfield(options,'input_file_override') && ~isempty(options.input_file_override)
            inputFile=absoluteLocalPath(char(options.input_file_override));
            assert(isfile(inputFile),'找不到指定的定位/CT输入MAT：%s',inputFile);
            if isfield(materialInfo,'source_input_mat')
                inputWasRelocated=~strcmpi(absoluteLocalPath(char(materialInfo.source_input_mat)),inputFile);
            else
                inputWasRelocated=false;
            end
        else
            [inputFile,inputWasRelocated]=resolveLinkedInput(mediumFile,materialInfo);
            if isempty(inputFile),fprintf('已取消仿真。\n');return;end
        end
        fprintf('读取关联定位/CT输入：\n%s\n',inputFile);
    end
    S=load(inputFile,'simulation_input');
    assert(isfield(S,'simulation_input'),'Select a temporal_input MAT from the updated viewer.');
    d=S.simulation_input; clear S;
    required={'ct_hu','thalamus_mask','ct_geometry','mask_geometry', ...
        'entry_RAS_mm','target_RAS_mm','coordinate_system','length_unit'};
    for n=1:numel(required)
        assert(isfield(d,required{n}),'Missing input field: %s',required{n});
    end
    assert(strcmpi(d.coordinate_system,'RAS')&&strcmpi(d.length_unit,'mm'), ...
        'This entry requires RAS coordinates in mm.');
    entry=double(d.entry_RAS_mm(:)); target=double(d.target_RAS_mm(:));
    assert(numel(entry)==3&&numel(target)==3&&all(isfinite([entry;target])), ...
        'Entry and target must be finite 3-D coordinates.');
    distance=norm(target-entry); assert(distance>1,'Entry is too close to target.');
    validateGeometry(d.ct_geometry,d.ct_hu);
    validateGeometry(d.mask_geometry,d.thalamus_mask);
    checkLineInsideCT(entry,target,d.ct_geometry);
    if nargin<2 || isempty(backendChoice),backendChoice='GPU';end
    backend=selectComputeBackend(struct(),backendChoice);
    if isempty(backend)
        fprintf('已取消仿真。\n');
        return;
    end
    if embeddedInput
        [~,inputBaseName]=fileparts(mediumFile);
        inputBaseName=regexprep(inputBaseName,'_aubry_simulation_medium$','');
    else
        [~,inputBaseName]=fileparts(inputFile);
    end
    validateAubryMedium(materialInfo,mediumFile,inputFile,d, ...
        inputWasRelocated,embeddedInput);
    cfg=getParameters(materialInfo,options);
    cfg.compute_backend=backend.compute_backend;
    cfg.data_cast=backend.data_cast;
    cfg.gpu_name=backend.gpu_name;
    cfg.gpu_available_memory_bytes=backend.gpu_available_memory_bytes;
    % Beam coordinates: target is [0,0,0], +X is entry -> target.
    ex=(target-entry)/distance;
    ref=[0;0;1]; if abs(dot(ref,ex))>0.9,ref=[0;1;0];end
    ey=cross(ref,ex); ey=ey/norm(ey); ez=cross(ex,ey);
    B=[ex ey ez];
    h=cfg.grid_mm;
    diameterGrid=2*round((cfg.aperture_diameter_mm/h-1)/2)+1;
    D=diameterGrid*h;
    lateral=ceil((D/2+max(cfg.lateral_margin_mm,cfg.transducer_gap_mm+2*h))/h);
    [cfg.forward_bone_extent_mm,cfg.post_target_mm,cfg.domain_extent]= ...
        storedForwardExtent(mediumFile,target,B,h,lateral*h);
    % The envelope is not a measurement of a contralateral intersection.
    cfg.opposite_skull_distance_mm=NaN;
    cfg.geometry_mode='stored_entry_target_original_bowl_rule';
    fprintf('沿用保存的入射点与靶点；后方计算范围 %.1f mm，方式：%s。\n', ...
        cfg.post_target_mm,cfg.domain_extent.method);
    % Reserve room to move the bowl backwards while keeping its centre of
    % curvature at the target. Radius is a design OUTPUT in fixed-gap mode.
    minRadiusGrid=max(ceil(distance/h),ceil(diameterGrid/2)+1);
    maxRadiusGrid=ceil((distance+cfg.transducer_gap_mm+D+20)/h);
    rear=ceil(cfg.rear_margin_mm/h);
    post=ceil(cfg.post_target_mm/h);
    lateral=ceil((D/2+max(cfg.lateral_margin_mm,cfg.transducer_gap_mm+2*h))/h);
    x=(-maxRadiusGrid-rear:post)*h;
    y=(-lateral:lateral)*h; z=y;
    originalN=[numel(x) numel(y) numel(z)];
    % With PMLInside=false, k-Wave performs FFTs on N+2*PMLSize. Extend
    % only the positive ends of the axes to the next sizes whose largest
    % prime factors are <=7. Existing sample coordinates, target index,
    % source position, bone clearance, and minimum domain extent stay put.
    [extraCells,fftN,fftPrime]=padToFastFFTGrid(originalN,cfg.pml_size);
    if extraCells(1)>0,x=[x x(end)+(1:extraCells(1))*h];end
    if extraCells(2)>0,y=[y y(end)+(1:extraCells(2))*h];end
    if extraCells(3)>0,z=[z z(end)+(1:extraCells(3))*h];end
    N=[numel(x) numel(y) numel(z)];
    assert(isequal(N+2*cfg.pml_size,fftN),'FFT grid padding failed.');
    cfg.fft_grid_original_size=originalN+2*cfg.pml_size;
    cfg.fft_grid_size=fftN;
    cfg.fft_grid_added_cells=extraCells;
    cfg.fft_grid_largest_prime_factors=fftPrime;
    targetSub=[maxRadiusGrid+rear+1 lateral+1 lateral+1];
    voxels=prod(N+2*cfg.pml_size);
    fprintf('Grid %d x %d x %d, spacing %.3f mm; PML outside: %d cells.\n',N,h,cfg.pml_size);
    fprintf('FFT grid (with PML): [%d %d %d] -> [%d %d %d]; added cells [%d %d %d]; largest prime factors [%d %d %d].\n', ...
        cfg.fft_grid_original_size,fftN,extraCells,fftPrime);
    fprintf('PML-inclusive voxels %.2f million. Memory planning estimate %.2f GB (not a guarantee).\n', ...
        voxels/1e6,voxels*300/1024^3);
    if voxels>cfg.max_voxels_with_pml
        error('Grid too large for this run (>%.1f million cells with PML). Increase spacing, reduce margins, or raise cfg.max_voxels_with_pml after checking memory.',cfg.max_voxels_with_pml/1e6);
    end
    fprintf('Resampling CT, thalamus and Aubry medium to beam coordinates...\n'); drawnow;
    [HU,thalamus,coverage]=resampleVolumes(d,x,y,z,B,target);
    [bone,acousticDensity,acousticSpeed]=resampleAubryMedium( ...
        mediumFile,x,y,z,B,target);
    clear d;
    assert(any(bone(:)),'No bone in local grid. Check coordinates and HU threshold.');
    cfg.forward_bone_voxel_count=nnz(bone(x>0,:,:));
    if cfg.forward_bone_voxel_count==0
        warning('当前保存的掩膜在靶点后方没有颅骨体素；继续使用已有介质，不添加缺失颅骨。');
    end
    assert(any(thalamus(:)),'Resampled thalamus is empty. Check geometry or use a finer grid.');
    fprintf('Positioning bowl for minimum %.2f mm bone clearance...\n',cfg.transducer_gap_mm); drawnow;
    [source.p_mask,rGrid,bowlSub,gapInfo]=fitBowlGap( ...
        bone,N,targetSub,minRadiusGrid,maxRadiusGrid,diameterGrid,h,cfg.transducer_gap_mm);
    R=rGrid*h;
    cfg.curvature_radius_mm=R;
    fprintf('Minimum source-point to voxelized bone surface gap: %.3f mm (requested %.3f).\n', ...
        gapInfo.measured_mm,cfg.transducer_gap_mm);
    if any(HU(source.p_mask)>-300)
        warning('Some bowl points overlap non-air CT tissue. Inspect geometry; increase radius to move outwards.');
    end
    if coverage.outside_fraction>0
        warning('%.2f%% of local grid is outside the acquired CT and is filled with background.',100*coverage.outside_fraction);
    end
    medium.sound_speed=acousticSpeed;
    medium.density=acousticDensity;
    clear acousticSpeed acousticDensity;
    % Absorption is a separately assumed interpolation, only inside bone.
    w=min(1,max(0,(double(medium.density)-cfg.background_rho)/ ...
        (cfg.bone_rho-cfg.background_rho)));
    w(~bone)=0;
    medium.alpha_coeff=single(cfg.background_alpha+(cfg.bone_alpha-cfg.background_alpha)*w);
    clear w;
    fprintf('Aubry-style medium: threshold %.1f HU; dense endpoint %.1f HU.\n', ...
        cfg.bone_threshold_HU,cfg.bone_reference_HU);
    fprintf('Attenuation is assumed, not calibrated: bone endpoint %.4g, y %.4g.\n', ...
        cfg.bone_alpha,cfg.alpha_power);
    medium.alpha_power=cfg.alpha_power;
    ppw=min(medium.sound_speed(:))/(cfg.frequency_Hz*h*1e-3);
    assert(ppw>=3,'Too few points per wavelength (<3). Reduce grid spacing.');
    if ppw<5,warning('%.2f points/wavelength: coarse exploratory grid. Verify with finer grids.',ppw);end
    geom=struct('basis_local_to_RAS',B,'origin_RAS_mm',target.', ...
        'x_mm',x,'y_mm',y,'z_mm',z,'grid_mm',h,'size',N, ...
        'target_subscript1',targetSub,'bowl_subscript1',bowlSub, ...
        'entry_RAS_mm',entry.','target_RAS_mm',target.', ...
        'bowl_rear_center_RAS_mm',(target-R*ex).', ...
        'axis_unit_RAS',ex.','actual_radius_mm',R,'actual_diameter_mm',D, ...
        'opposite_skull_distance_mm',cfg.opposite_skull_distance_mm, ...
        'post_target_mm',cfg.post_target_mm, ...
        'bone_clearance',gapInfo, ...
        'axial_rear_to_entry_mm',R-distance, ...
        'grid_ijk0_to_RAS_mm',[B*h target+B*[x(1);y(1);z(1)];0 0 0 1]);
    fprintf('Actual voxelized D = %.3f mm, R = %.3f mm.\n',D,R);
    fprintf('Rear-center to chosen bone point along axis = %.3f mm (not scalp gap).\n',R-distance);
    cfg.input_basename=inputBaseName;
    if isfield(options,'output_tag') && ~isempty(options.output_tag)
        cfg.input_basename=[inputBaseName '_' char(options.output_tag)];
    end
    runDir=uniqueRunDirectory(p,cfg.input_basename);
    fprintf('Output: %s\n',runDir);
    kgrid=kWaveGrid(N(1),h*1e-3,N(2),h*1e-3,N(3),h*1e-3);
    duration=cfg.cycles/cfg.frequency_Hz;
    maxTravel=sqrt((x(end)+R)^2+max(abs(y))^2+max(abs(z))^2)*1e-3;
    tEnd=duration+maxTravel/double(min(medium.sound_speed(:)))+cfg.extra_cycles/cfg.frequency_Hz;
    kgrid.makeTime(medium.sound_speed,cfg.cfl,tEnd);
    t=double(kgrid.t_array); env=double(t<duration);
    % A single burst with a two-cycle cosine ramp, no repeated bursts.
    ramp=min(2/cfg.frequency_Hz,duration/4);
    on=t<ramp; env(on)=0.5*(1-cos(pi*t(on)/ramp));
    off=t>duration-ramp & t<duration;
    env(off)=0.5*(1-cos(pi*(duration-t(off))/ramp));
    source.p=single(cfg.source_amplitude_Pa*env.*sin(2*pi*cfg.frequency_Hz*t));
    source.p_mode='additive';
    sensor.mask=true(N);
    sensor.record={'p_max','p_min','p_rms'};
    sensor.record_start_index=1;
    time=struct('dt_s',kgrid.dt,'Nt',kgrid.Nt,'t_end_s',t(end),'t_array_s',t);
    modelNotes={ ...
        'Density/speed and skull mask: resampled from the selected Aubry 3-D medium MAT.', ...
        'Aubry-style endpoint mapping is a modeling assumption, not patient-calibrated acoustic data.', ...
        'Outside the segmentation: water density 1000 kg/m^3 and sound speed 1500 m/s.', ...
        'Attenuation: assumed interpolation within resampled bone, water outside bone.', ...
        'Post-target crop uses the stored forward bone envelope, or CT bounds if absent; no new segmentation or invented bone.', ...
        'Fluid acoustic approximation: no elastic shear waves, heat or biological response.', ...
        'Bowl radius is automatically designed for bone clearance and target curvature centre.', ...
        'Clearance is from source grid-point centres to threshold bone voxel boxes, not measured scalp.', ...
        'p_rms uses entire recorded simulation window, including pre-arrival and decay.', ...
        'Source amplitude is an additive numerical source parameter, not calibrated hardware.', ...
        'Geometry comes from atlas mapping and a manually selected skull point.', ...
        'Grid convergence and measured/calibrated material inputs are required for quantitative work.'};
    save(fullfile(runDir,'setup.mat'),'cfg','geom','HU','bone','thalamus', ...
        'medium','source','time','coverage','modelNotes','inputFile', ...
        'mediumFile','embeddedInput','-v7.3');
    clear HU;
    fprintf('正在生成完整颅骨的三维预览...\n');drawnow;
    fig=makeFullSkullFigure(mediumFile,geom,source.p_mask);
    exportgraphics(fig,fullfile(runDir,'geometry_preview.png'),'Resolution',220);
    fprintf('仿真前几何预览已保存：%s\n',fullfile(runDir,'geometry_preview.png'));
    if confirmGeometry
        accepted=waitForGeometryConfirmation(fig);
        if ~accepted
            fprintf('已取消：未启动声场仿真。预览保留在 %s\n',runDir);
            return;
        end
    else
        close(fig);
    end
    fprintf('Starting %d time steps; dt = %.3f ns.\n',kgrid.Nt,kgrid.dt*1e9); drawnow;
    timer=tic;
    raw=kspaceFirstOrder3D(kgrid,medium,source,sensor, ...
        'PMLInside',false,'PMLSize',cfg.pml_size,'DataCast',cfg.data_cast, ...
        'PlotSim',cfg.plot_sim,'PlotFreq',40,'PlotScale','auto', ...
        'DisplayMask',bone|source.p_mask,'Smooth',[false false false]);
    elapsed=toc(timer);
    results=struct;
    results.p_max_Pa=reshape(toCPU(raw.p_max),N);
    results.p_min_Pa=reshape(toCPU(raw.p_min),N);
    results.p_rms_full_window_Pa=reshape(toCPU(raw.p_rms),N);
    clear raw;
    assert(all(isfinite(results.p_max_Pa(:)))&&all(isfinite(results.p_min_Pa(:))) ...
        &&all(isfinite(results.p_rms_full_window_Pa(:))),'Non-finite solver output. Reduce CFL and review medium parameters.');
    results.p_abs_peak_Pa=max(abs(results.p_min_Pa),abs(results.p_max_Pa));
    results.elapsed_s=elapsed;
    results.metrics=measureField(results.p_abs_peak_Pa,thalamus,bone,geom);
    results.rms_definition='RMS over all recorded time samples; not pulse-on RMS';
    save(fullfile(runDir,'results.mat'),'results','geom','cfg','time','modelNotes','-v7.3');
    writeSummary(runDir,results,geom,cfg,time);
    fig=plotResults(results,geom,inputFile);
    exportgraphics(fig,fullfile(runDir,'pressure_CT.png'),'Resolution',220);
    close(fig);
    verifyOutputImages(runDir);
    if nargin<1 || isempty(mode)
        assignin('base','thalamus_kwave_results',results);
        assignin('base','thalamus_kwave_geometry',geom);
    end
    fprintf('\nFinished in %.1f min. Target absolute peak = %.5g Pa.\n',elapsed/60,results.metrics.target_abs_peak_Pa);
    fprintf('Peak within 15 mm target neighborhood is %.3f mm from target.\n',results.metrics.local_peak_distance_mm);
    fprintf('Saved to %s\n',runDir);
catch ME
    fprintf(2,'%s\n',getReport(ME,'extended','hyperlinks','off'));
    rethrow(ME);
end
end

function verifyOutputImages(folder,geomImg,presImg)
if nargin<2 || isempty(geomImg),geomImg=fullfile(folder,'geometry_preview.png');end
if nargin<3 || isempty(presImg),presImg=fullfile(folder,'pressure_CT.png');end
paths={geomImg,presImg};
labels={'仿真前几何预览','声场三视图'};
for n=1:2
    info=dir(paths{n});
    assert(~isempty(info)&&info.bytes>0, ...
        '未生成%s：%s',labels{n},paths{n});
    fprintf('%s：%s\n',labels{n},paths{n});
end
end

function s=stripTrailingSepLocal(s)
s=char(s);
while numel(s)>1 && (s(end)=='\' || s(end)=='/')
    if numel(s)==3 && s(2)==':',break;end
    s(end)=[];
end
end

function ensureKWave
needed={'kWaveGrid','makeBowl','kspaceFirstOrder3D'};
for n=1:numel(needed)
    assert(~isempty(which(needed{n})), ...
        '未找到 %s；请先把 k-Wave 工具箱加入 MATLAB 路径。',needed{n});
end
end

function [extra,fftN,largestPrime]=padToFastFFTGrid(gridN,pmlSize)
% Minimal one-sided grid expansion; no change to voxel spacing or PML width.
assert(isnumeric(gridN)&&numel(gridN)==3&&all(gridN>0)&& ...
    isnumeric(pmlSize)&&isscalar(pmlSize)&&pmlSize>=0&& ...
    pmlSize==fix(pmlSize),'Grid size and PML size must be positive integers.');
oldFFT=double(gridN(:).')+2*double(pmlSize);
fftN=oldFFT;
for axis=1:3
    while max(factor(fftN(axis)))>7
        fftN(axis)=fftN(axis)+1;
    end
end
extra=fftN-oldFFT;
largestPrime=arrayfun(@(n) max(factor(n)),fftN);
end

function cfg=getParameters(materialInfo,options)
% Fixed automatic settings; edit this block to use measured hardware values.
cfg=struct('frequency_Hz',500e3,'aperture_diameter_mm',50, ...
    'transducer_gap_mm',1,'grid_mm',0.6,'cycles',20, ...
    'source_amplitude_Pa',1,'plot_sim',false, ...
    'data_cast','single','rear_margin_mm',8,'post_target_mm',NaN, ...
    'lateral_margin_mm',12,'cfl',0.15,'pml_size',12, ...
    'extra_cycles',10,'max_voxels_with_pml',15e6);
cfg.water_reference_HU=0;
cfg.bone_reference_HU=double(materialInfo.dense_bone_HU);
cfg.bone_threshold_HU=double(materialInfo.threshold_HU);
cfg.background_c=1500; cfg.bone_c=2900;
cfg.background_rho=1000; cfg.bone_rho=2100;
cfg.material_model='Aubry-style water/bone endpoint interpolation from 3-D MAT';
cfg.material_reference='Aubry et al., JASA 2003; patient CT endpoint selected by full-skull P99';
cfg.material_limitations='Adult ex-vivo endpoints, not patient-specific pediatric calibration';
cfg.bone_alpha=15; cfg.background_alpha=0.002; cfg.alpha_power=1.1;
cfg.attenuation_model='Assumed density-fraction mixture inside skull_mask; water outside';
if nargin>=2 && ~isempty(options)
    names=intersect(fieldnames(options),fieldnames(cfg));
    for j=1:numel(names),cfg.(names{j})=options.(names{j});end
end
assert(isscalar(cfg.grid_mm)&&isfinite(cfg.grid_mm)&&cfg.grid_mm>0,'grid_mm必须为正数。');
assert(isscalar(cfg.pml_size)&&isfinite(cfg.pml_size)&&cfg.pml_size>=1&&cfg.pml_size==fix(cfg.pml_size),'pml_size必须为正整数。');
assert(isscalar(cfg.extra_cycles)&&isfinite(cfg.extra_cycles)&&cfg.extra_cycles>=0,'extra_cycles必须非负。');
assert(isscalar(cfg.max_voxels_with_pml)&&isfinite(cfg.max_voxels_with_pml)&&cfg.max_voxels_with_pml>0,'max_voxels_with_pml必须为正数。');
end

function cfg=selectComputeBackend(cfg,backendChoice)
% Batch runs pass GPU explicitly. The GPU path uses gpuArray-single.
if nargin<2 || isempty(backendChoice)
    choice=2;
else
    assert(ischar(backendChoice)||isstring(backendChoice), ...
        '计算设备必须是 CPU 或 GPU。');
    switch upper(char(backendChoice))
        case 'CPU',choice=1;
        case 'GPU',choice=2;
        otherwise,error('计算设备必须是 CPU 或 GPU。');
    end
end
if choice==0
    cfg=[];
    return;
end
if choice==1
    cfg.compute_backend='CPU';
    cfg.data_cast='single';
    cfg.gpu_name='';
    cfg.gpu_available_memory_bytes=NaN;
    fprintf('计算设备：CPU（single）。\n');
    return;
end
assert(~isempty(which('gpuDeviceCount')) && ...
    license('test','Distrib_Computing_Toolbox'), ...
    '选择 GPU 需要 MATLAB Parallel Computing Toolbox；请安装后重试，或重新运行并选 CPU。');
try
    assert(gpuDeviceCount>0,'MATLAB 没有检测到可用 GPU。');
    device=gpuDevice;
catch ME
    error('GPU 初始化失败：%s。请检查驱动、显存和 MATLAB GPU 支持，或改选 CPU。',ME.message);
end
cfg.compute_backend='GPU';
cfg.data_cast='gpuArray-single';
cfg.gpu_name=char(device.Name);
cfg.gpu_available_memory_bytes=double(device.AvailableMemory);
fprintf('计算设备：GPU %s（gpuArray-single；可用显存约 %.2f GB）。\n', ...
    cfg.gpu_name,cfg.gpu_available_memory_bytes/1024^3);
end

function [src,r,bowlSub,info]=fitBowlGap(bone,N,targetSub,rLow,rHigh,diameter,h,gap)
% Bone is the union of closed grid-aligned voxel boxes. Compute exact
% point-to-box distances for source grid-point centres, without toolboxes.
% Interior voxels cannot be nearest to an exterior point, so retain boundary.
boundary=bone & convn(single(bone),ones(3,3,3,'single'),'same')<27;
[i,j,k]=ind2sub(N,find(boundary));
bonePoints=double([i j k]);
assert(~isempty(bonePoints), ...
    'The resampled skull has no boundary voxels; review the CT skull mask.');
initialLow=rLow;
initialHigh=rHigh;
[highMask,highPos]=makeAtRadius(rHigh);
highGap=measureGap(highMask);
assert(highGap>=gap, ...
    ['The maximum reserved radius %.2f mm leaves only %.2f mm clearance ' ...
     '(requested %.2f mm). Review the entry, skull mask and aperture.'], ...
    rHigh*h,highGap,gap);
[lowMask,lowPos]=makeAtRadius(rLow);
lowGap=measureGap(lowMask);
if lowGap>=gap
    src=lowMask;r=rLow;bowlSub=lowPos;actual=lowGap;
else
    % Along the chosen outward beam direction, bisect the radius bracket.
    % The accepted discrete geometry is explicitly measured again below.
    while rHigh-rLow>1
        mid=floor((rHigh+rLow)/2);
        [candidate,candidatePos]=makeAtRadius(mid);
        clearance=measureGap(candidate);
        if clearance>=gap
            rHigh=mid;highMask=candidate;highPos=candidatePos;highGap=clearance;
        else
            rLow=mid;
        end
    end
    src=highMask;r=rHigh;bowlSub=highPos;actual=highGap;
end
assert(~any(bone(src))&&actual>=gap-1e-8,'Bowl clearance check failed.');
% The discrete bowl surface and bone voxels can make the minimum clearance
% jump as the radius changes. First try nearby radii if the placement is
% farther than one voxel diagonal from the requested minimum. Accept only
% a small, explicitly reported outward offset (at most two diagonals).
preferredTolerance=sqrt(3)*h;
tolerance=2*preferredTolerance;
if actual>gap+preferredTolerance && lowGap<gap
    searchRadius=ceil(3/h);
    firstRadius=max(initialLow,r-searchRadius);
    lastRadius=min(initialHigh,r+searchRadius);
    for candidateRadius=firstRadius:lastRadius
        if candidateRadius==r,continue;end
        [candidateMask,candidatePos]=makeAtRadius(candidateRadius);
        candidateGap=measureGap(candidateMask);
        if candidateGap>=gap && candidateGap<actual
            src=candidateMask;r=candidateRadius;
            bowlSub=candidatePos;actual=candidateGap;
        end
    end
end
assert(actual>=gap-1e-8 && actual<=gap+tolerance, ...
    ['Cannot place the bowl at %.2f mm within %.2f mm tolerance: ' ...
     'closest safe clearance found %.2f mm (radius %.2f mm). ' ...
     'At the shortest radius %.2f mm the clearance is %.2f mm. ' ...
     'Inspect whether the selected temporal bone is missing from the skull ' ...
     'mask, and check the entry point and CT overlay.'], ...
    gap,tolerance,actual,r*h,initialLow*h,lowGap);
if actual>gap+preferredTolerance
    warning('AubryBowl:DiscreteGap', ...
        ['Requested a minimum of %.2f mm; the closest valid discrete ' ...
         'placement is %.2f mm (%.2f mm farther). Inspect the geometry ' ...
         'preview. The actual clearance is saved in setup.mat.'], ...
        gap,actual,actual-gap);
end
info=struct('requested_mm',gap,'measured_mm',actual, ...
    'overshoot_mm',actual-gap,'tolerance_mm',tolerance, ...
    'radius_auto_designed',true, ...
    'definition','Minimum source-grid-point to boundary bone-voxel BOX distance');

    function [m,pos]=makeAtRadius(radius)
        pos=targetSub-[radius 0 0];
        m=logical(makeBowl(N,pos,radius,diameter,targetSub,'RemoveOverlap',true));
        assert(any(m(:)),'Empty bowl source.');
    end
    function minimum=measureGap(m)
        if any(bone(m)),minimum=0;return;end
        [a,b,c]=ind2sub(N,find(m));points=double([a b c]);
        best=inf;
        for first=1:64:size(points,1)
            q=points(first:min(first+63,size(points,1)),:);
            dist2=zeros(size(q,1),size(bonePoints,1));
            for dim=1:3
                delta=max(abs(q(:,dim)-bonePoints(:,dim).')-0.5,0);
                dist2=dist2+delta.^2;
            end
            best=min(best,min(dist2(:)));
        end
        minimum=sqrt(best)*h;
    end
end

function validateGeometry(g,V)
assert(isfield(g,'ijk0_to_RAS_mm'),'Missing affine transform.');
A=double(g.ijk0_to_RAS_mm);
assert(isequal(size(A),[4 4])&&all(isfinite(A(:)))&&rcond(A)>1e-12,'Invalid volume affine.');
assert(isequal(size(V),double(g.size_IJK(:).')),'Array size does not match geometry.');
end

function validateAubryMedium(meta,mediumFile,inputFile,d,inputWasRelocated,embeddedInput)
required={'ijk0_to_RAS_mm','size_IJK','threshold_HU','dense_bone_HU'};
for j=1:numel(required)
    assert(isfield(meta,required{j}), ...
        'Aubry 介质 MAT 缺少 %s；请重新运行 compare_aubry_coronal。',required{j});
end
if ~embeddedInput
    assert(isfield(meta,'source_input_mat'), ...
        '介质MAT缺少 source_input_mat，无法确定对应定位输入。');
    if ~strcmpi(absoluteLocalPath(meta.source_input_mat),char(inputFile))
        assert(inputWasRelocated,'Aubry介质与定位输入路径不匹配。');
        fprintf('原始输入路径已迁移；继续核对CT尺寸和空间矩阵。\n');
    end
end
sz=double(size(d.ct_hu));
assert(isequal(double(meta.size_IJK(:).'),sz), ...
    'Aubry 介质尺寸与当前 CT 不一致。');
A=double(d.ct_geometry.ijk0_to_RAS_mm);
M=double(meta.ijk0_to_RAS_mm);
assert(isequal(size(M),[4 4])&&max(abs(M(:)-A(:)))<1e-5, ...
    'Aubry 介质坐标矩阵与当前 CT 不一致。');
assert(isscalar(meta.threshold_HU)&&isfinite(meta.threshold_HU)&& ...
    isscalar(meta.dense_bone_HU)&&isfinite(meta.dense_bone_HU)&& ...
    meta.dense_bone_HU>meta.threshold_HU+50, ...
    'Aubry 介质阈值或致密骨端点无效。');
info=whos('-file',mediumFile);
for name={'skull_mask','density_kg_m3','sound_speed_m_s'}
    idx=find(strcmp({info.name},name{1}),1);
    assert(~isempty(idx)&&isequal(double(info(idx).size),sz), ...
        'Aubry 介质缺少同尺寸的 %s。',name{1});
end
end

function [boneExtent,postMM,info]=storedForwardExtent(mediumFile,target,B,gridMM,lateralMM)
% Use the ALREADY saved mask. No HU threshold or centre-ray crossing test.
% Project voxel boxes into the existing beam frame, restricted to the
% lateral bounds of the planned grid. This is a conservative envelope,
% not a declaration that a contralateral skull is present on the centre ray.
M=load(mediumFile,'ijk0_to_RAS_mm','size_IJK','skull_mask');
A=double(M.ijk0_to_RAS_mm);sz=double(M.size_IJK(:));
L=double(B).'*A(1:3,1:3);
offset=double(B).'*(A(1:3,4)-target(:));
halfBox=sum(abs(L),2)/2;
boneExtent=-Inf;selected=0;
for k=1:sz(3)
    [ii,jj]=find(M.skull_mask(:,:,k));
    if isempty(ii),continue;end
    xyz=L*[double(ii(:).')-1;double(jj(:).')-1; ...
        repmat(k-1,1,numel(ii))]+offset;
    keep=xyz(1,:)+halfBox(1)>0 & ...
        abs(xyz(2,:))<=lateralMM+halfBox(2) & ...
        abs(xyz(3,:))<=lateralMM+halfBox(3);
    selected=selected+nnz(keep);
    if any(keep),boneExtent=max(boneExtent,max(xyz(1,keep))+halfBox(1));end
end
info=struct('method','stored_bone_envelope','forward_voxels',selected, ...
    'lateral_half_width_mm',lateralMM,'margin_mm',15, ...
    'contralateral_crossing_required',false,'missing_bone_filled',false);
if isfinite(boneExtent)
    postMM=ceil((boneExtent+info.margin_mm)/gridMM)*gridMM;
else
    % Use the available volume extent as a computational bound only.
    [I,J,K]=ndgrid([-.5 sz(1)-.5],[-.5 sz(2)-.5],[-.5 sz(3)-.5]);
    corners=L*[I(:).';J(:).';K(:).']+offset;
    available=max(corners(1,:));
    assert(isfinite(available)&&available>0,'靶点后方没有可用体数据范围，请检查保存的坐标。');
    boneExtent=NaN;
    postMM=ceil((available+info.margin_mm)/gridMM)*gridMM;
    info.method='stored_CT_extent_no_forward_bone';
    warning(['保存的掩膜在当前声束范围内没有前向颅骨；按已采集CT范围设置计算边界。' ...
        '这不会重新分割或填补缺失的颅骨。']);
end
info.post_target_mm=postMM;
end

function checkLineInsideCT(entry,target,g)
pts=entry+(target-entry)*linspace(0,1,50);
q=double(g.ijk0_to_RAS_mm)\[pts;ones(1,50)];
assert(all(all(q(1:3,:)>=0 & q(1:3,:)<=double(g.size_IJK(:))-1)), ...
    'Entry-target segment leaves acquired CT. Select a valid point or correct the geometry.');
end

function [HU,mask,coverage]=resampleVolumes(d,x,y,z,B,target)
N=[numel(x) numel(y) numel(z)];
HU=zeros(N,'single'); mask=false(N); outside=0;
A=double(d.ct_geometry.ijk0_to_RAS_mm); M=double(d.mask_geometry.ijk0_to_RAS_mm);
ctInterp=griddedInterpolant(single(d.ct_hu),'linear','none');
maskInterp=griddedInterpolant(single(d.thalamus_mask),'nearest','none');
[X,Y]=ndgrid(x,y);
for k=1:N(3)
    local=[X(:).';Y(:).';repmat(z(k),1,numel(X))];
    ras=target+B*local;
    q=A\[ras;ones(1,size(ras,2))]; q=q(1:3,:)+1;
    a=ctInterp(q(1,:),q(2,:),q(3,:));
    bad=~isfinite(a); outside=outside+nnz(bad); a(bad)=-1000;
    HU(:,:,k)=reshape(a,N(1:2));
    q=M\[ras;ones(1,size(ras,2))]; q=q(1:3,:)+1;
    a=maskInterp(q(1,:),q(2,:),q(3,:));
    mask(:,:,k)=reshape(isfinite(a)&a>0.5,N(1:2));
end
coverage=struct('outside_fraction',outside/prod(N), ...
    'outside_CT_handling','water-like background; no extrapolated skull');
end

function [bone,rho,c]=resampleAubryMedium(mediumFile,x,y,z,B,target)
% Density and speed are read from the exported CT-grid material map, not
% recalculated from HU. All three volumes share its original CT affine.
S=load(mediumFile,'ijk0_to_RAS_mm', ...
    'skull_mask','density_kg_m3','sound_speed_m_s');
A=double(S.ijk0_to_RAS_mm);
boneF=griddedInterpolant(single(S.skull_mask),'nearest','none');
rhoF=griddedInterpolant(S.density_kg_m3,'linear','none');
cF=griddedInterpolant(S.sound_speed_m_s,'linear','none');
clear S;
N=[numel(x) numel(y) numel(z)];
bone=false(N);rho=single(1000)*ones(N,'single');
c=single(1500)*ones(N,'single');
[X,Y]=ndgrid(x,y);
for k=1:N(3)
    local=[X(:).';Y(:).';repmat(z(k),1,numel(X))];
    ras=target+B*local;
    q=A\[ras;ones(1,size(ras,2))];q=q(1:3,:)+1;
    b=boneF(q(1,:),q(2,:),q(3,:));
    b=isfinite(b)&b>=0.5;
    r=rhoF(q(1,:),q(2,:),q(3,:));
    v=cF(q(1,:),q(2,:),q(3,:));
    r(~b)=1000;v(~b)=1500;
    assert(all(isfinite(r))&&all(isfinite(v))&& ...
        all(r>0)&&all(v>0),'重采样后的 Aubry 密度或声速无效。');
    bone(:,:,k)=reshape(b,N(1:2));
    rho(:,:,k)=reshape(single(r),N(1:2));
    c(:,:,k)=reshape(single(v),N(1:2));
end
end

function out=toCPU(a)
if isa(a,'gpuArray'),a=gather(a);end
out=single(a);
end

function m=measureField(P,mask,bone,g)
t=g.target_subscript1; m.target_abs_peak_Pa=double(P(t(1),t(2),t(3)));
m.thalamus_max_abs_peak_Pa=double(max(P(mask)));
m.thalamus_mean_abs_peak_Pa=double(mean(P(mask)));
% Report a LOCAL non-bone peak; a source or skull hotspot is not brain focus.
region=reshape(g.x_mm.^2,[],1,1)+reshape(g.y_mm.^2,1,[],1)+reshape(g.z_mm.^2,1,1,[])<=15^2;
region=region&~bone;
ids=find(region);assert(~isempty(ids),'Empty peak-search region.');
[val,j]=max(P(ids)); [i,jj,k]=ind2sub(g.size,ids(j));
local=[g.x_mm(i);g.y_mm(jj);g.z_mm(k)];
m.local_peak_abs_Pa=double(val);m.local_peak_beam_mm=local.';
m.local_peak_RAS_mm=(g.origin_RAS_mm(:)+g.basis_local_to_RAS*local).';
m.local_peak_distance_mm=norm(local);
m.peak_search_definition='Maximum absolute transient pressure within 15 mm of target, excluding threshold bone';
m.local_peak_near_search_boundary=norm(local)>15-2*g.grid_mm;
end

function fig=plotResults(r,g,inputFile)
% One image: three target-centered CT/pressure slices.
S=load(inputFile,'simulation_input');d=S.simulation_input;
A=double(d.ct_geometry.ijk0_to_RAS_mm);
ctSize=size(d.ct_hu);
[ii,jj,kk]=ndgrid([0 ctSize(1)-1],[0 ctSize(2)-1],[0 ctSize(3)-1]);
corners=A*[ii(:).';jj(:).';kk(:).';ones(1,8)];
lo=min(corners(1:3,:),[],2);hi=max(corners(1:3,:),[],2);
ctF=griddedInterpolant(single(d.ct_hu),'linear','none');
clear S d;
P=r.p_abs_peak_Pa;
normalizer=double(max(P(:)));
assert(isfinite(normalizer)&&normalizer>0,'声场为零或无效，无法绘图。');
pF=griddedInterpolant({double(g.x_mm),double(g.y_mm),double(g.z_mm)}, ...
    double(P)/normalizer,'linear','none');
T=g.target_RAS_mm(:);
fig=figure('Name','500 kHz CT and pressure field','Color','w', ...
    'Visible','off','Position',[70,100,1900,680]);
tl=tiledlayout(fig,1,3,'TileSpacing','compact','Padding','compact');
cmap=turbo(256);
planeDims=[1 2 3;1 3 2;2 3 1];
planeNames={'Axial','Coronal','Sagittal'};
axisNames={'RAS X (mm)','RAS Y (mm)','RAS Z (mm)'};
fixedNames={'Z','Y','X'};
for n=1:3
    dims=planeDims(n,:);u=dims(1);v=dims(2);
    a=linspace(lo(u),hi(u),512);b=linspace(lo(v),hi(v),512);
    [U,V]=meshgrid(a,b);
    ras=repmat(T,1,numel(U));ras(u,:)=U(:).';ras(v,:)=V(:).';
    if n==1
        angleDeg=-5;
        theta=deg2rad(angleDeg);
        dx=U(:).'-T(1);dy=V(:).'-T(2);
        ras(1,:)=T(1)+cos(theta)*dx-sin(theta)*dy;
        ras(2,:)=T(2)+sin(theta)*dx+cos(theta)*dy;
    end
    q=A\[ras;ones(1,size(ras,2))];q=q(1:3,:)+1;
    CT=reshape(ctF(q(1,:),q(2,:),q(3,:)),size(U));
    gray=min(max((CT+100)/1600,0),1);gray(~isfinite(gray))=0;
    local=g.basis_local_to_RAS.'*(ras-g.origin_RAS_mm(:));
    Q=reshape(pF(local(1,:),local(2,:),local(3,:)),size(U));
    inSimulation=isfinite(Q);
    Q(~isfinite(Q))=0;Q=min(max(Q,0),1);
    beamRadiusMM=35; % Radius of the displayed tube around the beam axis.
    transverseMM=reshape(hypot(local(2,:),local(3,:)),size(U));
    inTube=inSimulation & transverseMM<=beamRadiusMM;
    % Match the reference: one volume-wide normalizer, linear 0-to-1 colors.
    % Keep every finite pressure sample in the display region, including zero.
    index=1+round(Q*255);
    rgb=reshape(cmap(index(:),:),[size(Q) 3]);
    ax=nexttile(tl,n);image(ax,a,b,repmat(gray,1,1,3));hold(ax,'on');
    % A nonzero opacity floor retains the faint blue weak-field background.
    % Outside the simulation/display region, show CT only.
    h=image(ax,a,b,rgb);
    h.AlphaData=double(inTube).*(.14+.74*sqrt(Q));
    set(ax,'YDir','normal','Color','k','FontSize',11);
    axis(ax,'image');xlim(ax,[a(1) a(end)]);ylim(ax,[b(1) b(end)]);
    colormap(ax,cmap);clim(ax,[0 1]);
    if n==1
        xlabel(ax,'Rotated display X (mm)');ylabel(ax,'Rotated display Y (mm)');
    else
        xlabel(ax,axisNames{u});ylabel(ax,axisNames{v});
    end
    title(ax,sprintf('%s | RAS %s = %.1f mm', ...
        planeNames{n},fixedNames{n},T(dims(3))));
    plot(ax,T(u),T(v),'w+','MarkerSize',10,'LineWidth',1.5);
    barX=a(1)+12;barY=b(1)+12;
    plot(ax,[barX barX+20],[barY barY],'w-','LineWidth',2.5);
    text(ax,barX,barY+4,'20 mm','Color','w','FontSize',9);
end
cb=colorbar(ax);cb.Layout.Tile='east';
% Colors remain linear in pressure; dB labels sit at their true amplitudes.
% Tick spacing is intentionally nonuniform. Zero pressure is -Inf dB.
tickDB=[-20 -12 -6 0];
cb.Ticks=[0 10.^(tickDB/20)];
cb.TickLabels={'-Inf','-20','-12','-6','0'};
cb.Label.String='Relative peak pressure (dB)';
title(tl,{'CT + normalized pressure | three planes through the target', ...
    sprintf(['Shared normalization: max over simulated volume = %.3f Pa; ' ...
    'linear pressure colors; outside display region: CT only'],normalizer)}, ...
    'FontWeight','normal');
end

function fig=makeFullSkullFigure(mediumFile,g,sourceMask)
% Full original CT-grid skull, rather than the beam-aligned solver crop.
S=load(mediumFile,'skull_mask','ijk0_to_RAS_mm');
skull=logical(S.skull_mask);
A=double(S.ijk0_to_RAS_mm);
assert(ndims(skull)==3 && any(skull(:)) && ...
    isequal(size(A),[4 4]) && all(isfinite(A(:))), ...
    '完整颅骨预览需要有效的 CT 网格颅骨掩膜和 RAS 矩阵。');
fig=figure('Name','确认完整颅骨和声束位置','Color','w', ...
    'Visible','off','Position',[80,80,1250,850]);
ax=axes('Parent',fig,'Position',[.09 .16 .84 .74]);
% Crop only empty margins. Every skull voxel keeps its original CT spacing.
rows=find(reshape(any(any(skull,2),3),[],1));
cols=find(reshape(any(any(skull,1),3),[],1));
pages=find(reshape(any(any(skull,1),2),[],1));
rowRange=max(1,rows(1)-1):min(size(skull,1),rows(end)+1);
colRange=max(1,cols(1)-1):min(size(skull,2),cols(end)+1);
pageRange=max(1,pages(1)-1):min(size(skull,3),pages(end)+1);
surface=isosurface(single(skull(rowRange,colRange,pageRange)),0.5);
clear skull S;
assert(~isempty(surface.faces),'原始 CT 网格中没有可显示的颅骨表面。');
v=double(surface.vertices);
% MATLAB isosurface vertices are [column,row,page]; CT arrays are I,J,K.
ijk0=[v(:,2)+rowRange(1)-2, ...
      v(:,1)+colRange(1)-2, ...
      v(:,3)+pageRange(1)-2];
xyzRAS=ijk0*A(1:3,1:3).'+A(1:3,4).';
hold(ax,'on');
patch(ax,'Faces',surface.faces,'Vertices',xyzRAS, ...
    'FaceColor',[.75 .78 .81],'FaceAlpha',.29,'EdgeColor','none');
plotSourceAndTargets(ax,g,sourceMask);
% RAS +Y is anterior. Save the figure as an anatomical frontal view;
% the interactive figure can still be rotated after it appears.
limits=[xlim(ax);ylim(ax);zlim(ax)];
cameraCenter=mean(limits,2).';
cameraDistance=3*max(diff(limits,1,2));
camtarget(ax,cameraCenter);
camup(ax,[0 0 1]);
campos(ax,cameraCenter+[0 cameraDistance 0]);
camproj(ax,'orthographic');
camzoom(ax,0.75);  % Make the saved frontal skull 25% smaller to show its full outline.

end

function accepted=waitForGeometryConfirmation(fig)
setappdata(fig,'GeometryAccepted',false);
uicontrol(fig,'Style','pushbutton','String','确认并开始仿真', ...
    'Units','normalized','Position',[.34 .012 .22 .055], ...
    'FontSize',12,'FontWeight','bold', ...
    'Callback',@(src,~) acceptGeometry(ancestor(src,'figure')));
uicontrol(fig,'Style','pushbutton','String','取消', ...
    'Units','normalized','Position',[.60 .012 .11 .055], ...
    'FontSize',12, ...
    'Callback',@(src,~) delete(ancestor(src,'figure')));
set(fig,'CloseRequestFcn',@(src,~) delete(src),'Visible','on');
rotate3d(fig,'on');
drawnow;
uiwait(fig);
accepted=isgraphics(fig) && getappdata(fig,'GeometryAccepted');
if isgraphics(fig),delete(fig);end
end

function acceptGeometry(fig)
if isgraphics(fig)
    setappdata(fig,'GeometryAccepted',true);
    uiresume(fig);
end
end

function fig=makeGeometryFigure(g,bone,sourceMask)
assert(isequal(size(bone),size(sourceMask),g.size), ...
    '几何预览中的颅骨和换能器掩膜尺寸不匹配。');
fig=figure('Name','500 kHz 仿真前几何','Color','w', ...
    'Visible','off','Position',[80,80,1250,850]);
ax=axes('Parent',fig,'Position',[.10 .12 .82 .78]);
plotGeometryPreview(ax,g,bone,sourceMask);
end

function plotGeometryPreview(ax,g,bone,sourceMask)
% Preview exactly the pre-solver bone/source masks, with downsampled bone
% surface for a legible figure. Display patient RAS coordinates, not the
% beam-aligned grid, so temporal entry height and actual direction are clear.
stride=max(2,ceil(max(g.size)/180));
coarse=false(ceil(double(g.size)/stride));
for di=1:stride
    for dj=1:stride
        for dk=1:stride
            block=bone(di:stride:end,dj:stride:end,dk:stride:end);
            extent=[size(block,1) size(block,2) size(block,3)];
            coarse(1:extent(1),1:extent(2),1:extent(3))= ...
                coarse(1:extent(1),1:extent(2),1:extent(3))|block;
        end
    end
end
hold(ax,'on');
if any(coarse(:)) && any(~coarse(:))
    surface=isosurface(single(coarse),0.5);
    if ~isempty(surface.faces)
        v=double(surface.vertices);
        offset=(stride-1)*g.grid_mm/2;
        xyzLocal=[g.x_mm(1)+offset+(v(:,2)-1)*stride*g.grid_mm, ...
             g.y_mm(1)+offset+(v(:,1)-1)*stride*g.grid_mm, ...
             g.z_mm(1)+offset+(v(:,3)-1)*stride*g.grid_mm];
        xyzRAS=xyzLocal*g.basis_local_to_RAS.'+g.origin_RAS_mm(:).';
        patch(ax,'Faces',surface.faces,'Vertices',xyzRAS, ...
            'FaceColor',[.72 .77 .81],'FaceAlpha',.4, ...
            'EdgeColor','none');
    end
end
plotSourceAndTargets(ax,g,sourceMask);
title(ax,{'仿真前局部几何（患者 RAS 坐标）', ...
    sprintf('橙：入射点  红：丘脑  蓝：换能器  |  高度差 %.1f mm  骨间距 %.1f mm', ...
        g.entry_RAS_mm(3)-g.target_RAS_mm(3), ...
        g.bone_clearance.measured_mm)}, ...
    'FontWeight','bold');
end

function plotSourceAndTargets(ax,g,sourceMask)
assert(isequal(size(sourceMask),g.size),'换能器掩膜与几何网格不匹配。');
[i,j,k]=ind2sub(g.size,find(sourceMask));
assert(~isempty(i),'几何预览中的换能器掩膜为空。');
if numel(i)>6000
    selected=round(linspace(1,numel(i),6000));
    i=i(selected);j=j(selected);k=k(selected);
end
% MATLAB vector indexing can return a row or a column depending on the
% stored axis shape; force each coordinate into one row (3 x point count).
sourceLocal=[reshape(double(g.x_mm(i)),1,[]); ...
             reshape(double(g.y_mm(j)),1,[]); ...
             reshape(double(g.z_mm(k)),1,[])];
assert(isequal(size(g.basis_local_to_RAS),[3 3]) && ...
    size(sourceLocal,1)==3 && numel(g.origin_RAS_mm)==3, ...
    '预览坐标维度不匹配：需要 3×3 方向矩阵和 3×N 声源坐标。');
sourceRAS=g.origin_RAS_mm(:)+double(g.basis_local_to_RAS)*sourceLocal;
scatter3(ax,sourceRAS(1,:),sourceRAS(2,:),sourceRAS(3,:),5, ...
    [.10 .43 .83],'filled');
beamRAS=g.origin_RAS_mm(:)+g.basis_local_to_RAS* ...
    [-g.actual_radius_mm g.post_target_mm;0 0;0 0];
plot3(ax,beamRAS(1,:),beamRAS(2,:),beamRAS(3,:), ...
    '--','Color',[.31 .60 .42],'LineWidth',1.2);
plot3(ax,g.target_RAS_mm(1),g.target_RAS_mm(2),g.target_RAS_mm(3), ...
    'p','MarkerSize',15, ...
    'MarkerFaceColor',[.92 .22 .20],'MarkerEdgeColor','w');
plot3(ax,g.entry_RAS_mm(1),g.entry_RAS_mm(2),g.entry_RAS_mm(3),'o', ...
    'MarkerSize',7,'MarkerFaceColor',[1 .66 .16],'MarkerEdgeColor','k');
axis(ax,'equal');axis(ax,'vis3d');view(ax,35,24);
set(ax,'Color',[.975 .98 .99],'FontSize',10);
grid(ax,'on');box(ax,'on');
xlabel(ax,'RAS X (mm)');ylabel(ax,'RAS Y (mm)');zlabel(ax,'RAS Z (mm)');
end

function out=uniqueRunDirectory(parent,inputBaseName)
root=fullfile(parent,'kwave_results',inputBaseName);if ~exist(root,'dir'),mkdir(root);end
stamp=char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'));out=fullfile(root,stamp);n=1;
while exist(out,'dir'),out=fullfile(root,sprintf('%s_%d',stamp,n));n=n+1;end
[ok,msg]=mkdir(out);assert(ok,'Cannot create result directory: %s',msg);
end

function writeSummary(folder,r,g,cfg,t)
fid=fopen(fullfile(folder,'summary.txt'),'w');assert(fid>=0,'Cannot write summary.');
c=onCleanup(@()fclose(fid));m=r.metrics;
fprintf(fid,'EXPLORATORY SIMULATION: UNCALIBRATED BONE / WATER MODEL\n');
fprintf(fid,'Frequency: %.3f kHz\n',cfg.frequency_Hz/1e3);
fprintf(fid,'Compute backend: %s; k-Wave DataCast: %s\n', ...
    cfg.compute_backend,cfg.data_cast);
if strcmp(cfg.compute_backend,'GPU')
    fprintf(fid,'GPU: %s; free memory at selection: %.3f GB\n', ...
        cfg.gpu_name,cfg.gpu_available_memory_bytes/1024^3);
end
fprintf(fid,'Actual aperture: %.3f mm; curvature radius: %.3f mm\n',g.actual_diameter_mm,g.actual_radius_mm);
fprintf(fid,'Grid: %.3f mm; dt: %.6g s; Nt: %d\n',cfg.grid_mm,t.dt_s,t.Nt);
fprintf(fid,'Entry RAS mm: %.6f %.6f %.6f\n',g.entry_RAS_mm);
fprintf(fid,'Target RAS mm: %.6f %.6f %.6f\n',g.target_RAS_mm);
fprintf(fid,'Bowl rear-center RAS mm: %.6f %.6f %.6f\n',g.bowl_rear_center_RAS_mm);
fprintf(fid,'Requested / measured voxelized bone gap: %.3f / %.3f mm\n',cfg.transducer_gap_mm,g.bone_clearance.measured_mm);
if isfield(cfg,'domain_extent')
    fprintf(fid,'Post-target domain method: %s; extent %.3f mm. No centre-ray skull crossing required.\n', ...
        cfg.domain_extent.method,g.post_target_mm);
else
    fprintf(fid,'Saved post-target domain extent: %.3f mm (reused).\n',g.post_target_mm);
end
if isfield(cfg,'geometry_mode') && strcmp(cfg.geometry_mode,'reused_saved_setup')
    fprintf(fid,'Source mask, geometry, material arrays and time grid reused from saved setup.\n');
else
    fprintf(fid,'Saved entry/target reused; bowl generated by the original clearance rule.\n');
end
fprintf(fid,'Numerical additive source amplitude: %.6g Pa\n',cfg.source_amplitude_Pa);
fprintf(fid,'Target absolute transient peak: %.6g Pa\n',m.target_abs_peak_Pa);
fprintf(fid,'Thalamus maximum / mean absolute transient peak: %.6g / %.6g Pa\n',m.thalamus_max_abs_peak_Pa,m.thalamus_mean_abs_peak_Pa);
fprintf(fid,'Local non-bone peak RAS mm: %.6f %.6f %.6f\n',m.local_peak_RAS_mm);
fprintf(fid,'Local peak distance to target: %.6f mm\n',m.local_peak_distance_mm);
fprintf(fid,'Local peak near search boundary: %d\n',m.local_peak_near_search_boundary);
fprintf(fid,'Peak search: %s\n',m.peak_search_definition);
fprintf(fid,'RMS is over the entire simulation window. No intensity or heating estimate.\n');
fprintf(fid,'Input basename: %s\n',cfg.input_basename);
fprintf(fid,'Entry: existing Aubry medium MAT; linked or embedded simulation_input.\n');
fprintf(fid,'Density/speed reference: %s\n',cfg.material_reference);
fprintf(fid,'Aubry source threshold: %.6g HU; dense-bone endpoint: %.6g HU.\n', ...
    cfg.bone_threshold_HU,cfg.bone_reference_HU);
fprintf(fid,'Inside CT skull mask: fraction = clip(HU / dense-bone endpoint,0,1); rho = 1000+1100*fraction kg/m^3; c = 1500+1400*fraction m/s.\n');
fprintf(fid,'Outside skull mask: rho = 1000 kg/m^3; c = 1500 m/s.\n');
fprintf(fid,'CT-grid rho/c were resampled onto the beam grid before simulation.\n');
fprintf(fid,'Reference conditions / limitations: %s\n',cfg.material_limitations);
fprintf(fid,'Attenuation ASSUMPTION: bone endpoint %.6g, water %.6g dB/(MHz^y cm); y=%.6g.\n', ...
    cfg.bone_alpha,cfg.background_alpha,cfg.alpha_power);
fprintf(fid,'Attenuation weighting: density fraction inside resampled skull mask; zero outside bone.\n');
fprintf(fid,'Not a patient-specific safety or treatment prediction.\n');
end

function p=absoluteLocalPath(p)
j=java.io.File(char(p));
p=char(j.getCanonicalPath());
end

function [inputFile,relocated]=resolveLinkedInput(mediumFile,meta)
% Only auto-select an exact same-basename MAT near the selected medium.
inputFile=''; relocated=false;
assert(isfield(meta,'source_input_mat'), ...
    ['该介质MAT既没有内嵌simulation_input，也没有source_input_mat。' ...
     '无法确定丘脑、入射点和靶点，请使用包含这些信息的完整导出文件。']);
recorded=string(meta.source_input_mat);
assert(isscalar(recorded)&&~ismissing(recorded)&&strlength(strip(recorded))>0, ...
    'source_input_mat必须是单个有效路径。');
recorded=char(recorded);
if isfile(recorded)
    inputFile=absoluteLocalPath(recorded);
    return;
end
% Accommodate either Windows or Unix path separators in moved metadata.
normalized=strrep(strrep(recorded,'\',filesep),'/',filesep);
[~,base,ext]=fileparts(normalized);
expectedName=[base ext];
assert(~isempty(base)&&strcmpi(ext,'.mat'),'source_input_mat不是有效MAT路径。');
parent=fileparts(mediumFile);
caseRoot=fileparts(parent);
datasetRoot=fileparts(caseRoot);
roots={parent,caseRoot,datasetRoot};
candidates={};
% Resolve relative stored paths (e.g. CASE_1/RECONSTRUCTION/CT_VOLUME.MAT)
% against medium dir, case dir, and dataset root dir.
for j=1:numel(roots)
    relativeCandidate=fullfile(roots{j},normalized);
    if isfile(relativeCandidate),candidates{end+1}=relativeCandidate;end %#ok<AGROW>
end
% Also check published sibling directory: CASE_xx/RECONSTRUCTION/<expectedName or CT_VOLUME.MAT>
reconCandidate=fullfile(caseRoot,'RECONSTRUCTION',expectedName);
if isfile(reconCandidate),candidates{end+1}=reconCandidate;end
reconStd=fullfile(caseRoot,'RECONSTRUCTION','CT_VOLUME.MAT');
if isfile(reconStd),candidates{end+1}=reconStd;end
for j=1:numel(roots)
    candidate=fullfile(roots{j},expectedName);
    if isfile(candidate),candidates{end+1}=candidate;end %#ok<AGROW>
end
for j=1:numel(candidates),candidates{j}=absoluteLocalPath(candidates{j});end
if ispc
    keys=cellfun(@lower,candidates,'UniformOutput',false);
else
    keys=candidates;
end
[~,keep]=unique(keys,'stable');candidates=candidates(keep);
if numel(candidates)==1
    inputFile=candidates{1};relocated=true;
    return;
end
fprintf('介质MAT记录的原输入路径不可用：\n%s\n',recorded);
fprintf('请选回同一病例的原始输入MAT（应含simulation_input）：%s 或 CT_VOLUME.MAT\n',expectedName);
[f,p]=uigetfile({'CT_VOLUME.MAT;*.mat','Simulation input MAT'}, ...
    '选择该介质对应的原始定位输入MAT（不要选另一病例）', ...
    fullfile(parent,expectedName));
if isequal(f,0),return;end
assert(strcmpi(f,expectedName) || strcmpi(f,'CT_VOLUME.MAT'), ...
    '输入文件名与介质记录不符。需要%s或CT_VOLUME.MAT，你选择了%s。',expectedName,f);
inputFile=absoluteLocalPath(fullfile(p,f));
relocated=true;
end

function runDir=runFromSavedSetup(setupFile,backendChoice,confirmGeometry)
% No new segmentation, coordinate selection, source placement, resampling,
% grid padding, time-step calculation or source-waveform generation here.
S=load(setupFile);
required={'cfg','geom','medium','source','time','bone','thalamus'};
assert(all(isfield(S,required)),'setup.mat缺少完整的仿真设置。');
cfg=S.cfg;geom=S.geom;medium=S.medium;source=S.source;time=S.time;
bone=S.bone;thalamus=S.thalamus;
N=double(geom.size(:).');h=double(geom.grid_mm);
assert(numel(N)==3 && all(N>=2) && all(N==fix(N)) && isscalar(h) && h>0, ...
    '保存的网格尺寸或间距无效。');
assert(isequal(size(bone),N,size(thalamus),size(source.p_mask)), ...
    '保存的颅骨、丘脑、声源掩膜与网格尺寸不一致。');
assert(any(source.p_mask(:))&&any(thalamus(:)), ...
    '保存的换能器或丘脑掩膜为空。');
assert(isequal(size(medium.sound_speed),N,size(medium.density)), ...
    '保存的声速或密度数组与网格不一致。');
assert(all(isfinite(medium.sound_speed(:)))&&all(medium.sound_speed(:)>0)&& ...
    all(isfinite(medium.density(:)))&&all(medium.density(:)>0), ...
    '保存的介质含无效声速或密度。');
assert(isscalar(time.Nt)&&isfinite(time.Nt)&&time.Nt>=2&&time.Nt==fix(time.Nt)&& ...
    isscalar(time.dt_s)&&isfinite(time.dt_s)&&time.dt_s>0, ...
    '保存的时间步数或步长无效。');
assert(isvector(source.p)&&numel(source.p)==time.Nt&&all(isfinite(source.p(:))), ...
    '保存的声源时间序列与Nt不一致。');
if nargin<2 || isempty(backendChoice)
    if isfield(cfg,'compute_backend'),backendChoice=cfg.compute_backend;
    else,backendChoice='GPU';end
end
backend=selectComputeBackend(struct(),backendChoice);
cfg.compute_backend=backend.compute_backend;cfg.data_cast=backend.data_cast;
cfg.gpu_name=backend.gpu_name;
cfg.gpu_available_memory_bytes=backend.gpu_available_memory_bytes;
cfg.geometry_mode='reused_saved_setup';
cfg.reused_setup_mat=setupFile;
if ~isfield(cfg,'input_basename'),cfg.input_basename='reused_setup';end
runDir=uniqueRunDirectory(fileparts(setupFile),cfg.input_basename);
kgrid=kWaveGrid(N(1),h*1e-3,N(2),h*1e-3,N(3),h*1e-3);
kgrid.setTime(time.Nt,time.dt_s);
if isfield(S,'modelNotes'),modelNotes=S.modelNotes;else,modelNotes={};end
modelNotes=[modelNotes(:); ...
    {'Reused saved medium, source mask/waveform, geometry and time grid; no segmentation or source placement.'}];
S.cfg=cfg;S.modelNotes=modelNotes;S.reused_setup_mat=setupFile;
save(fullfile(runDir,'setup.mat'),'-struct','S','-v7.3');
fprintf('直接复用setup.mat：%s\n',setupFile);
fprintf('网格 [%d %d %d]，间距%.3f mm；Nt=%d，dt=%.6g s。\n',N,h,time.Nt,time.dt_s);
fprintf('换能器掩膜、波形、定位和介质保持保存值；输出：%s\n',runDir);
fig=makeGeometryFigure(geom,bone,source.p_mask);
exportgraphics(fig,fullfile(runDir,'geometry_preview.png'),'Resolution',220);
if confirmGeometry
    if ~waitForGeometryConfirmation(fig)
        fprintf('已取消：未启动仿真。\n');return;
    end
else
    close(fig);
end
sensor.mask=true(N);sensor.record={'p_max','p_min','p_rms'};
sensor.record_start_index=1;
timer=tic;
raw=kspaceFirstOrder3D(kgrid,medium,source,sensor, ...
    'PMLInside',false,'PMLSize',cfg.pml_size,'DataCast',cfg.data_cast, ...
    'PlotSim',cfg.plot_sim,'PlotFreq',40,'PlotScale','auto', ...
    'DisplayMask',bone|source.p_mask,'Smooth',[false false false]);
elapsed=toc(timer);
results=struct;
results.p_max_Pa=reshape(toCPU(raw.p_max),N);
results.p_min_Pa=reshape(toCPU(raw.p_min),N);
results.p_rms_full_window_Pa=reshape(toCPU(raw.p_rms),N);
clear raw;
assert(all(isfinite(results.p_max_Pa(:)))&&all(isfinite(results.p_min_Pa(:)))&& ...
    all(isfinite(results.p_rms_full_window_Pa(:))),'仿真结果含非有限值，请检查已保存的设置。');
results.p_abs_peak_Pa=max(abs(results.p_min_Pa),abs(results.p_max_Pa));
results.elapsed_s=elapsed;
results.metrics=measureField(results.p_abs_peak_Pa,thalamus,bone,geom);
results.rms_definition='RMS over all recorded time samples; not pulse-on RMS';
save(fullfile(runDir,'results.mat'),'results','geom','cfg','time','modelNotes','-v7.3');
writeSummary(runDir,results,geom,cfg,time);
inputFile='';
if isfield(S,'inputFile'),inputFile=char(S.inputFile);end
if isempty(inputFile) || ~isfile(inputFile)
    candInput=fullfile(fileparts(stripTrailingSepLocal(fileparts(setupFile))),'RECONSTRUCTION','CT_VOLUME.MAT');
    if isfile(candInput),inputFile=candInput;end
end
if ~isempty(inputFile)&&isfile(inputFile)
    fig=plotResults(results,geom,inputFile);
else
    fprintf('原始CT输入路径不可用，使用setup内的局部网格绘制结果。\n');
    fig=plotSavedGridResults(results,geom,bone);
end
exportgraphics(fig,fullfile(runDir,'pressure_CT.png'),'Resolution',220);
close(fig);verifyOutputImages(runDir);
assignin('base','thalamus_kwave_results',results);
assignin('base','thalamus_kwave_geometry',geom);
fprintf('仿真完成，用时%.1f分钟，输出：%s\n',elapsed/60,runDir);
end

function fig=plotSavedGridResults(r,g,bone)
% Self-contained plotting fallback; bone outlines come from the saved mask.
P=double(r.p_abs_peak_Pa);ref=max(P(:));
if ref>0,db=20*log10(max(P/ref,realmin));else,db=-30*ones(size(P));end
t=g.target_subscript1;
planes={squeeze(db(:,:,t(3))).',squeeze(db(:,t(2),:)).',squeeze(db(t(1),:,:)).'};
outlines={squeeze(bone(:,:,t(3))).',squeeze(bone(:,t(2),:)).',squeeze(bone(t(1),:,:)).'};
xaxes={g.x_mm,g.x_mm,g.y_mm};yaxes={g.y_mm,g.z_mm,g.z_mm};
labels={'X / Y','X / Z','Y / Z'};
xlabels={'Beam X (mm)','Beam X (mm)','Beam Y (mm)'};
ylabels={'Beam Y (mm)','Beam Z (mm)','Beam Z (mm)'};
fig=figure('Name','Saved-grid pressure','Color','w','Visible','off', ...
    'Position',[80 100 1450 520]);
for j=1:3
    ax=subplot(1,3,j,'Parent',fig);
    imagesc(ax,xaxes{j},yaxes{j},planes{j},[-30 0]);
    set(ax,'YDir','normal');axis(ax,'image');hold(ax,'on');
    if any(outlines{j}(:))&&any(~outlines{j}(:))
        contour(ax,xaxes{j},yaxes{j},double(outlines{j}),[.5 .5],'w','LineWidth',.7);
    end
    xlabel(ax,xlabels{j});ylabel(ax,ylabels{j});title(ax,labels{j});
    cb=colorbar(ax);cb.Label.String='Normalized pressure (dB)';
end
colormap(fig,turbo);
sgtitle(fig,'Saved beam grid; target at origin; white: saved bone mask');
end


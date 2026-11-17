function batch_review_skull_nrrd(rootDir,idRange)
% BATCH_REVIEW_SKULL_NRRD  批量人工检查标注 MAT（编号_CT.mat，即脱敏后的 smooth 版）的颅骨分割和丘脑位置。
% 保存本文件后运行：batch_review_skull_nrrd
% 或：batch_review_skull_nrrd('D:\颅骨数据集')
% 只看编号 10~50：batch_review_skull_nrrd('D:\颅骨数据集',[10 50])
%   （按文件名里的编号筛选，含两端；第一个参数传 [] 则弹窗选文件夹）
%   其他编号已有的标注保留在同一个 review_mat.csv 中，不会被覆盖。
% MATLAB R2022b/R2024a；不需要 k-Wave 或 Slicer。
% 输入文件只读；结果保存到根目录的 _skull_review\review_mat.csv。
% 3D：颅骨（可调透明度）+ 标注 MAT 的 thalamus_mask（左丘脑，红色）及其质心（黄点），
%     统一换算到标注时摆正后的 RAS（mm）。
% 要看其他 MAT（如 编号_CT.mat），修改下面的 suffix。
% 颅骨来源（下拉框，换病例时回到默认）：
%   仿真颅骨：病例文件夹 model_heatmap_Aubry_only\编号_CT_aubry_simulation_medium.mat 的
%     skull_mask，即 k-Wave 实际用的颅骨（阈值 SimulationHU；由脱敏前 CT 生成）。默认。
%   标注颅骨：标注 MAT 的 skull_mask（阈值 StoredHU；smooth 版含脱敏后重算的面部区域）。
%   HU阈值：标注 MAT 的 ct_hu >= 输入的 HU，只做阈值，不去除检查床/碎块。
%   都只读，不修改任何文件。标记时把来源记入 CSV 的 ReviewSource，HU阈值时另记 ReviewHU。
%   旧版本标过的病例（没有 ReviewSource）按「标注颅骨」补记。
% 快捷键：1可以/2待定/3不好/4头骨完整-丘脑位置有问题/5头骨畸形-丘脑位置有问题
%          （标记并下一例），左右切病例；U下一未检查，S保存。编辑备注/HU时快捷键暂停。

if nargin<1 || isempty(rootDir)
    rootDir=uigetdir(pwd,'选择包含标注 MAT 的总文件夹（递归搜索）');
    if isequal(rootDir,0), return; end
end
rootDir=char(rootDir);
if ~isfolder(rootDir), error('文件夹不存在：%s',rootDir); end
[ok,attr]=fileattrib(rootDir); if ok, rootDir=attr.Name; end
outDir=fullfile(rootDir,'_skull_review');
if ~isfolder(outDir), mkdir(outDir); end
stateFile=fullfile(outDir,'review_mat_progress.mat');
csvFile=fullfile(outDir,'review_mat.csv');
suffix='_CT.mat';
files=dir(fullfile(rootDir,'**',['*' suffix]));
files=files(~[files.isdir]);
tokens=regexp({files.name},['^(\d+)' regexptranslate('escape',suffix) '$'],'tokens','once','ignorecase');
keep=~cellfun(@isempty,tokens); files=files(keep); tokens=tokens(keep);
if isempty(files), error('未找到 编号%s。已递归搜索：%s',suffix,rootDir); end
ids=cellfun(@(x)str2double(x{1}),tokens)';
paths=string(fullfile({files.folder},{files.name}))';
prefix=string(rootDir); if ~endsWith(prefix,filesep), prefix=prefix+filesep; end
rel=extractAfter(paths,strlength(prefix));
% 完整相对路径作为身份，重复编号也保留为不同记录。
T=table(ids,string({files.name})',rel,paths,[files.bytes]',[files.datenum]', ...
    repmat("未检查",numel(files),1),NaN(numel(files),1),NaN(numel(files),1), ...
    repmat("",numel(files),1),NaN(numel(files),1), ...
    repmat("",numel(files),1),repmat("",numel(files),1), ...
    'VariableNames',{'CaseID','FileName','RelativePath','FullPath','FileBytes', ...
    'FileDatenum','Status','StoredHU','SimulationHU','ReviewSource','ReviewHU','Notes','ReviewedAt'});
statuses=["可以","待定","不好","不好-头骨完整-丘脑位置有问题","不好-头骨畸形-丘脑位置有问题"];
sources=["仿真颅骨","标注颅骨","HU阈值"];
T=sortrows(T,{'CaseID','RelativePath'});
if isfile(stateFile)
    old=load(stateFile,'records');
    copied={'Status','Notes','ReviewedAt'};
    copied=[copied intersect({'StoredHU','SimulationHU','ReviewSource','ReviewHU'}, ...
    old.records.Properties.VariableNames)];
    [found,loc]=ismember(T.RelativePath,string(old.records.RelativePath));
    for q=find(found)'
        p=loc(q);
        if T.FileBytes(q)==old.records.FileBytes(p) && ...
                abs(T.FileDatenum(q)-old.records.FileDatenum(p))<1e-9
            T(q,copied)=old.records(p,copied);
        else
            T.Notes(q)="源文件已更新，需重新检查。原备注："+string(old.records.Notes(p));
        end
    end
    if ~ismember('ReviewSource',old.records.Properties.VariableNames)
        % 旧版本只能看标注 MAT 的颅骨。
        done=ismember(T.Status,statuses);
        T.ReviewSource(done & isnan(T.ReviewHU))="标注颅骨";
        T.ReviewSource(done & ~isnan(T.ReviewHU))="HU阈值";
    end
end
% 全部记录留在 Tall 中保存；界面只浏览所选编号范围 T。
Tall=T; selRows=(1:height(T))';
if nargin>=2 && ~isempty(idRange)
    if ~isnumeric(idRange) || numel(idRange)~=2 || any(~isfinite(idRange)) || idRange(1)>idRange(2)
        error('编号范围请写成 [起始编号 结束编号]，例如 [10 50]。');
    end
    selRows=find(T.CaseID>=idRange(1) & T.CaseID<=idRange(2));
    if isempty(selRows), error('编号 %g~%g 范围内没有文件。',idRange(1),idRange(2)); end
    T=T(selRows,:);
    fprintf('\n只检查编号 %g~%g。\n',idRange(1),idRange(2));
end
fprintf('\n找到 %d 个文件；按编号排序，不要求编号连续。\n',height(T));
idx=find(T.Status=="未检查",1); if isempty(idx), idx=1; end
busy=false; loaded=false; skullPatch=gobjects(0);
ct=[]; storedSkull=[]; meta=[]; thalFV=[]; center=[]; nThal=0; viewHU=NaN;
simSkull=[]; simMeta=[]; viewMode=1;
saveRecords();  % 启动即建立清单；无法保存时不开始标记。

fig=figure('Name','颅骨分割与丘脑位置人工检查','NumberTitle','off', ...
    'Color',[.96 .96 .96],'Units','normalized','Position',[.04 .06 .92 .87], ...
    'CloseRequestFcn',@closeApp,'WindowKeyPressFcn',@keyPress);
info=uicontrol(fig,'Style','text','Units','normalized','Position',[.02 .956 .96 .035], ...
    'HorizontalAlignment','left','FontSize',12,'BackgroundColor',get(fig,'Color'));
pathText=uicontrol(fig,'Style','text','Units','normalized','Position',[.02 .918 .96 .031], ...
    'HorizontalAlignment','left','FontSize',10,'BackgroundColor',get(fig,'Color'));
picker=uicontrol(fig,'Style','popupmenu','Units','normalized','Position',[.02 .868 .38 .039], ...
    'String',cellstr(T.FileName),'Value',idx,'Callback',@pickCase,'FontSize',10);
makeButton('上一例',[.41 .868 .075 .04],@(~,~)navigate(-1));
makeButton('下一例',[.49 .868 .075 .04],@(~,~)navigate(1));
makeButton('下一未检查',[.57 .868 .105 .04],@nextUnreviewed);
makeButton('定位编号',[.68 .868 .085 .04],@jumpID);
makeButton('保存',[.78 .868 .09 .04],@manualSave);
makeButton('左侧视角',[.88 .868 .10 .04],@(~,~)view(ax3,-90,0));
ax3=axes(fig,'Position',[.06 .20 .88 .64]);
makeText('颅骨透明度',[.02 .137 .07 .027]);
alphaSlider=uicontrol(fig,'Style','slider','Units','normalized','Position',[.09 .14 .12 .025], ...
    'Min',0,'Max',1,'Value',.6,'Callback',@alphaChanged);
makeText('3D步长',[.22 .137 .045 .027]);
% 步长1为原分辨率（较慢）；步长越大越快，但颅骨越粗糙、薄骨被加厚。
stepBox=uicontrol(fig,'Style','popupmenu','Units','normalized','Position',[.265 .135 .07 .033], ...
    'String',{'1 精细','2','3 快速'},'Value',2,'Callback',@(~,~)redraw());
makeText('颅骨来源',[.345 .137 .055 .027]);
sourceBox=uicontrol(fig,'Style','popupmenu','Units','normalized','Position',[.40 .135 .10 .033], ...
    'String',cellstr(sources),'Value',1,'Callback',@sourceChanged);
makeText('HU',[.51 .137 .025 .027]);
huEdit=makeEdit('',[.535 .135 .055 .033],@huChanged);
makeButton('用仿真HU',[.595 .132 .07 .038],@useSimulationHU);
autoBox=uicontrol(fig,'Style','checkbox','Units','normalized','Position',[.675 .135 .14 .031], ...
    'String','标记后自动下一例','Value',1,'BackgroundColor',get(fig,'Color'));
markButtons=gobjects(1,numel(statuses));
for b=1:numel(statuses)
    markButtons(b)=makeButton(sprintf('%d %s',b,erase(statuses(b),"不好-")), ...
        [.02+(b-1)*.193 .085 .183 .04],@(~,~)markCase(statuses(b)));
end
makeText('备注',[.02 .045 .06 .03]);
notesEdit=makeEdit('',[.09 .043 .87 .035],@notesChanged);
statusText=uicontrol(fig,'Style','text','Units','normalized','Position',[.02 .003 .96 .035], ...
    'HorizontalAlignment','left','FontSize',10,'BackgroundColor',get(fig,'Color'));
% 使用轴内交互，避免全局rotate3d模式接管窗口快捷键。
ax3.Interactions=[rotateInteraction zoomInteraction];
loadCurrent();

    function h=makeButton(label,p,cb)
        h=uicontrol(fig,'Style','pushbutton','Units','normalized','Position',p, ...
            'String',label,'FontSize',10,'Callback',cb);
    end
    function makeText(label,p)
        uicontrol(fig,'Style','text','Units','normalized','Position',p, ...
            'String',label,'HorizontalAlignment','left','BackgroundColor',get(fig,'Color'));
    end
    function h=makeEdit(s,p,cb)
        h=uicontrol(fig,'Style','edit','Units','normalized','Position',p, ...
            'String',s,'HorizontalAlignment','left','Callback',cb,'BackgroundColor','white');
    end
    function releaseBusy()
        busy=false;
    end
    function loadCurrent()
        if busy, return; end
        busy=true; guard=onCleanup(@releaseBusy); %#ok<NASGU>
        loaded=false; skullPatch=gobjects(0); ct=[]; storedSkull=[]; simSkull=[];
        set(markButtons,'Enable','off');
        set(info,'String',sprintf('正在读取 %d/%d：%s',idx,height(T),T.FileName(idx)));
        set(pathText,'String',char(T.RelativePath(idx)));
        set(notesEdit,'String',char(T.Notes(idx)));
        updatePicker(); cla(ax3,'reset'); drawnow;
        try
            S=load(char(T.FullPath(idx)),'simulation_input');
            if ~isfield(S,'simulation_input'), error('MAT 中缺少 simulation_input。'); end
            d=S.simulation_input; clear S;
            for f={'ct_hu','skull_mask','thalamus_mask','ct_geometry','mask_geometry'}
                if ~isfield(d,f{1}), error('缺少 simulation_input.%s',f{1}); end
            end
            % 两个 geometry 都是摆正后的 RAS（mm），颅骨与丘脑在同一坐标系。
            G=double(d.ct_geometry.ijk0_to_RAS_mm); meta=struct('D',G(1:3,1:3),'origin',G(1:3,4));
            G=double(d.mask_geometry.ijk0_to_RAS_mm); lm=struct('D',G(1:3,1:3),'origin',G(1:3,4));
            ct=d.ct_hu; storedSkull=logical(d.skull_mask); lab=logical(d.thalamus_mask);
            if isfield(d,'preview_threshold_HU'), T.StoredHU(idx)=double(d.preview_threshold_HU); end
            clear d;
            mediumFile=fullfile(fileparts(char(T.FullPath(idx))),'model_heatmap_Aubry_only', ...
                sprintf('%g_CT_aubry_simulation_medium.mat',T.CaseID(idx)));
            if isfile(mediumFile)
                M=load(mediumFile,'threshold_HU','skull_mask','ijk0_to_RAS_mm');
                T.SimulationHU(idx)=double(M.threshold_HU);
                simSkull=logical(M.skull_mask);
                % 介质由 compare_aubry_coronal 按标注 MAT 的 ct_geometry 保存，已是摆正后的 RAS。
                G=double(M.ijk0_to_RAS_mm); simMeta=struct('D',G(1:3,1:3),'origin',G(1:3,4));
                clear M;
                if ~any(simSkull(:)), simSkull=[]; end
            end
            if ~any(storedSkull(:)), error('skull_mask 中没有颅骨体素。'); end
            if ~any(lab(:)), error('thalamus_mask 为空。'); end
            [i,j,k]=ind2sub(size(lab),find(lab)); nThal=numel(i);
            center=lm.D*([mean(i);mean(j);mean(k)]-1)+lm.origin;
            lo=[min(i) min(j) min(k)]; hi=[max(i) max(j) max(k)];
            sub=lm; sub.origin=lm.origin+lm.D*(lo(:)-1);
            thalFV=maskSurface(lab(lo(1):hi(1),lo(2):hi(2),lo(3):hi(3)),sub,1);
            clear lab i j k;
            % 换病例时回到默认来源，避免把上一例测试的 HU 当成本例结果。
            viewHU=NaN; set(huEdit,'String','');
            viewMode=1; if isempty(simSkull), viewMode=2; end
            set(sourceBox,'Value',viewMode);
            loaded=true; drawScene(true);
            set(markButtons,'Enable','on');
        catch ME
            loaded=false; ct=[]; storedSkull=[]; simSkull=[];
            T.Status(idx)="读取失败"; T.Notes(idx)=string(ME.message); T.ReviewedAt(idx)=stamp();
            set(notesEdit,'String',ME.message); saveRecords();
            showStatus(['本例失败，已记录。可以继续下一例：' ME.message]);
            text(ax3,.05,.5,ME.message,'Units','normalized','Interpreter','none','Color','r');
        end
        updateHeader();
    end
    function drawScene(resetView)
        % 只重画颅骨表面；丘脑表面在读取时已算好。resetView=false 时保留当前旋转/缩放。
        if ~resetView, [az,el]=view(ax3); lims={xlim(ax3),ylim(ax3),zlim(ax3)}; end
        switch viewMode
            case 1, skull=simSkull; g=simMeta;
                source=sprintf('仿真颅骨（介质 %g HU）',T.SimulationHU(idx));
            case 2, skull=storedSkull; g=meta;
                source=sprintf('标注颅骨（保存时 %g HU）',T.StoredHU(idx));
            otherwise, skull=ct>=viewHU; g=meta;
                source=sprintf('ct_hu >= %g HU（仅阈值）',viewHU);
        end
        step=get(stepBox,'Value');
        cla(ax3,'reset');
        skullPatch=patch(ax3,maskSurface(skull,g,step),'FaceColor',[.89 .83 .71], ...
            'EdgeColor','none','FaceLighting','gouraud', ...
            'FaceAlpha',get(alphaSlider,'Value'),'DisplayName','颅骨');
        hold(ax3,'on');
        patch(ax3,thalFV,'FaceColor',[.95 .17 .12],'EdgeColor','none','FaceLighting','gouraud', ...
            'DisplayName','左丘脑');
        plot3(ax3,center(1),center(2),center(3),'ko','MarkerFaceColor','y', ...
            'MarkerSize',8,'DisplayName','丘脑质心');
        axis(ax3,'equal'); grid(ax3,'on');
        if resetView, axis(ax3,'tight'); view(ax3,-90,0);
        else, view(ax3,az,el); xlim(ax3,lims{1}); ylim(ax3,lims{2}); zlim(ax3,lims{3});
        end
        xlabel(ax3,'R (+) / L (-), mm'); ylabel(ax3,'A (+) / P (-), mm');
        zlabel(ax3,'S (+) / I (-), mm');
        title(ax3,sprintf('编号 %g | %s',T.CaseID(idx),source),'Interpreter','none');
        legend(ax3,'Location','northeastoutside');
        camlight(ax3,'headlight'); material(ax3,'dull');
        ax3.Interactions=[rotateInteraction zoomInteraction];
        simText='仿真HU：未找到介质文件';
        if isfinite(T.SimulationHU(idx)), simText=sprintf('仿真HU：%g',T.SimulationHU(idx)); end
        showStatus(sprintf(['颅骨：%s，%d 体素（3D 步长 %d）。%s。丘脑体素 %d，' ...
            '质心 [%.1f %.1f %.1f] mm。拖动旋转，滚轮缩放。'],source,nnz(skull),step, ...
            simText,nThal,center));
    end
    function redraw()
        if busy || ~loaded, return; end
        busy=true; guard=onCleanup(@releaseBusy); %#ok<NASGU>
        set(fig,'Pointer','watch'); drawnow;
        try
            drawScene(false);
        catch ME
            errordlg(ME.message);
        end
        set(fig,'Pointer','arrow');
    end
    function sourceChanged(~,~)
        if busy || ~loaded, set(sourceBox,'Value',viewMode); return; end
        v=get(sourceBox,'Value');
        if v==1 && isempty(simSkull)
            errordlg('本例没有找到 model_heatmap_Aubry_only 中的介质文件。');
            set(sourceBox,'Value',viewMode); return;
        end
        if v==3
            % 先用仿真 HU（没有则用标注 HU）作起点，再在 HU 框里改。
            start=T.SimulationHU(idx); if ~isfinite(start), start=T.StoredHU(idx); end
            if ~isfinite(start), start=200; end
            set(huEdit,'String',sprintf('%g',start)); huChanged(); return;
        end
        viewMode=v; viewHU=NaN; set(huEdit,'String',''); redraw();
    end
    function huChanged(~,~)
        if busy || ~loaded, return; end
        s=strtrim(get(huEdit,'String'));
        if isempty(s), set(sourceBox,'Value',1+isempty(simSkull)); sourceChanged(); return; end
        v=str2double(s);
        if ~isfinite(v), errordlg('HU 请输入数字，例如 200；留空则回到默认颅骨。'); return; end
        if ~any(ct(:)>=v), errordlg('这个 HU 下没有颅骨体素，请降低 HU。'); return; end
        viewHU=v; viewMode=3; set(sourceBox,'Value',3); redraw();
    end
    function useSimulationHU(~,~)
        if ~loaded, return; end
        if ~isfinite(T.SimulationHU(idx))
            errordlg('本例没有找到 model_heatmap_Aubry_only 中的介质文件（threshold_HU）。'); return;
        end
        set(huEdit,'String',sprintf('%g',T.SimulationHU(idx))); huChanged();
    end
    function alphaChanged(~,~)
        if isgraphics(skullPatch), set(skullPatch,'FaceAlpha',get(alphaSlider,'Value')); end
    end
    function updatePicker()
        labels=compose('%g | %s | %s',T.CaseID,T.Status,T.RelativePath);
        set(picker,'String',cellstr(labels),'Value',idx);
    end
    function updateHeader()
        set(info,'String',sprintf(['%d/%d | 编号 %g | 本例：%s | 可以 %d；待定 %d；' ...
            '不好 %d；头骨完整-丘脑有问题 %d；头骨畸形-丘脑有问题 %d；读取失败 %d；未检查 %d'], ...
            idx,height(T),T.CaseID(idx),T.Status(idx),sum(T.Status==statuses(1)), ...
            sum(T.Status==statuses(2)),sum(T.Status==statuses(3)),sum(T.Status==statuses(4)), ...
            sum(T.Status==statuses(5)),sum(T.Status=="读取失败"),sum(T.Status=="未检查")));
        updatePicker();
    end
    function captureNotes()
        T.Notes(idx)=string(get(notesEdit,'String'));
    end
    function notesChanged(~,~)
        if busy, return; end
        captureNotes(); saveRecords(); updateHeader();
    end
    function markCase(s)
        if busy || ~loaded, return; end
        T.Status(idx)=s; T.ReviewSource(idx)=sources(viewMode); T.ReviewHU(idx)=NaN;
        if viewMode==3, T.ReviewHU(idx)=viewHU; end
        captureNotes(); T.ReviewedAt(idx)=stamp();
        saveRecords(); updateHeader();
        if get(autoBox,'Value') && idx<height(T), idx=idx+1; loadCurrent();
        else, showStatus('本例标记已保存。可选择其他病例，或关闭窗口结束。');
        end
    end
    function navigate(delta)
        if busy, return; end
        captureNotes(); saveRecords(); idx=max(1,min(height(T),idx+delta)); loadCurrent();
    end
    function pickCase(~,~)
        if busy, set(picker,'Value',idx); return; end
        dest=get(picker,'Value'); captureNotes(); saveRecords(); idx=dest; loadCurrent();
    end
    function nextUnreviewed(~,~)
        if busy, return; end
        dest=find(T.Status=="未检查" & (1:height(T))'>idx,1);
        if isempty(dest), dest=find(T.Status=="未检查",1); end
        if isempty(dest), showStatus('没有未检查病例。'); return; end
        captureNotes(); saveRecords(); idx=dest; loadCurrent();
    end
    function jumpID(~,~)
        if busy, return; end
        answer=inputdlg('输入文件编号（不需要连续）：','定位编号',1);
        if isempty(answer), return; end
        matches=find(T.CaseID==str2double(answer{1}));
        if isempty(matches), errordlg('当前清单中没有这个编号。'); return; end
        if numel(matches)>1
            [v,ok2]=listdlg('ListString',cellstr(T.RelativePath(matches)), ...
                'SelectionMode','single','PromptString','同编号有多个文件，请选路径');
            if ~ok2, return; end
            matches=matches(v);
        end
        captureNotes(); saveRecords(); idx=matches(1); loadCurrent();
    end
    function manualSave(~,~)
        if busy, return; end
        captureNotes(); saveRecords(); updateHeader(); showStatus(['已保存：' csvFile]);
    end
    function closeApp(~,~)
        if busy, return; end
        try
            captureNotes(); saveRecords();
        catch ME
            errordlg(['保存失败，窗口保留，请解决写入权限/文件占用后重试：' ME.message]); return;
        end
        fprintf('\n检查结果：%s\n',csvFile);
        for s=statuses(2:end)
            fprintf('%s：%s\n',s,idText(T.CaseID(T.Status==s)));
        end
        delete(fig);
    end
    function keyPress(~,ev)
        obj=get(fig,'CurrentObject');
        if ~isempty(obj) && isgraphics(obj,'uicontrol') && ...
                any(strcmp(get(obj,'Style'),{'edit','popupmenu'})), return; end
        switch ev.Key
            case {'1','numpad1'}, markCase(statuses(1));
            case {'2','numpad2'}, markCase(statuses(2));
            case {'3','numpad3'}, markCase(statuses(3));
            case {'4','numpad4'}, markCase(statuses(4));
            case {'5','numpad5'}, markCase(statuses(5));
            case 'rightarrow', navigate(1);
            case 'leftarrow', navigate(-1);
            case 'u', nextUnreviewed([],[]);
            case 's', manualSave([],[]);
        end
    end
    function showStatus(s)
        set(statusText,'String',s);
    end
    function saveRecords()
        Tall(selRows,:)=T; records=Tall; savedAt=stamp(); %#ok<NASGU>
        tmp=[tempname(outDir) '.mat'];
        save(tmp,'records','savedAt','rootDir');
        if isfile(stateFile), copyfile(stateFile,[stateFile '.bak'],'f'); end
        [ok3,msg]=movefile(tmp,stateFile,'f'); if ~ok3, error('%s',msg); end
        tmp=[tempname(outDir) '.csv'];
        writetable(Tall(:,{'CaseID','RelativePath','Status','StoredHU','SimulationHU','ReviewSource','ReviewHU','Notes','ReviewedAt'}), ...
            tmp,'Encoding','UTF-8');
        [ok3,msg]=movefile(tmp,csvFile,'f');
        if ~ok3, error('CSV写入失败（请关闭Excel占用）：%s',msg); end
    end
end

function s=stamp()
s=string(datetime('now','Format','yyyy-MM-dd HH:mm:ss'));
end
function s=idText(v)
if isempty(v), s='无'; else, s=char(strjoin(compose('%g',v(:)'),', ')); end
end

function fv=maskSurface(mask,meta,step)
% block max pooling：保留降采样块内的薄骨；只影响3D预览。
n=size(mask); n(end+1:3)=1; ns=ceil(n/step); small=false(ns);
for di=1:step
    for dj=1:step
        for dk=1:step
            block=mask(di:step:end,dj:step:end,dk:step:end);
            bs=size(block); bs(end+1:3)=1;
            small(1:bs(1),1:bs(2),1:bs(3))=small(1:bs(1),1:bs(2),1:bs(3)) | block;
        end
    end
end
padded=false(size(small)+2); padded(2:end-1,2:end-1,2:end-1)=small;
fv=isosurface(single(padded),.5);
% isosurface: x对应数组第2维、y对应第1维；NRRD: 第1轴存储最快。
ijk=(fv.vertices(:,[2 1 3])-2)*step+(step-1)/2;
% pooling尾块中心限制在原体素边界，避免向外扩大物理边界。
ijk=max(-.5,min(ijk,n-.5));
fv.vertices=(meta.D*ijk'+meta.origin)';
end


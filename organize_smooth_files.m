function S = organize_smooth_files(rootDir,doIt)
% ORGANIZE_SMOOTH_FILES 把 smooth（脱敏）版改成正式文件名，并统计每例缺什么。
% MATLAB R2022b。
% 用法:
%   S = organize_smooth_files('E:\zx\颅骨筛选\颅骨筛选 1\丘脑位置');        % 预览+统计
%   S = organize_smooth_files('E:\zx\颅骨筛选\颅骨筛选 1\丘脑位置',true);   % 执行改名
%
% 每个病例文件夹 <编号>\ 里，有 <编号>_CT_smooth.mat 和 <编号>_CT_smooth.nrrd 时：
%   <编号>_CT.mat          -> <编号>_CT_original.mat
%   <编号>_CT.nrrd         -> <编号>_CT_original.nrrd
%   <编号>_CT_smooth.mat   -> <编号>_CT.mat
%   <编号>_CT_smooth.nrrd  -> <编号>_CT.nrrd
%   <编号>_CT_smooth.png   -> <编号>_CT.png（已有同名文件时不动）
% 只改名，不删除任何文件。smooth 只有 MAT 或只有 NRRD 的病例不动，列入统计。
% 介质 MAT 里记着"由哪个标注 MAT 生成"（source_input_mat），改名后它会指向
% 不存在的文件，仿真会跳过这一例；所以执行时一并改成新文件名（文件修改时间保持不变）。
% 复核进度 _skull_review\review_mat_progress.mat 里的文件名也一并改成 _CT.mat，
% 改之前先另存一份 review_mat_progress_改名前_<时间>.mat。
% 统计表：总目录下 _文件检查_<时间>.csv；执行时另有 _改名记录_<时间>.csv（可据此改回）。
% 两个 CSV 带 UTF-8 标记，Excel 直接打开不乱码。

if nargin<2 || isempty(doIt),doIt=false;end
rootDir=char(rootDir);
assert(isfolder(rootDir),'文件夹不存在：%s',rootDir);
d=dir(rootDir);d=d([d.isdir]);names={d.name};
names=names(~isnan(str2double(names)));
[~,order]=sort(str2double(names));names=names(order);n=numel(names);
assert(n>0,'没有找到编号文件夹：%s',rootDir);
stamp=char(datetime('now','Format','yyyyMMdd_HHmmss'));
if doIt
    fprintf('执行模式：会改名文件。共 %d 个病例文件夹。\n',n);
else
    fprintf('预览模式：只统计，不改任何文件。共 %d 个病例文件夹。\n',n);
end

ID=str2double(names(:));FileState=strings(n,1);
MediumCount=zeros(n,1);MediumSource=strings(n,1);MediumHU=nan(n,1);
MediumLinkTo=strings(n,1);KwaveRuns=zeros(n,1);KwaveState=strings(n,1);
Message=strings(n,1);
LogType=strings(0,1);From=strings(0,1);To=strings(0,1);
moves={'_CT.mat','_CT_original.mat';'_CT.nrrd','_CT_original.nrrd'; ...
    '_CT_smooth.mat','_CT.mat';'_CT_smooth.nrrd','_CT.nrrd';'_CT_smooth.png','_CT.png'};

for k=1:n
    c=names{k};caseDir=fullfile(rootDir,c);
    f=@(s)fullfile(caseDir,[c s]);
    % ---- 1. smooth 文件状态 ----
    hasSm=isfile(f('_CT_smooth.mat'));hasSn=isfile(f('_CT_smooth.nrrd'));
    hasBm=isfile(f('_CT_original.mat'));hasBn=isfile(f('_CT_original.nrrd'));
    if hasSm && hasSn && ~hasBm && ~hasBn
        FileState(k)="待改名";
    elseif ~hasSm && ~hasSn && hasBm
        FileState(k)="已改名";
    elseif ~hasSm && ~hasSn
        FileState(k)="没有smooth";
    elseif hasBm || hasBn
        FileState(k)="冲突：smooth和_CT_original同时存在";
    elseif hasSm
        FileState(k)="smooth不全：缺NRRD";
    else
        FileState(k)="smooth不全：缺MAT";
    end

    % ---- 2. 介质（分割）和仿真，改名前统计 ----
    aubry=fullfile(caseDir,'model_heatmap_Aubry_only');
    media=dir(fullfile(aubry,'*_aubry_simulation_medium.mat'));
    MediumCount(k)=numel(media);
    mediumFile='';oldSource='';
    if numel(media)==1
        mediumFile=fullfile(aubry,media.name);
        try
            M=load(mediumFile,'source_input_mat','threshold_HU');
            MediumHU(k)=double(M.threshold_HU);
            oldSource=char(M.source_input_mat);
            [~,b]=fileparts(strrep(strrep(oldSource,'\',filesep),'/',filesep));
            if endsWith(b,'_CT_smooth')
                MediumSource(k)="smooth";
            elseif endsWith(b,'_CT_original')
                MediumSource(k)="原始CT";
            elseif FileState(k)=="已改名"
                MediumSource(k)="smooth";
            else
                MediumSource(k)="原始CT";
            end
        catch ME
            Message(k)="读介质失败："+string(ME.message);
        end
        runs=dir(fullfile(aubry,'kwave_results','**','results.mat'));
        KwaveRuns(k)=numel(runs);
        if isempty(runs)
            KwaveState(k)="没有仿真";
        elseif max([runs.datenum])<media.datenum
            KwaveState(k)="仿真比介质旧";
        else
            KwaveState(k)="有";
        end
    elseif isempty(media)
        KwaveState(k)="没有介质";
    else
        KwaveState(k)="介质有多个";
    end

    % ---- 3. 改名 ----
    if doIt && FileState(k)=="待改名"
        try
            srcs=cellfun(f,moves(:,1),'UniformOutput',false);
            dsts=cellfun(f,moves(:,2),'UniformOutput',false);
            active=cellfun(@isfile,srcs);
            % png 的目标已存在时只跳过 png；其他目标被占用则整例不动。
            pngBlocked=active(5) && isfile(dsts{5});
            active(5)=active(5) && ~pngBlocked;
            blocked=active & cellfun(@isfile,dsts) & ~ismember(dsts,srcs(active));
            assert(~any(blocked),'目标文件已存在：%s',strjoin(dsts(blocked),'；'));
            for q=find(active)'
                [ok,msg]=movefile(srcs{q},dsts{q});
                assert(ok,'改名失败 %s：%s',srcs{q},msg);
                LogType(end+1,1)="改名";From(end+1,1)=srcs{q};To(end+1,1)=dsts{q}; %#ok<AGROW>
            end
            FileState(k)="已改名（本次）";
        catch ME
            FileState(k)="改名出错";
            Message(k)=string(ME.message);
            fprintf(2,'第 %s 例改名出错：%s\n',c,ME.message);
        end
    end

    % ---- 4. 介质里的来源路径指向新文件名 ----
    if MediumSource(k)~=""
        renamed=startsWith(FileState(k),"已改名") || FileState(k)=="待改名";
        if MediumSource(k)=="smooth"
            if renamed,target=f('_CT.mat');else,target=f('_CT_smooth.mat');end
        else
            if renamed,target=f('_CT_original.mat');else,target=f('_CT.mat');end
        end
        [~,tb,te]=fileparts(target);MediumLinkTo(k)=string([tb te]);
        if doIt && FileState(k)~="改名出错" && isfile(target) && ~strcmpi(oldSource,target)
            try
                jf=java.io.File(mediumFile);t=jf.lastModified();
                m=matfile(mediumFile,'Writable',true);
                m.source_input_mat=char(target);clear m
                jf.setLastModified(t);
                LogType(end+1,1)="介质来源";From(end+1,1)=string(oldSource); %#ok<AGROW>
                To(end+1,1)=string(target); %#ok<AGROW>
            catch ME
                Message(k)=Message(k)+" 更新介质来源失败："+string(ME.message);
                fprintf(2,'第 %s 例更新介质来源失败：%s\n',c,ME.message);
            end
        end
    end
end

% ---- 5. 复核进度里的文件名 ----
if doIt
    pf=fullfile(rootDir,'_skull_review','review_mat_progress.mat');
    if isfile(pf)
        try
            P=load(pf);R=P.records;
            oldRel=string(R.RelativePath);
            newRel=regexprep(oldRel,'(^|[\\/])(\d+)_CT_smooth\.mat$','$1$2_CT.mat');
            change=newRel~=oldRel & isfile(fullfile(rootDir,newRel)) ...
                & ~isfile(fullfile(rootDir,oldRel));
            if any(change)
                copyfile(pf,fullfile(rootDir,'_skull_review', ...
                    ['review_mat_progress_改名前_' stamp '.mat']));
                for v={'RelativePath','FileName','FullPath'}
                    if ismember(v{1},R.Properties.VariableNames)
                        x=string(R.(v{1}));
                        x(change)=regexprep(x(change),'_CT_smooth\.mat$','_CT.mat');
                        R.(v{1})=x;
                    end
                end
                P.records=R;save(pf,'-struct','P');
                fprintf('复核进度：%d 条记录的文件名已改为 _CT.mat。\n',nnz(change));
            end
        catch ME
            fprintf(2,'更新复核进度失败：%s\n',ME.message);
        end
    end
end

% ---- 6. 统计 ----
S=table(ID,FileState,MediumCount,MediumSource,MediumHU,MediumLinkTo, ...
    KwaveRuns,KwaveState,Message);
fprintf('\n========== 统计（共 %d 例）==========\n',n);
showIDs('待改名（预览）',ID(FileState=="待改名"));
showIDs('本次已改名',ID(FileState=="已改名（本次）"));
showIDs('以前已改名',ID(FileState=="已改名"));
showIDs('没有 smooth',ID(FileState=="没有smooth"));
showIDs('smooth 不全',ID(startsWith(FileState,"smooth不全")));
showIDs('冲突（smooth 和 _CT_original 同时存在）',ID(startsWith(FileState,"冲突")));
showIDs('改名出错',ID(FileState=="改名出错"));
showIDs('没有介质（未分割）',ID(MediumCount==0));
showIDs('介质有多个',ID(MediumCount>1));
showIDs('介质来自原始 CT（未脱敏）',ID(MediumSource=="原始CT"));
showIDs('没有仿真',ID(KwaveState=="没有仿真"));
showIDs('仿真比介质旧（要重跑仿真）',ID(KwaveState=="仿真比介质旧"));
showIDs('其他错误',ID(Message~="" & FileState~="改名出错"));

statFile=fullfile(rootDir,['_文件检查_' stamp '.csv']);
writeCsvBom(S,statFile);
fprintf('\n统计表：%s\n',statFile);
if doIt && ~isempty(From)
    logFile=fullfile(rootDir,['_改名记录_' stamp '.csv']);
    writeCsvBom(table(LogType,From,To),logFile);
    fprintf('改名记录：%s\n',logFile);
elseif ~doIt
    fprintf('这只是预览。确认后运行 organize_smooth_files(root,true) 执行改名。\n');
end
end

function showIDs(label,ids)
if isempty(ids)
    fprintf('%-28s 0 例\n',label);
else
    fprintf('%-28s %d 例：%s\n',label,numel(ids),strjoin(string(ids(:)'),' '));
end
end

function writeCsvBom(T,file)
tmp=[tempname '.csv'];
writetable(T,tmp,'Encoding','UTF-8');
fid=fopen(tmp,'r');b=fread(fid,Inf,'*uint8');fclose(fid);delete(tmp);
fid=fopen(file,'w');assert(fid>=0,'无法写入：%s',file);
fwrite(fid,[uint8([239;187;191]);b],'uint8');fclose(fid);
end

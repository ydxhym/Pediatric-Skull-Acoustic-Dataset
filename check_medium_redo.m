function R = check_medium_redo(rootDir,extraLogDirs)
% CHECK_MEDIUM_REDO 检查"沿用原 HU 重做介质"是否都成功，并查以前手动定 HU 时跳过的病例。
% MATLAB R2022b。只读，最后只多写一个统计表。
% 用法:
%   R = check_medium_redo('E:\zx\颅骨筛选\颅骨筛选 1\丘脑位置');
%   % 以前的日志还在老目录时，一起读：
%   R = check_medium_redo('E:\zx\颅骨筛选\颅骨筛选 1\丘脑位置', ...
%                         {'E:\zx\颅骨筛选\颅骨筛选\丘脑位置'});
% 读取：
%   batch_aubry_log_*.csv     —— batch_compare_aubry_coronal 每次运行的日志
%   _文件检查_*.csv（最早一份）—— organize_smooth_files 记下的重做前骨阈值
%   各例 model_heatmap_Aubry_only 里的介质和仿真结果
% 输出：命令行分类列出编号；总目录下 _介质检查_<时间>.csv（Excel 可直接打开）。

if nargin<2,extraLogDirs={};end
rootDir=char(rootDir);
assert(isfolder(rootDir),'文件夹不存在：%s',rootDir);
logDirs=[{rootDir} cellstr(extraLogDirs)];

% ---------- 1. 读所有介质日志 ----------
L=table();
for q=1:numel(logDirs)
    files=dir(fullfile(logDirs{q},'batch_aubry_log_*.csv'));
    for j=1:numel(files)
        try
            t=readtable(fullfile(files(j).folder,files(j).name), ...
                'TextType','string','Encoding','UTF-8','Delimiter',',');
        catch ME
            fprintf(2,'读不了日志 %s：%s\n',files(j).name,ME.message);continue;
        end
        if ~ismember('CaseID',t.Properties.VariableNames) || height(t)==0,continue;end
        id=t.CaseID;if ~isnumeric(id),id=str2double(string(id));end
        u=table(double(id),'VariableNames',{'CaseID'});
        u.Status=getText(t,'Status');u.Mode=getText(t,'Mode');
        u.Message=getText(t,'Message');
        if ismember('ThresholdHU',t.Properties.VariableNames)
            u.ThresholdHU=double(t.ThresholdHU);
        else
            u.ThresholdHU=nan(height(t),1);
        end
        stamp=regexp(files(j).name,'batch_aubry_log_(.*)\.csv','tokens','once');
        u.LogStamp=repmat(string(stamp{1}),height(t),1);
        u.LogFile=repmat(string(fullfile(files(j).folder,files(j).name)),height(t),1);
        L=[L;u]; %#ok<AGROW>
    end
end
assert(~isempty(L),'没有找到 batch_aubry_log_*.csv。');
L=L(L.Status~="NotProcessed" & L.Status~="",:);   % 批量中途停下时未轮到的行
L=sortrows(L,{'LogStamp','CaseID'});
stamps=unique(L.LogStamp);
fprintf('共读到 %d 份介质日志（%s 到 %s）。\n',numel(stamps),stamps(1),stamps(end));

% ---------- 2. 最近一次运行（应为沿用 HU 重做） ----------
last=L(L.LogStamp==stamps(end),:);
fprintf('\n===== 最近一次运行：%s，共 %d 例 =====\n',stamps(end),height(last));
disp(groupcounts(last,{'Status','Mode'}));
showIDs('成功保存',last.CaseID(last.Status=="Saved"));
showIDs('没有成功（失败/跳过等）',last.CaseID(last.Status~="Saved"));
bad=last(last.Status~="Saved",:);
for j=1:height(bad)
    fprintf('    第 %g 例 %s：%s\n',bad.CaseID(j),bad.Status(j),bad.Message(j));
end
showIDs('没有沿用旧 HU（Mode 不是 ReuseHU）',last.CaseID(last.Status=="Saved" & last.Mode~="ReuseHU"));

% 和重做前记录的骨阈值对比
oldHU=nan(height(last),1);
checks=dir(fullfile(rootDir,'_文件检查_*.csv'));
if isempty(checks)
    fprintf('没有 _文件检查_*.csv，跳过新旧骨阈值对比。\n');
else
    [~,o]=sort({checks.name});first=checks(o(1));
    C=readtable(fullfile(first.folder,first.name),'TextType','string','Encoding','UTF-8');
    vn=C.Properties.VariableNames;   % 文件开头的 UTF-8 标记可能粘在第一列名前
    idCol=C.(vn{find(endsWith(vn,'ID'),1)});
    if ~isnumeric(idCol),idCol=str2double(string(idCol));end
    [found,loc]=ismember(last.CaseID,idCol);
    oldHU(found)=C.MediumHU(loc(found));
    diffHU=abs(last.ThresholdHU-oldHU);
    changed=last.Status=="Saved" & ~isnan(oldHU) & diffHU>0.01;
    fprintf('新旧骨阈值对比依据：%s\n',first.name);
    showIDs('骨阈值和重做前不一样',last.CaseID(changed));
    for j=find(changed)'
        fprintf('    第 %g 例：重做前 %.4g HU，现在 %.4g HU\n',last.CaseID(j),oldHU(j),last.ThresholdHU(j));
    end
end

% ---------- 3. 历史：以前跳过或失败的病例 ----------
fprintf('\n===== 历史日志 =====\n');
ids=unique(L.CaseID);
lastStatus=strings(numel(ids),1);everBad=false(numel(ids),1);
for j=1:numel(ids)
    r=L(L.CaseID==ids(j),:);
    lastStatus(j)=r.Status(end);
    everBad(j)=any(r.Status=="Skipped" | r.Status=="Failed");
end
showIDs('以前跳过/失败过，后来已保存',ids(everBad & ismember(lastStatus,["Saved","Existing"])));
showIDs('最后一次仍是跳过/失败',ids(~ismember(lastStatus,["Saved","Existing"])));

% ---------- 4. 每例当前状态 ----------
d=dir(rootDir);d=d([d.isdir]);names={d.name};
names=names(~isnan(str2double(names)));
[~,o]=sort(str2double(names));names=names(o);n=numel(names);
ID=str2double(names(:));HasAnnotation=false(n,1);MediumCount=zeros(n,1);
MediumSource=strings(n,1);MediumHU=nan(n,1);MediumTime=strings(n,1);
Simulation=strings(n,1);LastLogStatus=strings(n,1);
for k=1:n
    c=names{k};
    HasAnnotation(k)=isfile(fullfile(rootDir,c,[c '_CT.mat']));
    j=find(ids==ID(k),1);if ~isempty(j),LastLogStatus(k)=lastStatus(j);end
    aubry=fullfile(rootDir,c,'model_heatmap_Aubry_only');
    media=dir(fullfile(aubry,'*_aubry_simulation_medium.mat'));
    MediumCount(k)=numel(media);
    if numel(media)~=1,continue;end
    MediumTime(k)=string(datetime(media.datenum,'ConvertFrom','datenum','Format','yyyy-MM-dd HH:mm'));
    try
        M=load(fullfile(aubry,media.name),'source_input_mat','threshold_HU');
        MediumHU(k)=double(M.threshold_HU);
        [~,b]=fileparts(strrep(strrep(char(M.source_input_mat),'\',filesep),'/',filesep));
        if endsWith(b,'_CT_original')
            MediumSource(k)="原始CT";
        elseif endsWith(b,'_CT_smooth') || endsWith(b,'_CT')
            MediumSource(k)="smooth";
        else
            MediumSource(k)="其他："+string(b);
        end
    catch ME
        MediumSource(k)="读取失败："+string(ME.message);
    end
    runs=dir(fullfile(aubry,'kwave_results','**','results.mat'));
    if isempty(runs)
        Simulation(k)="没有仿真";
    elseif max([runs.datenum])<media.datenum
        Simulation(k)="仿真比介质旧";
    else
        Simulation(k)="有";
    end
end
R=table(ID,HasAnnotation,LastLogStatus,MediumCount,MediumSource,MediumHU, ...
    MediumTime,Simulation);
fprintf('\n===== 当前状态（%d 个病例文件夹）=====\n',n);
showIDs('没有标注 MAT',ID(~HasAnnotation));
showIDs('有标注但没有介质',ID(HasAnnotation & MediumCount==0));
showIDs('介质有多个',ID(MediumCount>1));
showIDs('介质仍来自原始 CT',ID(MediumSource=="原始CT"));
showIDs('介质读取异常',ID(startsWith(MediumSource,["读取失败","其他"])));
showIDs('没有仿真',ID(Simulation=="没有仿真"));
showIDs('仿真比介质旧（要重跑）',ID(Simulation=="仿真比介质旧"));

out=fullfile(rootDir,['_介质检查_' char(datetime('now','Format','yyyyMMdd_HHmmss')) '.csv']);
writeCsvBom(R,out);
fprintf('\n每例明细：%s\n',out);
end

function x=getText(t,name)
if ismember(name,t.Properties.VariableNames)
    x=string(t.(name));x(ismissing(x))="";
else
    x=strings(height(t),1);
end
end

function showIDs(label,ids)
ids=ids(:)';
if isempty(ids)
    fprintf('%-30s 0 例\n',label);
else
    fprintf('%-30s %d 例：%s\n',label,numel(ids),strjoin(string(ids),' '));
end
end

function writeCsvBom(T,file)
tmp=[tempname '.csv'];
writetable(T,tmp,'Encoding','UTF-8');
fid=fopen(tmp,'r');b=fread(fid,Inf,'*uint8');fclose(fid);delete(tmp);
fid=fopen(file,'w');assert(fid>=0,'无法写入：%s',file);
fwrite(fid,[uint8([239;187;191]);b],'uint8');fclose(fid);
end

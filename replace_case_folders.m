function T = replace_case_folders(rootDir,newDir,doIt)
% REPLACE_CASE_FOLDERS 用重新摆好丘脑的新文件夹，替换总目录里的旧病例文件夹。
% 【历史内部脚本说明】本脚本用于数据集发布前的内部数字编号目录整理，内置的
% REANNOTATE（20 例）为原项目历史待重标清单（其中 10 例重标后纳入最终 209 例
% 队列并标注为 Manual annotation，其余 10 例未纳入最终发布集）。外部复用时请
% 按实际待替换病例修改 REANNOTATE 核对名单。
% MATLAB R2022b。
% 用法:
%   T = replace_case_folders(root,newDir);        % 预览：只检查，不改任何文件
%   T = replace_case_folders(root,newDir,true);   % 执行
% newDir 里每个编号文件夹 = 一例（如 newDir\64\）。对每一例：
%   1. 检查新文件夹：要有 CT（<编号>_CT_original.nrrd 优先，否则 <编号>_CT.nrrd），
%      且名字含 thalamus/丘脑、不含 right/右 的 NRRD 正好 1 个；
%   2. 只把 CT 和丘脑 NRRD 复制到 root\<编号>__new\，CT 统一命名为 <编号>_CT.nrrd；
%      旧的标注 MAT、smooth、分割、仿真结果都不复制，后面全部重新生成；
%   3. 彻底删除旧文件夹 root\<编号>\（不进回收站），再把 <编号>__new 改名为 <编号>。
% 新文件夹检查不通过的病例，旧文件夹不动。newDir 里的文件只复制，不改不删。

if nargin<3 || isempty(doIt),doIt=false;end
rootDir=char(rootDir);newDir=char(newDir);
assert(isfolder(rootDir),'总目录不存在：%s',rootDir);
assert(isfolder(newDir),'新文件夹不存在：%s',newDir);
assert(~strcmpi(rootDir,newDir),'新文件夹不能就是总目录。');
REANNOTATE=[64 65 66 67 83 87 88 90 94 96 97 101 105 107 121 123 167 50 204 248];

d=dir(newDir);d=d([d.isdir]);names={d.name};
names=names(~isnan(str2double(names)));
[~,o]=sort(str2double(names));names=names(o);n=numel(names);
assert(n>0,'新文件夹里没有编号文件夹：%s',newDir);

ID=str2double(names(:));CTUsed=strings(n,1);Thalamus=strings(n,1);
OldFolder=strings(n,1);Status=strings(n,1);
for k=1:n
    c=names{k};src=fullfile(newDir,c);dst=fullfile(rootDir,c);
    if isfolder(dst),OldFolder(k)="有";else,OldFolder(k)="没有";end
    % ---- 检查新文件夹 ----
    ct='';
    for cand={[c '_CT_original.nrrd'],[c '_CT.nrrd']}
        if isfile(fullfile(src,cand{1})),ct=cand{1};break;end
    end
    nr=dir(fullfile(src,'*.nrrd'));nr={nr.name};low=lower(nr);
    thal=nr((contains(low,'thalamus') | contains(nr,'丘脑')) & ...
        ~contains(low,'right') & ~contains(nr,'右'));
    CTUsed(k)=string(ct);Thalamus(k)=strjoin(string(thal),'；');
    if isempty(ct)
        Status(k)="不处理：没有 "+c+"_CT.nrrd 或 "+c+"_CT_original.nrrd";continue;
    elseif numel(thal)~=1
        Status(k)=sprintf("不处理：丘脑 NRRD 有 %d 个，应为 1 个",numel(thal));continue;
    end
    if ~doIt,Status(k)="可以替换";continue;end
    % ---- 执行 ----
    tmp=fullfile(rootDir,[c '__new']);
    try
        assert(~isfolder(tmp),'%s 已存在（上次没做完？），请先看一下再删掉它。',tmp);
        mkdir(tmp);
        [ok,msg]=copyfile(fullfile(src,ct),fullfile(tmp,[c '_CT.nrrd']));assert(ok,'复制 CT 失败：%s',msg);
        [ok,msg]=copyfile(fullfile(src,thal{1}),fullfile(tmp,thal{1}));assert(ok,'复制丘脑失败：%s',msg);
        if isfolder(dst)
            [ok,msg]=rmdir(dst,'s');
            assert(ok,'删除旧文件夹失败（可能有文件被打开）：%s。新文件已在 %s',msg,tmp);
        end
        [ok,msg]=movefile(tmp,dst);assert(ok,'改名失败：%s。新文件在 %s',msg,tmp);
        Status(k)="已替换";
    catch ME
        Status(k)="出错："+string(ME.message);
        fprintf(2,'第 %s 例出错：%s\n',c,ME.message);
    end
end

T=table(ID,CTUsed,Thalamus,OldFolder,Status);
disp(T);
ok=startsWith(Status,["可以替换","已替换"]);
fprintf('共 %d 例，可以替换/已替换 %d 例，有问题 %d 例。\n',n,nnz(ok),nnz(~ok));
miss=setdiff(REANNOTATE,ID);
if ~isempty(miss)
    fprintf('要重标丘脑、但新文件夹里没有的：%s（旧文件夹没动）\n',strjoin(string(miss),' '));
end
extra=setdiff(ID,REANNOTATE);
if ~isempty(extra)
    fprintf('新文件夹里有、但不在重标名单里的：%s（请确认是不是放错了）\n',strjoin(string(extra'),' '));
end
if ~doIt
    fprintf('这只是预览。确认无误后第三个参数用 true 执行（旧文件夹会被彻底删除）。\n');
else
    fprintf('替换好的编号：%s\n',strjoin(string(ID(Status=="已替换")'),' '));
end
end

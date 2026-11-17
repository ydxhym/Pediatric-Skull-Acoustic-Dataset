function T = smooth_cases(rootDir,caseIDs,workDir)
% SMOOTH_CASES 给已标注的几例做 smooth 脱敏，结果放回病例文件夹。
% MATLAB R2022b + Image Processing Toolbox。需要 deface_compare_batch.m、
% deface_annotation_mat.m 在同一文件夹。
% 用法:
%   T = smooth_cases(root,[64 66 67]);
% 每例需要 root\<编号>\<编号>_CT.nrrd 和 <编号>_CT.mat（先标注，脱敏要用到入射点和靶点）。
% 输出到病例文件夹：<编号>_CT_smooth.nrrd、<编号>_CT_smooth.png、<编号>_CT_smooth.mat。
% 之后运行 organize_smooth_files(root,true) 改成正式文件名
% （原来的 _CT.* 变成 _CT_original.*，smooth 版变成 _CT.*）。
% workDir：中间结果放的地方，默认是总目录旁边的 deface_丘脑重标 文件夹，跑完可以删。

rootDir=char(rootDir);
assert(isfolder(rootDir),'总目录不存在：%s',rootDir);
if nargin<3 || isempty(workDir),workDir=fullfile(fileparts(rootDir),'deface_丘脑重标');end
ids=cellstr(string(caseIDs(:)'));n=numel(ids);

% 先检查，不合格的不送去脱敏
ok=true(1,n);Status=strings(n,1);
for k=1:n
    c=ids{k};f=@(s)fullfile(rootDir,c,[c s]);
    if ~isfile(f('_CT.nrrd')) || ~isfile(f('_CT.mat'))
        ok(k)=false;Status(k)="缺 _CT.nrrd 或 _CT.mat（先标注）";
    elseif isfile(f('_CT_original.mat')) || isfile(f('_CT_original.nrrd'))
        ok(k)=false;Status(k)="已有 _CT_original，像是已经脱敏改过名了";
    end
end
if any(ok)
    deface_compare_batch(rootDir,struct('methods',{{'smooth'}},'ids',{ids(ok)}, ...
        'outDir',workDir,'overwrite',true));
end

for k=find(ok)
    c=ids{k};caseDir=fullfile(rootDir,c);
    try
        nr=fullfile(workDir,c,[c '_CT_smooth.nrrd']);
        assert(isfile(nr),'脱敏没有生成 %s，见 %s 里的日志',[c '_CT_smooth.nrrd'],workDir);
        [s,msg]=copyfile(nr,fullfile(caseDir,[c '_CT_smooth.nrrd']));assert(s,msg);
        png=fullfile(workDir,c,[c '_CT_smooth.png']);
        if isfile(png),copyfile(png,fullfile(caseDir,[c '_CT_smooth.png']));end
        deface_annotation_mat(fullfile(caseDir,[c '_CT.mat']), ...
            fullfile(caseDir,[c '_CT_smooth.nrrd']),false,fullfile(caseDir,[c '_CT_smooth.mat']));
        Status(k)="完成";
    catch ME
        Status(k)="出错："+string(ME.message);
        fprintf(2,'第 %s 例出错：%s\n',c,ME.message);
    end
end
ID=str2double(ids(:));
T=table(ID,Status);
disp(T);
fprintf('完成 %d 例，没完成 %d 例。\n',nnz(Status=="完成"),nnz(Status~="完成"));
end

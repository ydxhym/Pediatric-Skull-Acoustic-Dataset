function T = follow_smooth_mat(rootDir,outDir,opts)
% FOLLOW_SMOOTH_MAT Make <id>_CT_smooth.mat as soon as <id>_CT_smooth.nrrd appears.
% MATLAB R2022b. Runs beside deface_compare_batch and never overtakes it.
% Input per case:  rootDir\<id>\<id>_CT.mat  and  outDir\<id>\<id>_CT_smooth.nrrd
% Output per case: outDir\<id>\<id>_CT_smooth.mat (via deface_annotation_mat).
% The original <id>_CT.mat is never modified.
% A NRRD is used only once it exists: deface_compare_batch writes <name>.tmp
% and renames it at the end, so an existing .nrrd is complete.
% Each round handles every ready case, then waits pollSeconds. Cases that
% deface_compare_batch logged as Failed for 'smooth' are dropped. Stops when
% nothing is pending, or when no new NRRD appeared for maxIdleMinutes.
% Cases that already have <id>_CT_smooth.mat are skipped, so it can be re-run.
% Example:
%   follow_smooth_mat('E:\zx\颅骨筛选\颅骨筛选\丘脑位置','E:\zx\deface_compare')

if nargin<3,opts=struct();end
v=struct('pollSeconds',60,'maxIdleMinutes',60);
fields=fieldnames(v);
for k=1:numel(fields)
    if ~isfield(opts,fields{k}),opts.(fields{k})=v.(fields{k});end
end
rootDir=char(rootDir);outDir=char(outDir);
assert(isfolder(rootDir),'Root folder not found: %s',rootDir);
if ~isfolder(outDir),mkdir(outDir);end

% Same case list and order as deface_compare_batch, limited to annotated cases.
d=dir(rootDir);d=d([d.isdir] & ~startsWith({d.name},'.'));ids={d.name};
ids=ids(cellfun(@(id)isfile(fullfile(rootDir,id,[id '_CT.nrrd'])) && ...
    isfile(fullfile(rootDir,id,[id '_CT.mat'])),ids));
[~,order]=sort(str2double(ids));ids=ids(order);
pending=ids(~cellfun(@(id)isfile(smoothMat(outDir,id)),ids));
fprintf('Annotated cases: %d; still to make: %d.\n',numel(ids),numel(pending));

stamp=char(datetime('now','Format','yyyyMMdd_HHmmss'));
logPath=fullfile(outDir,['smooth_mat_log_' stamp '.csv']);
T=table('Size',[0 4],'VariableTypes',{'string','string','string','string'}, ...
    'VariableNames',{'ID','Status','File','Message'});
lastProgress=tic;
while ~isempty(pending)
    % A failed case that a later re-run did write is ready, not dropped.
    failed=failedInBatch(outDir);
    dropped=intersect(pending,failed,'stable');
    dropped=dropped(~cellfun(@(id)isfile(smoothNrrd(outDir,id)),dropped));
    for k=1:numel(dropped)
        T(end+1,:)={string(dropped{k}),"Skipped (smooth NRRD failed)","",""}; %#ok<AGROW>
        fprintf('%s: smooth NRRD failed in deface_compare_batch; skipped.\n',dropped{k});
    end
    pending=setdiff(pending,dropped,'stable');
    ready=pending(cellfun(@(id)isfile(smoothNrrd(outDir,id)),pending));
    for k=1:numel(ready)
        id=ready{k};
        fprintf('\n===== Case %s (%d left) =====\n',id,numel(pending)-k);
        try
            deface_annotation_mat(fullfile(rootDir,id,[id '_CT.mat']), ...
                smoothNrrd(outDir,id),false,smoothMat(outDir,id));
            T(end+1,:)={string(id),"Saved",string(smoothMat(outDir,id)),""}; %#ok<AGROW>
        catch ME
            T(end+1,:)={string(id),"Failed","",string(ME.message)}; %#ok<AGROW>
            fprintf(2,'%s: %s\n',id,ME.message);
        end
        writetable(T,logPath,'Encoding','UTF-8');
    end
    pending=setdiff(pending,ready,'stable');
    if ~isempty(ready) || ~isempty(dropped),lastProgress=tic;end
    if isempty(pending),break;end
    idle=toc(lastProgress)/60;
    if idle>opts.maxIdleMinutes
        fprintf(2,'No new smooth NRRD for %.0f min; stopping with %d cases left: %s\n', ...
            idle,numel(pending),strjoin(pending,', '));
        break;
    end
    fprintf('%s  waiting for %d cases (next: %s); idle %.0f min.\n', ...
        char(datetime('now','Format','HH:mm:ss')),numel(pending),pending{1},idle);
    pause(opts.pollSeconds);
end
if ~isempty(T),writetable(T,logPath,'Encoding','UTF-8');end
fprintf('\nDone. Saved %d, failed %d, skipped %d. Log: %s\n',nnz(T.Status=="Saved"), ...
    nnz(T.Status=="Failed"),nnz(startsWith(T.Status,"Skipped")),logPath);
end

function f=smoothNrrd(outDir,id)
f=fullfile(outDir,id,[id '_CT_smooth.nrrd']);
end

function f=smoothMat(outDir,id)
f=fullfile(outDir,id,[id '_CT_smooth.mat']);
end

function ids=failedInBatch(outDir)
% Cases whose smooth NRRD failed, from all deface_compare_batch logs.
ids={};
logs=dir(fullfile(outDir,'deface_compare_log_*.csv'));
for k=1:numel(logs)
    try
        L=readtable(fullfile(logs(k).folder,logs(k).name),'TextType','string', ...
            'Delimiter',',','Encoding','UTF-8');
        bad=L.Status=="Failed" & (L.Method=="smooth" | L.Method=="all");
        ids=[ids;cellstr(string(L.ID(bad)))]; %#ok<AGROW>
    catch
        % The batch may be rewriting the log right now; read it next round.
    end
end
ids=unique(ids);
end

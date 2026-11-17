root = 'E:\zx\颅骨筛选\颅骨筛选\丘脑位置';
out  = '\\wsl.localhost\VirtualHumanModel\root\reface_batch\out';
d = dir(out); ids = {d([d.isdir] & ~startsWith({d.name},'.')).name};
rows = {};
for k = 1:numel(ids)
    id = ids{k};
    m = fullfile(root, id, [id '_CT.mat']);
    n = fullfile(out,  id, [id '_CT_deFaced.nrrd']);
    if ~isfile(m) || ~isfile(n), continue; end
    try
        r = deface_annotation_mat(m, n);
        rows(end+1,:) = {id, r.passed, r.changedBonePercent, r.entryDistance_mm, ...
            r.lineOverlap, r.nearEntryAir, r.nearEntrySoft, r.nearEntryBone, r.nearEntryMedianAbsHU};
    catch ME
        fprintf(2, '%s: %s\n', id, ME.message);
    end
end
T = cell2table(rows, 'VariableNames', {'id','passed','bonePct','entryDist','line', ...
    'nearAir','nearSoft','nearBone','medianDiff'});
writetable(T, fullfile(root, 'deface_check.csv'));
disp(T(~T.passed, :))
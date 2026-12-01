#!/usr/bin/env python3
"""Python 3.10+. Plan first; --apply copies into a new CASE dataset."""
import argparse
import csv
from decimal import Decimal, InvalidOperation, ROUND_HALF_UP
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import tempfile
from read_metadata import xlsx_tables
from workstation_reports import write_xlsx

SIM = {'setup.mat': 'SIMULATION_SETUP.MAT', 'results.mat': 'SIMULATION_RESULTS.MAT',
       'geometry_preview.png': 'GEOMETRY_PREVIEW.PNG', 'pressure_CT.png': 'PRESSURE_PREVIEW.PNG',
       'summary.txt': 'SUMMARY.TXT'}


def fixed_mapping(sid):
    model = Path('model_heatmap_Aubry_only')
    return [(Path(f'{sid}_CT.nrrd'), 'RECONSTRUCTION/DE-IDENTIFIED_CT.NRRD'),
            (Path(f'{sid}_Left_Thalamus.nrrd'), 'RECONSTRUCTION/LEFT_THALAMUS.NRRD'),
            (Path(f'{sid}_CT.mat'), 'RECONSTRUCTION/CT_VOLUME.MAT'),
            (model/f'{sid}_CT_aubry_simulation_medium.mat', 'SEGMENTATION/ACOUSTIC_MEDIUM.MAT'),
            (model/f'{sid}_CT_skull_HU.nrrd', 'SEGMENTATION/SKULL_HU_VOLUME.NRRD')]


def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda: f.read(8*1024*1024), b''):
            h.update(chunk)
    return h.hexdigest()


def write_csv(path, rows, fields):
    with path.open('w', encoding='utf-8-sig', newline='') as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader(); w.writerows(rows)


def load_metadata(path, sheet):
    tables = dict(xlsx_tables(path))
    if sheet not in tables:
        raise ValueError(f'元数据工作表不存在: {sheet}；可用: {list(tables)}')
    rows = tables[sheet]
    if not rows:
        raise ValueError('元数据工作表为空')
    headers = rows[0]
    if len(headers) != len(set(headers)) or None in headers or not {'Case ID', 'Age (months)'}.issubset(headers):
        raise ValueError('元数据表头须包含Case ID、Age (months)，且不能空白或重复')
    if 'CASE_ID' in headers or 'OLD_ID' in headers:
        raise ValueError('请使用原始metadata.xlsx，不要把已经重编号的表作为输入')
    result = {}
    for rowno, values in enumerate(rows[1:], 2):
        if not any(v is not None for v in values):
            continue
        if len(values) > len(headers):
            raise ValueError(f'第{rowno}行超出表头列数')
        row = dict(zip(headers, values+[None]*(len(headers)-len(values))))
        sid = str(row['Case ID']).strip()
        if not re.fullmatch(r'[0-9]+', sid):
            raise ValueError(f'第{rowno}行ID不是整数: {sid}')
        canonical = str(int(sid))
        if canonical in result:
            raise ValueError(f'重复元数据ID: {sid}')
        result[canonical] = row
    return headers, result


def rounded_age(value):
    try:
        age = Decimal(str(value))
        if not age.is_finite() or age < 0:
            raise ValueError('月龄必须是有限非负数')
        return float(age.quantize(Decimal('0.1'), rounding=ROUND_HALF_UP))
    except (InvalidOperation, TypeError):
        raise ValueError(f'无效月龄: {value}')


def ignored_reason(relative):
    name = relative.name.lower()
    if '_skull_review' in (x.lower() for x in relative.parts):
        return '忽略_skull_review及其内容'
    if name.endswith(('_ct_original.mat', '_ct_original.nrrd')):
        return '忽略原始CT备份'
    if name.endswith('.png'):
        return '不纳入的QC/CT预览图片'
    return '不在确认的10项文件映射内，保留在源目录'


def run(args):
    source, metadata, output, reports = [p.resolve() for p in (args.source, args.metadata, args.output, args.reports)]
    if not source.is_dir() or not metadata.is_file():
        raise ValueError('源目录或metadata.xlsx不存在')
    for a, b in ((source, output), (source, reports), (output, reports)):
        if a == b or a in b.parents or b in a.parents:
            raise ValueError('源、输出、报告目录必须相互独立，不能嵌套')
    if output.exists():
        raise ValueError('输出目录已存在，请指定新的目录，不要手动创建输出目录')
    print('开始预检：读取元数据并按确认的10项映射检查源文件。', flush=True)
    headers, meta = load_metadata(metadata, args.sheet)
    metadata_hash = digest(metadata)
    folders = sorted([p for p in source.iterdir() if p.is_dir() and re.fullmatch(r'[0-9]+', p.name)], key=lambda p: int(p.name))
    if not folders:
        raise ValueError('源目录下没有数字ID样本文件夹')
    if len({int(p.name) for p in folders}) != len(folders):
        raise ValueError('存在数字等价目录（如2和002），不能唯一对应')
    problems, excluded, plans, ignored, data, ids = [], [], [], [], [], []
    for index, folder in enumerate(folders, 1):
        sid, new = folder.name, f'CASE_{index}'
        canonical = str(int(sid))
        if folder.is_symlink() or getattr(folder, 'is_junction', lambda: False)():
            problems.append({'OLD_ID': sid, 'Problem': '不支持病例目录链接或联接'})
        if canonical not in meta:
            problems.append({'OLD_ID': sid, 'Problem': '元数据表没有对应ID'})
        else:
            original = meta[canonical]
            row = {'CASE_ID': new, 'OLD_ID': sid, **{k: original[k] for k in headers if k != 'Case ID'}}
            try:
                row['Age (months)'] = rounded_age(original['Age (months)'])
            except ValueError as error:
                problems.append({'OLD_ID': sid, 'Problem': str(error)})
            data.append(row)
            ids.append({'CASE_ID': new, 'OLD_ID': sid, 'Original Age (months)': original['Age (months)'],
                        'Rounded Age (months)': row['Age (months)']})
        selected = fixed_mapping(sid)
        runs_root = folder/'model_heatmap_Aubry_only'/'kwave_results'/f'{sid}_CT'
        runs = []
        if runs_root.is_dir():
            runs = [p for p in runs_root.iterdir() if p.is_dir() and p.name.lower() != '_skull_review']
        if len(runs) != 1:
            problems.append({'OLD_ID': sid, 'Problem': f'仿真运行目录数为{len(runs)}，需恰好1个；不自动选择或混合运行'})
        else:
            selected += [(runs[0].relative_to(folder)/name, 'SIMULATION/'+dest) for name, dest in SIM.items()]
        selected_sources = set()
        for rel, dest in selected:
            path = folder/rel
            selected_sources.add(rel.as_posix())
            if not path.is_file():
                problems.append({'OLD_ID': sid, 'Problem': f'缺少文件: {rel}'})
                continue
            chain = [path]+list(path.parents)[:len(rel.parts)]
            if any(p.is_symlink() or getattr(p, 'is_junction', lambda: False)() for p in chain):
                problems.append({'OLD_ID': sid, 'Problem': f'不支持文件或父目录链接: {rel}'})
                continue
            st = path.stat()
            if st.st_size == 0:
                problems.append({'OLD_ID': sid, 'Problem': f'空文件: {rel}'})
            plans.append({'CASE_ID': new, 'OLD_ID': sid, 'SOURCE': str(path),
                          'DESTINATION': new+'/'+dest, 'BYTES': st.st_size, 'MTIME_NS': st.st_mtime_ns})
        for root, subdirs, names in os.walk(folder, followlinks=False):
            parent = Path(root)
            for name in list(subdirs):
                if name.lower() == '_skull_review':
                    ignored.append({'OLD_ID': sid, 'PATH': str((parent/name).relative_to(source)), 'REASON': '忽略整个_skull_review目录'})
                    subdirs.remove(name)
            for name in names:
                rel = (parent/name).relative_to(folder)
                if rel.as_posix() not in selected_sources:
                    ignored.append({'OLD_ID': sid, 'PATH': sid+'/'+rel.as_posix(), 'REASON': ignored_reason(rel)})
    present = {str(int(p.name)) for p in folders}
    for sid in sorted(meta.keys()-present, key=int):
        excluded.append({'OLD_ID': sid, 'REASON': '元数据表中存在，但本次源目录不存在；具体原因未推断'})
    reports.mkdir(parents=True, exist_ok=True)
    audit = Path(tempfile.mkdtemp(prefix='run_', dir=reports))
    write_csv(audit/'COPY_PLAN.csv', plans, ['CASE_ID','OLD_ID','SOURCE','DESTINATION','BYTES','MTIME_NS'])
    write_csv(audit/'ID_MAPPING.csv', ids, ['CASE_ID','OLD_ID','Original Age (months)','Rounded Age (months)'])
    write_csv(audit/'PROBLEMS.csv', problems, ['OLD_ID','Problem'])
    write_csv(audit/'IGNORED_FILES.csv', ignored, ['OLD_ID','PATH','REASON'])
    notes = [{'ITEM': 'Metadata source', 'DETAIL': str(metadata)},
             {'ITEM': 'Source dataset', 'DETAIL': str(source)},
             {'ITEM': 'ID rule', 'DETAIL': '原数字ID升序，CASE_1起连续编号；OLD_ID保留源目录名称'},
             {'ITEM': 'Age (months)', 'DETAIL': 'ROUND_HALF_UP四舍五入至1位小数，Excel显示1位小数；原值见ID_MAPPING.csv'},
             {'ITEM': 'Excluded metadata', 'DETAIL': '未出现在源目录的元数据记录单列；不推断具体筛除原因'},
             {'ITEM': 'File handling', 'DETAIL': '仅复制已确认10类文件；不修改或重新计算影像、MAT、仿真及文件内部ID'},
             {'ITEM': 'De-identification', 'DETAIL': 'DE-IDENTIFIED_CT.NRRD来自现有{OLD_ID}_CT.nrrd；脚本仅整理，不执行或认证脱敏'}]
    summary = {'status': 'blocked' if problems else 'planned', 'mode': 'apply' if args.apply else 'plan',
               'source_cases': len(folders), 'metadata_rows': len(meta), 'included_rows': len(data),
               'metadata_without_folder': len(excluded), 'planned_files': len(plans),
               'blocking_problems': len(problems), 'output': str(output), 'audit': str(audit)}
    def save_status():
        (audit/'STATUS.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding='utf-8')
    save_status()
    # Reports are generated even when blocked; a blocked run cannot publish a dataset.
    write_xlsx(audit/'METADATA.xlsx', [('METADATA', data), ('SOURCE_NOT_FOUND', excluded),
                                      ('NOTES', notes+[{'ITEM':'Run status','DETAIL':'以同目录STATUS.json为准；预检表不表示已复制'}])])
    print(f'源病例{len(folders)}例；元数据{len(meta)}行；源目录缺失{len(excluded)}行；计划文件{len(plans)}个；问题{len(problems)}项。\n报告: {audit}',flush=True)
    if problems:
        raise ValueError('预检未通过；见PROBLEMS.csv。未复制任何数据')
    if not args.apply:
        print('预检通过。加 --apply 才会复制到新目录。',flush=True)
        return audit
    if digest(metadata) != metadata_hash:
        raise ValueError('预检后元数据输入文件变化，请重新运行')
    output.parent.mkdir(parents=True, exist_ok=True)
    stage = Path(tempfile.mkdtemp(prefix=output.name+'_PARTIAL_',dir=output.parent))
    manifest = []
    summary['status'] = 'copying'; summary['partial_directory'] = str(stage); save_status()
    try:
        shutil.copy2(metadata, audit/'INPUT_METADATA.xlsx')
        for index, item in enumerate(plans,1):
            original, target = Path(item['SOURCE']), stage/item['DESTINATION']
            st = original.stat()
            if (st.st_size,st.st_mtime_ns) != (item['BYTES'],item['MTIME_NS']):
                raise OSError(f'预检后源文件变化: {original}')
            target.parent.mkdir(parents=True,exist_ok=True)
            shutil.copy2(original,target)
            sha, copied_sha = digest(original), digest(target)
            after = original.stat()
            if sha != copied_sha or (after.st_size,after.st_mtime_ns) != (st.st_size,st.st_mtime_ns):
                raise OSError(f'复制校验失败或源文件变化: {original}')
            manifest.append({'CASE_ID':item['CASE_ID'],'OLD_ID':item['OLD_ID'],
                             'FILE':item['DESTINATION'],'BYTES':st.st_size,'SHA256':sha})
            print(f'[{index}/{len(plans)}] {item["DESTINATION"]}',flush=True)
        for item in ids:
            case = stage/item['CASE_ID']
            if {p.name for p in case.iterdir()} != {'RECONSTRUCTION','SEGMENTATION','SIMULATION'}:
                raise OSError(f'输出分类目录校验失败: {case}')
            if len(list(case.rglob('*.*'))) != 10:
                raise OSError(f'输出文件数不是10: {case}')
        write_csv(audit/'MANIFEST.csv',manifest,['CASE_ID','OLD_ID','FILE','BYTES','SHA256'])
        if output.exists():
            raise FileExistsError('复制期间最终输出目录被创建，禁止覆盖')
        os.rename(stage,output)
        summary['status']='completed_and_sha256_verified';summary.pop('partial_directory',None);save_status()
        print(f'完成。数据集: {output}\n元数据: {audit/"METADATA.xlsx"}',flush=True)
    except BaseException as error:
        summary['status']='failed_not_published';summary['error']=str(error);save_status()
        raise
    return audit


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source',type=Path,required=True,help='Source directory containing numeric processing-ID case folders')
    p.add_argument('--metadata',type=Path,required=True,help='Source metadata.xlsx with original numeric Case IDs')
    p.add_argument('--sheet',default='metadata')
    p.add_argument('--output',type=Path,required=True,help='New output directory for CASE_1..CASE_N dataset (must not exist)')
    p.add_argument('--reports',type=Path,required=True,help='Independent directory for audit reports and ID_MAPPING.csv')
    p.add_argument('--apply',action='store_true')
    run(p.parse_args())


if __name__=='__main__':
    try:
        main()
    except Exception as error:
        raise SystemExit(f'ERROR: {error}')

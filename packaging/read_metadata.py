import zipfile
import re
import xml.etree.ElementTree as ET
NS = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}

def xlsx_tables(path):
    """Read values, not formulas; refuse uncached formulas rather than guessing."""
    with zipfile.ZipFile(path) as z:
        strings = []
        if 'xl/sharedStrings.xml' in z.namelist():
            strings = [''.join(e.itertext()) for e in ET.fromstring(z.read('xl/sharedStrings.xml')).findall('m:si', NS)]
        rel = ET.fromstring(z.read('xl/_rels/workbook.xml.rels'))
        targets = {r.attrib['Id']: r.attrib['Target'] for r in rel}
        wb = ET.fromstring(z.read('xl/workbook.xml'))
        for sheet in wb.find('m:sheets', NS):
            target = targets[sheet.attrib['{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id']]
            target = target.lstrip('/') if target.startswith('/') else 'xl/' + target
            rows = []
            for row in ET.fromstring(z.read(target)).findall('.//m:sheetData/m:row', NS):
                out = {}
                for c in row:
                    ref = re.match('[A-Z]+', c.attrib['r'])[0]
                    col = 0
                    for ch in ref:
                        col = col * 26 + ord(ch) - 64
                    v = c.find('m:v', NS)
                    value = v.text if v is not None else None
                    typ = c.attrib.get('t')
                    if typ == 's' and value is not None:
                        value = strings[int(value)]
                    elif typ == 'inlineStr':
                        value = ''.join(c.find('m:is', NS).itertext())
                    elif value is not None and typ not in ('str', 'e'):
                        value = float(value)
                        if value.is_integer():
                            value = int(value)
                    if c.find('m:f', NS) is not None and value is None:
                        raise ValueError(f'{path.name}: {sheet.attrib["name"]}!{c.attrib["r"]} 公式缺少缓存值，请用Excel重算保存')
                    out[col - 1] = value
                rows.append([out.get(i) for i in range(max(out, default=-1) + 1)])
            yield sheet.attrib['name'], rows

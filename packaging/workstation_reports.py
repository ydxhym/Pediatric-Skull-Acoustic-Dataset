"""Portable XLSX output for Windows deployments without third-party packages."""
import math
import zipfile
from xml.sax.saxutils import escape, quoteattr


def column(n):
    name = ''
    while n:
        n, r = divmod(n - 1, 26)
        name = chr(65 + r) + name
    return name


def write_xlsx(path, sheets):
    main = 'http://schemas.openxmlformats.org/spreadsheetml/2006/main'
    package = 'http://schemas.openxmlformats.org/package/2006/relationships'
    office = 'http://schemas.openxmlformats.org/officeDocument/2006/relationships'
    with zipfile.ZipFile(path, 'w', zipfile.ZIP_DEFLATED) as z:
        overrides = ''.join(f'<Override PartName="/xl/worksheets/sheet{i}.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>' for i in range(1, len(sheets)+1))
        z.writestr('[Content_Types].xml', '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types"><Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/><Default Extension="xml" ContentType="application/xml"/><Override PartName="/xl/workbook.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/><Override PartName="/xl/styles.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.styles+xml"/>'+overrides+'</Types>')
        z.writestr('_rels/.rels', f'<Relationships xmlns="{package}"><Relationship Id="rId1" Type="{office}/officeDocument" Target="xl/workbook.xml"/></Relationships>')
        names = ''.join(f'<sheet name={quoteattr(name)} sheetId="{i}" r:id="rId{i}"/>' for i, (name, _) in enumerate(sheets, 1))
        z.writestr('xl/workbook.xml', f'<workbook xmlns="{main}" xmlns:r="{office}"><sheets>{names}</sheets></workbook>')
        rels = ''.join(f'<Relationship Id="rId{i}" Type="{office}/worksheet" Target="worksheets/sheet{i}.xml"/>' for i in range(1, len(sheets)+1))
        z.writestr('xl/_rels/workbook.xml.rels', f'<Relationships xmlns="{package}">{rels}<Relationship Id="styles" Type="{office}/styles" Target="styles.xml"/></Relationships>')
        z.writestr('xl/styles.xml', f'<styleSheet xmlns="{main}"><numFmts count="1"><numFmt numFmtId="164" formatCode="0.0"/></numFmts><fonts count="2"><font><sz val="11"/><name val="Calibri"/></font><font><b/><color rgb="FFFFFFFF"/><sz val="11"/><name val="Calibri"/></font></fonts><fills count="3"><fill><patternFill patternType="none"/></fill><fill><patternFill patternType="gray125"/></fill><fill><patternFill patternType="solid"><fgColor rgb="FF24475B"/><bgColor indexed="64"/></patternFill></fill></fills><borders count="1"><border/></borders><cellStyleXfs count="1"><xf numFmtId="0" fontId="0" fillId="0" borderId="0"/></cellStyleXfs><cellXfs count="3"><xf numFmtId="0" fontId="0" fillId="0" borderId="0" xfId="0"><alignment vertical="center" wrapText="1"/></xf><xf numFmtId="0" fontId="1" fillId="2" borderId="0" xfId="0" applyFill="1" applyFont="1"><alignment vertical="center" wrapText="1"/></xf><xf numFmtId="164" fontId="0" fillId="0" borderId="0" xfId="0" applyNumberFormat="1"><alignment vertical="center" wrapText="1"/></xf></cellXfs><cellStyles count="1"><cellStyle name="Normal" xfId="0" builtinId="0"/></cellStyles></styleSheet>')
        for i, (_, rows) in enumerate(sheets, 1):
            fields = list(dict.fromkeys(k for row in rows for k in row)) or ['说明']
            matrix = [fields] + [[r.get(k, '') for k in fields] for r in rows]
            xmlrows = []
            for n, row in enumerate(matrix, 1):
                cells = []
                for c, v in enumerate(row, 1):
                    ref = column(c) + str(n)
                    style = 1 if n == 1 else (2 if fields[c-1] == "Age (months)" else 0)
                    if isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v):
                        cells.append(f'<c r="{ref}" s="{style}"><v>{v}</v></c>')
                    else:
                        value = '' if v is None else str(v)
                        value = ''.join(ch for ch in value if ord(ch) >= 32 or ch in '\n\r\t')
                        cells.append(f'<c r="{ref}" s="{style}" t="inlineStr"><is><t xml:space="preserve">{escape(value)}</t></is></c>')
                xmlrows.append(f'<row r="{n}" ht="{60 if n == 1 else 80}" customHeight="1">'+''.join(cells)+'</row>')
            widths = {'Reason': 60, 'Acquisition metadata': 48, 'Acquisition source': 60,
                      'Acquisition scope': 60, 'CT MAT provenance': 50, '说明': 100, 'DETAIL': 100, 'REASON': 70}
            cols = ''.join(f'<col min="{c}" max="{c}" width="{widths.get(fields[c-1], 14 if c == 1 else 30)}" customWidth="1"/>' for c in range(1, len(fields)+1))
            last = column(len(fields)) + str(len(matrix))
            z.writestr(f'xl/worksheets/sheet{i}.xml', f'<worksheet xmlns="{main}"><dimension ref="A1:{last}"/><sheetViews><sheetView workbookViewId="0" showGridLines="0"><pane ySplit="1" topLeftCell="A2" activePane="bottomLeft" state="frozen"/></sheetView></sheetViews><cols>{cols}</cols><sheetData>'+''.join(xmlrows)+f'</sheetData><autoFilter ref="A1:{last}"/></worksheet>')

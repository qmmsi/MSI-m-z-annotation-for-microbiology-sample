#!/usr/bin/env python3
"""Convert the HMDB metabolite XML dump into compact m/z lookup tables for the web app.

Download "All Metabolites" (hmdb_metabolites.zip) from https://hmdb.ca/downloads, then:

    python tools/build_hmdb.py hmdb_metabolites.zip

Writes two files next to index.html (only these are loaded by the page, on demand):
    data/hmdb_detected.json   status = detected or quantified (measured in samples)
    data/hmdb_expected.json   status = expected or predicted (mostly in-silico lipids)

Each file: {"meta": {...}, "rows": [[hmdb_number, name, formula, monoisotopic_mass], ...]}
The input can be the .zip, the extracted .xml, or a .xml.gz. Only the Python standard library is used.
"""
import gzip, json, os, re, sys, zipfile, datetime
import xml.etree.ElementTree as ET

MAX_NAME = 90  # long IUPAC-style names are trimmed to keep the files small


def open_xml(path):
    if path.endswith('.zip'):
        z = zipfile.ZipFile(path)
        name = next(n for n in z.namelist() if n.endswith('.xml'))
        return z.open(name)
    if path.endswith('.gz'):
        return gzip.open(path)
    return open(path, 'rb')


def local(tag):
    return tag.rsplit('}', 1)[-1]


def parse(path):
    """Yield (accession, name, status, formula, mono_mass) for every <metabolite>."""
    stream = open_xml(path)
    depth = 0
    cur = None
    for event, el in ET.iterparse(stream, events=('start', 'end')):
        tag = local(el.tag)
        if event == 'start':
            depth += 1
            if tag == 'metabolite':
                cur = {'_d': depth}
            continue
        # end event
        if cur is not None:
            if tag == 'metabolite' and depth == cur['_d']:
                yield (cur.get('accession'), cur.get('name'), cur.get('status', ''),
                       cur.get('chemical_formula'), cur.get('mass'))
                cur = None
                el.clear()
            elif depth == cur['_d'] + 1:  # direct children only (skip nested <accession>, <name> ...)
                txt = (el.text or '').strip()
                if tag in ('accession', 'name', 'status', 'chemical_formula') and tag not in cur:
                    cur[tag] = txt
                elif tag in ('monisotopic_molecular_weight', 'monisotopic_moleculate_weight',
                             'monoisotopic_molecular_weight'):
                    cur['mass'] = txt
                el.clear()
        depth -= 1


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    src = sys.argv[1]
    out_dir = sys.argv[2] if len(sys.argv) > 2 else os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'data')
    os.makedirs(out_dir, exist_ok=True)
    groups = {'detected': [], 'expected': []}
    skipped = 0
    for acc, name, status, formula, mass in parse(src):
        try:
            m = float(mass)
        except (TypeError, ValueError):
            skipped += 1
            continue
        if not acc or not formula or m <= 0:
            skipped += 1
            continue
        num = int(re.sub(r'\D', '', acc))
        name = (name or acc).strip()
        if len(name) > MAX_NAME:
            name = name[:MAX_NAME - 1] + '…'
        g = 'detected' if status.lower() in ('detected', 'quantified') else 'expected'
        groups[g].append([num, name, formula, round(m, 5)])
    today = datetime.date.today().isoformat()
    for g, rows in groups.items():
        rows.sort(key=lambda r: r[3])
        meta = {'source': 'HMDB (Human Metabolome Database), https://hmdb.ca',
                'subset': 'detected+quantified' if g == 'detected' else 'expected+predicted',
                'built': today, 'input': os.path.basename(src), 'count': len(rows),
                'columns': ['hmdb_number', 'name', 'formula', 'monoisotopic_mass'],
                'cite': 'Wishart DS et al. HMDB 5.0. Nucleic Acids Res. 2022;50(D1):D622-31'}
        path = os.path.join(out_dir, 'hmdb_%s.json' % g)
        with open(path, 'w', encoding='utf-8') as f:
            json.dump({'meta': meta, 'rows': rows}, f, ensure_ascii=False, separators=(',', ':'))
        print('%-9s %7d compounds -> %s (%.1f MB)' % (g, len(rows), path, os.path.getsize(path) / 1e6))
    if skipped:
        print('skipped %d entries without formula/mass' % skipped)


if __name__ == '__main__':
    main()

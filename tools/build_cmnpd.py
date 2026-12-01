#!/usr/bin/env python3
"""Convert a CMNPD SDF export into data/cmnpd.json for the web app.

Export the compounds from https://www.cmnpd.org (SDF), then:

    python tools/build_cmnpd.py CMNPD-export.sdf

The SDF carries COMPOUND_ID, MOLECULAR_FORMULA and MOLECULAR_MASS (monoisotopic) but no
compound names, so the page shows the CMNPD ID and links to the CMNPD entry.
Only the Python standard library is used.
"""
import json, os, re, sys, datetime


def records(path):
    rec, key = {}, None
    with open(path, encoding='utf-8', errors='replace') as fh:
        for line in fh:
            line = line.rstrip('\r\n')
            if line.startswith('$$$$'):
                yield rec
                rec, key = {}, None
            elif line.startswith('>'):
                m = re.search(r'<([^>]+)>', line)
                key = m.group(1) if m else None
            elif key:
                if line.strip():
                    rec.setdefault(key, line.strip())
                else:
                    key = None


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    src = sys.argv[1]
    out = sys.argv[2] if len(sys.argv) > 2 else os.path.join(
        os.path.dirname(os.path.abspath(__file__)), '..', 'data', 'cmnpd.json')
    rows, charged, bad = [], 0, 0
    for r in records(src):
        cid, f, m = r.get('COMPOUND_ID', ''), r.get('MOLECULAR_FORMULA', ''), r.get('MOLECULAR_MASS')
        try:
            m = float(m)
        except (TypeError, ValueError):
            bad += 1
            continue
        if not cid.startswith('CMNPD') or not f or m <= 0:
            bad += 1
            continue
        if re.search(r'[+\-]', f):
            charged += 1  # permanently charged ions: their mass is already m/z, not a neutral M
            continue
        rows.append([int(cid[5:]), '', f.replace(' ', ''), round(m, 5)])
    rows.sort(key=lambda x: x[3])
    meta = {'source': 'CMNPD (Comprehensive Marine Natural Products Database), https://www.cmnpd.org',
            'built': datetime.date.today().isoformat(), 'input': os.path.basename(src), 'count': len(rows),
            'columns': ['cmnpd_number', 'name', 'formula', 'monoisotopic_mass'],
            'cite': 'Lyu C et al. CMNPD: a comprehensive marine natural products database towards '
                    'facilitating drug discovery from the ocean. Nucleic Acids Res. 2021;49(D1):D509-15'}
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    with open(out, 'w', encoding='utf-8') as fh:
        json.dump({'meta': meta, 'rows': rows}, fh, ensure_ascii=False, separators=(',', ':'))
    print('cmnpd: %d compounds -> %s (%.2f MB); skipped %d charged, %d incomplete'
          % (len(rows), out, os.path.getsize(out) / 1e6, charged, bad))


if __name__ == '__main__':
    main()

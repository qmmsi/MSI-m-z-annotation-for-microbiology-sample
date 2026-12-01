#!/usr/bin/env python3
"""Build data/coral.json: natural products reported from corals (class Anthozoa:
stony corals, soft corals, sea fans, sea anemones) in LOTUS, queried live from Wikidata.

    python tools/build_coral.py

LOTUS (https://lotus.naturalproducts.net) publishes its structure-organism pairs to
Wikidata (CC0). We take every compound with a "found in taxon" (P703) statement whose
taxon sits under Anthozoa, keep its formula, and compute the monoisotopic mass.
Only the Python standard library is used.
"""
import json, os, re, sys, datetime, urllib.parse, urllib.request

ENDPOINT = 'https://query.wikidata.org/sparql'
QUERY = '''
SELECT ?c ?f (SAMPLE(?lab) AS ?l) (GROUP_CONCAT(DISTINCT ?tn; separator="|") AS ?taxa) WHERE {
  ?anth wdt:P225 "Anthozoa" .
  ?t wdt:P171* ?anth .
  ?c wdt:P703 ?t ; wdt:P274 ?f .
  ?t wdt:P225 ?tn .
  OPTIONAL { ?c rdfs:label ?lab FILTER(LANG(?lab) = "en") }
} GROUP BY ?c ?f
'''
MAX_NAME = 90
MONO = {'C': 12.0, 'H': 1.00782503207, 'N': 14.0030740048, 'O': 15.99491461956, 'P': 30.97376163,
        'S': 31.97207100, 'Cl': 34.96885268, 'Br': 78.9183371, 'I': 126.904473, 'F': 18.99840322,
        'Na': 22.9897692809, 'K': 38.96370668, 'Se': 79.9165213, 'Si': 27.9769265325, 'B': 11.0093054,
        'Fe': 55.9349375, 'Mg': 23.985041700, 'Ca': 39.96259098, 'Zn': 63.9291422, 'Cu': 62.9295975,
        'Co': 58.933195, 'As': 74.9215965, 'Hg': 201.970643, 'Sn': 119.9021947, 'Mn': 54.9380451}
SUB = str.maketrans('₀₁₂₃₄₅₆₇₈₉', '0123456789')


def mono_mass(formula):
    parts = re.findall(r'([A-Z][a-z]?)(\d*)', formula)
    if ''.join(e + n for e, n in parts) != formula:
        return None  # charges, dots, isotopes, brackets ... skip
    m = 0.0
    for el, n in parts:
        if el not in MONO:
            return None
        m += MONO[el] * (int(n) if n else 1)
    return m


def build(bindings):
    rows, bad = [], 0
    for b in bindings:
        f = b['f']['value'].translate(SUB).replace(' ', '')
        m = mono_mass(f)
        if not m:
            bad += 1
            continue
        qid = b['c']['value'].rsplit('/', 1)[-1]
        name = b['l']['value'] if 'l' in b else qid
        if len(name) > MAX_NAME:
            name = name[:MAX_NAME - 1] + '…'
        genera = list(dict.fromkeys(t.split(' ')[0] for t in b['taxa']['value'].split('|')))
        g = ', '.join(genera[:3]) + (' +%d' % (len(genera) - 3) if len(genera) > 3 else '')
        rows.append([int(qid[1:]), name, f, round(m, 5), g])
    rows.sort(key=lambda r: r[3])
    return rows, bad


def main():
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(
        os.path.dirname(os.path.abspath(__file__)), '..', 'data', 'coral.json')
    url = ENDPOINT + '?format=json&query=' + urllib.parse.quote(QUERY)
    req = urllib.request.Request(url, headers={
        'User-Agent': 'msi-mz-annotator-db-build/1.0 (static research tool)',
        'Accept': 'application/sparql-results+json'})
    with urllib.request.urlopen(req, timeout=300) as r:
        bindings = json.load(r)['results']['bindings']
    rows, bad = build(bindings)
    meta = {'source': 'LOTUS natural products via Wikidata (CC0), taxon = Anthozoa (corals)',
            'built': datetime.date.today().isoformat(), 'count': len(rows),
            'columns': ['wikidata_qid_number', 'name', 'formula', 'monoisotopic_mass', 'genera'],
            'cite': 'Rutz A et al. The LOTUS initiative for open knowledge management in natural '
                    'products research. eLife 2022;11:e70780'}
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    with open(out, 'w', encoding='utf-8') as fh:
        json.dump({'meta': meta, 'rows': rows}, fh, ensure_ascii=False, separators=(',', ':'))
    print('coral: %d compounds -> %s (%.2f MB), %d skipped (charged/unsupported formula)'
          % (len(rows), out, os.path.getsize(out) / 1e6, bad))


if __name__ == '__main__':
    main()

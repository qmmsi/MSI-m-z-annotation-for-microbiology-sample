# Reference database tables

These JSON files are compact m/z lookup tables (ID, name, formula, monoisotopic mass) derived
from public databases. The web page fetches each file only when its database is ticked.
Each file's `meta` block records its source, build date and citation.

| File | Source | License / terms | Rebuild with |
|---|---|---|---|
| `hmdb_detected.json`, `hmdb_expected.json` | [HMDB](https://hmdb.ca), "All Metabolites" XML | Free for non-commercial use; commercial use or redistribution requires permission from the HMDB authors. Cite HMDB. | `tools/build_hmdb.py` or `tools/build_hmdb.R` |
| `coral.json` | [LOTUS](https://lotus.naturalproducts.net) via Wikidata, compounds found in class Anthozoa | CC0 1.0 | `tools/build_coral.py` or `tools/build_coral.R` |
| `cmnpd.json` | [CMNPD](https://www.cmnpd.org) SDF export | CC BY-NC-SA 4.0. This derived file is shared under the same license. | `tools/build_cmnpd.py` |
| `builtin_*.json` (ECMDB, PaMet, LMSD, SubtiWiki, MiMeDB, CyanoMetDB) | The same tables that used to be embedded in `index.html`, moved out so the page loads fast. Format `{meta, items:[{n, f, m, k, i}]}`. | As for each original database | — |

This tool is non-commercial academic software. Anyone reusing these tables for commercial
purposes must obtain permission from HMDB and CMNPD.

## Please cite

- Wishart DS et al. HMDB 5.0: the Human Metabolome Database for 2022. *Nucleic Acids Res.* 2022;50(D1):D622–D631.
- Rutz A et al. The LOTUS initiative for open knowledge management in natural products research. *eLife* 2022;11:e70780.
- Lyu C et al. CMNPD: a comprehensive marine natural products database towards facilitating drug discovery from the ocean. *Nucleic Acids Res.* 2021;49(D1):D509–D515.

"""Read MS-DIAL 4 console exports (`<injection>.msdial`, tab-separated, lipidomics mode) and give each lipid name its tier (T12).

Names: lipidomics mode writes `sum composition|molecular species` when the spectrum resolves the chains ('DGTS 20:2|DGTS 2:0_18:2',
'Cer 35:4;O2|Cer 19:3;O2/16:1') and the sum composition alone otherwise ('PC 34:1', 'SM 35:3;O2').
Tiers: Gold = molecular species (a '|' part with its chains, or a class with one acyl chain such as LPC, LDGTS, FA, NAE);
Silver = sum composition; Bronze = class only.
Species key: class plus summed carbons and double bonds (t3lib.lipid_species, as the LipidSearch mapping), after removing the
oxygen tags (';O2', ';O3', ';O', '(2OH)') and the empty lyso position ('/0:0'); hyphenated classes ('PI-Cer') keep their name.
Peaks kept: a name other than 'Unknown' and an adduct of this data set (positive [M+H]+, [M+NH4]+, [M+Na]+; negative [M-H]-,
[M+HCOO]-); `msms_matched` says whether MS-DIAL matched the MS/MS spectrum (only those count downstream).
"""
import csv, os, re, sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..', '..', 'methods', '02_features',
                                'reprocess', 'scripts'))
from t3lib import lipid_species  # noqa: E402

ADDUCTS = {'[M+H]+', '[M+NH4]+', '[M+Na]+', '[M-H]-', '[M+HCOO]-'}
ONE_CHAIN = {'LPC', 'LPE', 'LPG', 'LPI', 'LPS', 'LPA', 'LDGTS', 'LDGCC', 'LNAPE', 'MG', 'FA', 'NAE', 'CAR', 'SPB', 'LPEt', 'LPMt'}
OXY = re.compile(r';\d*O\d*|\(\d*OH\)')
SUM = re.compile(r'^([OP]-)?(\d+):(\d+)$')


def read_msdial_peaks(path):
    """Named peaks of one export with a kept adduct; [] for a missing or header-only export."""
    if not os.path.exists(path):
        return []
    csv.field_size_limit(10 ** 9)
    out = []
    with open(path, newline='') as f:
        for r in csv.DictReader(f, delimiter='\t'):
            name = (r.get('Title') or '').strip()
            if not name or name.lower() == 'unknown' or r.get('Adduct') not in ADDUCTS:
                continue
            out.append(dict(mz=float(r['Precursor m/z']), rt=float(r['RT (min)']), name=name, ontology=r.get('Ontology', ''),
                            adduct=r['Adduct'], score=float(r.get('Total score') or 0), msms_matched=r.get('MS/MS matched') == 'True'))
    return out


def _clean(name):
    return OXY.sub('', name).replace('/0:0', '').strip()


def _key(cls, body):
    """Species key from a cleaned chain list ('16:0_18:1', 'O-20:4', '34:1')."""
    key = lipid_species(f'{cls} {body}') if '-' not in cls else ''
    if key:
        return key
    c = db = 0; ether = ''
    for ch in re.split(r'[_/]', body):
        m = SUM.match(ch.strip())
        if not m:
            return ''
        ether = ether or ('O-' if m.group(1) else '')
        c += int(m.group(2)); db += int(m.group(3)) + (m.group(1) == 'P-')
    return f'{cls} {ether}{c}:{db}'


def lipid_level(name):
    """(lipid_class, species_key, tier) of an MS-DIAL lipid name."""
    total, _, molecular = name.partition('|')
    total = _clean(total)
    cls, _, body = total.partition(' ')
    if not body:
        return cls, '', 'Bronze'
    key = _key(cls, body)
    if molecular and len(re.split(r'[_/]', _clean(molecular).partition(' ')[2])) >= 2:
        return cls, key, 'Gold'
    if cls in ONE_CHAIN or len(re.split(r'[_/]', body)) >= 2:
        return cls, key, 'Gold'
    return cls, key, 'Silver'

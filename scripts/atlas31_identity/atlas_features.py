"""Column-preserving reader. Empty strings denote quarantined features."""
import csv
import json
import gzip
from pathlib import Path
from functools import lru_cache

import numpy as np
from identity import Reference, digest, REF, INDEX, FOCUS


class Atlas:
    def __init__(self, root, work):
        self.root, self.work = Path(root), Path(work)
        report = json.loads((self.work / 'report.json').read_text())
        assert report['reference'] == REF and report['index'] == INDEX
        self.ref = Reference(self.work / 'ref.tsv.gz')
        with (self.work / 'units.tsv').open() as f:
            self.rows = list(csv.DictReader(f, delimiter='\t'))
        index = self.root / 'primary_v31/accepted.tsv'
        assert digest(index.read_bytes()) == INDEX
        with index.open() as f:
            self.units = list(csv.DictReader(f, delimiter='\t'))
        assert len(self.units) == len(self.rows) == 1139

    @lru_cache(maxsize=128)
    def _mapped(self, key):
        with np.load(self.work / 'maps' / (key + '.npz')) as m:
            ids = m['hgnc']
            assert len(set(ids.tolist()) - {0}) == np.count_nonzero(ids)
            return tuple(self.ref.names[n] for n in ids.tolist())

    def symbols(self, i):
        row = self.rows[i]
        assert int(row['unit']) == i
        original = self.root / 'atlas31/data' / f'{i+1:04d}' / 'genes'
        assert digest(original.read_bytes()) == row['genes_sha']
        names = self._mapped(row['feature_sha'])
        assert len(names) == int(row['columns'])
        return names

    def project(self, i, matrix, targets):
        """Keep original matrix for UMI totals. Always return a measurement mask."""
        names = self.symbols(i)
        assert matrix.shape[1] == len(names)
        ids = [self.ref.resolve(g)[0] for g in targets]
        if 0 in ids or len(set(ids)) != len(ids):
            raise ValueError('Resolve unknown or duplicate targets before projection')
        import scipy.sparse as sp
        lookup = {n:j for j,n in enumerate(names) if n}
        pos = np.array([lookup.get(self.ref.names[n], -1) for n in ids], dtype=int)
        ok = pos >= 0
        selector = sp.csr_matrix((np.ones(ok.sum(), dtype=matrix.dtype),
                                  (pos[ok], np.flatnonzero(ok))), shape=(len(names), len(ids)))
        return matrix @ selector, ok


def check(root, work, l2):
    import scipy.sparse as sp
    atlas = Atlas(root, work)
    markers = json.loads((l2 / 'panels.json').read_text())
    panels = {s for comp in markers.values() for panel in comp.values() for s in panel}
    anchors = {s for line in (root/'atlas31/markers.txt').read_text().splitlines()
               for s in line.split()[1:]}
    review = {s:atlas.ref.resolve(s) for s in panels | anchors if s not in atlas.ref.current}
    print('Panel/anchor exceptions', review, flush=True)
    examples = {}
    cover = np.zeros(max(atlas.ref.names)+1, dtype=np.int64)
    for i, unit in enumerate(atlas.units):
        names = atlas.symbols(i)
        cover[[atlas.ref.current[g] for g in names if g]] += int(unit['singlets'])
        if 'IGJ' not in examples:
            old = (root/'atlas31/data'/f'{i+1:04d}'/'genes').read_text().splitlines()
            if 'IGJ' in old and 'JCHAIN' in names:
                examples['IGJ'] = (i, old.index('IGJ'))
    i, j = examples['IGJ']
    unit = atlas.units[i]
    d = root / Path(unit['corrected_rds']).parent
    assert digest(gzip.decompress((d/'features.tsv.gz').read_bytes())) == atlas.rows[i]['feature_sha']
    with gzip.open(d / 'csr.bin.gz') as f:
        raw = np.frombuffer(f.read(), '<i4')
    n = int(unit['singlets'])
    ptr = raw[:n+1]
    m = int(ptr[-1])
    x = sp.csr_matrix((raw[n+1+m:], raw[n+1:n+1+m], ptr), shape=(n,len(atlas.symbols(i))))
    y, ok = atlas.project(i, x, ['JCHAIN'])
    assert ok[0] and (y != x[:, j]).nnz == 0
    print('IGJ projection PASS', n, y.nnz)
    with (work/'coverage.tsv').open('w') as f:
        print('hgnc_id','symbol','usable_cells',sep='\t',file=f)
        for hid in np.flatnonzero(cover):
            print(f'HGNC:{hid}',atlas.ref.names[hid],cover[hid],sep='\t',file=f)
    print('PASS', len(atlas.rows), {g:int(cover[atlas.ref.current[g]]) for g in FOCUS if g in atlas.ref.current})


if __name__ == '__main__':
    import sys
    check(*map(Path, sys.argv[1:]))

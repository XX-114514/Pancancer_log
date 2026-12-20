"""Build a lossless column-index overlay for the frozen atlas31 raw matrices."""
import csv
import gzip
import hashlib
import json
import re
import sys
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path

import numpy as np

FULL = 'fc4222387a3a348f28f535ceb61155ac4924812ce980af51b7a36c9db09a2165'
REF = '711a450aad516a3cc80d8b67638751ea32ee985ff4134164b448052b8cecc6ca'
INDEX = '53d94b9043a7f8b5fe001fb890532fe253b7564012498cc24f910fc367e7fecb'
ENS = re.compile(r'ENSG\d{11}(?:\.\d+)?')
FOCUS = 'JCHAIN IGJ VSIR C10orf54 FYB1 FYB H3F3A H3-3A SEPT1 SEPTIN1'.split()


def digest(data):
    return hashlib.sha256(data).hexdigest()


def prepare(source, dest):
    assert digest(source.read_bytes()) == FULL
    with source.open() as inp, gzip.open(dest, 'xt') as out:
        writer = csv.writer(out, delimiter='\t', lineterminator='\n')
        for row in csv.DictReader(inp, delimiter='\t'):
            if row['status'] == 'Approved':
                writer.writerow([row[k] for k in 'hgnc_id symbol ensembl_gene_id prev_symbol alias_symbol'.split()])
    assert digest(gzip.decompress(dest.read_bytes())) == REF


class Reference:
    def __init__(self, path):
        data = gzip.decompress(path.read_bytes())
        assert digest(data) == REF
        self.names = {0: ''}
        self.current = {}
        self.history = defaultdict(set)
        self.other = defaultdict(set)
        self.ens = defaultdict(set)
        for hid, symbol, eid, prev, aliases in csv.reader(data.decode().splitlines(), delimiter='\t'):
            n = int(hid.split(':')[1])
            assert symbol not in self.current and n not in self.names
            self.names[n] = symbol
            self.current[symbol] = n
            if eid:
                self.ens[eid].add(n)
            for col, target in [(prev, self.history), (aliases, self.other)]:
                for s in col.split('|'):
                    if s:
                        target[s].add(n)

    @lru_cache(maxsize=500000)
    def resolve(self, symbol, eid=''):
        approved = self.current.get(symbol)
        historical = self.history.get(symbol, set())
        candidates = historical | self.other.get(symbol, set())
        # An extra mapping suffix is usable only with concordant symbol evidence.
        suffixed = re.fullmatch(r'(ENSG\d{11}\.\d+)_\d+', eid)
        if suffixed:
            eid = suffixed[1]
            if not approved and not historical:
                return 0, 'nonstandard_id'
        ids = {s.split('.')[0] for s in (eid, symbol) if ENS.fullmatch(s)}
        if eid.startswith('ENSG') and not ENS.fullmatch(eid):
            return 0, 'nonstandard_id'
        if ids:
            hits = self.ens.get(next(iter(ids)), set())
            if len(ids) != 1 or len(hits) != 1:
                return 0, 'unresolved_id'
            n = next(iter(hits))
            if (approved and approved != n) or (not approved and candidates and n not in candidates):
                return 0, 'conflict'
            return n, 'ensembl'
        if approved:
            return approved, 'approved'
        if len(candidates) == 1 and historical:
            return next(iter(candidates)), 'previous'
        return 0, 'ambiguous' if len(candidates) > 1 else 'alias_only' if candidates else 'unknown'


def quarantine(ids):
    counts = np.bincount(ids)
    dup = (ids > 0) & (counts[ids] > 1)
    out = ids.copy()
    out[dup] = 0
    assert len(np.unique(out[out > 0])) == np.count_nonzero(out)
    return out, dup


def build(root, work):
    ref = Reference(work / 'ref.tsv.gz')
    index = root / 'primary_v31/accepted.tsv'
    assert digest(index.read_bytes()) == INDEX
    units = list(csv.DictReader(index.open(), delimiter='\t'))
    assert len(units) == 1139
    dest = work / 'maps'
    dest.mkdir(exist_ok=True)
    stats = Counter()
    before, after = Counter(), Counter()
    recovered, lost = Counter(), Counter()
    fields = Counter()
    cache = {}
    with (work / 'units.tsv').open('w') as stream:
        print('unit\tfeature_sha\tgenes_sha\tcolumns\tusable\tduplicate_columns', file=stream)
        for i, row in enumerate(units):
            f = root / Path(row['corrected_rds']).parent / 'features.tsv.gz'
            data = gzip.decompress(f.read_bytes())
            key = digest(data)
            raw = (root / 'atlas31/data' / f'{i+1:04d}' / 'genes').read_bytes()
            if key not in cache:
                reader = csv.reader(data.decode().splitlines(), delimiter='\t')
                header = next(reader)
                fields[tuple(header)] += 1
                cols = dict(zip(header, zip(*reader)))
                symbols = cols.get('symbol', cols['key'])
                ids = cols.get('gene_id', cols.get('gene_ids', cols['key']))
                assert len(ids) == len(symbols) and list(symbols) == raw.decode().splitlines()
                mapped, reasons = zip(*(ref.resolve(s, e) for s, e in zip(symbols, ids)))
                proposed = np.asarray(mapped, dtype='i4')
                final, dup = quarantine(proposed)
                status = np.array(reasons, dtype='U20')
                status[dup] = 'collision'
                np.savez_compressed(dest / (key + '.npz'), hgnc=final, proposed=proposed,
                                    reason=status.astype('S20'))
                old = set(symbols)
                new = {ref.names[n] for n in final.tolist() if n}
                cache[key] = (digest(raw), Counter(status.tolist()), old.intersection(FOCUS),
                              new.intersection(FOCUS), len(new), len(symbols))
            gene_hash, counts, old, new, n, length = cache[key]
            assert gene_hash == digest(raw)
            stats.update(counts)
            before.update(old)
            after.update(new)
            recovered.update(new-old)
            lost.update(old-new)
            print(i, key, gene_hash, length, n, counts['collision'], sep='\t', file=stream)
            if i % 100 == 0:
                print(i, len(cache), flush=True)
    report = dict(units=len(units), tables=len(cache), columns=sum(stats.values()),
                  reference=REF, index=INDEX, statuses=stats,
                  headers={'|'.join(h): v for h,v in fields.items()},
                  focus={s:[before[s],after[s],recovered[s],lost[s]] for s in FOCUS})
    (work / 'report.json').write_text(json.dumps(report, indent=2))
    print(json.dumps(report))


if __name__ == '__main__':
    action, first, second = sys.argv[1:]
    {'prepare':prepare, 'build':build}[action](Path(first), Path(second))

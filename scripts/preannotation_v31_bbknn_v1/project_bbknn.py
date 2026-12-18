"""Stage 1: BBKNN-balanced anchor votes for every QC-passed cell of v3.1.

Run from the v3.1 project root with PYTHONPATH=atlas31:atlas31_bbknn_v1.
Reads atlas31/reference.npz and atlas31/data/NNNN/pc.npy (read-only).
Writes atlas31_bbknn_v1/data/NNNN/bbknn_vote.npz only.
"""
import sys, json, time
from common import *  # noqa: F401,F403  (atlas31 common: a, root, folder, panels; asserts input SHA)
from threadpoolctl import threadpool_limits
import bbknn_core as core

OUT = Path('atlas31_bbknn_v1')
assert (root / 'choice').read_text().strip() == 'PCA'  # votes use the same 35-d PCA as the PCA run
ref = np.load(root / 'reference.npz')
keep = ref['label'] >= 0
src_names, src_ids = np.unique(a.source.values[ref['unit'][keep]], return_inverse=True)
ANCH, A_SRC, A_OWN, A_LAB, BLOCKS = core.sort_anchors_by_source(
    ref['pc'][keep], src_ids, ref['unit'][keep], ref['label'][keep].astype(np.int64))
H = len(panels)


def one(i):
    d = OUT / 'data' / ('%04d' % (i + 1))
    d.mkdir(parents=True, exist_ok=True)
    x = np.load(folder(i) / 'pc.npy')
    lab, share, nsrc, nv, dist = core.balanced_vote(x, ANCH, A_OWN, A_LAB, BLOCKS, i, H)
    np.savez(d / 'bbknn_vote.npz', vote=np.stack([lab.astype(np.float64), share.astype(np.float64)], 1),
             n_sources=nsrc, n_voters=nv, mean_dist=dist)
    return i, len(x), int((nv < 25).sum()), float(nsrc.mean())


if __name__ == '__main__':
    t0 = time.time()
    (OUT / 'data').mkdir(parents=True, exist_ok=True)
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 24
    pilot = int(os.environ.get('PILOT', '0'))
    todo = range(pilot) if pilot else range(len(a))
    rows = []
    with threadpool_limits(limits=1), Pool(workers) as pool:
        for j, r in enumerate(pool.imap_unordered(one, todo)):
            rows.append(r)
            if j % 100 == 0:
                print(j, sum(z[1] for z in rows), round(time.time() - t0), flush=True)
    rows.sort()
    n = sum(r[1] for r in rows)
    assert pilot or n == 4749576, n
    rec = dict(stage='project_bbknn', cells=n, units=len(rows), anchors=int(keep.sum()),
               anchor_sources=len(src_names), per_source=2, k=25,
               cells_with_fewer_than_25_voters=sum(r[2] for r in rows),
               mean_voter_sources_unit_weighted=float(np.mean([r[3] for r in rows])),
               seconds=round(time.time() - t0, 1))
    (OUT / ('pilot_project_receipt.json' if pilot else 'project_receipt.json')).write_text(json.dumps(rec, indent=2))
    print('PASS', rec, flush=True)

from screen import allgenes, read, pos, indices, genes, aval, df, np, sp, Pool
from pathlib import Path
def fetch(i):
    return read(i)[:,pos]
if __name__=='__main__':
    with Pool(8) as pool:
        M=sp.vstack(pool.map(fetch,sorted(indices)),format='csr')
    assert M.shape[0]==len(df)
    sp.save_npz('screen/marker_counts.npz',M,compressed=False)
    np.save('screen/marker_availability.npy',aval[:,pos])
    np.save('screen/marker_names.npy',np.array(allgenes))
    print('PASS marker counts',M.shape)

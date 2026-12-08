import h5py, glob, sys, json, numpy as np, pandas as pd
P = sys.argv[1]
SETS = {'A_recruit': ['CXCL9','CXCL10','CXCL11','CCL19','CCL21','CXCL12','CX3CL1','ICAM1','VCAM1','SELE','SELP'],
 'A_receptor_T': ['CXCR3','CCR7','CXCR4','CX3CR1','ITGAL','ITGB2','ITGA4','ITGB1','SELPLG','SELL'],
 'B_inhibit': ['CD274','PDCD1LG2','LGALS9','FASLG','NECTIN2','PVR','IDO1','NT5E','ENTPD1'],
 'B_receptor_T': ['PDCD1','HAVCR2','FAS','TIGIT','CTLA4','LAG3','ADORA2A'],
 'C_ligand': ['VEGFA','ANGPT2','APLN','DLL4','PDGFB','TGFB1','PGF'],
 'C_receptor': ['KDR','FLT1','TEK','APLNR','NOTCH1','NOTCH4','PDGFRB','TGFBR2']}
pan = {}
f = glob.glob(f'{P}/data_expansion_20260909/processed/*/S-BIAD4387_RCC_Xenium.raw_spatial.h5ad')[0]
with h5py.File(f) as h:
    v = h['var']; pan['RCC_5K'] = set(x.decode() for x in v[v.attrs['_index']][:])
for pid in ('P102', 'P103'):
    f = glob.glob(f'{P}/runs/20261203_tex_spatial_validation/inputs/GSE348499/*_{pid}_cell_feature_matrix.h5')[0]
    with h5py.File(f) as h:
        pan[f'TNBC_{pid}'] = set(x.decode() for x in h['matrix/features/name'][:])
pb = f'{P}/runs/20261207_integration_v2_tumor_covarnet_v1/outputs/gavish2023/endo_expression'
pan['scRNA_endo_pb'] = set(open(f'{pb}/genes.txt').read().split())
for k, g in SETS.items():
    print(k)
    for n, s in pan.items(): print('   ', n, 'missing:', [x for x in g if x not in s])
d = pd.read_csv(f'{pb}/endo_geneset_vs_niche.tsv', sep='\t')
q = d[(d.design=='tumor_units')&(d.exposure=='ESM1_share')&d.test.isin(['CHEMOKINE','INHIBITORY','ADHESION','ANGIO_poscontrol'])]
print(q[['stratum','test','n_units','r','perm_p','gene_null_p_two_sided']].round(3).to_string(index=False))
G = pd.read_csv(f'{pb}/groups.tsv', sep='\t'); print(G.groupby('node').n_cells.agg(['size','sum']))

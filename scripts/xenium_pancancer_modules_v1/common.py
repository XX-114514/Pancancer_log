import numpy as np, pandas as pd, scipy.sparse as sp, anndata as ad, glob, os, warnings
warnings.filterwarnings('ignore')
X=os.environ['SPATIAL_ROOT']; W=f'{X}/spatial_xenium/analysis/pancancer_modules_v1'
S0=f'{X}/pancancer/from_old_20261209/Project_v5/runs/20261208_spatial_reference_annotation_S0_v1'
P=f'{X}/pancancer/from_old_20261209/Project_v5/data_expansion_20260909/processed'
K5=f'{X}/spatial_xenium/processed/h5ad_5k'; H=f'{X}/spatial_xenium/processed/h5ad'
# cohort: (cancer group, reference malignant cancers, role, loader spec)
C={
'GSE311609':('Lung',['NSCLC'],'disc',K5+'/GSE311609__*'),
'GSE313662':('PDAC',['Pancreatic_ductal_adenocarcinoma'],'disc',K5+'/GSE313662__*'),
'GSE343070':('PDAC',['Pancreatic_ductal_adenocarcinoma'],'disc',K5+'/GSE343070__*'),
'GSE316387':('Melanoma',['Cutaneous_melanoma','Acral_melanoma'],'disc',K5+'/GSE316387__*'),
'GSE326226':('Bladder',['Bladder_cancer'],'disc',K5+'/GSE326226__*'),
'GSE332850':('HCC',['Hepatocellular_carcinoma'],'disc',K5+'/GSE332850__*'),
'GSE343063':('Lung',None,'disc',K5+'/GSE343063__*'),
'GSE347080':('Lung',None,'disc',K5+'/GSE347080__*'),
'GSE348499':('Breast',['Breast_cancer'],'disc',P+'/GSE348499/*.h5ad'),
'GSE350571':('Breast',['Breast_cancer'],'disc',K5+'/GSE350571__*'),
'S-BIAD4387':('RCC',['Renal_cell_carcinoma'],'disc',P+'/S-BIAD4387/*.h5ad'),
'10x_breast':('Breast',['Breast_cancer'],'rep',K5+'/10x_breast__*'),
'10x_cervical':('Cervical',['Cervical_cancer'],'rep',K5+'/10x_cervical__*'),
'10x_melanoma':('Melanoma',['Cutaneous_melanoma','Acral_melanoma'],'rep',K5+'/10x_melanoma__*'),
'10x_ovarian':('Ovarian',['Ovarian_cancer'],'rep',K5+'/10x_ovarian__*'),
'10x_prostate':('Prostate',['Prostate_cancer'],'rep',K5+'/10x_prostate__*'),
'C05':('Lung',['NSCLC'],'rep',H+'/C05*.counts.h5ad'),
'GSE352662':('Melanoma',['Cutaneous_melanoma','Acral_melanoma'],'rep',K5+'/GSE352662__*'),
'S07':('Breast',['Breast_cancer'],'rep',H+'/S07*.counts.h5ad'),
'S10':('Ovarian',['Ovarian_cancer'],'rep',H+'/S10*.counts.h5ad'),
'S11':('CRC',['Colorectal_cancer'],'rep',H+'/S11*.counts.h5ad'),
'S12':('Lung',['NSCLC'],'rep',H+'/S12*.counts.h5ad'),
'S16':('Lung/Meso',['NSCLC','Mesothelioma'],'rep',H+'/S16*.counts.h5ad'),
'S18':('HNSCC',['Head_and_neck_squamous_cell_carcinoma'],'rep',H+'/S18*.counts.h5ad'),
'GSE320142_NSCLC':('Lung',['NSCLC'],'rep',P+'/GSE320142/*.h5ad'),
'GSE320142_OV':('Ovarian',['Ovarian_cancer'],'rep',P+'/GSE320142/*.h5ad'),
'hColonAddon':('CRC',['Colorectal_cancer'],'rep',P+'/XENIUM_10X_PUBLIC/Xenium_V1_hColon_Cancer_Add_on*'),
'hColonBase':('CRC',['Colorectal_cancer'],'rep',P+'/XENIUM_10X_PUBLIC/Xenium_V1_hColon_Cancer_Base*')}
COH=list(C); DISC=[c for c in COH if C[c][2]=='disc']
CLS=['B','Plasma','CD4T','CD8T','NK_ILC','Mono_Mac','DC','Mast','Neutrophil','Endothelial','Fibroblast','Mural','Parenchyma']
PAR={'CD4T':'T_NK','CD8T':'T_NK','NK_ILC':'T_NK','B':'B_Plasma','Plasma':'B_Plasma','Mono_Mac':'Myeloid','DC':'Myeloid','Mast':'Myeloid','Neutrophil':'Myeloid','Fibroblast':'Stromal','Mural':'Stromal'}
def coarse(l):
    if l.startswith('B_'): return 'B'
    if l.startswith('Plasma'): return 'Plasma'
    if l.startswith('CD4T'): return 'CD4T'
    if l.startswith('CD8T'): return 'CD8T'
    if l.startswith('ILC'): return 'NK_ILC'
    if l=='Mye_Mast': return 'Mast'
    if l=='Mye_Neutrophil': return 'Neutrophil'
    if l in('Mye_cDC1','Mye_cDC2','Mye_mregDC','Mye_pDC'): return 'DC'
    if l.startswith('Mye'): return 'Mono_Mac'
    if l.startswith('EC_'): return 'Endothelial'
    if l in('Str_Pericyte','Str_SMC'): return 'Mural'
    if l.startswith('Str'): return 'Fibroblast'
    return l
def sections(coh):
    """yield (section_id, unit, counts csr, genes, xy, author or None)"""
    for f in sorted(glob.glob(C[coh][3])):
        b=os.path.basename(f).split('.')[0]
        if coh=='S16' and not any(g in b for g in('GSM9052318','GSM9052320','GSM9052322')): continue
        a=ad.read_h5ad(f)
        M=(a.layers['counts'] if 'counts' in a.layers else a.X); M=sp.csr_matrix(M)
        o=a.obs; xy=np.asarray(a.obsm['spatial'])[:,:2].astype(float); g=np.array(a.var_names.astype(str))
        if coh in('GSE348499','S-BIAD4387') or coh.startswith('GSE320142'):
            key=o.section_key.astype(str).values
            for s in pd.unique(key):
                if coh=='GSE320142_NSCLC' and 'NSCLC' not in s: continue
                if coh=='GSE320142_OV' and 'HGSOC' not in s: continue
                m=key==s; u=str(o.patient_key.values[m][0])
                if u=='DI10': continue
                yield s.replace('/','_'),u,M[m],g,xy[m],(o.author_celltype.astype(str).values[m] if coh=='GSE348499' else None)
        else:
            u=str(o['patient'].iloc[0]) if coh=='S18' else (coh if coh=='S07' else b)
            yield b,u,M,g,xy,(o.major_clusters.astype(str).values if 'major_clusters' in o else None)
        del a,M
def gene_sets(coh):
    """shared genes over sections without loading matrices (merged objects: all vars)"""
    g=None
    for f in sorted(glob.glob(C[coh][3])):
        a=ad.read_h5ad(f,backed='r'); v=a.var
        s=set(a.var_names.astype(str)[v['measured_in_all_patients'].values.astype(bool)]) if 'measured_in_all_patients' in v else set(a.var_names.astype(str))
        g=s if g is None else g&s; a.file.close()
    return g
def norm(M):
    t=np.asarray(M.sum(1)).ravel(); Y=(sp.diags(1000./np.maximum(t,1))@M.astype(np.float64)).tocsr(); Y.data=np.log1p(Y.data); return Y

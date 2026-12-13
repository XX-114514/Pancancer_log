from pathlib import Path
import json,gzip,subprocess,concurrent.futures
import pandas as pd
base='https://ftp.ebi.ac.uk/biostudies/fire/S-BIAD/208/S-BIAD2208/Files/'
files=[i for i in json.load(open('xenium.json')) if i['path'].endswith('cell_feature_matrix/features.tsv.gz')]
markers='CD3E CD4 CD8A FOXP3 CXCL13 CXCR5 TCF7 LAG3 PDCD1 HAVCR2 ENTPD1 EPCAM PTPRC MS4A1 CD68 CXCL9 CXCL10 HLA-DRA HLA-DRB1 CD74 BCL6 IL21'.split()
def get(i):
 path=i['path']
 assert path.startswith('xenium/') and '..' not in path
 name=Path(path).parts[-3]
 f=Path('features')/(name+'.gz')
 f.parent.mkdir(exist_ok=True)
 if not f.exists() or f.stat().st_size!=i['size']:
    subprocess.run(['curl','-fsSL','--max-time','35','--retry','4','--retry-all-errors',base+path,'-o',str(f)],check=True)
 assert f.stat().st_size==i['size']
 genes=set(l.split('\t')[1] for l in gzip.open(f,'rt'))
 return [name]+[int(k in genes) for k in markers]
with concurrent.futures.ThreadPoolExecutor(2) as ex:
 r=pd.DataFrame(ex.map(get,files),columns=['area']+markers)
assert r.area.is_unique
r.to_csv('coverage.tsv',sep='\t',index=False)
print(len(r),r[markers].sum().to_dict())
